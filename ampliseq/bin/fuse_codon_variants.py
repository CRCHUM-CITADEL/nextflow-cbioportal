#!/usr/bin/env python3
"""
Merge a WhatsHap-phased VCF with its SnpEff-annotated fused VCF, keeping a fusion only within one codon.

The fused VCF (<name>.pisces.phased.snpeff.fused.vcf) holds the phased VCF's records with some cis
variants fused into one multi-base substitution. A fused record = a record of the fused VCF absent
from the phased VCF (same chrom, pos, ref, alt); records in both, e.g. Pisces' own MNVs, pass through.
Its components are the phased substitutions inside its span whose changed bases match its ALT.

Codon test (SnpEff ANN, every entry of the fused ALT whose HGVS.c lies in a CDS): the first and last
changed bases must be in the same codon, (A-1)//3 == (B-1)//3 for c.A_B, and the span must be the
changed bases only. Intronic/UTR entries are ignored; one crossing an exon or CDS boundary fails.
No CDS entry at all fails.

  kept               test passed: write the fused record (ANN/LOF/NMD dropped, FUSED_FROM = its
                     components) and drop its components
  split              test failed (or components on different haplotypes): drop the fused record,
                     the components stay
  kept_no_components test failed but the components do not cover every changed base: keep the
                     fused record as is, with a warning (dropping it would lose a variant)

Output: the phased VCF's header (+ FUSED_FROM) and records, kept fused records inserted in position
order. --report writes one row per fused record.

Usage: fuse_codon_variants.py <phased.vcf[.gz]> <fused.vcf[.gz]> --out <out.vcf> [--report <tsv>]
"""
import argparse
import gzip
import re
import sys

from maf_add_vcf_annotations import haplotype

FUSED_FROM_HEADER = ('##INFO=<ID=FUSED_FROM,Number=.,Type=String,Description="Phased variants fused '
                     'into this same-codon substitution (chrom:pos:ref>alt)">')
DROP_INFO = ("ANN", "LOF", "NMD")
CDS_POS = re.compile(r"^\d+$")
HGVSC = re.compile(r"^c\.([-*]?\d+(?:[+-]\d+)?)(?:_([-*]?\d+(?:[+-]\d+)?))?")
REPORT_COLS = ("chrom", "pos", "ref", "alt", "decision", "codons", "components")


class Record:
    def __init__(self, line, order):
        self.line = line.rstrip("\n")
        f = self.line.split("\t")
        self.fields = f
        self.chrom, self.pos, self.ref, self.alt = f[0], int(f[1]), f[3].upper(), f[4].upper()
        self.order = order
        sample = dict(zip(f[8].split(":"), f[9].split(":"))) if len(f) > 9 else {}
        self.ps = sample.get("PS", "")
        self.hap = haplotype(sample.get("GT", ""), 1) if self.ps not in ("", ".") else None

    @property
    def key(self):
        return self.chrom, self.pos, self.ref, self.alt

    @property
    def is_substitution(self):
        return "," not in self.alt and len(self.ref) == len(self.alt) and self.alt.isalpha()

    def changed(self):
        """Genomic positions whose base differs between REF and ALT."""
        return [self.pos + i for i, (r, a) in enumerate(zip(self.ref, self.alt)) if r != a]

    def label(self):
        return f"{self.chrom}:{self.pos}:{self.ref}>{self.alt}"


def read_vcf(path):
    opener = gzip.open if path.endswith(".gz") else open
    header, records = [], []
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                header.append(line.rstrip("\n"))
            elif line.strip():
                records.append(Record(line, len(records)))
    return header, records


def ann_entries(info, alt):
    """SnpEff ANN entries (field lists) for this ALT."""
    for kv in info.split(";"):
        if kv.startswith("ANN="):
            for entry in kv[4:].split(","):
                fields = entry.split("|")
                if len(fields) > 9 and fields[0].upper() == alt:
                    yield fields
            return


def codon_test(rec):
    """(passed, detail): every CDS entry of ANN puts the changed bases in one codon."""
    changed = rec.changed()
    if not changed:
        return False, "no changed base"
    width = changed[-1] - changed[0] + 1
    details, ok, n_cds = [], True, 0
    for fields in ann_entries(rec.fields[7], rec.alt):
        tx, hgvsc = fields[6], fields[9]
        m = HGVSC.match(hgvsc)
        if not m:
            continue  # n. (non-coding transcript) or no HGVS.c
        ends = [m.group(1), m.group(2) or m.group(1)]
        in_cds = [bool(CDS_POS.match(e)) for e in ends]
        if not any(in_cds):
            continue  # intronic / UTR in this transcript
        n_cds += 1
        if not all(in_cds):
            details.append(f"{tx}:{hgvsc}=boundary")
            ok = False
            continue
        a, b = sorted(int(e) for e in ends)
        codons = sorted({(a - 1) // 3 + 1, (b - 1) // 3 + 1})
        details.append(f"{tx}:c.{a}_{b}=" + "/".join(map(str, codons)))
        if b - a + 1 != width or len(codons) != 1:
            ok = False
    if not n_cds:
        return False, "no CDS annotation"
    return ok, ";".join(details)


def find_components(fused, phased_by_chrom):
    """Phased substitutions inside the fused span whose changed bases match the fused ALT."""
    end = fused.pos + len(fused.ref) - 1
    comps = []
    for p in phased_by_chrom.get(fused.chrom, ()):
        if p.pos < fused.pos or p.pos + len(p.ref) - 1 > end or not p.is_substitution or not p.changed():
            continue
        if all(fused.alt[pos - fused.pos] == p.alt[pos - p.pos] for pos in p.changed()):
            comps.append(p)
    return comps


def same_haplotype(fused, comps):
    phases = {(c.ps, c.hap) for c in comps}
    if len(phases) != 1 or None in {c.hap for c in comps}:
        return False
    return fused.hap is None or phases == {(fused.ps, fused.hap)}


def fused_line(rec, comps):
    f = list(rec.fields)
    info = [kv for kv in f[7].split(";") if kv and kv != "." and kv.split("=", 1)[0] not in DROP_INFO]
    if comps:
        info.append("FUSED_FROM=" + ",".join(c.label() for c in comps))
    f[7] = ";".join(info) or "."
    return "\t".join(f)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("phased_vcf")
    parser.add_argument("fused_vcf")
    parser.add_argument("--out", required=True)
    parser.add_argument("--report")
    args = parser.parse_args()

    header, phased = read_vcf(args.phased_vcf)
    _, fused = read_vcf(args.fused_vcf)
    phased_keys = {r.key for r in phased}
    phased_by_chrom = {}
    for r in phased:
        phased_by_chrom.setdefault(r.chrom, []).append(r)

    dropped, added, report = set(), [], []
    counts = {}
    for rec in fused:
        if rec.key in phased_keys:
            if rec.is_substitution and len(rec.changed()) > 1:
                ok, detail = codon_test(rec)
                if not ok:
                    report.append((rec, "native_mnv", detail, ""))
            continue
        if not rec.is_substitution:
            decision, detail, comps = "kept_no_components", "not a substitution", []
        else:
            ok, detail = codon_test(rec)
            comps = find_components(rec, phased_by_chrom)
            covered = {pos for c in comps for pos in c.changed()}
            complete = bool(comps) and covered == set(rec.changed())
            if ok and (not comps or same_haplotype(rec, comps)):
                decision = "kept"
            elif complete:
                decision = "split"
            else:
                decision = "kept_no_components"
        if decision == "kept":
            dropped.update(id(c) for c in comps)
            added.append((rec, fused_line(rec, comps)))
        elif decision == "kept_no_components":
            added.append((rec, fused_line(rec, [])))
            print(f"WARNING: {rec.label()} fails the codon test ({detail}) but its phased components are "
                  f"missing; kept as is", file=sys.stderr)
        report.append((rec, decision, detail, ",".join(c.label() for c in comps)))
        counts[decision] = counts.get(decision, 0) + 1

    contigs = [re.match(r"##contig=<ID=([^,>]+)", h).group(1) for h in header if h.startswith("##contig=<ID=")]
    rank = {c: i for i, c in enumerate(contigs)}
    for r in phased + fused:
        rank.setdefault(r.chrom, len(rank))
    lines = [(r.chrom, r.pos, 0, r.order, r.line) for r in phased if id(r) not in dropped]
    lines += [(rec.chrom, rec.pos, 1, rec.order, line) for rec, line in added]
    lines.sort(key=lambda x: (rank[x[0]], x[1], x[2], x[3]))

    out_header = [h for h in header if not h.startswith("##INFO=<ID=FUSED_FROM,")]
    out_header.insert(len(out_header) - 1 if out_header and out_header[-1].startswith("#CHROM") else len(out_header),
                      FUSED_FROM_HEADER)
    with open(args.out, "w") as fh:
        fh.write("\n".join(out_header + [x[4] for x in lines]) + "\n")

    if args.report:
        with open(args.report, "w") as fh:
            fh.write("\t".join(REPORT_COLS) + "\n")
            for rec, decision, detail, comps in report:
                fh.write("\t".join([rec.chrom, str(rec.pos), rec.ref, rec.alt, decision, detail or "NA", comps or "NA"]) + "\n")

    summary = ", ".join(f"{k} {v}" for k, v in sorted(counts.items())) or "none"
    print(f"fuse_codon_variants: {len(phased)} phased records, fused records: {summary}", file=sys.stderr)


if __name__ == "__main__":
    main()

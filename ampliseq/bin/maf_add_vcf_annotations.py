#!/usr/bin/env python3
"""
Fill MAF annotation columns that mafsmith/fastVEP leave empty, from the source VCF.

fastVEP has no dbSNP/ClinVar/COSMIC/1000G sources, so mafsmith always writes dbSNP_RS,
Existing_variation, CLIN_SIG and AF empty. Ampliseq Pisces VCFs carry that information already:
rsIDs in the ID column, and Nirvana INFO fields clinvar / cosmic (GenotypeIndex|value) and
AF1000G (Number=A). Each MAF row is matched to its VCF record by chromosome (chr prefix
ignored), MAF-style start position and alt allele; only empty cells are filled.

--phasing (WhatsHap-phased VCF): adds Phasing.Status, Phasing.Set, Phasing.Cis_Partners and
Phasing.Trans_Partners. A record is phased when the sample's GT is phased (`|`) with the alt on one
haplotype only, and FORMAT/PS is set. Two MAF rows in the same chromosome + PS are CIS when their
alts sit on the same haplotype, TRANS otherwise. Status is CIS if any partner is cis, else TRANS;
NA when unphased, homozygous or alone in its phase set. Phasing.Fused_From lists the phased variants
a same-codon fused record was built from (INFO FUSED_FROM, written by fuse_codon_variants.py), else NA.

Usage: maf_add_vcf_annotations.py <in.maf> <source.vcf[.gz]> <out.maf> [--phasing]
"""
import argparse
import csv
import gzip
import sys

FILLABLE = ("dbSNP_RS", "Existing_variation", "CLIN_SIG", "AF")
PHASING = ("Phasing.Status", "Phasing.Set", "Phasing.Cis_Partners", "Phasing.Trans_Partners", "Phasing.Fused_From")
EMPTY = ("", ".", "-", "NA")


def nochr(c):
    return c[3:] if c.startswith("chr") else c


def maf_key(chrom, pos, ref, alt):
    """(chrom, Start_Position, Tumor_Seq_Allele2) as vcf2maf/mafsmith write them: the shared
    leading base(s) are trimmed; an insertion starts at the base before the inserted sequence."""
    p = 0
    while p < min(len(ref), len(alt)) and ref[p] == alt[p] and (len(ref) > 1 or len(alt) > 1):
        p += 1
    ref_t, alt_t = ref[p:] or "-", alt[p:] or "-"
    start = pos + p - 1 if ref_t == "-" else pos + p
    return nochr(chrom), str(start), alt_t.upper()


def per_allele(value, allele_index):
    """Values of a Nirvana 'GenotypeIndex|value,...' field that belong to allele_index (1-based)."""
    out = []
    for item in value.split(","):
        idx, _, val = item.partition("|")
        if val and idx == str(allele_index) and val not in out:
            out.append(val)
    return out


def haplotype(gt, allele_index):
    """Haplotype (0/1) carrying allele_index in a phased diploid GT, else None (unphased, hom, no call)."""
    alleles = gt.split("|")
    if "/" in gt or len(alleles) != 2 or alleles.count(str(allele_index)) != 1:
        return None
    return alleles.index(str(allele_index))


def load_vcf(path):
    opener = gzip.open if path.endswith(".gz") else open
    ann = {}
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            chrom, pos, vid, ref, alts, info = f[0], int(f[1]), f[2], f[3].upper(), f[4], f[7]
            kv = dict(x.split("=", 1) if "=" in x else (x, "") for x in info.split(";") if x)
            ids = [i for i in vid.split(";") if i not in EMPTY]
            sample = dict(zip(f[8].split(":"), f[9].split(":"))) if len(f) > 9 else {}
            ps = sample.get("PS", "")
            for n, alt in enumerate(alts.split(","), start=1):
                if alt in (".", "*") or alt.startswith("<") or "[" in alt or "]" in alt:
                    continue
                af = kv.get("AF1000G", "").split(",")
                cosmic = per_allele(kv.get("cosmic", ""), n)
                ann[maf_key(chrom, pos, ref, alt.upper())] = {
                    "dbSNP_RS": ",".join(i for i in ids if i.startswith("rs")),
                    "Existing_variation": ",".join(ids + [c for c in cosmic if c not in ids]),
                    "CLIN_SIG": ",".join(per_allele(kv.get("clinvar", ""), n)),
                    "AF": af[n - 1] if len(af) >= n and af[n - 1] not in EMPTY else "",
                    "hap": haplotype(sample.get("GT", ""), n) if ps not in EMPTY else None,
                    "ps": ps,
                    "fused": fused_from(kv.get("FUSED_FROM", "")),
                }
    return ann


def fused_from(value):
    """FUSED_FROM `chr:pos:ref>alt,...` as `chr:pos ref>alt;...` ('' when absent)."""
    return ";".join(" ".join(v.rsplit(":", 1)) for v in value.split(",") if v)


def partner_label(row, col):
    """`GENE p.X1Y` when the MAF has a protein change, else `chrom:start ref>alt`."""
    hgvsp = row[col["HGVSp_Short"]] if "HGVSp_Short" in col else ""
    if hgvsp not in EMPTY:
        gene = row[col["Hugo_Symbol"]] if "Hugo_Symbol" in col else ""
        return f"{gene} {hgvsp}".strip()
    ref = row[col["Reference_Allele"]] if "Reference_Allele" in col else ""
    return f"{row[col['Chromosome']]}:{row[col['Start_Position']]} {ref}>{row[col['Tumor_Seq_Allele2']]}"


def add_phasing(rows, hits, col):
    """Fill the Phasing.* columns of every row from the (chrom, PS, haplotype) of its VCF record."""
    groups = {}
    for i, hit in enumerate(hits):
        if hit and hit["hap"] is not None:
            groups.setdefault((nochr(rows[i][col["Chromosome"]]), hit["ps"]), []).append((i, hit["hap"]))
    for i, row in enumerate(rows):
        hit = hits[i]
        cis, trans = [], []
        if hit and hit["hap"] is not None:
            for j, hap in groups[(nochr(row[col["Chromosome"]]), hit["ps"])]:
                if j != i:
                    (cis if hap == hit["hap"] else trans).append(partner_label(rows[j], col))
        status = "CIS" if cis else "TRANS" if trans else "NA"
        values = (status, hit["ps"] if status != "NA" else "NA", ";".join(cis) or "NA", ";".join(trans) or "NA",
                  (hit or {}).get("fused") or "NA")
        for name, value in zip(PHASING, values):
            row[col[name]] = value
    return sum(1 for r in rows if r[col["Phasing.Status"]] != "NA")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("maf_in")
    parser.add_argument("vcf")
    parser.add_argument("maf_out")
    parser.add_argument("--phasing", action="store_true")
    args = parser.parse_args()
    maf_in, vcf, maf_out = args.maf_in, args.vcf, args.maf_out
    ann = load_vcf(vcf)

    with open(maf_in, newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        rows = list(reader)
    col = {name: i for i, name in enumerate(header)}
    missing = [c for c in ("Chromosome", "Start_Position", "Tumor_Seq_Allele2") if c not in col]
    if missing:
        sys.exit(f"ERROR: MAF lacks {', '.join(missing)}")
    for name in FILLABLE + (PHASING if args.phasing else ()):  # add any column mafsmith did not emit
        if name not in col:
            col[name] = len(header)
            header.append(name)

    matched = filled = 0
    hits = []
    for row in rows:
        row.extend([""] * (len(header) - len(row)))
        key = (nochr(row[col["Chromosome"]]), row[col["Start_Position"]], row[col["Tumor_Seq_Allele2"]].upper())
        hit = ann.get(key)
        hits.append(hit)
        if not hit:
            continue
        matched += 1
        for name in FILLABLE:
            if row[col[name]] in EMPTY and hit[name]:
                row[col[name]] = hit[name]
                filled += 1

    phased = add_phasing(rows, hits, col) if args.phasing else 0

    with open(maf_out, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)
    print(f"maf_add_vcf_annotations: {matched}/{len(rows)} MAF rows matched to VCF records, "
          f"{filled} cells filled" + (f", {phased} with a cis/trans partner" if args.phasing else ""), file=sys.stderr)


if __name__ == "__main__":
    main()

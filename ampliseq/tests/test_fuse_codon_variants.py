"""Tests for bin/fuse_codon_variants.py (same-codon fusion of phased variants)."""

import csv
import gzip
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).parent.parent / "bin" / "fuse_codon_variants.py"
HEADER = ("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=10000>\n##contig=<ID=chr2,length=10000>\n"
          "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n")


def ann(alt, hgvsc, biotype="protein_coding", tx="NM_1.1"):
    return f"{alt}|missense_variant|MODERATE|G|G|transcript|{tx}|{biotype}|1/2|{hgvsc}|p.X|||||"


def rec(pos, ref, alt, gt="0|1", ps="100", info=".", chrom="chr1"):
    fmt, val = ("GT:PS", f"{gt}:{ps}") if ps else ("GT", gt)
    return f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t100\tPASS\t{info}\t{fmt}\t{val}\n"


def write(path, records, gz=False):
    text = HEADER + "".join(records)
    if gz:
        with gzip.open(path, "wt") as fh:
            fh.write(text)
    else:
        path.write_text(text)
    return path


def run(tmp_path, phased, fused, gz=False):
    sfx = ".vcf.gz" if gz else ".vcf"
    p = write(tmp_path / f"phased{sfx}", phased, gz)
    f = write(tmp_path / f"fused{sfx}", fused, gz)
    out, rep = tmp_path / "out.vcf", tmp_path / "report.tsv"
    res = subprocess.run([sys.executable, str(SCRIPT), str(p), str(f), "--out", str(out), "--report", str(rep)],
                         capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    lines = out.read_text().splitlines()
    records = [line.split("\t") for line in lines if not line.startswith("#")]
    with rep.open() as fh:
        report = list(csv.DictReader(fh, delimiter="\t"))
    return lines, records, report, res.stderr


def variants(records):
    return [(r[0], int(r[1]), r[3], r[4]) for r in records]


# Components 1001 C>T and 1002 G>A on haplotype 1 of PS 100; c.4_5 is codon 2 for both.
SAME_CODON = rec(1001, "CG", "TA", info="DP=50;ANN=" + ann("TA", "c.4_5delCGinsTA") + ";LOF=(G|G|1|1.00)")
PHASED = [rec(900, "A", "G"), rec(1001, "C", "T"), rec(1002, "G", "A"), rec(1100, "T", "C")]


def test_same_codon_fusion_replaces_its_components(tmp_path):
    fused = [rec(900, "A", "G"), SAME_CODON, rec(1100, "T", "C")]
    lines, records, report, _ = run(tmp_path, PHASED, fused)
    assert variants(records) == [("chr1", 900, "A", "G"), ("chr1", 1001, "CG", "TA"), ("chr1", 1100, "T", "C")]
    info = records[1][7].split(";")
    assert "FUSED_FROM=chr1:1001:C>T,chr1:1002:G>A" in info
    assert not any(kv.startswith(("ANN=", "LOF=")) for kv in info), "SnpEff fields are dropped"
    assert "DP=50" in info
    assert any(line.startswith("##INFO=<ID=FUSED_FROM,") for line in lines)
    assert lines.index(next(x for x in lines if x.startswith("##INFO=<ID=FUSED_FROM"))) < lines.index(
        next(x for x in lines if x.startswith("#CHROM")))
    assert [(r["decision"], r["codons"]) for r in report] == [("kept", "NM_1.1:c.4_5=2")]


def test_cross_codon_fusion_is_split_back_to_phased_records(tmp_path):
    # SMO-like: c.1371_1372 is the last base of codon 457 and the first of codon 458
    fused = [rec(900, "A", "G"), rec(1001, "CG", "TA", info="ANN=" + ann("TA", "c.1371_1372delCGinsTA")),
             rec(1100, "T", "C")]
    _, records, report, _ = run(tmp_path, PHASED, fused)
    assert variants(records) == variants([r.split("\t") for r in PHASED])
    assert not any("FUSED_FROM" in r[7] for r in records)
    assert report[0]["decision"] == "split"
    assert report[0]["codons"] == "NM_1.1:c.1371_1372=457/458"
    assert report[0]["components"] == "chr1:1001:C>T,chr1:1002:G>A"


def test_every_coding_transcript_must_agree(tmp_path):
    info = "ANN=" + ann("TA", "c.4_5delCGinsTA") + "," + ann("TA", "c.6_7delCGinsTA", tx="NM_2.1")
    _, records, report, _ = run(tmp_path, PHASED, [rec(1001, "CG", "TA", info=info)])
    assert report[0]["decision"] == "split"
    assert ("chr1", 1001, "CG", "TA") not in variants(records)


def test_intronic_and_noncoding_entries_are_ignored_but_needed_cds(tmp_path):
    ignored = ann("TA", "c.89-120_89-119delCGinsTA", tx="NM_3.1") + "," + ann("TA", "n.300_301delCGinsTA", "pseudogene")
    _, _, report, _ = run(tmp_path, PHASED, [rec(1001, "CG", "TA", info="ANN=" + ann("TA", "c.4_5delCGinsTA") + "," + ignored)])
    assert report[0]["decision"] == "kept"
    _, records, report, _ = run(tmp_path, PHASED, [rec(1001, "CG", "TA", info="ANN=" + ignored)])
    assert report[0]["decision"] == "split" and report[0]["codons"] == "no CDS annotation"
    _, _, report, _ = run(tmp_path, PHASED, [rec(1001, "CG", "TA", info="DP=3")])
    assert report[0]["decision"] == "split", "no ANN at all"


def test_span_crossing_an_exon_boundary_is_split(tmp_path):
    _, _, report, _ = run(tmp_path, PHASED, [rec(1001, "CG", "TA", info="ANN=" + ann("TA", "c.6_6+1delCGinsTA"))])
    assert report[0]["decision"] == "split"
    assert report[0]["codons"].endswith("=boundary")


def test_ann_of_another_allele_is_not_used(tmp_path):
    _, _, report, _ = run(tmp_path, PHASED, [rec(1001, "CG", "TA", info="ANN=" + ann("TT", "c.4_5delCGinsTT"))])
    assert report[0]["decision"] == "split"


def test_record_in_both_files_passes_through(tmp_path):
    # A Pisces MNV across codons (BRAF-like, unphased) is in phased/ too: left as is, reported
    mnv = rec(2000, "CC", "AT", gt="0/1", ps="", info="ANN=" + ann("AT", "c.1377_1378delGGinsAT"))
    _, records, report, _ = run(tmp_path, PHASED + [mnv], PHASED + [mnv])
    assert ("chr1", 2000, "CC", "AT") in variants(records)
    assert [(r["decision"], r["components"]) for r in report] == [("native_mnv", "NA")]


def test_cross_codon_fusion_without_components_is_kept_with_warning(tmp_path):
    fused = [rec(1500, "CG", "TA", info="ANN=" + ann("TA", "c.3_4delCGinsTA"))]
    _, records, report, err = run(tmp_path, PHASED, fused)
    assert ("chr1", 1500, "CG", "TA") in variants(records)
    assert report[0]["decision"] == "kept_no_components"
    assert "WARNING: chr1:1500:CG>TA" in err


def test_components_on_different_haplotypes_are_split(tmp_path):
    phased = [rec(1001, "C", "T", gt="0|1"), rec(1002, "G", "A", gt="1|0")]
    _, records, report, _ = run(tmp_path, phased, [SAME_CODON])
    assert report[0]["decision"] == "split"
    assert variants(records) == [("chr1", 1001, "C", "T"), ("chr1", 1002, "G", "A")]


def test_only_matching_alleles_are_components(tmp_path):
    # 1002 G>C does not match the fused ALT (A): not a component, so it stays
    phased = PHASED + [rec(1002, "G", "C")]
    _, records, report, _ = run(tmp_path, phased, [SAME_CODON])
    assert report[0]["components"] == "chr1:1001:C>T,chr1:1002:G>A"
    assert ("chr1", 1002, "G", "C") in variants(records)
    assert ("chr1", 1002, "G", "A") not in variants(records)


def test_gz_inputs_and_contig_order(tmp_path):
    phased = [rec(50, "A", "G", chrom="chr1"), rec(1001, "C", "T", chrom="chr2"), rec(1002, "G", "A", chrom="chr2")]
    fused = [rec(50, "A", "G", chrom="chr1"),
             rec(1001, "CG", "TA", chrom="chr2", info="ANN=" + ann("TA", "c.4_5delCGinsTA"))]
    lines, records, report, _ = run(tmp_path, phased, fused, gz=True)
    assert variants(records) == [("chr1", 50, "A", "G"), ("chr2", 1001, "CG", "TA")]
    assert lines[0] == "##fileformat=VCFv4.2"
    assert lines[-len(records) - 1].startswith("#CHROM")

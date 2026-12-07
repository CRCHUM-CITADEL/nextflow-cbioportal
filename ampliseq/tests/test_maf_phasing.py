"""Tests for the --phasing option of bin/maf_add_vcf_annotations.py."""

import csv
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).parent.parent / "bin" / "maf_add_vcf_annotations.py"
MAF_COLS = ["Hugo_Symbol", "Chromosome", "Start_Position", "Reference_Allele", "Tumor_Seq_Allele2", "HGVSp_Short"]
PHASING = ["Phasing.Status", "Phasing.Set", "Phasing.Cis_Partners", "Phasing.Trans_Partners"]


def run(tmp_path, vcf_records, maf_rows, phasing=True):
    vcf = tmp_path / "in.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                   + "".join(f"{c}\t{p}\t.\t{r}\t{a}\t50\tPASS\t{info[0] if info else '.'}\t{fmt}\t{val}\n"
                           for c, p, r, a, fmt, val, *info in vcf_records))
    maf = tmp_path / "in.maf"
    maf.write_text("\t".join(MAF_COLS) + "\n" + "".join("\t".join(r) + "\n" for r in maf_rows))
    out = tmp_path / "out.maf"
    res = subprocess.run([sys.executable, str(SCRIPT), str(maf), str(vcf), str(out)] + (["--phasing"] if phasing else []),
                         capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    with out.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def phasing(row):
    return [row[c] for c in PHASING]


def test_cis_trans_and_unphased(tmp_path):
    rows = run(tmp_path, [
        ("chr7", 100, "A", "T", "GT:PS", "0|1:100"),
        ("chr7", 102, "C", "G", "GT:PS", "0|1:100"),
        ("chr7", 150, "G", "A", "GT:PS", "1|0:100"),
        ("chr7", 300, "T", "C", "GT:PS", "0|1:300"),   # alone in its phase set
        ("chr7", 400, "A", "G", "GT", "0/1"),          # unphased
        ("chr7", 500, "A", "G", "GT:PS", "1|1:100"),   # homozygous
        ("chr8", 100, "A", "T", "GT:PS", "0|1:100"),   # same PS number, other chromosome
    ], [
        ("G", "chr7", "100", "A", "T", "p.A1V"),
        ("G", "chr7", "102", "C", "G", "p.A2V"),
        ("G", "chr7", "150", "G", "A", ""),
        ("G", "chr7", "300", "T", "C", "p.X"),
        ("G", "chr7", "400", "A", "G", "p.Y"),
        ("G", "chr7", "500", "A", "G", "p.Z"),
        ("H", "chr8", "100", "A", "T", "p.W"),
    ])
    assert phasing(rows[0]) == ["CIS", "100", "G p.A2V", "chr7:150 G>A"]
    assert phasing(rows[1]) == ["CIS", "100", "G p.A1V", "chr7:150 G>A"]
    assert phasing(rows[2]) == ["TRANS", "100", "NA", "G p.A1V;G p.A2V"]
    for r in rows[3:]:
        assert phasing(r) == ["NA", "NA", "NA", "NA"], r


def test_deletion_matched_at_maf_start(tmp_path):
    rows = run(tmp_path, [
        ("1", 100, "A", "T", "GT:PS", "0|1:90"),
        ("1", 110, "AT", "A", "GT:PS", "1|0:90"),
    ], [
        ("G", "1", "100", "A", "T", "p.A1V"),
        ("G", "1", "111", "T", "-", "p.D2fs"),
    ])
    assert phasing(rows[0]) == ["TRANS", "90", "NA", "G p.D2fs"]
    assert phasing(rows[1]) == ["TRANS", "90", "NA", "G p.A1V"]


def test_multiallelic_alts_on_opposite_haplotypes(tmp_path):
    rows = run(tmp_path, [("1", 100, "A", "T,G", "GT:PS", "1|2:100")],
               [("G", "1", "100", "A", "T", "p.A1V"), ("G", "1", "100", "A", "G", "p.A1G")])
    assert phasing(rows[0]) == ["TRANS", "100", "NA", "G p.A1G"]


def test_no_phasing_columns_without_the_flag(tmp_path):
    rows = run(tmp_path, [("1", 100, "A", "T", "GT:PS", "0|1:100")], [("G", "1", "100", "A", "T", "p.A1V")], phasing=False)
    assert "Phasing.Status" not in rows[0]


def test_fused_from_lists_the_parts_of_a_same_codon_fusion(tmp_path):
    rows = run(tmp_path, [
        ("chr1", 1001, "CG", "TA", "GT:PS", "0|1:100", "DP=50;FUSED_FROM=chr1:1001:C>T,chr1:1002:G>A"),
        ("chr1", 1100, "T", "C", "GT:PS", "1|0:100"),
    ], [
        ("G", "chr1", "1001", "CG", "TA", "p.R2*"),
        ("G", "chr1", "1100", "T", "C", "p.L35P"),
    ])
    assert rows[0]["Phasing.Fused_From"] == "chr1:1001 C>T;chr1:1002 G>A"
    assert phasing(rows[0]) == ["TRANS", "100", "NA", "G p.L35P"]
    assert rows[1]["Phasing.Fused_From"] == "NA"

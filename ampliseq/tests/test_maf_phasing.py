"""Tests for the --phasing option of bin/maf_add_vcf_annotations.py and for bin/maf_phasing.py."""

import csv
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).parent.parent / "bin" / "maf_add_vcf_annotations.py"
FINALIZE = Path(__file__).parent.parent / "bin" / "maf_phasing.py"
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
    assert phasing(rows[2]) == ["TRANS", "100", "na", "G p.A1V;G p.A2V"]
    assert [r["Phasing.New_Protein_Group"] for r in rows[:3]] == ["true", "true", "false"]
    for r in rows[3:]:
        assert phasing(r) == ["na", "na", "na", "na"], r
        assert r["Phasing.New_Protein_Group"] == "na"


def test_deletion_matched_at_maf_start(tmp_path):
    rows = run(tmp_path, [
        ("1", 100, "A", "T", "GT:PS", "0|1:90"),
        ("1", 110, "AT", "A", "GT:PS", "1|0:90"),
    ], [
        ("G", "1", "100", "A", "T", "p.A1V"),
        ("G", "1", "111", "T", "-", "p.D2fs"),
    ])
    assert phasing(rows[0]) == ["TRANS", "90", "na", "G p.D2fs"]
    assert phasing(rows[1]) == ["TRANS", "90", "na", "G p.A1V"]


def test_multiallelic_alts_on_opposite_haplotypes(tmp_path):
    rows = run(tmp_path, [("1", 100, "A", "T,G", "GT:PS", "1|2:100")],
               [("G", "1", "100", "A", "T", "p.A1V"), ("G", "1", "100", "A", "G", "p.A1G")])
    assert phasing(rows[0]) == ["TRANS", "100", "na", "G p.A1G"]


def test_phasing_columns_all_na_without_the_flag(tmp_path):
    rows = run(tmp_path, [("1", 100, "A", "T", "GT:PS", "0|1:100"), ("1", 102, "C", "G", "GT:PS", "0|1:100")],
               [("G", "1", "100", "A", "T", "p.A1V"), ("G", "1", "102", "C", "G", "p.A2V")], phasing=False)
    for r in rows:
        assert phasing(r) + [r["Phasing.Fused_From"], r["Phasing.New_Protein_Group"]] == ["na"] * 6


def test_fused_from_lists_the_parts_of_a_same_codon_fusion(tmp_path):
    rows = run(tmp_path, [
        ("chr1", 1001, "CG", "TA", "GT:PS", "0|1:100", "DP=50;FUSED_FROM=chr1:1001:C>T,chr1:1002:G>A"),
        ("chr1", 1100, "T", "C", "GT:PS", "1|0:100"),
    ], [
        ("G", "chr1", "1001", "CG", "TA", "p.R2*"),
        ("G", "chr1", "1100", "T", "C", "p.L35P"),
    ])
    assert rows[0]["Phasing.Fused_From"] == "chr1:1001 C>T;chr1:1002 G>A"
    assert phasing(rows[0]) == ["TRANS", "100", "na", "G p.L35P"]
    assert rows[1]["Phasing.Fused_From"] == "na"


FIN_COLS = ["Hugo_Symbol", "Tumor_Sample_Barcode", "Chromosome", "Start_Position", "Reference_Allele",
            "Tumor_Seq_Allele2", "HGVSp_Short"] + PHASING


def finalize(tmp_path, header, rows):
    maf = tmp_path / "merged.maf"
    maf.write_text("\t".join(header) + "\n" + "".join("\t".join(r) + "\n" for r in rows))
    out = tmp_path / "out.maf"
    res = subprocess.run([sys.executable, str(FINALIZE), str(maf), "--out", str(out)], capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    with out.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_finalize_adds_missing_columns_and_fills_empty_cells(tmp_path):
    rows = finalize(tmp_path, FIN_COLS + ["Phasing.Fused_From"], [
        ("G", "S1", "chr1", "100", "A", "T", "p.A1V", "", "", "", "", ""),
        ("G", "S2", "chr1", "100", "A", "T", "p.A1V", "CIS", "90", "G p.A2V", "NA", "NA"),
        ("G", "S2", "chr1", "102", "C", "G", "p.A2V", "CIS", "90", "G p.A1V", "NA", "NA"),
    ])
    assert [rows[0][c] for c in PHASING + ["Phasing.Fused_From", "Phasing.New_Protein_Group"]] == ["na"] * 6
    assert [r["Phasing.New_Protein_Group"] for r in rows[1:]] == ["true", "true"]


def test_finalize_drops_partners_no_longer_in_the_maf(tmp_path):
    # S1: p.A2V was filtered out, so p.A1V keeps only its trans partner; p.Q9X loses its only partner
    rows = finalize(tmp_path, FIN_COLS, [
        ("G", "S1", "chr1", "100", "A", "T", "p.A1V", "CIS", "90", "G p.A2V", "G p.R5W"),
        ("G", "S1", "chr1", "110", "C", "T", "p.R5W", "TRANS", "90", "NA", "G p.A1V;G p.A2V"),
        ("G", "S1", "chr1", "200", "C", "T", "p.Q9X", "CIS", "190", "G p.Q8X", "NA"),
        ("G", "S2", "chr1", "102", "C", "G", "p.A2V", "CIS", "90", "G p.A1V", "NA"),  # other sample
    ])
    assert phasing(rows[0]) == ["TRANS", "90", "na", "G p.R5W"]
    assert phasing(rows[1]) == ["TRANS", "90", "na", "G p.A1V"]
    assert phasing(rows[2]) == ["na", "na", "na", "na"]
    assert phasing(rows[3]) == ["na", "na", "na", "na"]
    assert [r["Phasing.New_Protein_Group"] for r in rows] == ["false", "false", "na", "na"]


def test_new_protein_group_needs_two_protein_changes_in_one_gene(tmp_path):
    rows = finalize(tmp_path, FIN_COLS, [
        ("G", "S1", "chr1", "100", "A", "T", "p.A1V", "CIS", "90", "H p.B2C;G p.A3=", "NA"),
        ("H", "S1", "chr1", "103", "C", "G", "p.B2C", "CIS", "90", "G p.A1V;G p.A3=", "NA"),  # other gene
        ("G", "S1", "chr1", "106", "C", "G", "p.A3=", "CIS", "90", "G p.A1V;H p.B2C;I p.C4%3D", "NA"),  # synonymous
        ("I", "S1", "chr1", "109", "C", "G", "p.C4%3D", "CIS", "90", "I p.C5V", "NA"),  # mafsmith's synonymous
        ("I", "S1", "chr1", "112", "C", "G", "p.C5V", "CIS", "90", "I p.C4%3D", "NA"),
    ])
    assert [r["Phasing.Status"] for r in rows] == ["CIS"] * 5
    assert [r["Phasing.New_Protein_Group"] for r in rows] == ["false"] * 5

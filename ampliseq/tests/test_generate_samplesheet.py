"""Tests for bin/generate_samplesheet.py (--phased-vcf-dir, --fused-vcf-dir)."""

import csv
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).parent.parent / "bin" / "generate_samplesheet.py"


def make_sample(cohort, folder, sample_id):
    d = cohort / folder
    d.mkdir(parents=True)
    (d / f"{sample_id}-basespace-pisces.final.vcf.gz").touch()
    (d / "analysis_1_export.tsv").touch()


def run(tmp_path, *extra):
    out = tmp_path / "samplesheet.csv"
    res = subprocess.run([sys.executable, str(SCRIPT), str(tmp_path / "root"), "-o", str(out), *extra],
                         capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    with out.open() as fh:
        return list(csv.DictReader(fh)), res


def test_phased_vcf_matched_by_folder_name_folder_or_sample_id(tmp_path):
    cohort = tmp_path / "root" / "C1"
    make_sample(cohort, "1000_23BM1-1-A01-1", "23bm1_1000")
    make_sample(cohort, "1001_23BM2-1-A01-1", "23bm2_1001")
    make_sample(cohort, "1002_23BM3-1-A01-1", "23bm3_1002")
    make_sample(cohort, "1003_23BM4-1-A01-1", "23bm4_1003")
    ph = tmp_path / "phased"
    ph.mkdir()
    (ph / "23bm1-1-a01-1.pisces.phased.vcf").touch()       # folder without digits_, case-insensitive
    (ph / "1001_23BM2-1-A01-1.pisces.phased.vcf.gz").touch()  # whole folder name
    (ph / "23bm3_1002.pisces.phased.vcf").touch()           # sample_id
    (ph / "ORPHAN.pisces.phased.vcf").touch()

    rows, res = run(tmp_path, "--phased-vcf-dir", str(ph))
    got = {r["sample_id"]: Path(r["phased_vcf"]).name if r["phased_vcf"] else "" for r in rows}
    assert got == {
        "23bm1_1000": "23bm1-1-a01-1.pisces.phased.vcf",
        "23bm2_1001": "1001_23BM2-1-A01-1.pisces.phased.vcf.gz",
        "23bm3_1002": "23bm3_1002.pisces.phased.vcf",
        "23bm4_1003": "",
    }
    assert all(Path(r["phased_vcf"]).is_absolute() for r in rows if r["phased_vcf"])
    assert "no phased VCF for: 1003_23BM4-1-A01-1" in res.stderr
    assert "ORPHAN.pisces.phased.vcf" in res.stderr


def test_gz_wins_over_plain_vcf_of_the_same_name(tmp_path):
    make_sample(tmp_path / "root" / "C1", "1000_23BM1-1-A01-1", "23bm1_1000")
    ph = tmp_path / "phased"
    ph.mkdir()
    (ph / "23BM1-1-A01-1.pisces.phased.vcf").touch()
    (ph / "23BM1-1-A01-1.pisces.phased.vcf.gz").touch()
    rows, _ = run(tmp_path, "--phased-vcf-dir", str(ph))
    assert rows[0]["phased_vcf"].endswith(".vcf.gz")


def test_no_phased_column_without_the_flag(tmp_path):
    make_sample(tmp_path / "root" / "C1", "1000_23BM1-1-A01-1", "23bm1_1000")
    rows, _ = run(tmp_path)
    assert list(rows[0]) == ["group", "subject_id", "sample_id", "folder_location"]


def test_cohort_folder_layout_only_top_level_sample_folders(tmp_path):
    # Real layout of Cohort_sep_2023_dec_2024: numbered sample folders next to Excluded/,
    # Fused_variants_part1/ (which may hold sample-like folders) and loose xlsx/csv/txt files
    root = tmp_path / "root"
    make_sample(root, "998_23BM004941-1-A01-2", "23bm004941_998")
    make_sample(root, "99_23BG000039-1-A01-19", "23bg000039_99")
    make_sample(root / "Excluded", "1002_23BM3-1-A01-1", "23bm3_1002")
    make_sample(root / "Fused_variants_part1", "1003_23BM4-1-A01-1", "23bm4_1003")
    for name in ("combined_sample_qc.csv", "Linking_file_cohort.txt", "Ampliseq_focus_patients_screening.xlsx"):
        (root / name).touch()
    rows, res = run(tmp_path)
    assert [(r["group"], r["sample_id"]) for r in rows] == [("root", "23bm004941_998"), ("root", "23bg000039_99")]
    assert "Ignored folders (not sample folders): Excluded, Fused_variants_part1" in res.stdout


def test_incomplete_sample_folder_reported_and_plain_vcf_accepted(tmp_path):
    root = tmp_path / "root"
    make_sample(root, "1000_23BM1-1-A01-1", "23bm1_1000")
    plain = root / "1001_23BM2-1-A01-1"           # uncompressed Pisces VCF, as the pipeline accepts
    plain.mkdir()
    (plain / "23bm2_1001-basespace-pisces.final.vcf").touch()
    (plain / "analysis_1_export.tsv").touch()
    no_vcf = root / "1002_23BM3-1-A01-1"           # export TSV only
    no_vcf.mkdir()
    (no_vcf / "analysis_2_export.tsv").touch()
    rows, res = run(tmp_path)
    assert [r["sample_id"] for r in rows] == ["23bm1_1000", "23bm2_1001"]
    assert "root/1002_23BM3-1-A01-1: missing *-basespace-pisces.final.vcf[.gz]" in res.stderr
    assert "no sample directories" not in res.stderr


def test_root_of_cohorts_skips_excluded_and_non_sample_folders(tmp_path):
    root = tmp_path / "root"
    make_sample(root / "Cohort_A", "1000_23BM1-1-A01-1", "23bm1_1000")
    make_sample(root / "Cohort_B", "1001_23BM2-1-A01-1", "23bm2_1001")
    make_sample(root / "excluded", "1002_23BM3-1-A01-1", "23bm3_1002")
    (root / "reports").mkdir()
    rows, res = run(tmp_path)
    assert [(r["group"], r["sample_id"]) for r in rows] == [("Cohort_A", "23bm1_1000"), ("Cohort_B", "23bm2_1001")]
    assert "Ignored folders (not sample folders): excluded, reports" in res.stdout


def test_fused_vcf_column_matched_like_phased_vcf(tmp_path):
    cohort = tmp_path / "root" / "C1"
    make_sample(cohort, "1000_23BM1-1-A01-1", "23bm1_1000")
    make_sample(cohort, "1001_23BM2-1-A01-1", "23bm2_1001")
    make_sample(cohort, "1002_23BM3-1-A01-1", "23bm3_1002")
    vcfs = tmp_path / "vcfs"  # one folder may hold both kinds: the phased pattern ignores fused names
    vcfs.mkdir()
    (vcfs / "23BM1-1-A01-1.pisces.phased.vcf").touch()
    (vcfs / "23BM1-1-A01-1.pisces.phased.snpeff.fused.vcf").touch()
    (vcfs / "23BM2-1-A01-1.pisces.phased.snpeff.fused.vcf.gz").touch()  # no phased VCF
    (vcfs / "ORPHAN.pisces.phased.snpeff.fused.vcf").touch()

    rows, res = run(tmp_path, "--phased-vcf-dir", str(vcfs), "--fused-vcf-dir", str(vcfs))
    got = {r["sample_id"]: (Path(r["phased_vcf"]).name if r["phased_vcf"] else "",
                            Path(r["fused_vcf"]).name if r["fused_vcf"] else "") for r in rows}
    assert got == {
        "23bm1_1000": ("23BM1-1-A01-1.pisces.phased.vcf", "23BM1-1-A01-1.pisces.phased.snpeff.fused.vcf"),
        "23bm2_1001": ("", "23BM2-1-A01-1.pisces.phased.snpeff.fused.vcf.gz"),
        "23bm3_1002": ("", ""),
    }
    assert "Fused VCFs: 2/3 sample(s) matched" in res.stdout
    assert "no fused VCF for: 1002_23BM3-1-A01-1" in res.stderr
    assert "fused VCF(s) matching no sample: ORPHAN.pisces.phased.snpeff.fused.vcf" in res.stderr
    assert "fused VCF without a phased VCF (the pipeline stops on these rows): 1001_23BM2-1-A01-1" in res.stderr

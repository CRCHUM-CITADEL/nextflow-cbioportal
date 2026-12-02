"""Tests for bin/generate_samplesheet.py (--phased-vcf-dir)."""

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


def test_sample_folders_next_to_an_excluded_folder(tmp_path):
    # Real layout: Cohort_x/ holds the sample folders and an excluded/ folder side by side
    root = tmp_path / "root"
    make_sample(root, "1000_23BM1-1-A01-1", "23bm1_1000")
    make_sample(root, "1001_23BM2-1-A01-1", "23bm2_1001")
    make_sample(root / "excluded", "1002_23BM3-1-A01-1", "23bm3_1002")
    rows, res = run(tmp_path)
    assert [(r["group"], r["sample_id"]) for r in rows] == [("root", "23bm1_1000"), ("root", "23bm2_1001")]
    assert "Skipping folder: excluded" in res.stdout


def test_cohort_folders_and_direct_sample_folders_both_kept(tmp_path):
    root = tmp_path / "root"
    make_sample(root, "1000_23BM1-1-A01-1", "23bm1_1000")
    make_sample(root / "Cohort_B", "1001_23BM2-1-A01-1", "23bm2_1001")
    rows, _ = run(tmp_path)
    assert sorted((r["group"], r["sample_id"]) for r in rows) == [("Cohort_B", "23bm2_1001"), ("root", "23bm1_1000")]

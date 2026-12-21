"""Tests for bin/screen_samples.py."""

import csv
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).parent.parent / "bin" / "screen_samples.py"
EXCLUDE = "repeat,low_target_coverage,QC_metrics_missing,QC_metrics_not_found"
DROP_SV = "No_supporting_reads_info,No_supporting_reads_for_fusion"


def run(tmp_path, screening_text, samples, encoding="utf-8-sig"):
    screening = tmp_path / "screening.csv"
    screening.write_text(screening_text, encoding=encoding)
    sheet = tmp_path / "samplesheet.csv"
    with sheet.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["group", "subject_id", "sample_id", "folder_location"])
        for sample_id, folder in samples:
            w.writerow(["G", sample_id.split("_")[0], sample_id, f"/data/G/{folder}"])
    out = tmp_path / "screening.tsv"
    res = subprocess.run([sys.executable, str(SCRIPT), str(screening), str(sheet), "--exclude-reasons", EXCLUDE,
                          "--drop-fusion-reasons", DROP_SV, "--out", str(out)], capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    with out.open() as fh:
        return {r["sample_id"]: r for r in csv.DictReader(fh, delimiter="\t")}, res


HEADER = "sample_id;status;exclude_reasons;rna_inconclusive;case_id;notes\r\n"


def test_actions_by_reason_not_status(tmp_path):
    text = HEADER + (
        "23BM1-1-A01-1;EXCLUDE;repeat;;23BM1;\r\n"
        "23BM2-1-A01-1;EXCLUDE;low_target_coverage;yes;;\r\n"
        "23BM3-1-A01-1;EXCLUDE;No_supporting_reads_info;yes;;\r\n"
        "23BM4-1-A01-1;EXCLUDE;repeat|No_supporting_reads_info;;;\r\n"
        "23BM5-1-A01-1;INCLUDE;;yes;;\r\n"
        "23BM6-1-A01-1;EXCLUDE;qc_metrics_missing;;;\r\n"
        "UNMATCHED-1;EXCLUDE;repeat;;;\r\n"
    )
    samples = [(f"23bm{i}_100{i}", f"100{i}_23BM{i}-1-A01-1") for i in range(1, 8)]
    rows, res = run(tmp_path, text, samples)
    got = {k: (r["action"], r["rna_bad"]) for k, r in rows.items()}
    assert got == {
        "23bm1_1001": ("exclude", "false"),
        "23bm2_1002": ("exclude", "true"),
        "23bm3_1003": ("drop_fusions", "true"),   # status EXCLUDE, but the reason only drops fusions
        "23bm4_1004": ("exclude", "false"),       # exclude wins over drop_fusions
        "23bm5_1005": ("keep", "true"),
        "23bm6_1006": ("exclude", "false"),       # reasons are case-insensitive
        "23bm7_1007": ("keep", "false"),          # not in the screening file
    }
    assert rows["23bm4_1004"]["reasons"] == "repeat|No_supporting_reads_info"
    assert rows["23bm1_1001"]["matched_name"] == "23BM1-1-A01-1"
    assert "1/7 screening rows match no samplesheet sample" in res.stderr


def test_matches_sample_id_and_whole_folder_name(tmp_path):
    text = HEADER + "23bm1_1001;EXCLUDE;repeat;;;\r\n1002_23BM2-1-A01-1;EXCLUDE;No_supporting_reads_for_fusion;;;\r\n"
    rows, _ = run(tmp_path, text, [("23bm1_1001", "1001_23BM1-1-A01-1"), ("23bm2_1002", "1002_23BM2-1-A01-1")])
    assert rows["23bm1_1001"]["action"] == "exclude"
    assert rows["23bm2_1002"]["action"] == "drop_fusions"


def test_unknown_reason_warns_and_keeps(tmp_path):
    rows, res = run(tmp_path, HEADER + "23BM1-1-A01-1;EXCLUDE;mystery;;;\r\n", [("23bm1_1001", "1001_23BM1-1-A01-1")])
    assert rows["23bm1_1001"]["action"] == "keep"
    assert "mystery" in res.stderr


def test_missing_column_fails(tmp_path):
    screening = tmp_path / "s.csv"
    screening.write_text("sample_id;status\r\nX;EXCLUDE\r\n")
    sheet = tmp_path / "ss.csv"
    sheet.write_text("group,subject_id,sample_id,folder_location\nG,x,x_1,/d/1_X\n")
    res = subprocess.run([sys.executable, str(SCRIPT), str(screening), str(sheet)], capture_output=True, text=True)
    assert res.returncode != 0
    assert "exclude_reasons" in res.stderr


def test_bad_rna_reason_keeps_sample_and_marks_rna(tmp_path):
    text = HEADER + "23BM1-1-A01-1;EXCLUDE;bad_rna;;;\r\n23BM2-1-A01-1;EXCLUDE;Bad_RNA|No_supporting_reads_info;;;\r\n"
    rows, res = run(tmp_path, text, [("23bm1_1001", "1001_23BM1-1-A01-1"), ("23bm2_1002", "1002_23BM2-1-A01-1")])
    assert (rows["23bm1_1001"]["action"], rows["23bm1_1001"]["rna_bad"]) == ("keep", "true")
    assert (rows["23bm2_1002"]["action"], rows["23bm2_1002"]["rna_bad"]) == ("drop_fusions", "true")
    assert "WARNING" not in res.stderr

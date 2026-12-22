"""Tests for bin/filter_linking.py."""

import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).parent.parent / "bin" / "filter_linking.py"
HEADER = "sample_id\tdeanon_sample_id\tdeanon_patient_id"


def run(tmp_path, runs, linking_rows):
    pairs = tmp_path / "pairs.txt"
    pairs.write_text("".join("\t".join(r) + "\n" for r in runs))
    linking = tmp_path / "linking.txt"
    linking.write_text(HEADER + "\n" + "".join(row + "\n" for row in linking_rows))
    out = tmp_path / "linking_filtered.txt"
    res = subprocess.run([sys.executable, str(SCRIPT), str(pairs), str(linking), "--out", str(out)],
                         capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    return out.read_text().splitlines(), res.stderr


def test_bare_accessions_rep_in_run_order(tmp_path):
    lines, _ = run(tmp_path, [("SUBJ_A", "subj_a_1234", "1234_SUBJ_A-1-A01-1"), ("SUBJ_B", "subj_b_7", ""),
                              ("SUBJ_A", "subj_a_998", "998_SUBJ_A-1-A02-1"), ("SUBJ_D", "subj_d_3", "")],
                   ["SUBJ_A\tREAL_A_01\tPAT_A", "SUBJ_B\tREAL_B_01\tPAT_B", "SUBJ_C\tREAL_C_01\tPAT_C",
                    "subj_d\tREAL_D_01\tPAT_D"])
    assert lines == [HEADER, "subj_a_998\tREAL_A_01_rep1\tPAT_A", "subj_a_1234\tREAL_A_01_rep2\tPAT_A",
                     "subj_b_7\tREAL_B_01\tPAT_B", "subj_d_3\tREAL_D_01\tPAT_D"]


def test_run_name_key_links_every_run_of_its_accession(tmp_path):
    # Real case (2026-12-22): only AC01-5 is in the linking file, all 3 runs belong to P3226
    lines, err = run(tmp_path, [("23BM003644", "23bm003644_522", "522_23BM003644-1-AC01-5"),
                                ("23BM003644", "23bm003644_523", "523_23BM003644-1-AB01-5"),
                                ("23BM003644", "23bm003644_217", "217_23BM003644-A01"),
                                ("23BM004967", "23bm004967_1000", "1000_23BM004967-1-A01-1")],
                     ["23BM003644-1-AC01-5\tP3226_T1_B1\tP3226", "23BM004967\tP1000_T1_B1\tP1000"])
    assert lines == [HEADER, "23bm003644_217\tP3226_T1_B1_rep1\tP3226", "23bm003644_522\tP3226_T1_B1_rep2\tP3226",
                     "23bm003644_523\tP3226_T1_B1_rep3\tP3226", "23bm004967_1000\tP1000_T1_B1\tP1000"]
    assert "1 linked by run name, 3 by accession, 0 unlinked" in err
    assert "WARNING" not in err


def test_single_run_name_key_keeps_plain_id(tmp_path):
    lines, _ = run(tmp_path, [("23BM000001", "23bm000001_5", "5_23BM000001-A01")],
                   ["23bm000001-a01\tP1_T1_B1\tP1"])
    assert lines == [HEADER, "23bm000001_5\tP1_T1_B1\tP1"]


def test_run_name_rows_with_their_own_ids_stay_separate(tmp_path):
    lines, err = run(tmp_path, [("ACC2", "acc2_10", "10_ACC2-1-A01-1"), ("ACC2", "acc2_11", "11_ACC2-1-A02-1")],
                     ["ACC2-1-A01-1\tX_T1_B1\tX", "ACC2-1-A02-1\tX_T1_B2\tX"])
    assert lines == [HEADER, "acc2_10\tX_T1_B1\tX", "acc2_11\tX_T1_B2\tX"]
    assert "2 linked by run name" in err
    assert "WARNING" not in err


def test_ambiguous_accession_prefers_bare_row_and_warns(tmp_path):
    runs = [("ACC3", "acc3_1", "1_ACC3-1-A01-1"), ("ACC3", "acc3_2", "2_ACC3-A01")]
    lines, err = run(tmp_path, runs, ["ACC3-1-A01-1\tY_T1_B1\tY", "ACC3\tY_T1_B9\tY"])
    assert lines == [HEADER, "acc3_1\tY_T1_B1\tY", "acc3_2\tY_T1_B9\tY"]
    assert "WARNING" in err and "ACC3" in err
    lines, _ = run(tmp_path, runs, ["ACC3-1-A05-1\tY_T1_B5\tY", "ACC3-1-A06-1\tY_T1_B6\tY"])
    assert lines == [HEADER, "acc3_1\tY_T1_B5_rep1\tY", "acc3_2\tY_T1_B5_rep2\tY"]


def test_unlinked_run_left_out(tmp_path):
    lines, err = run(tmp_path, [("ACC4", "acc4_1", "1_ACC4-A01"), ("ACC9", "acc9_1", "1_ACC9-A01")],
                     ["ACC4\tZ_T1_B1\tZ", "ACC99-A01\tW_T1_B1\tW"])
    assert lines == [HEADER, "acc4_1\tZ_T1_B1\tZ"]
    assert "1 unlinked" in err


def test_two_column_pairs_still_read(tmp_path):
    lines, _ = run(tmp_path, [("SUBJ_A", "subj_a_1")], ["SUBJ_A\tREAL_A_01\tPAT_A"])
    assert lines == [HEADER, "subj_a_1\tREAL_A_01\tPAT_A"]

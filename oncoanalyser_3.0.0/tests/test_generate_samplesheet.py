"""Tests for bin/generate_samplesheet.py."""

import csv
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).parent.parent / "bin" / "generate_samplesheet.py"

REGISTRATIONS = """\
program_id,sample_type,specimen_tissue_source,specimen_type,submitter_donor_id,submitter_sample_id,submitter_specimen_id,tumour_normal_designation
P,Total DNA,Solid tissue,Normal,MoHQ-CM-47-11,MoHQ-CM-47-11-641302-1FDN,MoHQ-CM-47-11-641302,Normal
P,Total DNA,Solid tissue,Primary tumour,MoHQ-CM-47-11,MoHQ-CM-47-11-641311-1FDT,MoHQ-CM-47-11-641311,Tumour
P,Total RNA,Solid tissue,Primary tumour,MoHQ-CM-47-11,MoHQ-CM-47-11-641311-1FRT,MoHQ-CM-47-11-641311,Tumour
P,Total DNA,Solid tissue,Primary tumour,MoHQ-CM-47-51,MoHQ-CM-47-51-643158-1FDT,MoHQ-CM-47-51-643158,Tumour
P,Total DNA,Solid tissue,Primary tumour,MoHQ-CM-47-51,MoHQ-CM-47-51-643159-2FDT,MoHQ-CM-47-51-643159,Tumour
P,Total DNA,Solid tissue,Normal,MoHQ-CM-47-60,MoHQ-CM-47-60-650000-1FDN,MoHQ-CM-47-60-650000,Normal
"""


def run(args):
    return subprocess.run([sys.executable, str(SCRIPT)] + args, capture_output=True, text=True)


def make_input(tmp_path, subjects):
    d = tmp_path / "oncoanalyser"
    for s in subjects:
        (d / f"{s}_WGTS").mkdir(parents=True)
    return d


def read_rows(path):
    with open(path, newline="") as fh:
        return {row["subject_id"]: row for row in csv.DictReader(fh)}


def test_without_registrations_sample_id_is_subject_t(tmp_path):
    d = make_input(tmp_path, ["MoHQ-CM-47-11"])
    out = tmp_path / "s.csv"
    result = run([str(d), "-o", str(out)])
    assert result.returncode == 0, result.stderr
    row = read_rows(out)["MoHQ-CM-47-11"]
    assert (row["group"], row["sample_id"]) == ("MoHQ-CM-47", "MoHQ-CM-47-11-T")
    assert "WARNING" not in result.stderr


def test_registrations_fill_single_dna_tumour(tmp_path):
    d = make_input(tmp_path, ["MoHQ-CM-47-11"])
    regs = tmp_path / "sample_registrations.csv"
    regs.write_text(REGISTRATIONS)
    out = tmp_path / "s.csv"
    result = run([str(d), "-o", str(out), "--sample_registrations", str(regs)])
    assert result.returncode == 0, result.stderr
    # The DNA tumour, not the normal or the RNA sample
    assert read_rows(out)["MoHQ-CM-47-11"]["sample_id"] == "MoHQ-CM-47-11-641311-1FDT"
    assert "WARNING" not in result.stderr


def test_ambiguous_or_missing_tumour_keeps_placeholder_and_warns(tmp_path):
    d = make_input(tmp_path, ["MoHQ-CM-47-11", "MoHQ-CM-47-51", "MoHQ-CM-47-60", "MoHQ-CM-47-99"])
    regs = tmp_path / "sample_registrations.csv"
    regs.write_text(REGISTRATIONS)
    out = tmp_path / "s.csv"
    result = run([str(d), "-o", str(out), "--sample_registrations", str(regs)])
    assert result.returncode == 0, result.stderr
    rows = read_rows(out)
    assert rows["MoHQ-CM-47-11"]["sample_id"] == "MoHQ-CM-47-11-641311-1FDT"
    # Two DNA tumours: which one the folder holds is unknown, so it is left for the user
    assert rows["MoHQ-CM-47-51"]["sample_id"] == "MoHQ-CM-47-51-T"
    assert "MoHQ-CM-47-51: several DNA tumours registered (MoHQ-CM-47-51-643158-1FDT, MoHQ-CM-47-51-643159-2FDT)" in result.stderr
    # Only a normal, or not registered at all
    assert rows["MoHQ-CM-47-60"]["sample_id"] == "MoHQ-CM-47-60-T"
    assert rows["MoHQ-CM-47-99"]["sample_id"] == "MoHQ-CM-47-99-T"
    assert "MoHQ-CM-47-60: no Total DNA tumour registered" in result.stderr
    assert "WARNING: 3 subject(s) kept sample_id" in result.stderr


def test_registrations_missing_column_fails(tmp_path):
    d = make_input(tmp_path, ["MoHQ-CM-47-11"])
    regs = tmp_path / "sample_registrations.csv"
    regs.write_text("submitter_donor_id,submitter_sample_id\nMoHQ-CM-47-11,X\n")
    result = run([str(d), "-o", str(tmp_path / "s.csv"), "--sample_registrations", str(regs)])
    assert result.returncode != 0
    assert "lacks column(s): sample_type, tumour_normal_designation" in result.stderr

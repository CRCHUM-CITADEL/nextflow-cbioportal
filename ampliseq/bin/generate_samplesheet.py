#!/usr/bin/env python3
"""
Generate a samplesheet.csv for the ampliseq-cbioportal pipeline.

Usage:
    python3 generate_samplesheet.py <input_dir> [--output samplesheet.csv] [--phased-vcf-dir DIR]
                                    [--fused-vcf-dir DIR]

Arguments:
    input_dir   Root directory containing one or more cohort subdirectories.
                Each cohort subdirectory contains per-sample folders.
    --phased-vcf-dir
                Folder of WhatsHap-phased Pisces VCFs (<name>.pisces.phased.vcf[.gz]). Adds a
                phased_vcf column: the VCF whose <name> (case-insensitive) is the sample folder
                name without its leading `<digits>_`, the folder name, or the sample_id; empty
                when none matches.
    --fused-vcf-dir
                Folder of SnpEff-annotated fused VCFs (<name>.pisces.phased.snpeff.fused.vcf[.gz]).
                Adds a fused_vcf column, matched like phased_vcf. The pipeline needs phased_vcf on
                every row with a fused_vcf (a missing one is warned about here).

If input_dir holds sample folders directly, it is the cohort (group = its name) and only those
folders are read; other subfolders (Excluded, Fused_variants_*, ...) and loose files are ignored.
Otherwise each subfolder holding sample folders is a cohort (group = its name), except one named
`excluded` (any case). A sample folder is one holding a Pisces VCF or an analysis export TSV;
one missing either is skipped and listed at the end.
The subject_id is the sample_id up to its first `_`.
The sample_id is the prefix before `-basespace-` in the pisces VCF filename.

Required files per sample folder:
    - *-basespace-pisces.final.vcf[.gz]
    - analysis_*_export.tsv
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

from sample_ids import strip_folder_prefix


PISCES_PATTERN = re.compile(r"^(.+)-basespace-pisces\.final\.vcf(\.gz)?$", re.IGNORECASE)
TSV_PATTERN = re.compile(r"^analysis_.+_export\.tsv$", re.IGNORECASE)
SKIP_DIRS = {"excluded"}  # folder names never read as cohorts (case-insensitive)
PHASED_PATTERN = re.compile(r"^(.+)\.pisces\.phased\.vcf(\.gz)?$", re.IGNORECASE)
FUSED_PATTERN = re.compile(r"^(.+)\.pisces\.phased\.snpeff\.fused\.vcf(\.gz)?$", re.IGNORECASE)


def list_dir(path: Path) -> list[Path]:
    """Sorted entries of a directory; [] with a warning when it cannot be read."""
    try:
        return sorted(path.iterdir())
    except OSError as e:
        print(f"  WARNING: cannot read '{path}': {e.strerror}", file=sys.stderr)
        return []


def index_phased_vcfs(phased_dir: Path, pattern: re.Pattern = PHASED_PATTERN) -> dict[str, Path]:
    """Return {UPPER name: path} for every file of phased_dir matching pattern (.vcf.gz wins)."""
    index = {}
    for f in list_dir(phased_dir):
        m = pattern.match(f.name)
        if m and f.is_file() and (m.group(1).upper() not in index or m.group(2)):
            index[m.group(1).upper()] = f.resolve()
    return index


def find_phased_vcf(index: dict[str, Path], folder: str, sample_id: str) -> Path | None:
    """Phased VCF for a sample: folder name without digits_, then folder name, then sample_id."""
    for name in (strip_folder_prefix(folder), folder, sample_id):
        if name.upper() in index:
            return index[name.upper()]
    return None


def find_pisces_vcf(files: list[Path]) -> tuple[str, Path] | None:
    """(sample_id, path) of the *-basespace-pisces.final.vcf[.gz] among files (.vcf.gz first), or None."""
    hits = [(m, f) for f in files if f.is_file() for m in [PISCES_PATTERN.match(f.name)] if m]
    hits.sort(key=lambda h: h[0].group(2) is None)
    return (hits[0][0].group(1), hits[0][1]) if hits else None


def find_tsv(files: list[Path]) -> Path | None:
    """Path of the analysis_*_export.tsv among files, or None."""
    return next((f for f in files if f.is_file() and TSV_PATTERN.match(f.name)), None)


def subject_id_from_sample_id(sample_id: str) -> str:
    """Extract subject ID from sample_id (part before the first `_`).

    e.g. `25bm002356_5924` -> `25bm002356`
    """
    return sample_id.split("_", 1)[0]


def is_sample_dir(path: Path) -> bool:
    """A sample folder holds a Pisces VCF or an analysis export TSV (complete or not)."""
    if not path.is_dir():
        return False
    files = list_dir(path)
    return find_pisces_vcf(files) is not None or find_tsv(files) is not None


class Report:
    """Counts and lists printed once at the end instead of one warning per folder."""

    def __init__(self):
        self.skipped = []   # (folder, missing files)
        self.ignored = []   # folders that are neither sample folders nor cohorts
        self.fused_unphased = []  # folders with a fused_vcf but no phased_vcf


class VcfColumn:
    """An optional per-sample VCF column (phased_vcf, fused_vcf): its index, matches and misses."""

    def __init__(self, column: str, label: str, folder: Path, pattern: re.Pattern):
        self.column, self.label = column, label
        self.index = index_phased_vcfs(folder, pattern)
        self.used: set[Path] = set()
        self.missing: list[str] = []
        print(f"Found {len(self.index)} {label} VCF(s) in '{folder}'")

    def fill(self, row: dict, folder: str, sample_id: str):
        vcf = find_phased_vcf(self.index, folder, sample_id)
        row[self.column] = str(vcf) if vcf else ""
        if vcf:
            self.used.add(vcf)
        else:
            self.missing.append(folder)

    def summary(self, total_rows: int):
        print(f"{self.label.capitalize()} VCFs: {total_rows - len(self.missing)}/{total_rows} sample(s) matched")
        if self.missing:
            print(f"  WARNING: no {self.label} VCF for: {', '.join(self.missing)}", file=sys.stderr)
        orphans = sorted(p.name for p in set(self.index.values()) - self.used)
        if orphans:
            print(f"  WARNING: {self.label} VCF(s) matching no sample: {', '.join(orphans)}", file=sys.stderr)


def process_cohort(cohort_dir: Path, group: str, writer: csv.DictWriter, columns: list[VcfColumn] = (),
                   report: Report | None = None) -> int:
    """Write a row for every complete sample folder directly in cohort_dir. Returns rows written.

    Incomplete sample folders go to report.skipped; each of columns fills its VCF column and records
    matches/misses. A row with a fused_vcf but no phased_vcf goes to report.fused_unphased."""
    report = report or Report()
    rows_written = 0
    for sample_dir in (d for d in list_dir(cohort_dir) if is_sample_dir(d)):
        files = list_dir(sample_dir)
        vcf_result = find_pisces_vcf(files)
        tsv_path = find_tsv(files)
        missing = []
        if vcf_result is None:
            missing.append("*-basespace-pisces.final.vcf[.gz]")
        if tsv_path is None:
            missing.append("analysis_*_export.tsv")
        if missing:
            report.skipped.append((f"{group}/{sample_dir.name}", missing))
            continue

        sample_id, _ = vcf_result
        row = {
            "group": group,
            "subject_id": subject_id_from_sample_id(sample_id),
            "sample_id": sample_id,
            "folder_location": str(sample_dir),
        }
        for column in columns:
            column.fill(row, sample_dir.name, sample_id)
        if row.get("fused_vcf") and not row.get("phased_vcf"):
            report.fused_unphased.append(sample_dir.name)
        writer.writerow(row)
        rows_written += 1

    return rows_written


def main():
    parser = argparse.ArgumentParser(
        description="Generate samplesheet.csv for the ampliseq-cbioportal pipeline."
    )
    parser.add_argument("input_dir", help="Root directory containing cohort subdirectories")
    parser.add_argument(
        "--output", "-o", default="samplesheet.csv", help="Output CSV file (default: samplesheet.csv)"
    )
    parser.add_argument(
        "--phased-vcf-dir", help="Folder of WhatsHap-phased Pisces VCFs; adds the phased_vcf column"
    )
    parser.add_argument(
        "--fused-vcf-dir", help="Folder of SnpEff-annotated fused VCFs; adds the fused_vcf column"
    )
    args = parser.parse_args()

    input_dir = Path(args.input_dir).resolve()
    if not input_dir.is_dir():
        print(f"ERROR: '{input_dir}' is not a directory", file=sys.stderr)
        sys.exit(1)

    output_path = Path(args.output)
    fieldnames = ["group", "subject_id", "sample_id", "folder_location"]
    columns = []
    for column, label, folder, pattern in (("phased_vcf", "phased", args.phased_vcf_dir, PHASED_PATTERN),
                                           ("fused_vcf", "fused", args.fused_vcf_dir, FUSED_PATTERN)):
        if not folder:
            continue
        folder = Path(folder).resolve()
        if not folder.is_dir():
            print(f"ERROR: '{folder}' is not a directory", file=sys.stderr)
            sys.exit(1)
        columns.append(VcfColumn(column, label, folder, pattern))
        fieldnames.append(column)
    total_rows = 0

    with output_path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()

        # If input_dir holds sample folders it IS the cohort: only those are read, and every other
        # subfolder (Excluded, Fused_variants_*, reports, ...) is ignored. Otherwise each subfolder
        # holding sample folders is a cohort (`excluded` never is). Loose files are never read.
        report = Report()
        subdirs = [d for d in list_dir(input_dir) if d.is_dir() and not d.name.startswith(".")]
        direct_samples = [d for d in subdirs if is_sample_dir(d)]
        if direct_samples:
            group = input_dir.name
            print(f"Processing cohort: {group}")
            n = process_cohort(input_dir, group, writer, columns, report)
            print(f"  -> {n} sample(s) added")
            total_rows += n
            report.ignored = [d.name for d in subdirs if d not in direct_samples]
        else:
            for d in subdirs:
                if d.name.lower() in SKIP_DIRS or not any(is_sample_dir(x) for x in list_dir(d)):
                    report.ignored.append(d.name)
                    continue
                print(f"Processing cohort: {d.name}")
                n = process_cohort(d, d.name, writer, columns, report)
                print(f"  -> {n} sample(s) added")
                total_rows += n
        if not total_rows and not report.skipped:
            print(f"WARNING: no sample folders found under '{input_dir}'", file=sys.stderr)

    print(f"\nWrote {total_rows} row(s) to '{output_path}'")
    if report.ignored:
        print(f"Ignored folders (not sample folders): {', '.join(report.ignored)}")
    if report.skipped:
        print(f"  WARNING: {len(report.skipped)} incomplete sample folder(s) skipped:", file=sys.stderr)
        for folder, missing in report.skipped:
            print(f"    {folder}: missing {', '.join(missing)}", file=sys.stderr)
    for column in columns:
        column.summary(total_rows)
    if report.fused_unphased:
        print(f"  WARNING: fused VCF without a phased VCF (the pipeline stops on these rows): "
              f"{', '.join(report.fused_unphased)}", file=sys.stderr)


if __name__ == "__main__":
    main()

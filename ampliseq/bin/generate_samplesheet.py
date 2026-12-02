#!/usr/bin/env python3
"""
Generate a samplesheet.csv for the ampliseq-cbioportal pipeline.

Usage:
    python3 generate_samplesheet.py <input_dir> [--output samplesheet.csv] [--phased-vcf-dir DIR]

Arguments:
    input_dir   Root directory containing one or more cohort subdirectories.
                Each cohort subdirectory contains per-sample folders.
    --phased-vcf-dir
                Folder of WhatsHap-phased Pisces VCFs (<name>.pisces.phased.vcf[.gz]). Adds a
                phased_vcf column: the VCF whose <name> (case-insensitive) is the sample folder
                name without its leading `<digits>_`, the folder name, or the sample_id; empty
                when none matches.

The cohort subdirectory name becomes the `group` column. Sample folders sitting directly in
input_dir are included too, with input_dir's name as their group, even when input_dir also has
cohort subdirectories. A subdirectory named `excluded` (any case) is skipped.
The subject_id is derived from the sample folder name (part after the first `_`).
The sample_id is the prefix before `-basespace-` in the pisces VCF filename.

Required files per sample folder:
    - *-basespace-pisces.final.vcf.gz
    - analysis_*_export.tsv
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

from sample_ids import strip_folder_prefix


PISCES_PATTERN = re.compile(r"^(.+)-basespace-pisces\.final\.vcf\.gz$", re.IGNORECASE)
TSV_PATTERN = re.compile(r"^analysis_.+_export\.tsv$", re.IGNORECASE)
SKIP_DIRS = {"excluded"}  # folder names never read as cohorts (case-insensitive)
PHASED_PATTERN = re.compile(r"^(.+)\.pisces\.phased\.vcf(\.gz)?$", re.IGNORECASE)


def index_phased_vcfs(phased_dir: Path) -> dict[str, Path]:
    """Return {UPPER name: path} for every <name>.pisces.phased.vcf[.gz] in phased_dir (.vcf.gz wins)."""
    index = {}
    for f in sorted(phased_dir.iterdir()):
        m = PHASED_PATTERN.match(f.name)
        if m and f.is_file() and (m.group(1).upper() not in index or m.group(2)):
            index[m.group(1).upper()] = f.resolve()
    return index


def find_phased_vcf(index: dict[str, Path], folder: str, sample_id: str) -> Path | None:
    """Phased VCF for a sample: folder name without digits_, then folder name, then sample_id."""
    for name in (strip_folder_prefix(folder), folder, sample_id):
        if name.upper() in index:
            return index[name.upper()]
    return None


def find_pisces_vcf(sample_dir: Path) -> tuple[str, Path] | None:
    """Return (sample_id, vcf_path) from *-basespace-pisces.final.vcf.gz, or None."""
    for f in sample_dir.iterdir():
        m = PISCES_PATTERN.match(f.name)
        if m:
            return m.group(1), f
    return None


def find_tsv(sample_dir: Path) -> Path | None:
    """Return path to analysis_*_export.tsv, or None."""
    for f in sample_dir.iterdir():
        if TSV_PATTERN.match(f.name):
            return f
    return None


def subject_id_from_sample_id(sample_id: str) -> str:
    """Extract subject ID from sample_id (part before the first `_`).

    e.g. `25bm002356_5924` -> `25bm002356`
    """
    return sample_id.split("_", 1)[0]


def is_sample_dir(path: Path) -> bool:
    """Return True if the directory looks like a sample folder (contains a pisces VCF)."""
    return path.is_dir() and any(PISCES_PATTERN.match(f.name) for f in path.iterdir())


def process_cohort(cohort_dir: Path, group: str, writer: csv.DictWriter, phased: dict | None = None,
                   phased_used: set | None = None, phased_missing: list | None = None) -> int:
    """Process all sample subdirectories within a cohort directory. Returns number of rows written.

    With phased (index_phased_vcfs), fills the phased_vcf column and records matches/misses."""
    rows_written = 0
    sample_dirs = sorted(d for d in cohort_dir.iterdir() if is_sample_dir(d))

    if not sample_dirs:
        print(f"  WARNING: no sample directories found in '{cohort_dir.name}'", file=sys.stderr)
        return 0

    for sample_dir in sample_dirs:
        vcf_result = find_pisces_vcf(sample_dir)
        tsv_path = find_tsv(sample_dir)
        missing = []

        if vcf_result is None:
            missing.append("*-basespace-pisces.final.vcf.gz")
        if tsv_path is None:
            missing.append("analysis_*_export.tsv")

        if missing:
            print(
                f"  SKIP {sample_dir.name}: missing {', '.join(missing)}",
                file=sys.stderr,
            )
            continue

        sample_id, _ = vcf_result
        subject_id = subject_id_from_sample_id(sample_id)

        row = {
            "group": group,
            "subject_id": subject_id,
            "sample_id": sample_id,
            "folder_location": str(sample_dir),
        }
        if phased is not None:
            vcf = find_phased_vcf(phased, sample_dir.name, sample_id)
            row["phased_vcf"] = str(vcf) if vcf else ""
            if vcf:
                phased_used.add(vcf)
            else:
                phased_missing.append(sample_dir.name)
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
    args = parser.parse_args()

    input_dir = Path(args.input_dir).resolve()
    if not input_dir.is_dir():
        print(f"ERROR: '{input_dir}' is not a directory", file=sys.stderr)
        sys.exit(1)

    output_path = Path(args.output)
    fieldnames = ["group", "subject_id", "sample_id", "folder_location"]
    phased, phased_used, phased_missing = None, set(), []
    if args.phased_vcf_dir:
        phased_dir = Path(args.phased_vcf_dir).resolve()
        if not phased_dir.is_dir():
            print(f"ERROR: '{phased_dir}' is not a directory", file=sys.stderr)
            sys.exit(1)
        phased = index_phased_vcfs(phased_dir)
        fieldnames.append("phased_vcf")
        print(f"Found {len(phased)} phased VCF(s) in '{phased_dir}'")
    total_rows = 0

    with output_path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()

        # Sample dirs directly in input_dir form a cohort named after input_dir; every other
        # subdirectory is a cohort dir, except skipped ones (e.g. a folder of excluded samples).
        subdirs = sorted(d for d in input_dir.iterdir() if d.is_dir())
        direct_samples = [d for d in subdirs if is_sample_dir(d)]
        skipped = [d for d in subdirs if d not in direct_samples and d.name.lower() in SKIP_DIRS]
        cohort_dirs = [d for d in subdirs if d not in direct_samples and d not in skipped]

        for d in skipped:
            print(f"Skipping folder: {d.name}")
        if direct_samples:
            group = input_dir.name
            print(f"Processing cohort: {group} (sample folders directly in input_dir)")
            n = process_cohort(input_dir, group, writer, phased, phased_used, phased_missing)
            print(f"  -> {n} sample(s) added")
            total_rows += n
        for cohort_dir in cohort_dirs:
            group = cohort_dir.name
            print(f"Processing cohort: {group}")
            n = process_cohort(cohort_dir, group, writer, phased, phased_used, phased_missing)
            print(f"  -> {n} sample(s) added")
            total_rows += n
        if not direct_samples and not cohort_dirs:
            print(f"WARNING: no cohort or sample directories found under '{input_dir}'", file=sys.stderr)

    print(f"\nWrote {total_rows} row(s) to '{output_path}'")
    if phased is not None:
        print(f"Phased VCFs: {total_rows - len(phased_missing)}/{total_rows} sample(s) matched")
        if phased_missing:
            print(f"  WARNING: no phased VCF for: {', '.join(phased_missing)}", file=sys.stderr)
        orphans = sorted(p.name for p in set(phased.values()) - phased_used)
        if orphans:
            print(f"  WARNING: phased VCF(s) matching no sample: {', '.join(orphans)}", file=sys.stderr)


if __name__ == "__main__":
    main()

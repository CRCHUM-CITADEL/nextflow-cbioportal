#!/usr/bin/env python3
"""Generate an nf-core CSV samplesheet from a directory of sample folders."""

import argparse
import csv
import os
import sys

REG_COLUMNS = {"sample_type", "tumour_normal_designation", "submitter_donor_id", "submitter_sample_id"}


def parse_folder_name(name):
    """Split folder name (minus trailing _WGTS) into group and subject_id."""
    stem = name[: -len("_WGTS")] if name.endswith("_WGTS") else name  # str.removesuffix needs Python 3.9
    parts = stem.rsplit("-", 1)
    if len(parts) != 2:
        sys.exit(f"ERROR: cannot parse folder name '{name}' into group-number format")
    group, _ = parts
    subject_id = stem
    return group, subject_id


def read_dna_tumours(path):
    """Donor ID -> sorted submitter_sample_ids of its Total DNA tumour registrations."""
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        missing = REG_COLUMNS - set(reader.fieldnames or [])
        if missing:
            sys.exit(f"ERROR: {path} lacks column(s): {', '.join(sorted(missing))}")
        tumours = {}
        for row in reader:
            if row["sample_type"] == "Total DNA" and row["tumour_normal_designation"] == "Tumour":
                tumours.setdefault(row["submitter_donor_id"], set()).add(row["submitter_sample_id"])
    return {donor: sorted(ids) for donor, ids in tumours.items()}


def sample_id_for(subject_id, dna_tumours):
    """The donor's one DNA tumour ID, else (<subject>-T, reason it could not be chosen)."""
    if dna_tumours is None:
        return f"{subject_id}-T", None
    ids = dna_tumours.get(subject_id, [])
    if len(ids) == 1:
        return ids[0], None
    if not ids:
        return f"{subject_id}-T", "no Total DNA tumour registered"
    return f"{subject_id}-T", f"several DNA tumours registered ({', '.join(ids)}); set the sequenced one by hand"


def main():
    parser = argparse.ArgumentParser(description="Create nf-core samplesheet CSV.")
    parser.add_argument("input_dir", help="Directory containing *_WGTS/ sample folders")
    parser.add_argument("-o", "--output", default="samplesheet.csv", help="Output CSV path (default: samplesheet.csv)")
    parser.add_argument(
        "--sample_registrations",
        help="Clinical sample_registrations.csv: sample_id becomes the donor's DNA tumour submitter_sample_id "
        "(needed for --mode both). Without it, sample_id is <subject_id>-T",
    )
    args = parser.parse_args()

    input_dir = os.path.abspath(args.input_dir)
    folders = sorted(
        d for d in os.listdir(input_dir)
        if os.path.isdir(os.path.join(input_dir, d)) and d.endswith("_WGTS")
    )

    if not folders:
        sys.exit(f"ERROR: no *_WGTS/ folders found in {input_dir}")

    dna_tumours = read_dna_tumours(args.sample_registrations) if args.sample_registrations else None
    unresolved = []

    with open(args.output, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["group", "subject_id", "sample_id", "folder"])
        for folder in folders:
            group, subject_id = parse_folder_name(folder)
            sample_id, reason = sample_id_for(subject_id, dna_tumours)
            if reason:
                unresolved.append(f"  {subject_id}: {reason}")
            writer.writerow([group, subject_id, sample_id, os.path.join(input_dir, folder)])

    print(f"Wrote {len(folders)} samples to {args.output}", file=sys.stderr)
    if unresolved:
        print(
            f"WARNING: {len(unresolved)} subject(s) kept sample_id <subject_id>-T, which --mode both rejects; "
            "edit them to the sequenced tumour's submitter_sample_id:\n" + "\n".join(unresolved),
            file=sys.stderr,
        )


if __name__ == "__main__":
    main()

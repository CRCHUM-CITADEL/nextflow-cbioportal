#!/usr/bin/env python3
"""
Apply the cohort screening file (combined sample QC CSV) to the samplesheet.

Usage: screen_samples.py <screening.csv> <samplesheet.csv> [--exclude-reasons a,b] [--drop-fusion-reasons c,d]
                         [--out screening.tsv]

Screening file: `;`-separated (`,` and tab also accepted), optional UTF-8 BOM, with columns `sample_id`,
`exclude_reasons` (`|`- or `,`-joined reason tokens) and `rna_inconclusive` (`yes` = bad RNA quality).
The reason `bad_rna` also means bad RNA quality; it never excludes the sample unless listed in --exclude-reasons.
The `status` column is ignored: what happens to a sample depends only on its reasons.

Sample matching: a screening `sample_id` (case-insensitive) matches the samplesheet sample_id, the
folder_location folder name, or that name without its leading `<digits>_` (sample_ids.sample_keys).

Output (one row per samplesheet sample, tab-separated):
  sample_id  action  rna_bad  reasons  matched_name
action = exclude (a reason in --exclude-reasons) > drop_fusions (a reason in --drop-fusion-reasons) > keep.
"""

import argparse
import csv
import os
import re
import sys

from sample_ids import sample_keys

NEEDED = ["sample_id", "exclude_reasons", "rna_inconclusive"]
RNA_BAD_REASONS = {"bad_rna"}  # reasons that only mark the RNA as bad, like rna_inconclusive = yes


def tokens(value):
    """Reason tokens of a cell or param: split on | , ; and whitespace, deduplicated, order kept."""
    out = []
    for t in re.split(r"[|,;\s]+", value or ""):
        if t and t not in out:
            out.append(t)
    return out


def read_screening(path):
    """Return {UPPER sample_id: {"name", "reasons": [..], "rna_bad": bool}}."""
    with open(path, encoding="utf-8-sig", newline="") as fh:
        text = fh.read()
    header = text.splitlines()[0] if text else ""
    delimiter = max([";", "\t", ","], key=header.count)
    reader = csv.DictReader(text.splitlines(), delimiter=delimiter)
    fields = [f.strip() for f in (reader.fieldnames or [])]
    missing = [c for c in NEEDED if c not in fields]
    if missing:
        sys.exit(f"ERROR: screening file {path} lacks column(s): {', '.join(missing)}")
    reader.fieldnames = fields

    rows = {}
    for row in reader:
        name = (row.get("sample_id") or "").strip()
        if not name:
            continue
        entry = rows.setdefault(name.upper(), {"name": name, "reasons": [], "rna_bad": False})
        for r in tokens(row.get("exclude_reasons")):
            if r not in entry["reasons"]:
                entry["reasons"].append(r)
        entry["rna_bad"] |= (row.get("rna_inconclusive") or "").strip().lower() in ("yes", "true", "1")
    return rows


def read_samplesheet(path):
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        for col in ("sample_id", "folder_location"):
            if col not in (reader.fieldnames or []):
                sys.exit(f"ERROR: samplesheet {path} lacks column: {col}")
        return [(r["sample_id"].strip(), os.path.basename((r["folder_location"] or "").rstrip("/"))) for r in reader]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("screening")
    parser.add_argument("samplesheet")
    parser.add_argument("--exclude-reasons", default="")
    parser.add_argument("--drop-fusion-reasons", default="")
    parser.add_argument("--out", default="screening.tsv")
    args = parser.parse_args()

    exclude = {t.lower() for t in tokens(args.exclude_reasons)}
    drop_fusions = {t.lower() for t in tokens(args.drop_fusion_reasons)}
    screening = read_screening(args.screening)
    samples = read_samplesheet(args.samplesheet)

    matched, unknown = set(), set()
    counts = {"exclude": 0, "drop_fusions": 0, "keep": 0}
    n_rna = 0
    with open(args.out, "w") as out:
        out.write("sample_id\taction\trna_bad\treasons\tmatched_name\n")
        for sample_id, folder in samples:
            hits = [k for k in sorted(sample_keys(sample_id, folder)) if k in screening]
            matched.update(hits)
            reasons, rna_bad = [], False
            for k in hits:
                reasons += [r for r in screening[k]["reasons"] if r not in reasons]
                rna_bad |= screening[k]["rna_bad"]
            low = {r.lower() for r in reasons}
            rna_bad |= bool(low & RNA_BAD_REASONS)
            unknown.update(r for r in reasons if r.lower() not in exclude | drop_fusions | RNA_BAD_REASONS)
            action = "exclude" if low & exclude else "drop_fusions" if low & drop_fusions else "keep"
            counts[action] += 1
            n_rna += rna_bad
            names = ",".join(screening[k]["name"] for k in hits)
            out.write(f"{sample_id}\t{action}\t{str(rna_bad).lower()}\t{'|'.join(reasons)}\t{names}\n")

    print(f"screening: {len(samples)} samples: {counts['exclude']} excluded, {counts['drop_fusions']} "
          f"fusions dropped, {counts['keep']} kept; {n_rna} with bad RNA quality; "
          f"{len(screening) - len(matched)}/{len(screening)} screening rows match no samplesheet sample",
          file=sys.stderr)
    if unknown:
        print(f"WARNING: screening reasons with no rule (ignored): {', '.join(sorted(unknown))}", file=sys.stderr)


if __name__ == "__main__":
    main()

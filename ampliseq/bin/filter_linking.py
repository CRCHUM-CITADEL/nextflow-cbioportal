#!/usr/bin/env python3
"""
Restrict the linking file to the samplesheet runs, one output row per run.

Usage: filter_linking.py <pairs.tsv> <linking_file> [--out linking_filtered.txt]

pairs.tsv (no header): subject_id, sample_id, sample folder name; one line per samplesheet run.
Linking file: tab-separated, header + sample_id, deanon_sample_id, deanon_patient_id. Its sample_id is a
bare accession (`23BM004967`) or a run name (`23BM003644-1-AC01-5`), compared case-insensitively.

Each run takes one linking row:
  1. run match: the key is the run's sample_id, folder name or folder name without `<digits>_`
  2. accession match: the key up to its first `-` is the run's subject_id (a bare accession row first,
     else the first such row in file order)
Runs of no row are left out. A row with one run keeps its deanon_sample_id; a row with several gets
`<deanon_sample_id>_rep1`, `_rep2`, ... in version order of sample_id (`_998` before `_1234`).
Output: the linking header, then `sample_id  deanon_sample_id  deanon_patient_id` rows in linking order.
"""

import argparse
import re
import sys

from sample_ids import sample_keys


def version_key(text):
    """Sort key like `sort -V`: digit runs compare as numbers."""
    return [(0, int(t), "") if t.isdigit() else (1, 0, t) for t in re.findall(r"\d+|\D+", text)]


def accession(key):
    """Linking key up to its first `-` (`23BM003644-1-AC01-5` -> `23BM003644`)."""
    return key.split("-", 1)[0]


def read_linking(path):
    """Return (header line, [(UPPER key, [fields])]) for every non-empty data row."""
    with open(path, encoding="utf-8-sig") as fh:
        lines = [line.rstrip("\r\n") for line in fh]
    rows = []
    for line in lines[1:]:
        fields = line.split("\t")
        key = fields[0].strip().upper()
        if key:
            rows.append((key, fields))
    return (lines[0] if lines else ""), rows


def read_pairs(path):
    """Return [(UPPER subject_id, sample_id, folder name)]; the folder column is optional."""
    runs = []
    with open(path) as fh:
        for line in fh:
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) >= 2 and fields[1].strip():
                folder = fields[2].strip() if len(fields) > 2 else ""
                runs.append((fields[0].strip().upper(), fields[1].strip(), folder))
    return runs


def assign(runs, rows):
    """Return ({linking row index: [sample_id]}, counts, ambiguous subjects) for the runs."""
    by_key, by_accession = {}, {}
    for i, (key, _) in enumerate(rows):
        by_key.setdefault(key, i)
        by_accession.setdefault(accession(key), []).append(i)
    groups, ambiguous = {}, set()
    counts = {"run": 0, "accession": 0, "unlinked": 0}
    for subject, sample_id, folder in runs:
        hit = next((by_key[k] for k in sorted(sample_keys(sample_id, folder)) if k in by_key), None)
        if hit is not None:
            counts["run"] += 1
        else:
            candidates = by_accession.get(subject, [])
            if not candidates:
                counts["unlinked"] += 1
                continue
            if len(candidates) > 1:
                ambiguous.add(subject)
            hit = by_key.get(subject, candidates[0])
            counts["accession"] += 1
        groups.setdefault(hit, []).append(sample_id)
    return groups, counts, ambiguous


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("pairs")
    parser.add_argument("linking_file")
    parser.add_argument("--out", default="linking_filtered.txt")
    args = parser.parse_args()

    header, rows = read_linking(args.linking_file)
    runs = read_pairs(args.pairs)
    groups, counts, ambiguous = assign(runs, rows)

    reps = 0
    with open(args.out, "w") as out:
        out.write(header + "\n")
        for i, (_, fields) in enumerate(rows):
            sample_ids = sorted(groups.get(i, []), key=version_key)
            reps += len(sample_ids) > 1
            deanon = fields[1] if len(fields) > 1 else ""
            patient = fields[2] if len(fields) > 2 else ""
            for n, sample_id in enumerate(sample_ids, 1):
                name = f"{deanon}_rep{n}" if len(sample_ids) > 1 else deanon
                out.write(f"{sample_id}\t{name}\t{patient}\n")

    print(f"FILTER_LINKING: {len(runs)} run(s): {counts['run']} linked by run name, {counts['accession']} by "
          f"accession, {counts['unlinked']} unlinked; {reps} linking row(s) with several runs got _repN sample IDs",
          file=sys.stderr)
    if ambiguous:
        print(f"WARNING: several linking rows share the accession of {', '.join(sorted(ambiguous))}; their runs "
              f"without a run-name row went to the bare accession row, else the first row", file=sys.stderr)


if __name__ == "__main__":
    main()

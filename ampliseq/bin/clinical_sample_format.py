#!/usr/bin/env python3
"""
Transform deanonymised clinical sample data to cBioPortal sample input format.
Usage: python3 clinical_sample_format.py <sample_file> [<linking_file>] [--rna-quality] [--rna-bad ID ...]

A linking deanon_sample_id `<X>_repN` (several runs of one sample, see FILTER_LINKING) gets a copy
of the sample file row of <X>.

--rna-quality adds an RNA_QUALITY column (screening file): `Bad` for the --rna-bad samples (samplesheet
sample_id, mapped through the linking file's sample_id -> deanon_sample_id), `Good` for the rest.
"""

import argparse
import os
import re

import pandas as pd

HEADER_LINES = [
    "#Patient Identifier\tSample Identifier\tCancer Type\tCancer Type Detailed\tSample Type\tPrimary Site\tMetastatic site\tTumor Purity",
    "#Patient identifier\tSample Identifier\tCancer type\tSub-type of the specified\tType of cancer sample\tPrimary site of the tumor sample\tMetastatic site of cancer sample, if applicable.\tPurity of tumor sample (%)",
    "#STRING\tSTRING\tSTRING\tSTRING\tSTRING\tSTRING\tSTRING\tSTRING",
    "#1\t1\t1\t1\t1\t1\t1\t1",
    "PATIENT_ID\tSAMPLE_ID\tCANCER_TYPE\tCANCER_TYPE_DETAILED\tSAMPLE_TYPE\tPRIMARY_SITE\tMETASTATIC_SITE\tTUMOR_PURITY",
]

def transform_value(val):
    """Return NA for Unknown/empty, else the original value."""
    if pd.isna(val) or str(val).strip().lower() == "unknown":
        return "NA"
    return val


REP = re.compile(r"^(.+)_rep\d+$")


def add_rep_rows(df, linked_ids):
    """Copy the row of <X> for each linked <X>_repN that the sample file lacks."""
    known = set(df["sample_id"])
    extra = []
    for sid in linked_ids:
        m = REP.match(sid)
        if sid not in known and m and m.group(1) in known:
            row = df[df["sample_id"] == m.group(1)].iloc[[0]].copy()
            row["sample_id"] = sid
            extra.append(row)
    return pd.concat([df] + extra, ignore_index=True) if extra else df


RNA_HEADER = ["RNA quality", "Bad when RNA aligned reads were insufficient (screening file), else Good", "STRING", "1", "RNA_QUALITY"]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("sample_file")
    parser.add_argument("linking_file", nargs="?")
    parser.add_argument("--rna-quality", action="store_true")
    parser.add_argument("--rna-bad", nargs="*", default=[])
    args = parser.parse_args()

    df = pd.read_csv(args.sample_file, sep="\t", dtype=str)

    rna_bad = set(args.rna_bad)
    if args.linking_file:
        linking = pd.read_csv(args.linking_file, sep="\t", dtype=str)
        allowed = set(linking["deanon_sample_id"])
        df = add_rep_rows(df, linking["deanon_sample_id"])
        df = df[df["sample_id"].isin(allowed)]
        rna_bad = set(linking.loc[linking["sample_id"].isin(rna_bad), "deanon_sample_id"]) | rna_bad

    out = pd.DataFrame({
        "PATIENT_ID":            df["patient_id"],
        "SAMPLE_ID":             df["sample_id"],
        "CANCER_TYPE":           df["cancer_type"].apply(transform_value),
        "CANCER_TYPE_DETAILED":  df["cancer_type_detailed"].apply(transform_value),
        "SAMPLE_TYPE":           df["sample_type"].apply(transform_value),
        "PRIMARY_SITE":          df["primary_tumor_site"].apply(transform_value),
        "METASTATIC_SITE":       df["metastatic_tumor_site"].apply(transform_value),
        "TUMOR_PURITY":          df["tumor_purity"].apply(transform_value),
    })
    header = HEADER_LINES
    if args.rna_quality:
        out["RNA_QUALITY"] = ["Bad" if s in rna_bad else "Good" for s in df["sample_id"]]
        header = [f"{line}\t{extra}" for line, extra in zip(HEADER_LINES, RNA_HEADER)]

    out_path = os.path.join(os.getcwd(), "data_clinical_sample.txt")
    with open(out_path, "w") as f:
        f.write("\n".join(header) + "\n")
        out.to_csv(f, sep="\t", index=False, header=False)

    rna_note = f", {int((out['RNA_QUALITY'] == 'Bad').sum())} with bad RNA quality" if args.rna_quality else ""
    print(f"Written: {out_path} ({len(out)} samples{rna_note})")

if __name__ == "__main__":
    main()

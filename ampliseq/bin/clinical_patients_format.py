#!/usr/bin/env python3
"""
Transform deanonymised clinical data to cBioPortal patient input format.
Usage: python3 format_clinical.py <input_file>
"""

import sys
import os
import pandas as pd

HEADER_LINES = [
    "#Patient Identifier\tMoH ID\tAge\tSex\tOverall Survival Status\tOverall Survival (Months)\tSmoking History",
    "#Patient identifier\tMarathon of Hope Identification\tAge at which the condition was first diagnosed, in years\tSex\tOverall Survival Status\tOverall survival in months since initial diagnosis\tSmoking history",
    "#STRING\tSTRING\tNUMBER\tSTRING\tSTRING\tNUMBER\tSTRING",
    "#1\t1\t1\t1\t1\t1\t1",
    "PATIENT_ID\tMOH_ID\tAGE\tSEX\tOS_STATUS\tOS_MONTHS\tSMOKING_HISTORY",
]

OS_STATUS_MAP = {"0": "0:LIVING", "1": "1:DECEASED"}

def transform_value(val):
    """Return NA for Unknown/empty, else the original value."""
    if pd.isna(val) or str(val).strip().lower() == "unknown":
        return "NA"
    return val

def main():
    if len(sys.argv) not in (2, 3):
        print(f"Usage: {sys.argv[0]} <patient_file> [<linking_file>]", file=sys.stderr)
        sys.exit(1)

    df = pd.read_csv(sys.argv[1], sep="\t", dtype=str)

    if len(sys.argv) == 3:
        linking          = pd.read_csv(sys.argv[2], sep="\t", dtype=str)
        allowed_patients = set(linking["deanon_patient_id"])
        df = df[df["patient_id"].isin(allowed_patients)]
        # cBioPortal shows every patient attribute (MoH ID included) as NA for a patient with no row here
        absent = sorted(allowed_patients - set(df["patient_id"]))
        if absent:
            print(f"WARNING: {len(absent)}/{len(allowed_patients)} linking-file patients are not in the patient file "
                  f"(all their patient attributes will be NA): {', '.join(absent[:10])}"
                  f"{' ...' if len(absent) > 10 else ''}", file=sys.stderr)

    no_moh = df["moh_id"].isna() | df["moh_id"].str.strip().isin(["", "NA", "Unknown"])
    if no_moh.any():
        print(f"WARNING: {no_moh.sum()}/{len(df)} patients have an empty or NA moh_id in the patient file",
              file=sys.stderr)

    out = pd.DataFrame({
        "PATIENT_ID":       df["patient_id"],
        "MOH_ID":           df["moh_id"],
        "AGE":              df["age"].apply(transform_value),
        "SEX":              df["sex"].apply(transform_value),
        "OS_STATUS":        df["os_status"].apply(
                                lambda v: OS_STATUS_MAP.get(str(v).strip(), "NA")
                                if str(v).strip().lower() != "unknown" else "NA"
                            ),
        "OS_MONTHS":        df["os_months"].apply(
                                lambda v: "NA" if transform_value(v) == "NA"
                                else str(v).replace(",", ".")
                            ),
        "SMOKING_HISTORY":  df["smoking_history"].apply(transform_value),
    })

    out_path = os.path.join(os.getcwd(), "data_clinical_patient.txt")
    with open(out_path, "w") as f:
        f.write("\n".join(HEADER_LINES) + "\n")
        out.to_csv(f, sep="\t", index=False, header=False)

    print(f"Written: {out_path} ({len(out)} patients)")

if __name__ == "__main__":
    main()

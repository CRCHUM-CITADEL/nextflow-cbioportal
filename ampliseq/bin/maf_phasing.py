#!/usr/bin/env python3
"""
Finalise the Phasing.* columns of a MAF, so cBioPortal always gets them, filled.

- Every Phasing.* column is added when missing (unphased samples, stub MAFs, cached files), and
  empty or NA cells become `na` (cBioPortal hides NA as missing; `na` is shown).
- Empty or NA cells of the AF, gnomAD and ClinVar columns present (NA_FILLED) also become `na`.
- A Cis/Trans partner that is not a row of the same sample, chromosome and phase set (dropped by
  a later filter) is removed. Status (CIS > TRANS > NA) and Set are then recomputed from what is left.
- Phasing.New_Protein_Group: true when the row and a CIS partner are both protein-changing
  (HGVSp_Short set, not synonymous `=` / mafsmith's `%3D`) in the same gene, so one protein carries both changes;
  false for any other phased row, na when Status is na.

Used per sample by maf_add_vcf_annotations.py and on the merged, filtered MAF (MAF_PHASING).

Usage: maf_phasing.py <in.maf> --out <out.maf>
"""
import argparse
import csv
import sys

PHASING = ("Phasing.Status", "Phasing.Set", "Phasing.Cis_Partners", "Phasing.Trans_Partners",
           "Phasing.Fused_From", "Phasing.New_Protein_Group")
NA_FILLED = ("AF", "gnomADe_AF", "gnomADg_AF", "gnomAD.AF", "gnomAD.AF_max", "gnomAD.AF_max_pop",
             "ClinVar.CLNSIG", "ClinVar.CLNSIGCONF")
MISSING = "na"  # cBioPortal treats NA as missing and shows nothing
EMPTY = ("", ".", "-", "NA", MISSING)


def nochr(c):
    return c[3:] if c.startswith("chr") else c


def cell(row, col, name):
    return row[col[name]] if name in col else ""


def partner_label(row, col):
    """`GENE p.X1Y` when the MAF has a protein change, else `chrom:start ref>alt`."""
    hgvsp = cell(row, col, "HGVSp_Short")
    if hgvsp not in EMPTY:
        return f"{cell(row, col, 'Hugo_Symbol')} {hgvsp}".strip()
    return (f"{row[col['Chromosome']]}:{row[col['Start_Position']]} "
            f"{cell(row, col, 'Reference_Allele')}>{row[col['Tumor_Seq_Allele2']]}")


def protein_changing(row, col):
    hgvsp = cell(row, col, "HGVSp_Short")
    return hgvsp not in EMPTY and not hgvsp.endswith(("=", "%3D"))


def finalize(header, rows):
    """Add/na-fill the Phasing.* columns (and na-fill the NA_FILLED ones present) of rows (lists, edited in place) and recompute them from the
    partners still present. Returns (col, rows with a partner, partners dropped, new-protein rows)."""
    for name in PHASING:
        if name not in header:
            header.append(name)
    col = {name: i for i, name in enumerate(header)}
    for row in rows:
        row.extend([""] * (len(header) - len(row)))
        for name in PHASING + tuple(c for c in NA_FILLED if c in col):
            if row[col[name]] in EMPTY:
                row[col[name]] = MISSING

    def key(row):
        return cell(row, col, "Tumor_Sample_Barcode"), nochr(row[col["Chromosome"]]), row[col["Phasing.Set"]]

    groups = {}
    for i, row in enumerate(rows):
        if row[col["Phasing.Set"]] != MISSING:
            groups.setdefault(key(row), {}).setdefault(partner_label(row, col), []).append(i)

    phased = dropped = new_protein = 0
    for i, row in enumerate(rows):
        present = groups.get(key(row), {}) if row[col["Phasing.Set"]] != MISSING else {}
        lists = []
        for name in ("Phasing.Cis_Partners", "Phasing.Trans_Partners"):
            listed = [p for p in row[col[name]].split(";") if p not in EMPTY]
            kept = [p for p in listed if any(j != i for j in present.get(p, ()))]
            dropped += len(listed) - len(kept)
            lists.append(kept)
        cis, trans = lists
        status = "CIS" if cis else "TRANS" if trans else MISSING
        npg = MISSING
        if status != MISSING:
            phased += 1
            gene = cell(row, col, "Hugo_Symbol")
            same_protein = protein_changing(row, col) and gene not in EMPTY and any(
                j != i and cell(rows[j], col, "Hugo_Symbol") == gene and protein_changing(rows[j], col)
                for p in cis for j in present[p])
            npg = "true" if same_protein else "false"
            new_protein += same_protein
        row[col["Phasing.Status"]] = status
        if status == MISSING:
            row[col["Phasing.Set"]] = MISSING
        row[col["Phasing.Cis_Partners"]] = ";".join(cis) or MISSING
        row[col["Phasing.Trans_Partners"]] = ";".join(trans) or MISSING
        row[col["Phasing.New_Protein_Group"]] = npg
    return col, phased, dropped, new_protein


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("maf_in")
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    with open(args.maf_in, newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader, None)
        rows = list(reader)
    if header is None:
        sys.exit(f"ERROR: {args.maf_in} is empty (no header)")
    missing = [c for c in ("Chromosome", "Start_Position", "Tumor_Seq_Allele2") if c not in header]
    if missing:
        sys.exit(f"ERROR: MAF lacks {', '.join(missing)}")
    _, phased, dropped, new_protein = finalize(header, rows)

    with open(args.out, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)
    print(f"maf_phasing: {len(rows)} rows, {phased} with a cis/trans partner, {new_protein} in a new protein "
          f"group, {dropped} partner(s) no longer in the MAF removed", file=sys.stderr)


if __name__ == "__main__":
    main()

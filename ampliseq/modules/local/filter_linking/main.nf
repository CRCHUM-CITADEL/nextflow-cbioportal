process FILTER_LINKING {
    label 'python'

    input:
    path(pairs_file)   // TSV: SUBJECT_ID(uppercase)\tsample_id\tfolder name (no header)
    path(linking_file)

    output:
    path("linking_filtered.txt")

    script:
    // A run takes the row named after it, else its accession's row; several runs of one row get _repN
    """
    filter_linking.py ${pairs_file} ${linking_file} --out linking_filtered.txt
    """

    stub:
    """
    head -n 1 ${linking_file} > linking_filtered.txt
    """
}

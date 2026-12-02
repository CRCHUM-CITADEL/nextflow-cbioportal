process FILTER_LINKING {
    input:
    path(pairs_file)   // TSV: SUBJECT_ID(uppercase)\tsample_id (no header)
    path(linking_file)

    output:
    path("linking_filtered.txt")

    script:
    // Join samplesheet pairs with linking file on subject_id.
    // Linking file sample_id column is the subject-level anon ID (uppercase).
    // Output replaces it with the actual sample_id from the samplesheet. A subject with several
    // runs gets one row per run, deanon_sample_id + _rep1, _rep2, ... (run number order).
    """
    sort -V ${pairs_file} | awk '
        NR==FNR { n[\$1]++; run[\$1, n[\$1]] = \$2; next }
        FNR==1  { print; next }
        \$1 in n {
            for (i = 1; i <= n[\$1]; i++) print run[\$1, i] "\\t" (n[\$1] > 1 ? \$2 "_rep" i : \$2) "\\t" \$3
            if (n[\$1] > 1) reps++
        }
        END { if (reps) print "FILTER_LINKING: " reps " subject(s) with several runs got _repN sample IDs" > "/dev/stderr" }
    ' - ${linking_file} > linking_filtered.txt
    """
}

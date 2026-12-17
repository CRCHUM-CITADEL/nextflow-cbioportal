process FILTER_LINKING {
    input:
    path(pairs_file)   // TSV: SUBJECT_ID(uppercase)\tsample_id (no header)
    path(linking_file)

    output:
    path("linking_filtered.txt")

    script:
    // Join samplesheet pairs with linking file on subject_id.
    // Linking file sample_id column is the subject-level anon ID (compared uppercased).
    // Output replaces it with the actual sample_id from the samplesheet. A subject with several
    // runs gets one row per run, deanon_sample_id + _rep1, _rep2, ... (run number order).
    """
    sort -V ${pairs_file} | awk '
        NR==FNR { n[\$1]++; run[\$1, n[\$1]] = \$2; next }
        FNR==1  { print; next }
        { k = toupper(\$1) }
        k in n {
            for (i = 1; i <= n[k]; i++) print run[k, i] "\\t" (n[k] > 1 ? \$2 "_rep" i : \$2) "\\t" \$3
            if (n[k] > 1) reps++
        }
        END { if (reps) print "FILTER_LINKING: " reps " subject(s) with several runs got _repN sample IDs" > "/dev/stderr" }
    ' - ${linking_file} > linking_filtered.txt
    """
}

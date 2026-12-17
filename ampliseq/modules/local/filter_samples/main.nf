process FILTER_SAMPLES {
    tag "${data_file.name}"

    input:
    path(data_file)
    val(failed_ids)   // sample IDs whose rows are dropped
    val(id_column)    // header name of the sample ID column

    output:
    path("filtered/${data_file.name}")

    script:
    """
    mkdir -p filtered
    awk -F'\\t' -v name="${id_column}" -v failed="${failed_ids.join(' ')}" '
        BEGIN  { n = split(failed, ids, " "); for (i = 1; i <= n; i++) skip[ids[i]] = 1 }
        FNR==1 {
            for (i = 1; i <= NF; i++) if (\$i == name) col = i
            if (!col) { print "ERROR: no " name " column in ${data_file.name}" > "/dev/stderr"; exit 1 }
            print; next
        }
        !(\$col in skip)
    ' ${data_file} > "filtered/${data_file.name}"
    """
}

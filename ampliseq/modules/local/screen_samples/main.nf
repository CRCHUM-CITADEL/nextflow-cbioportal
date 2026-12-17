process SCREEN_SAMPLES {
    label 'python'
    publishDir "${params.outdir}/qc", mode: 'copy'

    input:
    path(screening_file) // combined sample QC CSV (sample_id; exclude_reasons; rna_inconclusive)
    path(samplesheet)    // pipeline samplesheet (sample_id, folder_location)

    output:
    path("screening.tsv")

    script:
    """
    screen_samples.py ${screening_file} ${samplesheet} \\
        --exclude-reasons "${params.screening_exclude_reasons ?: ''}" \\
        --drop-fusion-reasons "${params.screening_drop_fusion_reasons ?: ''}" \\
        --out screening.tsv
    """

    stub:
    """
    printf 'sample_id\\taction\\trna_bad\\treasons\\tmatched_name\\n' > screening.tsv
    """
}

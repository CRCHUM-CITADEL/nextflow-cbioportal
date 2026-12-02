process CLINICAL_SAMPLES {
    label 'python'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path(sample_file)
    path(linking_file)
    val(rna_bad_ids) // samplesheet sample IDs with bad RNA quality (screening file; may be empty)

    output:
    path("data_clinical_sample.txt")

    script:
    // RNA_QUALITY column only with a screening file
    def rna = params.screening_file && params.screening_file.toString() != 'null' ? '--rna-quality' : ''
    def rna_bad = rna && rna_bad_ids ? "--rna-bad ${rna_bad_ids.join(' ')}" : ''
    """
    clinical_sample_format.py ${sample_file} ${linking_file} ${rna} ${rna_bad}
    """

    stub:
    """
    touch data_clinical_sample.txt
    """
}

process FILTER_MUTATIONS_AF {
    label 'python'

    input:
    path(mutations_file)

    output:
    path("filtered/data_mutations.txt")

    script:
    // clinvar_keep_classes: ClinVar classes kept despite gnomAD AF > max_gnomad_af
    def clinvar_args = params.clinvar_keep_classes ? "--clinvar-keep '${params.clinvar_keep_classes}'" : ''
    """
    mkdir -p filtered
    filter_mutations_af.py ${mutations_file} --out filtered/data_mutations.txt --max-gnomad-af ${params.max_gnomad_af} --gnomad-columns '${params.gnomad_af_columns}' ${clinvar_args}
    """
}

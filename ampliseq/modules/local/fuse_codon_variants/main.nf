process FUSE_CODON_VARIANTS {
    tag "${meta.sample_id}"
    label 'python'
    publishDir { "${params.outdir}/samples/${meta.sample_id}" }, mode: 'copy', pattern: '*_codon_fusion.tsv'

    input:
    tuple val(meta), path(sample_folder), path(phased_vcf), path(fused_vcf) // fused_vcf: SnpEff-annotated fused VCF

    output:
    tuple val(meta), path(sample_folder), path("${meta.sample_id}.codon_fused.vcf"), emit: vcf
    path("${meta.sample_id}_codon_fusion.tsv"), emit: report

    script:
    """
    fuse_codon_variants.py "${phased_vcf}" "${fused_vcf}" \\
        --out "${meta.sample_id}.codon_fused.vcf" \\
        --report "${meta.sample_id}_codon_fusion.tsv"
    """

    stub:
    """
    zcat -f "${phased_vcf}" > "${meta.sample_id}.codon_fused.vcf"
    printf 'chrom\\tpos\\tref\\talt\\tdecision\\tcodons\\tcomponents\\n' > "${meta.sample_id}_codon_fusion.tsv"
    """
}

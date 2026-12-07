include { FORMAT_SV             } from '../../../modules/local/format_sv/main.nf'
include { FORMAT_CNA            } from '../../../modules/local/format_cna/main.nf'
include { STUB_MAF              } from '../../../modules/local/stub_maf/main.nf'
include { MAFSMITH              } from '../../../modules/local/mafsmith/main.nf'
include { FUSE_CODON_VARIANTS   } from '../../../modules/local/fuse_codon_variants/main.nf'
include { DOWNLOAD_MAFSMITH     } from '../../../modules/local/download_mafsmith/main.nf'
include { PREPARE_MAFSMITH      } from '../../../modules/local/prepare_mafsmith/main.nf'
include { FILTER_MUTATIONS      } from '../../../modules/local/filter_mutations/main.nf'
include { PASSTHROUGH_MUTATIONS } from '../../../modules/local/passthrough_mutations/main.nf'

workflow PER_SAMPLE_FORMAT {

    take:
    ch_tsv       // channel: tuple(meta, tsv)
    ch_vcf_input // channel: tuple(meta, sample_folder, vcf, fused); vcf = phased Pisces VCF or [], fused = fused VCF or []

    main:
    ch_folder   = ch_vcf_input.map { meta, folder, vcf, fused -> tuple(meta, folder) }
    ch_sv_input = ch_tsv.join(ch_folder)  // → tuple(meta, tsv, sample_folder)
    def fusion_metrics = params.fusion_metrics ? file(params.fusion_metrics, checkIfExists: true) : []
    // Gene panel also filters the published per-sample files (MERGE_DEANON re-filters cached ones)
    def gene_panel = params.gene_panel && params.gene_panel.toString() != 'null' ? file(params.gene_panel, checkIfExists: true) : []
    FORMAT_SV(ch_sv_input, file("${projectDir}/assets/grch37_gene_loci.tsv.gz", checkIfExists: true), fusion_metrics, gene_panel)
    FORMAT_CNA(ch_tsv, gene_panel)
    ch_sv = FORMAT_SV.out
    ch_cna = FORMAT_CNA.out

    // -------------------------------------------------------------------------
    // Mutations: VCF → MAF, then optionally keep only mutations overlapping TSV regions
    // -------------------------------------------------------------------------
    if (params.containsKey('skip_vcf2maf')) {
        error "--skip_vcf2maf was renamed to --skip_mafsmith"
    }
    // Nextflow 26 passes CLI values as strings (--skip_mafsmith false → "false", which is truthy)
    if (params.skip_mafsmith.toString().toBoolean()) {
        STUB_MAF(ch_folder)
        ch_maf = STUB_MAF.out
    } else {
        if (!params.mafsmith_container) {
            error "params.mafsmith_container must be set when skip_mafsmith is false"
        }
        // Unset, empty or a literal "null" (from --mafsmith_data null) all mean: fetch the bundle
        def mafsmith_data = params.mafsmith_data?.toString()?.trim()
        ch_bundle = mafsmith_data && mafsmith_data != 'null'
            ? Channel.value(file(mafsmith_data, checkIfExists: true))
            : DOWNLOAD_MAFSMITH(ch_folder.first().map { true }).data_dir
        // Complete the bundle once (FASTA index, decompressed GFF) before the parallel MAFSMITH
        // tasks share it; gated on there being new samples so empty incremental runs skip it.
        PREPARE_MAFSMITH(ch_folder.first().combine(ch_bundle).map { it[-1] })
        ch_mafsmith_data = PREPARE_MAFSMITH.out.data_dir.first()
        // Preferred transcripts; unset, empty or "null" = mafsmith's own choice (longest cDNA)
        def custom_enst = params.mafsmith_custom_enst?.toString()?.trim()
        def ch_custom_enst = custom_enst && custom_enst != 'null' ? file(custom_enst, checkIfExists: true) : []
        // Same-codon fusions from the fused VCF replace their phased components; the rest stay split
        ch_vcf_branched = ch_vcf_input.branch { meta, folder, vcf, fused ->
            fused: fused
            plain: true
        }
        FUSE_CODON_VARIANTS(ch_vcf_branched.fused)
        ch_mafsmith_input = FUSE_CODON_VARIANTS.out.vcf
            .mix(ch_vcf_branched.plain.map { meta, folder, vcf, fused -> tuple(meta, folder, vcf) })
        MAFSMITH(ch_mafsmith_input, ch_mafsmith_data, ch_custom_enst)
        ch_maf = MAFSMITH.out
    }

    if (params.filter_tsv_variants.toString().toBoolean()) {
        FILTER_MUTATIONS(ch_maf.join(ch_tsv), gene_panel)
        ch_mutations = FILTER_MUTATIONS.out
    } else {
        PASSTHROUGH_MUTATIONS(ch_maf, gene_panel)
        ch_mutations = PASSTHROUGH_MUTATIONS.out
    }

    emit:
    sv        = ch_sv
    cna       = ch_cna
    mutations = ch_mutations
}

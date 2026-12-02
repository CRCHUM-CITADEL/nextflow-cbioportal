include { MERGE_SV            } from '../../../modules/local/merge_sv/main'
include { MERGE_CNA           } from '../../../modules/local/merge_cna/main'
include { MERGE_MUTATIONS     } from '../../../modules/local/merge_mutations/main'
include { MERGE_SEG           } from '../../../modules/local/merge_seg/main'
include { ANNOTATE_GNOMAD     } from '../../../modules/local/annotate_gnomad/main'
include { FILTER_GENE_PANEL as FILTER_GENE_PANEL_MUTATIONS } from '../../../modules/local/filter_gene_panel/main'
include { FILTER_GENE_PANEL as FILTER_GENE_PANEL_CNA       } from '../../../modules/local/filter_gene_panel/main'
include { FILTER_GENE_PANEL as FILTER_GENE_PANEL_SV        } from '../../../modules/local/filter_gene_panel/main'
include { FILTER_MUTATIONS_AF } from '../../../modules/local/filter_mutations_af/main'
include { FILTER_CNV_SAMPLES as FILTER_CNV_SAMPLES_CNA } from '../../../modules/local/filter_cnv_samples/main'
include { FILTER_CNV_SAMPLES as FILTER_CNV_SAMPLES_SEG } from '../../../modules/local/filter_cnv_samples/main'
include { FILTER_CNV_SAMPLES as FILTER_SCREEN_SV       } from '../../../modules/local/filter_cnv_samples/main'
include { DEANON_MUTATIONS    } from '../../../modules/local/deanon_mutations/main'
include { DEANON_SV           } from '../../../modules/local/deanon_sv/main'
include { DEANON_CNA          } from '../../../modules/local/deanon_cna/main'
include { DEANON_SEG          } from '../../../modules/local/deanon_seg/main'

workflow MERGE_DEANON {

    take:
    ch_sv_files       // channel: collected per-sample sv files
    ch_cna_files      // channel: collected per-sample cna files
    ch_mutation_files // channel: collected per-sample mutation files
    ch_seg_files      // channel: collected per-sample seg files
    ch_linking        // value channel: linking file
    ch_cnv_failed     // channel: list of sample IDs that failed CNV depth QC
    ch_screen_drop_sv // channel: list of sample IDs whose fusions the screening file drops

    main:
    MERGE_SV(ch_sv_files)
    MERGE_CNA(ch_cna_files)
    MERGE_MUTATIONS(ch_mutation_files)

    // -------------------------------------------------------------------------
    // Optional filters on the merged data (before ID remapping), so they also
    // apply to samples cached from earlier incremental runs
    // -------------------------------------------------------------------------
    // Gene panel: flag info.on_panel; exclude_genes: drop those genes (first, so Genome Nexus is asked less)
    ch_mutations = MERGE_MUTATIONS.out
    ch_cna       = MERGE_CNA.out
    ch_sv        = MERGE_SV.out
    def has_panel   = params.gene_panel && params.gene_panel.toString() != 'null'
    def has_exclude = params.exclude_genes && params.exclude_genes.toString() != 'null'
    if (has_panel || has_exclude) {
        def gene_panel = has_panel ? file(params.gene_panel, checkIfExists: true) : []
        FILTER_GENE_PANEL_MUTATIONS(ch_mutations, gene_panel, 'mutation')
        FILTER_GENE_PANEL_CNA(ch_cna, gene_panel, 'cna')
        FILTER_GENE_PANEL_SV(ch_sv, gene_panel, 'sv')
        ch_mutations = FILTER_GENE_PANEL_MUTATIONS.out
        ch_cna       = FILTER_GENE_PANEL_CNA.out
        ch_sv        = FILTER_GENE_PANEL_SV.out
    }

    def filter_gnomad = params.filter_gnomad_af.toString().toBoolean()
    if (filter_gnomad) {
        // gnomAD + ClinVar from Genome Nexus, fetched for every run so cached samples get them too
        ANNOTATE_GNOMAD(ch_mutations)
        ch_mutations = ANNOTATE_GNOMAD.out
    }
    if (filter_gnomad || params.filter_vaf.toString().toBoolean()) {
        FILTER_MUTATIONS_AF(ch_mutations)
        ch_mutations = FILTER_MUTATIONS_AF.out
    }

    if (params.filter_cnv_depth.toString().toBoolean()) {
        FILTER_CNV_SAMPLES_CNA(ch_cna, ch_cnv_failed, 'Sample_Id')
        ch_cna = FILTER_CNV_SAMPLES_CNA.out
    }

    // Screening file: no_supporting_reads samples lose their fusions (cached samples too)
    if (params.screening_file && params.screening_file.toString() != 'null') {
        FILTER_SCREEN_SV(ch_sv, ch_screen_drop_sv, 'Sample_Id')
        ch_sv = FILTER_SCREEN_SV.out
    }

    DEANON_MUTATIONS(ch_mutations, ch_linking)
    DEANON_SV(ch_sv, ch_linking)
    DEANON_CNA(ch_cna, ch_linking)

    // -------------------------------------------------------------------------
    // Segments: only exported with include_seg (cBioPortal derives Fraction
    // Genome Altered from them)
    // -------------------------------------------------------------------------
    ch_seg_out = Channel.empty()
    if (params.include_seg.toString().toBoolean()) {
        MERGE_SEG(ch_seg_files)
        ch_seg = MERGE_SEG.out
        if (params.filter_cnv_depth.toString().toBoolean()) {
            FILTER_CNV_SAMPLES_SEG(ch_seg, ch_cnv_failed, 'ID')
            ch_seg = FILTER_CNV_SAMPLES_SEG.out
        }
        DEANON_SEG(ch_seg, ch_linking)
        ch_seg_out = DEANON_SEG.out
    }

    emit:
    mutations = DEANON_MUTATIONS.out
    sv        = DEANON_SV.out
    cna       = DEANON_CNA.out
    seg       = ch_seg_out
}

include { MERGE_SV            } from '../../../modules/local/merge_sv/main'
include { MERGE_CNA           } from '../../../modules/local/merge_cna/main'
include { MERGE_MUTATIONS     } from '../../../modules/local/merge_mutations/main'
include { ANNOTATE_GNOMAD     } from '../../../modules/local/annotate_gnomad/main'
include { FILTER_GENE_PANEL as FILTER_GENE_PANEL_MUTATIONS } from '../../../modules/local/filter_gene_panel/main'
include { FILTER_GENE_PANEL as FILTER_GENE_PANEL_CNA       } from '../../../modules/local/filter_gene_panel/main'
include { FILTER_GENE_PANEL as FILTER_GENE_PANEL_SV        } from '../../../modules/local/filter_gene_panel/main'
include { FILTER_MUTATIONS_AF } from '../../../modules/local/filter_mutations_af/main'
include { FILTER_SAMPLES as FILTER_SCREEN_SV } from '../../../modules/local/filter_samples/main'
include { MAF_PHASING         } from '../../../modules/local/maf_phasing/main'
include { DEANON_MUTATIONS    } from '../../../modules/local/deanon_mutations/main'
include { DEANON_SV           } from '../../../modules/local/deanon_sv/main'
include { DEANON_CNA          } from '../../../modules/local/deanon_cna/main'

workflow MERGE_DEANON {

    take:
    ch_sv_files       // channel: collected per-sample sv files
    ch_cna_files      // channel: collected per-sample cna files
    ch_mutation_files // channel: collected per-sample mutation files
    ch_linking        // value channel: linking file
    ch_screen_drop_sv // channel: list of sample IDs whose fusions the screening file drops

    main:
    MERGE_SV(ch_sv_files)
    MERGE_CNA(ch_cna_files)
    MERGE_MUTATIONS(ch_mutation_files)

    // Filters on the merged data (before ID remapping), so they also apply to cached samples
    ch_mutations = MERGE_MUTATIONS.out
    ch_cna       = MERGE_CNA.out
    ch_sv        = MERGE_SV.out
    // Gene panel: flag info.on_panel; exclude_genes: drop those genes (first, so Genome Nexus is asked less)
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

    // gnomAD + ClinVar from Genome Nexus, fetched every run so cached samples get them too
    if (params.filter_gnomad_af.toString().toBoolean()) {
        ANNOTATE_GNOMAD(ch_mutations)
        FILTER_MUTATIONS_AF(ANNOTATE_GNOMAD.out)
        ch_mutations = FILTER_MUTATIONS_AF.out
    }

    // Screening file: no_supporting_reads samples lose their fusions (cached samples too)
    if (params.screening_file && params.screening_file.toString() != 'null') {
        FILTER_SCREEN_SV(ch_sv, ch_screen_drop_sv, 'Sample_Id')
        ch_sv = FILTER_SCREEN_SV.out
    }

    // Phasing.* always present and NA-filled; partners removed by the filters above are dropped
    MAF_PHASING(ch_mutations)

    DEANON_MUTATIONS(MAF_PHASING.out, ch_linking)
    DEANON_SV(ch_sv, ch_linking)
    DEANON_CNA(ch_cna, ch_linking)

    emit:
    mutations = DEANON_MUTATIONS.out
    sv        = DEANON_SV.out
    cna       = DEANON_CNA.out
}

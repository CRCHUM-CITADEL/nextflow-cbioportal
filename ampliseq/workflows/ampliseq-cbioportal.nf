/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { PER_SAMPLE_FORMAT  } from '../subworkflows/local/per_sample_format/main'
include { MERGE_DEANON       } from '../subworkflows/local/merge_deanon/main'
include { STUDY_METADATA     } from '../subworkflows/local/study_metadata/main'
include { FILTER_LINKING     } from '../modules/local/filter_linking/main'
include { BUILD_ANON_LINKING } from '../modules/local/build_anon_linking/main'
include { PACKAGE_CBIOPORTAL } from '../modules/local/package_cbioportal/main'
include { CNV_DEPTH_QC       } from '../modules/local/cnv_depth_qc/main'
include { SCREEN_SAMPLES     } from '../modules/local/screen_samples/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow AMPLISEQ_CBIOPORTAL {

    take:
    ch_samplesheet // channel: rows from samplesheet CSV

    main:

    // -------------------------------------------------------------------------
    // Screening file: excluded samples leave the run entirely; others may lose
    // their fusions or get an RNA quality tag (lists of samplesheet sample_ids)
    // -------------------------------------------------------------------------
    if (params.screening_file && params.screening_file.toString() != 'null') {
        SCREEN_SAMPLES(file(params.screening_file, checkIfExists: true), file(params.input, checkIfExists: true))
        ch_screen = SCREEN_SAMPLES.out.splitCsv(header: true, sep: '\t')

        ch_screen.filter { r -> r.action != 'keep' }.subscribe { r ->
            log.info "Screening: ${r.action == 'exclude' ? 'excluding sample' : 'dropping fusions of'} ${r.sample_id} (${r.reasons})"
        }

        ch_screen_excluded = ch_screen.filter { r -> r.action == 'exclude' }.map { r -> r.sample_id }.collect().ifEmpty([])
        ch_screen_drop_sv  = ch_screen.filter { r -> r.action == 'drop_fusions' }.map { r -> r.sample_id }.collect().ifEmpty([])
        ch_screen_rna_bad  = ch_screen.filter { r -> r.rna_bad == 'true' }.map { r -> r.sample_id }.collect().ifEmpty([])
    } else {
        ch_screen_excluded = Channel.value([])
        ch_screen_drop_sv  = Channel.value([])
        ch_screen_rna_bad  = Channel.value([])
    }

    // Wrapped in a list so combine does not flatten the ID list into the row
    ch_samplesheet_kept = ch_samplesheet
        .combine(ch_screen_excluded.map { ids -> [ids] })
        .filter { row, excluded -> !(row.sample_id in excluded) }
        .map { row, excluded -> row }

    // -------------------------------------------------------------------------
    // Build per-sample channel: tuple(meta, tsv, sample_folder, vcf)
    // vcf: the samplesheet's phased_vcf (WhatsHap-phased Pisces VCF), or [] = the folder's Pisces VCF
    // -------------------------------------------------------------------------
    ch_samples = ch_samplesheet_kept
        .map { row ->
            def meta = [
                group     : row.group,
                subject_id: row.subject_id,
                sample_id : row.sample_id,
            ]
            def folder = file(row.folder_location)
            if (!folder.exists()) {
                error "folder_location does not exist: ${folder}"
            }
            def tsvList = file("${row.folder_location}/analysis_*_export.tsv", glob: true)
            if (!tsvList) {
                error "No analysis_*_export.tsv found in: ${folder}"
            }
            def tsv = tsvList[0]
            def vcf = row.phased_vcf?.trim() ? file(row.phased_vcf.trim(), checkIfExists: true) : []
            tuple(meta, tsv, folder, vcf)
        }

    // -------------------------------------------------------------------------
    // Incremental skip: branch samples by whether all 4 per-sample outputs exist
    // -------------------------------------------------------------------------
    ch_samples_branched = ch_samples.branch { meta, tsv, folder, vcf ->
        existing: ['_sv.txt', '_cna.txt', '_seg.txt', '_mutations.txt'].every { suffix ->
            file("${params.outdir}/samples/${meta.sample_id}/${meta.sample_id}${suffix}").exists()
        }
        new_sample: true
    }

    ch_samples_branched.existing.subscribe { meta, tsv, folder, vcf ->
        log.info "Skipping already-processed sample: ${meta.sample_id}"
    }

    // -------------------------------------------------------------------------
    // Per-sample: format SV, CNA, mutations, and seg (new samples only)
    // -------------------------------------------------------------------------
    ch_tsv_new       = ch_samples_branched.new_sample.map { meta, tsv, folder, vcf -> tuple(meta, tsv) }
    ch_vcf_input_new = ch_samples_branched.new_sample.map { meta, tsv, folder, vcf -> tuple(meta, folder, vcf) }

    PER_SAMPLE_FORMAT(ch_tsv_new, ch_vcf_input_new)

    // -------------------------------------------------------------------------
    // Read existing per-sample outputs from disk (already-processed samples)
    // -------------------------------------------------------------------------
    ch_existing_sv        = ch_samples_branched.existing.map { meta, tsv, folder, vcf ->
        file("${params.outdir}/samples/${meta.sample_id}/${meta.sample_id}_sv.txt")
    }
    ch_existing_cna       = ch_samples_branched.existing.map { meta, tsv, folder, vcf ->
        file("${params.outdir}/samples/${meta.sample_id}/${meta.sample_id}_cna.txt")
    }
    ch_existing_mutations = ch_samples_branched.existing.map { meta, tsv, folder, vcf ->
        file("${params.outdir}/samples/${meta.sample_id}/${meta.sample_id}_mutations.txt")
    }
    ch_existing_seg       = ch_samples_branched.existing.map { meta, tsv, folder, vcf ->
        file("${params.outdir}/samples/${meta.sample_id}/${meta.sample_id}_seg.txt")
    }

    // -------------------------------------------------------------------------
    // Filter linking file to only samples in the samplesheet
    // -------------------------------------------------------------------------
    ch_linking = Channel.value(file(params.linking_file))

    // Collect subject_id→sample_id pairs (subject_id uppercased to match linking file)
    ch_samplesheet_pairs = ch_samplesheet_kept
        .map { row -> "${row.subject_id.toUpperCase()}\t${row.sample_id}" }
        .collectFile(name: 'samplesheet_pairs.txt', newLine: true)

    FILTER_LINKING(ch_samplesheet_pairs, ch_linking)
    ch_filtered_linking = FILTER_LINKING.out

    ch_output_linking = ch_filtered_linking

    // -------------------------------------------------------------------------
    // CNV depth QC (all samples, incl. cached ones): samples where fewer than
    // cnv_min_depth_fraction of Pisces variants reach cnv_min_depth have their
    // CNV calls dropped and are left out of the CNA case lists
    // -------------------------------------------------------------------------
    if (params.filter_cnv_depth.toString().toBoolean()) {
        CNV_DEPTH_QC(ch_samples.map { meta, tsv, folder, vcf -> tuple(meta, folder, vcf) })

        CNV_DEPTH_QC.out.collectFile(
            name: 'cnv_depth_qc.tsv',
            storeDir: "${params.outdir}/qc",
            seed: "sample_id\tn_variants\tn_ge_min_depth\tfraction\tstatus\n",
            sort: { it.name }
        )

        ch_cnv_failed_ids = CNV_DEPTH_QC.out
            .map { f -> f.text.trim().split('\t') }
            .filter { cols -> cols[4] == 'FAIL' }
            .map { cols -> cols[0] }

        ch_cnv_failed_ids.subscribe { id ->
            log.info "CNV depth QC failed, dropping CNV calls for: ${id}"
        }

        ch_cnv_failed = ch_cnv_failed_ids.collect().ifEmpty([])
    } else {
        ch_cnv_failed = Channel.value([])
    }

    // -------------------------------------------------------------------------
    // Collect: merge new + existing outputs, then remap sample IDs
    // -------------------------------------------------------------------------
    MERGE_DEANON(
        PER_SAMPLE_FORMAT.out.sv.mix(ch_existing_sv).collect(),
        PER_SAMPLE_FORMAT.out.cna.mix(ch_existing_cna).collect(),
        PER_SAMPLE_FORMAT.out.mutations.mix(ch_existing_mutations).collect(),
        PER_SAMPLE_FORMAT.out.seg.mix(ch_existing_seg).collect(),
        ch_output_linking,
        ch_cnv_failed,
        ch_screen_drop_sv
    )

    // -------------------------------------------------------------------------
    // Once: clinical files, case lists, and meta files
    // -------------------------------------------------------------------------
    // Phasing namespace only when the merged MAF has the columns (phased samples in this or an earlier run)
    ch_has_phasing = MERGE_DEANON.out.mutations.map { maf ->
        maf.withReader { r -> r.readLine()?.split('\t')?.contains('Phasing.Status') ?: false }
    }

    STUDY_METADATA(
        Channel.fromPath(params.patient_file),
        Channel.fromPath(params.sample_file),
        ch_filtered_linking,
        ch_output_linking,
        ch_cnv_failed,
        ch_screen_drop_sv,
        ch_screen_rna_bad,
        ch_has_phasing,
        params.study_id
    )

    // -------------------------------------------------------------------------
    // Package all cBioPortal files into a tar.gz for sharing between instances
    // -------------------------------------------------------------------------
    all_data_files = MERGE_DEANON.out.mutations
        .mix(MERGE_DEANON.out.sv)
        .mix(MERGE_DEANON.out.cna)
        .mix(MERGE_DEANON.out.seg)
        .mix(STUDY_METADATA.out.clinical_patient)
        .mix(STUDY_METADATA.out.clinical_sample)
        .mix(STUDY_METADATA.out.gene_panel_data)
        .collect()

    PACKAGE_CBIOPORTAL(
        params.study_id,
        all_data_files,
        STUDY_METADATA.out.meta_files,
        STUDY_METADATA.out.case_lists,
        STUDY_METADATA.out.gene_panels
    )
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

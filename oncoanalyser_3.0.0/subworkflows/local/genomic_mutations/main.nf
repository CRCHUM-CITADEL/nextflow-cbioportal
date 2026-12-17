include { MAFSMITH               } from '../../../modules/local/mafsmith'
include { INTEGRATE_RNA_VARIANTS } from '../../../modules/local/integrate_rna_variants'
include { PCGR                   } from '../../../modules/local/pcgr'
include { CONVERT_CPSR_TO_MAF    } from '../../../modules/local/convert_cpsr_to_maf'
include { DOWNLOAD_VEP_TEST      } from '../../../modules/local/download_vep_test'
include { DOWNLOAD_PCGR          } from '../../../modules/local/download_pcgr'
include { DOWNLOAD_MAFSMITH      } from '../../../modules/local/download_mafsmith'
include { BCFTOOLS_INDEX         } from '../../../modules/nf-core/bcftools/index'

workflow GENOMIC_MUTATIONS {
    take:
        ger_dna_vcf   // tuple (meta, purple.germline.vcf.gz) — PURPLE germline VCF, GT partly ./.
        som_dna_vcf   // tuple (meta, purple.somatic.vcf.gz)  — PURPLE somatic VCF
        som_rna_vcf   // tuple (meta, sage.append.vcf.gz)   — SAGE RNA-append VCF
        vep_data      // channel<path> — pre-staged VEP cache, for PCGR (may be empty)
        pcgr_data     // channel<path> — pre-staged PCGR reference data (may be empty)
        mafsmith_data // channel<path> — pre-staged mafsmith home (.mafsmith), may be empty
        needs_vep
        needs_pcgr
        needs_mafsmith
        ensembl_annotations // path — BioMart TSV, fills the MAF's Entrez_Gene_Id

    main:
        // Reference data only when there is at least one somatic VCF (else the downloads never run)
        ch_has_work = som_dna_vcf.count().filter { n -> n > 0 }

        ch_vep_data      = needs_vep      ? DOWNLOAD_VEP_TEST(ch_has_work).cache_dir.first() : vep_data.first()
        ch_pcgr_data     = needs_pcgr     ? DOWNLOAD_PCGR(ch_has_work).data_dir.first()      : pcgr_data.first()
        ch_mafsmith_data = needs_mafsmith ? DOWNLOAD_MAFSMITH(ch_has_work).data_dir.first()  : mafsmith_data.first()

        // One CPSR run per subject: a patient's tumours share one normal, so use the lowest sample_id's germline VCF
        ger_dna_vcf_per_subject = ger_dna_vcf
            .map { meta, vcf -> tuple(meta.subject, meta, vcf) }
            .groupTuple()
            .map { _subject, metas, vcfs ->
                def i = (0..<metas.size()).min { k -> metas[k].sample.toString() }
                tuple(metas[i], vcfs[i])
            }

        // PURPLE's germline calls go to CPSR unfiltered; PCGR keeps only the normal column.
        ger_dna_index = BCFTOOLS_INDEX(ger_dna_vcf_per_subject).tbi

        ger_dna_vcf_with_index = ger_dna_vcf_per_subject
            .join(ger_dna_index)
            .map { meta, filepath, index -> tuple(meta, filepath, index) }

        ger_dna_tsv = PCGR(
            ger_dna_vcf_with_index,
            ch_vep_data,
            ch_pcgr_data
        ).tsv

        // A tumour without a germline VCF in its own folder gets no somatic MAF (paired by sample)
        som_dna_vcf_input = som_dna_vcf
            .map { meta, vcf -> tuple(meta.sample, meta, vcf) }
            .join(ger_dna_vcf.map { meta, _vcf -> tuple(meta.sample, true) })
            .map { _sample, meta, vcf, _has_germline -> tuple(meta, vcf) }

        MAFSMITH(
            som_dna_vcf_input,
            ch_mafsmith_data,
            ensembl_annotations
        )

        som_dna_maf = MAFSMITH.out.maf.map { meta, maf ->
            return tuple(meta, maf)
        }

        // Every DNA MAF goes on, with its own folder's RNA-append VCF if any (keyed by sample; remainder keeps DNA-only)
        som_rna_dna_tuple = som_dna_maf
            .map { meta, maf -> tuple(meta.sample, [meta, maf]) }
            .join(som_rna_vcf.map { meta, vcf -> tuple(meta.sample, [meta, vcf]) }, remainder: true)
            .filter { _sample, dna, _rna -> dna != null }
            .map { sample, dna, rna -> tuple(sample, rna ? rna[0] : dna[0], rna ? rna[1] : [], dna[0], dna[1]) }

        som_dna_rna_maf = INTEGRATE_RNA_VARIANTS(som_rna_dna_tuple)

        // The subject's one CPSR result goes to each of its tumour MAFs (combine: a join would match only one)
        som_dna_maf_tsv = som_dna_rna_maf
            .map { meta, file -> return tuple(meta.subject, meta, file) }
            .combine(
                ger_dna_tsv.map { meta, file -> return tuple(meta.subject, meta, file) },
                by: 0
            )

        cbioportal_genomic_mutation_files = CONVERT_CPSR_TO_MAF(som_dna_maf_tsv)

    emit:
        out = cbioportal_genomic_mutation_files
}

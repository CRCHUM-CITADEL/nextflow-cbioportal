# crchum-citadel/ampliseq-cbioportal

## Introduction

**crchum-citadel/ampliseq-cbioportal** formats ampliseq genomic data (VCFs + structural variant TSVs) into cBioPortal-compatible files: mutations (MAF), copy number alterations, structural variants, segmentation data, and clinical data.

Requires Nextflow >= 26.04.4 and Apptainer.

## Usage

### 1. Prepare input files

#### Generating a samplesheet

A helper script can automatically generate the samplesheet from a directory of sample folders:

```bash
python3 bin/generate_samplesheet.py /path/to/sample_data -o samplesheet.csv [--phased-vcf-dir /path/to/whatshap_vcfs] [--fused-vcf-dir /path/to/fused_vcfs]
```

The input directory is either one cohort folder or a folder of cohort folders. If it holds sample folders directly, it is the cohort (group = its name) and only those sample folders are read: other subfolders (`Excluded`, `Fused_variants_*`, …) and loose files (patient/sample/linking files, QC spreadsheets) are ignored and listed once at the end. Otherwise each subfolder that holds sample folders is a cohort (group = its name), except one named `excluded`. A sample folder is one holding `*-basespace-pisces.final.vcf[.gz]` or `analysis_*_export.tsv`; it needs both, and one missing either is skipped and listed with what is missing. The `sample_id` is the VCF filename prefix (before `-basespace-`) and the `subject_id` is the `sample_id` up to its first `_`.

`--phased-vcf-dir` points at a folder of WhatsHap-phased Pisces VCFs, one per sample, named `<name>.pisces.phased.vcf[.gz]` (e.g. `23HI004957-1-A05-3.pisces.phased.vcf`). Each sample gets its VCF in a `phased_vcf` column. `<name>` is matched, ignoring case, against the sample folder name without its leading `NNNN_`, then the whole folder name, then the `sample_id`. The script lists the samples without a phased VCF and the phased VCFs that matched no sample.

`--fused-vcf-dir` does the same for SnpEff-annotated fused VCFs, named `<name>.pisces.phased.snpeff.fused.vcf[.gz]`, in a `fused_vcf` column. Both kinds can sit in one folder. A sample with a fused VCF but no phased VCF is warned about, because the pipeline stops on it.

#### Samplesheet format

**Samplesheet** (`samplesheet.csv`):

```csv
group,subject_id,sample_id,folder_location,phased_vcf,fused_vcf
cohort_A,PATIENT_001,SAMPLE_001,path/to/samples/SAMPLE_001,path/to/phased/SAMPLE_001.pisces.phased.vcf,path/to/fused/SAMPLE_001.pisces.phased.snpeff.fused.vcf
```

`phased_vcf` is optional (the column, or a cell, may be empty). When it is set, that VCF replaces the folder's Pisces VCF for mutations and the CNV depth QC, and mutations get phasing columns (see [Phasing](#phasing)). `fused_vcf` is optional too and needs `phased_vcf` (see [Fused variants](#fused-variants)).

Each sample folder must contain:

- `analysis_*_export.tsv` — structural variant / CNA export
- `*-basespace-pisces.final.vcf.gz` — compressed VCF for mutation calling
- `*-basespace-cnv.final.vcf` — CNV VCF for segmentation (`CN` FORMAT field required)

**Linking file** (`linking_file.txt`, tab-separated) — maps anonymized → real IDs:

```
sample_id	deanon_sample_id	deanon_patient_id
SAMPLE_001	PATIENT_001	PATIENT_001
```

One patient may have multiple rows (one per sample). When the samplesheet holds several runs of one linking-file sample (same `subject_id`, e.g. repeats kept by the screening file), each run becomes its own sample of that patient, named `<deanon_sample_id>_rep1`, `_rep2`, … in run order, with a copy of the sample's clinical row; a sample with one run keeps its plain ID. `deanon_patient_id` is used to filter `data_clinical_patient.txt` to only patients whose samples are in the samplesheet.

**Patient file** (tab-separated): `patient_id`, `moh_id`, `age`, `sex`, `os_status`, `os_months`, `smoking_history`. `moh_id` is carried through to the `MOH_ID` column of `data_clinical_patient.txt`.

**Sample file** (tab-separated): `sample_id`, `patient_id`, `cancer_type`, `cancer_type_detailed`, `sample_type`, `primary_tumor_site`, `metastatic_tumor_site`, `tumor_purity`

All listed columns are required. Other columns are ignored. `Unknown` and empty values become `NA`. See `assets/patient_file.txt` and `assets/sample_file.txt` for examples.

> The `sample_id` column in the sample file must use the **deanonymized** (real) sample IDs — the same values that appear in the `deanon_sample_id` column of the linking file. Outputs are scoped to the samplesheet: only samples present in the samplesheet appear in `data_clinical_sample.txt`, `data_clinical_patient.txt`, and `case_lists/`, even if the sample file and patient file contain additional entries.

> Samples whose `subject_id` is not in the linking file's first column (case-insensitive) are dropped before processing, with a warning and a list in `<outdir>/qc/unlinked_samples.tsv`: without a linking row they could only reach cBioPortal under their anonymised ID, which the validator rejects.

### 2. Run the pipeline

```bash
nextflow run main.nf \
  --input samplesheet.csv \
  --outdir results/ \
  --patient_file patient_file.txt \
  --sample_file sample_file.txt \
  --linking_file linking_file.txt \
  --mafsmith_data /path/to/mafsmith_home/ \
  --study_id my_study
```

VCF → MAF uses [mafsmith](https://github.com/nf-osi/mafsmith) + fastVEP (GRCh37, PASS records only), run from the `mafsmith-fastvep` container (see [Containers](#containers)).

`--mafsmith_data` is optional. When it is omitted, empty or `null`, the GRCh37 reference bundle (Ensembl GRCh37.87, the final GRCh37 gene set) is downloaded once into `assets/mafsmith/` and reused by later runs. A pre-staged bundle must contain `GRCh37/reference.fa` and `GRCh37/genes.gff3.gz`. `MAFSMITH` fails if either file is missing or empty.

`HGVSp` / `HGVSp_Short` use one transcript per gene from `--mafsmith_custom_enst` (default `assets/grch37_mskcc_canonical_transcripts.txt.gz`: the Genome Nexus MSKCC canonical transcripts cBioPortal uses, e.g. BRAF `ENST00000288602`; see [Preferred transcripts](#preferred-transcripts)). GRCh37.87 marks no transcript as canonical, so without the list mafsmith takes the longest cDNA, and BRAF V600E (rs113488022) came out as `p.V208E`. Samples already in `--outdir` keep the protein changes they were annotated with: delete `{outdir}/samples/*/*_mutations.txt` to re-annotate them.

> A `-stub-run` with `--skip_mafsmith false` stores an **empty** `assets/mafsmith/`. Delete it afterwards, or later real runs will reuse it and fail on the missing reference files.

Skip VCF → MAF conversion if MAFs already exist:

```bash
nextflow run main.nf ... --skip_mafsmith true
```

Filter mode applies QC thresholds using the sample's `analysis_*_export.tsv`. By default it is off and everything is kept:

```bash
nextflow run main.nf ... --filter_tsv_variants true
```

| Data      | Kept in filter mode                                                                                              | Params (default)                                          |
| --------- | ---------------------------------------------------------------------------------------------------------------- | --------------------------------------------------------- |
| Mutations | Position overlaps a TSV row with `Depth` ≥ 250 and `VAF` ≥ 0.03 (`chr` prefix ignored)                           | `--mutation_min_depth` (250), `--mutation_min_vaf` (0.03) |
| CNAs      | Raw `Copy Number` ≥ 6, so all deletions are dropped                                                              | `--cna_min_copy_number` (6)                               |
| Fusions   | Taken from the TSV, even when a `*-star-fusion.final.vcf` exists. `Supporting Reads` summed per gene pair ≥ 1000 | `--sv_min_supporting_reads` (1000)                        |

With `--fusion_metrics <file.tsv>`, fusions come from that one cohort-wide TSV instead of each sample's export TSV or STAR-Fusion VCF. Its `###` lines are skipped, the `#Sample` line is the header, and rows are matched to samples on `#Sample`: the samplesheet `sample_id`, the sample folder name, or the folder name without its leading `NNNN_` (folder `1000_23BM004967-1-A01-1` matches `23BM004967-1-A01-1`), ignoring case. Gene names come from `GeneA`/`GeneB`, or from `Fusion` (`ROS1--CD74`) when those hold Ensembl placeholders. Only `Junction Read Count` (reads across the fusion breakpoint) and `ZR-score` are used as metrics; `Junction Read Count` becomes `Tumor_Variant_Count` and `ZR-score` the `FusionMetrics.ZR_score` column of `data_sv.txt` (`NA` for fusions from other sources). `meta_sv.txt` then declares `namespaces: FusionMetrics`, so cBioPortal shows the ZR-score in its structural variant tables. `Total Reads` is ignored: it is the sample's library size, the same for every fusion of a sample. Fusions are per-sample outputs, so samples already in `--outdir` keep their old fusions: delete `{outdir}/samples/*/*_sv.txt` to rebuild them.

`data_seg.txt` is not filtered. Filter mode runs per sample, so samples already in `--outdir` are not re-filtered. Use a fresh `--outdir` when you turn it on or change a threshold.

Optional filters on the merged data. They are off by default and, unlike filter mode, also apply to samples already in `--outdir`:

| Filter       | Drops                                                                                                                                                                                          | Params (default)                                                                                                                                           |
| ------------ | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------- |
| gnomAD       | Mutations with a gnomAD allele frequency > 0.01 in any ancestry (exomes or genomes), unless ClinVar calls them Pathogenic or Likely pathogenic (see [gnomAD frequencies](#gnomad-frequencies)) | `--filter_gnomad_af` (false), `--max_gnomad_af` (0.01), `--gnomad_af_columns` (`gnomAD.AF_max`), `--clinvar_keep_classes` (`Pathogenic,Likely_pathogenic`) |
| VAF          | Mutations with VAF (`t_alt_count / t_depth`) > 0.5                                                                                                                                             | `--filter_vaf` (false), `--max_vaf` (0.5)                                                                                                                  |
| CNV depth QC | A sample's CNV calls, unless ≥ 95% of its PASS Pisces variants have depth ≥ 250. The sample is left out of the CNA case lists; mutations and SVs are kept                                      | `--filter_cnv_depth` (false), `--cnv_min_depth` (250), `--cnv_min_depth_fraction` (0.95), `--cnv_depth_pass_only` (true)                                   |

Values equal to a threshold are kept, and a missing gnomAD or VAF value never drops a mutation. The CNV depth QC writes `qc/cnv_depth_qc.tsv`.

#### Screening file

`--screening_file <file.csv>` applies the cohort sample-QC list (the combined CSV: `;`-separated, UTF-8 with or without BOM, columns `sample_id`, `exclude_reasons` (`|`-joined) and `rna_inconclusive`). The `status` column is ignored; what happens to a sample depends only on its reasons. A row's `sample_id` matches the sample folder name without its leading `NNNN_` (`23BM004967-1-A01-1`), the whole folder name or the samplesheet `sample_id`, ignoring case.

| Screening entry                                                                                   | Effect                                                                                                                                 | Param (default)                   |
| ------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------- | --------------------------------- |
| Reason `repeat`, `low_target_coverage`, `QC_metrics_missing`, `QC_metrics_not_found` or `bad_rna` | Sample excluded: left out of every data file, the clinical files and the case lists                                                    | `--screening_exclude_reasons`     |
| Reason `No_supporting_reads_info` or `No_supporting_reads_for_fusion`                             | The sample's fusions are dropped and it is left out of `cases_sv.txt` (`NA` for SV in the gene panel matrix): not profiled for fusions | `--screening_drop_fusion_reasons` |
| `rna_inconclusive` = `yes`                                                                        | `RNA_QUALITY` = `Bad` in `data_clinical_sample.txt` (`NA` for the others)                                                              |                                   |

Exclusion wins when a sample has both kinds of reasons. A reason in neither list gets a warning and is ignored. The decisions are written to `qc/screening.tsv`. Like the merged-data filters, screening applies to samples already in `--outdir`.

#### Phasing

With phased VCFs in the samplesheet, `data_mutations.txt` gets four columns, shown in cBioPortal's mutation table (`namespaces: Phasing` in `meta_mutations.txt`):

- `Phasing.Status`: `CIS` when another mutation of the sample has its alt on the same haplotype of the same WhatsHap phase set, else `TRANS` when one has it on the other haplotype, else `NA` (unphased, homozygous, or alone in its phase set). CIS variants likely alter the same protein molecule; TRANS variants likely give separate altered proteins.
- `Phasing.Set`: the phase set (`PS`).
- `Phasing.Cis_Partners` / `Phasing.Trans_Partners`: the partner mutations (`GENE p.X123Y`, or `chr:pos ref>alt`), `;`-separated.

Partners are the mutations in the sample's MAF before the merged-data filters, so a partner later dropped (e.g. by gnomAD) is still listed. Samples already in `--outdir` are not re-phased: delete `{outdir}/samples/<id>/<id>_mutations.txt` to phase them.

#### Fused variants

A fused VCF holds the phased VCF's variants with some cis variants fused into one multi-base substitution and annotated by SnpEff. A fusion is used only when all its changed bases are in **one codon**, so that it describes a single amino-acid change:

- The codon is read from SnpEff's `HGVS.c` (`c.A_B`). Every protein-coding transcript in which the fusion lies in the coding sequence must put `A` and `B` in the same codon. Intronic and UTR annotations are ignored. A fusion with no coding annotation, or one that crosses an exon boundary, fails.
- **Same codon:** the fused record replaces its parts. Its annotation comes from fastVEP like every other mutation (SnpEff is only used for the codon test). Its `Phasing.Fused_From` column lists the parts (`chr:pos ref>alt`, `;`-separated); it is `NA` on other rows.
- **Different codons** (e.g. SMO `c.1371_1372`, codons 457/458): the fusion is dropped, and its parts from the phased VCF are kept as separate mutations.
- A variant present in both VCFs, for example an MNV that Pisces called itself, is left as it is.
- If a fusion fails the test but the phased VCF does not hold its parts, it is kept, with a warning.

Each decision is written to `{outdir}/samples/<id>/<id>_codon_fusion.tsv`. Samples already in `--outdir` are not re-fused: delete `{outdir}/samples/<id>/<id>_mutations.txt` to rebuild them.

#### Gene panel

`--gene_panel <file.tsv>` lists which genes the panel covers for each data type. Nothing is removed: `data_mutations.txt`, `data_cna.txt` and `data_sv.txt` get an `info.on_panel` column, `true` when the gene is listed for that type and `false` otherwise. A fusion is `true` only when both partners are listed (EML4-ALK is `false` unless `EML4` is listed too). cBioPortal shows the column in its tables (the `info` namespace is declared in the meta files). Like the filters above, it runs on the merged data, so samples already in `--outdir` are flagged too. The file is tab-separated, with one row per gene and type (`fusion` means the same as `sv`; `#` lines are ignored):

```
gene	type
TP53	mutation
ERBB2	cna
ALK	sv
```

Every type needs at least one gene, otherwise the run stops, so that a typo cannot mark a whole data type off-panel. From the same file the pipeline writes the cBioPortal gene panel files:

- `gene_panels/gene_panel_<study_id>_{mutation,cna,sv}.txt`: one panel definition per type
- `data_gene_panel_matrix.txt` + `meta_gene_panel_matrix.txt`: every sample in the samplesheet is profiled with these panels (samples that failed the CNV depth QC get `NA` for CNA)

With the matrix, cBioPortal computes a gene's frequency over every sample profiled for that gene, i.e. the whole cohort, instead of only the samples that have data of that type. Genes not on the panel show as not profiled. **Import the panel definitions before the study**, once per new or changed panel:

```bash
importGenePanel.pl --data gene_panels/gene_panel_<study_id>_mutation.txt   # and _cna, _sv
```

`--exclude_genes` (comma-separated, default `DDR2`) removes genes whether or not they are on the panel, and with or without `--gene_panel`: their mutations and CNAs, and every fusion with an excluded partner. Excluded genes are also left out of the panel definitions. `--exclude_genes ''` turns it off.

Samples processed by an older version (which removed off-panel rows) only get those rows back after deleting `<outdir>/samples/<id>/`.

Segment data (`data_seg.txt`, `meta_seg.txt`) is off by default. cBioPortal computes _Fraction Genome Altered_ from it, which is not meaningful for an amplicon panel:

```bash
nextflow run main.nf ... --include_seg true [--seg_mean_mode log2|cn]
```

`log2` (default) writes `log2(CN/2)` and keeps CN=2 segments; `cn` writes the raw copy number and drops CN=2. Segments are only computed with `--include_seg true`; turning it on later builds them for cached samples without reprocessing anything else. After changing the mode, delete `{outdir}/samples/*/*_seg.txt`. A study already imported with segment data keeps its FGA values until it is deleted and re-imported.

#### gnomAD frequencies

With `--filter_gnomad_af true`, the pipeline looks up each mutation in [Genome Nexus](https://www.genomenexus.org), the service cBioPortal uses for its own gnomAD and ClinVar columns, and adds these columns to `data_mutations.txt`:

- `gnomADe_AF` (gnomAD v2.1.1 exomes), `gnomADg_AF` (genomes) and `gnomAD.AF` (both combined, the value cBioPortal shows)
- `gnomAD.AF_max`: the highest of the total and the eight ancestry frequencies (afr, amr, asj, eas, fin, nfe, oth, sas), exomes and genomes taken apart; `gnomAD.AF_max_pop` says which one, e.g. `exome_nfe`
- `ClinVar.CLNSIG` (e.g. `Pathogenic/Likely_pathogenic`) and `ClinVar.CLNSIGCONF` (the breakdown of a conflicting call, e.g. `Pathogenic(3)|Uncertain_significance(1)`)

The `gnomAD.*` and `ClinVar.*` columns also appear in the cBioPortal mutation table.

- **gnomAD:** a mutation is dropped when `gnomAD.AF_max` is above `--max_gnomad_af` (0.01), so one ancestry above the threshold is enough. A mutation at or below the threshold, or one gnomAD has never seen, is always kept. Use `--gnomad_af_columns gnomAD.AF` for the previous combined-total rule.
- **ClinVar exception:** a mutation above the threshold is still kept when its ClinVar classification includes one of `--clinvar_keep_classes` (default `Pathogenic,Likely_pathogenic`; `Pathogenic/Likely_pathogenic` and `Pathogenic, low penetrance` count). A conflicting call counts when its breakdown lists one of them, even next to benign entries. A mutation ClinVar has never seen gets no exception. Set `--clinvar_keep_classes ''` to filter on gnomAD alone.
- Genome Nexus sometimes answers without the gnomAD data. Variants missing gnomAD or ClinVar data are asked again (up to five more times, in smaller and smaller batches) before being treated as absent, which can add up to 2.5 min to the step.

- The step needs **outbound HTTPS** from the node it runs on. If Genome Nexus can't be reached, the run fails rather than keeping every mutation.
- Only the variant (chromosome, positions, alleles) is sent, never sample or patient IDs.
- To use a self-hosted Genome Nexus (GRCh37), set `--genome_nexus_url`.

Boolean flags accept `true`/`false` on the command line. Nextflow 26 passes CLI values as strings, so the pipeline converts them explicitly.

Resume a previous run:

```bash
nextflow run main.nf ... -resume
```

#### Preferred transcripts

`assets/grch37_mskcc_canonical_transcripts.txt.gz` is the default `--mafsmith_custom_enst`. It was built on 2026-11-05 from the [genome-nexus-importer](https://github.com/genome-nexus/genome-nexus-importer) repository, commit `dddb2880cd4a23d5d8d25d573fcfcb5fb2ade9bf`, file [`data/grch37_ensembl92/export/ensembl_biomart_canonical_transcripts_per_hgnc.txt`](https://github.com/genome-nexus/genome-nexus-importer/blob/dddb2880cd4a23d5d8d25d573fcfcb5fb2ade9bf/data/grch37_ensembl92/export/ensembl_biomart_canonical_transcripts_per_hgnc.txt). That table gives one transcript per HGNC gene for several sources. The asset takes column 12, `mskcc_canonical_transcript`: the MSKCC isoform overrides (`data/common_input/isoform_overrides_at_mskcc_grch37.txt`, 522 genes) and, for every other gene, the Ensembl transcript Genome Nexus would pick. These are the transcripts Genome Nexus and cBioPortal use for GRCh37.

The file has one `ENST<tab>gene` line per transcript (40,425 lines). mafsmith reads only the first column and skips `#` lines. Entries that are not a plain `ENST…` ID (`None`) are left out, and so is any transcript listed for a second gene. IDs are unversioned on purpose: fastVEP writes transcript IDs without a version, so `ENST00000288602.6` would never match.

To rebuild it (for example from a newer commit):

```bash
SHA=dddb2880cd4a23d5d8d25d573fcfcb5fb2ade9bf
curl -sL https://raw.githubusercontent.com/genome-nexus/genome-nexus-importer/$SHA/data/grch37_ensembl92/export/ensembl_biomart_canonical_transcripts_per_hgnc.txt > canonical.txt
{
  echo "# Preferred GRCh37 transcripts for mafsmith vcf2maf --custom-enst (one per gene; first column is read)."
  echo "# Source: genome-nexus/genome-nexus-importer@$SHA"
  echo "#   data/grch37_ensembl92/export/ensembl_biomart_canonical_transcripts_per_hgnc.txt, column mskcc_canonical_transcript"
  echo "#   (MSKCC isoform overrides, else Ensembl longest), the transcripts Genome Nexus / cBioPortal use."
  echo "# IDs are unversioned: fastVEP writes CSQ Feature without the version, and a versioned ID never matches."
  printf '# enst_id\thgnc_symbol\n'
  awk -F'\t' 'NR>1 && $12~/^ENST[0-9]+$/ && !seen[$12]++ {print $12"\t"$1}' canonical.txt
} | gzip -n > assets/grch37_mskcc_canonical_transcripts.txt.gz
```

After changing the list, delete `{outdir}/samples/*/*_mutations.txt` so existing samples are annotated again.

### Containers

| Label      | Param                  | Default                                                      | Definition                                     |
| ---------- | ---------------------- | ------------------------------------------------------------ | ---------------------------------------------- |
| `python`   | `--python_sif`         | local `.sif`                                                 | `containers/python-ampliseq.def`               |
| `mafsmith` | `--mafsmith_container` | `oras://ghcr.io/crchum-citadel/mafsmith-fastvep:0.1.0-0.4.0` | `containers/mafsmith-fastvep_v0.1.0-0.4.0.def` |

The ghcr images are private; log in first with `apptainer registry login`. To build locally instead, see [`containers/README.md`](containers/README.md).

### Testing

```bash
./nf-test test tests/modules --profile=+apptainer   # all module tests (MAFSMITH pulls the mafsmith image)
nextflow run main.nf -profile test,apptainer        # end-to-end on assets/ test data (skip_mafsmith=true)
```

### Incremental runs

When new samples are added to the samplesheet, re-running with the same `--outdir` automatically skips samples already processed. Only new samples go through per-sample steps; the merge and downstream steps re-run over all samples.

```bash
# Initial run
nextflow run main.nf --input samplesheet_v1.csv --outdir results/ ...

# Later — add new samples to the samplesheet and re-run
nextflow run main.nf --input samplesheet_v2.csv --outdir results/ ...
# → existing samples skipped, new samples processed, outputs updated
```

A sample is skipped when all three files exist under `results/samples/{sample_id}/`:
`{sample_id}_sv.txt`, `{sample_id}_cna.txt`, `{sample_id}_mutations.txt`. With `--include_seg true`, `{sample_id}_seg.txt` is built for any sample that lacks it, without reprocessing the rest.

### Running standalone scripts (without Nextflow)

The full transformation can also be run via:

```bash
# Edit hardcoded paths at the top of the script first
bash bin/run_pipeline.sh
```

Or run individual scripts from within the output directory:

```bash
cd /path/to/output

python3 /path/to/bin/format_tsv_to_sv.py       <analysis_export.tsv> <SAMPLE_ID>
python3 /path/to/bin/format_cna.py       <analysis_export.tsv> <SAMPLE_ID>
python3 /path/to/bin/format_mutations.py data_mutations.txt    <linking_file>
python3 /path/to/bin/format_sv.py        data_sv.txt           <linking_file>
python3 /path/to/bin/format_cna_deanon.py data_cna.txt         <linking_file>
python3 /path/to/bin/vcf_to_seg.py        <cnv.vcf>             <SAMPLE_ID>
python3 /path/to/bin/seg_deanon.py        data_seg.txt          <linking_file>
python3 /path/to/bin/clinical_patients_format.py <patient_file> <linking_file>
python3 /path/to/bin/clinical_sample_format.py   <sample_file> <linking_file>
```

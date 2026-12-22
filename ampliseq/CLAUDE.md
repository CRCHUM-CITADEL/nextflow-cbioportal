# CLAUDE.md — ampliseq

Ampliseq VCFs + TSV exports + clinical files → cBioPortal. HPC-only (SLURM + Apptainer).

## Structural Differences from oncoanalyser/dragen

- No `conf/` directory (config inline in `nextflow.config`), no `modules/nf-core/`
- Test data in `assets/` (no `test_data/` subdirectory)
- Container labels: `python` → `params.python_sif`; `mafsmith` → `params.mafsmith_container`

## Key Rules

```bash
# Run tests (from ampliseq/ directory) — local ./nf-test binary; `+` appends to nf-test.config's `test` profile
./nf-test test tests/modules --profile=+apptainer        # all module tests; MAFSMITH pulls the private ghcr image
./nf-test test tests/modules/package_cbioportal.nf.test --profile test   # what CI runs (no containers)

# Run locally with test data (skips mafsmith)
nextflow run main.nf -profile test,apptainer

# Run with real data
nextflow run main.nf -profile apptainer \
  --input samplesheet.csv \
  --outdir results/ \
  --patient_file patient_file.txt \
  --sample_file sample_file.txt \
  --linking_file linking_file.txt \
  --mafsmith_data /path/to/mafsmith_home/ \
  --study_id my_study

# Resume a failed/interrupted run
nextflow run main.nf ... -resume
```

The `test` profile runs mafsmith (needs the mafsmith image; the bundle is downloaded once into `assets/mafsmith`). It also uses the new input formats: `assets/samplesheet.csv` has `phased_vcf` and `fused_vcf` columns (SAMPLE_001 → `assets/phased/SAMPLE_001.pisces.phased.vcf` + `assets/fused/…snpeff.fused.vcf`; others empty = Pisces fallback), two runs of subject `1sample_001` (`SAMPLE_001`, `SAMPLE_001_RUN2` → `REAL_001_01_rep1`/`_rep2`) and `1sample_099_01`, whose subject is not in the linking file (dropped, listed in `qc/unlinked_samples.tsv`), and `screening_file` = `assets/screening_file.csv` (SAMPLE_002: fusions dropped + `RNA_QUALITY` Bad). Module tests that need no screening set `screening_file = null`.

Nextflow: **26.04.4 minimum** (`nextflowVersion '!>=26.04.4'`); the ampliseq CI job overrides `NXF_VER` to 26.04.4 (the workflow-wide default is still 25.10.2 for the other pipelines). See **Nextflow 26 notes** below before touching params or `publishDir`.

---

## Workflow Architecture

The main DAG in `workflows/ampliseq-cbioportal.nf` orchestrates 3 subworkflows and 2 standalone modules:

```
ch_samplesheet
  │
  ├─ SCREEN_SAMPLES (module, screening_file) ── qc/screening.tsv → excluded samples removed from ch_samplesheet;
  │                                               fusion-drop and bad-RNA ID lists
  │
  ├─ branch → existing (skip) / new_sample
  │
  ├─ PER_SAMPLE_FORMAT (subworkflow) ── new samples only
  │    ├─ FORMAT_SV         (TSV → _sv.txt)
  │    ├─ FORMAT_CNA        (TSV → _cna.txt)
  │    └─ [FUSE_CODON_VARIANTS, fused_vcf rows] → MAFSMITH (+ DOWNLOAD_MAFSMITH → PREPARE_MAFSMITH) → FILTER_MUTATIONS or PASSTHROUGH_MUTATIONS → _mutations.txt
  │
  ├─ FILTER_LINKING (module) ── restrict linking file to samplesheet samples
  │
  ├─ MERGE_DEANON (subworkflow) ── merge all per-sample files + deanonymise
  │    ├─ MERGE_{SV,CNA,MUTATIONS}
  │    ├─ FILTER_GENE_PANEL_{MUTATIONS,CNA,SV} (gene_panel: info.on_panel; exclude_genes)
  │    ├─ ANNOTATE_GNOMAD                    (filter_gnomad_af; Genome Nexus API)
  │    ├─ FILTER_MUTATIONS_AF                (filter_gnomad_af)
  │    ├─ FILTER_SCREEN_SV                   (screening_file: fusion-drop samples; FILTER_SAMPLES alias)
  │    ├─ MAF_PHASING                        (Phasing.* always present, na-filled, partners re-checked)
  │    └─ DEANON_{MUTATIONS,SV,CNA}
  │
  ├─ STUDY_METADATA (subworkflow) ── clinical files + meta + case lists
  │    ├─ CLINICAL_PATIENTS / CLINICAL_SAMPLES
  │    ├─ WRITE_CASE_LISTS / WRITE_META
  │    └─ WRITE_GENE_PANELS                  (gene_panel: panel definitions + gene panel matrix)
  │
  └─ PACKAGE_CBIOPORTAL (module) ── tar.gz all outputs for transfer
```

**Key branching logic:** VCF→MAF is always mafsmith + fastVEP (GRCh37, PASS records only; `skip_mafsmith` and stub MAFs were removed 2026-12-08). `params.filter_tsv_variants` (default false) turns on **filter mode**, which applies QC thresholds (all params, defaults shown) to three data types; with it off everything is kept:

- **Mutations** → FILTER_MUTATIONS instead of PASSTHROUGH_MUTATIONS: keep a MAF row only if its `[Start_Position, End_Position]` overlaps (inclusive, `chr` ignored) a TSV row with numeric `Depth >= mutation_min_depth` (250) and `VAF >= mutation_min_vaf` (0.03). Depth/VAF come from the TSV. CNV/fusion rows have `N/A` there, so they are never match regions: a fusion row can span tens of Mb. Alleles are not compared.
- **CNA** → `format_cna.py --min-copy-number`: keep rows with raw `Copy Number >= cna_min_copy_number` (6, before the half-up rounding). `Confidence` is not used (the `cna_confidence` param was removed). Every deletion is dropped and every kept gene is Value 2.
- **Fusions** → FORMAT_SV ignores any `*-star-fusion.final.vcf` and runs `format_tsv_to_sv.py --min-supporting-reads`: `Supporting Reads` summed per `(Genes, Breakend Genes)` pair (`N/A` = 0), and every row of a pair whose total is `>= sv_min_supporting_reads` (1000) is kept.
- **Fusions with `fusion_metrics`** (see below) → `fusion_metrics_to_sv.py --min-junction-reads sv_min_supporting_reads`, per fusion row on `Junction Read Count` (no pair summing); a non-numeric value fails its filter. No ZR-score filter (`sv_min_zr_score` removed 2026-12-08).
- A missing `Depth`/`VAF` column fails the task in filter mode.

FILTER_MUTATIONS runs `bin/filter_mutations.py` (it used to be an inline awk program).

**Post-merge filters** (each a param). They run in MERGE_DEANON on the merged, not yet remapped files, so unlike filter mode they also re-filter samples cached in `--outdir`:

- **Gene panel** (`gene_panel`, TSV `gene` + `type` = `mutation`/`cna`/`sv`, `fusion` = `sv`; null = off): **flags, never drops**. `FILTER_GENE_PANEL_{MUTATIONS,CNA,SV}` (`bin/filter_gene_panel.py`) run first, on the merged files (so Genome Nexus is asked less), and add (or overwrite in place) an `info.on_panel` column, `true`/`false`: a mutation/CNA row is on the panel when `Hugo_Symbol` is listed for its type, an SV row only when `Site1_Hugo_Symbol` **and** `Site2_Hugo_Symbol` both are (an empty partner is off-panel; Justin's choice, 2026-11-25: EML4-ALK is `false` unless EML4 is listed). Off-panel rows used to be dropped. Case-insensitive; a type with no genes fails the task, so a typo cannot flag a whole data type `false`. WRITE*META then declares the `info` namespace in `meta_mutations.txt`, `meta_sv.txt` and `meta_cna.txt` (`format_meta.py --namespaces`/`--sv-namespaces`/`--cna-namespaces`, merged with `gnomAD,ClinVar` / `FusionMetrics`), so cBioPortal imports the column; only with a panel, since the validator rejects a namespace without a matching column. The same script also runs at the end of `FORMAT_SV`, `FORMAT_CNA` and `FILTER_MUTATIONS`/`PASSTHROUGH_MUTATIONS` (`gene_panel` input, `[]` when off; always called, an empty `--panel`/`--exclude` means unset), so the published `samples/<id>/<id>*{sv,cna,mutations}.txt` carry the flag too; the post-merge pass re-flags cached samples against the current panel. From the same file`WRITE_GENE_PANELS` (`bin/write_gene_panels.py`, in STUDY*METADATA) writes `gene_panels/gene_panel*<study*id>\*<type>.txt`(stable_id`<study\*id>\*<type>`, for `importGenePanel.pl`, which must run before the study import; `exclude_genes`are left out) and`data_gene_panel_matrix.txt`+ meta: every linking-file sample ×`mutations`/`cna`/`structural_variants`(the profile stable_ids of`format_meta.py`), screening fusion drops included. The matrix makes cBioPortal count every sample as profiled, so frequencies use the whole cohort (SV used to show e.g. 21/48 profiled). PACKAGE_CBIOPORTAL copies`gene_panels/` into the study folder (`[]` input without a panel).
- **Gene exclusion** (`exclude_genes`, comma-separated, default `DDR2`, `''` = none; Justin's rule, 2026-11-25): `filter_gene_panel.py --exclude` drops a mutation/CNA row whose `Hugo_Symbol` is listed and a fusion when **either** partner is, on the panel or not, and with or without `gene_panel`. Same per-sample and post-merge passes as the panel flag (the post-merge FILTER*GENE_PANEL*_ run when `gene_panel` **or** `exclude_genes` is set), so DDR2 never reaches `samples/<id>/_`or`data\_\*.txt`. Modules read the param directly (`params.exclude_genes`, `'null'`= none); it is interpolated into the script, so changing it reruns the task on`-resume`.
- **gnomAD** (`filter_gnomad_af`, `max_gnomad_af` 0.01, `gnomad_af_columns` `gnomAD.AF_max`): ANNOTATE_GNOMAD fetches the frequencies from Genome Nexus (see **gnomAD** below), then FILTER_MUTATIONS_AF (`bin/filter_mutations_af.py`) drops a mutation whose highest listed gnomAD AF is `> max_gnomad_af`, unless the ClinVar exception below applies. At or below the threshold a row is always kept. The default `gnomAD.AF_max` is the highest of the total + 8 ancestries, exomes and genomes apart, so **any one ancestry** above the threshold drops the row; `gnomAD.AF` (combined total, what cBioPortal shows) restores the old rule.
- **ClinVar exception** (`clinvar_keep_classes` `Pathogenic,Likely_pathogenic`; empty = none): a row above `max_gnomad_af` is kept when a `/`/`|`/`;`-separated term of `ClinVar.CLNSIG` is a kept class (or a kept class + `,_qualifier`, e.g. `Pathogenic,_low_penetrance`); terms are lowercased, spaces → `_`. A `Conflicting_…` call counts when `ClinVar.CLNSIGCONF` (`Pathogenic(3)|Benign(1)`, counts stripped) lists a kept class, so any P/LP entry wins. Empty `ClinVar.CLNSIG` or no such column = no exception. Justin's rule (2026-11-04) replaced the standalone `filter_clinvar` (which dropped every variant not P/LP/VUS, even rare ones).
- gnomAD: the threshold is strict (`=` is kept); blank/`.`/non-numeric values never drop a row, and a missing gnomAD column skips the filter with a warning. ANNOTATE_GNOMAD always runs before FILTER_MUTATIONS_AF, so `ClinVar.CLNSIG` is only absent in standalone use.
- **Removed 2026-12-08** (Justin): CNV depth QC (`filter_cnv_depth`, `cnv_min_*`, `cnv_depth_pass_only`), the VAF filter (`filter_vaf`, `max_vaf`), SEG export (`include_seg`, `seg_mean_mode`), `sv_min_zr_score` and `skip_mafsmith`. Every sample is profiled for CNA.

---

## Screening file and phasing

**Screening file** (`screening_file`, null = off): the combined sample QC CSV (`;`, BOM ok; `sample_id`, `exclude_reasons` `|`-joined, `rna_inconclusive`), built from the four OneDrive QC lists (repeats, missing data, target coverage, RNA aligned reads). `SCREEN_SAMPLES` (`bin/screen_samples.py`) matches each samplesheet row on `sample_id` / folder name / folder name without `^\d+_` (`bin/sample_ids.py`, shared with `fusion_metrics_to_sv.py` and `generate_samplesheet.py`) and writes `qc/screening.tsv` (`action` = exclude > drop_fusions > keep, `rna_bad`). **The `status` column is ignored** (Justin's rules, 2026-12-02): it says EXCLUDE for `No_supporting_reads_info`, which must only drop fusions.

- `screening_exclude_reasons` (`repeat,low_target_coverage,QC_metrics_missing,QC_metrics_not_found`): the sample is filtered out of `ch_samplesheet` right at the start (`ch_samplesheet_kept`), so it is in no data/clinical file or case list. Its cached `samples/<id>/` stays on disk, unmerged.
- `screening_drop_fusion_reasons` (`No_supporting_reads_info,No_supporting_reads_for_fusion`): `FILTER_SCREEN_SV` drops its rows from the merged `data_sv.txt` (cached samples too), but it stays **profiled** for SV (Justin, 2026-12-09): it is in `cases_sv.txt` and has the SV panel in the gene panel matrix, so it counts in the denominator as a sample with no fusion (it used to be left out, `--sv-failed`, removed).
- `rna_inconclusive` = yes, or the reason `bad_rna` (`RNA_BAD_REASONS`; Justin, 2026-12-21: it must not exclude the sample): `clinical_sample_format.py --rna-quality --rna-bad …` adds `RNA_QUALITY` (`Bad`, else `Good`, never NA; Justin, 2026-12-09) to `data_clinical_sample.txt`; the column exists only with a screening file.
- Reasons are case-insensitive; an unknown reason warns and is ignored. The three ID lists travel as `val` lists, `[]` when off.

**Phased VCFs** (optional samplesheet column `phased_vcf`, filled by `generate_samplesheet.py --phased-vcf-dir`; no pipeline param): WhatsHap-phased Pisces VCFs (`<name>.pisces.phased.vcf[.gz]`, `<name>` = folder name without `^\d+_`, else folder name, else sample_id). When set, the file **replaces** the folder's Pisces VCF in MAFSMITH (`tuple(meta, folder, vcf)`, `vcf = []` = find the folder's Pisces VCF). MAFSMITH then runs `maf_add_vcf_annotations.py --phasing`: a record is phased when GT has `|`, its alt is on exactly one haplotype and FORMAT/PS is set; MAF rows sharing chromosome + PS are CIS (same haplotype) or TRANS. Columns `Phasing.Status` (CIS if any cis partner, else TRANS, else na), `Phasing.Set`, `Phasing.Cis_Partners`, `Phasing.Trans_Partners` (`GENE HGVSp_Short`, else `chr:pos ref>alt`), `Phasing.New_Protein_Group`. **Always present, never empty** (Justin, 2026-12-08): `bin/maf_phasing.py` (`finalize`, also called by `maf_add_vcf_annotations.py`, which writes all-`na` columns without `--phasing`) adds missing columns and turns empty/`NA` cells into lowercase `na` (`MISSING`; Justin, 2026-12-09: cBioPortal hides `NA` and empty as missing, `na` is displayed). `finalize` does the same to the AF/gnomAD/ClinVar columns that exist (`NA_FILLED`: `AF`, `gnomADe_AF`, `gnomADg_AF`, `gnomAD.AF`, `gnomAD.AF_max`, `gnomAD.AF_max_pop`, `ClinVar.CLNSIG`, `ClinVar.CLNSIGCONF`), never adding them, so cached files get `na` on the merged pass too; `MAF_PHASING` runs it on the merged MAF after every filter, where it also removes partners no longer in the MAF (same `Tumor_Sample_Barcode` + chromosome + `Phasing.Set`, matched on the partner label) and recomputes Status/Set. So cached, unphased and filtered samples all get valid cells, and WRITE_META always declares `Phasing`. `Phasing.New_Protein_Group` = `true` when the row and a remaining CIS partner are both protein-changing (`HGVSp_Short` set, not ending `=`) in the same `Hugo_Symbol` (one protein molecule carries both changes), `false` for other phased rows, `na` when Status is `na`; computed on the merged MAF, so cached phased samples get it too. **Fused VCFs** (optional column `fused_vcf`, needs `phased_vcf` or the run stops; `generate_samplesheet.py --fused-vcf-dir`, `<name>.pisces.phased.snpeff.fused.vcf[.gz]`):

- **Same-codon rule** (Justin, 2026-12-07): `FUSE_CODON_VARIANTS` (`bin/fuse_codon_variants.py`, in PER_SAMPLE_FORMAT, mafsmith path only) builds `<id>.codon_fused.vcf`, which becomes MAFSMITH's `vcf`.
- **What counts as fused:** a fused record is one absent from the phased VCF (chrom/pos/ref/alt). Records in both, such as Pisces' own MNVs, which can cross codons (BRAF `CC>AT`), pass through and are reported as `native_mnv`. Its parts are the phased substitutions inside its span whose changed bases match its ALT.
- **Codon test:** a fusion is kept only when every SnpEff ANN entry of its ALT whose `HGVS.c` is in the CDS has `(A-1)//3 == (B-1)//3`, with a span of exactly the changed bases. `n.`, intronic and UTR entries are ignored; mixed (exon boundary) entries fail; no CDS entry fails.
- **kept:** ANN/LOF/NMD are stripped, `INFO/FUSED_FROM` is added and the parts are dropped. MAFSMITH re-annotates it with fastVEP; SnpEff is never used for annotation.
- **split:** the fused record is dropped and the parts stay; parts on different haplotypes also mean split.
- **kept_no_components:** the test failed and the parts are not all in phased. The fused record is kept with a warning.
- **Outputs:** the per-record decision goes to `samples/<id>/<id>_codon_fusion.tsv`. `maf_add_vcf_annotations.py --phasing` writes `Phasing.Fused_From` (`chr:pos ref>alt;…`, else `na`). The real file (2026-12-07) had only codon-crossing fusions (SMO c.1371_1372, MYC c.75_77).

## Input Files (per-sample folder)

- `analysis_*_export.tsv` — real export columns: `Chr, Start, End, Length, Variant Type, Variant Subtype, Ref, Alt, Genes, Cdot, Pdot, Exons, VAF, Confidence, Depth, Depth_Ref, Depth_Alt, Region, Effect, Germline Classification, Somatic Classification, Clinical Significance, In Report, Aggregated Normal Frequency, Copy Number, Included in TMB calculation, Possibly germline variant, Supporting Reads, Breakend Genes, Breakend Exon`. Missing values are the literal `N/A`; SNP rows are points (`Start == End`), CNV/fusion rows are regions. Small variants are `Variant Type = SNP` (subtype `SNP`/`INDEL`); fusions are `CNV`/`SV` + `FUSION`, one row per breakpoint. Scripts read columns by name; `assets/samples/*` uses this layout.
- `*-basespace-pisces.final.vcf.gz` — somatic mutations VCF; filename prefix = `SAMPLE_ID`
- `*-basespace-cnv.final.vcf` — CNV VCF; needs `CN` in FORMAT and `END` in INFO

**Fusion-metrics TSV** (`--fusion_metrics`, optional, one file for the whole cohort): `###` preamble lines, then a `#Sample` header (`#Sample, Source, File extension(s), Fusion, GeneA, GeneB, ExonA, ExonB, Transcript_idA, Transcript_idB, BreakpointA, BreakpointB, Junction Read Count, DepthA, DepthB, Total Reads, Z-Score, R-score, ZR-score`), one row per fusion. When set, FORMAT_SV runs `bin/fusion_metrics_to_sv.py` for every sample and ignores the export TSV fusion rows and any STAR-Fusion VCF.

- **Sample matching:** `Sample` (stripped, case-insensitive) matches the samplesheet `sample_id`, the sample folder name, or that folder name without its leading digits and underscore. The real export uses the last form (folder `1000_23BM004967-1-A01-1` gives `23BM004967-1-A01-1`), never the `sample_id` `23bm004967_1000`; matching on `sample_id` alone dropped every fusion (2026-10-30). FORMAT_SV passes `--sample-folder` with the staged folder's name. The output `Sample_Id` is always `sample_id`. A sample without rows gets a header-only file plus a warning listing the names tried.
- **Gene symbols:** that export writes `GeneA`/`GeneB` as the placeholder `ENSG00000000000.00`, so when either is empty or Ensembl-ID-shaped both come from `Fusion` split on the first `--` (the first gene is at `BreakpointA`).
- **Metrics:** only `Junction Read Count` (reads across the breakpoint: the filter-mode support filter, and `Tumor_Variant_Count`) and `ZR-score` (the `FusionMetrics.ZR_score` column of `data_sv.txt`, not a filter) are used. `FusionMetrics.ZR_score` is in `cbio_sv.SV_COLUMNS`, so every writer emits it (`NA` outside the fusion-metrics path). It is a cBioPortal namespace column: with `fusion_metrics` set, WRITE_META passes `format_meta.py --sv-namespaces FusionMetrics`, which adds `namespaces: FusionMetrics` to `meta_sv.txt`, so cBioPortal imports it and shows it in its SV tables. Without `fusion_metrics` it is not declared, since the column is all `NA` then, and the validator errors on a declared namespace with no matching column. So a study whose `data_sv.txt` comes only from cached pre-ZR `_sv.txt` files would fail validation: delete `samples/*/*_sv.txt` when switching to `fusion_metrics`. `Total Reads` is deliberately ignored: it is the sample's library size, identical for every fusion of a sample (checked on 4,727 samples, 2026-10-30), so as a filter it only ever dropped whole shallow samples. Justin's choice, after the whole-file analysis showed ZR > 1 plus junction > 1000 keeps 121 fusions, nearly all known drivers.
- **Columns:** the spec'd header lists `BreakpointA` twice, so pandas' `BreakpointA.1` is taken as `BreakpointB` (with a warning). Breakpoints parse as `chr7:55249071` with an optional `:+` strand (unparseable gives `NA`). `Transcript_idA/B` map to `Site1/2_Ensembl_Transcript_Id` and `ExonA/B` to `Site1/2_Region_Number`; `.`, `N/A` and `NA` are missing.
- **Caching:** the file is a `path` input (`[]` when unset), so `-resume` reruns FORMAT_SV when it changes, but cached samples in `--outdir` are never re-derived (see Incremental Runs).

**Patient file** columns: `patient_id, moh_id, age, sex, os_status, os_months, smoking_history` (`moh_id` → `MOH_ID` in `data_clinical_patient.txt`; must be kept).
**Sample file** columns: `sample_id, patient_id, cancer_type, cancer_type_detailed, sample_type, primary_tumor_site, metastatic_tumor_site, tumor_purity`.
`bin/clinical_{patients,sample}_format.py` index these by name, so a missing column is a `KeyError`. Extra columns are ignored. Keep `assets/{patient,sample}_file.txt` in sync with the scripts.

**Linking file** (`linking_file.txt`): maps anonymized → real IDs.

```
sample_id   deanon_sample_id   deanon_patient_id
```

The `sample_id` column in the **sample file** must use deanonymized IDs (`deanon_sample_id`), not anonymized ones.

**Linking keys** (first column, case-insensitive) are either a bare accession (`23BM004967`) or a run name (`23BM003644-1-AC01-5`, the folder name without its leading digits and underscore); the real file mixes both (Justin, 2026-12-22). FILTER_LINKING runs `bin/filter_linking.py` on pairs of `subject_id`, `sample_id` and folder name, and gives each run one row: the row named after its `sample_id`, folder or stripped folder name (`sample_keys` in `bin/sample_ids.py`), else a row whose key up to the first `-` is its `subject_id` (the bare-accession row first, else the first in file order, with a warning). So a run-name row also takes the subject's other runs: `23BM003644-1-AC01-5` to `P3226_T1_B1` links the folders `217_23BM003644-A01`, `522_23BM003644-1-AC01-5` and `523_23BM003644-1-AB01-5` as `P3226_T1_B1_rep1` to `_rep3`; two run-name rows with their own IDs stay separate. Before this, every run of a run-name key was dropped as unlinked.

**Samples missing from the linking file** are dropped at the start of the run (the workflow builds the same key and accession sets from the linking file and checks `subject_id`, `sample_id` and folder name against them), with a warning and a list in `qc/unlinked_samples.tsv`. They used to be processed and merged with their anonymised `sample_id`, which cBioPortal's validator rejects (`Sample ID not defined in clinical file`; 1,930 subjects of the 2023–2024 cohort, 2026-12-02).

**Several runs of one sample** (repeats): the linking file has one row per subject (accession or one run name), but the samplesheet can hold several runs of it (same `subject_id`, different `sample_id`). FILTER_LINKING keeps every run as its own cBioPortal sample under the same patient: one output row per run, and a linking row with several runs gets `deanon_sample_id` + `_rep1`, `_rep2`, … in run order (`sort -V` on `sample_id`, so `_998` before `_1234`); a subject with one run keeps its plain ID (Justin's choice, 2026-12-02). `clinical_sample_format.py` copies the sample file row of `<X>` for each `<X>_repN`. Runs the screening file excludes (`repeat`) are gone before this, so only the runs kept are numbered. It used to keep only the last run per subject, leaving the others as orphan samples with no clinical row.

---

## Data Flow

**Per-sample** → published to `{outdir}/samples/{sample_id}/`:

1. `analysis_*_export.tsv` → FORMAT_SV → `_sv.txt` (`Variant Subtype = FUSION`)
2. `analysis_*_export.tsv` → FORMAT_CNA → `_cna.txt` (`DUPLICATION`/`DELETION`)
3. VCF → MAFSMITH (mafsmith + fastVEP, GRCh37, PASS only; header on line 1, `chr` prefix kept) → FILTER_MUTATIONS or PASSTHROUGH_MUTATIONS → `_mutations.txt`

**Downstream** (re-runs on every execution over all samples): 5. FILTER_LINKING → linking filtered to samplesheet samples only 6. MERGE → post-merge filters → DEANON → `data_mutations.txt`, `data_sv.txt`, `data_cna.txt` 7. CLINICAL_PATIENTS / CLINICAL_SAMPLES → filtered to samplesheet patients/samples 8. WRITE_CASE_LISTS + WRITE_META 9. PACKAGE_CBIOPORTAL → `{study_id}.tar.gz`

---

## Key Implementation Notes

- **SV columns:** both writers (`format_tsv_to_sv.py` for the export TSV, `fusion_vcf_to_sv.py` for `*-star-fusion.final.vcf`) emit exactly `cbio_sv.SV_COLUMNS`, the full cBioPortal SV layout modelled on oncoanalyser's writers (5'/3' sites, `Length` = `NA` for translocations, split/discordant counts, RNA/DNA support, `Event_Info`, `Annotation`, Nirvana `ANNOTATION` → `External_Annotation`). Add a column in `cbio_sv.py`, never in one writer only. STAR-Fusion `_1`/`_2` breakend records are paired into one row (each site's `EXON_NUM` → `Site*_Region_Number`). TSV fusion rows have one `Chr`, but `End` is the partner's position on _its_ chromosome (ROS1 chr6 → CD74 `149784294` is chr5): `format_tsv_to_sv.py --gene-loci` places it with `assets/grch37_gene_loci.tsv.gz` (`Name`/chrom/start/end of every `gene` record in the mafsmith GRCh37 `genes.gff3.gz`), taking the `Breakend Genes` locus containing `End` (±10 kb), else the gene's only chromosome, else `NA` + warning. `Class` is always `FUSION`, `Exons`/`Breakend Exon` → `Site1/2_Region_Number`.
- **Merges** (`MERGE_{MUTATIONS,SV,CNA}`) all use `bin/merge_tsv_by_header.sh`, which maps rows onto the union of columns **by name** and tolerates header-only and 0-byte files. Never concatenate positionally: per-sample files from older runs or different writers have different columns. The old inline awk dropped a whole sample's rows when any input file was empty. The `MERGE_*` modules do not publish: their output is still anonymised and unfiltered, and it raced `DEANON_*` for `{outdir}/data_*.txt` (`MERGE_SV`/`MERGE_CNA` still did until 2026-11-20).
- **Mutation enrichment:** fastVEP has no dbSNP/ClinVar/COSMIC/1000G, so `MAFSMITH` runs `bin/maf_add_vcf_annotations.py`, which fills `dbSNP_RS`, `Existing_variation`, `CLIN_SIG` and `AF` from the VCF ID column and Nirvana `clinvar`/`cosmic`/`AF1000G` (rows matched on chrom + MAF-style start + alt; indels included). Tumor-only: `Matched_Norm_Sample_Barcode` and `Match_Norm_Seq_Allele1/2` are blanked (mafsmith writes `NORMAL` + the ref allele).
- **Deanon scripts** read with `dtype=str, keep_default_na=False`, so values (including `NA`) round-trip unchanged and numeric-looking IDs don't crash `.str.upper()`.
- **Case lists** carry `case_list_category`; `cases_cnaseq.txt` (`all_cases_with_mutation_and_cna_data`) is written for OncoPrint. `PACKAGE_CBIOPORTAL` copies `case_lists` with `cp -rL`: it is staged as a symlink, and plain `cp -r` packed a dangling link instead of the files.
- CNA copy-number mapping: the copy number is rounded half-up, then `≤0→-2, 1→-1, 3→1, ≥4→2`; CN=2 is normal and dropped. Multi-gene `Genes` cells (`,`/`;`) give one row per gene; duplicate genes keep the most extreme value.
- `data_cna.txt` is long format (`Hugo_Symbol, Sample_Id, Value`); `meta_cna.txt` uses `datatype: DISCRETE_LONG`.
- All deanon scripts warn on unmatched IDs but leave them unchanged.

## Container Labels

Two process labels control container assignment in `nextflow.config`:

- `python` → `params.python_sif` (local Apptainer image built from `containers/python-ampliseq.def`)
- `mafsmith` → `params.mafsmith_container` (mafsmith + fastVEP, built from `containers/mafsmith-fastvep_v0.1.0-0.4.0.def`)

`params.mafsmith_data` (optional) is the mafsmith home with `GRCh37/{reference.fa,genes.gff3.gz}`. If it is null, empty or the string `"null"`, `DOWNLOAD_MAFSMITH` fetches it once into `assets/mafsmith` (storeDir). Either bundle then goes through **`PREPARE_MAFSMITH`** once per run, before any `MAFSMITH` task, which completes it in place: (1) it writes `GRCh37/reference.fa.fai` with an awk faidx, because `mafsmith fetch` never writes one and `mafsmith vcf2maf` fails without it (`Cannot read FASTA index`); (2) it decompresses `genes.gff3.gz` → `genes.gff3` atomically, and redoes it when the size doesn't match the `.gz`. mafsmith decompresses on first use only if `genes.gff3` is absent, non-atomically, so parallel tasks used to read a half-written GFF and silently lose annotation (`-`/`IGR`, no error). The rewrite's new mtime makes fastVEP rebuild `genes.gff3.fastvep.cache`, whose writes are atomic and checked by mtime. Both steps write into the bundle, so it must be writable. `MAFSMITH` fails early if `reference.fa`, `reference.fa.fai` or `genes.gff3.gz` is missing or empty, unless `ext.args` contains `--skip-annotation` (the module test relies on this). **Gotcha:** `-stub-run` with `skip_mafsmith=false` stores an _empty_ `assets/mafsmith`, which storeDir then reuses; delete it after stub runs. **Contig naming:** the bundle is assumed to use `mafsmith fetch` (Ensembl) naming: `1, 2, X, MT`. mafsmith refuses a VCF whose contigs are not in the FASTA (`VCF chromosome 'chr1' was not found in the FASTA index`); the GFF's naming does not matter (verified on real Ensembl GRCh37 chr12). `MAFSMITH` therefore strips `chr` from the PASS VCF (records + `##contig`, `chrM`→`MT`) and puts it back on the MAF `Chromosome` column (`MT`→`chrM`) when the source VCF was chr-prefixed, as Pisces VCFs are. A pre-staged `--mafsmith_data` with chr-named FASTA is not supported. `Entrez_Gene_Id` is always 0 with mafsmith/fastVEP (no Entrez source). **Transcript choice (`HGVSp`):** mafsmith sorts transcripts by biotype → consequence → cDNA length (longest first), then takes a `--custom-enst` match, else a canonical one. `mafsmith fetch` ignores `--ensembl-release` for GRCh37 and always gets `Homo_sapiens.GRCh37.87.chr.gff3.gz`, which has no `Ensembl_canonical` tags, so nothing is canonical and the longest cDNA wins: BRAF rs113488022 went to the partial `ENST00000496384` (8.3 kb, mostly 3'UTR) as `p.V208E`. `MAFSMITH` therefore passes `--custom-enst` from `mafsmith_custom_enst` (default `assets/grch37_mskcc_canonical_transcripts.txt.gz`: genome-nexus-importer `grch37_ensembl92/export/ensembl_biomart_canonical_transcripts_per_hgnc.txt` column `mskcc_canonical_transcript`, commit in the file header, rebuild recipe in README **Preferred transcripts**; `null` = off), zcat'd since mafsmith reads plain text. IDs must be **unversioned**: fastVEP writes `Feature` without a version, and `ENST00000288602.6` never matches (verified). Test: `SAMPLE_BRAF` + `mafsmith_bundle_braf` (real GRCh37 BRAF sequence and GRCh37.87 models, chr7 shifted by −140418000). **Nirvana CSQ fields:** ampliseq/Pisces VCFs come Nirvana-annotated with INFO `CSQR`/`CSQT`. mafsmith 0.1.0 finds fastVEP's header with `contains("ID=CSQ")` (first match wins), so it parsed fastVEP's annotations with CSQR's 3-field layout and every row came out `Hugo_Symbol=Unknown` / `Targeted_Region`. `MAFSMITH` therefore drops all `CSQ*` INFO headers and values from the PASS VCF. fastVEP writes a fresh `CSQ` of its own, so nothing is lost; the `SAMPLE_NIRVANA` fixture covers this. Otherwise, all-`Unknown`/`Targeted_Region` output means `--skip-annotation` (no CSQ header). With annotation on, a record without CSQ is dropped, an intergenic one gets `-`/`IGR`, and a transcript without SYMBOL gets its `ENST` ID. Incremental runs never re-annotate: samples whose three per-sample files exist in `--outdir` are skipped and their old `_mutations.txt` merged as-is. Mutation_Status stays blank (tumor-only). `MERGE_MUTATIONS` merges per-sample files by column name, so older vcf2maf-era files (different columns) still merge correctly.

### gnomAD

fastVEP has no population-frequency source, so with `filter_gnomad_af` the merged MAF goes through **ANNOTATE_GNOMAD** (`bin/annotate_gnomad.py`; the name predates ClinVar) before FILTER_MUTATIONS_AF. It POSTs each distinct variant (MAF `Chromosome` without `chr`, `Start_Position`, `End_Position`, `Reference_Allele`, `Tumor_Seq_Allele2`; MAF-style `-` alleles work) in batches of 200 to `${genome_nexus_url}/annotation/genomic?fields=my_variant_info,clinvar`, the service cBioPortal uses for its own gnomAD and ClinVar columns. Results are matched back on `originalVariantQuery` (`chrom,start,end,ref,alt`) and written, overwriting any existing values, unconditionally (so the merge stays rectangular):

- `gnomADe_AF` / `gnomADg_AF`: `my_variant_info.annotation.gnomad{Exome,Genome}.alleleFrequency.af`, else `alleleCount.ac / alleleNumber.an` as cBioPortal does (gnomAD v2.1.1, GRCh37); `gnomAD.AF` = `(AC_e + AC_g) / (AN_e + AN_g)`, cBioPortal's "Total".
- `gnomAD.AF_max` / `gnomAD.AF_max_pop`: the highest of the 18 values `af` + `af_{afr,amr,asj,eas,fin,nfe,oth,sas}` × exome/genome (each falling back to `ac_<pop>/an_<pop>`), and its label (`exome_nfe`, `genome_total`). No allele-number guard, so small groups (asj, oth) can spike it — deliberate.
- `ClinVar.CLNSIG` / `ClinVar.CLNSIGCONF`: `clinvar.annotation.clinicalSignificance` / `conflictingClinicalSignificance`, verbatim.

All are `na` when gnomAD / ClinVar never saw the variant (`na`, never empty or `NA`, so cBioPortal shows it; FILTER_MUTATIONS_AF reads `na` as unknown). The columns stay in `data_mutations.txt`; WRITE_META adds `namespaces: gnomAD,ClinVar` to `meta_mutations.txt` (`format_meta.py --namespaces`) whenever annotation ran, so cBioPortal shows them in the mutation table.

- **Dropped answers:** Genome Nexus sometimes returns a variant with `successfully_annotated: true` but no gnomAD block, then the full data seconds later (seen on 19 common panel SNVs at once, 2026-10-19). Treated as unknown, those rows passed the filter and showed up in cBioPortal at AF > 0.5. Variants without gnomAD **or ClinVar** data are therefore asked again in up to `--empty-retries` (5) passes, in batches of 50 → 20 → 10 (`RETRY_BATCH_SIZES`, last size repeats), after `--retry-wait` (10 s) × pass, so at most 150 s of waiting (a dropped ClinVar answer would now _remove_ a pathogenic variant). Two passes were not enough: ALK rs1670283 (p.I1461V, AF 0.998, Benign) lost its gnomAD block on all three asks and showed up in every sample (2026-11-23; that run: 750/773 variants re-asked, 77 recovered). A retry answer is merged half by half, so a later partial answer never erases data. Most somatic variants are not in ClinVar, so the re-ask passes usually run. stderr gets one line per pass (asked, got gnomAD, got ClinVar) and a summary with asked-again / recovered / not-in-gnomAD (and how many of those have no MyVariant record at all: novel, or dropped every time) / not-in-ClinVar counts, plus a warning about gnomAD-less variants that have a dbSNP rsID (BRAF/EGFR hotspots legitimately do). `ext.args` reaches the script (the test uses `--retry-wait 0.2`).

- **Network:** the task needs outbound HTTPS. Only coordinates and alleles leave the cluster, never sample IDs. After 3 failed attempts it exits non-zero instead of writing an unannotated file (an empty gnomAD column would let everything through). A header-only MAF makes no request.
- **Server:** `genome_nexus_url` defaults to the public `https://www.genomenexus.org` (GRCh37); a self-hosted Genome Nexus also works.
- **Re-fetched every run** over the merged file, so cached samples are covered. Test: `tests/modules/annotate_gnomad.nf.test` (tag `network`, public TP53 P72R). Its offline case uses `tests/modules/fixtures/fake_genome_nexus.py` on `127.0.0.1:18765` (drops the first gnomAD answer, AC/AN-only variant with per-ancestry AC/AN, a ClinVar block that only arrives on the retry while that retry drops gnomAD).

Container definitions live in `containers/`. See `containers/README.md` for local build, `--mafsmith_container <local.sif>`, and the push/tag convention. ghcr images are private, so pulls need `apptainer registry login`.

---

## Nextflow 26 notes

- **CLI params are Strings on NF 26**: `--filter_tsv_variants false` arrives as `"false"`, which is truthy. Boolean params are read as `params.x.toString().toBoolean()` (`filter_tsv_variants`, `anonymize`, and the new filter flags). Do the same for any new boolean param.
- **`publishDir` paths that use `meta` must be closures**: `publishDir { "${params.outdir}/samples/${meta.sample_id}" }`. A plain GString fails on 26 with `No such variable: meta`.
- **nf-schema 2.8.0** (requires NF >= 26.04): 2.5.1 warns `Unrecognized config option 'validation.*'` on 26. From 2.7 on, path params in `nextflow_schema.json`/config must default to `null`, not `""`.

---

## Incremental Runs

A sample is skipped if all three per-sample files exist under `{outdir}/samples/{sample_id}/`:
`{id}_sv.txt`, `{id}_cna.txt`, `{id}_mutations.txt`.

Merge/deanon/clinical steps always re-run over all samples combined. Use the same `--outdir` across runs.

**Filter mode is applied per sample**, so switching `--filter_tsv_variants` or changing a threshold does not touch samples already in `--outdir`: use a fresh `--outdir` (or delete `samples/<id>/`) to re-filter them. The post-merge filters (gene panel, gnomAD + ClinVar exception), the Genome Nexus lookup and MAF*PHASING apply to cached samples too. `fusion_metrics` does **not**: delete `{outdir}/samples/*/_\_sv.txt`to rebuild cached samples' fusions from it. The post-merge pass re-flags`info.on_panel`and re-applies`exclude_genes` on cached samples, but a gene that an older run \_dropped_ (before 2026-11-25, off-panel rows were dropped per sample; or a gene since removed from `exclude_genes`) only comes back after deleting `samples/<id>/`.

The screening file (exclusions, fusion drops, RNA tag) applies to cached samples too. Phasing and codon fusion do **not**: a sample cached before it had a `phased_vcf`/`fused_vcf` keeps `NA` phasing and unfused variants; delete `samples/<id>/<id>_mutations.txt` to rebuild it.

---

## Standalone Scripts

All Python scripts write output relative to `os.getcwd()` — run from the target output directory:

```bash
cd /path/to/output
python3 /path/to/bin/format_tsv_to_sv.py    <export.tsv>  <SAMPLE_ID>
python3 /path/to/bin/format_cna.py    <export.tsv>  <SAMPLE_ID>
python3 /path/to/bin/filter_mutations.py <maf> <export.tsv> <out> <min_depth> <min_vaf>
python3 /path/to/bin/fusion_metrics_to_sv.py <fusion_metrics.tsv> <SAMPLE_ID> [--sample-folder NAME] [--min-junction-reads N]
python3 /path/to/bin/filter_mutations_af.py <maf> --out <out> --max-gnomad-af X [--clinvar-keep a,b,c]
python3 /path/to/bin/filter_gene_panel.py <data_file> --type mutation|cna|sv --out <out> [--panel <gene_panel.tsv>] [--exclude G1,G2]
python3 /path/to/bin/write_gene_panels.py <gene_panel.tsv> <linking_file> <study_id> [--exclude G1,G2]
python3 /path/to/bin/screen_samples.py <screening.csv> <samplesheet.csv> [--exclude-reasons a,b] [--drop-fusion-reasons c,d] [--out screening.tsv]
python3 /path/to/bin/maf_add_vcf_annotations.py <in.maf> <source.vcf[.gz]> <out.maf> [--phasing]
python3 /path/to/bin/maf_phasing.py <in.maf> --out <out.maf>
python3 /path/to/bin/fuse_codon_variants.py <phased.vcf[.gz]> <fused.vcf[.gz]> --out <out.vcf> [--report <tsv>]
python3 /path/to/bin/generate_samplesheet.py <input_dir> [-o samplesheet.csv] [--phased-vcf-dir DIR] [--fused-vcf-dir DIR]
python3 /path/to/bin/filter_linking.py <pairs.tsv> <linking_file> [--out linking_filtered.txt]
python3 /path/to/bin/format_mutations.py data_mutations.txt <linking_file>
python3 /path/to/bin/format_sv.py       data_sv.txt         <linking_file>
python3 /path/to/bin/format_cna_deanon.py data_cna.txt      <linking_file>
```

`bin/run_pipeline.sh` orchestrates all of the above — contains **hardcoded cluster paths** that must be updated before use.

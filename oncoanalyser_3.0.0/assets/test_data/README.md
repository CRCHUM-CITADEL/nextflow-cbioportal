# Test data (oncoanalyser_3.0.0)

Minimal fixtures for nf-test and the Python tests. Everything is chr21-scale and synthetic.

| Path                                  | What it is                                                                                                                                                                                                                                                     | Made by                                                               |
| ------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | --------------------------------------------------------------------- |
| `oncoanalyser_output/TEST/T{1,2}/`    | Oncoanalyser 3.0 output per subject: `purple/` (somatic + germline + SV VCFs, CNV, purity), `chord/` (T1 only, so T2 exercises HRD = `NA`), `isofox/`, `sage_append/`, `sigs/`. T1's SV VCF also has PON, INFERRED, single-breakend and TINC_RECOVERED records | `bin/create_test_data.sh` (`sigs/` is hand-made)                      |
| `oncoanalyser_output/TEST/T1_2/`      | Second tumour of patient T1 (sample `T1-2DT`), DNA only: own somatic/SV/CNV/purity, T1's germline VCF. Files keep the `T1-T` names; the folder tells the tumours apart                                                                                         | `bin/create_test_data.sh`                                             |
| `oncoanalyser_output/TEST/T3/purple/` | Duplicate-coordinate BND pairs for the SV dedupe test                                                                                                                                                                                                          | `bin/create_test_data.sh`                                             |
| `precomputed/`                        | Per-subject and group outputs fed to subworkflow and module tests (aggregation, ML, packaging), named by `T1`/`T2` or pipeline sample ID `T1-1DT`/`T2-T`                                                                                                       | `create_test_data.sh` for `T1`/`T2` + group files; the rest hand-made |
| `annotations/`                        | BioMart gene table (chr21 + test genes), COSMIC fusion sample                                                                                                                                                                                                  | hand-made                                                             |
| `reference/`                          | chr21 FASTA for SigProfiler ID                                                                                                                                                                                                                                 | downloaded                                                            |
| `resources/`                          | Mini resource kit used by the `test` profile (`resources_dir`)                                                                                                                                                                                                 | hand-made                                                             |
| `clinical/`, `samplesheet/`           | MOHCCN-style clinical CSVs and the genomic/clinical samplesheets                                                                                                                                                                                               | hand-made                                                             |

Regenerate with `bash bin/create_test_data.sh` (needs `bgzip` and `tabix`). It reproduces the
committed files exactly, so `git status` should show no change; if it does, the script and the
fixtures have drifted.

The samplesheets' `folder` paths are relative to the pipeline directory. Under nf-test the launch
directory is elsewhere, so pipeline tests that need the oncoanalyser folders write an absolute
samplesheet outside `outputDir` in `setup` (see `tests/both.nf.test`, `tests/incremental_pipeline.nf.test`).

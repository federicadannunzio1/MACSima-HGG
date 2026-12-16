# Pipeline: inputs and outputs of each step

All paths are relative to the project folder (`HGG_BASE_DIR` if set, otherwise the working
directory). RDS files are in `output/data/`, tables in `output/tables/`, figures in
`output/figures/`. Each step starts with `cfg <- load_config()` (`R/config.R`) and reads paths,
metadata and parameters only from `cfg`.

## Where values live

No value of the analysis is written in a script. To change one, edit the file below and re-run
the pipeline from the first step that uses it.

| File | Contents | `cfg$...` | Used by |
|---|---|---|---|
| `data/sample_metadata.tsv` (not versioned; schema in `docs/data.md`) | ROIs, patient of each ROI, path of the export | `samples`, `csv_files` | 00, 01 |
| `data/clinical.tsv` (not versioned) | OS, PFS, MGMT, histology per patient; `pfs_group` and `os_group` are derived | `clinical` | 01, 06, 07, 08 |
| `config/pipeline.yaml` | PFS cut-off, marker signatures of the scores, parameters of steps 02–06 (cofactor, QC, PCA, Harmony, UMAP, Louvain, plots) | `pfs_cutoff_months`, `signatures`, `params` | 02–08 |
| `config/markers.yaml` | Corrections of raw marker names across batches; technical columns excluded (DAPI, IgG) | `markers` | 00 |
| `config/qc_flags.yaml` | Markers excluded per ROI by the QC of the collaborators | `qc_flags` | 00, 01 (then 06 through the `flag_<marker>` columns) |
| `config/gating_tree.yaml` | Gating tree, thresholds, label order and colours (read by `code/utils/gating_tree.R`, not by `load_config()`) | — | 06, 07, 07b |
| `config/manual_annotation.yaml` | Manual label of each cluster (with the markers behind it), label order and colours; written for the owner's clustering (20 clusters) | `manual_annotation` | 05b (then 07b) |
| `config/plot.yaml` | Colours of patients, outcome groups and MGMT status; markers of the per-marker figures | `colors`, `figure_markers` | 03–08 |

New patients: add their rows to the two files of `data/` and a colour in `config/plot.yaml`
(without one, a fallback palette is used and a warning printed); their QC exclusions go in
`config/qc_flags.yaml`.

Gating tree as a table (one row per population, one column per marker: `+`, `-`, `o` = at least
one of): `Rscript tools/gating_table.R export config/gating_tree.yaml gating_table.tsv` writes it,
`Rscript tools/gating_table.R import gating_table.tsv config/gating_tree.yaml` writes the edited
table back into the YAML (only the `tree:` section; it stops, and changes nothing, on any error).
Rules of the table: header of `tools/gating_table.R`.
Steps 06, 07 and 07b read the populations they need (immune, CD8 T, exhausted, myeloid,
neutrophils, stromal, tumour, endothelial) from the `roles:` section of `config/gating_tree.yaml`, never
by a name written in the code: if a population is renamed, change it in `roles:` too.
`read_gating_tree()` stops if a role names a population that is not in the tree.

| Step | Script | Reads | Writes | What it does |
|---|---|---|---|---|
| 00 | `00_harmonize_columns.R` | CSV headers (`cfg$csv_files`) | `00_harmonization.rds`; `00_column_mapping.tsv`, `00_shared_markers.tsv` | Strips the "Biomarker Exp" suffix and clone names, applies name corrections, keeps the markers shared by all ROIs |
| 01 | `01_load_data.R` | CSVs, `00_harmonization.rds`, `cfg$samples`, `cfg$clinical` | `01_seurat_raw.rds`, `01_canonical_to_seurat_names.rds`; `01_cell_counts.tsv` | Builds the Seurat object (counts = raw MFI), adds sample and clinical metadata and the `flag_<marker>` columns from `config/qc_flags.yaml` |
| 02 | `02_qc.R` | `01_seurat_raw.rds` | `02_seurat_qc.rds`; `02_cell_counts_postQC.tsv`; `figures/qc/02_qc_panel.pdf` | Removes cells below the 1st percentile of total MFI |
| 03 | `03_normalize.R` | `02_seurat_qc.rds` | `03_seurat_normalized.rds`; `03_arcsinh_cofactors.tsv`; `figures/qc/03_*.pdf` | arcsinh(MFI / cofactor), cofactor = median over patients of the per-patient P50 |
| 04 | `04_dimred_harmony.R` | `03_seurat_normalized.rds` | `04_seurat_dimred.rds`; `figures/dimred/` | PCA, Harmony by patient, UMAP |
| 05 | `05_clustering.R` | `04_seurat_dimred.rds` | `05_seurat_clustered.rds`; `figures/clustering/05_*.pdf` | Louvain at several resolutions (in parallel: `louvain_workers`, same clusters), clustree, working resolution, marker heatmap per cluster (read by hand for 05b). No cell types: by hand in 05b, by the gating tree in 06 |
| 05b | `05b_annotation.R` (manual, run separately) | `05_seurat_clustered.rds` | `05b_seurat_annotated.rds`; `05b_composition_annotated.tsv`; `figures/clustering/05b_*.pdf` | Manual cluster labels from `config/manual_annotation.yaml`; warns if the cluster numbers of the data differ from those it was written for |
| 06 | `06_gating.R` | `05_seurat_clustered.rds` | `06_seurat_gated.rds`, `06_mfi_gated.rds`; `06_gating_summary.tsv`, `06_composition_gating.tsv`, `06_gating_deviations.tsv`, `06_gating_thresholds.tsv`, `06_exhaustion_sensitivity.tsv`; `figures/qc/06_*.pdf`, `figures/clustering/06_*.pdf` | Per-patient two-component Gaussian mixture threshold per marker (P90 if the fit fails, P85 if more than 60% of cells are positive); gating tree of `info/gating strategy for the analysis.png`, one cell type per cell; T-cell activation (HLA-DR) and proliferation (Ki-67) as extra columns. Sensitivity of the exhaustion rule: % of CD8 and FoxP3- CD4 T cells with all, at least two or at least one of PD-1/TIM-3/LAG-3. `Mclust` starts from a random subset of cells: results change between runs unless a seed is set |
| 07 | `07_patient_features.R` | `06_seurat_gated.rds` | `07_patient_features.rds`; `07_functional_scores.tsv`, `07_immune_tumor_ratio.tsv` | Patient-level cell-type fractions and functional scores |
| 07b | `07b_functional_scores.R` (not in `run_pipeline.R`; run after 05b) | `06_seurat_gated.rds`, `05b_seurat_annotated.rds` (manual `celltype`, matched by cell ID) | `07b_functional_scores.tsv` | Earlier version of the functional scores |
| 07s | `07_stratification.R` (not in `run_pipeline.R`) | `06_seurat_gated.rds` | `07_immune_tumor_ratio.tsv` (same name as step 07); `figures/stratification/07_*.pdf` | Outcome-blind patient clustering and PCA |
| 08 | `08_clinical_integration.R` | `07_patient_features.rds`, `cfg$clinical` | `08_group_comparison.tsv`, `08_spearman_correlations.tsv`, `08_candidate_biomarkers.tsv`, `08_patient_profiles.tsv`; `figures/stratification/08_*.pdf` | Responder vs non-responder effect sizes, Spearman's rho with PFS and OS, ranking of features |

Notes

- Step 06 reads the step-05 object, not the 05b one: manual labels do not enter gating.
- `07_stratification.R` and step 07 write a table with the same name; running both
  overwrites it.
- `run_pipeline.R` runs 00–05 and 06–08.

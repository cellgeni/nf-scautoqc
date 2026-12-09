# Changelog

### 26-343

⚠️ Note: this release requires Nextflow `>=24.04.0, <26.04.0`. Nextflow 26.04 and later default to the strict syntax parser, which rejects `-entry` and the config functions used here; support for it is planned for a later release.

#### ➤ Integration sheet
- Added `--integration_sheet`: a CSV with one row per integrated object (`name`, `batch_key`, `subset_key`, `subset_values`, optional `hvg_batch_key` and `obj`). Each row selects its own cells and HVGs from the pooled object and publishes to `6_integration/<name>/`.
- Rows without a batch key (and `--batch_key none`) skip scVI and compute PCA, neighbours and UMAP in a new CPU `EMBED` step.
- Integrated objects record their settings in `uns["integration_params"]`, and unused categories are dropped from obs after subsetting.
- `only_integrate` with a CSV list of objects now names each output after its input file instead of overwriting one output.

#### ➤ Genes and Cell Ranger multi inputs
- Added `--keep_genes all|filtered|<gene list>` (default `all`). `filtered` keeps only the features in the Cell Ranger/STARsolo filtered matrix, e.g. the probe-set genes for 10x Flex.
- Cell Ranger multi per-sample outputs (`sample_filtered_feature_bc_matrix.h5`, `sample_raw_feature_bc_matrix.h5`) are now found for both input formats and in `subset` mode. A run folder or its `outs/` resolves to the sample's own `outs/per_sample_outs/<sample>/`, and with `--cr_prefix` a sample inside a pooled multi run (e.g. 10x Flex) is found as `<cr_prefix>/<run>/outs/per_sample_outs/<sample>`. A missing or ambiguous sample now stops the run with a clear error.
- `--gather_mode starsolo` is renamed to `--gather_mode intersection`, since it applies to Cell Ranger inputs too: it keeps CellBender's corrected counts only for cells also called in the filtered matrix. `starsolo` still works and logs a warning.
- `--gather_mode intersection` with CellBender now works with Cell Ranger Flex inputs: cells are those called in the filtered matrix, and the `raw` layer comes from the raw matrix so its features match CellBender's. Before, the probe-only filtered matrix made gather fail on a feature mismatch. `--gather_mode cellbender` (default) keeps CellBender's own calls; CellBender can call many low-count droplets that Cell Ranger leaves out, and QC removes most of them, but it can also recover real cells Cell Ranger misses.
- QC now drops cells with zero counts (e.g. emptied by CellBender) before computing metrics; they gave NaN percentages and made multires QC clustering fail.
- The start-up message names the inputs actually used (Cell Ranger, STARsolo with its `--ss_out` type, CellBender with its `--cellbender_input` file) instead of always printing the STARsolo output type.
- Pooling joins samples on gene IDs when all objects have them, instead of on made-unique gene symbols.

#### ➤ Fixes
- On Sanger, the integration step passes the GPU to the Singularity container again (`--nv`). Since 26-177 it was dropped, so scVI ran on CPU even on GPU hosts.
- `-entry subset` works again: it now runs the same steps as `subset_new`, which stays as an alias. Before, it passed the wrong inputs to `FIND_DOUBLETS`, `POOL_ALL` and `FINALIZE_QC_BASIC` and failed.
- In `subset` mode, a filtered matrix below the sample folder (e.g. `<sample>/scrna/filtered_feature_bc_matrix`) is found again, as before the Cell Ranger multi lookup was added.
- Doublet detection now runs on every sample. Before, a sample with counts in fewer than 20% of genes (common for 10x Flex probe-set data) skipped Scrublet without writing its output, and `FIND_DOUBLETS` failed.

#### ➤ Process names
- Process names are now uppercase (`GATHER_MATRICES`, `RUN_QC`, `SUBSET_OBJECT`, `FIND_DOUBLETS`, `POOL_ALL`, `FINALIZE_QC`, `FINALIZE_QC_BASIC`, `INTEGRATE`, `EMBED`), following the nf-core convention. Custom configs that use `withName:` selectors with the old lowercase names need updating. Because the process name is part of the task hash, `-resume` from a run made before this change re-runs every step.

### 26-177

This release refactors several core scripts and workflow configuration paths to make the pipeline more portable, more explicit about cell/nuclei handling, and easier to run outside Sanger-specific defaults. It updates matrix gathering, pooling, integration, CellTypist model packaging, and `after_qc` wiring while adding clearer runtime profiles and documentation.

⚠️ Note: integrated h5ad outputs from this version may differ from previous releases because HVG selection is now configurable and defaults to `cell_nuclei_union`, which calculates separate cell and nuclei HVGs before using their union for scVI training. Use `--hvg_strategy global` to select one HVG set across all retained cells.

#### ➤ Portability and runtime profiles
- Added explicit runtime profiles:
  - `docker`
  - `singularity`
  - `apptainer`
  - `sanger`
- Portable profiles now use the container image configured by `params.container` (`quay.io/cellgeni/scautoqc:26-177`).
- Sanger/FARM-specific settings are now isolated in the `sanger` profile, with explicit GPU host parameters:
  - `--sanger_gpu_hpc farm22|cub22`
  - `--sanger_gpu_project <project_code>` for `cub22`
- Updated README and RESUME examples to show explicit profile usage.
- Updated example scripts to use `--celltypist_model` instead of the old `--celltypist` flag.
- Updated the Dockerfile dependency setup, including pinned `scanpy==1.9.3` and `anndata==0.10.0`.

#### ➤ Gather matrix improvements
- Refactored `gather_matrices.py` to handle STARsolo and Cell Ranger inputs more robustly.
- Added support for `--gather_mode auto`:
  - `cell` samples use `cellbender`
  - `nuclei` samples use `starsolo`
- Improved 10x matrix detection:
  - supports gzipped and plain matrix files
  - supports legacy `genes.tsv` as well as `features.tsv`
- Gene matrix selection is now resolved explicitly as filtered, raw, or automatic.
- Barcode and feature alignment is now checked by name before constructing the output object.
- Cell Ranger barcode suffixes are normalised consistently.
- The original gather script was retained as `bin/gather_matrices_old.py`.

#### ➤ Cell/nuclei metadata propagation
- `pool_all.py` now carries `cell_or_nuclei` from each gathered object into the pooled object.
- This makes the cell/nuclei annotation available downstream for integration.

#### ➤ Integration and HVG selection
- Refactored `integration.py` to reduce peak memory usage:
  - opens input H5AD files in backed mode
  - reads only retained cells and selected HVGs for scVI training
  - re-reads the full-gene object at the end to write the integrated output
- Added `--hvg_strategy` / `params.hvg_strategy` with two modes:
  - `cell_nuclei_union` (default): calculates HVGs separately for `cell` and `nuclei` observations, then trains on the union
  - `global`: calculates one HVG set from all retained cells
- `--n_top_genes` now defaults to `5000`.
  - In `cell_nuclei_union` mode, this is applied per group, so the final union can contain more than `n_top_genes`.
  - In `global` mode, this is the total HVG target.
- Integration outputs now annotate `.var` with:
  - `highly_variable`: boolean flag showing whether each gene was selected for scVI training
  - `highly_variable_group`: selection source for each gene (`cell_only`, `nuclei_only`, `both`, `global`, or `not_highly_variable`)
- `from_scautoqc` is now parsed as a proper boolean, so string values such as `false` are handled correctly.
- The previous integration implementation was retained as `bin/integration_old.py`.

#### ➤ CellTypist model packaging
- Bundled `model_list/MegaGut_Human.pkl` in the repository.
- The gut CellTypist preset now resolves MegaGut from the repository instead of an external ticket path.

#### ➤ Workflow fixes
- Fixed `after_qc` input wiring so the workflow builds channels from `--SAMPLEFILE`, `--postqc_path` and `--scrublet_path`.
- `after_qc` now passes collected sample IDs, post-QC objects, QC threshold files, and scrublet outputs directly into pooling/finalization.

#### ➤ Notes for users
- Integrated outputs may differ from previous releases because HVG selection is now configurable and defaults to `cell_nuclei_union`.
- For mixed cell/nuclei datasets, the default integration strategy is intended to retain genes variable in either modality.
- Use `--hvg_strategy global` for a single HVG selection across all retained cells.

---

### 26-052

This release is mainly an **doublet-gating + QC-threshold reporting** update, with workflow cleanup and operational improvements.

#### ✅ sctk-aligned workflow updates
- The doublet-gating sentinel logic was removed from QC/subset flow, and workflow wiring was updated accordingly.
- `find_doublets` can now run consistently after the upstream sctk update, so conditional gate-file checks are no longer needed.
- This same sctk-driven update is also why the Singularity image was bumped to `scautoqc-v0.8.0.sif`.

#### 📝 QC threshold reporting changes
- `run_qc` now writes per-sample tidy threshold summaries as `<sample>_qc_thresholds.csv`.
- The threshold output now includes per-metric bounds plus pass statistics (`n_pass`, `n_total`, `pass_rate`), and an `all_metrics` summary row.
- `pool_all` now gathers `*_qc_thresholds.csv` files and produces a consolidated `qc_thresholds.csv`.

#### 📊 QC plotting improvement
- In multires mode, QC UMAP plotting now includes `pass_default`, `qc_cluster`, and `consensus_passed_qc` overlays for clearer interpretation.

#### Resume / environment updates
- RESUME helper scripts now export `LSB_DEFAULT_USERGROUP=YourGroup` for smoother cluster execution.

---

### 26-033

This update is mainly a **robustness + parameter-wiring** release, with small but important fixes in input handling and pooling.

#### ✅ Pipeline behaviour changes / fixes

* `--cell_or_nuclei` is now properly propagated through the workflow

  * `main.nf` now passes `--cell_or_nuclei` into `gather_matrices.py`.
  * The workflow now uses `params.cell_or_nuclei` instead of a hard-coded default (`'cell'`), so the CLI/config value is actually honoured.
  * `nextflow.config` explicitly includes `cell_or_nuclei = "cell"` in `params` (default remains the same, but now consistent and visible).

#### 🧩 Input handling improvements

* More robust CellBender gather mode support in `gather_matrices.py`

  * When `gather_mode == 'cellbender'`, the script now **checks whether** `raw_feature_bc_matrix.h5` exists and reads it if present.
  * If the `.h5` file isn’t available, it **falls back to reading** `raw_feature_bc_matrix/` in Matrix Market format (`read_10x_mtx`).
  * This makes the pipeline tolerate different Cell Ranger output layouts without manual intervention.

#### 🧬 Pooling / feature naming fix

* Improved handling of gene/feature names in `pool_all.py`

  * If feature names contain underscores, the script now normalises them (by splitting and keeping the first components) and then calls `var_names_make_unique()`.
  * This reduces collisions / downstream issues caused by prefixed or compound feature IDs.

#### 📝 Examples and resume scripts updated

* Updated example run commands and RESUME stubs.

---

### 25-314
This release introduces significant changes to the pipeline.  
⚠️ Note: h5ad outputs from this version might **not be backward‑compatible** with previous scAutoQC releases.

#### ➤ New Input Format
Two input methods are now supported:
1. Legacy method  
   - `SAMPLEFILE`: list of sample IDs  
   - `ss_prefix`: STARsolo output directory  
   - `cb_prefix`: Cellbender output directory  
   - `cr_prefix`: Cell Ranger output directory (alternative to STARsolo)
2. New method  
   - CSV file with **sample IDs and absolute paths** (see `example_input.csv`)  
   - The CSV may include a `cell_or_nuclei` column; its value is propagated to the AnnData (`ad.uns['cell_or_nuclei']`) and is used to select default QC thresholds. This is an explicit annotation from the metadata, not automatic detection.

This new format increases flexibility and simplifies setup.

#### ➤ Major Workflow & Script Changes
**gather_matrices**
- Introduced gather modes:  
  - `starsolo`: uses barcodes from STARsolo + Cellbender (original behavior).  
  - `cellbender`: uses Cellbender barcodes only (new default).
- STARsolo default folder is now `"GeneFull"` (was `"Gene"`). 
- Velocyto layers are now included whenever available, regardless of using Gene vs GeneFull (previously GeneFull runs could miss these layers).
- Reads the `cell_or_nuclei` annotation from the new CSV input and stores it in the output object for downstream QC thresholding, otherwise it assumes all samples as `cell`.
- Removed the local `read_cellbender` shim; the pipeline now relies on the updated `sctk` implementation which supports current CellBender outputs.
- Increased default memory allocation (8 GB → 16 GB) and removed unused flags.

**run_qc**
- Added QC modes (select via `--qc_mode`):  
  - `original`: auto‑QC with mitochondrial thresholds (used in Pan‑GI Atlas).  
  - `multires`: auto‑QC with multi‑resolution clustering and consensus selection.  
  - `combined`: runs the multi‑resolution consensus inside the mitochondrial‑threshold loop.
- Separate default thresholds for single‑cell vs single‑nuc based on the `cell_or_nuclei` annotation.
- New option to choose GMM cutoff strategy: `gmm_cutoff = inner|outer`.
- Support for custom thresholds via `--metrics_csv`.
- Integrated CellTypist models (use `--celltypist_model <tissue>` or `--celltypist_model /path/to/model.pkl`).
- Refactoring with clearer logging and explicit keys stored in `AnnData.obs/uns`.

**subset_object**
- More robust input discovery
- The output h5ad name now includes the sample ID.

**pool_all**
- Now outputs a consolidated `qc_thresholds.csv`.  
- The pooled h5ad object is kept internal and passed directly to the next step.

**add_metadata → finalize_qc**
- Step renamed for clarity.  
- QC filtering applied according to the selected QC mode.  
- Output changes:  
  - `scautoqc_pooled.h5ad`: unfiltered object with all metadata (moved from `pool_all`).  
  - `scautoqc_pooled_filtered.h5ad`: renamed from `scautoqc_pooled_doubletflagged_metaadded.h5ad`; contains the filtered dataset (same criteria as before).

**add_metadata_basic → finalize_qc_basic**
- Output changes:  
  - `scautoqc_pooled_basic.h5ad`: unfiltered object with all metadata and doublet scores.

**integrate**
- New parameter for the number of top genes used in integration (`n_top_genes`).  
- New `from_scautoqc` parameter to allow integrating arbitrary input objects (when false, it does not remove cell‑cycle genes or stringent doublets).  

#### ➤ System Updates
- Updated Dockerfile and Singularity image for improved stability and compatibility.
- Smarter memory requests.
- Added tag support so Nextflow now shows which sample each process runs.
- Improved output file/folder names.
- Added timestamps to timeline, report and trace files.

---

### 25-101

#### ➤ Bug Fixes
- `qc.py`: correctly applies QC metrics based on the presence of spliced/unspliced layers.

#### ➤ Stability & Resilience
- `add_metadata`: no longer fails when metadata input is absent.
- `add_metadata_basic`: fully supports RESUME for interrupted runs.

---

### 25-091
This release introduces a new workflow and multiple pipeline enhancements.  

#### ➤ New Workflow
- **`subset` workflow**: Allows running the pipeline by subsetting objects using predefined cutoffs instead of the automatic QC workflow (steps 2a-3-4-5a).  
  - More details in [README](README.md#different-steps-for-subset-mode).

#### ➤ Pipeline Improvements
- Added support for **Cell Ranger outputs** (in addition to STARsolo).  
- Updated **Singularity image** for better compatibility.  
- Renamed certain **output files** for clarity.  
- Improved **RESUME functionality** for reliability.  
- Introduced **smart memory allocation** for `pool_all` and `add_metadata` based on input size.  
- Optimised **resource allocation** across processes.  
- Full support for **symbolic links** as input.

#### ➤ Script Optimizations
- Removed unused code, characters, and packages.  
- Fixed hardcoded paths for better flexibility.  
- Reduced memory usage in `pool_all`.

---

### 25-064
#### ➤ New Workflows
- **`until_integrate`**: Run steps 1–5 (until integration).  
- **`only_integrate`**: Run only step 6 (integration).  

#### ➤ Script Updates
- Output folder names renamed for consistency.

---

### 24-143
#### ➤ New Workflow
- **`only_qc`**: Run the pipeline until pooling.  
  - Useful for processing sample sets separately, then combining them later with `after_qc`.

#### ➤ Improvements
- Pipeline can run without **Cellbender outputs** (uses STARsolo only if available).  
- Reverted removal of metadata columns in `integration.py`.  
- Added new **RESUME scripts**.  
- `after_qc` workflow can now use only the **samples listed** (instead of all in the folder).  
- **Reports folder** now named consistently with results folder.  
- Fixed **plot outputs** in `run_qc` step.

---

### 24-088
#### ➤ Features
- Added support for **single-nuclei samples**.  

#### ➤ Script Updates
- `integration.py`: now removes columns created in earlier steps.  
- RESUME scripts reorganized.

---

### 24-064
#### ➤ New Workflow
- **`after_qc`**: Enables re-using previously processed samples with scAutoQC.  

#### ➤ Improvements
- Added new **RESUME script** for `after_qc`.  
- `integration.py` optimized for efficiency.  
- Removed parameters: `ss_matrix`, `covar_keys` (may be reintroduced later).

---

### 24-060
- **Bug fixes.**

---

### 24-059
- **Typo fixes.**

---

### 24-058
#### ➤ Script Improvements
- Unified output filenames across scripts.  

**gather_matrices.py**
- Added support for **Cellbender v3 outputs**.  

**qc.py**
- Moved `sampleID` annotation step from `pool_all.py`.  

**pool_all.py**
- Added **RESUME functionality** (Nextflow).  
- Removed `sampleID` annotation (moved to `qc.py`).  

**add_scrublet_meta.py**
- Added cleanup step to remove empty metadata columns.  

**integration.py**
- Added support for **batch key** and **categorical covariates**.  
  - Default batch key: `sampleID`.  
  - Covariates: none by default.  

**main.py**
- Fixed output generation issue.  
- Modified `find_doublets` to run only on good QC samples.  
- Added **`batch_key`** and **`covar_keys`** parameters for scVI integration.  

---

### 24-050
- **First release.**
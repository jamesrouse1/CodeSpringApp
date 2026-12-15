# Standalone pySCENIC on bamdev1

## Shared setup

From the Mac containing the CodeSpringApp checkout, copy the worker and launcher scripts to the shared reference directory. This requires write access to the reference directory.

```sh
ref=/grid/bsr/data/data/bsr_readable_data/references/scenic
ssh bamdev1 "mkdir -p '$ref/bin'"
cd ~/CSH/CodeSpringApp/bin
scp scenic-standard run-scrna-scenic scenic-loom.py scenic-consensus.py "bamdev1:$ref/bin/"
ssh bamdev1
```

On bamdev1, install the official Aerts Lab gene-based v10 clustered resources. Repeating the installation verifies the cached files. Use `human`, `mouse`, or `both`. The installer checks the published SHA-1 for each Feather ranking database and records SHA-256 for all four files per species. Individual reference sets appear only after validation succeeds.

```sh
ref=/grid/bsr/data/data/bsr_readable_data/references/scenic
"$ref/bin/scenic-standard" install both
```

In CodeSpringApp, select **Human (hg38)** or **Mouse (mm10)** in the SCENIC reference menu. The app and standalone command resolve the same four files from the shared installation. The app submits its bundled worker and writes results into the current project's SCENIC directory. For installations at a different location, set `SCENIC_REFERENCE_ROOT` in the app process environment and the command-line shell.

The command uses Python 3.8+ and curl. Downloads require outbound HTTPS. The compute job uses the same Elzar Anaconda initialization and pySCENIC environment as the app. The BSR installation prefers `/grid/bsr/data/data/bsr_readable_data/pipelines/envs/scenic_env_pyscenic0.12.1` and falls back to `scenic_env`. Export `CSL_SCENIC_ENV` to select another compatible environment. Set `CSL_SCENIC_CONDA_SH` to override the conda initialization script. For Seurat inputs, an Rscript installation with Seurat and Matrix must be available. Set `CSL_RSCRIPT` to select its executable.

## Submit a run

Use a QC-filtered cell population, raw RNA counts, and species-matched gene symbols across the measured transcriptome. For AnnData put counts in `layers["counts"]` and symbols in `var_names`. For Seurat use the RNA counts layer and gene symbols as feature names. For Loom use a genes-by-cells count matrix with unique `Gene` and `CellID` attributes. Input and output paths must be accessible to compute nodes. Specify a new output directory for each run.

```sh
"$ref/bin/scenic-standard" run --mode coverage mouse /path/to/object.h5ad /path/to/project/scenic-coverage
"$ref/bin/scenic-standard" run --mode single --focus-tf Grhl2 mouse /path/to/object.h5ad /path/to/project/scenic-baseline
"$ref/bin/scenic-standard" run --mode consensus --seed-count 10 --recurrence 0.8 --focus-tf Grhl2 \
  mouse /path/to/object.h5ad /path/to/project/scenic-consensus
```

Start with **Coverage only** to check how many input genes and TFs are represented in each database before network inference. The report is `coverage.tsv`. Enter an optional TF symbol for a per-module coverage report after GRNBoost2 in a single or consensus analysis. `module_coverage.tsv` lists the candidate modules, their coverage in each database, and missing symbols. cisTarget skips a module for a database when 20% or more of its candidate genes are missing. A later consensus recurrence cutoff measures stability across runs.

The submission prints each Slurm job ID. The default analysis request is 20 CPUs and 128 GB on cpuq, using the partition’s default time limit. Use the app’s job time limit or `--time-minutes` to request a duration supported by your account. Run folders hold `stage`, `worker.log`, effective parameters, and reference and runtime details. On failure, inspect the relevant worker or Slurm log.

| Stage | Settings | Output |
| --- | --- | --- |
| GRN inference | GRNBoost2, species-specific TF list, seed 777 | adjacencies.tsv |
| cisTarget motif pruning | Promoter and ±10 kb gene rankings together, matching HGNC or MGI motif annotations, activating modules, unmasked correlations, rank 5000, AUC 0.05, NES 3, minimum 20 genes | regulons.csv |
| AUCell | Top 5% of ranked genes, seed 777 | activities.tsv.gz (one row per cell, one column per regulon) |

Each run writes `ctx-annotations.tsv` for pruning. For each motif–TF pair passing the pySCENIC annotation filters, it keeps the lowest motif-similarity q-value and then the highest orthologous identity. This accommodates repeated evidence for the same pair in clustered motif annotations.

## Consensus and RSS

Choose **Consensus** in the app for a stability analysis across independent seeds. The default is ten seeds and 80% recurrence. Each seed runs GRNBoost2 and cisTarget against the same frozen count matrix and references. The first seed runs as a baseline. The remaining seeds run in a Slurm array limited to two concurrent tasks. Aggregation waits for every seed to complete. A successfully completed seed with no regulons contributes to the denominator.

The consensus retains a signed regulon and its individual targets when they meet the selected recurrence across all requested seeds. `regulon_recurrence.tsv` and `target_recurrence.tsv` include findings below the cutoff. The final AUCell run scores retained targets with equal weights from `consensus.gmt`. If no signatures meet the cutoff, the run still saves its recurrence reports.

The SCENIC results view shows mean AUCell and regulon specificity scores (RSS) by a selected metadata column. RSS ranks are calculated from continuous AUCell scores on matched cells. Download the rank and recurrence tables to report stability alongside ranks. Recurrence measures sensitivity to the network seed on these cells. Evidence for population-level differences depends on biological replication. The [pySCENIC FAQ](https://pyscenic.readthedocs.io/en/stable/faq.html) describes post-pruning recurrence across independent runs.

## Advanced settings

Keep the standard Human or Mouse settings for the baseline. Under **Advanced SCENIC settings**, minimum module size, motif NES, ranking cutoff, and motif AUC can be adjusted for a separate sensitivity analysis. The AUCell scoring cutoff remains 0.05. Choosing a reference profile resets its displayed defaults.

The standalone reference profiles use hg38 for human and mm10 for mouse. Official [human rankings](https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based/), [mouse rankings](https://resources.aertslab.org/cistarget/databases/mus_musculus/mm10/refseq_r80/mc_v10_clust/gene_based/), [motif annotations](https://resources.aertslab.org/cistarget/motif2tf/), and [TF lists](https://resources.aertslab.org/cistarget/tf_lists/).

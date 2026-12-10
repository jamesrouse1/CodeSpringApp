# Standalone pySCENIC on bamdev1

## Shared setup

From the Mac containing the CodeSpringApp checkout, copy the three scripts to the shared reference directory. This requires write access to the reference directory.

```sh
ref=/grid/bsr/data/data/bsr_readable_data/references/scenic
ssh bamdev1 "mkdir -p '$ref/bin'"
cd ~/CSH/CodeSpringApp/bin
scp scenic-standard run-scrna-scenic scenic-loom.py "bamdev1:$ref/bin/"
ssh bamdev1
```

On bamdev1, install the official Aerts Lab gene-based v10 clustered resources. Repeating the installation verifies the cached files. Use `human`, `mouse`, or `both`. The installer checks the published SHA-1 for each Feather ranking database and records SHA-256 for all four files per species. Individual reference sets appear only after validation succeeds.

```sh
ref=/grid/bsr/data/data/bsr_readable_data/references/scenic
"$ref/bin/scenic-standard" install both
```

In CodeSpringApp, select **Human (hg38)** or **Mouse (mm10)** in the SCENIC reference menu. The app and standalone command resolve the same four files from the shared installation. The app submits its bundled worker and writes results into the current project's SCENIC directory. For installations at a different location, set `SCENIC_REFERENCE_ROOT` in the app process environment and the command-line shell.

The command uses Python 3.6+ and curl. Downloads require outbound HTTPS. The compute job uses the same Elzar Anaconda initialization and pySCENIC environment as the app: BSR's shared `/grid/bsr/data/data/bsr_readable_data/pipelines/envs/scenic_env_pyscenic0.12.1` (pySCENIC 0.12.1, which the v10 cisTarget databases need), or the person's own `scenic_env` when that is not installed. If pySCENIC lives in another environment, export `CSL_SCENIC_ENV` with its name or shared prefix before submission. Set `CSL_SCENIC_CONDA_SH` to override the conda initialization script. For Seurat inputs, an Rscript installation with Seurat and Matrix must be available. Set `CSL_RSCRIPT` to select its executable.

## Submit a run

Use a QC-filtered cell population, raw RNA counts, and species-matched gene symbols across the measured transcriptome. For AnnData put counts in `layers["counts"]` and symbols in `var_names`. For Seurat use the RNA counts layer and gene symbols as feature names. For Loom use a genes-by-cells count matrix with unique `Gene` and `CellID` attributes. Input and output paths must be accessible to compute nodes. Specify a new output directory for each run.

```sh
"$ref/bin/scenic-standard" run mouse /path/to/object.h5ad /path/to/project/scenic-run-01
```

The submission prints the Slurm job ID. The default request is 20 CPUs and 128 GB on cpuq, using the partition’s default time limit. To request a specific duration allowed by your account, use the optional job time limit in the app or append `--time-minutes 240` to the command above for four hours. In the output directory, `stage` shows progress and `worker.log` contains the commands’ output. On failure, the Slurm log also includes the last 40 lines. If submission or execution fails, inspect the error and use a new output directory for the next attempt.

| Stage | Settings | Output |
| --- | --- | --- |
| GRN inference | GRNBoost2, species-specific TF list, seed 777 | adjacencies.tsv |
| cisTarget motif pruning | Promoter and ±10 kb gene rankings together, matching HGNC or MGI motif annotations, activating modules, unmasked correlations, rank 5000, AUC 0.05, NES 3, minimum 20 genes | regulons.csv |
| AUCell | Top 5% of ranked genes, seed 777 | activities.tsv.gz (one row per cell, one column per regulon) |

Each run writes `ctx-annotations.tsv` for pruning. For each motif–TF pair passing the pySCENIC annotation filters, it keeps the lowest motif-similarity q-value and then the highest orthologous identity. This accommodates repeated evidence for the same pair in clustered motif annotations.

## App analysis settings

In **Run Pipeline → Advanced analysis → SCENIC regulon activity**, expand **Advanced SCENIC settings** and enable **Customize analysis thresholds**. You can set minimum candidate-module size, motif NES threshold, ranking cutoff and motif AUC cutoff. Choosing a reference profile resets the displayed defaults to that profile. With customization disabled, the existing reference-profile defaults are used.

For a moderate sensitivity comparison with the standard mouse/human profiles, try minimum module size **10** and motif NES **2.5**, retaining ranking cutoff **5000** and motif AUC **0.05**. This can retain smaller/weaker candidates; it does not guarantee recovery of a particular regulon. Keep the standard run for comparison. The AUCell scoring cutoff remains **0.05**. Each new run records its four motif/module settings in `parameters.tsv` and passes them explicitly to the worker. Invalid numeric settings are rejected before submission.

This changes new submissions; it does not resume an existing network automatically. Both the app's R controls and its worker must be updated in a deployed installation, followed by an app restart. The standalone command retains its existing defaults.

The standalone reference profiles use hg38 for human and mm10 for mouse. Official [human rankings](https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based/), [mouse rankings](https://resources.aertslab.org/cistarget/databases/mus_musculus/mm10/refseq_r80/mc_v10_clust/gene_based/), [motif annotations](https://resources.aertslab.org/cistarget/motif2tf/), and [TF lists](https://resources.aertslab.org/cistarget/tf_lists/).

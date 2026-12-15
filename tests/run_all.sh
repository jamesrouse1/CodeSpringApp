#!/usr/bin/env bash
set -Eeuo pipefail

repo_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
lab_root="${1:-$(cd -- "$repo_root/../CodeSpringLab-fix" && pwd)}"
(cd "$repo_root" && bash tests/smoke_test_fetchngs.sh)
(cd "$repo_root" && Rscript --vanilla tests/test_scrna_input_discovery.R)
(cd "$repo_root" && Rscript --vanilla tests/test_shared_examples.R)
(cd "$repo_root" && Rscript --vanilla tests/test_scrna_example_submission.R)
(cd "$repo_root" && Rscript --vanilla tests/test_scrna_umap_export.R)
(cd "$repo_root" && Rscript --vanilla tests/test_scrna_advanced.R)
(cd "$repo_root" && Rscript --vanilla tests/test_scrna_result_refresh.R)
(cd "$repo_root" && Rscript --vanilla tests/test_scenic_submission.R)
(cd "$repo_root" && Rscript --vanilla tests/test_embedded_rna_styles.R)
(cd "$repo_root" && Rscript --vanilla tests/test_chromatin_qc_refresh.R)
(cd "$repo_root" && Rscript --vanilla tests/test_log_navigation.R)
(cd "$repo_root" && Rscript --vanilla tests/test_result_file_tools.R)
(cd "$repo_root" && Rscript --vanilla tests/test_sample_submission_receipt.R)
(cd "$repo_root" && Rscript --vanilla tests/test_run_step_completion.R)
(cd "$repo_root" && node tests/test_pipeline_auto_advance.js)
(cd "$repo_root" && Rscript --vanilla tests/test_project_deletion.R)
(cd "$repo_root" && Rscript --vanilla tests/test_project_creation_conflicts.R)
(cd "$repo_root" && Rscript --vanilla tests/test_project_pipeline_routing.R)
(cd "$repo_root" && Rscript --vanilla tests/test_rna_counts_import.R)
(cd "$repo_root" && Rscript --vanilla tests/test_rna_gsea_submission.R)
(cd "$repo_root" && Rscript --vanilla tests/test_methods_draft.R)
(cd "$repo_root" && Rscript --vanilla tests/test_sarek_manifest.R)
(cd "$repo_root" && Rscript --vanilla tests/test_sarek_bam_inspector.R)
(cd "$repo_root" && bash tests/test_sarek_samtools_launcher.sh)
(cd "$repo_root" && Rscript --vanilla tests/test_sarek_manifest_shiny.R)
(cd "$repo_root" && Rscript --vanilla tests/test_sarek_explorer.R)
(cd "$repo_root" && Rscript --vanilla tests/test_sarek_clinvar.R)
(cd "$repo_root" && Rscript --vanilla tests/test_sarek_nextflow_input.R)
(cd "$repo_root" && Rscript --vanilla tests/test_sarek_sex_fallback.R)
(cd "$repo_root" && Rscript --vanilla tests/test_sarek_live_activity.R)
(cd "$repo_root" && Rscript --vanilla tests/test_sarek_submission.R)
(cd "$repo_root" && Rscript --vanilla tests/test_cutrun_backend.R)
(cd "$repo_root" && Rscript --vanilla tests/test_cutrun_nfcore_samplesheet.R)
(cd "$repo_root" && Rscript --vanilla tests/test_cutrun_nfcore_submission.R)
(cd "$repo_root" && Rscript --vanilla tests/test_cutrun_nfcore_workshop_fixes.R)
(cd "$repo_root" && Rscript tests/smoke_test_app_helpers.R "$lab_root")
(cd "$repo_root" && Rscript tests/test_hub_bridge.R "$lab_root")
CSL_CODESPRINGLAB_ROOT="$lab_root" "$repo_root/run_codespringweb.sh" --check-config
echo "All CodeSpringApp tests passed."

(cd "$repo_root" && Rscript --vanilla tests/test_action_progress.R)
(cd "$repo_root" && node tests/test_loading_feedback.js)

(cd "$repo_root" && Rscript --vanilla tests/test_project_controls.R)

(cd "$repo_root" && Rscript --vanilla tests/test_pipeline_welcome.R)
(cd "$repo_root" && node tests/test_project_gallery.js)

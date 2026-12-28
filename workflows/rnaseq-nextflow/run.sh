#!/usr/bin/env bash
set -euo pipefail
launcher="$1"
run_dir="$2"
export NXF_VER="$3"
export NXF_HOME="$4"
export NXF_OPTS="${NXF_OPTS:-} -Xmx3g"
mkdir -p "$NXF_HOME"
cd "$run_dir"
trap 'rc=$?; printf "%s\n" "$rc" > exit_code; exit "$rc"' EXIT
"$launcher" -log "$run_dir/nextflow.log" run "$run_dir/main.nf" \
  -c "$run_dir/nextflow.config" -params-file "$run_dir/params.json" \
  -work-dir "$run_dir/work" -with-trace "$run_dir/trace.tsv" \
  -with-report "$run_dir/report.html" -with-timeline "$run_dir/timeline.html"

#!/usr/bin/env bash
set -euo pipefail
script_dir="$1"; python_script="$2"; project_name="$3"; results_root="$4"
geneset="$5"; species="$6"; ref="$7"; comp="$8"; output="$9"
set +eu
source /etc/profile
module load BSR
module load Python/3.7.4-GCCcore-8.3.0
set -eu
python_exe=""
for choice in "${CSL_PYTHON_BIN:-}" python /grid/it/modules/bsr/software/Python/3.7.4-GCCcore-8.3.0/bin/python; do
  if [[ -n "$choice" ]] && command -v "$choice" >/dev/null 2>&1 && "$choice" -c 'import gseapy' >/dev/null 2>&1; then
    python_exe="$choice"
    break
  fi
done
[[ -n "$python_exe" ]] || { echo 'ERROR: no Python environment with GSEApy found' >&2; exit 127; }
mkdir -p "$output"
"$python_exe" -u "$python_script" "$script_dir" "$project_name" "$results_root" "$geneset" "$species" auto "$PWD/deseq" "$PWD/deseq" "$PWD/$output/" "$ref" "$comp"
compgen -G "$output/report.gseapy.*.csv" >/dev/null || { echo "ERROR: GSEApy wrote no report in $output" >&2; exit 1; }

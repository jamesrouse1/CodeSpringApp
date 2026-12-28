#!/usr/bin/env bash
set -euo pipefail
if ! type module >/dev/null 2>&1; then
  for init in /etc/profile.d/modules.sh /usr/share/Modules/init/bash /cm/local/apps/environment-modules/current/init/bash; do
    if [[ -s "$init" ]]; then set +u; source "$init"; set -u; break; fi
  done
fi
module load EBModules
module load R/4.2.0-foss-2021b
Rscript "$@"

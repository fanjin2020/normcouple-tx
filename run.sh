#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "$0")" && pwd -P)"
if [[ -n "${NCT_ENVS:-}" ]]; then
  export R44="${R44:-$NCT_ENVS/audit/bin/Rscript}"
  export NCT_BANK_PYTHON="${NCT_BANK_PYTHON:-$NCT_ENVS/reference/bin/python}"
  export NCT_PLOT_PYTHON="${NCT_PLOT_PYTHON:-$NCT_ENVS/reference/bin/python}"
  export NCT_BANK_RSCRIPT="${NCT_BANK_RSCRIPT:-$NCT_ENVS/study-r/bin/Rscript}"
  export NCT_VOOM_RSCRIPT="${NCT_VOOM_RSCRIPT:-$NCT_ENVS/study-r/bin/Rscript}"
  export NCT_EDGER_RSCRIPT="${NCT_EDGER_RSCRIPT:-$NCT_ENVS/count-r/bin/Rscript}"
  export NCT_MIXTURE_PYTHON="${NCT_MIXTURE_PYTHON:-$NCT_ENVS/mixtures/bin/python}"
  python="${NCT_AUDIT_PYTHON:-$NCT_ENVS/audit/bin/python}"
else
  python="${NCT_AUDIT_PYTHON:-python}"
fi
exec "$python" -B "$root/reproduce.py" "$@"

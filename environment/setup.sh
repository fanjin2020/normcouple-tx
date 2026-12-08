#!/usr/bin/env bash
# Linux: install isolated, explicit numerical profiles outside the repository.
set -euo pipefail
root="$(cd "$(dirname "$0")/.." && pwd -P)"
prefix="${1:?Usage: bash environment/setup.sh /absolute/new/env-root core|full}"
mode="${2:-core}"
[[ "$prefix" == /* && "$mode" =~ ^(core|full)$ ]] || { echo "Expected an absolute prefix and core|full" >&2; exit 2; }
mkdir -p "$prefix"
prefix="$(cd "$prefix" && pwd -P)"
case "$prefix/" in "$root/"*) echo "Keep environments outside the repository" >&2; exit 2;; esac
manager="${NCT_CONDA:-$(command -v micromamba || command -v conda)}"
envcreate() {
  local name="$1"; shift
  [[ ! -e "$prefix/$name" ]] || { echo "Existing environment $prefix/$name; not updating it in place." >&2; exit 2; }
  "$manager" create -y -p "$prefix/$name" --override-channels -c conda-forge -c bioconda --strict-channel-priority "$@"
}
envcreate audit python=3.12.14 pip r-base=4.4.2
"$prefix/audit/bin/python" -m pip install -r "$root/environment/audit-requirements.txt"
envcreate reference python=3.12.14 pip
"$prefix/reference/bin/python" -m pip install -r "$root/environment/reference-requirements.txt"
if [[ "$mode" == full ]]; then
  envcreate mixtures python=3.12.13 pip
  "$prefix/mixtures/bin/python" -m pip install -r "$root/environment/mixtures-requirements.txt"
  envcreate study-r r-base=4.5.3 r-matrix=1.7_6 bioconductor-singlecellexperiment=1.32.0 bioconductor-hdf5array=1.38.0 bioconductor-limma=3.66.0 r-statmod=1.5.2
  envcreate count-r r-base=4.4.2 bioconductor-edger=4.4.2 bioconductor-limma=3.62.2 r-statmod=1.5.1 r-locfit=1.5_9.12
fi
echo "Set NCT_ENVS=$prefix before bash run.sh. When a channel lacks an exact build, use an existing locked environment; do not remove the version constraints."

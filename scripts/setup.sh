#!/bin/bash
# Offline, isolated benchmark environments. This script never downloads.
set -euo pipefail
repo="$(cd "$(dirname "$0")/.." && pwd -P)"
: "${BENCH_WHEELHOUSE:?Set BENCH_WHEELHOUSE to a local wheel directory}"
: "${BENCH_PR_SOURCE:?Set BENCH_PR_SOURCE to the local PR #1296 CCL checkout}"
if [[ "$BENCH_PR_SOURCE" != /* || ! -e "$BENCH_PR_SOURCE/.git" ]]; then
  echo 'BENCH_PR_SOURCE must be an absolute local Git checkout' >&2
  exit 1
fi
[[ -d "$BENCH_WHEELHOUSE" ]] || { echo 'Missing local wheelhouse' >&2; exit 1; }
wheelhouse="$(cd "$BENCH_WHEELHOUSE" && pwd -P)"
pr_source="$(cd "$BENCH_PR_SOURCE" && pwd -P)"
recipe_root="${BENCH_CCL_RECIPE_ROOT:-$repo}"
[[ -f "$recipe_root/compile_ccl.sh" && -f "$recipe_root/set_installation_options.sh" ]] \
  || { echo 'Missing local CCL-benchmark compile recipe' >&2; exit 1; }
# The recipe takes GSL and FFTW from the operator's local ccldev prefix.
ccldev="${BENCH_CCLDEV_PREFIX:-${CONDA_PREFIX:-}}"
[[ -n "$ccldev" && -d "$ccldev/lib/pkgconfig" ]] \
  || { echo 'Set BENCH_CCLDEV_PREFIX to the local ccldev environment' >&2; exit 1; }
ccldev="$(cd "$ccldev" && pwd -P)"
source "$recipe_root/set_installation_options.sh"
[[ "$PYTHON_VERSION" == 3.12 ]] \
  || { echo 'The pinned CCL recipe requires Python 3.12' >&2; exit 1; }
expected=647ad4a401f646dec13cebcf32dd0b4d2164eb6b
[[ "$CCL_GIT_COMMIT" == "$expected" ]] \
  || { echo 'The local CCL recipe has a different PR commit' >&2; exit 1; }
python311="${BENCH_PY311:-python3.11}"
python312="${BENCH_PY312:-python3.12}"
"$python312" -c 'import sys; assert sys.version_info[:2] == (3, 12)' \
  || { echo 'BENCH_PY312 must be Python 3.12' >&2; exit 1; }
[ "$(git -C "$pr_source" rev-parse HEAD)" = "$expected" ] \
  || { echo 'CCL PR source is not 647ad4a4' >&2; exit 1; }
unset PYTHONHOME PYTHONPATH ROOTDIR
env_root="${BENCH_ENV_ROOT:-${repo}/.local}"
for name in env_cosmolike env_ccl_release env_ccl_branch; do
  if [[ -e "$env_root/$name" ]]; then
    echo "Choose a new BENCH_ENV_ROOT. Found $env_root/$name" >&2
    exit 1
  fi
done
mkdir -p "$env_root"
env_root="$(cd "$env_root" && pwd -P)"
"$python311" -m venv "$env_root/env_cosmolike"
"$python312" -m venv "$env_root/env_ccl_release"
"$python312" -m venv "$env_root/env_ccl_branch"
wheel=(--no-index --only-binary=:all: --find-links "$wheelhouse")
"$env_root/env_cosmolike/bin/python" -I -m pip --isolated install "${wheel[@]}" \
  'numpy==1.26.4' 'cosmolike-core[camb]' scipy pytest
"$env_root/env_ccl_release/bin/python" -I -m pip --isolated install "${wheel[@]}" \
  'numpy==1.26.4' 'pyccl==3.3.3' 'fast-pt==4.0.0' scipy
"$env_root/env_ccl_branch/bin/python" -I -m pip --isolated install "${wheel[@]}" \
  'numpy==1.26.4' 'fast-pt==4.0.0' scipy packaging pyyaml setuptools wheel swig 'threadpoolctl>=3.5,<4'
# Copy the existing compile recipe into a fresh private folder. The script
# expects .local/bin/python next to itself. A wrapper preserves the venv
# prefix; a second symlink to the interpreter can resolve to the base Python.
branch_stage="$(mktemp -d "$env_root/ccl-branch-recipe.XXXXXX")"
mkdir -p "$branch_stage/.local/bin"
printf '#!/bin/bash\nexec %q "$@"\n' "$env_root/env_ccl_branch/bin/python" \
  > "$branch_stage/.local/bin/python"
chmod 755 "$branch_stage/.local/bin/python"
cp "$recipe_root/compile_ccl.sh" "$branch_stage/compile_ccl.sh"
cp "$recipe_root/set_installation_options.sh" "$branch_stage/set_installation_options.sh"
branch_copy="$branch_stage/CCL"
git clone --local --no-hardlinks "$pr_source" "$branch_copy"
git -C "$branch_copy" checkout --detach "$expected"
[ "$(git -C "$branch_copy" rev-parse HEAD)" = "$expected" ] \
  || { echo 'Isolated PR copy has a different commit' >&2; exit 1; }
printf '\nCCL_PATH=%q\n' "$branch_copy" >> "$branch_stage/set_installation_options.sh"
(
  unset VIRTUAL_ENV ROOTDIR PYTHONPATH PYTHONHOME
  export CONDA_PREFIX="$ccldev" PATH="$ccldev/bin:$PATH" PYTHONNOUSERSITE=1
  cd "$branch_stage"
  source ./compile_ccl.sh
)
printf 'export BENCH_PIP_PY=%q\nexport BENCH_RELEASE_PY=%q\nexport BENCH_BRANCH_PY=%q\nexport BENCH_BRANCH_SOURCE=%q\n' \
  "$env_root/env_cosmolike/bin/python" "$env_root/env_ccl_release/bin/python" \
  "$env_root/env_ccl_branch/bin/python" "$branch_copy"

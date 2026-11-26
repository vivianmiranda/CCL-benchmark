#!/usr/bin/env bash
# Isolate Firecrown's NumPy<2.4 dependency from the existing CCL timing env.
set -euo pipefail
scripts=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
repo=$(cd "$scripts/../.." && pwd)
envdir="$repo/work/forecast_env"
"$repo/.local/bin/python" -m venv --system-site-packages "$envdir"
export PIP_CACHE_DIR="$repo/work/pip-cache"
"$envdir/bin/python" -m pip install --only-binary=:all: \
  numpy==2.3.5 astropy==8.0.3 sacc==2.4 pydantic==2.14.4 rich==15.0.0 typer==0.29.3
SETUPTOOLS_SCM_PRETEND_VERSION=1.16.2 "$envdir/bin/python" -m pip install --no-deps \
  'https://github.com/LSSTDESC/firecrown/archive/refs/tags/v1.16.2.tar.gz'
"$envdir/bin/python" - "$repo" <<'PY'
import site,sys
from pathlib import Path
repo=Path(sys.argv[1])
parent=repo/'.local/lib/python3.12/site-packages'
target=Path(site.getsitepackages()[0])/'benchmark_parent.pth'
target.write_text('import site; site.addsitedir('+repr(str(parent))+')\n')
PY
"$envdir/bin/python" "$scripts/prepare_firecrown_imports.py"
"$envdir/bin/python" -m pip freeze > "$repo/cocoa_comparison/accuracy/results/20261126/forecast_requirements.txt"

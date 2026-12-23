"""Offline setup preflight tests; none reach venv, pip, clone, or compile."""

import os
from pathlib import Path
import subprocess

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "setup.sh"


def _run(tmp_path, **settings):
    environment = os.environ.copy()
    for key in tuple(environment):
        if key.startswith("BENCH_") or key == "CONDA_PREFIX":
            environment.pop(key)
    environment["BENCH_ENV_ROOT"] = str(tmp_path / "environments")
    environment.update(settings)
    result = subprocess.run(["bash", str(SCRIPT)], cwd=tmp_path,
                            env=environment, text=True, capture_output=True,
                            check=False)
    assert result.returncode != 0
    assert not (tmp_path / "environments").exists()
    return result.stderr


def _fake_source(tmp_path):
    source = tmp_path / "checkout"
    (source / ".git").mkdir(parents=True)
    return str(source)


def test_requires_explicit_wheelhouse_before_any_side_effect(tmp_path):
    error = _run(tmp_path, BENCH_PR_SOURCE=_fake_source(tmp_path))
    assert "BENCH_WHEELHOUSE" in error


def test_rejects_relative_pr_source_before_any_side_effect(tmp_path):
    wheelhouse = tmp_path / "wheels"
    wheelhouse.mkdir()
    error = _run(tmp_path, BENCH_WHEELHOUSE=str(wheelhouse),
                 BENCH_PR_SOURCE="relative-checkout")
    assert "absolute local Git checkout" in error


def test_requires_local_compile_recipe_before_any_side_effect(tmp_path):
    wheelhouse = tmp_path / "wheels"
    wheelhouse.mkdir()
    error = _run(tmp_path, BENCH_WHEELHOUSE=str(wheelhouse),
                 BENCH_PR_SOURCE=_fake_source(tmp_path),
                 BENCH_CCL_RECIPE_ROOT=str(tmp_path / "missing-recipe"))
    assert "Missing local CCL-benchmark compile recipe" in error


def test_requires_local_ccldev_prefix_before_any_side_effect(tmp_path):
    wheelhouse = tmp_path / "wheels"
    wheelhouse.mkdir()
    error = _run(tmp_path, BENCH_WHEELHOUSE=str(wheelhouse),
                 BENCH_PR_SOURCE=_fake_source(tmp_path))
    assert "BENCH_CCLDEV_PREFIX" in error


def test_rejects_wrong_branch_python_before_git_or_install(tmp_path):
    wheelhouse = tmp_path / "wheels"
    wheelhouse.mkdir()
    ccldev = tmp_path / "ccldev"
    (ccldev / "lib" / "pkgconfig").mkdir(parents=True)
    wrong_python = tmp_path / "wrong-python"
    wrong_python.write_text("#!/bin/sh\nexit 7\n")
    wrong_python.chmod(0o755)
    error = _run(tmp_path, BENCH_WHEELHOUSE=str(wheelhouse),
                 BENCH_PR_SOURCE=_fake_source(tmp_path),
                 BENCH_CCLDEV_PREFIX=str(ccldev),
                 BENCH_PY312=str(wrong_python))
    assert "BENCH_PY312 must be Python 3.12" in error

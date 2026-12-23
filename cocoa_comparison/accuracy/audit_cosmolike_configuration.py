"""Check the current CoCoA source and saved November 26 results without running models."""

import ast
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.integrate import trapezoid
from scipy.interpolate import RectBivariateSpline
import yaml


HERE = Path(__file__).resolve().parent
COCOA = HERE.parents[2] / "cocoa" / "Cocoa"
RESULTS = HERE.parents[1] / "archive/cocoa_comparison/accuracy/results/20261126"
CORE = "external_modules/code/cosmolike_core"
LSST = "projects/lsst_y1"
REPOSITORIES = {"cocoa": ".", "cosmolike_core": CORE, "lsst_y1": LSST}
SOURCE_FILES = {
    CORE: (
        "cocoa_testing.py", "cosmolike/basics.c", "cosmolike/cosmo2D.c",
        "cosmolike/generic_interface.cpp", "cosmolike/redshift_spline.c",
    ),
    LSST: (
        "interface/MakefileCosmolike", "interface/interface.cpp",
        "likelihood/_cosmolike_prototype_base.py", "likelihood/combo_3x2pt.yaml",
        "tests/cocoa_test_utils.py", "tests/manifest_sha256.json",
        "tests/frozen/frozen_config_example2.py",
    ),
}
INTERFACE = f"{LSST}/interface/cosmolike_lsst_y1_interface.so"
FIDUCIAL = {mode: f"cocoa_fid_{mode}_cfastpt.npz" for mode in ("frozen", "high")}
READER_KEYS = ("photoz_histogram_akima", "photoz_interpolation_type", "photoz_zmid_convention")
PRESET_KEYS = (
    "accuracyboost", "internal_accuracyboost", "integration_accuracy",
    "lmax", "kmax_boltzmann", "lmax_nonlimber", "nonlimber_tolerance_gg",
    "nonlimber_tolerance_gs", "adopt_limber_gg", "adopt_limber_gs",
)
DEFAULT_KEYS = ("growth_k", *(f"integration_accuracy_{probe}" for probe in ("ss", "gs", "gg")))
# C_gg_tomo_limber_nl_lin_dd_nointerp_ells, indexed by min(abs(level), 7).
GG_AUTO_LIMBER_BASE_NODES = (128, 256, 512, 1024, 1024, 2048, 4096, 8192)


def require(condition, message):
    if not condition:
        raise SystemExit(f"CosmoLike configuration audit failed: {message}")


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def git(repo, *args):
    return subprocess.check_output(["git", "-C", str(COCOA / repo), *args])


def literal_setting(path, name):
    nodes = ast.parse(path.read_text()).body
    return next(ast.literal_eval(node.value) for node in nodes
                if isinstance(node, ast.Assign)
                and any(isinstance(target, ast.Name) and target.id == name for target in node.targets))


def verify_settings(saved, expected, defaults, label):
    for key, value in expected.items():
        require(saved.get(key) == value, f"{label} uses {key}={saved.get(key)!r}; expected {value!r}")
    for key, value in defaults.items():
        require(saved.get(key, value) == value, f"{label} overrides {key}")


def sampled_lens_means(saved):
    z, nz = saved["nz_z"], saved["nz_lens"]
    return trapezoid(nz * z, z, axis=1) / trapezoid(nz, z, axis=1)


def main():
    with np.load(RESULTS / FIDUCIAL["frozen"], allow_pickle=False) as saved:
        reference = json.loads(saved["meta"].item())
    commits = {name: git(repo, "rev-parse", "HEAD").decode().strip()
               for name, repo in REPOSITORIES.items()}
    require(commits == reference["commits"], f"checkout revisions differ from {FIDUCIAL['frozen']}")
    recorded_hashes = {path: sha256(COCOA / path) for path in reference["sha256"]}
    require(recorded_hashes == reference["sha256"], "interface or archived test harness hash differs")

    source_hashes = {}
    for repo, paths in SOURCE_FILES.items():
        for path in paths:
            relative_path = f"{repo}/{path}"
            current = (COCOA / relative_path).read_bytes()
            require(current == git(repo, "show", f"HEAD:{path}"), f"local edits in {relative_path}")
            source_hashes[relative_path] = hashlib.sha256(current).hexdigest()

    tests = COCOA / LSST / "tests"
    manifest = json.loads((tests / "manifest_sha256.json").read_text())["files"]
    for path, digest in manifest.items():
        require(sha256(tests / path) == digest, f"frozen test manifest mismatch in {path}")

    frozen = yaml.safe_load(literal_setting(tests / "frozen/frozen_config_example2.py", "yaml_string"))
    frozen_preset = frozen["likelihood"]["lsst_y1.combo_3x2pt"]
    high_overrides = literal_setting(tests / "cocoa_test_utils.py", "HIGH_ACCURACY_LIKELIHOOD")
    presets = {"frozen": frozen_preset, "high": frozen_preset | high_overrides}
    presets = {mode: {key: config[key] for key in PRESET_KEYS + READER_KEYS}
               for mode, config in presets.items()}
    camb = frozen["theory"]["camb"]["extra_args"]
    high_camb = literal_setting(COCOA / CORE / "cocoa_testing.py", "HIGH_ACCURACY_CAMB_EXTRA_ARGS")
    prototype = ast.parse((COCOA / LSST / "likelihood/_cosmolike_prototype_base.py").read_text())
    default_values = {key: set() for key in DEFAULT_KEYS}
    for node in ast.walk(prototype):
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
                and node.func.id == "getattr" and len(node.args) == 3
                and isinstance(node.args[1], ast.Constant) and node.args[1].value in default_values):
            default_values[node.args[1].value].add(ast.literal_eval(node.args[2]))
    require(all(len(values) == 1 for values in default_values.values()), "ambiguous likelihood defaults")
    defaults = {key: values.pop() for key, values in default_values.items()}

    exports = {}
    for archive in sorted(RESULTS.glob("cocoa_*.npz")):
        with np.load(archive, allow_pickle=False) as saved:
            meta = json.loads(saved["meta"].item())
            require(meta["commits"] == commits, f"commit mismatch in {archive.name}")
            require(meta["sha256"] == recorded_hashes, f"source hash mismatch in {archive.name}")
            verify_settings(meta["likelihood"], presets[meta["accuracy"]], defaults, archive.name)
            exports[archive.name] = {
                "sha256": sha256(archive), "accuracy": meta["accuracy"],
                "defaults_inherited": [key for key in defaults if key not in meta["likelihood"]],
                "native_lens_zmean_saved": "lens_zmean" in saved,
            }
            if archive.name in FIDUCIAL.values():
                z_pk = 1 / saved["a_pk"][::-1] - 1
                z_growth = 1 / saved["a_growth"][::-1] - 1
                log_pk = RectBivariateSpline(z_pk, np.log(saved["k_pk"]), np.log(saved["pk_linear"][::-1]))
                log_k = np.log(defaults["growth_k"])
                growth = np.exp(0.5 * (log_pk(z_growth, log_k)[:, 0] - log_pk(0, log_k)[0, 0]))
                error = float(np.max(np.abs(growth / saved["growth"][::-1] - 1)))
                require(error < 1e-8, f"unexpected growth history in {archive.name}: relative error {error}")
                exports[archive.name]["growth_max_relative_error_from_saved_linear_pk"] = error
                exports[archive.name]["sampled_lens_mean_z"] = sampled_lens_means(saved).tolist()

    ccl_pivots = {}
    for archive in sorted(RESULTS.glob("ccl_*matched*.npz")):
        with np.load(archive, allow_pickle=False) as saved:
            meta = json.loads(saved["meta"].item())
        name = Path(meta["input"]).name
        require(meta["input_sha256"] == exports[name]["sha256"], f"CoCoA input mismatch in {archive.name}")
        require(meta["settings"]["linear_reference"] == "lens_pivot", f"pivot option mismatch in {archive.name}")
        with np.load(RESULTS / name, allow_pickle=False) as saved:
            native = "lens_zmean" in saved
            means = saved["lens_zmean"] if native else sampled_lens_means(saved)
        error = float(np.max(np.abs(means - meta["settings"]["lens_pivot_z"])))
        require(error < 1e-12, f"lens pivot mismatch in {archive.name}: absolute error {error}")
        ccl_pivots[archive.name] = {
            "cocoa_input": name, "max_absolute_lens_pivot_error": error,
            "pivot_source": "native zmean" if native else "mean of saved sampled native n(z)",
        }
    require(len(ccl_pivots) == 7, "expected seven matched CCL archives")

    native_timings = sorted(RESULTS.glob("timing_quiet_five/cocoa_*.json"))
    require(len(native_timings) == 12, "expected 12 timed CoCoA LSST Y1 rows")
    for path in native_timings:
        report = json.loads(path.read_text())
        require(report["interface_sha256"] == recorded_hashes[INTERFACE], f"interface mismatch in {path.name}")
        for entry in report["inputs"]:
            name = Path(entry["path"]).name
            require(entry["sha256"] == exports[name]["sha256"], f"input mismatch in {path.name}: {name}")

    forecast = {}
    reader_override = {"photoz_interpolation_type": 1, "photoz_zmid_convention": 1}
    for path in sorted(RESULTS.glob("forecast/cocoa_*/report.json")):
        report = json.loads(path.read_text())
        expected = presets[report["accuracy"]] | reader_override
        for entry in report["evaluations"]:
            require(entry["core_commit"] == commits["cosmolike_core"], f"core revision mismatch in {path}")
            require(entry["interface_sha256"] == recorded_hashes[INTERFACE], f"interface mismatch in {path}")
            verify_settings(entry["likelihood"], expected, defaults, str(path.relative_to(RESULTS)))
        forecast[str(path.relative_to(RESULTS))] = {
            "evaluations": len(report["evaluations"]), "accuracy": report["accuracy"],
        }
    require(len(forecast) == 5, "expected five CoCoA forecast reports")

    print(json.dumps({
        "method": "Compare pinned source and archive provenance, resolve settings, and check saved tables",
        "cocoa_checkout_relative_to_benchmark": "../cocoa/Cocoa",
        "commits": commits, "archive_recorded_sha256": recorded_hashes,
        "tracked_source_matches_head_sha256": source_hashes,
        "frozen_manifest_files_verified": len(manifest),
        "likelihood_defaults": defaults, "likelihood_presets": presets,
        "gg_auto_limber_base_nodes_per_panel_levels_0_to_7": GG_AUTO_LIMBER_BASE_NODES,
        "camb_extra_args": {"frozen": camb, "high": camb | high_camb},
        "lsst_y1_exports": exports, "lsst_y1_matched_ccl_pivots": ccl_pivots,
        "lsst_y1_timing_rows_verified": len(native_timings),
        "forecast_reader_overrides": reader_override, "forecast_reports_verified": forecast,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()

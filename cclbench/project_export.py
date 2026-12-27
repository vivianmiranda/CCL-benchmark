"""Export the installed CoCoA project's fixed optical TATT benchmark bank.

Run from this repository with the activated CoCoA interpreter. A fresh output
folder receives twelve native predictions, their actual project precision,
and the CAMB tables supplied to CoCoA. This command does not measure time.
"""

from __future__ import annotations

import argparse
import ast
from contextlib import contextmanager
import ctypes
import hashlib
import importlib
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np


PROJECTS = {
    "lsst_y1": ("lsst_y1", "LSST", 4),
    "roman_real": ("roman_real", "roman", 4),
    "roman_fourier": ("roman_fourier", "roman", 3),
    "des_y3": ("des_y3", "DES", 4),
    "desy1xplanck_optical": ("desy1xplanck", "DES", 4),
}
WARMUPS = 2
POINTS = WARMUPS + 10
NZ_SAMPLES = 12001
LIKELIHOOD_OPTIONS = (
    "IA_model", "IA_code", "IA_redshift_evolution", "use_emulator",
    "non_linear_emul", "growth_k", "lmax", "lmax_nonlimber", "l_max_shear",
    "accuracyboost", "internal_accuracyboost", "nonlimber_accuracyboost",
    "integration_accuracy", "integration_accuracy_ss", "integration_accuracy_gs",
    "integration_accuracy_gg", "adopt_limber_ss", "adopt_limber_gs", "adopt_limber_gg",
    "nonlimber_tolerance_ss", "nonlimber_tolerance_gs", "nonlimber_tolerance_gg",
    "nonlimber_zmax", "kmax_boltzmann", "pk_z_refinement", "pk_zmax_camb",
    "photoz_histogram_akima", "photoz_histogram_akima_factor",
    "photoz_interpolation_type", "photoz_zmid_convention", "ggl_exclude", "bias_model",
)


def file_sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def array_sha(array):
    return hashlib.sha256(np.ascontiguousarray(array).tobytes()).hexdigest()


def tatt_point(path, prefix):
    """Read the shipped survey fixture's literal TATT amplitudes."""
    keys = {f"{prefix}_A2_1", f"{prefix}_A2_2", f"{prefix}_BTA_1"}
    for stmt in ast.parse(path.read_bytes(), filename=path.name).body:
        if isinstance(stmt, ast.Assign) and any(
                isinstance(target, ast.Name) and target.id == "TATT_POINT" for target in stmt.targets):
            values = ast.literal_eval(stmt.value)
            selected = {key: float(values[key]) for key in keys}
            if not all(np.isfinite(v) for v in selected.values()) or not all(
                    selected[f"{prefix}_{family}"] for family in ("A2_1", "BTA_1")):
                raise ValueError("Expected the project's nonzero TATT fixture")
            return selected
    raise ValueError("The installed project does not expose a public literal TATT_POINT")


def prepare_configuration(cocoa, project, load_yaml):
    directory, prefix, mcmc_number = PROJECTS[project]
    source = cocoa / "projects" / directory
    likelihood = directory + ".combo_3x2pt"
    paths = dict(
        mcmc=source / "mcmc" / f"EXAMPLE_MCMC{mcmc_number}.yaml",
        evaluation=source / "EXAMPLE_EVALUATE2.yaml",
        defaults=source / "likelihood/combo_3x2pt.yaml",
        likelihood_source=source / "likelihood/_cosmolike_prototype_base.py",
        tatt_fixture=source / "tests/cocoa_test_utils.py",
    )
    info = load_yaml(str(paths["mcmc"]))
    example = load_yaml(str(paths["evaluation"]))
    defaults = load_yaml(str(paths["defaults"]))
    options_name = directory + ".combo_6x2pt" if project == "desy1xplanck_optical" else likelihood
    options = dict(info["likelihood"][options_name])
    point = dict(example["sampler"]["evaluate"]["override"])
    for key, value in tatt_point(paths["tatt_fixture"], prefix).items():
        parameter = info["params"].get(key, {})
        if isinstance(parameter, dict) and "prior" in parameter:
            point[key] = value
        else:
            info["params"][key] = dict(parameter, value=value) if isinstance(parameter, dict) else value
    options["IA_model"] = 1
    info["likelihood"] = {likelihood: options}
    for key in ("output", "sampler"):
        info.pop(key, None)
    info.update(debug=False, timing=False, stop_at_error=True)
    resolved = {**defaults, **options}
    for key in ("print_datavector", "create_baryon_pca", "use_baryon_pca", "add_baryons_on_dv",
                "external_baryon_suppression", "include_HOD_GX", "include_halo_IA"):
        if resolved.get(key):
            raise ValueError(f"The installed {project} configuration activates unsupported {key}")
    if (set(info["theory"]) != {"camb"} or resolved.get("use_emulator") != 0 or
            resolved.get("IA_code") != 0 or resolved.get("IA_redshift_evolution") != 3 or
            resolved.get("non_linear_emul") != 2):
        raise ValueError("Expected the installed CAMB nonlinear-power route and CFASTPT power-law TATT")
    extra = info["theory"]["camb"].get("extra_args", {})
    if any(extra.get(key, value) != value for key, value in (
            ("omk", 0), ("TCMB", 2.7255), ("nnu", 3.046), ("num_massive_neutrinos", 1))):
        raise ValueError("The installed CAMB background differs from the CCL calculator contract")
    return source, prefix, likelihood, info, point, paths


def sampled_point(specification, names, override):
    """Use the shipped evaluation values, then deterministic MCMC reference locations."""
    point = {}
    for name in names:
        if name in override:
            value = override[name]
        else:
            reference = specification[name].get("ref")
            value = reference.get("loc") if isinstance(reference, dict) else reference
        if not isinstance(value, (int, float)) or not np.isfinite(value):
            raise ValueError(f"No finite public fixed-point value for {name}")
        point[name] = float(value)
    return point


def function(library, name, result, *arguments):
    symbol = getattr(library, name)
    symbol.argtypes = arguments
    symbol.restype = result
    return symbol


def layout(interface, likelihood, project):
    raw_mask = np.asarray(interface.get_mask()).ravel()
    if not np.isin(raw_mask, (0, 1)).all() or not raw_mask.any():
        raise ValueError("The native likelihood did not provide a nonempty binary mask")
    mask = raw_mask.astype(bool)
    precision = np.asarray(interface.get_inv_cov_masked(), dtype=np.float64)
    if precision.shape == (len(mask), len(mask)):
        if np.any(precision[~mask]) or np.any(precision[:, ~mask]):
            raise ValueError("Native full precision has nonzero entries outside the mask")
        precision = precision[np.ix_(mask, mask)]
    if (precision.shape != (mask.sum(), mask.sum()) or not np.isfinite(precision).all()
            or not np.allclose(precision, precision.T, rtol=1e-9, atol=1e-14)):
        raise ValueError("The project precision does not match its retained-row order")

    ns, nl = likelihood.source_ntomo, likelihood.lens_ntomo
    ss = np.array([(i, j) for i in range(ns) for j in range(i, ns)], dtype=int)
    gs = np.asarray(interface.get_gs_redshift_bins(), dtype=int)
    excludes = {tuple(pair) for pair in getattr(likelihood, "ggl_exclude", ())}
    if not np.array_equal(gs, [(i, j) for i in range(nl) for j in range(ns) if (i, j) not in excludes]):
        raise ValueError("The native galaxy-shear order differs from the project layout")
    # fill_3x2pt_blocks emits one clustering auto per lens bin.
    gg = np.array([(i, i) for i in range(nl)], dtype=int)
    if project == "roman_fourier":
        bins = likelihood.ncl
        sizes = np.asarray(interface.compute_data_vector_3x2pt_fourier_sizes(), dtype=int)
        ell = np.asarray(interface.get_binning_fourier_space(), dtype=float).ravel()
        if len(ell) != bins or not np.all(np.diff(ell) > 0):
            raise ValueError("Invalid native Fourier bands")
        if mask[:bins * len(ss)].reshape(len(ss), bins)[:, ell >= likelihood.l_max_shear].any():
            raise ValueError("The project retains shear bands above its own shear cap")
        grid = {"ell_centers": ell}
    else:
        bins = likelihood.ntheta
        sizes = np.asarray(interface.compute_data_vector_3x2pt_real_sizes(), dtype=int)
        theta = np.geomspace(likelihood.theta_min_arcmin, likelihood.theta_max_arcmin, bins + 1)
        centers = np.asarray(interface.get_binning_real_space(), dtype=float).ravel()
        if not np.allclose(centers, (2 / 3) * np.diff(theta**3) / np.diff(theta**2), rtol=1e-10):
            raise ValueError("The real-space grid differs from the native project bins")
        grid = dict(theta_edges_deg=theta / 60, theta_edges_arcmin=theta)
    ss_count = len(ss) * (1 if project == "roman_fourier" else 2)
    if (not np.array_equal(sizes[:3], bins * np.array([ss_count, len(gs), len(gg)]))
            or sizes.sum() != len(mask) or mask[sizes[:3].sum():].any()):
        raise ValueError("The native project has a changed optical layout or retained non-optical rows")
    return dict(grid, block_sizes=sizes, ss_pairs=ss, gs_pairs=gs, gg_pairs=gg, mask=mask, icov=precision)


def redshift_and_bias(library, likelihood):
    z = np.linspace(0, float(likelihood.nonlimber_zmax), NZ_SAMPLES)
    data = {"nz_z": z}
    # The native readers include the active histogram and photo-z conventions.
    for kind, bins, mean in (("source", likelihood.source_ntomo, "zmean_source"),
                             ("lens", likelihood.lens_ntomo, "zmean")):
        density = function(library, f"nz_{kind}_photoz", ctypes.c_double, ctypes.c_double, ctypes.c_int)
        zmean = function(library, mean, ctypes.c_double, ctypes.c_int)
        nz = np.array([[density(zz, i) for zz in z] for i in range(bins)])
        norm = np.sum((nz[:, 1:] + nz[:, :-1]) * np.diff(z) / 2, axis=1)
        if np.any(nz[:, -3:]) or np.any(norm <= 0):
            raise ValueError(f"Native {kind} n(z) extends beyond the export grid or has invalid normalization")
        data[f"nz_{kind}"] = nz
        data[f"nz_{kind}_norm"] = norm
        data[f"{kind}_zmean"] = np.array([zmean(i) for i in range(bins)])
    for key, symbol in (("lens_bias_z", "gb1"), ("lens_bmag", "gbmag")):
        bias = function(library, symbol, ctypes.c_double, ctypes.c_double, ctypes.c_int)
        data[key] = np.array([[bias(zz, i) for zz in z] for i in range(likelihood.lens_ntomo)])
    return data


def extend_rsd_growth(data, nz_z, growth, rate):
    """Supply CCL's off-kernel RSD lookup with the native growth continuation.

    At ell=1 the RSD recurrence also evaluates power at 5 chi / 3.
    CCL does this before multiplying by the second radial weight, even
    where that weight is zero. Only extend the growth lookup, using the
    same CosmoLike functions and an existing background node. Never
    change an input power sample, a redshift distribution or a band.
    """
    a = data["a_growth"]
    background = data["a_bg"]
    chi = data["chi_bg"]
    edge = 1. / (1. + nz_z[-1])
    if not (background[0] < a[0] < edge <= 1.):
        raise ValueError("The growth and background tables must cover the entire tracer")
    distance = (5. / 3.) * np.interp(edge, background, chi)
    if distance <= np.interp(a[0], background, chi):
        return data
    if distance >= chi[0]:
        raise ValueError("The RSD lookup exceeds the supplied background")
    # Choose the nearest existing background sample beyond the shifted
    # edge. The physical tracer already ends before the old growth limit.
    index = np.flatnonzero(chi > distance)[-1]
    extra = background[index]
    factor = float(growth(float(extra)))
    slope = float(rate(float(1. / extra - 1.)))
    if not (np.isfinite(factor) and factor > 0. and np.isfinite(slope)):
        raise ValueError("The native growth continuation is invalid")
    return dict(data, a_growth=np.r_[extra, a],
                growth=np.r_[factor, data["growth"]],
                growth_rate=np.r_[slope, data["growth_rate"]])


def power_background_growth(kw, provider, library):
    """Convert the installed native CAMB tables to the CCL Mpc convention."""
    h0 = float(np.asarray(kw["H0"]).item())
    h = h0 / 100
    zp, zb, zg = (np.asarray(kw[key]).ravel() for key in ("z_2D", "z_1D", "z_G"))
    k = 10**np.asarray(kw["log10k_2D"]).ravel() * h
    for axis in (zp, zb, zg, k):
        if not np.all(np.diff(axis) > 0):
            raise ValueError("The native CAMB table has an invalid axis")
    a_bg, a_pk = 1 / (1 + zb[::-1]), 1 / (1 + zp[::-1])
    if zg[-1] < zp[-1]:
        # Query the same native continuation used by CoCoA at the final power node.
        zg = np.r_[zg, zp[-1]]
    a_growth = 1 / (1 + zg[::-1])
    growth = function(library, "growfac", ctypes.c_double, ctypes.c_double)
    rate = function(library, "f_growth", ctypes.c_double, ctypes.c_double)
    result = dict(a_pk=a_pk, k_pk=k, a_bg=a_bg,
                  chi_bg=np.asarray(kw["chi"]).ravel()[::-1] / h,
                  h_over_h0=np.asarray(provider.get_Hubble(zb))[::-1] / h0,
                  a_growth=a_growth, growth=np.array([growth(a) for a in a_growth]),
                  growth_rate=np.array([rate(z) for z in zg[::-1]]))
    if result["growth"][-1] != 1 or np.any(result["h_over_h0"] <= 0):
        raise ValueError("The native growth normalization or CAMB expansion history is invalid")
    for key, native in (("pk_linear", "lnP_linear"), ("pk_nonlin", "lnP_nonlinear")):
        result[key] = np.exp(np.asarray(kw[native]).reshape(len(zp), len(k), order="F")[::-1]) / h**3
        if np.any(result[key] <= 0):
            raise ValueError(f"The CAMB {key} table is not positive")
    return result


def metadata_point(parameters, prefix, likelihood, library):
    native = {key: float(value) for key, value in parameters.items() if key.startswith(prefix + "_")}
    point = {"LSST" + key[len(prefix):]: value for key, value in native.items()}
    for family, n, default in (
        ("M", likelihood.source_ntomo, 0.), ("DZ_S", likelihood.source_ntomo, 0.),
        ("DZ2_S", likelihood.source_ntomo, 1.), ("PM", likelihood.lens_ntomo, 0.),
        ("DZ_L", likelihood.lens_ntomo, 0.), ("DZ2_L", likelihood.lens_ntomo, 1.),
        ("B1_", likelihood.lens_ntomo, 1.), ("BMAG_", likelihood.lens_ntomo, 0.),
    ):
        for index in range(1, n + 1):
            point.setdefault(f"LSST_{family}{index}", default)
    flags = {key: getattr(likelihood, key) for key in LIKELIHOOD_OPTIONS if hasattr(likelihood, key)}
    for key in ("include_RSD_GG", "include_HOD_GX", "include_halo_IA",
                "use_lowrank_DD_GG", "use_nonlinear_kaiser_GG"):
        flags[key] = function(library, f"get_{key}", ctypes.c_int)()
    flags["include_RSD_GS"] = 0  # the optical project's native gamma_t convention
    flags["has_b2_galaxies"] = function(library, "has_b2_galaxies", ctypes.c_int)()
    flags["galaxy_bias_b1_code"] = int(likelihood.bias_model[0])
    if flags["galaxy_bias_b1_code"] != 0:
        raise ValueError("The optical comparison requires the installed project's constant per-bin galaxy bias")
    if flags["has_b2_galaxies"] or any(flags[key] for key in (
            "include_HOD_GX", "include_halo_IA", "use_lowrank_DD_GG", "use_nonlinear_kaiser_GG")):
        raise ValueError("The initialized optical model activates unsupported galaxy or alignment terms")
    if any(point.get(f"LSST_{family}{i}", 0.) for family in ("PM", "B2_", "B3NL_", "BK_", "ASEL_", "ALPHA2_")
           for i in range(1, likelihood.lens_ntomo + 1)):
        raise ValueError("The installed project evaluation has an unsupported nonzero lens term")
    return point, flags


def git_revision(path):
    if not (path / ".git").exists():
        return None
    return subprocess.check_output(["git", "-C", str(path), "rev-parse", "HEAD"], text=True).strip()


@contextmanager
def capture_installation(interface):
    original = interface.set_cosmology
    installed = {}

    def capture_tables(**tables):
        if installed:
            raise ValueError("Expected exactly one native cosmology installation per evaluation")
        installed.update({key: np.array(value, copy=True) for key, value in tables.items()})
        return original(**tables)

    interface.set_cosmology = capture_tables
    try:
        yield installed
    finally:
        interface.set_cosmology = original


def export(cocoa, project, output):
    os.environ["COBAYA_NOMPI"] = "1"
    from cobaya.model import get_model
    from cobaya.yaml import yaml_load_file
    import cobaya

    source, prefix, name, info, override, paths = prepare_configuration(cocoa, project, yaml_load_file)
    if not Path(cobaya.__file__).resolve().is_relative_to((cocoa / "cobaya").resolve()):
        raise ValueError("Use the activated CoCoA installation's Cobaya interpreter")
    sys.path.insert(0, str(source / "interface"))
    interface = importlib.import_module(f"cosmolike_{source.name}_interface")
    binary = Path(interface.__file__).resolve()
    if not binary.is_relative_to((source / "interface").resolve()) or binary.suffix != ".so":
        raise ValueError("The compiled production project interface must come from the selected CoCoA installation")
    library = ctypes.CDLL(str(binary))
    with capture_installation(interface) as installed, get_model(info) as model:
        likelihood = model.likelihood[name]
        camb = model.theory["camb"].camb
        camb_root = (cocoa / "external_modules/code/CAMB").resolve()
        camb_binary = Path(camb.baseconfig.CAMBL).resolve()
        if not (Path(camb.__file__).resolve().is_relative_to(camb_root) and camb_binary.is_relative_to(camb_root)):
            raise ValueError("CoCoA loaded CAMB from outside the selected installation")
        model.add_requirements({"Hubble": {"z": likelihood.z_interp_1D}})
        sample = sampled_point(model.info()["params"], model.parameterization.sampled_params(), override)
        amplitudes = [sample["As_1e9"] * (1 + .001 * (i - (POINTS - 1) / 2)) for i in range(POINTS)]
        geometry = layout(interface, likelihood, project)
        mask = geometry["mask"]
        paths.update(interface=binary, camb_binary=camb_binary,
                     dataset=Path(likelihood.path) / likelihood.data_file,
                     mask=Path(likelihood.mask_file), covariance=Path(likelihood.cov_file),
                     lens_nz=Path(likelihood.lens_file), source_nz=Path(likelihood.source_file),
                     observed_vector=Path(likelihood.data_vector_file))
        identities = {f"{key}_sha256": file_sha(path) for key, path in paths.items()}
        identities.update(camb_version=camb.__version__, cobaya_version=cobaya.__version__,
                          exporter_sha256=file_sha(Path(__file__)))
        for key, path in (("cocoa", cocoa.parent), ("project", source), ("camb", camb_root),
                          ("cosmolike_core", cocoa / "external_modules/code/cosmolike_core")):
            version = git_revision(path)
            if version:
                identities[f"{key}_revision"] = version
        predict = likelihood.get_datavector
        captured = []

        def capture_prediction(**parameters):
            vector = predict(**parameters)
            captured.append((np.array(vector, dtype=np.float64, copy=True).ravel(), parameters))
            return vector

        likelihood.get_datavector = capture_prediction
        output.mkdir(exist_ok=False)
        input_rows = []
        for index, amplitude in enumerate(amplitudes):
            installed.clear()
            captured.clear()
            point = dict(sample, As_1e9=amplitude)
            loglikes = model.loglikes(point, cached=False, return_derived=False)
            if not np.isfinite(loglikes).all() or len(captured) != 1 or not installed:
                raise ValueError(f"No finite native project prediction at point {index}")
            dv, nuisance_inputs = captured[0]
            if (dv.shape != mask.shape or not np.isfinite(dv).all() or np.any(dv[~mask])
                    or not np.array_equal(mask, np.asarray(interface.get_mask(), dtype=bool).ravel())):
                raise ValueError("The live native vector and project mask do not agree")
            nuisance, flags = metadata_point(nuisance_inputs, prefix, likelihood, library)
            distributions = redshift_and_bias(library, likelihood)
            for native_key, family in (("lens_bias_z", "B1_"), ("lens_bmag", "BMAG_")):
                expected = np.array([nuisance[f"LSST_{family}{i}"]
                                     for i in range(1, likelihood.lens_ntomo + 1)])
                if not np.allclose(distributions[native_key], expected[:, None], rtol=1e-13, atol=0):
                    raise ValueError(f"Native {native_key} differs from the supported per-bin bias convention")
            pars = {key: float(model.provider.get_param(key)) for key in
                    ("H0", "omegam", "omegab", "omnuh2", "ns", "As", "mnu", "w", "wa")}
            if pars["omnuh2"] != float(installed["omegan2"].item()):
                raise ValueError("The installed neutrino density differs from CAMB")
            tables = power_background_growth(installed, model.provider, library)
            if project == "roman_real" and flags["include_RSD_GG"]:
                tables = extend_rsd_growth(
                    tables, distributions["nz_z"],
                    function(library, "growfac", ctypes.c_double, ctypes.c_double),
                    function(library, "f_growth", ctypes.c_double, ctypes.c_double))
            fields = dict(geometry, **distributions, **tables,
                          dv=dv, dv_retained=dv[mask])
            if not all(np.isfinite(value).all() for value in fields.values()):
                raise ValueError("The native project export contains nonfinite arrays")
            meta = dict(project=project, model="TATT", provider="CAMB", reference_source="project",
                        point_index=index, warmup=index < WARMUPS, as_1e9=amplitude,
                        point=nuisance, physical_point=point, pars=pars, likelihood=flags,
                        ia_one_plus_z_pivot=1.62, ia_c1_rhocrit=.01389,
                        identities=identities, dv_sha256=array_sha(dv), mask_sha256=array_sha(mask),
                        precision_sha256=array_sha(fields["icov"]))
            if "theta_edges_deg" in fields:
                meta["theta_unit"] = "degrees"
            filename = f"{project}-TATT-CAMB-{index:02d}.npz"
            with (output / filename).open("xb") as stream:
                np.savez_compressed(stream, **fields, meta=json.dumps(meta, allow_nan=False, sort_keys=True))
            input_rows.append(dict(file=filename, as_1e9=amplitude, sha256=file_sha(output / filename)))
        receipt = dict(project=project, provider="CAMB", model="TATT", identities=identities,
                       full_rows=mask.size, retained_rows=int(mask.sum()), warmups=WARMUPS,
                       timed_points=POINTS - WARMUPS, points=input_rows)
        with (output / "manifest.json").open("x") as stream:
            json.dump(receipt, stream, indent=2, allow_nan=False)
            stream.write("\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cocoa", type=Path, required=True, help="Active installation's Cocoa directory")
    parser.add_argument("--project", choices=PROJECTS, required=True)
    parser.add_argument("--output", type=Path, required=True, help="New directory for the exported bank")
    args = parser.parse_args(argv)
    cocoa, output = args.cocoa.resolve(), args.output.resolve()
    if not (cocoa / "projects").is_dir() or Path(os.environ.get("ROOTDIR", "")).resolve() != cocoa:
        parser.error("Activate the CoCoA installation named by --cocoa before running the exporter")
    if output.exists() or not output.parent.is_dir():
        parser.error("Choose an unused output directory with an existing parent")
    os.chdir(cocoa)
    export(cocoa, args.project, output)


if __name__ == "__main__":
    main()

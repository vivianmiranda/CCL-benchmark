"""Tests of the project receipt and CCL call surfaces without running CCL."""

from copy import deepcopy
import io
import json
from pathlib import Path
import unittest
from unittest.mock import Mock, patch

import numpy as np

from cclbench import project_timing as timing
from cclbench import settings


def point(index=0, *, real=True):
    z = np.array([0., .5, 1.])
    grid = np.array([.1, .2, .3]) if real else np.array([3.5, 9.75])
    mask = np.ones(12 if real else 10, dtype=bool)
    mask[-2:] = False  # projects can include trailing, fully masked CMB blocks
    mask[0] = False
    blocks = [4 if real else 2, 2, 4, 2]
    dv = np.where(mask, 1., 0.)
    icov = np.eye(int(mask.sum()))
    identities = {key + "_sha256": "0" * 64 for key in
                  ("interface", "camb_binary", "dataset", "mask", "covariance", "lens_nz", "source_nz")}
    identities.update(camb_version="1.6.5", cobaya_version="3.6.1", project_revision="a"*40)
    controls = dict(IA_model=1, IA_code=0, IA_redshift_evolution=3, use_emulator=0,
        include_HOD_GX=0, include_halo_IA=0, use_lowrank_DD_GG=0, use_nonlinear_kaiser_GG=0,
        has_b2_galaxies=0, adopt_limber_gg=0, adopt_limber_gs=0, adopt_limber_ss=0,
        include_RSD_GG=1, include_RSD_GS=0, lmax_nonlimber=8, lmax=20, l_max_shear=20)
    metadata = dict(project="lsst_y1" if real else "roman_fourier", model="TATT", provider="CAMB",
        reference_source="project", identities=identities, point_index=index, warmup=index < timing.WARMUPS,
        theta_unit="degrees", point=dict(LSST_B1_1=1.1, LSST_B1_2=1.2, LSST_BMAG_1=0., LSST_BMAG_2=.5),
        likelihood=controls, ia_one_plus_z_pivot=1.62, ia_c1_rhocrit=.01389, pars={"As": index + 2.1e-9},
        dv_sha256=timing.array_sha(dv), mask_sha256=timing.array_sha(mask),
        precision_sha256=timing.array_sha(icov))
    data = dict(meta=metadata, nz_z=z, nz_source=np.ones((1, 3)), nz_lens=np.ones((2, 3)),
                source_zmean=np.array([.5]), lens_zmean=np.array([.3, .4]),
                nz_source_norm=np.ones(1), nz_lens_norm=np.ones(2), ss_pairs=np.array([[0, 0]]),
                gs_pairs=np.array([[1, 0]]), gg_pairs=np.array([[0, 0], [1, 1]]),
                block_sizes=np.array(blocks), dv=dv, dv_retained=dv[mask], mask=mask,
                icov=icov, pk_linear=np.array([[index + 1.]]))
    if real:
        data.update(theta_edges_deg=grid, theta_edges_arcmin=60 * grid)
    else:
        data["ell_centers"] = grid
    return data


def rows():
    return [dict(index=i, phase="warmup" if i < 2 else "timed",
                 cosmology=str(i), point_sha256=f"point-{i}", reference_sha256=f"reference-{i}")
            for i in range(timing.COUNT)]


def bank():
    return [(item, timing.survey_layout(item)) for item in map(point, range(timing.COUNT))]


class ProjectGeometry(unittest.TestCase):
    def test_layout_preserves_project_pair_order_and_mask(self):
        layout = timing.survey_layout(point())
        self.assertEqual(layout.gs, [(1, 0)])
        self.assertEqual(layout.gg, [(0, 0), (1, 1)])
        self.assertEqual(layout.optical_size, 10)
        self.assertEqual(layout.mask.sum(), 9)

    def test_refuses_cross_clustering_or_mislabeled_angular_bins(self):
        for key, value, message in (
                ("gg_pairs", np.array([[0, 0], [0, 1]]), "one ordered"),
                ("theta_edges_arcmin", np.array([1., 2., 3.]), "across units")):
            data = point()
            data[key] = value
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, message):
                timing.survey_layout(data)

    def test_refuses_retained_nonoptical_rows_or_fourier_band_above_cap(self):
        data = point()
        data["mask"][-1] = True
        with self.assertRaisesRegex(ValueError, "non-optical"):
            timing.survey_layout(data)
        data = point(real=False)
        data["meta"]["likelihood"]["l_max_shear"] = 9.
        with self.assertRaisesRegex(ValueError, "shear cap"):
            timing.survey_layout(data)

    def test_refuses_unmatched_active_model(self):
        data = point()
        layout = timing.survey_layout(data)
        data["meta"]["likelihood"]["has_b2_galaxies"] = 1
        with self.assertRaisesRegex(ValueError, "no equivalent"):
            timing.check_controls(data, layout)

    def test_uses_full_binned_ccl_calls_and_exact_native_units(self):
        layout = timing.survey_layout(point())
        api = Mock()
        api.correlation.return_value = np.array([1., 2.])
        spectra = dict(ee=np.ones((1, 4)), bb=np.ones((1, 4)),
                       gs=np.ones((1, 4)), gg=np.ones((2, 4)))
        ell = np.arange(1, 5)
        result = timing.correlation_vector(api, None, layout, ell, spectra)
        self.assertTrue(np.all(result[~layout.mask] == 0))
        calls = api.correlation.call_args_list
        self.assertEqual([call.kwargs["type"] for call in calls], ["GG+", "GG-", "NG", "NN", "NN"])
        for call in calls:
            np.testing.assert_array_equal(call.kwargs["theta"], layout.grid[:-1])
            np.testing.assert_array_equal(call.kwargs["theta_max"], layout.grid[1:])
            np.testing.assert_array_equal(call.kwargs["ell"], ell)
            self.assertEqual(call.kwargs["method"], "legendre")

    def test_fourier_projects_limber_at_exact_centers_and_fkem_at_integers(self):
        calls = []

        def cl(_, __, grid, power, **options):
            calls.append((grid.tolist(), power, options))
            return 2 * grid if options else grid.copy()

        result = timing.project_lens(cl, "lens", "src", np.array([2.5, 5.25, 7.1]),
                                     "nl", "lin", cap=8, real=False)
        self.assertEqual(calls, [([2.5, 5.25, 7.1], "nl", {}),
                                 ([2., 3., 5., 6.], "nl", {"switch": 6, "linear": "lin"}),
                                 ([2., 3., 5., 6.], "nl", {})])
        np.testing.assert_allclose(result, [5., 10.5, 7.1])


class ProjectProtocol(unittest.TestCase):
    def test_reads_export_schema_and_validates_raw_digests(self):
        def buffers(change=None):
            files = []
            for i in range(timing.COUNT):
                item = point(i)
                if i == 3 and change:
                    change(item)
                item["meta"] = json.dumps(item["meta"])
                stream = io.BytesIO()
                np.savez(stream, **item)
                stream.seek(0)
                files.append(stream)
            return files

        paths = [Path(f"{i:02d}.npz") for i in range(timing.COUNT)]
        original_load = np.load
        for edit, match in ((None, None),
                            (lambda item: item["icov"].__setitem__((1, 1), 2), "precision digest"),
                            (lambda item: item["meta"].update(warmup=True), "original timed")):
            mocks = buffers(edit)
            with patch("cclbench.project_timing.np.load",
                       side_effect=lambda path, **kw: original_load(mocks[int(path.stem)], **kw)), patch(
                           "cclbench.project_timing.run.sha", side_effect=lambda path: path.stem):
                if match:
                    with self.assertRaisesRegex(ValueError, match):
                        timing.load_bank(paths)
                else:
                    items, references, factor = timing.load_bank(paths)
                    self.assertEqual(len(items), 12)
                    self.assertEqual(references[0]["phase"], "warmup")
                    self.assertEqual(references[2]["phase"], "timed")
                    np.testing.assert_array_equal(factor, np.eye(9))

    @patch("cclbench.project_timing.evaluate")
    def test_stops_candidate_on_first_unmatched_point_and_keeps_its_evidence(self, evaluate):
        points = bank()
        good = points[0][0]["dv"]
        bad = np.where(points[0][1].mask, 2., 0.)
        evaluate.side_effect = (good, bad, AssertionError("should stop"))
        result = timing.run_series(points, rows(), np.eye(9), settings.candidate("c0"), measure=False)
        self.assertEqual(evaluate.call_count, 2)
        self.assertFalse(timing.passed_series(result))
        self.assertEqual(result[-1]["delta_chi2"], 9.)
        self.assertEqual(result[-1]["phase"], "warmup")
        self.assertNotIn("seconds", result[-1])

    @patch("cclbench.project_timing.evaluate", side_effect=RuntimeError("failed /private/tmp/native"))
    def test_failure_is_reported_without_private_paths(self, evaluate):
        result = timing.run_series(bank(), rows(), np.eye(9), settings.candidate("c0"), measure=True)
        self.assertFalse(timing.passed_series(result))
        self.assertEqual(len(result), 1)
        self.assertEqual(result[0]["failure"]["reason"], "failed <path>")
        self.assertGreater(result[0]["seconds"], 0.)

    def test_selection_uses_first_passing_candidate_and_same_inputs(self):
        refs = rows()
        failed = [dict(refs[0], delta_chi2=0.2)]
        passing = [dict(reference, delta_chi2=0.01) for reference in refs]
        common = dict(references=refs, controls_sha256="control", provider="CAMB")
        receipt = dict(common, stage="select", complete=True, passed=True, setting="c1", attempts=[
            dict(setting="c0", passed=False, rows=failed),
            dict(setting="c1", passed=True, rows=passing),
        ])
        self.assertEqual(timing.selected_candidate(receipt, common).name, "c1")
        bad_input = deepcopy(receipt)
        bad_input["attempts"][1]["rows"][5]["point_sha256"] = "different"
        with self.assertRaisesRegex(ValueError, "different points"):
            timing.selected_candidate(bad_input, common)
        later = deepcopy(receipt)
        later["attempts"][0]["rows"] = passing
        with self.assertRaisesRegex(ValueError, "first passing"):
            timing.selected_candidate(later, common)


    def test_measure_reports_only_a_passing_mean_and_includes_warmups_in_gate(self):
        references = rows()
        common = dict(references=references, controls_sha256="control", provider="CAMB")
        selected = [dict(reference, delta_chi2=0.01) for reference in references]
        receipt = dict(common, stage="select", complete=True, passed=True, setting="c0",
                       attempts=[dict(setting="c0", passed=True, rows=selected)])
        items = bank()
        measured = [dict(reference, delta_chi2=0.04 if i == 0 else 0.02,
                         seconds=100. if i < timing.WARMUPS else i)
                    for i, reference in enumerate(references)]
        for samples, status in ((measured, 0), ([dict(measured[0], delta_chi2=0.2)], 1)):
            with self.subTest(status=status), patch.object(Path, "read_bytes",
                    return_value=json.dumps(receipt).encode()), patch.object(timing, "load_bank",
                    return_value=(items, references, np.eye(9))), patch.object(timing, "ccl_identity"), patch.object(
                    timing, "common_receipt", return_value=common), patch.object(
                    timing, "timing_hardware", return_value=dict(threads=8, blas_threads=1)), patch.object(
                    timing, "run_series", return_value=samples), patch.object(
                    timing.run, "_atomic_json") as write:
                self.assertEqual(timing.main(["measure", "--selection", "selected.json",
                    "--output", "project-timing-test.json", "unused.npz"]), status)
            result = write.call_args.args[1]
            self.assertEqual(result["rows"], samples)
            self.assertEqual(result["passed"], status == 0)
            if status:
                self.assertNotIn("mean_seconds", result)
                self.assertFalse(result["complete"])
            else:
                self.assertEqual(result["mean_seconds"], 6.5)
                self.assertEqual(result["max_delta_chi2"], 0.04)


if __name__ == "__main__":
    unittest.main()

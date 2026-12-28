"""G3 3-configuration regression tests for generic dimensionless L1-SPH scrap screener (V4.3.0)."""
from __future__ import annotations

import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

PACKAGE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PACKAGE / "src"))
import l1_sph_scrap_screener as screener


class L1SphScrapScreenerTests(unittest.TestCase):
    def _base_healthy_metrics(self, f_tf: float, ke_rem: float, vol_frac: float = 0.06, clr_ratio: float = 0.25, flat_tf: float = 10.0):
        return {
            "rho_init_ratio": 1.005,
            "starter_warn343_penetrations": 0,
            "vol_drift_pct": -0.05,
            "true_billet_added_mass_pct": 0.04,
            "mean_force_imbalance_pct": 1.8,
            "flywheel_energy_closure_err_pct": -0.45,
            "billet_ke_over_ie_bdc_pct": 0.30,
            "gap_min_bdc_mm": 1.8,
            "force_at_eval_gap_tf": f_tf,
            "ke_fly_rem_at_eval_gap_kj": ke_rem,
            "lateral_thrust_flat_p95_tf": flat_tf,
            "regions": {
                "critical_boss": {"vol_frac_of_cavity": vol_frac, "roof_clearance_ratio": clr_ratio},
            },
        }

    def test_invalid_inputs_fail_closed(self):
        metrics = self._base_healthy_metrics(480, 100)
        press = dict(rated_force_tf=1600, energy_max_kj=160)
        for source in (metrics, press):
            for key in source:
                if key in ("regions", "lateral_thrust_flat_p95_tf"):
                    continue
                for value in (None, float("nan"), float("inf"), -float("inf"), "1", True, "missing"):
                    with self.subTest(key=key, value=value):
                        copy = source.copy()
                        if value == "missing":
                            del copy[key]
                        else:
                            copy[key] = value
                        args = (copy, press) if source is metrics else (metrics, copy)
                        result = screener.evaluate_screening_gates(*args, {})
                        self.assertEqual(result["verdict"], "INVALID_NUMERICAL_RUN")
                        self.assertFalse(result["conservation_pass"])
        for key in press:
            for value in (0, -1):
                result = screener.evaluate_screening_gates(metrics, {**press, key: value}, {})
                self.assertFalse(result["conservation_pass"])

        # Non-finite / non-numeric regional metrics must also fail closed as INVALID_NUMERICAL_RUN
        region_cfg = [{"name": "critical_boss", "min_fill_ratio": 0.70, "max_roof_clearance_ratio": 0.50}]
        for bad_val in (None, float("nan"), float("inf"), -float("inf"), "1", True):
            with self.subTest(region_fill_ratio=bad_val):
                m_bad = self._base_healthy_metrics(480, 100)
                m_bad["regions"] = {"critical_boss": {"region_fill_ratio": bad_val, "roof_clearance_ratio": 0.25}}
                res = screener.evaluate_screening_gates(m_bad, press, {}, region_cfg)
                self.assertEqual(res["verdict"], "INVALID_NUMERICAL_RUN")
                self.assertFalse(res["conservation_pass"])
        # Missing configured region must also fail closed
        m_missing = self._base_healthy_metrics(480, 100)
        m_missing["regions"] = {}
        res_missing = screener.evaluate_screening_gates(m_missing, press, {}, region_cfg)
        self.assertEqual(res_missing["verdict"], "INVALID_NUMERICAL_RUN")
        self.assertFalse(res_missing["conservation_pass"])

    def test_penultimate_reversal(self):
        result = screener.truncate_at_bdc(np.arange(3), np.array([8, 6, 7]), np.array([-1, 0, 1]))
        self.assertTrue(result["stalled_before_tend"])

    def test_material_card_equivalence(self):
        import build_a105_spittel_card as card
        params = dict(zip(["A", *(f"m{i}" for i in range(1, 9))], card.COEFFICIENTS))
        for point in [(1040, 1, 1), (1040, 0, 0), (800, .001, .01), (750, 1, 4), (1100, 10, 5)]:
            self.assertAlmostEqual(screener.spittel_flow_stress(*point, params), card.stress(*point), delta=1e-6)
        self.assertAlmostEqual(card.stress(1040, 1, 1), 99.5144, places=4)

    def test_grid_refinement_and_gutters(self):
        from unittest.mock import patch
        lo = np.array([[0,0,0],[20,0,0],[20,20,0],[0,20,0]], float)
        faces = np.array([[0,1,2],[0,2,3]])
        args = (lo + [0,0,10], faces, lo, faces, [dict(name="part",axis="x",op="<",threshold_mm=9.7)])
        for step in (5, 2.5, 1.25):
            result = screener.compute_region_cad_volumes(*args, grid_step_mm=step)
            self.assertAlmostEqual(result["part"], 1940)
        upper = np.tile([10.,0.,0.,10.], 4)
        with patch.object(screener, "raycast_die_z_envelope", side_effect=[upper,np.zeros(16)]):
            with self.assertRaises(ValueError):
                screener.compute_region_cad_volumes(*args, grid_step_mm=5)
        # Single-component border-only exterior ring gutter with empty center must also raise ValueError
        ring = np.array([
            10., 10., 10., 10.,
            10.,  0.,  0., 10.,
            10.,  0.,  0., 10.,
            10., 10., 10., 10.,
        ])
        with patch.object(screener, "raycast_die_z_envelope", side_effect=[ring, np.zeros(16)]):
            with self.assertRaises(ValueError):
                screener.compute_region_cad_volumes(*args, grid_step_mm=5)

    def test_clearance_exhaustion(self):
        from unittest.mock import patch
        vertices = np.array([[0,0,0],[1,0,0],[0,1,0]], float)
        faces = np.array([[0,1,2]])
        with patch("scipy.spatial.cKDTree") as tree:
            tree.return_value.query.return_value = (np.array([0.]), None)
            with self.assertRaises(RuntimeError):
                screener.seat_sph_in_dies_3d(vertices[:1], vertices+10, faces, vertices, faces, .7)

    def test_flywheel_mass_and_oracle_and_gap_guards(self):
        # M_eff = 2 * E_max / v0^2
        m_eff = screener.compute_flywheel_mass_mg(160.0, 550.0)
        self.assertAlmostEqual(m_eff, 1057.85124, places=4)
        for bad_e, bad_v in ((-10.0, 500.0), (160.0, 0.0), (float("nan"), 550.0), (160.0, float("inf")), (True, 550.0)):
            with self.subTest(bad_e=bad_e, bad_v=bad_v):
                with self.assertRaises(ValueError):
                    screener.compute_flywheel_mass_mg(bad_e, bad_v)

        # L-085: commercial solver files strictly blocked
        for bad in ("step_100.KEY", "finish.DB", "s3-media-readback.json"):
            with self.assertRaises(ValueError):
                screener.validate_no_oracle_inputs([bad])
        screener.validate_no_oracle_inputs(["preform_upper.npz", "finish_lower.npz"])

        # L-086: thin-flash (< 5.0 mm) rejected from explicit SPH screener
        with self.assertRaises(ValueError):
            screener.validate_explicit_gap_boundary(3.5)
        screener.validate_explicit_gap_boundary(6.0)

    def test_bdc_rebound_truncation(self):
        t = np.array([0.0, 0.02, 0.04, 0.06, 0.08])
        gap = np.array([40.0, 20.0, 7.5, 9.2, 14.0])
        vz = np.array([-550.0, -400.0, -10.0, +180.0, +240.0])
        bdc = screener.truncate_at_bdc(t, gap, vz)
        self.assertEqual(bdc["i_bdc"], 2)
        self.assertAlmostEqual(bdc["gap_min_bdc_mm"], 7.5)
        self.assertTrue(bdc["stalled_before_tend"])
        self.assertEqual(len(bdc["gap_bdc"]), 3)

    def test_g3_three_archetypes_positive_and_negative_controls(self):
        """G3: Small axisymmetric, Medium elongated irregular, Large deep-cavity archetypes."""
        archetypes = [
            # (name, press_cfg, gate_cfg, region_cfgs, good_f, good_ke, under_f, over_f, stall_ke)
            (
                "small_axisymmetric",
                {"rated_force_tf": 630.0, "energy_max_kj": 45.0, "v0_mm_s": 480.0},
                {"eval_gap_mm": 5.5, "min_load_ratio": 0.22, "max_load_ratio": 0.45, "min_ke_rem_ratio": 0.38},
                [{"name": "critical_boss", "min_vol_frac": 0.040, "max_roof_clearance_ratio": 0.50}],
                195.0, 29.0, 110.0, 320.0, 11.0,
            ),
            (
                "medium_elongated_irregular",
                {"rated_force_tf": 1600.0, "energy_max_kj": 160.0, "v0_mm_s": 550.0},
                {"eval_gap_mm": 6.0, "min_load_ratio": 0.25, "max_load_ratio": 0.44, "min_ke_rem_ratio": 0.40},
                [{"name": "critical_boss", "min_vol_frac": 0.037, "max_roof_clearance_ratio": 0.52}],
                480.0, 101.0, 295.0, 865.0, 34.0,
            ),
            (
                "large_deep_cavity",
                {"rated_force_tf": 4000.0, "energy_max_kj": 420.0, "v0_mm_s": 600.0},
                {"eval_gap_mm": 8.0, "min_load_ratio": 0.24, "max_load_ratio": 0.46, "min_ke_rem_ratio": 0.42},
                [{"name": "critical_boss", "min_vol_frac": 0.045, "max_roof_clearance_ratio": 0.48}],
                1320.0, 265.0, 740.0, 2150.0, 120.0,
            ),
        ]
        for name, press, gate, regions, gf, gke, uf, of, ske in archetypes:
            with self.subTest(archetype=name):
                # 1. Positive control -> PASS_TO_DEFORM
                res_good = screener.evaluate_screening_gates(self._base_healthy_metrics(gf, gke), press, gate, regions)
                self.assertEqual(res_good["verdict"], "PASS_TO_DEFORM")
                self.assertTrue(res_good["conservation_pass"])

                # 2. Underfill negative control -> REJECT_SCRAP
                res_under = screener.evaluate_screening_gates(self._base_healthy_metrics(uf, gke * 1.25, vol_frac=0.025), press, gate, regions)
                self.assertEqual(res_under["verdict"], "REJECT_SCRAP")
                self.assertTrue(any("UNDERFILL_LOW_LOAD" in r for r in res_under["reasons"]))
                self.assertTrue(any("REGION_STARVATION" in r for r in res_under["reasons"]))

                # 3. Misplaced negative control (low lateral thrust still caught by region starvation + overload, L-087)
                res_mis = screener.evaluate_screening_gates(
                    self._base_healthy_metrics(of, ske, vol_frac=0.024, clr_ratio=0.64, flat_tf=5.0),
                    press, gate, regions,
                )
                self.assertEqual(res_mis["verdict"], "REJECT_SCRAP")
                self.assertTrue(any("REGION_STARVATION" in r for r in res_mis["reasons"]))
                self.assertTrue(any("OVERWEIGHT_FLASH_CHOKE" in r for r in res_mis["reasons"]))

                # 4. Overweight/stall negative control -> REJECT_SCRAP
                res_over = screener.evaluate_screening_gates(self._base_healthy_metrics(of, ske), press, gate, regions)
                self.assertEqual(res_over["verdict"], "REJECT_SCRAP")
                self.assertTrue(any("PRESS_ENERGY_STALL_RISK" in r for r in res_over["reasons"]))

                # 5. Conservation breach -> INVALID_NUMERICAL_RUN
                bad_num = self._base_healthy_metrics(gf, gke)
                bad_num["vol_drift_pct"] = -3.2
                res_inv = screener.evaluate_screening_gates(bad_num, press, gate, regions)
                self.assertEqual(res_inv["verdict"], "INVALID_NUMERICAL_RUN")
                self.assertFalse(res_inv["conservation_pass"])

    def test_lateral_thrust_advisory_default_and_cli_dry_run(self):
        press = {"rated_force_tf": 1600.0, "energy_max_kj": 160.0, "v0_mm_s": 550.0}
        gate = {"eval_gap_mm": 6.0, "min_load_ratio": 0.25, "max_load_ratio": 0.44, "min_ke_rem_ratio": 0.40}
        metrics = self._base_healthy_metrics(480.0, 100.0, flat_tf=40.0)  # 2.5% > 1.5% advisory
        res = screener.evaluate_screening_gates(metrics, press, gate, [])
        self.assertEqual(res["verdict"], "PASS_TO_DEFORM")
        self.assertTrue(any("LATERAL_THRUST_ADVISORY" in a for a in res["advisories"]))

        with TemporaryDirectory() as tmp:
            cfg_p = Path(tmp) / "cfg.json"
            met_p = Path(tmp) / "met.json"
            cfg_p.write_text(json.dumps({"press": press, "gates": gate, "critical_regions": []}), encoding="utf-8")
            met_p.write_text(json.dumps(metrics), encoding="utf-8")
            proc = subprocess.run(
                [sys.executable, "-B", str(PACKAGE / "src/l1_sph_scrap_screener.py"),
                 "--config", str(cfg_p), "--dry-run-gate", str(met_p)],
                capture_output=True, encoding="utf-8",
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(json.loads(proc.stdout)["verdict"], "PASS_TO_DEFORM")


    def test_density_three_shapes(self):
        for mode in ("cylinder_z", "cylinder_x", "bent_bar_x"):
            with self.subTest(mode=mode):
                pts, volume = screener.sample_analytic_billet_sph(mode, 2.0, y_apex_mm=15)
                self.assertAlmostEqual(volume / (len(pts) * 2.0 ** 3), 1.0, delta=0.02)

    def test_closed_region_and_empty_clearance(self):
        lo = np.array([[0, 0, 0], [10, 0, 0], [10, 10, 0], [0, 10, 0]], dtype=float)
        faces = np.array([[0, 1, 2], [0, 2, 3]])
        region = dict(name="half", axis="x", op="<", threshold_mm=5, roof_z0_mm=10)
        cad = screener.compute_region_cad_volumes(lo + [0, 0, 10], faces, lo, faces, [region])
        self.assertAlmostEqual(cad["half"], 500)
        for x, expected in [(1, 0.8), (8, 0.0)]:
            result = screener.measure_regions(np.array([[x, 0, 8]]), np.array([400]), 5, [region], cad, 1000)
            self.assertEqual(result["half"]["region_cad_vol_cm3"], 0.5)
            self.assertEqual(result["half"]["region_fill_ratio"], expected)
            if x == 8:
                self.assertIsNone(result["half"]["roof_clearance_mm"])
                self.assertEqual(result["half"]["roof_clearance_ratio"], 1.0)
            metrics = self._base_healthy_metrics(195, 29)
            metrics["regions"] = result
            gate = dict(region, min_fill_ratio=0.8, min_vol_frac=0.9)
            verdict = screener.evaluate_screening_gates(metrics, {"rated_force_tf": 630, "energy_max_kj": 45}, {}, [gate])
            self.assertEqual(verdict["verdict"], "PASS_TO_DEFORM" if expected else "REJECT_SCRAP")

    def test_stage_energy_defaults(self):
        metrics = self._base_healthy_metrics(195, 13.5)
        press = {"rated_force_tf": 630, "energy_max_kj": 45}
        for stage, expected in [("preform", "PASS_TO_DEFORM"), ("finish", "REJECT_SCRAP")]:
            result = screener.evaluate_screening_gates(metrics, press, {"stage_mode": stage})
            self.assertEqual(result["verdict"], expected)

    def test_cad_region_volume_translation_invariant_with_open_gutter(self):
        """Inner cavity volume must exclude open outer flash gutter and remain identical under arbitrary XY translation."""
        def make_guttered_die(shift_x=0.0, shift_y=0.0):
            # Outer open gutter [-40,40]^2 (thick=20), flash bridge [-25,25]^2 (thick=3), inner cavity [-15,15]^2 (thick=30)
            xs = np.array([-40.0, -25.0, -15.0, 15.0, 25.0, 40.0]) + shift_x
            ys = np.array([-40.0, -25.0, -15.0, 15.0, 25.0, 40.0]) + shift_y
            gx, gy = np.meshgrid(xs, ys, indexing="ij")
            # Build grid quads as triangles with exact piecewise Z
            up_v, lo_v, faces = [], [], []
            nx, ny = len(xs) - 1, len(ys) - 1
            for i in range(nx):
                for j in range(ny):
                    x0, x1 = xs[i], xs[i + 1]
                    y0, y1 = ys[j], ys[j + 1]
                    cx, cy = 0.5 * (x0 + x1) - shift_x, 0.5 * (y0 + y1) - shift_y
                    if abs(cx) < 15.0 and abs(cy) < 15.0:
                        hz = 15.0  # inner cavity (thick=30)
                    elif abs(cx) < 25.0 and abs(cy) < 25.0:
                        hz = 1.5   # flash bridge (thick=3 < 8)
                    else:
                        hz = 10.0  # open outer gutter (thick=20 > 8)
                    base = len(up_v)
                    for px, py in ((x0, y0), (x1, y0), (x1, y1), (x0, y1)):
                        up_v.append([px, py, hz])
                        lo_v.append([px, py, -hz])
                    faces.append([base, base + 1, base + 2])
                    faces.append([base, base + 2, base + 3])
            return np.array(up_v), np.array(faces, dtype=np.int32), np.array(lo_v), np.array(faces, dtype=np.int32)

        uv0, uf0, lv0, lf0 = make_guttered_die(0.0, 0.0)
        uv1, uf1, lv1, lf1 = make_guttered_die(300.0, -150.0)
        reg0 = [{"name": "neg_y_half", "axis": "y", "op": "<", "threshold_mm": 0.0}]
        reg1 = [{"name": "neg_y_half", "axis": "y", "op": "<", "threshold_mm": -150.0}]
        v0 = screener.compute_region_cad_volumes(uv0, uf0, lv0, lf0, reg0, pocket_min_thick_mm=8.0, grid_step_mm=2.5)["neg_y_half"]
        v1 = screener.compute_region_cad_volumes(uv1, uf1, lv1, lf1, reg1, pocket_min_thick_mm=8.0, grid_step_mm=2.5)["neg_y_half"]
        # True half inner cavity = 30 * 15 * 30 = 13,500 mm^3 (must NOT include outer gutter!)
        self.assertAlmostEqual(v0, 13500.0, delta=50.0)
        self.assertAlmostEqual(v0, v1, delta=1e-6)

    def test_select_eval_anim_frame_rejects_below_5mm(self):
        import re as _re
        anim_re = _re.compile(r"^CASEA(\d{3})$")
        t_bdc = np.array([0.0, 1.0, 2.0])
        gap_bdc = np.array([8.0, 6.2, 4.0])
        # Normal case picks A002 (gap=6.2mm >= 5.0mm) and never A003 (4.0mm)
        best_p, best_g = screener.select_eval_anim_frame(
            [Path("CASEA001"), Path("CASEA002"), Path("CASEA003")], anim_re, 1.0, t_bdc, gap_bdc, 6.0
        )
        self.assertEqual(best_p.name, "CASEA002")
        self.assertAlmostEqual(best_g, 6.2)
        # No eligible frame >= 5.0 mm must hard-raise RuntimeError instead of falling back to 4.0 mm
        with self.assertRaises(RuntimeError):
            screener.select_eval_anim_frame([Path("CASEA003")], anim_re, 1.0, t_bdc, gap_bdc, 6.0)


if __name__ == "__main__":
    unittest.main()

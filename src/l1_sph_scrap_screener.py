"""L1-SPH Zero-Oracle Bulk Forging Scrap Screener (V4.3.0 — Dual-Stage Generic & Dimensionless).

Implements V4.1.0–V4.3.0 L-084 / L-085 / L-086 / L-087 / L-088:
  - 100% Zero-Commercial-Solver-File independence (forbids .KEY, .DB, readback.json, /IMPDISP).
  - Operates at stage L1 across BOTH preforming (S1 billet -> S2 preform die) AND finishing
    (S2 preform -> S3 finish die) for bulk cavity-filling scrap screening at eval_gap_mm >= 5.0 mm
    (underfill, misplacement, unbent bar / bad metal distribution, overweight / flash-choke / stall).
    Thin-flash (< 5.0 mm), shallow surface laps, & final sign-off remain full-chain DEFORM.
  - Built-in analytic S1 billet generators (cylinder_z, cylinder_x, bent_bar_x) + cad_pocket + points_npz.
  - Pure press datasheet autonomous flywheel M_eff = 2 * E_max / v0^2 with free Z-DOF and BDC truncation.
  - Exact vertical ray-casting + 3D KD-tree normal clearance seating -> 0 Starter WARNING ID : 343.
  - 100% config-driven & dimensionless gates (G1 zero single-project hardcoding).
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
from pathlib import Path
import re
import subprocess
import time
from typing import Any

import numpy as np

ORACLE_FORBIDDEN_SUFFIXES = (".key", ".db")
ORACLE_FORBIDDEN_NAME_RE = re.compile(r"readback.*\.json$", re.IGNORECASE)
EXPLICIT_MIN_EVAL_GAP_MM = 5.0
GRAVITY_N_PER_TF = 9806.65


def _is_finite_number(value: Any) -> bool:
    return isinstance(value, (int, float, np.integer, np.floating)) and not isinstance(value, bool) and math.isfinite(float(value))


def compute_flywheel_mass_mg(energy_max_kj: float, v0_mm_s: float) -> float:
    """Compute equivalent translational flywheel mass M_eff (Mg) = 2 * E_max / v0^2."""
    if not _is_finite_number(energy_max_kj) or not _is_finite_number(v0_mm_s):
        raise ValueError("Press energy_max_kj and v0_mm_s must be finite positive numbers.")
    e_val = float(energy_max_kj)
    v_val = float(v0_mm_s)
    if e_val <= 0.0 or v_val <= 0.0:
        raise ValueError("Press energy_max_kj and v0_mm_s must be finite positive numbers.")
    return (2.0 * e_val * 1e6) / (v_val ** 2)


def validate_no_oracle_inputs(paths: list[str | Path]) -> None:
    """Hard-block any commercial FEM solver output file from entering L1-SPH inputs (L-085)."""
    for raw in paths:
        if raw is None:
            continue
        p = Path(raw)
        if p.suffix.lower() in ORACLE_FORBIDDEN_SUFFIXES or ORACLE_FORBIDDEN_NAME_RE.search(p.name):
            raise ValueError(f"L-085 ORACLE LEAKAGE BLOCKED: forbidden solver artifact '{p.name}'")


def validate_explicit_gap_boundary(eval_gap_mm: float) -> None:
    """Enforce L-086 boundary: explicit SPH screens bulk filling at gap >= 5.0 mm only."""
    if not math.isfinite(float(eval_gap_mm)) or float(eval_gap_mm) < EXPLICIT_MIN_EVAL_GAP_MM:
        raise ValueError(
            f"L-086 BOUNDARY VIOLATION: eval_gap_mm={eval_gap_mm:.2f} < {EXPLICIT_MIN_EVAL_GAP_MM:.1f} mm. "
            "Explicit SPH is limited to bulk scrap screening; use implicit DEFORM for thin-flash sign-off."
        )


def select_eval_anim_frame(
    anims: list[Path],
    anim_re: re.Pattern[str],
    dt_anim: float,
    t_bdc: np.ndarray,
    gap_bdc: np.ndarray,
    eval_gap_mm: float,
) -> tuple[Path, float]:
    """Select the ANIM frame closest to eval_gap_mm while hard-enforcing gap >= EXPLICIT_MIN_EVAL_GAP_MM."""
    validate_explicit_gap_boundary(eval_gap_mm)
    best_anim: Path | None = None
    best_diff = math.inf
    best_gap = math.nan
    for p in anims:
        m = anim_re.match(p.name)
        if not m:
            continue
        t_a = (int(m.group(1)) - 1) * dt_anim
        if t_a <= float(t_bdc[-1]) + 1e-6:
            g_a = float(np.interp(t_a, t_bdc, gap_bdc))
            if g_a >= EXPLICIT_MIN_EVAL_GAP_MM and abs(g_a - eval_gap_mm) < best_diff:
                best_diff, best_anim, best_gap = abs(g_a - eval_gap_mm), p, g_a
    if best_anim is None:
        raise RuntimeError(
            f"L-086 BOUNDARY VIOLATION: no eligible ANIM frame with gap >= {EXPLICIT_MIN_EVAL_GAP_MM:.1f} mm."
        )
    return best_anim, best_gap


def truncate_at_bdc(
    t_arr: np.ndarray,
    gap_arr: np.ndarray,
    vz_arr: np.ndarray,
) -> dict[str, Any]:
    """Locate bottom dead center i_bdc = argmin(gap) and truncate rebound tail (L-085)."""
    if len(t_arr) < 2 or len(gap_arr) != len(t_arr) or len(vz_arr) != len(t_arr):
        raise ValueError("t_arr, gap_arr, vz_arr must have equal length >= 2.")
    i_bdc = int(np.argmin(gap_arr))
    stalled_before_tend = bool(i_bdc < len(gap_arr) - 1 and float(vz_arr[i_bdc + 1]) > 0.0)
    return {
        "i_bdc": i_bdc,
        "gap_min_bdc_mm": float(gap_arr[i_bdc]),
        "stalled_before_tend": stalled_before_tend,
        "t_bdc": t_arr[: i_bdc + 1],
        "gap_bdc": gap_arr[: i_bdc + 1],
        "vz_bdc": vz_arr[: i_bdc + 1],
    }


def spittel_flow_stress(
    temp_c: float,
    strain_rate: float,
    strain: float,
    params: dict[str, float],
) -> float:
    """Use the A105 card's strain transition, rate extrapolation and plateau."""
    if __package__:
        from .build_a105_spittel_card import stress
    else:
        from build_a105_spittel_card import stress

    coefficients = (params["A"], params["m1"], params["m2"], params["m3"],
                    *(params.get(f"m{i}", 0.0) for i in range(4, 9)))
    return stress(temp_c, strain_rate, strain, tuple(map(float, coefficients)))


def evaluate_screening_gates(
    metrics: dict[str, Any],
    press_cfg: dict[str, float],
    gate_cfg: dict[str, Any],
    region_cfgs: list[dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Evaluate dimensionless physical scrap-screening & conservation gates (L-084/L-085/L-087)."""
    required = (
        "rho_init_ratio",
        "starter_warn343_penetrations",
        "vol_drift_pct",
        "true_billet_added_mass_pct",
        "mean_force_imbalance_pct",
        "flywheel_energy_closure_err_pct",
        "billet_ke_over_ie_bdc_pct",
        "force_at_eval_gap_tf",
        "ke_fly_rem_at_eval_gap_kj",
        "gap_min_bdc_mm",
    )

    finite = _is_finite_number

    invalid = [key for key in required if not finite(metrics.get(key))]
    for key in ("rated_force_tf", "energy_max_kj"):
        if not finite(press_cfg.get(key)) or float(press_cfg[key]) <= 0:
            invalid.append(key)
    if not invalid and not float(metrics["starter_warn343_penetrations"]).is_integer():
        invalid.append("starter_warn343_penetrations")
    lateral_key = "lateral_thrust_flat_p95_tf"
    if lateral_key in metrics or gate_cfg.get("enforce_lateral_hard_gate"):
        if not finite(metrics.get(lateral_key)):
            invalid.append(lateral_key)
    regions_map = metrics.get("regions")
    for region in region_cfgs or []:
        name = str(region["name"])
        values = regions_map.get(name) if isinstance(regions_map, dict) else None
        if not isinstance(values, dict):
            invalid.append(f"{name}.missing")
            continue
        if "min_fill_ratio" in region:
            if not finite(values.get("region_fill_ratio")):
                invalid.append(f"{name}.region_fill_ratio")
        elif "min_vol_frac" in region or "vol_frac_of_cavity" in values:
            if not finite(values.get("vol_frac_of_cavity")):
                invalid.append(f"{name}.vol_frac_of_cavity")
        if "max_roof_clearance_ratio" in region or "roof_clearance_ratio" in values:
            if not finite(values.get("roof_clearance_ratio")):
                invalid.append(f"{name}.roof_clearance_ratio")
    if invalid:
        return {"verdict": "INVALID_NUMERICAL_RUN", "conservation_pass": False,
                "conservation_failures": invalid, "reasons": invalid, "advisories": []}
    f_rated = float(press_cfg["rated_force_tf"])
    e_max = float(press_cfg["energy_max_kj"])
    eval_gap = float(gate_cfg.get("eval_gap_mm", 6.0))
    validate_explicit_gap_boundary(eval_gap)

    reasons: list[str] = []
    advisories: list[str] = []
    conservation_failures: list[str] = []

    # 1. Four-redline + initial density conservation audit (L-084)
    rho_ratio = float(metrics["rho_init_ratio"])
    vol_drift = abs(float(metrics["vol_drift_pct"]))
    addm_pct = float(metrics["true_billet_added_mass_pct"])
    imbal_pct = float(metrics["mean_force_imbalance_pct"])
    e_err_pct = abs(float(metrics["flywheel_energy_closure_err_pct"]))
    ke_ie_pct = float(metrics["billet_ke_over_ie_bdc_pct"])
    warn343 = int(metrics["starter_warn343_penetrations"])

    if warn343 != 0:
        conservation_failures.append(f"STARTER_PENETRATION(warn343={warn343})")
    if not (float(gate_cfg.get("rho_init_min", 0.98)) <= rho_ratio <= float(gate_cfg.get("rho_init_max", 1.02))):
        conservation_failures.append(f"INIT_DENSITY_OUT_OF_BAND(rho_ratio={rho_ratio:.4f})")
    if vol_drift > float(gate_cfg.get("max_vol_drift_pct", 2.0)):
        conservation_failures.append(f"VOLUME_DRIFT_BREACH(|dV|={vol_drift:.3f}%)")
    if addm_pct > float(gate_cfg.get("max_true_billet_added_mass_pct", 5.0)):
        conservation_failures.append(f"BILLET_ADDED_MASS_BREACH(addM={addm_pct:.3f}%)")
    if imbal_pct > float(gate_cfg.get("max_force_imbalance_pct", 5.0)):
        conservation_failures.append(f"FORCE_IMBALANCE_BREACH(imbal={imbal_pct:.2f}%)")
    if e_err_pct > float(gate_cfg.get("max_energy_closure_err_pct", 5.0)):
        conservation_failures.append(f"ENERGY_CLOSURE_BREACH(|E_err|={e_err_pct:.2f}%)")
    if ke_ie_pct > float(gate_cfg.get("max_ke_over_ie_pct", 5.0)):
        conservation_failures.append(f"NON_QUASISTATIC_BREACH(KE/IE={ke_ie_pct:.2f}%)")

    if conservation_failures:
        return {
            "verdict": "INVALID_NUMERICAL_RUN",
            "conservation_pass": False,
            "conservation_failures": conservation_failures,
            "reasons": conservation_failures,
            "advisories": advisories,
        }

    # 2. Dimensionless bulk forging scrap gates
    f_eval = float(metrics["force_at_eval_gap_tf"])
    f_ratio = f_eval / f_rated
    ke_rem = float(metrics["ke_fly_rem_at_eval_gap_kj"])
    ke_ratio = ke_rem / e_max
    gap_bdc = float(metrics["gap_min_bdc_mm"])
    f_lat = float(metrics.get("lateral_thrust_flat_p95_tf", 0.0))
    f_lat_ratio = f_lat / f_rated

    min_load_ratio = float(gate_cfg.get("min_load_ratio", 0.25))
    max_load_ratio = float(gate_cfg.get("max_load_ratio", 0.44))
    stage = gate_cfg.get("stage_mode", "finish")
    if stage not in ("preform", "finish"):
        raise ValueError("stage_mode must be preform or finish")
    default_ke = 0.25 if stage == "preform" else 0.40
    min_ke_rem_ratio = float(gate_cfg.get("min_ke_rem_ratio", default_ke))
    max_gap_bdc = eval_gap + float(gate_cfg.get("max_gap_bdc_excess_mm", 0.5))

    if f_ratio < min_load_ratio:
        reasons.append(f"UNDERFILL_LOW_LOAD(F/F_rated={f_ratio:.3f}<{min_load_ratio:.3f})")
    if f_ratio > max_load_ratio:
        reasons.append(f"OVERWEIGHT_FLASH_CHOKE(F/F_rated={f_ratio:.3f}>{max_load_ratio:.3f})")
    if ke_ratio < min_ke_rem_ratio or gap_bdc > max_gap_bdc:
        reasons.append(
            f"PRESS_ENERGY_STALL_RISK(KE_rem/E_max={ke_ratio:.3f}<{min_ke_rem_ratio:.3f}, "
            f"gap_bdc={gap_bdc:.2f}mm)"
        )

    # 3. Critical physical volume / roof-clearance region gates (dimensionless fractions)
    region_metrics = metrics.get("regions", {})
    for reg in region_cfgs or []:
        rname = str(reg["name"])
        rm = region_metrics[rname]
        if "min_fill_ratio" in reg:
            ratio = float(rm["region_fill_ratio"])
            if ratio < float(reg["min_fill_ratio"]):
                reasons.append(f"REGION_STARVATION[{rname}](region_fill_ratio={ratio:.4f}, minimum={reg['min_fill_ratio']})")
        elif "min_vol_frac" in reg:
            vol_frac = float(rm["vol_frac_of_cavity"])
            if vol_frac < float(reg["min_vol_frac"]):
                reasons.append(f"REGION_STARVATION[{rname}](vol_frac={vol_frac:.4f})")
        if "max_roof_clearance_ratio" in reg:
            clr_ratio = float(rm["roof_clearance_ratio"])
            if clr_ratio > float(reg["max_roof_clearance_ratio"]):
                reasons.append(f"REGION_STARVATION[{rname}](roof_clearance_ratio={clr_ratio:.4f})")


    # 4. Lateral thrust (L-087: diagnostic advisory by default; optional hard gate if explicitly requested)
    lat_diag_limit = float(gate_cfg.get("lateral_diag_ratio", 0.015))
    if f_lat_ratio > lat_diag_limit:
        msg = f"LATERAL_THRUST_ADVISORY(Flat/F_rated={f_lat_ratio:.4f}>{lat_diag_limit:.4f})"
        advisories.append(msg)
        if bool(gate_cfg.get("enforce_lateral_hard_gate", False)):
            reasons.append(msg)

    verdict = "PASS_TO_DEFORM" if not reasons else "REJECT_SCRAP"
    return {
        "verdict": verdict,
        "conservation_pass": True,
        "conservation_failures": [],
        "reasons": reasons,
        "advisories": advisories,
        "dimensionless_ratios": {
            "force_over_rated": round(f_ratio, 4),
            "ke_rem_over_emax": round(ke_ratio, 4),
            "lateral_over_rated": round(f_lat_ratio, 5),
        },
    }


def raycast_die_z_envelope(
    xy: np.ndarray,
    vertices: np.ndarray,
    faces: np.ndarray,
    side: str, *, keep_misses=False,
) -> np.ndarray:
    """Vectorized vertical ray-cast returning exact die surface Z envelope for each (x, y) query."""
    v0 = vertices[faces[:, 0]]
    v1 = vertices[faces[:, 1]]
    v2 = vertices[faces[:, 2]]
    tri_xmin = np.minimum(np.minimum(v0[:, 0], v1[:, 0]), v2[:, 0])
    tri_xmax = np.maximum(np.maximum(v0[:, 0], v1[:, 0]), v2[:, 0])
    tri_ymin = np.minimum(np.minimum(v0[:, 1], v1[:, 1]), v2[:, 1])
    tri_ymax = np.maximum(np.maximum(v0[:, 1], v1[:, 1]), v2[:, 1])

    e1x, e1y = v1[:, 0] - v0[:, 0], v1[:, 1] - v0[:, 1]
    e2x, e2y = v2[:, 0] - v0[:, 0], v2[:, 1] - v0[:, 1]
    det = e1x * e2y - e1y * e2x
    valid_tri = np.abs(det) > 1e-12
    inv_det = np.zeros_like(det)
    inv_det[valid_tri] = 1.0 / det[valid_tri]

    z_env = np.full(len(xy), np.inf if side == "upper" else -np.inf, dtype=np.float64)
    for i in range(len(xy)):
        px, py = float(xy[i, 0]), float(xy[i, 1])
        cand = np.nonzero(
            valid_tri & (tri_xmin <= px + 1e-9) & (tri_xmax >= px - 1e-9) & (tri_ymin <= py + 1e-9) & (tri_ymax >= py - 1e-9)
        )[0]
        if len(cand) == 0:
            continue
        dx = px - v0[cand, 0]
        dy = py - v0[cand, 1]
        u = (dx * e2y[cand] - dy * e2x[cand]) * inv_det[cand]
        v = (e1x[cand] * dy - e1y[cand] * dx) * inv_det[cand]
        hit = (u >= -1e-7) & (v >= -1e-7) & (u + v <= 1.0 + 1e-7)
        if not np.any(hit):
            continue
        hc = cand[hit]
        uh, vh = u[hit], v[hit]
        zh = v0[hc, 2] + uh * (v1[hc, 2] - v0[hc, 2]) + vh * (v2[hc, 2] - v0[hc, 2])
        z_env[i] = float(np.min(zh)) if side == "upper" else float(np.max(zh))

    missing = ~np.isfinite(z_env)
    if not keep_misses and np.any(missing):
        z_env[missing] = float(np.max(vertices[:, 2])) if side == "upper" else float(np.min(vertices[:, 2]))
    return z_env


def region_bounds(reg):
    for bound in reg.get("bounds", [reg]):
        axis = "xyz".index(bound["axis"].lower())
        if bound["op"] not in ("<", ">"):
            raise ValueError("Invalid region operator")
        yield axis, bound["op"], float(bound["threshold_mm"])


def compute_region_cad_volumes(up_v, up_f, lo_v, lo_f, critical_regions,
                               pocket_min_thick_mm=6.0, grid_step_mm=2.5):
    """Integrate closed die thickness in mm³ over clipped midpoint columns."""
    if not critical_regions:
        return {}
    if not math.isfinite(grid_step_mm) or grid_step_mm <= 0 or not pocket_min_thick_mm >= 0:
        raise ValueError("Invalid CAD integration settings")
    low = np.maximum(up_v.min(axis=0), lo_v.min(axis=0))[:2]
    high = np.minimum(up_v.max(axis=0), lo_v.max(axis=0))[:2]
    if np.any(high <= low):
        raise ValueError("Die projections do not overlap")
    edges = [np.r_[np.arange(start, stop, grid_step_mm), stop] for start, stop in zip(low, high)]
    left, bottom = np.meshgrid(edges[0][:-1], edges[1][:-1])
    right, top = np.meshgrid(edges[0][1:], edges[1][1:])
    xy = np.column_stack(((left + right).ravel(), (bottom + top).ravel())) / 2
    upper = raycast_die_z_envelope(xy, up_v.astype(float), up_f, "upper", keep_misses=True)
    lower = raycast_die_z_envelope(xy, lo_v.astype(float), lo_f, "lower", keep_misses=True)
    valid_2d = (np.isfinite(upper) & np.isfinite(lower) & (upper - lower >= pocket_min_thick_mm)).reshape(left.shape)
    from scipy.ndimage import label
    lbl, n_lbl = label(valid_2d)
    if n_lbl > 1:
        # Translation-invariant open-gutter exclusion: drop outer-border components first;
        # if multiple interior components remain, pick the one closest to the die bbox center.
        border_ids = set(lbl[0, :]) | set(lbl[-1, :]) | set(lbl[:, 0]) | set(lbl[:, -1])
        interior_ids = sorted(set(range(1, n_lbl + 1)) - border_ids)
        if len(interior_ids) == 1:
            valid_2d = lbl == interior_ids[0]
        elif len(interior_ids) > 1:
            cx, cy = 0.5 * (float(low[0]) + float(high[0])), 0.5 * (float(low[1]) + float(high[1]))
            xc, yc = 0.5 * (left + right), 0.5 * (bottom + top)
            best_id = min(
                interior_ids,
                key=lambda cid: float((xc[lbl == cid].mean() - cx) ** 2 + (yc[lbl == cid].mean() - cy) ** 2),
            )
            valid_2d = lbl == best_id
        else:
            raise ValueError("Multiple open gutters without an enclosed cavity")
    elif n_lbl == 1:
        border_ids = set(lbl[0, :]) | set(lbl[-1, :]) | set(lbl[:, 0]) | set(lbl[:, -1])
        if 1 in border_ids and not np.all(valid_2d):
            raise ValueError("Border-only exterior gutter without an enclosed inner cavity")
    elif n_lbl == 0:
        raise ValueError("No cavity above minimum thickness")
    valid = valid_2d.ravel()
    volumes = {}
    for reg in critical_regions:
        lo = np.column_stack((left.ravel(), bottom.ravel(), lower))[valid]
        hi = np.column_stack((right.ravel(), top.ravel(), upper))[valid]
        for axis, op, threshold in region_bounds(reg):
            if op == "<":
                hi[:, axis] = np.minimum(hi[:, axis], threshold)
            else:
                lo[:, axis] = np.maximum(lo[:, axis], threshold)
        volumes[str(reg["name"])] = float(np.maximum(hi - lo, 0).prod(axis=1).sum())
    return volumes


def measure_regions(points, volumes, gap, regions, cad_volumes, cavity_volume):
    result = {}
    for reg in regions:
        name = str(reg["name"])
        mask = np.ones(len(points), dtype=bool)
        for axis, op, threshold in region_bounds(reg):
            mask &= points[:, axis] < threshold if op == "<" else points[:, axis] > threshold
        filled = float(volumes[mask].sum())
        cad = cad_volumes[name]
        roof = float(reg["roof_z0_mm"])
        clearance = roof + gap - float(points[mask, 2].max()) if mask.any() else None
        result[name] = {
            "vol_cm3": round(filled / 1000, 2),
            "vol_frac_of_cavity": filled / max(1e-6, cavity_volume),
            "region_cad_vol_cm3": cad / 1000,
            "region_fill_ratio": filled / cad if cad > 0 else None,
            "roof_clearance_mm": round(clearance, 2) if clearance is not None else None,
            "roof_clearance_ratio": clearance / max(1.0, abs(roof)) if clearance is not None else 1.0,
        }
    return result



def seat_sph_in_dies_3d(
    sph_pts: np.ndarray,
    up_v: np.ndarray,
    up_f: np.ndarray,
    lo_v: np.ndarray,
    lo_f: np.ndarray,
    gapmin_mm: float,
) -> tuple[np.ndarray, float]:
    """Seat SPH points into lower die and place upper die with 3D KD-tree normal clearance -> 0 WARNING 343."""
    from scipy.spatial import cKDTree

    pts = sph_pts.astype(np.float64).copy()
    z_lo = raycast_die_z_envelope(pts[:, :2], lo_v, lo_f, "lower")
    pts[:, 2] += float(np.max(z_lo + gapmin_mm + 0.35 - pts[:, 2]))

    lo_surf = np.vstack([lo_v, lo_v[lo_f].mean(axis=1)])
    lo_tree = cKDTree(lo_surf)
    for _ in range(20):
        d_lo, _ = lo_tree.query(pts, k=1, workers=-1)
        if float(d_lo.min()) >= gapmin_mm + 0.15:
            break
        pts[:, 2] += 0.50
    else:
        raise RuntimeError("3D die clearance failed to converge in 20 iterations")

    z_up0 = raycast_die_z_envelope(pts[:, :2], up_v, up_f, "upper")
    gap_start = math.ceil(float(np.max(pts[:, 2] + gapmin_mm + 0.35 - z_up0)) * 10.0) / 10.0
    up_surf0 = np.vstack([up_v, up_v[up_f].mean(axis=1)])
    for _ in range(20):
        up_tree = cKDTree(up_surf0 + np.array([0.0, 0.0, gap_start]))
        d_up, _ = up_tree.query(pts, k=1, workers=-1)
        if float(d_up.min()) >= gapmin_mm + 0.15:
            break
        gap_start = round(gap_start + 0.50, 2)
    else:
        raise RuntimeError("3D die clearance failed to converge in 20 iterations")

    if int(np.sum(pts[:, 2] < z_lo + gapmin_mm)) > 0 or int(np.sum(pts[:, 2] > z_up0 + gap_start - gapmin_mm)) > 0:
        raise RuntimeError("Initial die penetration persisted after 3D seating.")
    return pts, gap_start


def sample_cad_pocket_sph(
    up_v: np.ndarray,
    up_f: np.ndarray,
    lo_v: np.ndarray,
    lo_f: np.ndarray,
    dx: float,
    *,
    pocket_min_thick_mm: float = 8.5,
    vol_scale: float = 1.0,
    x_shift_mm: float = 0.0,
    y_shift_mm: float = 0.0,
) -> tuple[np.ndarray, float]:
    """Rasterize the connected inner CAD preform pocket on exact cubic lattice dx (rho_init ~ 1.00)."""
    from scipy.ndimage import label

    s_lin = float(vol_scale) ** (1.0 / 3.0)
    uv = up_v.astype(np.float64) * s_lin
    lv = lo_v.astype(np.float64) * s_lin
    x_lim = float(np.abs(uv[:, 0]).max()) + dx
    y_lim = float(np.abs(uv[:, 1]).max()) + dx
    xs_pos = np.arange(0.5 * dx, x_lim, dx)
    xs = np.concatenate([-xs_pos[::-1], xs_pos])
    ys = np.arange(-math.ceil(y_lim / dx) * dx, y_lim + dx, dx)
    gx, gy = np.meshgrid(xs, ys, indexing="ij")
    xy = np.column_stack([gx.ravel(), gy.ravel()])

    z_up = raycast_die_z_envelope(xy, uv, up_f, "upper").reshape(gx.shape)
    z_lo = raycast_die_z_envelope(xy, lv, lo_f, "lower").reshape(gx.shape)
    th = z_up - z_lo

    lbl, _ = label(th > (float(pocket_min_thick_mm) * s_lin))
    cx, cy = int(np.argmin(np.abs(xs))), int(np.argmin(np.abs(ys)))
    inner_mask = lbl == lbl[cx, cy]
    if not np.any(inner_mask):
        raise ValueError("Connected inner preform pocket is empty; check pocket_min_thick_mm or die alignment.")

    z_min_all, z_max_all = float(z_lo[inner_mask].min()), float(z_up[inner_mask].max())
    zs = np.arange(math.floor(z_min_all / dx) * dx + 0.5 * dx, z_max_all + 0.5 * dx, dx)
    pts_list = []
    ii, jj = np.nonzero(inner_mask)
    for i, j in zip(ii, jj):
        za, zb = float(z_lo[i, j]), float(z_up[i, j])
        z_in = zs[(zs >= za) & (zs <= zb)]
        if len(z_in) > 0:
            pts_list.append(np.column_stack([np.full(len(z_in), float(xs[i])), np.full(len(z_in), float(ys[j])), z_in]))
    pts = np.vstack(pts_list).astype(np.float64)
    vol_cad_mm3 = float(np.sum(th[inner_mask]) * (dx ** 2))
    pts[:, 0] += float(x_shift_mm)
    pts[:, 1] += float(y_shift_mm)
    return pts, vol_cad_mm3


def sample_analytic_billet_sph(
    mode: str,
    dx: float,
    *,
    vol_scale: float = 1.0,
    x_shift_mm: float = 0.0,
    y_shift_mm: float = 0.0,
    radius_mm: float = 40.0,
    height_mm: float = 120.0,
    length_mm: float = 250.0,
    ry_mm: float = 40.0,
    rz_mm: float = 40.0,
    y_center_mm: float = 0.0,
    y_apex_mm: float = 0.0,
    y_tip_mm: float = 0.0,
    bend_exp: float = 1.8,
) -> tuple[np.ndarray, float]:
    """Generate an analytic S1 billet SPH lattice (cylinder_z, cylinder_x, or bent_bar_x) on spacing dx."""
    s = float(vol_scale) ** (1.0 / 3.0)
    if mode == "cylinder_z":
        r_s, h_s = float(radius_mm) * s, float(height_mm) * s
        xs = np.arange(-math.ceil(r_s / dx) * dx + 0.5 * dx, r_s + 0.5 * dx, dx)
        ys = np.arange(-math.ceil(r_s / dx) * dx + 0.5 * dx, r_s + 0.5 * dx, dx)
        zs = np.arange(-math.ceil(0.5 * h_s / dx) * dx + 0.5 * dx, 0.5 * h_s + 0.5 * dx, dx)
        gx, gy, gz = np.meshgrid(xs, ys, zs, indexing="ij")
        inside = (gx ** 2 + gy ** 2 <= r_s ** 2) & (np.abs(gz) <= 0.5 * h_s)
        pts = np.column_stack([gx[inside], gy[inside], gz[inside]]).astype(np.float64)
        vol_mm3 = math.pi * (r_s ** 2) * h_s
    elif mode in ("cylinder_x", "bent_bar_x"):
        lh = 0.5 * float(length_mm) * s
        ry_s, rz_s = float(ry_mm) * s, float(rz_mm) * s
        y0 = float(y_center_mm if mode == "cylinder_x" else y_apex_mm)
        yt = float(y_center_mm if mode == "cylinder_x" else y_tip_mm)
        xs = np.arange(-math.ceil(lh / dx) * dx + 0.5 * dx, lh + 0.5 * dx, dx)
        ymin, ymax = min(y0, yt) - ry_s - dx, max(y0, yt) + ry_s + dx
        ys = np.arange(math.floor(ymin / dx) * dx + 0.5 * dx, ymax + 0.5 * dx, dx)
        zs = np.arange(-math.ceil(rz_s / dx) * dx + 0.5 * dx, rz_s + 0.5 * dx, dx)
        gx, gy, gz = np.meshgrid(xs, ys, zs, indexing="ij")
        u = np.clip(np.abs(gx) / max(1e-6, lh), 0.0, 1.0)
        yc = y0 + (yt - y0) * (u ** float(bend_exp))
        inside = (np.abs(gx) <= lh) & (((gy - yc) / ry_s) ** 2 + (gz / rz_s) ** 2 <= 1.0)
        pts = np.column_stack([gx[inside], gy[inside], gz[inside]]).astype(np.float64)
        vol_mm3 = (2.0 * lh) * math.pi * ry_s * rz_s
    else:
        raise ValueError(f"Unsupported analytic billet mode: {mode!r}")

    if len(pts) == 0:
        raise ValueError(f"Analytic billet mode={mode!r} generated 0 particles; check dimensions vs dx.")
    pts[:, 0] += float(x_shift_mm)
    pts[:, 1] += float(y_shift_mm)
    return pts, float(vol_mm3)


def _oc_env(oc_root: Path, threads: int) -> dict[str, str]:
    env = os.environ.copy()
    exec_dir = oc_root / "exec"
    env["OPENRADIOSS_PATH"] = str(oc_root)
    env["RAD_CFG_PATH"] = str(oc_root / "hm_cfg_files")
    env["OMP_NUM_THREADS"] = str(threads)
    env["PATH"] = ";".join([
        str(oc_root / "extlib" / "h3d" / "lib" / "win64"),
        str(oc_root / "extlib" / "hm_reader" / "win64"),
        str(oc_root / "extlib" / "intelOneAPI_runtime" / "win64"),
        str(exec_dir),
    ]) + ";" + env.get("PATH", "")
    return env


def run_screening_case(config: dict[str, Any], out_dir: Path, *, starter_only: bool = False) -> dict[str, Any]:
    """Execute one zero-oracle L1-SPH bulk scrap screening run from a generic JSON config."""
    t0 = time.perf_counter()
    case_id = str(config["case_id"])
    press = config["press"]
    mat = config["material"]
    sol = config["solver"]
    gate_cfg = config["gates"]
    preform_cfg = config["preform"]
    dies_cfg = config["target_dies"]

    validate_no_oracle_inputs([
        preform_cfg.get("upper_npz"),
        preform_cfg.get("lower_npz"),
        preform_cfg.get("points_npz"),
        dies_cfg.get("upper_npz"),
        dies_cfg.get("lower_npz"),
    ])
    eval_gap_mm = float(gate_cfg.get("eval_gap_mm", 6.0))
    validate_explicit_gap_boundary(eval_gap_mm)

    dx = float(sol.get("dx_mm", 3.5))
    mass_scale = float(sol.get("mass_scale", 600.0))
    gapmin = float(sol.get("gapmin_mm", 0.70))
    threads = int(sol.get("threads", 8))
    target_stop_gap = float(sol.get("target_stop_gap_mm", max(5.0, eval_gap_mm - 1.0)))
    timeout_s = int(sol.get("engine_timeout_s", 3000))

    pmode = str(preform_cfg.get("mode", "cad_pocket"))
    if pmode == "cad_pocket":
        p_up = np.load(preform_cfg["upper_npz"])
        p_lo = np.load(preform_cfg["lower_npz"])
        sph_pts, vol_full = sample_cad_pocket_sph(
            p_up["vertices"], p_up["faces"].astype(np.int32),
            p_lo["vertices"], p_lo["faces"].astype(np.int32),
            dx,
            pocket_min_thick_mm=float(preform_cfg.get("pocket_min_thick_mm", 8.5)),
            vol_scale=float(preform_cfg.get("vol_scale", 1.0)),
            x_shift_mm=float(preform_cfg.get("x_shift_mm", 0.0)),
            y_shift_mm=float(preform_cfg.get("y_shift_mm", 0.0)),
        )
    elif pmode in ("cylinder_z", "cylinder_x", "bent_bar_x"):
        sph_pts, vol_full = sample_analytic_billet_sph(
            pmode, dx,
            vol_scale=float(preform_cfg.get("vol_scale", 1.0)),
            x_shift_mm=float(preform_cfg.get("x_shift_mm", 0.0)),
            y_shift_mm=float(preform_cfg.get("y_shift_mm", 0.0)),
            radius_mm=float(preform_cfg.get("radius_mm", 40.0)),
            height_mm=float(preform_cfg.get("height_mm", 120.0)),
            length_mm=float(preform_cfg.get("length_mm", 250.0)),
            ry_mm=float(preform_cfg.get("ry_mm", 40.0)),
            rz_mm=float(preform_cfg.get("rz_mm", 40.0)),
            y_center_mm=float(preform_cfg.get("y_center_mm", 0.0)),
            y_apex_mm=float(preform_cfg.get("y_apex_mm", 0.0)),
            y_tip_mm=float(preform_cfg.get("y_tip_mm", 0.0)),
            bend_exp=float(preform_cfg.get("bend_exp", 1.8)),
        )
    else:
        raw = np.load(preform_cfg["points_npz"])
        sph_pts = raw["points"].astype(np.float64).copy()
        vol_full = float(preform_cfg.get("vol_mm3", len(sph_pts) * (dx ** 3)))

    n_sph = len(sph_pts)
    rho_init_ratio = vol_full / (n_sph * (dx ** 3))

    up_npz = np.load(dies_cfg["upper_npz"])
    lo_npz = np.load(dies_cfg["lower_npz"])
    up_v, up_f = up_npz["vertices"].astype(np.float64).copy(), up_npz["faces"].astype(np.int32).copy()
    lo_v, lo_f = lo_npz["vertices"].astype(np.float64).copy(), lo_npz["faces"].astype(np.int32).copy()
    regions = config.get("critical_regions", [])
    cad_volumes = compute_region_cad_volumes(
        up_v, up_f, lo_v, lo_f, regions,
        gate_cfg.get("pocket_min_thick_mm", 6.0), gate_cfg.get("grid_step_mm", 2.5))
    sph_pts, gap_start = seat_sph_in_dies_3d(sph_pts, up_v, up_f, lo_v, lo_f, gapmin)
    up_v[:, 2] += gap_start

    flywheel_mass_mg = compute_flywheel_mass_mg(float(press["energy_max_kj"]), float(press["v0_mm_s"]))
    v_plan = float(sol.get("v_plan_mm_s", 0.85 * float(press["v0_mm_s"])))
    t_run = round(max(5.0, gap_start - target_stop_gap) / v_plan, 5)
    dt_min = (dx / 3.5) * math.sqrt(mass_scale / 600.0) * float(sol.get("base_dt_min_s", 4.5e-6))

    rho0 = float(mat.get("rho0_mg_mm3", 7.85e-9))
    e_mpa = float(mat.get("E_mpa", 206000.0))
    nu = float(mat.get("nu", 0.30))
    fric = float(mat.get("friction", 0.17))
    temp_c = float(mat["temp_c"])
    rho_scaled = rho0 * mass_scale
    mp_scaled = (rho_scaled * vol_full) / n_sph
    h_sph = 1.2 * dx

    out_dir.mkdir(parents=True, exist_ok=True)
    for stale in list(out_dir.glob(f"{case_id}A*")) + list(out_dir.glob("*.vtk")) + list(out_dir.glob(f"{case_id}T01*")):
        stale.unlink(missing_ok=True)
    starter_path = out_dir / f"{case_id}_0000.rad"
    engine_path = out_dir / f"{case_id}_0001.rad"

    up_nb, lo_nb = 1, 1 + len(up_v)
    sph_nb = lo_nb + len(lo_v)
    m_up_nid, m_lo_nid = sph_nb + n_sph, sph_nb + n_sph + 1
    strain_rates = tuple(float(r) for r in mat.get("strain_rates", (0.1, 1.0, 10.0, 50.0, 150.0)))
    strain_pts = tuple(float(e) for e in mat.get("strain_pts", (0.0, 0.01, 0.03, 0.06, 0.1, 0.2, 0.4, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0)))
    flow_table = mat.get("flow_stress_table")
    spittel_params = mat.get("spittel_params")

    with starter_path.open("w", encoding="ascii", newline="\n") as f:
        f.write("#RADIOSS STARTER\n/BEGIN\n")
        f.write(f"{case_id}\n      2022         0\n")
        f.write("                  Mg                  mm                   s\n")
        f.write("                  Mg                  mm                   s\n/NODE\n")
        for i, (x, y, z) in enumerate(up_v, start=up_nb):
            f.write(f"{i:10d}{x:20.8f}{y:20.8f}{z:20.8f}\n")
        for i, (x, y, z) in enumerate(lo_v, start=lo_nb):
            f.write(f"{i:10d}{x:20.8f}{y:20.8f}{z:20.8f}\n")
        for i, (x, y, z) in enumerate(sph_pts, start=sph_nb):
            f.write(f"{i:10d}{x:20.8f}{y:20.8f}{z:20.8f}\n")
        f.write(f"{m_up_nid:10d}{0.0:20.8f}{0.0:20.8f}{gap_start + 60.0:20.8f}\n")
        f.write(f"{m_lo_nid:10d}{0.0:20.8f}{0.0:20.8f}{-60.0:20.8f}\n")
        f.write("/PART/1\nUPPER_DIE\n" + f"{1:10d}{1:10d}\n")
        f.write("/PART/2\nLOWER_DIE\n" + f"{1:10d}{1:10d}\n")
        f.write("/PART/3\nBILLET_SPH\n" + f"{2:10d}{2:10d}\n/SH3N/1\n")
        for idx, (a, b, c) in enumerate(up_f, start=1):
            f.write(f"{idx:10d}{a + up_nb:10d}{b + up_nb:10d}{c + up_nb:10d}\n")
        f.write("/SH3N/2\n")
        for idx, (a, b, c) in enumerate(lo_f, start=1 + len(up_f)):
            f.write(f"{idx:10d}{a + lo_nb:10d}{b + lo_nb:10d}{c + lo_nb:10d}\n")
        f.write("/SPHCEL/3\n")
        for idx in range(n_sph):
            f.write(f"{sph_nb + idx:10d}{0:10d}{mp_scaled:20.10E}\n")
        f.write("/PROP/SHELL/1\nDIE_RIGID_SHELL\n")
        f.write(f"{1:10d}{0:10d}{0:10d}{0:10d}{0:10d}{'':10s}{0.0:20.6f}\n")
        f.write(f"{0.0:20.6f}{0.0:20.6f}{0.0:20.6f}{0.0:20.6f}{0.0:20.6f}\n")
        f.write(f"{1:10d}{'':10s}{1.0:20.6f}{0.0:20.6f}{'':10s}{0:10d}{0:10d}{0:10d}\n")
        f.write("/PROP/SPH/2\nBILLET_SPH_PROP\n")
        f.write(f"{mp_scaled:20.10E}{0.50:20.6f}{0.05:20.6f}{0.01:20.6f}{0:10d}{0:10d}\n")
        f.write(f"{1:10d}{h_sph:20.6f}{0.0:20.6f}\n")
        f.write("/MAT/ELAST/1\nDIE_RIGID_MAT\n" + f"{rho0:20.10E}\n{e_mpa:20.6f}{nu:20.6f}\n")
        f.write("/MAT/LAW36/2\nHOT_BILLET_MAT\n" + f"{rho_scaled:20.10E}\n")
        f.write(f"{e_mpa:20.6f}{nu:20.6f}{1.0E30:20.6E}{1.0E30:20.6E}{1.0E30:20.6E}\n")
        f.write(f"{len(strain_rates):10d}{1:10d}{0.0:20.6f}{1.0E30:20.6E}{1.0E30:20.6E}{'':10s}{0:10d}\n")
        f.write(f"{0:10d}{0.0:20.6f}{0:10d}{0.0:20.6f}{0.0:20.6f}\n")
        f.write("".join(f"{10 + i:10d}" for i in range(len(strain_rates))) + "\n")
        f.write("".join(f"{1.0:20.6f}" for _ in strain_rates) + "\n")
        f.write("".join(f"{r:20.6f}" for r in strain_rates) + "\n")
        for i, rate in enumerate(strain_rates):
            f.write(f"/FUNCT/{10 + i}\nFLOW_R{rate}\n")
            if flow_table is not None:
                for eps, sig in flow_table[str(rate)]:
                    f.write(f"{float(eps):20.8f}{float(sig):20.8f}\n")
            else:
                for eps in strain_pts:
                    f.write(f"{eps:20.8f}{spittel_flow_stress(temp_c, rate, eps, spittel_params):20.8f}\n")
        f.write("/GRNOD/PART/1\nUPPER_DIE_NODES\n" + f"{1:10d}\n")
        f.write("/GRNOD/PART/2\nLOWER_DIE_NODES\n" + f"{2:10d}\n")
        f.write("/GRNOD/PART/3\nBILLET_SPH_NODES\n" + f"{3:10d}\n")
        f.write("/GRNOD/NODE/10\nMASTER_UP\n" + f"{m_up_nid:10d}\n")
        f.write("/GRNOD/NODE/11\nMASTER_LO\n" + f"{m_lo_nid:10d}\n")
        f.write("/SURF/PART/1\nUPPER_DIE_SURF\n" + f"{1:10d}\n")
        f.write("/SURF/PART/2\nLOWER_DIE_SURF\n" + f"{2:10d}\n")
        f.write("/RBODY/1\nUPPER_DIE_FLYWHEEL\n")
        f.write(f"{m_up_nid:10d}{0:10d}{0:10d}{0:10d}{flywheel_mass_mg:20.6f}{1:10d}{0:10d}{2:10d}{0:10d}\n")
        f.write(f"{0.0:20.6f}{0.0:20.6f}{0.0:20.6f}\n{0.0:20.6f}{0.0:20.6f}{0.0:20.6f}\n{0:10d}\n")
        f.write("/RBODY/2\nLOWER_DIE_RBODY\n")
        f.write(f"{m_lo_nid:10d}{0:10d}{0:10d}{0:10d}{0.005:20.6f}{2:10d}{0:10d}{2:10d}{0:10d}\n")
        f.write(f"{0.0:20.6f}{0.0:20.6f}{0.0:20.6f}\n{0.0:20.6f}{0.0:20.6f}{0.0:20.6f}\n{0:10d}\n")
        f.write("/BCS/1\nLOWER_DIE_FIXED\n" + f"   111 111{0:10d}{11:10d}\n")
        f.write("/BCS/2\nUPPER_DIE_Z_FREE\n" + f"   110 111{0:10d}{10:10d}\n")
        f.write("/INIVEL/TRA/1\nFLYWHEEL_INIT_SPEED\n")
        f.write(f"{0.0:20.6f}{0.0:20.6f}{-float(press['v0_mm_s']):20.6f}{10:10d}{0:10d}\n")
        for cid, cname, sid in ((1, "CONTACT_UPPER_BILLET", 1), (2, "CONTACT_LOWER_BILLET", 2)):
            f.write(f"/INTER/TYPE7/{cid}\n{cname}\n")
            f.write(f"{3:10d}{sid:10d}{4:10d}{0:10d}{0:10d}{'':10s}{0:10d}{0:10d}{0:10d}{0:10d}\n")
            f.write(f"{0.0:20.6f}{0.0:20.6f}{0.0:20.6f}{'':20s}{0:10d}\n")
            f.write(f"{0.0:20.6f}{0.0:20.6f}{0.0:20.6f}{0.0:20.6f}{0:10d}{0:10d}\n")
            f.write(f"{1.0:20.6f}{fric:20.6f}{gapmin:20.6f}{0.0:20.6f}{0.0:20.6f}\n")
            f.write(f"       000{'':20s}{6:10d}{0.05:20.6f}{1.0:20.6f}{0.2:20.6f}\n")
            f.write(f"{0:10d}{0:10d}{0.0:20.6f}{2:10d}{0:10d}{0:10d}{0.0:20.6f}{0:10d}\n")
        f.write("/TH/INTER/1\nTH_CONTACTS\nDEF\n" + f"{1:10d}{2:10d}\n")
        f.write("/TH/RBODY/2\nTH_DIES\nDEF\n" + f"{1:10d}{2:10d}\n")
        f.write("/TH/PART/3\nTH_BILLET\nDEF\n" + f"{3:10d}\n")
        f.write("/TH/NODE/4\nTH_FLYWHEEL_KIN\nDZ        VZ\n" + f"{m_up_nid:10d}\n/END\n")

    with engine_path.open("w", encoding="ascii", newline="\n") as fe:
        fe.write(f"/RUN/{case_id}/1/\n{t_run:20.10f}\n/VERS/2022\n/PRINT/-500\n")
        fe.write(f"/DT/NODA/CST/0\n{0.9:20.6f}{dt_min:20.10E}\n")
        fe.write(f"/TFILE/4\n{t_run / 250.0:20.10f}\n")
        fe.write(f"/ANIM/DT\n{0.0:20.10f}{t_run / 48.0:20.10f}\n")
        fe.write("/ANIM/VECT/DISP\n/ANIM/ELEM/EPSP\n/ANIM/ELEM/DENS\n")

    oc_root = Path(sol["opencourant_root"])
    exec_dir = oc_root / "exec"
    env = _oc_env(oc_root, threads)
    st = subprocess.run([str(exec_dir / "starter_win64.exe"), "-i", starter_path.name, "-np", "1"],
                        cwd=out_dir, env=env, capture_output=True, text=True, timeout=180)
    if st.returncode != 0:
        raise RuntimeError(f"{case_id} Starter failed: {st.stdout[-400:]}")
    if __package__:
        from .rd_preflight_gate import scan_suite
    else:
        from rd_preflight_gate import scan_suite

    receipt = scan_suite(out_dir, deck=starter_path)
    if not receipt["all_pass"]:
        raise RuntimeError(f"{case_id} Starter preflight failed: {receipt['cases']}")
    starter = receipt["cases"][0]
    n_warn343 = starter["warn343_penetrations"]
    n_err = starter["errors"]

    if starter_only:
        return {
            "case_id": case_id, "mode": "STARTER_ONLY_PREFLIGHT", "n_sph": n_sph,
            "vol_cad_cm3": round(vol_full / 1000.0, 2), "rho_init_ratio": round(rho_init_ratio, 4),
            "gap_start_mm": round(gap_start, 2), "t_run_s": t_run,
            "starter_errors": n_err, "starter_warn343": n_warn343,
        }

    en = subprocess.run([str(exec_dir / "engine_win64.exe"), "-i", engine_path.name, "-nt", str(threads)],
                        cwd=out_dir, env=env, capture_output=True, text=True, timeout=timeout_s)
    if en.returncode != 0 or "NORMAL TERMINATION" not in en.stdout:
        raise RuntimeError(f"{case_id} Engine failed: {en.stdout[-400:]}")

    subprocess.run([str(exec_dir / "th_to_csv_win64.exe"), f"{case_id}T01"], cwd=out_dir, env=env, capture_output=True, timeout=60)
    with (out_dir / f"{case_id}T01.csv").open("r", encoding="ascii", errors="ignore") as f:
        rdr = csv.reader(f)
        hdr = [h.strip() for h in next(rdr)]
        rows = np.array([[float(x) for x in r if x.strip() != ""] for r in rdr if r], dtype=np.float64)

    t_arr = rows[:, 0]
    zm_tot = rows[:, hdr.index("Z-MOMENTUM")]
    zm_bil = rows[:, next(i for i, h in enumerate(hdr) if "BILLET_SPH" in h and h.endswith("ZMOM"))]
    vz_arr = (zm_tot - zm_bil) / flywheel_mass_mg
    dz_arr = np.zeros_like(t_arr)
    dz_arr[1:] = np.cumsum(0.5 * (vz_arr[:-1] + vz_arr[1:]) * np.diff(t_arr))
    gap_arr = gap_start + dz_arr

    bdc = truncate_at_bdc(t_arr, gap_arr, vz_arr)
    i_bdc, t_bdc, gap_bdc, vz_bdc = bdc["i_bdc"], bdc["t_bdc"], bdc["gap_bdc"], bdc["vz_bdc"]
    dt_bdc = np.diff(t_bdc)
    gap_mid = 0.5 * (gap_bdc[:-1] + gap_bdc[1:])
    c_up = [i for i, h in enumerate(hdr) if "CONTACT_UPPER_BILLET" in h]
    lo_rb = [i for i, h in enumerate(hdr) if "LOWER_DIE_RBODY" in h]
    f_fly_tf = np.abs(flywheel_mass_mg * (np.diff(vz_bdc) / dt_bdc)) / GRAVITY_N_PER_TF
    flo_z_tf = np.abs(np.diff(rows[: i_bdc + 1, lo_rb[2]]) / dt_bdc) / GRAVITY_N_PER_TF
    f_lat_tf = np.hypot(
        (np.diff(rows[: i_bdc + 1, c_up[0]] + rows[: i_bdc + 1, c_up[3]]) / dt_bdc) / GRAVITY_N_PER_TF,
        (np.diff(rows[: i_bdc + 1, c_up[1]] + rows[: i_bdc + 1, c_up[4]]) / dt_bdc) / GRAVITY_N_PER_TF,
    )

    ie_c = next(i for i, h in enumerate(hdr) if "BILLET_SPH" in h and h.endswith("IE"))
    ke_c = next(i for i, h in enumerate(hdr) if "BILLET_SPH" in h and h.endswith("KE"))
    m_c = next(i for i, h in enumerate(hdr) if "BILLET_SPH" in h and h.endswith("MASS"))
    fric_c, addm_c = hdr.index("FRICTIONAL CONTACT ENERGY"), hdr.index("ADDED MASS")

    ke_fly_0 = 0.5 * flywheel_mass_mg * (float(press["v0_mm_s"]) ** 2) / 1e6
    ke_fly_arr = 0.5 * flywheel_mass_mg * (vz_bdc ** 2) / 1e6
    fly_spent = float(ke_fly_0 - ke_fly_arr[-1])
    bil_abs = float((rows[i_bdc, ie_c] + rows[i_bdc, ke_c] + rows[i_bdc, fric_c]) / 1e6)
    e_err_pct = 100.0 * (bil_abs - fly_spent) / max(1e-6, fly_spent)
    addm_pct = 100.0 * float(rows[i_bdc, addm_c]) / max(1e-9, float(rows[0, m_c]))

    g_min = bdc["gap_min_bdc_mm"]
    if g_min <= eval_gap_mm + 0.05:
        ord_g = np.argsort(gap_mid)
        f_eval = float(np.interp(eval_gap_mm, gap_mid[ord_g], f_fly_tf[ord_g]))
        ke_rem = float(np.interp(eval_gap_mm, gap_bdc[::-1], ke_fly_arr[::-1]))
    else:
        f_eval, ke_rem = float(np.max(f_fly_tf)), float(ke_fly_arr[-1])

    act_lat = (gap_mid <= 25.0) & (gap_mid >= max(eval_gap_mm, g_min))
    f_lat_p95 = float(np.percentile(f_lat_tf[act_lat], 95)) if act_lat.any() else float(np.percentile(f_lat_tf, 95))
    act_imb = (gap_mid <= 22.0) & (gap_mid >= max(eval_gap_mm, g_min + 0.3))
    imbal_pct = float(np.mean(100.0 * np.abs(f_fly_tf[act_imb] - flo_z_tf[act_imb]) / np.maximum(1.0, f_fly_tf[act_imb]))) if act_imb.any() else 0.0

    # VTK frame closest to eval_gap_mm while strictly obeying g_a >= EXPLICIT_MIN_EVAL_GAP_MM (L-086)
    anim_re = re.compile(rf"^{re.escape(case_id)}A(\d{{3,4}})$")
    anims = sorted([p for p in out_dir.iterdir() if anim_re.match(p.name)], key=lambda p: int(anim_re.match(p.name).group(1)))
    best_anim, best_gap = select_eval_anim_frame(anims, anim_re, t_run / 48.0, t_bdc, gap_bdc, eval_gap_mm)

    vtk_txt = subprocess.run([str(exec_dir / "anim_to_vtk_win64.exe"), best_anim.name],
                             cwd=out_dir, env=env, capture_output=True, text=True, timeout=60).stdout
    all_pts = np.fromstring(re.search(r"POINTS\s+(\d+)\s+float\s*\n([\s\S]*?)\nCELLS\s+", vtk_txt).group(2), sep=" ").reshape(-1, 3)
    nids = np.fromstring(re.search(r"SCALARS\s+NODE_ID\s+\S+\s+1\s*\nLOOKUP_TABLE\s+default\s*\n([\s\S]*?)(?:\nSCALARS|\nVECTORS|\nCELL_DATA|\Z)", vtk_txt).group(1), sep=" ", dtype=np.int64)
    pids = np.fromstring(re.search(r"SCALARS\s+PART_ID\s+\S+\s+1\s*\nLOOKUP_TABLE\s+default\s*\n([\s\S]*?)(?:\nSCALARS|\nVECTORS|\nCELL_DATA|\Z)", vtk_txt).group(1), sep=" ", dtype=np.int64)
    dens = np.fromstring(re.search(r"SCALARS\s+SPHELEM_Density\s+float\s+1\s*\nLOOKUP_TABLE\s+default\s*\n([\s\S]*?)(?:\nSCALARS|\nVECTORS|\nCELL_DATA|\Z)", vtk_txt).group(1), sep=" ")

    sph_vtk = all_pts[(nids >= sph_nb) & (nids < sph_nb + n_sph)]
    cell_vols = mp_scaled / np.maximum(1e-12, dens[pids == 3])
    vol_drift_pct = 100.0 * (float(cell_vols.sum()) - vol_full) / vol_full

    region_metrics = measure_regions(sph_vtk, cell_vols, best_gap, regions, cad_volumes,
                                     float(gate_cfg.get("cavity_ref_vol_mm3", vol_full)))
    metrics = {
        "rho_init_ratio": round(rho_init_ratio, 4),
        "starter_warn343_penetrations": n_warn343,
        "vol_drift_pct": round(vol_drift_pct, 4),
        "true_billet_added_mass_pct": round(addm_pct, 4),
        "mean_force_imbalance_pct": round(imbal_pct, 2),
        "flywheel_energy_closure_err_pct": round(e_err_pct, 3),
        "billet_ke_over_ie_bdc_pct": round(100.0 * float(rows[i_bdc, ke_c]) / max(1e-6, float(rows[i_bdc, ie_c])), 3),
        "gap_min_bdc_mm": round(g_min, 3),
        "vtk_gap_mm": round(best_gap, 3),
        "force_at_eval_gap_tf": round(f_eval, 2),
        "ke_fly_rem_at_eval_gap_kj": round(ke_rem, 2),
        "lateral_thrust_flat_p95_tf": round(f_lat_p95, 2),
        "regions": region_metrics,
    }
    gate_result = evaluate_screening_gates(metrics, press, gate_cfg, config.get("critical_regions", []))
    report = {
        "case_id": case_id,
        "stage": "L1-SPH",
        "zero_oracle_verified": True,
        "wall_s": round(time.perf_counter() - t0, 2),
        "metrics": metrics,
        "gate": gate_result,
    }
    (out_dir / f"{case_id}_l1_sph_report.json").write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
    return report


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", type=Path, required=True, help="Generic L1-SPH screening JSON config")
    ap.add_argument("--out-dir", type=Path, help="Output directory for Starter/Engine artifacts")
    ap.add_argument("--starter-only", action="store_true", help="Build .rad cards and verify 0-ERROR / 0-WARNING-343 Starter only")
    ap.add_argument("--dry-run-gate", type=Path, help="Evaluate gates on an existing metrics JSON without running OpenCourant")
    args = ap.parse_args(argv)

    cfg = json.loads(args.config.read_text(encoding="utf-8-sig"))
    if args.dry_run_gate:
        metrics = json.loads(args.dry_run_gate.read_text(encoding="utf-8-sig"))
        res = evaluate_screening_gates(metrics, cfg["press"], cfg["gates"], cfg.get("critical_regions", []))
        print(json.dumps(res, indent=2, ensure_ascii=False))
        return 0 if res["verdict"] == "PASS_TO_DEFORM" else 2

    if not args.out_dir:
        raise SystemExit("--out-dir is required unless --dry-run-gate is set.")
    rep = run_screening_case(cfg, args.out_dir, starter_only=args.starter_only)
    print(json.dumps(rep, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

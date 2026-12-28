#!/usr/bin/env python3
# Apache-2.0 License
"""Numerical LP strict-jamming, rigidity-matrix rank, and Farkas self-stress tester
for linearized idealized exact-contact networks derived from periodic packings.

Implements the linearized Donev et al. (2004) / Atkinson et al. (2016) /
Klatt et al. (2026) strict-jamming test on periodic sphere/disk backbone contact
networks using scipy.optimize.linprog (HiGHS). Note: raw finite-pressure FIRE
exports carry small overlaps/gaps, so tests here certify the idealized exact-contact
linearized network; see scripts/certify_exact_packing.py for Krawczyk interval-Newton
certificates of nearby exact nonoverlapping zero-gap realizations.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from pathlib import Path

if not __debug__:
    raise RuntimeError("Optimized Python (-O / -OO) is refused")

import numpy as np
from scipy.optimize import linprog


def shortest_lattice_vec(M: np.ndarray, bound: int = 3) -> tuple[float, list[int]]:
    """Return (min_norm, n_vec) for nonzero integer combinations of columns of M."""
    d = M.shape[0]
    best = float("inf")
    best_n: list[int] = [0] * d
    for n in itertools.product(*([range(-bound, bound + 1)] * d)):
        if all(x == 0 for x in n):
            continue
        nm = float(np.linalg.norm(M @ np.array(n, dtype=np.float64)))
        if nm < best:
            best = nm
            best_n = [int(x) for x in n]
    return best, best_n


def cell_geometry(H: np.ndarray) -> dict:
    """Compute exact deformed-cell reciprocal and window bounds (Theorem 6)."""
    d = H.shape[0]
    Hi = np.linalg.inv(H)
    B = 2.0 * math.pi * Hi.T
    V = float(abs(np.linalg.det(H)))
    h_rows = 1.0 / np.linalg.norm(Hi, axis=1)
    h_min = float(np.min(h_rows))
    h_max = float(np.max(h_rows))
    lam1_L, lam1_n = shortest_lattice_vec(H, bound=3)
    kmin_H, kmin_n = shortest_lattice_vec(B, bound=3)
    k_cubic = float(2.0 * math.pi / (V ** (1.0 / d)))
    k_hmin = float(2.0 * math.pi / h_min)
    return {
        "V": V,
        "h_min": h_min,
        "h_max": h_max,
        "lambda_1_L": lam1_L,
        "lambda_1_nvec": lam1_n,
        "k_min_H": kmin_H,
        "k_min_nvec": kmin_n,
        "k_cubic_eff": k_cubic,
        "k_hmin": k_hmin,
        "R_alpha2_bound_F": 0.25 * h_min,
        "R_alpha2_disjoint": 0.25 * lam1_L,
        "R_max_mrj_jam": 0.36 * h_min,
        "R_win_inside_F": 0.50 * h_min,
    }


def build_rigidity_system(cfg: dict, x_tol: float | None = None) -> tuple[np.ndarray, np.ndarray, list[tuple[int, int]], list[int], int]:
    """Return (A, gap_vec, edges, bb_ids, n_dof) for the backbone under periodic box H."""
    d = int(cfg["d"])
    N = int(cfg["N"])
    H = np.array(cfg["H"], dtype=np.float64)
    rad = np.array(cfg["rad"], dtype=np.float64)
    s = np.array(cfg["s"], dtype=np.float64)
    is_bb = np.array(cfg["is_bb"], dtype=np.int64)
    xt = float(cfg["x_tol_export"]) if x_tol is None else float(x_tol)

    bb_ids = [i for i in range(N) if is_bb[i] == 1]
    bb_map = {gid: lid for lid, gid in enumerate(bb_ids)}
    Nb = len(bb_ids)

    edges: list[tuple[int, int]] = []
    rows_A: list[np.ndarray] = []
    gaps: list[float] = []

    # Strain variables: symmetric d x d matrix G packed as upper triangle.
    strain_pairs = [(a, b) for a in range(d) for b in range(a, d)]
    n_strain = len(strain_pairs)
    # Fix particle 0 translation to remove global rigid translation (d*(Nb-1) particle DOFs).
    n_part_dof = d * (Nb - 1)
    n_dof = n_part_dof + n_strain

    for li, gi in enumerate(bb_ids):
        for lj in range(li + 1, Nb):
            gj = bb_ids[lj]
            ds = s[gj] - s[gi]
            ds = ds - np.round(ds)
            dr = H @ ds
            r = float(np.linalg.norm(dr))
            sig = float(rad[gi] + rad[gj])
            if r <= sig * (1.0 + xt):
                u = dr / r
                row = np.zeros(n_dof, dtype=np.float64)
                if li > 0:
                    row[(li - 1) * d : li * d] = -u
                if lj > 0:
                    row[(lj - 1) * d : lj * d] = u
                # (G * dr) . u = sum_{a,b} G_{ab} dr_b u_a
                for si, (a, b) in enumerate(strain_pairs):
                    if a == b:
                        row[n_part_dof + si] = u[a] * dr[a]
                    else:
                        row[n_part_dof + si] = u[a] * dr[b] + u[b] * dr[a]
                rows_A.append(row)
                edges.append((gi, gj))
                gaps.append((r - sig) / sig)

    A = np.vstack(rows_A) if rows_A else np.zeros((0, n_dof), dtype=np.float64)
    return A, np.array(gaps, dtype=np.float64), edges, bb_ids, n_dof


def test_strict_jamming_lp(cfg: dict, n_probes: int = 8, seed: int = 1329, x_tol: float | None = None) -> dict:
    """Test strict jamming via (1) rigidity rank, (2) Farkas positive self-stress, (3) randomized body-force LPs."""
    d = int(cfg["d"])
    A, gaps, edges, bb_ids, n_dof = build_rigidity_system(cfg, x_tol=x_tol)
    Nb = len(bb_ids)
    Z_b = len(edges)
    Z_iso = d * (Nb - 1) + d * (d + 1) // 2

    # Volume non-increasing row: -tr(G) >= 0.
    strain_pairs = [(a, b) for a in range(d) for b in range(a, d)]
    n_part_dof = d * (Nb - 1)
    tr_row = np.zeros(n_dof, dtype=np.float64)
    for si, (a, b) in enumerate(strain_pairs):
        if a == b:
            tr_row[n_part_dof + si] = -1.0

    # SVD rank of rigidity matrix A (on ideal exact contact directions).
    # Subtract the d(d-1)/2 rigid-body rotations? Wait: symmetric G already excludes antisymmetric rotations!
    svals = np.linalg.svd(A, compute_uv=False) if Z_b > 0 else np.array([0.0])
    smax = float(svals[0]) if len(svals) else 0.0
    rank_tol = 1e-8 * max(smax, 1.0)
    rank_A = int(np.sum(svals > rank_tol))
    smin = float(svals[-1]) if len(svals) else 0.0
    s_null_gap = float(svals[n_dof - 1] / smax) if (len(svals) >= n_dof and smax > 0) else 0.0

    # 1. Exact Farkas self-stress dual test:
    # Exists omega >= 1, lambda >= 1 such that A^T omega + tr_row^T lambda = 0 ?
    # (Equivalently, homogeneous positive force balance with isotropic pressure lambda > 0!)
    # Solve feasibility LP: minimize sum(omega) subject to [A^T, tr_row^T] [omega; lambda] = 0, omega >= 1, lambda >= 1
    A_eq = np.column_stack([A.T, tr_row])
    c_farkas = np.ones(Z_b + 1, dtype=np.float64)
    bounds_f = [(1.0, None)] * (Z_b + 1)
    res_farkas = linprog(c_farkas, A_eq=A_eq, b_eq=np.zeros(n_dof), bounds=bounds_f, method="highs")
    farkas_feasible = bool(res_farkas.success)
    farkas_res_norm = float(np.linalg.norm(A_eq @ res_farkas.x, ord=np.inf)) if res_farkas.success else None
    farkas_min_w = float(np.min(res_farkas.x[:-1])) if (res_farkas.success and Z_b > 0) else None
    farkas_lambda = float(res_farkas.x[-1]) if res_farkas.success else None

    # 2. Idealized exact-contact LP probe (all contact inequalities A x >= 0, tr_row x >= 0, ||x||_inf <= 1).
    # For a strictly jammed packing, max f^T x MUST be 0 (to numerical precision) for EVERY f!
    rng = np.random.default_rng(seed)
    A_ub = -np.vstack([A, tr_row[None, :]])
    b_ub = np.zeros(Z_b + 1, dtype=np.float64)
    bounds_x = [(-1.0, 1.0)] * n_dof
    max_work_ideal = 0.0
    max_disp_ideal = 0.0
    probes_ok = 0
    for _ in range(n_probes):
        f = rng.normal(size=n_dof)
        f /= np.linalg.norm(f)
        res_p = linprog(-f, A_ub=A_ub, b_ub=b_ub, bounds=bounds_x, method="highs")
        if res_p.success:
            probes_ok += 1
            work = float(f @ res_p.x)
            disp = float(np.max(np.abs(res_p.x[:n_part_dof]))) if n_part_dof > 0 else 0.0
            max_work_ideal = max(max_work_ideal, work)
            max_disp_ideal = max(max_disp_ideal, disp)

    # 3. Finite-gap pop test (using actual numerical gaps from config: A x >= -max(gap, 0)*sig? Here use actual gaps).
    # Note: active overlaps have gap < 0, which gives a slightly infeasible LP unless relaxed to -max(0, gap) or -eps_tol.
    # Following Atkinson et al. (2016) / Maher et al. (2023), relax each contact by tol_gap = 1e-7 * D (positive allowance).
    gap_allow = np.maximum(gaps, 0.0) + 1e-7
    b_ub_gap = np.concatenate([gap_allow, [0.0]])
    max_disp_pop = 0.0
    for _ in range(min(4, n_probes)):
        f = rng.normal(size=n_dof)
        f /= np.linalg.norm(f)
        res_g = linprog(-f, A_ub=A_ub, b_ub=b_ub_gap, bounds=bounds_x, method="highs")
        if res_g.success:
            disp = float(np.linalg.norm(res_g.x[:n_part_dof]) / np.sqrt(max(Nb - 1, 1)))
            max_disp_pop = max(max_disp_pop, disp)

    H = np.array(cfg["H"], dtype=np.float64)
    geom = cell_geometry(H)
    return {
        "test_scope": "numerical test of linearized idealized exact-contact network (raw finite-pressure snapshot may have small overlaps/gaps)",
        "d": d,
        "N_total": int(cfg["N"]),
        "N_b": Nb,
        "Z_b": Z_b,
        "Z_iso": Z_iso,
        "delta_Z": Z_b - Z_iso,
        "n_dof": n_dof,
        "rank_A": rank_A,
        "full_rank": bool(rank_A == n_dof),
        "s_min_over_s_max": s_null_gap,
        "farkas_strict_self_stress": farkas_feasible,
        "farkas_balance_linf": farkas_res_norm,
        "farkas_min_omega": farkas_min_w,
        "farkas_lambda": farkas_lambda,
        "ideal_lp_probes_ok": probes_ok,
        "ideal_lp_max_work": max_work_ideal,
        "ideal_lp_max_disp": max_disp_ideal,
        "pop_1e7_rms_disp_over_D": max_disp_pop,
        "max_contact_gap": float(np.max(gaps)) if len(gaps) else 0.0,
        "min_contact_gap": float(np.min(gaps)) if len(gaps) else 0.0,
        "phi": float(cfg["phi"]),
        "P_actual": float(cfg["P_actual"]),
        "shear_rms": float(cfg["shear_rms"]),
        "cell_geometry": geom,
    }


def main() -> None:
    path = Path(sys.argv[1])
    cfg = json.loads(path.read_text(encoding="utf-8"))
    out = test_strict_jamming_lp(cfg)
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()

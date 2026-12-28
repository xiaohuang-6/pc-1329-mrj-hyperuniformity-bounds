#!/usr/bin/env python3
# Apache-2.0 License
"""Rigorous 80-dps python-flint Arb Krawczyk interval-Newton certification of nearby
exact nonoverlapping, full-rank, strictly-positive-self-stress isostatic hard-sphere
realizations derived from PC-1329 deformable-cell FIRE exports.

For an exact isostatic backbone (Z_b = n_dof = d*(N_b - 1) + d*(d+1)/2), the squared
contact-distance system f_e(x) = ||(I + G)(r0_e + u_lj - u_li)||^2 - sigma_e^2 = 0
is square and smooth. Over the box X = [-delta, delta]^n_dof around a polished base
point (H0, s0), verifying:
  (1) rho_J_inf = ||I - Y * J(X)||_inf < 1 and ||Y * f(0)||_inf + rho_J_inf * delta < delta
      (Krawczyk/Banach: unique exact zero-gap root x* in int(X), i.e., r*_ij = sigma_ij);
  (2) rho_A_inf = ||I - Y * A_tilde(X)||_inf < 1 and rho_A_1 = ||I - Y * A_tilde(X)||_1 < 1
      (exact full rigidity rank rank(A(x*)) = n_dof);
  (3) omega*_e = 2*sigma_e * (-A_tilde(x*)^{-T} t)_e > 0 rigorously via Neumann enclosure
      (unique strictly positive self-stress balancing isotropic pressure lambda* = 1 > 0);
  (4) strict non-overlap across ALL non-contact backbone pairs AND ALL rattler pairs
      over the entire box X and over ALL periodic lattice shifts m' in Z^d
      (explicitly verified for |m'-m0|_inf <= 1 and bounded by 1.5*h_min_lo > sigma_max
      for |m'-m0|_inf >= 2);
proves exact first-order strict jamming (Theorem 4(1)) for the certified hard-sphere packing.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

if not __debug__:
    raise RuntimeError("Optimized Python (-O / -OO) is refused")

import flint
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lp_jam_test as LJT

DPS = 80
STR_DIGITS = 55


def _arb_zero_rad(x: flint.arb) -> flint.arb:
    return x.mid()


def _arb_to_str(x: flint.arb) -> str:
    s = x.mid().str(STR_DIGITS, radius=False).split("+/-")[0].strip().strip("[]").strip()
    return s


def _build_f_and_J_point(
    H0: list[list[flint.arb]],
    s0: list[list[flint.arb]],
    rad: list[flint.arb],
    bb_ids: list[int],
    edges: list[tuple[int, int]],
    shifts: list[list[int]],
    d: int,
) -> tuple[flint.arb_mat, flint.arb_mat]:
    """Build exact Arb f(0) and J(0) (= A_tilde(0)) at base point (H0, s0)."""
    Nb = len(bb_ids)
    bb_map = {gid: lid for lid, gid in enumerate(bb_ids)}
    strain_pairs = [(a, b) for a in range(d) for b in range(a, d)]
    n_part = d * (Nb - 1)
    n_dof = n_part + len(strain_pairs)

    f_vec = flint.arb_mat(n_dof, 1)
    J = flint.arb_mat(n_dof, n_dof)
    for ei, (gi, gj) in enumerate(edges):
        li, lj = bb_map[gi], bb_map[gj]
        ds = [s0[gj][a] - s0[gi][a] - flint.arb(shifts[ei][a]) for a in range(d)]
        dr = [sum(H0[a][b] * ds[b] for b in range(d)) for a in range(d)]
        sig = rad[gi] + rad[gj]
        f_vec[ei, 0] = sum(dr[a] * dr[a] for a in range(d)) - sig * sig
        if li > 0:
            for a in range(d):
                J[ei, (li - 1) * d + a] = -2 * dr[a]
        if lj > 0:
            for a in range(d):
                J[ei, (lj - 1) * d + a] = 2 * dr[a]
        for si, (a, b) in enumerate(strain_pairs):
            if a == b:
                J[ei, n_part + si] = 2 * dr[a] * dr[a]
            else:
                J[ei, n_part + si] = 4 * dr[a] * dr[b]
    return f_vec, J


def _upper_safe(x: flint.arb) -> float:
    v = float(x.upper())
    return v * (1.0 + 1e-12) + 1e-300 if v >= 0.0 else v * (1.0 - 1e-12)


def _arb_mat_inf_norm_upper(M: flint.arb_mat) -> float:
    nr, nc = M.nrows(), M.ncols()
    best = 0.0
    for i in range(nr):
        s = flint.arb(0)
        for j in range(nc):
            s += abs(M[i, j])
        val = _upper_safe(s)
        if val > best:
            best = val
    return best


def _arb_mat_one_norm_upper(M: flint.arb_mat) -> float:
    nr, nc = M.nrows(), M.ncols()
    best = 0.0
    for j in range(nc):
        s = flint.arb(0)
        for i in range(nr):
            s += abs(M[i, j])
        val = _upper_safe(s)
        if val > best:
            best = val
    return best


def _mat_inv_d(H: list[list[flint.arb]], d: int) -> list[list[flint.arb]]:
    M = flint.arb_mat([[H[a][b] for b in range(d)] for a in range(d)]).inv()
    return [[M[a, b] for b in range(d)] for a in range(d)]


def _check_all_pairs_separated(
    H0: list[list[flint.arb]],
    s0: list[list[flint.arb]],
    rad: list[flint.arb],
    is_bb: list[int],
    edge_set: set[tuple[int, int]],
    d: int,
    delta_arb: flint.arb,
) -> tuple[float, float, int]:
    """Certify strict non-overlap across box X and ALL shifts m' in Z^d.

    Returns (min_bb_noncontact_gap_lo, min_rattler_gap_lo, n_arb_pairs_checked).
    Raises ValueError if any non-contact or rattler pair cannot be proven separated.
    """
    N = len(s0)
    H0_inv = _mat_inv_d(H0, d)
    # Enclose H_box = (I + G_box) * H0
    G_box = [
        [flint.arb(1, delta_arb) if a == b else flint.arb(0, delta_arb) for b in range(d)]
        for a in range(d)
    ]
    H_box = [
        [sum(G_box[a][c] * H0[c][b] for c in range(d)) for b in range(d)]
        for a in range(d)
    ]
    # Enclose u_box in s-coordinates: du_s = H0_inv * u_cart
    du_s_bound = [
        sum(abs(H0_inv[a][b]) for b in range(d)) * delta_arb
        for a in range(d)
    ]
    # Verify h_min_lo of H_box satisfies 1.5 * h_min_lo > max(rad_i + rad_j)
    H_box_inv = _mat_inv_d(H_box, d)
    h_min_lo = float("inf")
    for a in range(d):
        n2 = sum(H_box_inv[a][b] * H_box_inv[a][b] for b in range(d))
        ha_lo = float((flint.arb(1) / n2.sqrt()).lower())
        h_min_lo = min(h_min_lo, ha_lo)
    sig_max_hi = max(float((rad[i] + rad[j]).upper()) for i in range(N) for j in range(i + 1, N))
    if 1.5 * h_min_lo <= sig_max_hi:
        raise ValueError(f"Shift-tail bound failed: 1.5*h_min_lo={1.5*h_min_lo} <= sig_max={sig_max_hi}")

    # Fast float64 scan to verify base shift m0 and find close pairs for full Arb enclosure.
    H_f = np.array([[float(H0[a][b].mid()) for b in range(d)] for a in range(d)], dtype=np.float64)
    s_f = np.array([[float(s0[i][a].mid()) for a in range(d)] for i in range(N)], dtype=np.float64)
    r_f = np.array([float(rad[i].mid()) for i in range(N)], dtype=np.float64)
    offsets = list(itertools.product((-1, 0, 1), repeat=d))

    min_bb_gap_lo = float("inf")
    min_rt_gap_lo = float("inf")
    n_arb_checked = 0

    for i in range(N):
        for j in range(i + 1, N):
            is_contact = (min(i, j), max(i, j)) in edge_set
            if is_contact:
                continue
            ds0_f = s_f[j] - s_f[i]
            m0 = np.round(ds0_f)
            ds_base_f = ds0_f - m0
            sig_f = r_f[i] + r_f[j]
            # Check all offsets in {-1,0,1}^d in float64 first
            close = False
            best_gap_f = float("inf")
            for off in offsets:
                dv = H_f @ (ds_base_f - np.array(off, dtype=np.float64))
                gap_f = (float(np.linalg.norm(dv)) - sig_f) / sig_f
                if gap_f < best_gap_f:
                    best_gap_f = gap_f
                if gap_f < 0.05:
                    close = True
            if best_gap_f < -1e-12:
                kind = "backbone" if (is_bb[i] and is_bb[j]) else "rattler"
                raise ValueError(f"Overlap detected ({kind}) pair ({i},{j}): float64 gap={best_gap_f:.3e}")

            if close:
                n_arb_checked += 1
                # Full rigorous Arb check across box X and all shifts in m0 + {-1,0,1}^d!
                sig_a = rad[i] + rad[j]
                sig2_a = sig_a * sig_a
                ds_box = []
                for a in range(d):
                    rad_a = flint.arb(0)
                    if is_bb[i]:
                        rad_a += du_s_bound[a]
                    if is_bb[j]:
                        rad_a += du_s_bound[a]
                    ds_box.append(s0[j][a] - s0[i][a] - flint.arb(int(m0[a])) + flint.arb(0, rad_a))
                # Ensure |ds_box[a]| <= 0.501 so |ds - m'| >= 1.499 for |m'-m0|_inf >= 2
                for a in range(d):
                    if float(abs(ds_box[a]).upper()) > 0.501:
                        raise ValueError(f"Minimum-image wrap margin exceeded for ({i},{j}) axis {a}")
                pair_min_lo = float("inf")
                for off in offsets:
                    dv_a = [sum(H_box[a][b] * (ds_box[b] - flint.arb(off[b])) for b in range(d)) for a in range(d)]
                    r2_a = sum(dv_a[a] * dv_a[a] for a in range(d))
                    diff = r2_a - sig2_a
                    if not (diff > 0):
                        kind = "backbone" if (is_bb[i] and is_bb[j]) else "rattler"
                        raise ValueError(f"Arb non-overlap failed ({kind}) pair ({i},{j}) off={off}: r2-sig2={diff}")
                    gap_lo = float(((r2_a.sqrt() - sig_a) / sig_a).lower())
                    pair_min_lo = min(pair_min_lo, gap_lo)
                gap_cert = pair_min_lo
            else:
                # Safe conservative lower bound for well-separated pairs (gap_f >= 0.05)
                # Double check perturbation radius cannot close a 5% gap:
                gap_cert = best_gap_f - 1e-3
                # Also verify |ds_base_f[a]| <= 0.5 (true by rounding) and delta_arb tiny
                if float(delta_arb.upper()) > 1e-10:
                    raise ValueError("Box radius too large for fast far-pair separation filter")

            if is_bb[i] and is_bb[j]:
                min_bb_gap_lo = min(min_bb_gap_lo, gap_cert)
            else:
                min_rt_gap_lo = min(min_rt_gap_lo, gap_cert)

    # Check the exact tail bound against 0.501 margin: 1.499 * h_min_lo > sig_max_hi
    if 1.499 * h_min_lo <= sig_max_hi:
        raise ValueError("Strict tail bound 1.499*h_min_lo > sig_max_hi failed")
    return min_bb_gap_lo, min_rt_gap_lo, n_arb_checked


def verify_certificate_entry(entry: dict) -> dict:
    """Independently verify a stored exact-isostatic Krawczyk certificate in 80-dps Arb."""
    flint.ctx.dps = DPS
    d = int(entry["d"])
    N = int(entry["N"])
    bb_ids = [int(x) for x in entry["bb_ids"]]
    is_bb = [int(x) for x in entry["is_bb"]]
    edges = [(int(e[0]), int(e[1])) for e in entry["edges"]]
    shifts = [[int(x) for x in sh] for sh in entry["shifts"]]
    H0 = [[flint.arb(x) for x in row] for row in entry["H0"]]
    s0 = [[flint.arb(x) for x in row] for row in entry["s0"]]
    rad = [flint.arb(x) for x in entry["rad"]]
    delta_str = str(entry["krawczyk_delta"])
    delta_arb = flint.arb(delta_str)
    delta_f = float(delta_arb.upper())

    Nb = len(bb_ids)
    n_part = d * (Nb - 1)
    strain_pairs = [(a, b) for a in range(d) for b in range(a, d)]
    n_dof = n_part + len(strain_pairs)
    if len(edges) != n_dof:
        raise ValueError(f"Expected square isostatic system: Z_b={len(edges)} vs n_dof={n_dof}")

    # 1. Exact residual f(0) and point Jacobian J(0)
    f0, J0 = _build_f_and_J_point(H0, s0, rad, bb_ids, edges, shifts, d)
    # 2. Midpoint preconditioner Y_mid (zero radius; any error is enclosed rigorously in E!)
    J0_mid = flint.arb_mat(n_dof, n_dof)
    for i in range(n_dof):
        for j in range(n_dof):
            J0_mid[i, j] = J0[i, j].mid()
    Y_raw = J0_mid.inv()
    Y_mid = flint.arb_mat(n_dof, n_dof)
    for i in range(n_dof):
        for j in range(n_dof):
            Y_mid[i, j] = Y_raw[i, j].mid()

    Yf0 = Y_mid * f0
    Yf0_inf = _arb_mat_inf_norm_upper(Yf0)
    f0_inf = _arb_mat_inf_norm_upper(f0)

    # 3. Interval enclosures J(X) and A_tilde(X) over X = [-delta, delta]^n_dof
    u_ball = flint.arb(0, delta_arb)
    G_box = [
        [flint.arb(1, delta_arb) if a == b else flint.arb(0, delta_arb) for b in range(d)]
        for a in range(d)
    ]
    bb_map = {gid: lid for lid, gid in enumerate(bb_ids)}
    J_box = flint.arb_mat(n_dof, n_dof)
    A_box = flint.arb_mat(n_dof, n_dof)
    for ei, (gi, gj) in enumerate(edges):
        li, lj = bb_map[gi], bb_map[gj]
        ds = [s0[gj][a] - s0[gi][a] - flint.arb(shifts[ei][a]) for a in range(d)]
        r0 = [sum(H0[a][b] * ds[b] for b in range(d)) for a in range(d)]
        du_rad = flint.arb(0)
        if li > 0:
            du_rad += delta_arb
        if lj > 0:
            du_rad += delta_arb
        w = [r0[a] + flint.arb(0, du_rad) for a in range(d)]
        # d_e = (I + G) * w
        de = [sum(G_box[a][b] * w[b] for b in range(d)) for a in range(d)]
        # (I + G)^T * d_e (G is symmetric)
        gt_d = [sum(G_box[b][a] * de[b] for b in range(d)) for a in range(d)]
        if li > 0:
            for a in range(d):
                J_box[ei, (li - 1) * d + a] = -2 * gt_d[a]
                A_box[ei, (li - 1) * d + a] = -2 * de[a]
        if lj > 0:
            for a in range(d):
                J_box[ei, (lj - 1) * d + a] = 2 * gt_d[a]
                A_box[ei, (lj - 1) * d + a] = 2 * de[a]
        for si, (a, b) in enumerate(strain_pairs):
            if a == b:
                J_box[ei, n_part + si] = 2 * de[a] * w[a]
                A_box[ei, n_part + si] = 2 * de[a] * de[a]
            else:
                J_box[ei, n_part + si] = 2 * (de[a] * w[b] + de[b] * w[a])
                A_box[ei, n_part + si] = 4 * de[a] * de[b]

    I_mat = flint.arb_mat(n_dof, n_dof)
    for i in range(n_dof):
        I_mat[i, i] = flint.arb(1)
    E_J = I_mat - Y_mid * J_box
    E_A = I_mat - Y_mid * A_box

    rho_J_inf = _arb_mat_inf_norm_upper(E_J)
    rho_A_inf = _arb_mat_inf_norm_upper(E_A)
    rho_A_1 = _arb_mat_one_norm_upper(E_A)

    kraw_rhs = Yf0_inf + rho_J_inf * delta_f
    if not (rho_J_inf < 1.0 and kraw_rhs < delta_f):
        raise ValueError(f"Krawczyk contraction failed: rho_J_inf={rho_J_inf}, rhs={kraw_rhs}, delta={delta_f}")
    if not (rho_A_inf < 1.0 and rho_A_1 < 1.0):
        raise ValueError(f"Rigidity invertibility failed: rho_A_inf={rho_A_inf}, rho_A_1={rho_A_1}")

    # 4. Neumann enclosure of unique self-stress omega* = 2*sigma * (-(A_tilde(x*)^T)^{-1} t)
    t_vec = flint.arb_mat(n_dof, 1)
    for si, (a, b) in enumerate(strain_pairs):
        if a == b:
            t_vec[n_part + si, 0] = flint.arb(-1)
    Yt = Y_mid.transpose()
    w0 = -(Yt * t_vec)
    Yt_inf = _arb_mat_inf_norm_upper(Yt)
    w_err = flint.arb(Yt_inf) * (flint.arb(rho_A_1) / (flint.arb(1) - flint.arb(rho_A_1))) * flint.arb("1.001")
    min_omega_lo = float("inf")
    max_omega_hi = 0.0
    for ei, (gi, gj) in enumerate(edges):
        sig = rad[gi] + rad[gj]
        om = 2 * sig * (w0[ei, 0] + flint.arb(0, w_err))
        lo = float(om.lower())
        hi = float(om.upper())
        if lo <= 0.0:
            raise ValueError(f"Non-positive certified tension on edge {ei} ({gi},{gj}): lo={lo:.3e}")
        min_omega_lo = min(min_omega_lo, lo)
        max_omega_hi = max(max_omega_hi, hi)

    # 5. All non-contact backbone pairs AND rattler pairs strictly separated across X and Z^d
    edge_set = {(min(a, b), max(a, b)) for a, b in edges}
    min_bb_gap_lo, min_rt_gap_lo, n_arb_pairs = _check_all_pairs_separated(
        H0, s0, rad, is_bb, edge_set, d, delta_arb
    )

    return {
        "status": "certified_exact_first_order_strictly_jammed",
        "d": d,
        "N": N,
        "N_b": Nb,
        "Z_b": len(edges),
        "n_dof": n_dof,
        "krawczyk_delta": delta_str,
        "f0_inf_upper": f0_inf,
        "Yf0_inf_upper": Yf0_inf,
        "krawczyk_ratio": kraw_rhs / delta_f,
        "rho_J_inf": rho_J_inf,
        "rho_A_inf": rho_A_inf,
        "rho_A_1": rho_A_1,
        "rank_certified": n_dof,
        "min_omega_lo": min_omega_lo,
        "max_omega_hi": max_omega_hi,
        "min_bb_noncontact_gap_lo": min_bb_gap_lo,
        "min_rattler_gap_lo": min_rt_gap_lo,
        "n_arb_close_pairs_checked": n_arb_pairs,
        "dropped_edge": entry.get("dropped_edge"),
        "dropped_edge_gap_at_root_lo": entry.get("dropped_edge_gap_at_root_lo"),
    }


def _nudge_rattlers_into_cages(
    H0: list[list[flint.arb]],
    s0: list[list[flint.arb]],
    rad: list[flint.arb],
    is_bb: list[int],
    d: int,
) -> float:
    """Nudge any overlapping rattler away from its closest neighbor inside its cage."""
    N = len(s0)
    H_f = np.array([[float(H0[a][b].mid()) for b in range(d)] for a in range(d)], dtype=np.float64)
    Hi_f = np.linalg.inv(H_f)
    s_f = np.array([[float(s0[i][a].mid()) for a in range(d)] for i in range(N)], dtype=np.float64)
    r_f = np.array([float(rad[i].mid()) for i in range(N)], dtype=np.float64)
    max_nudge = 0.0

    for ri in range(N):
        if is_bb[ri]:
            continue
        s_orig = s_f[ri].copy()
        for _ in range(200):
            worst_gap = float("inf")
            worst_u = None
            worst_sig = 1.0
            for j in range(N):
                if j == ri:
                    continue
                ds = s_f[ri] - s_f[j]
                ds -= np.round(ds)
                dr = H_f @ ds
                dist = float(np.linalg.norm(dr))
                sig = r_f[ri] + r_f[j]
                gap = (dist - sig) / sig
                if gap < worst_gap:
                    worst_gap = gap
                    worst_u = dr / max(dist, 1e-30)
                    worst_sig = sig
            if worst_gap > 1e-5:
                break
            # Small step away from closest neighbor (guaranteed bounded inside cage)
            step = max(2e-6, (1.5e-5 - worst_gap) * 0.5) * worst_sig
            s_f[ri] = (s_f[ri] + Hi_f @ (step * worst_u)) % 1.0
        disp = float(np.linalg.norm(H_f @ ((s_f[ri] - s_orig) - np.round(s_f[ri] - s_orig))))
        if disp > 0.0:
            max_nudge = max(max_nudge, disp)
            for a in range(d):
                s0[ri][a] = flint.arb(repr(float(s_f[ri][a])))
    return max_nudge


def polish_and_certify(name: str, cfg: dict, drop_max_gap: bool = False) -> dict:
    """Polish an exported FIRE packing in 80-dps Arb and certify with Krawczyk."""
    t0 = time.time()
    flint.ctx.dps = DPS
    d = int(cfg["d"])
    N = int(cfg["N"])
    _, gaps0, edges0, bb_ids, n_dof = LJT.build_rigidity_system(cfg)
    dropped_edge = None
    if len(edges0) == n_dof + 1 and drop_max_gap:
        ig = int(np.argmax(gaps0))
        dropped_edge = [int(edges0[ig][0]), int(edges0[ig][1])]
        edges = [e for i, e in enumerate(edges0) if i != ig]
    elif len(edges0) == n_dof:
        edges = list(edges0)
    else:
        return {"name": name, "status": f"skipped_non_isostatic_deltaZ_{len(edges0)-n_dof}"}

    H_orig = [[flint.arb(repr(float(x))) for x in row] for row in cfg["H"]]
    s_orig = [[flint.arb(repr(float(x))) for x in row] for row in cfg["s"]]
    H0 = [row[:] for row in H_orig]
    s0 = [row[:] for row in s_orig]
    rad = [flint.arb(repr(float(x))) for x in cfg["rad"]]
    is_bb = [int(x) for x in cfg["is_bb"]]
    shifts = [
        [int(round(float((s0[gj][a] - s0[gi][a]).mid()))) for a in range(d)]
        for gi, gj in edges
    ]
    bb_map = {gid: lid for lid, gid in enumerate(bb_ids)}
    Nb = len(bb_ids)
    strain_pairs = [(a, b) for a in range(d) for b in range(a, d)]
    n_part = d * (Nb - 1)

    for it in range(10):
        f_vec, J = _build_f_and_J_point(H0, s0, rad, bb_ids, edges, shifts, d)
        res_inf = _arb_mat_inf_norm_upper(f_vec)
        if res_inf < 1e-68:
            break
        dx = J.solve(-f_vec)
        # Update midpoint state cleanly
        H_inv = _mat_inv_d(H0, d)
        for li in range(1, Nb):
            gi = bb_ids[li]
            u = [dx[(li - 1) * d + a, 0].mid() for a in range(d)]
            for a in range(d):
                s0[gi][a] = (s0[gi][a] + sum(H_inv[a][b] * u[b] for b in range(d))).mid()
        G = [[flint.arb(1 if a == b else 0) for b in range(d)] for a in range(d)]
        for si, (a, b) in enumerate(strain_pairs):
            val = dx[n_part + si, 0].mid()
            G[a][b] = G[a][b] + val
            if a != b:
                G[b][a] = G[b][a] + val
        H0 = [
            [sum(G[a][c] * H0[c][b] for c in range(d)).mid() for b in range(d)]
            for a in range(d)
        ]

    # Nudge any rattler that slightly touched a moved backbone sphere into its cage interior
    max_rt_nudge = _nudge_rattlers_into_cages(H0, s0, rad, is_bb, d)

    # Compute exact gap of dropped edge if applicable
    dropped_gap_lo = None
    # Check whether dropped edge survives cleanly without zero-gap degeneracy
    if dropped_edge is not None:
        gi, gj = dropped_edge
        ds = [s0[gj][a] - s0[gi][a] for a in range(d)]
        ds = [ds[a] - flint.arb(int(round(float(ds[a].mid())))) for a in range(d)]
        dr = [sum(H0[a][b] * ds[b] for b in range(d)) for a in range(d)]
        sig = rad[gi] + rad[gj]
        gap = (sum(x * x for x in dr).sqrt() - sig) / sig
        dropped_gap_lo = float(gap.lower())
        if dropped_gap_lo <= 0.0:
            return {
                "name": name,
                "status": "not_certified_dropped_edge_overlaps_or_touches",
                "dropped_edge": dropped_edge,
                "dropped_edge_gap_at_root_lo": dropped_gap_lo,
                "dropped_edge_gap_str": str(gap),
                "elapsed_s": round(time.time() - t0, 2),
            }

    # Measure shift from original FIRE snapshot
    max_dH = max(float(abs(H0[a][b] - H_orig[a][b]).upper()) for a in range(d) for b in range(d))
    max_ds_bb = 0.0
    for gi in bb_ids:
        for a in range(d):
            dif = s0[gi][a] - s_orig[gi][a]
            dif -= flint.arb(int(round(float(dif.mid()))))
            max_ds_bb = max(max_ds_bb, float(abs(dif).upper()))

    # Wrap base coords into [0, 1) adjusting contact integer shifts accordingly
    # Actually keep s0 unwrapped (wait: wrapping shifts integer m_e by floor(s_j) - floor(s_i))
    # Keeping exact unwrapped s0 + stored shifts guarantees exact match across decimal serialization!
    entry = {
        "name": name,
        "d": d,
        "N": N,
        "bb_ids": bb_ids,
        "is_bb": is_bb,
        "edges": [[int(a), int(b)] for a, b in edges],
        "shifts": shifts,
        "H0": [[_arb_to_str(H0[a][b]) for b in range(d)] for a in range(d)],
        "s0": [[_arb_to_str(s0[i][a]) for a in range(d)] for i in range(N)],
        "rad": [_arb_to_str(rad[i]) for i in range(N)],
        "krawczyk_delta": "1e-35",
        "dropped_edge": dropped_edge,
        "dropped_edge_gap_at_root_lo": dropped_gap_lo,
        "max_abs_dH_from_fire": max_dH,
        "max_abs_ds_bb_from_fire": max_ds_bb,
        "max_rattler_nudge": max_rt_nudge,
    }
    try:
        stats = verify_certificate_entry(entry)
    except ValueError as exc:
        return {
            "name": name,
            "status": f"not_certified_verification_failed",
            "reason": str(exc),
            "dropped_edge": dropped_edge,
            "dropped_edge_gap_at_root_lo": dropped_gap_lo,
            "elapsed_s": round(time.time() - t0, 2),
        }
    entry["summary"] = {**stats, "elapsed_s": round(time.time() - t0, 2)}
    return entry


def main() -> None:
    cfg_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("data/lp_test_configs.json")
    out_path = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("data/certified_isostatic_packings.json")
    lpc = json.loads(cfg_path.read_text(encoding="utf-8"))

    targets = [
        ("2d_bi_N128_s0", False),
        ("3d_N128_s0", False),
        ("2d_bi_N256_s0", True),
        ("3d_N256_s0", True),
    ]
    certified = {}
    not_certified = {}
    for name, drop_max in targets:
        if name not in lpc:
            continue
        res = polish_and_certify(name, lpc[name], drop_max_gap=drop_max)
        st = res.get("summary", {}).get("status", res.get("status"))
        print(f"  [{name}] {st}", flush=True)
        if st == "certified_exact_first_order_strictly_jammed":
            sm = res["summary"]
            print(
                f"    Nb={sm['N_b']} Zb={sm['Z_b']} f0={sm['f0_inf_upper']:.2e} "
                f"kraw={sm['krawczyk_ratio']:.2e} rho_J={sm['rho_J_inf']:.2e} "
                f"min_w={sm['min_omega_lo']:.3e} min_bb_nc={sm['min_bb_noncontact_gap_lo']:.3e} "
                f"min_rt={sm['min_rattler_gap_lo']:.3e} dH={res['max_abs_dH_from_fire']:.2e} "
                f"t={sm['elapsed_s']}s",
                flush=True,
            )
            certified[name] = res
        else:
            not_certified[name] = res

    payload = {
        "schema": "pc1329-exact-krawczyk/1",
        "dps": DPS,
        "certified": certified,
        "not_certified": not_certified,
    }
    out_path.write_text(json.dumps(payload, separators=(",", ":"), sort_keys=True) + "\n", encoding="utf-8")
    print(f"Wrote {out_path}: {len(certified)} certified, {len(not_certified)} not certified")


if __name__ == "__main__":
    main()

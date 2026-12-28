#!/usr/bin/env python3
# Apache-2.0 License
"""Orchestrate deterministic multi-size 2D/3D MRJ ensemble + LP certificates for PC-1329."""
from __future__ import annotations

import concurrent.futures
import json
import math
import subprocess
import sys
from pathlib import Path

if not __debug__:
    raise RuntimeError("Optimized Python (-O / -OO) is refused")

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lp_jam_test as LJT


def run_one(args: tuple[str, list[str], str | None]) -> dict:
    binary, cli_args, export_path = args
    cmd = [binary] + cli_args
    if export_path is not None:
        cmd += ["--export-cfg", export_path]
    proc = subprocess.run(cmd, check=True, capture_output=True, text=True)
    return json.loads(proc.stdout)


def fit_loglog_alpha(ks: np.ndarray, ys: np.ndarray, k_lo: float, k_hi: float) -> dict:
    mask = (ks >= k_lo) & (ks <= k_hi) & (ys > 0)
    if int(np.sum(mask)) < 3:
        return {"n_pts": int(np.sum(mask)), "alpha": None, "pref": None, "r2": None}
    lx = np.log(ks[mask])
    ly = np.log(ys[mask])
    slope, intercept = np.polyfit(lx, ly, 1)
    pred = slope * lx + intercept
    ss_res = float(np.sum((ly - pred) ** 2))
    ss_tot = float(np.sum((ly - np.mean(ly)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return {
        "n_pts": int(np.sum(mask)),
        "k_lo": float(k_lo),
        "k_hi": float(k_hi),
        "alpha": float(slope),
        "pref": float(math.exp(intercept)),
        "r2": float(r2),
    }


def compute_spreadability_curve(ks_scaled: np.ndarray, chiV: np.ndarray, D_mean: float, phi: float, d: int) -> dict:
    """Compute excess spreadability S(inf)-S(t) from discrete isotropic chi_V(k) bins (PDF Eq. (15))."""
    omega_d = math.pi ** (d / 2.0) / math.gamma(1.0 + d / 2.0)
    # Convert scaled wavenumber kD/(2pi) -> k
    k = ks_scaled * (2.0 * math.pi / D_mean)
    order = np.argsort(k)
    k = k[order]
    c = chiV[order]
    pref = d * omega_d / ((2.0 * math.pi) ** d * phi)
    # Dimensionless diffusion times Dt / D_mean^2 spanning short to long time
    t_vals = np.logspace(-2.0, 0.8, 16)
    ex = []
    for t in t_vals:
        integrand = (k ** (d - 1)) * c * np.exp(-(k**2) * t * D_mean**2)
        val = float(np.trapezoid(integrand, k)) * pref
        ex.append(max(val, 1e-300))
    return {"t_over_D2": [float(x) for x in t_vals], "excess": ex}


def aggregate_group(runs: list[dict], d: int, k_fit_lo: float, k_fit_hi: float) -> dict:
    """Aggregate identical-(d, N, bidisperse, phi_frac) independent runs cleanly."""
    # Common log-spaced k_scaled grid from individual bin centers (average weighted by counts).
    all_k = np.concatenate([np.array([r[0] for r in x["spectra"]]) for x in runs])
    k_min, k_max = float(np.min(all_k)), float(np.max(all_k))
    edges = np.geomspace(k_min * 0.999, k_max * 1.001, 21)
    agg_bins = []
    for i in range(len(edges) - 1):
        lo, hi = edges[i], edges[i + 1]
        vals = []
        for x in runs:
            for row in x["spectra"]:
                if lo <= row[0] < hi:
                    vals.append(row)
        if not vals:
            continue
        arr = np.array(vals, dtype=np.float64)
        w = arr[:, 6]
        wsum = float(np.sum(w))
        k_m = float(np.sum(arr[:, 0] * w) / wsum)
        Stot = float(np.sum(arr[:, 1] * w) / wsum)
        SBB = float(np.sum(arr[:, 2] * w) / wsum)
        SRR = float(np.sum(arr[:, 3] * w) / wsum)
        SBR = float(np.sum(arr[:, 4] * w) / wsum)
        chiV = float(np.sum(arr[:, 5] * w) / wsum)
        denom = math.sqrt(max(SBB * SRR, 0.0))
        rBR = (SBR / denom) if denom > 1e-12 else 0.0
        agg_bins.append([k_m, Stot, SBB, SRR, SBR, chiV, rBR, int(wsum)])

    agg_arr = np.array(agg_bins, dtype=np.float64)
    ks = agg_arr[:, 0]
    Stots = agg_arr[:, 1]
    chiVs = agg_arr[:, 5]

    # Average real-space window variance curves (same R grid for identical d, N, ~phi).
    n_wr = min(len(x["win_var"]) for x in runs)
    win_agg = []
    for ri in range(n_wr):
        rows = np.array([x["win_var"][ri] for x in runs], dtype=np.float64)
        R_D, mean_t, var_t, var_b, var_r, cov_br = np.mean(rows, axis=0)
        denom = math.sqrt(max(var_b * var_r, 0.0))
        r_br = float(cov_br / denom) if denom > 1e-12 else 0.0
        win_agg.append([float(R_D), float(mean_t), float(var_t), float(var_b), float(var_r), float(cov_br), r_br])

    # Average N_b(x)/N curve
    n_nb = len(runs[0]["nb_curve"])
    nb_agg = []
    for i in range(n_nb):
        xt = runs[0]["nb_curve"][i][0]
        frac = float(np.mean([x["nb_curve"][i][1] for x in runs]))
        nb_agg.append([float(xt), frac])

    # Average g2(r)
    n_g = min(len(x["g2"]) for x in runs)
    g2_agg = []
    for i in range(n_g):
        g2_agg.append([
            float(np.mean([x["g2"][i][0] for x in runs])),
            float(np.mean([x["g2"][i][1] for x in runs])),
        ])

    mean_phi = float(np.mean([x["phi"] for x in runs]))
    mean_D = float(np.mean([x["D_mean"] for x in runs]))
    S_peak = float(np.max(Stots)) if len(Stots) else 1.0
    S_low = float(Stots[0]) if len(Stots) else 0.0
    chi_low = float(chiVs[0]) if len(chiVs) else 0.0
    chi_peak = float(np.max(chiVs)) if len(chiVs) else 1.0

    fit_S = fit_loglog_alpha(ks, Stots, k_fit_lo, k_fit_hi)
    fit_chi = fit_loglog_alpha(ks, chiVs, k_fit_lo, k_fit_hi)
    spread = compute_spreadability_curve(ks, chiVs, mean_D, mean_phi, d)

    # Check Theorem 3 variance triangle inequality across all runs and radii
    max_tri_violation = 0.0
    max_decomp_err = max(float(x["max_decomp_err"]) for x in runs)
    min_psd_det = min(float(x["min_psd_det"]) for x in runs)
    for x in runs:
        for row in x["win_var"]:
            vt, vb, vr = max(row[2], 0.0), max(row[3], 0.0), max(row[4], 0.0)
            st, sb, sr = math.sqrt(vt), math.sqrt(vb), math.sqrt(vr)
            v_lo = max(0.0, abs(sb - sr) - st)
            v_hi = max(0.0, st - (sb + sr))
            max_tri_violation = max(max_tri_violation, v_lo, v_hi)

    # Per-seed records and exact k_min(H) sampling / non-deficient subset stats (Rev-1 Point 3).
    per_config = []
    for x in runs:
        sw = x.get("xtol_k0_sweep", [])
        # Extract x_tol = 1e-5 entry (reference partition)
        ref_row = None
        for er in sw:
            if abs(float(er[0]) - float(x["x_tol_ref"])) <= 1e-12:
                ref_row = er
                break
        if ref_row is None and sw:
            ref_row = sw[len(sw) // 2]
        s_t0, s_b0, s_r0, s_br0, r_br0 = (
            (float(ref_row[5]), float(ref_row[6]), float(ref_row[7]), float(ref_row[8]), float(ref_row[9]))
            if ref_row is not None
            else (0.0, 0.0, 0.0, 0.0, 0.0)
        )
        per_config.append({
            "seed": int(x["seed"]),
            "N_b": int(x["N_b"]),
            "N_r": int(x["N_r"]),
            "phi": float(x["phi"]),
            "phi_R": float(x["phi_R"]),
            "Z_b": int(x["Z_b"]),
            "Z_iso": int(x["Z_iso"]),
            "delta_Z": int(x["delta_Z"]),
            "max_force_rel": float(x["max_force_rel"]),
            "shear_over_P": float(x["shear_over_P"]),
            "max_overlap": float(x["max_overlap"]),
            "h_min": float(x["h_min"]),
            "lambda_1_L": float(x["lambda_1_L"]),
            "k_min_H": float(x["k_min_H"]),
            "k_cubic_eff": float(x["k_cubic_eff"]),
            "R_alpha2_bound_F": float(x["R_alpha2_bound_F"]),
            "R_alpha2_disjoint": float(x["R_alpha2_disjoint"]),
            "R_max_used": float(x["R_max_used"]),
            "R_win_inside_F": float(x["R_win_inside_F"]),
            "S_tot_k0": s_t0,
            "S_BB_k0": s_b0,
            "S_RR_k0": s_r0,
            "S_BR_k0": s_br0,
            "r_BR_k0": r_br0,
            "xtol_k0_sweep": sw,
        })

    def summarize_rbr(cfgs: list[dict]) -> dict:
        if not cfgs:
            return {"n": 0, "r_BR_k0_mean": None, "r_BR_k0_std": None, "r_BR_k0_sem": None, "r_BR_k0_min": None, "r_BR_k0_max": None, "r_BR_k0_ratio_of_avg": None}
        rs = [c["r_BR_k0"] for c in cfgs]
        n = len(rs)
        mean_r = float(np.mean(rs))
        std_r = float(np.std(rs, ddof=1)) if n > 1 else 0.0
        sem_r = float(std_r / math.sqrt(n)) if n > 0 else 0.0
        sbb_m = float(np.mean([c["S_BB_k0"] for c in cfgs]))
        srr_m = float(np.mean([c["S_RR_k0"] for c in cfgs]))
        sbr_m = float(np.mean([c["S_BR_k0"] for c in cfgs]))
        denom = math.sqrt(max(sbb_m * srr_m, 0.0))
        roa = float(sbr_m / denom) if denom > 1e-12 else 0.0
        return {
            "n": n,
            "S_tot_k0_mean": float(np.mean([c["S_tot_k0"] for c in cfgs])),
            "S_BB_k0_mean": sbb_m,
            "S_RR_k0_mean": srr_m,
            "r_BR_k0_mean": mean_r,
            "r_BR_k0_std": std_r,
            "r_BR_k0_sem": sem_r,
            "r_BR_k0_min": float(min(rs)),
            "r_BR_k0_max": float(max(rs)),
            "r_BR_k0_ratio_of_avg": roa,
        }

    sampling_all = summarize_rbr(per_config)
    nondef_cfgs = [c for c in per_config if c["delta_Z"] >= 0]
    excl_seeds = [c["seed"] for c in per_config if c["delta_Z"] < 0]
    non_deficient_subset = {
        "n_nondef": len(nondef_cfgs),
        "n_total": len(per_config),
        "excluded_deficient_seeds": excl_seeds,
        "delta_Z_nondef": [c["delta_Z"] for c in nondef_cfgs],
        "phi_mean_nondef": float(np.mean([c["phi"] for c in nondef_cfgs])) if nondef_cfgs else None,
        "phi_R_mean_nondef": float(np.mean([c["phi_R"] for c in nondef_cfgs])) if nondef_cfgs else None,
        "max_force_rel_max_nondef": float(max(c["max_force_rel"] for c in nondef_cfgs)) if nondef_cfgs else None,
        "note": "Excludes hypostatic seeds (delta_Z < 0). Non-deficiency is necessary but NOT sufficient for strict jamming; only exported N=128,256 s=0 networks were LP-tested (and N=128 + 3d_N256 Krawczyk-certified).",
        **summarize_rbr(nondef_cfgs),
    }

    # Aggregate x_tol sensitivity summary across all seeds in group
    xtol_summary = []
    if per_config and per_config[0]["xtol_k0_sweep"]:
        n_xt = len(per_config[0]["xtol_k0_sweep"])
        for xi in range(n_xt):
            rows_x = np.array([c["xtol_k0_sweep"][xi] for c in per_config], dtype=np.float64)
            xt_val = float(rows_x[0, 0])
            sbb_m = float(np.mean(rows_x[:, 6]))
            srr_m = float(np.mean(rows_x[:, 7]))
            sbr_m = float(np.mean(rows_x[:, 8]))
            denom = math.sqrt(max(sbb_m * srr_m, 0.0))
            r_roa = float(sbr_m / denom) if denom > 1e-12 else 0.0
            xtol_summary.append({
                "x_tol": xt_val,
                "phi_R_mean": float(np.mean((rows_x[:, 2]) / int(runs[0]["N"]))),
                "delta_Z_min": int(np.min(rows_x[:, 4])),
                "delta_Z_max": int(np.max(rows_x[:, 4])),
                "S_tot_k0_mean": float(np.mean(rows_x[:, 5])),
                "S_BB_k0_mean": sbb_m,
                "S_RR_k0_mean": srr_m,
                "r_BR_k0_single_mean": float(np.mean(rows_x[:, 9])),
                "r_BR_k0_single_min": float(np.min(rows_x[:, 9])),
                "r_BR_k0_single_max": float(np.max(rows_x[:, 9])),
                "r_BR_k0_ratio_of_avg": r_roa,
            })

    return {
        "n_configs": len(runs),
        "d": d,
        "N": int(runs[0]["N"]),
        "bidisperse": bool(runs[0]["bidisperse"]),
        "phi_frac": float(runs[0]["phi_frac"]),
        "seeds": [int(x["seed"]) for x in runs],
        "phi_mean": mean_phi,
        "phi_std": float(np.std([x["phi"] for x in runs])),
        "phi_R_mean": float(np.mean([x["phi_R"] for x in runs])),
        "phi_R_std": float(np.std([x["phi_R"] for x in runs])),
        "Z_b_mean": float(np.mean([x["Z_b"] for x in runs])),
        "Z_iso_mean": float(np.mean([x["Z_iso"] for x in runs])),
        "delta_Z_mean": float(np.mean([x["delta_Z"] for x in runs])),
        "delta_Z_per_config": [int(x["delta_Z"]) for x in runs],
        "z_b_mean": float(np.mean([x["z_b_mean"] for x in runs])),
        "max_force_rel_max": float(max(x["max_force_rel"] for x in runs)),
        "shear_over_P_max": float(max(x["shear_over_P"] for x in runs)),
        "max_overlap_max": float(max(x["max_overlap"] for x in runs)),
        "order_metric_mean": float(np.mean([x["order_metric"] for x in runs])),
        "max_decomp_err": max_decomp_err,
        "min_psd_det": min_psd_det,
        "max_var_tri_violation": max_tri_violation,
        "S_low": S_low,
        "S_peak": S_peak,
        "H_metric_S": float(S_low / max(S_peak, 1e-30)),
        "chi_low": chi_low,
        "chi_peak": chi_peak,
        "H_metric_chi": float(chi_low / max(chi_peak, 1e-30)),
        "alpha_fit_S": fit_S,
        "alpha_fit_chi": fit_chi,
        "spreadability": spread,
        "sampling_stats_all": sampling_all,
        "non_deficient_subset": non_deficient_subset,
        "xtol_sensitivity_summary": xtol_summary,
        "per_config": per_config,
        "nb_curve": nb_agg,
        "spectra": agg_bins,
        "win_var": win_agg,
        "g2": g2_agg,
    }


def main() -> None:
    binary = sys.argv[1]
    data_dir = Path(sys.argv[2])
    n_workers = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    data_dir.mkdir(parents=True, exist_ok=True)
    lp_dir = data_dir / "_tmp_lp"
    lp_dir.mkdir(parents=True, exist_ok=True)

    # Plan:
    # 1. 3D monodisperse MRJ across N = 128, 256, 512, 1024 (with deterministic seeds).
    # 2. 2D bidisperse (50:50, 1.4:1) jammed disks across N = 128, 256, 512, 1024.
    # 3. 2D monodisperse crystallization control at N = 256.
    # 4. 3D N = 256 distance-to-jamming scan (phi/phi_J = 0.90, 0.95, 0.98, 0.995, 1.00).
    # 5. Representative 1D exact analytical benchmark (N = 1024).
    specs: list[tuple[str, int, int, int, float, int, int, int, str | None]] = []
    # (group, d, N, bidisperse, phi_frac, seed, n_win, mc_sweeps, export_name)
    for N, ncfg in [(128, 6), (256, 6), (512, 4), (1024, 4)]:
        for s in range(ncfg):
            exp = f"3d_N{N}_s{s}" if (N in (128, 256) and s == 0) else None
            ms = 36000 if N >= 1024 else (30000 if N >= 512 else (22000 if N >= 256 else 14000))
            specs.append((f"3d_mono_N{N}", 3, N, 0, 1.0, 1000 + N * 10 + s, 12000 if N <= 512 else 8000, 0, ms, exp))

    for N, ncfg in [(128, 6), (256, 6), (512, 4), (1024, 4), (2048, 2)]:
        for s in range(ncfg):
            exp = f"2d_bi_N{N}_s{s}" if (N in (128, 256) and s == 0) else None
            ms = 32000 if N >= 1024 else (22000 if N >= 256 else 14000)
            specs.append((f"2d_bi_N{N}", 2, N, 1, 1.0, 2000 + N * 10 + s, 12000 if N <= 512 else 8000, 0, ms, exp))

    for s in range(4):
        specs.append(("2d_mono_N256", 2, 256, 0, 1.0, 3256 + s, 10000, 0, 18000, None))

    # Hard-sphere equilibrium fluid controls (phi = 0.25, 0.40, 0.494 freezing) matching Theorem 1(4) CS/PY!
    for fphi in [0.25, 0.40, 0.494]:
        for s in range(4):
            specs.append((f"3d_fluid_phi{fphi:.3f}", 3, 256, 0, -fphi, 5000 + int(fphi * 1000) + s, 10000, 1500, 1000, None))

    # Build jobs
    jobs = []
    meta = []
    for grp, d, N, bi, pf, seed, n_win, mc_sw, ms, exp in specs:
        if pf < 0:
            cli = [
                "--d", str(d), "--N", str(N), "--bidisperse", str(bi),
                "--seed", str(seed), "--fluid-phi", f"{-pf:.6f}",
                "--mc-sweeps", str(mc_sw), "--n-win", str(n_win),
            ]
        else:
            cli = [
                "--d", str(d), "--N", str(N), "--bidisperse", str(bi),
                "--seed", str(seed), "--p-final", "1e-8",
                "--phi-frac", str(pf), "--mc-sweeps", str(mc_sw),
                "--n-win", str(n_win), "--max-steps", str(ms),
            ]
        exp_path = str(lp_dir / f"{exp}.json") if exp else None
        jobs.append((binary, cli, exp_path))
        meta.append((grp, d, N, bi, pf, seed, exp))

    print(f"Dispatching {len(jobs)} deterministic C++17 packing runs across {n_workers} workers...", flush=True)
    results = [None] * len(jobs)
    with concurrent.futures.ThreadPoolExecutor(max_workers=n_workers) as ex:
        futs = {ex.submit(run_one, job): idx for idx, job in enumerate(jobs)}
        for fut in concurrent.futures.as_completed(futs):
            idx = futs[fut]
            results[idx] = fut.result()

    # Group and aggregate in deterministic sorted order
    grouped: dict[str, list[dict]] = {}
    grp_d: dict[str, int] = {}
    for (grp, d, *_), res in zip(meta, results):
        grouped.setdefault(grp, []).append(res)
        grp_d[grp] = d

    groups_out = {}
    for grp in sorted(grouped):
        d = grp_d[grp]
        k_lo, k_hi = (0.12, 0.70) if d == 2 else (0.15, 0.75)
        groups_out[grp] = aggregate_group(grouped[grp], d, k_lo, k_hi)
        g = groups_out[grp]
        print(
            f"  {grp:18s} n={g['n_configs']} phi={g['phi_mean']:.5f} phi_R={g['phi_R_mean']:.4f} "
            f"dZ={g['delta_Z_mean']:+.2f} frel={g['max_force_rel_max']:.1e} sh/P={g['shear_over_P_max']:.1e} "
            f"ord={g['order_metric_mean']:.4f} S_low={g['S_low']:.5f} H_S={g['H_metric_S']:.4f} "
            f"alpha_S={g['alpha_fit_S']['alpha']}",
            flush=True,
        )

    # 1D exact analytical benchmark averaged over 20 independent realizations (Theorem 5)
    b1d_acc: dict[str, list[np.ndarray]] = {}
    ks_ref = None
    M_last = {}
    for sd in range(42, 62):
        b1d = json.loads(subprocess.run(
            [binary, "--benchmark-1d", "--N", "1024", "--seed", str(sd)],
            check=True, capture_output=True, text=True,
        ).stdout)
        for name, c in b1d["cases"].items():
            arr = np.array(c["S"], dtype=np.float64)
            ks_ref = arr[:, 0]
            b1d_acc.setdefault(name, []).append(arr[:, 1])
            M_last[name] = int(c["M"])
    b1d_summary = {}
    for name, s_list in sorted(b1d_acc.items()):
        ks = ks_ref
        sk = np.mean(np.vstack(s_list), axis=0)
        if name == "gaussian_perturbed_a2":
            theo = 1.0 - np.exp(-(0.12**2) * ks**2)
        elif name == "cauchy_perturbed_a1":
            theo = 1.0 - np.exp(-2.0 * 0.08 * np.abs(ks))
        else:
            theo = np.full_like(ks, 0.25)
        b1d_summary[name] = {
            "n_realizations": len(s_list),
            "M_last": M_last[name],
            "k_first": float(ks[0]),
            "S_first": float(sk[0]),
            "S_theo_first": float(theo[0]),
            "mean_S_low10": float(np.mean(sk[:10])),
            "mean_theo_low10": float(np.mean(theo[:10])),
            "alpha_fit_low20": fit_loglog_alpha(ks, sk, float(ks[0]), float(ks[19])),
        }

    # Rigorous LP strict-jamming & Farkas dual certificates on exported configs
    lp_configs = {}
    lp_results = {}
    for exp_file in sorted(lp_dir.glob("*.json")):
        key = exp_file.stem
        cfg = json.loads(exp_file.read_text(encoding="utf-8"))
        lp_configs[key] = cfg
        lp_results[key] = LJT.test_strict_jamming_lp(cfg, n_probes=8, seed=1329)
        lr = lp_results[key]
        print(
            f"  LP {key:14s}: Nb={lr['N_b']} Zb={lr['Z_b']} Ziso={lr['Z_iso']} dZ={lr['delta_Z']} "
            f"rank={lr['rank_A']}/{lr['n_dof']} full={lr['full_rank']} farkas={lr['farkas_strict_self_stress']} "
            f"max_work={lr['ideal_lp_max_work']:.2e} pop_rms={lr['pop_1e7_rms_disp_over_D']:.2e}",
            flush=True,
        )

    # Save compact exported LP configs (committed so verify.py live-reruns HiGHS LP tests!)
    (data_dir / "lp_test_configs.json").write_text(
        json.dumps(lp_configs, separators=(",", ":"), sort_keys=True) + "\n", encoding="utf-8"
    )
    # Remove temp dir
    for p in lp_dir.glob("*"):
        p.unlink()
    lp_dir.rmdir()

    # Exact canonical replay subset (2 representative runs that verify.py live-recompiles & checks byte-identically!)
    replay_specs = [
        {"name": "3d_mono_N128_seed2280", "args": ["--d", "3", "--N", "128", "--bidisperse", "0", "--seed", "2280", "--p-final", "1e-8", "--phi-frac", "1.0", "--mc-sweeps", "0", "--n-win", "12000", "--max-steps", "14000"]},
        {"name": "2d_bi_N128_seed3280", "args": ["--d", "2", "--N", "128", "--bidisperse", "1", "--seed", "3280", "--p-final", "1e-8", "--phi-frac", "1.0", "--mc-sweeps", "0", "--n-win", "12000", "--max-steps", "14000"]},
    ]
    # Note: seed 2280 = 1000 + 128*10, seed 3280 = 2000 + 128*10 (exact match to ensemble s=0!)
    replay_hashes = {}
    import hashlib
    for rs in replay_specs:
        proc = subprocess.run([binary] + rs["args"], check=True, capture_output=True)
        replay_hashes[rs["name"]] = {
            "args": rs["args"],
            "bytes": len(proc.stdout),
            "sha256": hashlib.sha256(proc.stdout).hexdigest(),
        }

    out = {
        "schema": "pc1329-ensemble/1",
        "groups": groups_out,
        "benchmark_1d": b1d_summary,
        "lp_strict_jamming": lp_results,
        "cpp_replay_hashes": replay_hashes,
    }
    (data_dir / "ensemble_results.json").write_text(
        json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(f"Wrote {data_dir / 'ensemble_results.json'} and {data_dir / 'lp_test_configs.json'}")


if __name__ == "__main__":
    main()

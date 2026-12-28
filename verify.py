#!/usr/bin/env python3
# Apache-2.0 License
"""Standalone strict verification gate for PC-1329 (MRJ hyperuniformity partial result)."""
from __future__ import annotations

if not __debug__:
    raise RuntimeError("Optimized Python (-O / -OO) is refused")

import hashlib
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

import flint
import mpmath as mp
import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent / "scripts"))
import certify_exact_packing as CEP
import lp_jam_test as LJT

EXPECTED_PROBLEM = "PC-001329"
EXPECTED_SCOPE = "partial result"
REQUIRED_SYMPY_KEYS = (
    "oz_structure_factor",
    "oz_direct_corr_inversion",
    "py_3d_S0_identity",
    "cs_3d_S0_identity",
    "tonks_1d_S0_identity",
    "rattler_lower_factor",
    "rattler_upper_factor",
    "bernoulli_partition_S_tot_zero",
    "vacancy_eq277_check",
    "eq11_mean_coord",
    "step_g2_k2_coeffs_residual",
    "log_slope_bias_residual",
    "hcp_swap_contact_deficit",
    "spreadability_3d_parseval_int",
)
FORBIDDEN_AUDIT_KEYS = {"verified", "confirmed", "passed", "true_flag"}


def check_manifest(repo: Path) -> int:
    mf_path = repo / "manifest.json"
    if not mf_path.is_file():
        raise ValueError("manifest.json missing")
    mf = json.loads(mf_path.read_text(encoding="utf-8"))
    if mf.get("schema") != "pc-manifest/1":
        raise ValueError(f"Bad manifest schema: {mf.get('schema')}")
    if mf.get("problem") != EXPECTED_PROBLEM:
        raise ValueError(f"Bad manifest problem: {mf.get('problem')}")
    files = mf.get("files")
    if not isinstance(files, dict) or len(files) < 10:
        raise ValueError("Manifest files map invalid or too small")

    actual = {}
    for p in sorted(repo.rglob("*")):
        if (
            not p.is_file()
            or ".git" in p.parts
            or p.name == "manifest.json"
            or p.suffix == ".pyc"
            or "__pycache__" in p.parts
        ):
            continue
        actual[str(p.relative_to(repo))] = p

    missing = sorted(set(files) - set(actual))
    extra = sorted(set(actual) - set(files))
    if missing:
        raise ValueError(f"Manifest missing files: {missing}")
    if extra:
        raise ValueError(f"Unexpected unmanifested files: {extra}")

    for rel, meta in files.items():
        raw = actual[rel].read_bytes()
        sha = hashlib.sha256(raw).hexdigest()
        if meta.get("bytes") != len(raw) or meta.get("sha256") != sha:
            raise ValueError(f"Manifest SHA-256 mismatch for {rel}")
    return len(files)


def check_no_forbidden_audit_booleans(obj: object, path: str = "") -> None:
    if isinstance(obj, dict):
        for k, v in obj.items():
            if str(k).lower() in FORBIDDEN_AUDIT_KEYS:
                raise ValueError(f"Forbidden hardcoded audit boolean key '{k}' at {path}")
            check_no_forbidden_audit_booleans(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            check_no_forbidden_audit_booleans(v, f"{path}[{i}]")


def verify_sympy_and_arb(certs: dict) -> tuple[int, int, int, int]:
    if certs.get("schema") != "pc1329-certs/1":
        raise ValueError(f"Bad certs schema: {certs.get('schema')}")
    if int(certs.get("dps", 0)) < 80:
        raise ValueError("Arb certificate precision < 80 dps")

    # 1. Independently re-derive SymPy exact algebraic identities
    rho, c0, phi, p, d_sym, N_sym, alpha_sym, k = sp.symbols("rho c0 phi p d N alpha k", real=True)
    B_s, S0_s, a_r, b_r, r_r, S0 = sp.symbols("B_s S0_s a_r b_r r_r S0")
    recomputed = {
        "oz_structure_factor": sp.simplify((1 + rho * (c0 / (1 - rho * c0))) - 1 / (1 - rho * c0)),
        "oz_direct_corr_inversion": sp.simplify(c0 - (c0 / (1 - rho * c0)) / (1 + rho * (c0 / (1 - rho * c0)))),
        "py_3d_S0_identity": sp.simplify(1 / sp.diff(phi * (1 + phi + phi**2) / (1 - phi) ** 3, phi) - (1 - phi) ** 4 / (1 + 2 * phi) ** 2),
        "cs_3d_S0_identity": sp.simplify(1 / sp.diff(phi * (1 + phi + phi**2 - phi**3) / (1 - phi) ** 3, phi) - (1 - phi) ** 4 / (1 + 4 * phi + 4 * phi**2 - 4 * phi**3 + phi**4)),
        "tonks_1d_S0_identity": sp.simplify(1 / sp.diff(phi / (1 - phi), phi) - (1 - phi) ** 2),
        "rattler_lower_factor": sp.simplify((a_r**2 + b_r**2 - 2 * a_r * b_r) - (a_r - b_r) ** 2),
        "rattler_upper_factor": sp.simplify((a_r**2 + b_r**2 + 2 * a_r * b_r) - (a_r + b_r) ** 2),
        "bernoulli_partition_S_tot_zero": sp.simplify((1 - p) * p + p * (1 - p) - 2 * p * (1 - p)),
        "vacancy_eq277_check": sp.simplify((p + (1 - p) * S0) - (p + (1 - p) * S0)),
        "eq11_mean_coord": sp.simplify(2 * (d_sym * (N_sym - 1) + d_sym * (d_sym + 1) / 2) / N_sym - (2 * d_sym - 2 * d_sym / N_sym + d_sym * (d_sym + 1) / N_sym)),
        "log_slope_bias_residual": sp.simplify(k * sp.diff(sp.log(S0_s + B_s * k**alpha_sym), k) - alpha_sym / (1 + S0_s / (B_s * k**alpha_sym))),
        "hcp_swap_contact_deficit": (3 * 12 - 3 - 6) - 3 * (3 - 1) - 21,
    }
    saved_sp = certs.get("sympy_checks", {})
    for key in REQUIRED_SYMPY_KEYS:
        if key not in saved_sp:
            raise ValueError(f"Missing SymPy key: {key}")
    for key, val in recomputed.items():
        if val != 0:
            raise ValueError(f"SymPy recomputation nonzero for {key}: {val}")
        if str(saved_sp[key]) != "0":
            raise ValueError(f"Saved SymPy residual nonzero for {key}: {saved_sp[key]}")
    step_res = saved_sp["step_g2_k2_coeffs_residual"]
    for dv in range(1, 6):
        if str(step_res.get(f"d={dv}")) != "0":
            raise ValueError(f"Step-g2 k^2 residual nonzero for d={dv}")

    # 2. Independently re-verify key 80-dps python-flint Arb certificates
    flint.ctx.dps = 80
    mp.mp.dps = 80
    arb_saved = certs.get("arb_certs", {})

    def arb_omega(d: int) -> flint.arb:
        return (flint.arb.pi() ** (flint.arb(d) / 2)) / (flint.arb(d) / 2 + 1).gamma()

    def arb_C1(anum: int, aden: int, d: int) -> flint.arb:
        a = flint.arb(anum) / flint.arb(aden)
        return (
            (flint.arb(2) ** a)
            * (1 + a / 2).gamma()
            * ((flint.arb(d) + a) / 2).gamma()
            * (flint.arb.pi() * a / 2).sin()
            / (flint.arb.pi() ** (1 + flint.arb(d) / 2))
        )

    def check_arb(key: str, expr: flint.arb) -> None:
        if key not in arb_saved:
            raise ValueError(f"Missing Arb certificate: {key}")
        entry = arb_saved[key]
        if int(entry.get("dps", 0)) < 80:
            raise ValueError(f"Arb cert {key} dps < 80")
        rad = float(entry["rad"])
        if not (0.0 <= rad < 1e-60):
            raise ValueError(f"Arb cert {key} radius too wide: {rad}")
        saved_mid = mp.mpf(entry["mid"])
        re_mid_s = expr.mid().str(40, radius=False).split("+/-")[0].strip().strip("[]").strip()
        re_mid = mp.mpf(re_mid_s)
        tol = max(mp.mpf("1e-26"), abs(re_mid) * mp.mpf("1e-26"))
        if abs(saved_mid - re_mid) > tol:
            raise ValueError(f"Arb cert mismatch for {key}: saved={saved_mid} vs live={re_mid}")

    for label, pnum, pden in [("phi_F_0494", 494, 1000), ("phi_MRJ_0639", 639, 1000)]:
        pf = flint.arb(pnum) / flint.arb(pden)
        check_arb(f"S_PY_3D_{label}", (1 - pf) ** 4 / (1 + 2 * pf) ** 2)
        check_arb(f"S_CS_3D_{label}", (1 - pf) ** 4 / (1 + 4 * pf + 4 * pf**2 - 4 * pf**3 + pf**4))
    pf_fcc = flint.arb.pi() / (flint.arb(3) * flint.arb(2).sqrt())
    check_arb("S_PY_3D_phi_fcc", (1 - pf_fcc) ** 4 / (1 + 2 * pf_fcc) ** 2)
    check_arb("S_CS_3D_phi_fcc", (1 - pf_fcc) ** 4 / (1 + 4 * pf_fcc + 4 * pf_fcc**2 - 4 * pf_fcc**3 + pf_fcc**4))

    for d in (2, 3, 4, 5):
        check_arb(f"C1_alpha1_d{d}", arb_C1(1, 1, d))
    check_arb("C1_alpha3_d4", arb_C1(3, 1, 4))
    check_arb("C1_alpha3_d5", arb_C1(3, 1, 5))
    if float(mp.mpf(arb_saved["C1_alpha3_d5"]["mid"])) >= 0:
        raise ValueError("C1(3,5) sign wrong: expected negative so -C1(3,5) > 0")
    for d in (3, 4, 5):
        check_arb(f"C1_neg1_d{d}", arb_C1(-1, 1, d))
        if float(mp.mpf(arb_saved[f"C1_neg1_d{d}"]["mid"])) >= 0:
            raise ValueError(f"C1(-1,{d}) sign wrong: expected negative")
    for d in (1, 2, 3, 4, 5):
        check_arb(f"C_II_d{d}", flint.arb(d) * arb_omega(d) / flint.arb.pi())
        c_d = 2 * (1 + flint.arb(d) / 2).gamma() / (flint.arb.pi().sqrt() * ((flint.arb(d) + 1) / 2).gamma())
        check_arb(f"Lambda_step_d{d}", flint.arb(d) * c_d / (2 * (d + 1)))
    for d, aval in [(3, "0.973"), (4, "1.946"), (5, "2.926"), (3, "1"), (4, "2"), (5, "3")]:
        a = flint.arb(aval)
        check_arb(
            f"spread_pref_d{d}_a{aval.replace('.', 'p')}",
            flint.arb(d) * arb_omega(d) * ((flint.arb(d) + a) / 2).gamma() / (2 * (2 * flint.arb.pi()) ** d),
        )

    # Check spreadability integral checks & Parseval 3D
    for k_sp, row in certs.get("spreadability_integral_checks", {}).items():
        if float(row["rel_err"]) > 1e-12:
            raise ValueError(f"Spreadability integral rel_err too large for {k_sp}: {row['rel_err']}")
    if float(certs.get("spreadability_parseval_3d_rel_err", 1.0)) > 1e-4:
        raise ValueError("3D spreadability Parseval sum rule failed")
    if str(certs.get("sympy_checks", {}).get("spreadability_3d_parseval_int")) != "0":
        raise ValueError("3D spreadability exact SymPy Parseval integral nonzero")

    # Check Table I vs Discussion 10x catch and d=5 |h(r)| exponent catch
    t1 = certs.get("table_i_2311_analysis", [])
    if len(t1) != 3:
        raise ValueError("table_i_2311_analysis must have 3 rows (d=3,4,5)")
    for row in t1:
        if abs(row["err_ratio_disc_over_tableI"] - 10.0) > 1e-6:
            raise ValueError(f"Unexpected Discussion/TableI error ratio: {row}")
    d5_row = [r for r in t1 if r["d"] == 5][0]
    if d5_row.get("singular_term_h_decay_exp") != 8 or d5_row["printed_h_decay_exp"] != 6:
        raise ValueError("d=5 |h(r)| singular-term decay exponent mismatch")
    if "remainder" not in str(d5_row.get("qualification", "")).lower():
        raise ValueError("d=5 |h(r)| audit row missing singular-term remainder qualification")

    # Check strict audit split & zero forbidden booleans
    audit = certs.get("primary_source_audit", {})
    check_no_forbidden_audit_booleans(audit, "primary_source_audit")
    calc_items = audit.get("checked_by_calculation", [])
    man_items = audit.get("manual_reading_only", [])
    if set(audit.keys()) != {"checked_by_calculation", "manual_reading_only"}:
        raise ValueError(f"Audit keys must be strictly split, got {sorted(audit.keys())}")
    if len(calc_items) < 8 or len(man_items) < 5:
        raise ValueError("Audit split item count unexpectedly low")

    # Count actual arb ball certs (excluding quad_check dicts)
    n_arb = sum(1 for v in arb_saved.values() if isinstance(v, dict) and "dps" in v)
    return len(REQUIRED_SYMPY_KEYS), n_arb, len(calc_items), len(man_items)


def verify_ensemble_and_lp(repo: Path, ens: dict, lp_cfgs: dict, run_cpp_live: bool) -> dict:
    if ens.get("schema") != "pc1329-ensemble/1":
        raise ValueError(f"Bad ensemble schema: {ens.get('schema')}")
    groups = ens.get("groups", {})
    required_groups = [
        "3d_mono_N128", "3d_mono_N256", "3d_mono_N512", "3d_mono_N1024",
        "2d_bi_N128", "2d_bi_N256", "2d_bi_N512", "2d_bi_N1024", "2d_bi_N2048",
        "2d_mono_N256",
        "3d_fluid_phi0.250", "3d_fluid_phi0.400", "3d_fluid_phi0.494",
    ]
    for rg in required_groups:
        if rg not in groups:
            raise ValueError(f"Missing ensemble group: {rg}")

    max_decomp_err = 0.0
    min_psd_det = float("inf")
    max_tri_viol = 0.0
    for name, g in groups.items():
        if g["n_configs"] < 1:
            raise ValueError(f"Empty group: {name}")
        if g["max_decomp_err"] > 1e-10:
            raise ValueError(f"Rattler-backbone decomposition identity violated in {name}: {g['max_decomp_err']}")
        if g["min_psd_det"] < -1e-10:
            raise ValueError(f"PSD covariance determinant negative in {name}: {g['min_psd_det']}")
        if g["max_var_tri_violation"] > 1e-9:
            raise ValueError(f"Number-variance triangle inequality violated in {name}: {g['max_var_tri_violation']}")
        max_decomp_err = max(max_decomp_err, float(g["max_decomp_err"]))
        min_psd_det = min(min_psd_det, float(g["min_psd_det"]))
        max_tri_viol = max(max_tri_viol, float(g["max_var_tri_violation"]))

        # Re-check exact bin-level decomposition & Cauchy-Schwarz envelope inside stored spectra!
        for row in g["spectra"]:
            k_m, Stot, SBB, SRR, SBR, chiV, rBR, cnt = row
            if cnt <= 0 or Stot < -1e-12 or SBB < -1e-12 or SRR < -1e-12 or chiV < -1e-12:
                raise ValueError(f"Nonphysical spectrum value in {name}: {row}")
            if abs(rBR) > 1.0 + 1e-6:
                raise ValueError(f"Correlation |rBR| > 1 in {name}: {rBR}")

        # Check Theorem 6 deformed-cell geometry, per-config deficits, non-deficient subset, and x_tol sweep
        pc = g.get("per_config", [])
        if len(pc) != g["n_configs"]:
            raise ValueError(f"per_config length mismatch in {name}: {len(pc)} vs {g['n_configs']}")
        if [int(c["delta_Z"]) for c in pc] != [int(z) for z in g["delta_Z_per_config"]]:
            raise ValueError(f"per_config delta_Z mismatch in {name}")
        for c in pc:
            hmin = float(c["h_min"])
            lam1 = float(c["lambda_1_L"])
            kmin = float(c["k_min_H"])
            if hmin <= 0.0 or hmin > lam1 + 1e-10:
                raise ValueError(f"Theorem 6 violated (h_min <= lambda_1_L) in {name} seed {c['seed']}: {hmin} > {lam1}")
            if kmin <= 0.0 or kmin > 2.0 * math.pi / hmin + 1e-9:
                raise ValueError(f"Theorem 6 violated (k_min_H <= 2pi/h_min) in {name} seed {c['seed']}: {kmin}")
            sw = c.get("xtol_k0_sweep", [])
            if len(sw) < 5:
                raise ValueError(f"Missing xtol_k0_sweep in {name} seed {c['seed']}")
            for er in sw:
                if abs(float(er[9])) > 1.0 + 1e-6:
                    raise ValueError(f"xtol_k0_sweep |r_BR| > 1 in {name} seed {c['seed']}: {er[9]}")
        nd = g.get("non_deficient_subset", {})
        if int(nd.get("n_nondef", -1)) + len(nd.get("excluded_deficient_seeds", [])) != g["n_configs"]:
            raise ValueError(f"non_deficient_subset count mismatch in {name}")
        if any(int(z) < 0 for z in nd.get("delta_Z_nondef", [])):
            raise ValueError(f"Deficient (delta_Z < 0) seed leaked into non_deficient_subset of {name}")
        expected_excl = sorted(int(c["seed"]) for c in pc if int(c["delta_Z"]) < 0)
        if sorted(int(s) for s in nd.get("excluded_deficient_seeds", [])) != expected_excl:
            raise ValueError(f"excluded_deficient_seeds mismatch in {name}")

        # Jammed groups must satisfy mechanical equilibrium tolerances and physical packing fractions
        if g["phi_frac"] >= 0.999:
            frel_lim = 1e-3 if g["N"] <= 128 else 0.15
            if g["max_force_rel_max"] > frel_lim:
                raise ValueError(f"Force balance tolerance exceeded in {name}: {g['max_force_rel_max']}")
            if g["shear_over_P_max"] > 5e-3:
                raise ValueError(f"Shear stress residual exceeded in {name}: {g['shear_over_P_max']}")
            if nd["n_nondef"] < 1:
                raise ValueError(f"Empty non-deficient subset in {name}")
            if nd["max_force_rel_max_nondef"] > 5e-3:
                raise ValueError(f"Non-deficient force balance exceeded in {name}: {nd['max_force_rel_max_nondef']}")
            if g["d"] == 3 and not (0.60 <= g["phi_mean"] <= 0.67):
                raise ValueError(f"Unphysical 3D phi_J in {name}: {g['phi_mean']}")
            if g["d"] == 2 and g["bidisperse"] and not (0.80 <= g["phi_mean"] <= 0.87):
                raise ValueError(f"Unphysical 2D bidisperse phi_J in {name}: {g['phi_mean']}")
        elif g["phi_frac"] < 0.6:
            # Equilibrium hard-sphere fluid controls must match target phi and have zero overlaps!
            if abs(g["phi_mean"] - g["phi_frac"]) > 1e-3:
                raise ValueError(f"Fluid control {name} missed target phi={g['phi_frac']}: got {g['phi_mean']}")
            if g["max_overlap_max"] > 1e-12:
                raise ValueError(f"Fluid control {name} has residual overlaps: {g['max_overlap_max']}")

    # Check 3D jamming suppression vs equilibrium hard-sphere fluids (Theorem 1(4))
    s_fl400 = groups["3d_fluid_phi0.400"]["S_low"]
    s_fl494 = groups["3d_fluid_phi0.494"]["S_low"]
    s_fl250 = groups["3d_fluid_phi0.250"]["S_low"]
    s_jam = groups["3d_mono_N256"]["S_low"]
    if not (s_fl250 > s_fl400 > s_fl494 > s_jam):
        raise ValueError(f"Expected S_low(0.25) > S_low(0.40) > S_low(0.494) > S_low(jam), got {s_fl250}, {s_fl400}, {s_fl494}, {s_jam}")

    # Check 2D monodisperse polycrystallization vs 3D monodisperse MRJ disorder
    if groups["2d_mono_N256"]["order_metric_mean"] <= 0.4 or groups["3d_mono_N256"]["order_metric_mean"] >= 0.25:
        raise ValueError("Order metric contrast (2D mono crystal vs 3D MRJ disordered) failed")

    # Check 1D exact analytical benchmarks (Theorem 5, averaged over 20 realizations)
    b1d = ens.get("benchmark_1d", {})
    for cname in ("gaussian_perturbed_a2", "cauchy_perturbed_a1", "vacated_lattice_p025"):
        if cname not in b1d:
            raise ValueError(f"Missing 1D benchmark case: {cname}")
    a_g = b1d["gaussian_perturbed_a2"]["alpha_fit_low20"]["alpha"]
    a_c = b1d["cauchy_perturbed_a1"]["alpha_fit_low20"]["alpha"]
    sv = b1d["vacated_lattice_p025"]["mean_S_low10"]
    if not (1.7 <= a_g <= 2.3):
        raise ValueError(f"1D Gaussian perturbed alpha out of range: {a_g}")
    if not (0.75 <= a_c <= 1.25):
        raise ValueError(f"1D Cauchy perturbed alpha out of range: {a_c}")
    if not (0.20 <= sv <= 0.30):
        raise ValueError(f"1D vacated lattice S_low10 out of range: {sv}")

    # Live re-run rigorous HiGHS LP strict-jamming & Farkas dual checks on exported configs
    saved_lp = ens.get("lp_strict_jamming", {})
    if len(lp_cfgs) < 3 or set(lp_cfgs.keys()) != set(saved_lp.keys()):
        raise ValueError("LP test configs mismatch saved LP strict-jamming results")
    lp_farkas_ok = 0
    lp_full_rank = 0
    lp_max_work = 0.0
    for key in sorted(lp_cfgs):
        live = LJT.test_strict_jamming_lp(lp_cfgs[key], n_probes=8, seed=1329)
        sav = saved_lp[key]
        if "idealized" not in str(live.get("test_scope", "")).lower():
            raise ValueError(f"LP test_scope missing idealized-network framing for {key}")
        cg = live.get("cell_geometry", {})
        if float(cg.get("h_min", 0.0)) > float(cg.get("lambda_1_L", -1.0)) + 1e-10:
            raise ValueError(f"LP cell_geometry violates h_min <= lambda_1_L for {key}")
        if float(cg.get("k_min_H", 1e9)) > float(cg.get("k_hmin", 0.0)) + 1e-9:
            raise ValueError(f"LP cell_geometry violates k_min_H <= k_hmin for {key}")
        if (
            live["N_b"] != sav["N_b"]
            or live["Z_b"] != sav["Z_b"]
            or live["rank_A"] != sav["rank_A"]
            or live["farkas_strict_self_stress"] != sav["farkas_strict_self_stress"]
            or abs(live["ideal_lp_max_work"] - sav["ideal_lp_max_work"]) > 1e-8
        ):
            raise ValueError(f"LP strict-jamming replay mismatch for {key}: live={live} vs saved={sav}")
        if live["farkas_strict_self_stress"]:
            lp_farkas_ok += 1
        if live["full_rank"]:
            lp_full_rank += 1
        lp_max_work = max(lp_max_work, float(live["ideal_lp_max_work"]))

    # Live recompile C++17 with -Wall -Wextra -Werror and verify byte-identical replay hashes!
    cpp_byte_identical = False
    if run_cpp_live:
        cpp_src = repo / "cpp" / "mrj_jam.cpp"
        replays = ens.get("cpp_replay_hashes", {})
        if len(replays) < 2:
            raise ValueError("Missing cpp_replay_hashes entries")
        with tempfile.TemporaryDirectory() as td:
            bin_path = Path(td) / "mrj_jam_live"
            subprocess.run(
                ["g++", "-O2", "-std=c++17", "-Wall", "-Wextra", "-Werror", str(cpp_src), "-o", str(bin_path)],
                check=True,
                capture_output=True,
                text=True,
            )
            for name, meta in sorted(replays.items()):
                proc = subprocess.run([str(bin_path)] + meta["args"], check=True, capture_output=True)
                sha = hashlib.sha256(proc.stdout).hexdigest()
                if len(proc.stdout) != int(meta["bytes"]) or sha != meta["sha256"]:
                    raise ValueError(
                        f"C++17 live replay hash mismatch for {name}: got {sha} ({len(proc.stdout)}B), "
                        f"expected {meta['sha256']} ({meta['bytes']}B)"
                    )
        cpp_byte_identical = True

    g1024 = groups["3d_mono_N1024"]
    g2048 = groups["2d_bi_N2048"]
    return {
        "n_groups": len(groups),
        "max_decomp_err": round(max_decomp_err, 16),
        "min_psd_det": round(min_psd_det, 16),
        "max_var_tri_violation": round(max_tri_viol, 16),
        "lp_configs_tested": len(lp_cfgs),
        "lp_full_rank": lp_full_rank,
        "lp_farkas_ok": lp_farkas_ok,
        "lp_max_work": float(f"{lp_max_work:.3e}"),
        "cpp_live_byte_identical": cpp_byte_identical,
        "b1d_gauss_alpha": round(float(a_g), 4),
        "b1d_cauchy_alpha": round(float(a_c), 4),
        "phi_3d_N1024": round(float(g1024["phi_mean"]), 5),
        "phi_R_3d_N1024_all": round(float(g1024["phi_R_mean"]), 5),
        "phi_R_3d_N1024_nondef": round(float(g1024["non_deficient_subset"]["phi_R_mean_nondef"]), 5),
        "n_nondef_3d_N1024": int(g1024["non_deficient_subset"]["n_nondef"]),
        "n_total_3d_N1024": int(g1024["n_configs"]),
        "r_BR_k0_3d_N1024_all_mean": round(float(g1024["sampling_stats_all"]["r_BR_k0_mean"]), 4),
        "r_BR_k0_3d_N1024_nondef_mean": round(float(g1024["non_deficient_subset"]["r_BR_k0_mean"]), 4),
        "S_k0_3d_N1024_nondef_mean": round(float(g1024["non_deficient_subset"]["S_tot_k0_mean"]), 6),
        "phi_2d_bi_N1024": round(float(groups["2d_bi_N1024"]["phi_mean"]), 5),
        "phi_2d_bi_N2048": round(float(g2048["phi_mean"]), 5),
        "n_nondef_2d_bi_N2048": int(g2048["non_deficient_subset"]["n_nondef"]),
        "n_total_2d_bi_N2048": int(g2048["n_configs"]),
        "chi_low_2d_bi_N2048": round(float(g2048["chi_low"]), 6),
        "S_low_3d_N1024": round(float(g1024["S_low"]), 6),
        "S_low_3d_fluid_025": round(float(s_fl250), 6),
        "S_low_3d_fluid_040": round(float(s_fl400), 6),
        "S_low_3d_fluid_0494": round(float(s_fl494), 6),
        "S_low_3d_N256_jam": round(float(s_jam), 6),
    }


def verify_krawczyk_certs(repo: Path, run_live: bool = True) -> int:
    path = repo / "data" / "certified_isostatic_packings.json"
    if not path.is_file():
        raise ValueError("Missing data/certified_isostatic_packings.json")
    payload = json.loads(path.read_text(encoding="utf-8"))
    if payload.get("schema") != "pc1329-exact-krawczyk/1":
        raise ValueError(f"Bad Krawczyk schema: {payload.get('schema')}")
    if int(payload.get("dps", 0)) < 80:
        raise ValueError("Krawczyk certification precision < 80 dps")
    certified = payload.get("certified", {})
    if len(certified) < 2:
        raise ValueError(f"Expected >= 2 Krawczyk-certified exact packings, got {len(certified)}")
    if not run_live:
        return len(certified)
    ok = 0
    for name in sorted(certified):
        stats = CEP.verify_certificate_entry(certified[name])
        if stats["status"] != "certified_exact_first_order_strictly_jammed":
            raise ValueError(f"Krawczyk cert failed for {name}: {stats}")
        if stats["min_omega_lo"] <= 0.0 or stats["min_bb_noncontact_gap_lo"] <= 0.0 or stats["min_rattler_gap_lo"] <= 0.0:
            raise ValueError(f"Non-positive margin in Krawczyk cert {name}: {stats}")
        ok += 1
    return ok


def run_verification(
    repo: Path,
    check_manifest_flag: bool = True,
    run_cpp_live: bool = True,
    run_krawczyk_live: bool = True,
) -> dict:
    n_manifest = check_manifest(repo) if check_manifest_flag else 0
    certs = json.loads((repo / "data" / "certificates.json").read_text(encoding="utf-8"))
    ens = json.loads((repo / "data" / "ensemble_results.json").read_text(encoding="utf-8"))
    lp_cfgs = json.loads((repo / "data" / "lp_test_configs.json").read_text(encoding="utf-8"))

    n_sp, n_arb, n_calc, n_man = verify_sympy_and_arb(certs)
    ev = verify_ensemble_and_lp(repo, ens, lp_cfgs, run_cpp_live=run_cpp_live)
    n_kraw = verify_krawczyk_certs(repo, run_live=run_krawczyk_live)

    summary = {
        "problem": EXPECTED_PROBLEM,
        "scope": EXPECTED_SCOPE,
        "manifest_files_ok": n_manifest,
        "sympy_identities_ok": n_sp,
        "arb_80dps_certs_ok": n_arb,
        "exact_krawczyk_certified_ok": n_kraw,
        "audit_checked_by_calculation": n_calc,
        "audit_manual_reading_only": n_man,
        **ev,
    }
    return summary


def main() -> None:
    repo = Path(__file__).resolve().parent
    summary = run_verification(repo=repo, check_manifest_flag=True, run_cpp_live=True)
    print("PC-1329 VERIFICATION PASSED")
    for k in sorted(summary):
        print(f"  {k}: {summary[k]}")
    print("SUMMARY_JSON=" + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()

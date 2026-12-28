#!/usr/bin/env python3
# Apache-2.0 License
"""Adversarial 26-test tamper suite for PC-1329 verification gate."""
from __future__ import annotations

if not __debug__:
    raise RuntimeError("Optimized Python (-O / -OO) is refused")

import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parent


def rebuild_manifest(d: Path) -> None:
    files = {}
    for p in sorted(d.rglob("*")):
        if (
            not p.is_file()
            or ".git" in p.parts
            or p.name == "manifest.json"
            or p.suffix == ".pyc"
            or "__pycache__" in p.parts
        ):
            continue
        raw = p.read_bytes()
        files[str(p.relative_to(d))] = {"bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest()}
    data = {"schema": "pc-manifest/1", "problem": "PC-001329", "files": files}
    (d / "manifest.json").write_text(json.dumps(data, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def copy_repo(dst: Path) -> None:
    for p in sorted(REPO.rglob("*")):
        if not p.is_file() or ".git" in p.parts or p.suffix == ".pyc" or "__pycache__" in p.parts:
            continue
        rel = p.relative_to(REPO)
        out = dst / rel
        out.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(p, out)


def run_verify_subproc(
    repo_dir: Path,
    run_cpp_live: bool = False,
    run_krawczyk_live: bool = False,
    extra_flags: list[str] | None = None,
) -> tuple[int, str]:
    code = (
        "import sys; from pathlib import Path; "
        f"sys.path.insert(0, {str(repo_dir)!r}); "
        "import verify; "
        f"verify.run_verification(Path({str(repo_dir)!r}), check_manifest_flag=True, "
        f"run_cpp_live={run_cpp_live!r}, run_krawczyk_live={run_krawczyk_live!r})"
    )
    cmd = [sys.executable, "-B"] + (extra_flags or []) + ["-c", code]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    return proc.returncode, (proc.stdout + proc.stderr)


def patch_json(path: Path, fn) -> None:
    obj = json.loads(path.read_text(encoding="utf-8"))
    fn(obj)
    path.write_text(json.dumps(obj, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def main() -> None:
    tests = [
        ("01_python_O_refused", lambda d: None, "Optimized Python (-O / -OO) is refused", False, False, False, ["-O"]),
        ("02_manifest_sha_mismatch", lambda d: (d / "proof.md").write_text((d / "proof.md").read_text() + " ", encoding="utf-8"), "Manifest SHA-256 mismatch for proof.md", False, False, False, None),
        ("03_manifest_missing_file", lambda d: (d / "CITATION.cff").unlink(), "Manifest missing files", True, False, False, None),
        ("04_manifest_extra_file", lambda d: (d / "rogue.txt").write_text("x", encoding="utf-8"), "Unexpected unmanifested files", False, False, False, None),
        ("05_manifest_bad_schema", lambda d: patch_json(d / "manifest.json", lambda o: o.__setitem__("schema", "bad/0")), "Bad manifest schema", False, False, False, None),
        ("06_certs_bad_schema", lambda d: patch_json(d / "data/certificates.json", lambda o: o.__setitem__("schema", "bad")), "Bad certs schema", True, False, False, None),
        ("07_sympy_oz_nonzero", lambda d: patch_json(d / "data/certificates.json", lambda o: o["sympy_checks"].__setitem__("oz_structure_factor", "1")), "Saved SymPy residual nonzero for oz_structure_factor", True, False, False, None),
        ("08_sympy_step_g2_nonzero", lambda d: patch_json(d / "data/certificates.json", lambda o: o["sympy_checks"]["step_g2_k2_coeffs_residual"].__setitem__("d=3", "1/10")), "Step-g2 k^2 residual nonzero for d=3", True, False, False, None),
        ("09_arb_low_dps", lambda d: patch_json(d / "data/certificates.json", lambda o: o.__setitem__("dps", 40)), "precision < 80 dps", True, False, False, None),
        ("10_arb_wide_radius", lambda d: patch_json(d / "data/certificates.json", lambda o: o["arb_certs"]["S_PY_3D_phi_MRJ_0639"].__setitem__("rad", 1e-10)), "radius too wide", True, False, False, None),
        ("11_arb_tampered_mid", lambda d: patch_json(d / "data/certificates.json", lambda o: o["arb_certs"]["C_II_d3"].__setitem__("mid", "4.0001")), "Arb cert mismatch for C_II_d3", True, False, False, None),
        ("12_arb_C1_d5_sign_flip", lambda d: patch_json(d / "data/certificates.json", lambda o: o["arb_certs"]["C1_alpha3_d5"].__setitem__("mid", "1.16105524")), "Arb cert mismatch for C1_alpha3_d5", True, False, False, None),
        ("13_d5_h_exp_tamper", lambda d: patch_json(d / "data/certificates.json", lambda o: [r.__setitem__("singular_term_h_decay_exp", 6) for r in o["table_i_2311_analysis"] if r["d"] == 5]), "d=5 |h(r)| singular-term decay exponent mismatch", True, False, False, None),
        ("14_tableI_err_ratio_tamper", lambda d: patch_json(d / "data/certificates.json", lambda o: o["table_i_2311_analysis"][0].__setitem__("err_ratio_disc_over_tableI", 1.0)), "Unexpected Discussion/TableI error ratio", True, False, False, None),
        ("15_audit_forbidden_verified_key", lambda d: patch_json(d / "data/certificates.json", lambda o: o["primary_source_audit"]["checked_by_calculation"][0].__setitem__("verified", True)), "Forbidden hardcoded audit boolean key 'verified'", True, False, False, None),
        ("16_audit_split_key_tamper", lambda d: patch_json(d / "data/certificates.json", lambda o: o["primary_source_audit"].__setitem__("mixed", [])), "Audit keys must be strictly split", True, False, False, None),
        ("17_ensemble_decomp_err", lambda d: patch_json(d / "data/ensemble_results.json", lambda o: o["groups"]["3d_mono_N128"].__setitem__("max_decomp_err", 1e-3)), "decomposition identity violated", True, False, False, None),
        ("18_ensemble_neg_psd_det", lambda d: patch_json(d / "data/ensemble_results.json", lambda o: o["groups"]["3d_mono_N256"].__setitem__("min_psd_det", -0.5)), "PSD covariance determinant negative", True, False, False, None),
        ("19_ensemble_var_tri_viol", lambda d: patch_json(d / "data/ensemble_results.json", lambda o: o["groups"]["2d_bi_N128"].__setitem__("max_var_tri_violation", 0.25)), "variance triangle inequality violated", True, False, False, None),
        ("20_ensemble_corr_gt_1", lambda d: patch_json(d / "data/ensemble_results.json", lambda o: o["groups"]["3d_mono_N128"]["spectra"][0].__setitem__(6, 1.5)), "Correlation |rBR| > 1", True, False, False, None),
        ("21_ensemble_unphysical_phi", lambda d: patch_json(d / "data/ensemble_results.json", lambda o: o["groups"]["3d_mono_N512"].__setitem__("phi_mean", 0.90)), "Unphysical 3D phi_J", True, False, False, None),
        ("22_lp_config_tamper", lambda d: patch_json(d / "data/lp_test_configs.json", lambda o: o[sorted(o.keys())[0]]["s"][0].__setitem__(0, (o[sorted(o.keys())[0]]["s"][0][0] + 0.05) % 1.0)), "LP strict-jamming replay mismatch", True, False, False, None),
        ("23_cpp_source_tamper", lambda d: (d / "cpp/mrj_jam.cpp").write_text((d / "cpp/mrj_jam.cpp").read_text(encoding="utf-8").replace("0x9e3779b97f4a7c15ULL", "0x9e3779b97f4a7c16ULL"), encoding="utf-8"), "C++17 live replay hash mismatch", True, True, False, None),
        ("24_nondef_subset_sneak_hypostatic", lambda d: patch_json(d / "data/ensemble_results.json", lambda o: o["groups"]["3d_mono_N128"]["non_deficient_subset"]["delta_Z_nondef"].__setitem__(0, -1)), "Deficient (delta_Z < 0) seed leaked into non_deficient_subset", True, False, False, None),
        ("25_krawczyk_coord_tamper", lambda d: patch_json(d / "data/certified_isostatic_packings.json", lambda o: (lambda e: e["s0"][e["bb_ids"][0]].__setitem__(0, str(float(e["s0"][e["bb_ids"][0]][0]) + 1e-5)))(o["certified"]["2d_bi_N128_s0"])), "Krawczyk contraction failed", True, False, True, None),
        ("26_cell_geom_hmin_gt_lam1", lambda d: patch_json(d / "data/ensemble_results.json", lambda o: o["groups"]["3d_mono_N128"]["per_config"][0].__setitem__("h_min", o["groups"]["3d_mono_N128"]["per_config"][0]["lambda_1_L"] + 1.0)), "Theorem 6 violated (h_min <= lambda_1_L)", True, False, False, None),
    ]
    # Note: for test 03 (missing CITATION.cff), do NOT rebuild manifest so manifest catches missing file.
    passed = 0
    for idx, (name, mutator, expected_sub, re_mf, cpp_live, kraw_live, flags) in enumerate(tests):
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            copy_repo(d)
            mutator(d)
            if name == "03_manifest_missing_file":
                # Keep original manifest!
                pass
            elif re_mf:
                rebuild_manifest(d)
            rc, out = run_verify_subproc(d, run_cpp_live=cpp_live, run_krawczyk_live=kraw_live, extra_flags=flags)
            if rc == 0 or expected_sub not in out:
                print(f"FAIL {name}: rc={rc} expected={expected_sub!r}\n  got: {out.strip()[:400]}")
                sys.exit(1)
            print(f"  PASS {name} (rejected as expected)")
            passed += 1
    print(f"TAMPER_TESTS_REJECTED={passed}/{len(tests)}")


if __name__ == "__main__":
    main()

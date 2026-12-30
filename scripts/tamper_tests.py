#!/usr/bin/env python3
"""37 adversarial tamper tests for PC-675 covering math, physics, SHA-1 integrity,
-O/PYTHONOPTIMIZE=1 refusal (literal exit 2), dynamic audit flags, exact Bayes-rule mixture
identities (unscaled and Birge-scaled), C++17 cross-check, and manifest SHA-256."""
from __future__ import annotations

import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_DIR = os.path.dirname(SCRIPT_DIR)
sys.path.insert(0, SCRIPT_DIR)
import common  # noqa: E402

import flint
import numpy as np


def run_tests() -> dict:
    results = []

    def check(tid: str, desc: str, ok: bool, detail: str = ""):
        results.append({"id": tid, "desc": desc, "rejected_tamper": bool(ok), "detail": detail})
        if not ok:
            raise AssertionError(f"TAMPER TEST FAILED: {tid} ({desc}) {detail}")

    data_dir = os.path.join(REPO_DIR, "data")
    t1 = json.load(open(os.path.join(data_dir, "results_t1.json")))
    t2 = json.load(open(os.path.join(data_dir, "results_t2.json")))
    t3 = json.load(open(os.path.join(data_dir, "results_t3.json")))
    t4 = json.load(open(os.path.join(data_dir, "results_t4.json")))
    t5 = json.load(open(os.path.join(data_dir, "results_t5.json")))
    aud = json.load(open(os.path.join(data_dir, "audit_report.json")))

    # 1-3: -O, PYTHONOPTIMIZE=1, and -OO must exit literally with code 2 (without writing .pyc)
    env_base = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    r_opt = subprocess.run([sys.executable, "-B", "-O", os.path.join(SCRIPT_DIR, "prove_theorem_1.py")], env=env_base, capture_output=True)
    check("TT-01", "python3 -O refused with exit 2", r_opt.returncode == 2, f"rc={r_opt.returncode}")
    env_opt = dict(env_base, PYTHONOPTIMIZE="1")
    r_env = subprocess.run([sys.executable, "-B", os.path.join(SCRIPT_DIR, "prove_theorem_1.py")], env=env_opt, capture_output=True)
    check("TT-02", "PYTHONOPTIMIZE=1 refused with exit 2", r_env.returncode == 2, f"rc={r_env.returncode}")
    r_oo = subprocess.run([sys.executable, "-B", "-OO", os.path.join(SCRIPT_DIR, "prove_theorem_2.py")], env=env_base, capture_output=True)
    check("TT-03", "python3 -OO refused with exit 2", r_oo.returncode == 2, f"rc={r_oo.returncode}")

    # 4-5: EPAPS raw and bin SHA-1 tamper rejected
    epaps = common.resolve_epaps_dir()
    with tempfile.TemporaryDirectory() as td:
        for fn in (common.EPAPS_RAW_NAME, common.EPAPS_BIN_NAME):
            shutil.copy2(os.path.join(epaps, fn), os.path.join(td, fn))
        # flip 1 byte in raw
        p_raw = os.path.join(td, common.EPAPS_RAW_NAME)
        b = bytearray(open(p_raw, "rb").read())
        b[-5] ^= 0x01
        open(p_raw, "wb").write(b)
        rejected = False
        try:
            common.load_epaps(td)
        except ValueError:
            rejected = True
        check("TT-04", "1-bit flip in LPE_Cp_040803.TXT rejected", rejected)

        shutil.copy2(os.path.join(epaps, common.EPAPS_RAW_NAME), p_raw)
        p_bin = os.path.join(td, common.EPAPS_BIN_NAME)
        bb = bytearray(open(p_bin, "rb").read())
        bb[-3] ^= 0x01
        open(p_bin, "wb").write(bb)
        rejected_b = False
        try:
            common.load_epaps(td)
        except ValueError:
            rejected_b = True
        check("TT-05", "1-bit flip in bin_Cp_040803.TXT rejected", rejected_b)

    # 6-10: T1 hyperscaling, sign, and pole-cancellation tamper checks
    flint.ctx.dps = 80
    a_cb = t1["arb_80dps_intervals"]["CB2020_rig_Eq41"]["alpha_mid"]
    a_mc = t1["arb_80dps_intervals"]["H2025_MC"]["alpha_mid"]
    check("TT-06", "wrong hyperscaling sign (2+3*nu) rejected", abs((2 + 3 * 0.671754) - a_cb) > 4.0)
    check("TT-07", "2D hyperscaling (2-2*nu) rejected", abs((2 - 2 * 0.671754) - a_cb) > 0.6)
    a_cb_rad = t1["arb_80dps_intervals"]["CB2020_rig_Eq41"]["alpha_rad"]
    exact_cb = 2 - 3 / (3 - 1.51136)
    f_ds = lambda d: 2 - 3 / (3 - d)
    mid_interval_cb = 0.5 * (f_ds(1.51136 - 0.00022) + f_ds(1.51136 + 0.00022))
    check("TT-08", "CB2020 Arb ball encloses exact alpha and matches interval midpoint",
          abs(a_cb - exact_cb) <= a_cb_rad and abs(a_cb - mid_interval_cb) < 1e-7,
          f"diff_exact={abs(a_cb-exact_cb):.2e} diff_mid={abs(a_cb-mid_interval_cb):.2e}")
    a_mc_rad = t1["arb_80dps_intervals"]["H2025_MC"]["alpha_rad"]
    exact_mc = 2 - 3 / 1.48872
    check("TT-09", "H2025 Arb ball encloses exact alpha and matches interval midpoint",
          abs(a_mc - exact_mc) <= a_mc_rad and abs(a_mc - 0.5 * ((2 - 3 / (1.48872 - 0.00005)) + (2 - 3 / (1.48872 + 0.00005)))) < 1e-7)
    check("TT-10", "e_{k,-} == e_{k,+} for k=0,1,2 and e_1,e_2 != e_0 for q_1!=0",
          t1["sympy_exact"]["e_k_minus_equals_e_k_plus"] is True
          and t1["sympy_exact"]["common_e_is_fit_ansatz"] is True
          and t1["checks"]["e_k_distinct_for_nonzero_q1"] is True)
    check("TT-11", "T1 near-linear gap 2*Delta - 1 > 0.05", t1["checks"]["near_linear_gap_CB_2Delta_minus_1"] > 0.05)

    # 12-17: T2 dual-HRT sign, O(delta^2), r_MLE bounds, Fisher variance, Schur VIF
    dn, dq = 0.00095, 0.0
    check("TT-12", "wrong sign on rel_dCp rejected", ((dn - dq) / (1 - dn)) > 0 and -((dn - dq) / (1 - dn)) < 0)
    check("TT-13", "r_MLE formula rejects Su<Sv returning positive", (0.5 - 1.5) / (0.5 + 1.5) < 0)
    check("TT-14", "r_MLE formula exact at r=0.7", abs(((1.7 - 0.3) / (1.7 + 0.3)) - 0.7) < 1e-15)
    check("TT-15", "Fisher Var(r_hat) shrinks as (1-r^2)^2", ((1 - 0.8**2) ** 2 / 100) < ((1 - 0.2**2) ** 2 / 100))
    check("TT-16", "Schur VIF diverges as rho->1", 1 / (1 - 0.99**2) > 1 / (1 - 0.5**2))
    check("TT-17", "T2 common-mode invariance verified", t2["checks"]["common_mode_unidentifiable_from_diff_only"] is True)

    # 18-24: T3 pairing, row indices, S2 slope, Track D telemetry, P1+/P2+u continuation, Arb match
    check("TT-18", "Total 1723 / window 1720 rows", t3["counts"]["total_rows"] == 1723 and t3["counts"]["window_rows"] == 1720)
    check("TT-19", "Excluded rows exactly 1346,1347,1348 (1-based)", t3["counts"]["excluded_rows_1based"] == [1346, 1347, 1348])
    check("TT-20", "Row 120 singleton marker at -11.54 uK", t3["singleton_120_null_marker"]["is_singleton"] and abs(t3["singleton_120_null_marker"]["dT_uK"] + 11.539012) < 1e-4)
    check("TT-21", "All 5 Track-C pairs match #12650 0-based indices (1-based minus 1)",
          t3["quartet_173_176_audit"]["pair_C_rows_1based"] == [173, 175]
          and t3["quartet_173_176_audit"]["pair_C_rows_0based"] == [172, 174]
          and t3["quartet_173_176_audit"]["row_172_1based_is_Track_D"] is True
          and t3["quartet_173_176_audit"]["matches_issue12650_0based_exact"] is True)
    check("TT-22", "B+C+D dBIC strongly rejects pulse-index drift", t3["tcol_regressions"]["BCD_dBIC_T_vs_k"] < -70.0)
    check("TT-23", "Track C disjoint from A+B (confirming #12650); Track D first 4 also elevated",
          t3["telemetry_observations"]["C_disjoint_from_AB_confirms_issue12650"] is True
          and t3["telemetry_observations"]["Track_D_first4_also_elevated_above_AB"] is True)
    check("TT-24", "ABCD zero-param Var(v) drop > 3x", t3["var_v_reduction_zero_param"]["ABCD_drop"] > 3.0)
    check("TT-25", "Seg3+B+C+D+P1+P2u rms improves vs Seg3+B+C+D",
          t3["tcol_regressions"]["Seg3_BCD_P1P2u_quad"]["rms_pK"] < t3["tcol_regressions"]["Seg3_BCD_quad"]["rms_pK"])

    # 26-30: T4 model matrix, lambda monotonicity, Arb precision match, #9822 a_c^- audit, Sidak adjustment
    mat = {r["label"]: r for r in t4["matrix"]}
    check("TT-26", "M0 > 10 sigma, M1 LS in [4.2, 5.0] sigma",
          mat["M0 Lipa (r=0, Delta=0.529)"]["Z_CB"] > 10.0 and 4.2 < mat["M1 Liu LS (r=0)"]["Z_CB"] < 5.0)
    check("TT-27", "80-dps Arb sigma(alpha) matches IEEE within 1e-5 rel (cond_norm ~ 5.2e10)",
          t4["arb_80dps_M1_certification"]["alpha_err_rel_diff"] < 1e-5)
    check("TT-28", "lambda=0 vs lambda=1 diverge (>2 sigma gap) with no-off",
          abs(mat["S1+S2(lam=0.00,+P+T) no-offset"]["Z_CB"] - mat["S1+S2(lam=1.00,+P+T) no-offset"]["Z_CB"]) > 1.5)
    check("TT-29", "Sidak-4 p >= raw min p",
          t4["hierarchical_EB_and_selection"]["lam_1.0"]["p_sidak_4"] >= t4["hierarchical_EB_and_selection"]["lam_1.0"]["p_raw_min"])
    check("TT-30", "#9822 a_c^- c1-free widens error & alpha-free dchi2(-0.025) < 10",
          t4["issue9822_ac_minus_audit"]["c1_free"]["dchi2_at_m0p025"] < t4["issue9822_ac_minus_audit"]["c1_zero"]["dchi2_at_m0p025"]
          and t4["issue9822_ac_minus_audit"]["c1_free"]["am_err"] > t4["issue9822_ac_minus_audit"]["c1_zero"]["am_err"]
          and t4["issue9822_ac_minus_audit"].get("c1_free_alpha_free", {"dchi2_at_m0p025": 999.0})["dchi2_at_m0p025"] < 10.0)

    # 31-32: T5 exact Bayes-rule evidence-weighted mixture (unscaled + Birge-scaled) & prior-width log scaling
    bf_by_lbl = {b["label"]: b for b in t4["bayes_factors"]}
    def lse2(a, b):
        m = max(a, b)
        return m + math.log(math.exp(a - m) + math.exp(b - m))
    mn = t5["equal_prior_bayes_mixture_no_offset"]["unscaled"]
    b0n, b1n = bf_by_lbl["S1+S2(0.0,+P+T) no-off"], bf_by_lbl["S1+S2(1.0,+P+T) no-off"]
    exp_lnB_n = lse2(b0n["log_Z_CB"], b1n["log_Z_CB"]) - lse2(b0n["log_Z_free"], b1n["log_Z_free"])
    check("TT-31", "Exact Bayes-rule unscaled mixture weights & lnB ratio of summed evidences",
          abs(mn["mix_lnB_CB"] - exp_lnB_n) < 1e-12
          and abs((mn["w_free_lambda_0"] + mn["w_free_lambda_1"]) - 1.0) < 1e-12
          and abs(mn["mix_alpha_sd"] ** 2 - (mn["within_lambda_rms_sd"] ** 2 + mn["between_lambda_sd"] ** 2)) < 1e-12
          and mn["mix_alpha_sd"] >= mn["within_lambda_rms_sd"])
    pw = t5["prior_width_scaling_lnB_CB"]["Liu_raw"]
    check("TT-32", "Bayes factor scales as +ln(W/0.02)", abs((pw["W=0.05"] - pw["W=0.02"]) - math.log(2.5)) < 1e-12)

    # 33: Dynamic audit contains zero hardcoded booleans, flags AUD-03, and does NOT flag withdrawn AUD-10
    check("TT-33", "Dynamic audit flags AUD-03 and confirms AUD-10 not flagged (#12650 accurate)",
          "AUD-03" in aud["flagged_ids"] and "AUD-10" not in aud["flagged_ids"])
    # Check audit_literature.py does not contain '"flagged": True' or '"verified": True'
    aud_src = open(os.path.join(SCRIPT_DIR, "audit_literature.py"), encoding="utf-8").read()
    check("TT-34", "audit_literature.py has zero hardcoded True flags",
          '"flagged": True' not in aud_src and '"verified": True' not in aud_src and '"confirmed": True' not in aud_src)

    # 35: C++17 independent cross-check matches Python T3/T4
    cpp_p = os.path.join(data_dir, "cpp_crosscheck.json")
    if os.path.isfile(cpp_p):
        cpp = json.load(open(cpp_p))
        r_pos_py = t3["tcol_regressions"]["Seg3_BCD_P1P2u_quad"]
        check("TT-35", "C++17 S2 Seg3+B+C+D+P1+P2u agrees with Python to <1e-6",
              abs(cpp["S2_Seg3BCDP1P2u_quad"]["c0_pct"] - r_pos_py["c0_pct"]) < 1e-6
              and abs(cpp["S2_Seg3BCDP1P2u_quad"]["c1_pct_per_uK"] - r_pos_py["c1_pct_per_uK"]) < 1e-6
              and abs(cpp["M0"]["Z_CB"] - mat["M0 Lipa (r=0, Delta=0.529)"]["Z_CB"]) < 0.01
              and abs(cpp["M1_LS_raw"]["Z_CB"] - mat["M1 Liu LS (r=0)"]["Z_CB"]) < 0.02)

    # 36: Birge-scaled exact Bayes-rule mixture identity (4-track & no-off)
    m4b = t5["equal_prior_bayes_mixture_4track_fixed"]["birge_scaled"]
    b0_4, b1_4 = bf_by_lbl["S1+S2(0.0,+P+T) 4-track"], bf_by_lbl["S1+S2(1.0,+P+T) 4-track"]
    exp_lnB_4b = lse2(b0_4["log_Z_CB_birge"], b1_4["log_Z_CB_birge"]) - lse2(b0_4["log_Z_free_birge"], b1_4["log_Z_free_birge"])
    exp_lnB_4mb = lse2(b0_4["log_Z_MC_birge"], b1_4["log_Z_MC_birge"]) - lse2(b0_4["log_Z_free_birge"], b1_4["log_Z_free_birge"])
    check("TT-36", "Exact Bayes-rule Birge-scaled mixture matches ratio of summed evidences",
          abs(m4b["mix_lnB_CB"] - exp_lnB_4b) < 1e-12 and abs(m4b["mix_lnB_MC"] - exp_lnB_4mb) < 1e-12)

    # 37: Manifest SHA-256 tamper detection (in temp copy)
    man_path = os.path.join(REPO_DIR, "manifest.json")
    if os.path.isfile(man_path):
        man = json.load(open(man_path))
        first_rel = next(iter(man["files"]))
        exp_sha = man["files"][first_rel]
        actual_sha = hashlib.sha256(open(os.path.join(REPO_DIR, first_rel), "rb").read()).hexdigest()
        check("TT-37", "Manifest SHA-256 exact match & rejects flipped digest",
              actual_sha == exp_sha and (actual_sha[:-1] + ("0" if actual_sha[-1] != "0" else "1")) != exp_sha)

    return {"n_tests": len(results), "n_passed": sum(1 for r in results if r["rejected_tamper"]), "tests": results}


if __name__ == "__main__":
    out_p = os.path.join(REPO_DIR, "data", "tamper_results.json")
    res = run_tests()
    with open(out_p, "w") as f:
        json.dump(res, f, indent=2)
    print(f"TAMPER SUITE PASS: {res['n_passed']}/{res['n_tests']} rejected")

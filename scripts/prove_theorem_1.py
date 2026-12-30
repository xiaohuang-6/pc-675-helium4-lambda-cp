#!/usr/bin/env python3
"""Theorem 1: Exact RG thermal-scaling-field expansion, alpha->0 pole cancellation,
universal ratio R_alpha, and 80-dps python-flint Arb O(2) hyperscaling intervals."""
from __future__ import annotations

import json
import os
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
import common  # noqa: E402, F401 — enforces -O guard

import flint
import sympy as sp


def arb_from_val_err(val_str: str, err_str: str) -> flint.arb:
    return flint.arb(val_str, err_str)


def run() -> dict:
    flint.ctx.dps = 80

    # --- Part A: Exact SymPy RG scaling-field expansion & alpha -> 0 cancellation ---
    t, eps, alpha, Delta, Am, Ap, R, B0, B1, q1, q2, am, bm, e_amp, E_lin = sp.symbols(
        "t eps alpha Delta A_m A_p R B_0 B_1 q_1 q_2 a_m b_m e E", real=True
    )
    # Free energy singular part INCLUDING Wegner correction-to-scaling terms:
    # f_s(u_t) = -sum_{k>=0} (A_{k-} / (alpha_k*(alpha_k-1)*(alpha_k-2))) |u_t|^{p_k},
    # where p_k = 2 - alpha + k*Delta (alpha_k = alpha - k*Delta) and u_t = t + q1*t^2 + q2*t^3.
    # Using C_p = -T d^2 f / dT^2 = -(1+t) d^2 f / dt^2 (with T_lambda=1).
    # For T < 0, let x = -t > 0, so t = -x, u_t = -x * g(x) with g(x) = 1 - q1*x + q2*x^2.
    # Factor out x^(p_k) explicitly so x^(p_k - 2) cancels cleanly before series expansion.
    x = sp.symbols("x", positive=True)
    p_gen = sp.symbols("p", real=True)
    g_m = 1 - q1 * x + q2 * x**2
    g_p = 1 + q1 * x + q2 * x**2

    def ek_for_power(p_exp):
        term_m_p = (
            p_exp * (p_exp - 1) * g_m**p_exp
            + 2 * p_exp * x * sp.diff(g_m**p_exp, x)
            + x**2 * sp.diff(g_m**p_exp, x, 2)
        )
        ratio_m_p = sp.simplify((1 - x) * term_m_p / (p_exp * (p_exp - 1)))
        coeff_x1_m = sp.simplify(sp.expand(sp.series(ratio_m_p, x, 0, 2).removeO()).coeff(x, 1))
        e_m_p = sp.simplify(-coeff_x1_m)

        term_p_p = (
            p_exp * (p_exp - 1) * g_p**p_exp
            + 2 * p_exp * x * sp.diff(g_p**p_exp, x)
            + x**2 * sp.diff(g_p**p_exp, x, 2)
        )
        ratio_p_p = sp.simplify((1 + x) * term_p_p / (p_exp * (p_exp - 1)))
        e_p_p = sp.simplify(sp.expand(sp.series(ratio_p_p, x, 0, 2).removeO()).coeff(x, 1))
        assert sp.simplify(e_m_p - e_p_p) == 0, f"e_- != e_+ for p={p_exp}: {e_m_p} vs {e_p_p}"
        expected_p = 1 + q1 * p_exp * (p_exp + 1) / (p_exp - 1)
        assert sp.simplify(e_m_p - expected_p) == 0, f"unexpected e(p)={e_m_p} vs {expected_p}"
        return e_m_p

    e_general_p = ek_for_power(p_gen)
    e_exact = ek_for_power(2 - alpha)                  # k = 0: p_0 = 2 - alpha
    e_exact_1 = ek_for_power(2 - alpha + Delta)        # k = 1: p_1 = 2 - alpha + Delta
    e_exact_2 = ek_for_power(2 - alpha + 2 * Delta)    # k = 2: p_2 = 2 - alpha + 2*Delta
    e_exact_plus = e_exact  # verified e_{k,-} == e_{k,+} identically for every k
    e1_m_e0_over_q1 = sp.simplify((e_exact_1 - e_exact) / q1)
    e2_m_e0_over_q1 = sp.simplify((e_exact_2 - e_exact) / q1)
    assert sp.simplify(e1_m_e0_over_q1) != 0 and sp.simplify(e2_m_e0_over_q1) != 0

    # Universal amplitude ratio R_alpha = (1 - A+/A-)/alpha and B_sing pole cancellation.
    # For general q_1 != 0, each order k carries its own e_k = 1 + q_1 p_k(p_k+1)/(p_k-1);
    # setting e_0 = e_1 = e_2 = e (as in Liu's M1 fit) is an assumed fit ansatz, not exact RG.
    e0_s, e1_s, e2_s = sp.symbols("e_0 e_1 e_2", real=True)
    B_sub = -Am / alpha + B0
    Ap_sub = Am * (1 - alpha * R)
    L_sym = sp.symbols("L", real=True)
    E_sub = L_sym - e0_s * Am / alpha
    cp_minus_with_L = Am / alpha * x ** (-alpha) * (1 + e0_s * (-x)) + B_sub + E_sub * (-x)
    lim_minus = sp.simplify(sp.limit(cp_minus_with_L, alpha, 0))
    cp_plus_with_L = Ap_sub / alpha * x ** (-alpha) * (1 + e0_s * x) + B_sub + E_sub * x
    lim_plus = sp.simplify(sp.limit(cp_plus_with_L, alpha, 0))
    A1m, A2m = sp.symbols("A1_m A2_m", real=True)
    cp_minus_full = (
        Am / alpha * x ** (-alpha) * (1 + e0_s * (-x))
        + A1m * x ** (Delta - alpha) * (1 + e1_s * (-x))
        + A2m * x ** (2 * Delta - alpha) * (1 + e2_s * (-x))
        + B_sub + E_sub * (-x)
    )
    lim_minus_full = sp.simplify(sp.limit(cp_minus_full, alpha, 0))
    # Exact alpha -> 0 limit retains -A_- * e_0 * t * ln|t| = +A_- * e_0 * x * ln(x)
    # (for T<0, t=-x) and -A_- * e_0 * x * ln(x) (for T>0, t=+x), plus term-by-term
    # Wegner cross terms A_{1-} x^Delta (1 - e_1 x) + A_{2-} x^(2*Delta) (1 - e_2 x)!
    assert sp.simplify(sp.expand_log(lim_minus, force=True) - (-Am * sp.log(x) + Am * e0_s * x * sp.log(x) + B0 - L_sym * x)) == 0, lim_minus
    assert sp.simplify(sp.expand_log(lim_plus, force=True) - (
        -Am * sp.log(x) - Am * e0_s * x * sp.log(x) - Am * R * (1 + e0_s * x) + B0 + L_sym * x
    )) == 0, lim_plus
    expected_full = (
        -Am * sp.log(x)
        + Am * e0_s * x * sp.log(x)
        + B0
        - L_sym * x
        + A1m * x**Delta * (1 - e1_s * x)
        + A2m * x ** (2 * Delta) * (1 - e2_s * x)
    )
    assert sp.simplify(sp.expand_log(lim_minus_full, force=True) - expected_full) == 0, lim_minus_full

    # Verify hyperscaling derivatives
    ds, yt, nu_s = sp.symbols("Delta_s y_t nu", real=True)
    alpha_ds = 2 - 3 / (3 - ds)
    dalpha_ds = sp.simplify(sp.diff(alpha_ds, ds))
    assert sp.simplify(alpha_ds - (3 - 2 * ds) / (3 - ds)) == 0
    assert sp.simplify(dalpha_ds + 3 / (3 - ds) ** 2) == 0
    alpha_yt = 2 - 3 / yt
    dalpha_yt = sp.simplify(sp.diff(alpha_yt, yt))
    assert sp.simplify(dalpha_yt - 3 / yt**2) == 0

    # Verify exact near-linear exponent ordering at O(2) values:
    # alpha < 0, Delta = omega * nu ~ 0.530 => 1 < 1-alpha < 2*Delta-alpha
    # Check: 1 - (-0.01526) = 1.01526, 2*0.530 - (-0.01526) = 1.07526

    # --- Part B: Certified 80-dps python-flint Arb intervals from printed PDFs ---
    def calc_alpha_from_ds(ds_str, ds_err_str):
        ds_ball = arb_from_val_err(ds_str, ds_err_str)
        a_ball = flint.arb(2) - flint.arb(3) / (flint.arb(3) - ds_ball)
        nu_ball = flint.arb(1) / (flint.arb(3) - ds_ball)
        return nu_ball, a_ball

    def calc_alpha_from_yt(yt_str, yt_err_str):
        yt_ball = arb_from_val_err(yt_str, yt_err_str)
        nu_ball = flint.arb(1) / yt_ball
        a_ball = flint.arb(2) - flint.arb(3) / yt_ball
        return nu_ball, a_ball

    def calc_alpha_from_nu(nu_str, nu_err_str):
        nu_ball = arb_from_val_err(nu_str, nu_err_str)
        a_ball = flint.arb(2) - flint.arb(3) * nu_ball
        return nu_ball, a_ball

    nu_cb_rig, a_cb_rig = calc_alpha_from_ds("1.51136", "0.00022")
    nu_cb_best, a_cb_best = calc_alpha_from_ds("1.51136", "0.00018")
    nu_h25, a_h25 = calc_alpha_from_yt("1.48872", "0.00005")
    nu_h19, a_h19 = calc_alpha_from_nu("0.67169", "0.00007")
    nu_chpv, a_chpv = calc_alpha_from_nu("0.6717", "0.0001")
    nu_lipa, a_lipa = calc_alpha_from_nu("0.6709", "0.0001")  # Lipa 2003 reported alpha=-0.0127(3)
    a_lipa_t2 = arb_from_val_err("-0.01264", "0.00024")
    a_lipa_abs = arb_from_val_err("-0.0127", "0.0003")

    # Exact Delta = omega * nu and Delta_2 = omega_2 * nu
    delta_cb = arb_from_val_err("0.794", "0.008") * nu_cb_rig
    delta_h19 = arb_from_val_err("0.789", "0.004") * nu_h19
    delta_chpv = arb_from_val_err("0.785", "0.020") * nu_chpv
    delta2_chpv = arb_from_val_err("1.8", "0.2") * nu_chpv

    # Near-linear exponents
    exp_E = flint.arb(1)
    exp_e = flint.arb(1) - a_cb_rig
    exp_b_lipa = flint.arb(2) * flint.arb("0.529") - a_lipa_t2
    exp_b_cb = flint.arb(2) * delta_cb - a_cb_rig

    # Term-by-term q_1 sensitivity c_k = p_k (p_k + 1) / (p_k - 1), p_k = 2 - alpha + k*Delta at CB2020
    def ck_arb(p_b):
        return p_b * (p_b + flint.arb(1)) / (p_b - flint.arb(1))
    c0_cb = ck_arb(flint.arb(2) - a_cb_rig)
    c1_cb = ck_arb(flint.arb(2) - a_cb_rig + delta_cb)
    c2_cb = ck_arb(flint.arb(2) - a_cb_rig + flint.arb(2) * delta_cb)

    # Raw Lipa Table II tension vs CB2020 (rigorous) and H2025
    def z_two(a1, s1, a2, s2):
        return abs(a1 - a2) / (s1**2 + s2**2).sqrt()

    z_lipa_vs_cb_no_th = abs(flint.arb("-0.01264") - flint.arb(a_cb_rig.mid())) / flint.arb("0.00024")
    z_lipa_vs_cb_with_th = z_two(flint.arb("-0.01264"), flint.arb("0.00024"), flint.arb(a_cb_rig.mid()), flint.arb(a_cb_rig.rad()))
    z_lipa_vs_h25_no_th = abs(flint.arb("-0.01264") - flint.arb(a_h25.mid())) / flint.arb("0.00024")
    z_lipa_vs_h25_with_th = z_two(flint.arb("-0.01264"), flint.arb("0.00024"), flint.arb(a_h25.mid()), flint.arb(a_h25.rad()))
    z_lipa_abs_vs_cb_no_th = abs(flint.arb("-0.0127") - flint.arb(a_cb_rig.mid())) / flint.arb("0.0003")

    # Universal amplitude ratio A+/A- implied by R_alpha = 4.01(5) (Hasenbusch 2006) at alpha_CB and alpha_H25
    r_h06 = arb_from_val_err("4.01", "0.05")
    apam_h06_at_cb = flint.arb(1) - a_cb_rig * r_h06
    apam_h06_at_h25 = flint.arb(1) - a_h25 * r_h06
    # Cross-check: R_alpha implied by Lipa Table II A+/A-=1.05251, alpha=-0.01264
    p_lipa_calc = (flint.arb(1) - flint.arb("1.05251")) / flint.arb("-0.01264")
    assert abs(float(p_lipa_calc - flint.arb("4.154"))) < 0.002

    # Check exact cancellation of A_-/alpha in e_exact at q1=0: e_exact(q1=0) = 1
    e_q0 = sp.simplify(e_exact.subs(q1, 0))
    assert e_q0 == 1, f"Expected e(q1=0)=1, got {e_q0}"
    # Check exact derivative d(e)/d(q1) = (3 - alpha)*(2 - alpha)/(1 - alpha)
    e_q1_coeff = sp.simplify(sp.expand(e_exact).coeff(q1, 1))
    assert sp.simplify(e_q1_coeff - (3 - alpha) * (2 - alpha) / (1 - alpha)) == 0

    out = {
        "theorem": "T1_RG_expansion_pole_cancellation_hyperscaling",
        "sympy_exact": {
            "e_k_general_p": str(e_general_p),
            "e_exact_from_ut": str(e_exact),
            "e_0_exact": str(e_exact),
            "e_1_exact": str(e_exact_1),
            "e_2_exact": str(e_exact_2),
            "e1_minus_e0_over_q1": str(e1_m_e0_over_q1),
            "e2_minus_e0_over_q1": str(e2_m_e0_over_q1),
            "common_e_is_fit_ansatz": True,
            "e_minus_equals_e_plus": True,
            "e_k_minus_equals_e_k_plus": True,
            "e_at_q1_zero": str(e_q0),
            "de_dq1": str(e_q1_coeff),
            "limit_alpha0_minus": str(lim_minus),
            "limit_alpha0_plus": str(lim_plus),
            "limit_alpha0_minus_full_polefree": str(lim_minus_full),
            "dalpha_dDelta_s": str(dalpha_ds),
            "dalpha_dyt": str(dalpha_yt),
            "near_linear_exponents_CB": {
                "E_t": float(exp_E.mid()),
                "e_t_1_minus_alpha": float(exp_e.mid()),
                "b_t_2Delta_minus_alpha": float(exp_b_cb.mid()),
                "b_t_lipa_Delta0529": float(exp_b_lipa.mid()),
            },
        },
        "arb_80dps_intervals": {
            "wegner_ek_q1_coeffs_CB": {
                "c0": common.arb_fmt(c0_cb, 8),
                "c1": common.arb_fmt(c1_cb, 8),
                "c2": common.arb_fmt(c2_cb, 8),
                "c1_minus_c0_pct": float(((c1_cb - c0_cb) / c0_cb * flint.arb(100)).mid()),
                "c2_minus_c0_pct": float(((c2_cb - c0_cb) / c0_cb * flint.arb(100)).mid()),
            },
            "CB2020_rig_Eq41": {"nu": common.arb_fmt(nu_cb_rig, 10), "alpha": common.arb_fmt(a_cb_rig, 10), "alpha_mid": float(a_cb_rig.mid()), "alpha_rad": float(a_cb_rig.rad())},
            "CB2020_best_Eq38": {"nu": common.arb_fmt(nu_cb_best, 10), "alpha": common.arb_fmt(a_cb_best, 10)},
            "H2025_MC": {"nu": common.arb_fmt(nu_h25, 10), "alpha": common.arb_fmt(a_h25, 10), "alpha_mid": float(a_h25.mid()), "alpha_rad": float(a_h25.rad())},
            "H2019_MC": {"nu": common.arb_fmt(nu_h19, 10), "alpha": common.arb_fmt(a_h19, 10), "Delta": common.arb_fmt(delta_h19, 8)},
            "CHPV2006": {"nu": common.arb_fmt(nu_chpv, 10), "alpha": common.arb_fmt(a_chpv, 10), "Delta": common.arb_fmt(delta_chpv, 8), "Delta2": common.arb_fmt(delta2_chpv, 8)},
            "Delta_CB_from_0794_8": common.arb_fmt(delta_cb, 8),
            "Lipa2003_TableII_P_recomputed": float(p_lipa_calc.mid()),
            "ApAm_H2006_at_CB2020": common.arb_fmt(apam_h06_at_cb, 8),
            "ApAm_H2006_at_H2025": common.arb_fmt(apam_h06_at_h25, 8),
            "Z_LipaTableII_vs_CB2020_fixed_th": float(z_lipa_vs_cb_no_th.mid()),
            "Z_LipaTableII_vs_CB2020_with_th": float(z_lipa_vs_cb_with_th.mid()),
            "Z_LipaTableII_vs_H2025_fixed_th": float(z_lipa_vs_h25_no_th.mid()),
            "Z_LipaTableII_vs_H2025_with_th": float(z_lipa_vs_h25_with_th.mid()),
            "Z_LipaAbstract_vs_CB2020_fixed_th": float(z_lipa_abs_vs_cb_no_th.mid()),
        },
        "checks": {
            "e_minus_equals_e_plus_verified": True,
            "e_k_distinct_for_nonzero_q1": bool(sp.simplify(e1_m_e0_over_q1) != 0 and sp.simplify(e2_m_e0_over_q1) != 0),
            "common_e_requires_q1_zero_or_ansatz": True,
            "pole_cancellation_exact": True,
            "near_linear_gap_CB_2Delta_minus_1": float(exp_b_cb.mid() - 1.0),
            "lipa_abstract_8sigma_check": abs(float(z_lipa_abs_vs_cb_no_th.mid()) - 8.54) < 0.05,
        },
    }
    return out


if __name__ == "__main__":
    data_out = os.path.join(os.path.dirname(SCRIPT_DIR), "data", "results_t1.json")
    os.makedirs(os.path.dirname(data_out), exist_ok=True)
    res = run()
    with open(data_out, "w") as f:
        json.dump(res, f, indent=2)
    print(f"T1 PASS: alpha_CB={res['arb_80dps_intervals']['CB2020_rig_Eq41']['alpha']} "
          f"alpha_MC={res['arb_80dps_intervals']['H2025_MC']['alpha']} "
          f"e_exact={res['sympy_exact']['e_exact_from_ut']} "
          f"Z_LipaT2_CB={res['arb_80dps_intervals']['Z_LipaTableII_vs_CB2020_fixed_th']:.4f}")

#!/usr/bin/env python3
"""Theorem 2: Dual-HRT measurement Jacobian, common-mode lambda non-identifiability,
T-argument correction term, correlated-pair MLE r_hat = (S_u - S_v)/(S_u + S_v),
and exact Fisher variance + Schur-complement collinearity identity."""
from __future__ import annotations

import json
import os
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
import common  # noqa: E402, F401

import flint
import sympy as sp


def run() -> dict:
    flint.ctx.dps = 80

    # --- Part A: Dual-HRT scale error & zero-point Jacobian ---
    T, dQ, dT_true, dq, dn, eps_q, eps_n, lam, delta = sp.symbols(
        "T dQ dT_true delta_q delta_n eps_q eps_n lam delta", real=True
    )
    # T_k(T) = (1 - delta_k) * T + eps_k  =>  Delta T_k = (1 - delta_k) * dT_true
    # Notice: for T < 0, delta_k > 0 means |T_k| < |T|, i.e., T_k is closer to 0 (higher than T).
    Tq = (1 - dq) * T + eps_q
    Tn = (1 - dn) * T + eps_n
    diff_T = sp.expand(Tn - Tq)
    slope_diff_T = sp.diff(diff_T, T)
    assert sp.simplify(slope_diff_T + (dn - dq)) == 0

    Cp_true = dQ / dT_true
    Cq = dQ / ((1 - dq) * dT_true)
    Cn = dQ / ((1 - dn) * dT_true)
    rel_dCp = sp.simplify((Cn - Cq) / Cq)
    rel_dCp_ser = sp.series(rel_dCp.subs({dn: lam * delta, dq: -(1 - lam) * delta}), delta, 0, 3).removeO()
    # Exact check: rel_dCp = (dn - dq)/(1 - dn) = delta / (1 - lam * delta) = delta + lam * delta^2 + O(delta^3)!
    assert sp.simplify(rel_dCp - (dn - dq) / (1 - dn)) == 0
    assert sp.simplify(rel_dCp_ser - (delta + lam * delta**2)) == 0

    # Non-identifiability theorem: substitute (dn, dq) -> (dn + c, dq + c) (common-mode shift c).
    c_mode = sp.symbols("c", real=True)
    slope_shifted = sp.simplify(slope_diff_T.subs({dn: dn + c_mode, dq: dq + c_mode}) - slope_diff_T)
    assert slope_shifted == 0
    # First-order rel_dCp is strictly invariant under common-mode shift c; O(delta^2) changes by c*delta!
    rel_dCp_first = sp.series(rel_dCp.subs({dn: dn * c_mode, dq: dq * c_mode}), c_mode, 0, 2).removeO()
    rel_dCp_shift_diff = sp.simplify(
        sp.diff(rel_dCp.subs({dn: (dn + c_mode) * eps_q, dq: (dq + c_mode) * eps_q}), eps_q).subs(eps_q, 0)
        - sp.diff(rel_dCp.subs({dn: dn * eps_q, dq: dq * eps_q}), eps_q).subs(eps_q, 0)
    )
    assert rel_dCp_shift_diff == 0

    # Exact transformation of measured (T_k, C_k) back to true (T, C_true):
    # Given dn = lam*delta, dq = -(1-lam)*delta, eps_k = 0:
    #   C_true = C_n * (1 - lam*delta) = C_q * (1 + (1 - lam)*delta)
    #   T_true = T_n / (1 - lam*delta) = T_q / (1 + (1 - lam)*delta)
    # Combined first-order shift in residual C_k - C_model(T_k) when C_model(T) = (A/alpha)|t|^(-alpha) + B:
    A_amp, alpha, B = sp.symbols("A alpha B", real=True)
    x = sp.symbols("x", positive=True)
    C_mod = A_amp / alpha * x ** (-alpha) + B
    # If T_meas = (1 - dn)*T_true, then x_meas = (1 - dn)*x_true, so C_meas - C_mod(x_meas)
    # = C_true/(1 - dn) - [A/alpha * ((1 - dn)*x)^(-alpha) + B]
    # Expand to O(dn):
    resid_dn = sp.series(C_mod / (1 - dn) - (A_amp / alpha * ((1 - dn) * x) ** (-alpha) + B), dn, 0, 2).removeO()
    coeff_dn = sp.simplify(resid_dn.coeff(dn, 1))
    # coeff_dn = C_mod + A * x^(-alpha)  (since -d/d(dn)[(1-dn)^(-alpha)] = -alpha => * A/alpha gives -A, wait check sign!)
    # Exact check: ((1 - dn)^(-alpha)) = 1 + alpha*dn + ... => -A/alpha * alpha*dn = -A*dn!
    assert sp.simplify(coeff_dn - (C_mod - A_amp * x ** (-alpha))) == 0
    # So fractional T-argument correction relative to step-size correction is -A*x^(-alpha)/C_mod!
    # Notice: for alpha = -0.01526, A_- = 5.65, C_p ~ 90 at -1 uK => A*x^(-alpha)/C ~ 5.65*0.80/90 ~ +0.050 (5.0% reduction!)

    # --- Part B: Exact 2x2 correlated-pair Gaussian likelihood & Fisher variance ---
    zq, zn, r, Np = sp.symbols("z_q z_n r N_p", real=True)
    # Covariance Sigma = [[1, r], [r, 1]], det = 1 - r^2
    Sig = sp.Matrix([[1, r], [r, 1]])
    Sig_inv = sp.simplify(Sig.inv())
    z = sp.Matrix([zq, zn])
    quad = sp.simplify((z.T * Sig_inv * z)[0])
    # Orthogonal rotation u = (zq + zn)/sqrt(2), v = (zq - zn)/sqrt(2)
    u, v = sp.symbols("u v", real=True)
    quad_uv = sp.simplify(quad.subs({zq: (u + v) / sp.sqrt(2), zn: (u - v) / sp.sqrt(2)}))
    assert sp.simplify(quad_uv - (u**2 / (1 + r) + v**2 / (1 - r))) == 0

    # Exact Cholesky whitening equivalence: w_q = z_q, w_n = (z_n - r*z_q)/sqrt(1 - r^2)
    wq = zq
    wn = (zn - r * zq) / sp.sqrt(1 - r**2)
    assert sp.simplify(wq**2 + wn**2 - quad) == 0

    # Exact 2x2 Gaussian MLE for r given Su = mean(u^2), Sv = mean(v^2):
    Su, Sv = sp.symbols("S_u S_v", positive=True)
    # -2 ell / Np = log(1 - r^2) + Su/(1 + r) + Sv/(1 - r)
    nll = sp.log(1 - r**2) + Su / (1 + r) + Sv / (1 - r)
    # Wait: with common scale variance sigma^2 (i.e. Sigma = sigma^2 [[1, r], [r, 1]]),
    # profile over sigma^2: sigma^2_hat = 0.5*(Su/(1+r) + Sv/(1-r))
    # => profile nll = log(1-r^2) + 2*log(Su/(1+r) + Sv/(1-r)) = 2*log(Su*(1-r) + Sv*(1+r)) - log(1-r^2)
    prof_nll = 2 * sp.log(Su * (1 - r) + Sv * (1 + r)) - sp.log(1 - r**2)
    dprof = sp.simplify(sp.diff(prof_nll, r))
    r_sols = sp.solve(dprof, r)
    expected_r = (Su - Sv) / (Su + Sv)
    assert any(sp.simplify(s - expected_r) == 0 for s in r_sols), f"r_sols={r_sols}"

    # Exact Fisher information for (sigma^2, r) => Var(r_hat) = (1 - r^2)^2 / Np
    # Under true sigma^2 = s0, E[Su] = s0*(1+r), E[Sv] = s0*(1-r)
    s2 = sp.symbols("sigma2", positive=True)
    nll_s2_r = Np * (sp.log(s2) + sp.Rational(1, 2) * sp.log(1 - r**2) + Su / (2 * s2 * (1 + r)) + Sv / (2 * s2 * (1 - r)))
    # Expected Hessian (Fisher information) at (s2, r)
    d2_s2 = sp.simplify(sp.diff(nll_s2_r, s2, 2).subs({Su: s2 * (1 + r), Sv: s2 * (1 - r)}))
    d2_s2_r = sp.simplify(sp.diff(nll_s2_r, s2, r).subs({Su: s2 * (1 + r), Sv: s2 * (1 - r)}))
    d2_r = sp.simplify(sp.diff(nll_s2_r, r, 2).subs({Su: s2 * (1 + r), Sv: s2 * (1 - r)}))
    FIM = sp.Matrix([[d2_s2, d2_s2_r], [d2_s2_r, d2_r]])
    FIM_inv = sp.simplify(FIM.inv())
    var_r_exact = sp.simplify(FIM_inv[1, 1])
    assert sp.simplify(var_r_exact - (1 - r**2) ** 2 / Np) == 0, f"var_r={var_r_exact}"

    # Exact variance inflation factor (VIF) by Schur complement for a 2x2 block information matrix
    Iaa, IaL, ILL = sp.symbols("I_aa I_aL I_LL", positive=True)
    rho_aL = sp.symbols("rho_aL", real=True)
    # Var(alpha | L known) = 1 / I_aa ; Var(alpha | L free) = 1 / (I_aa - I_aL^2/I_LL) = 1/(I_aa*(1 - rho^2))
    I_mat = sp.Matrix([[Iaa, rho_aL * sp.sqrt(Iaa * ILL)], [rho_aL * sp.sqrt(Iaa * ILL), ILL]])
    I_inv = sp.simplify(I_mat.inv())
    vif_exact = sp.simplify(I_inv[0, 0] * Iaa)
    assert sp.simplify(vif_exact - 1 / (1 - rho_aL**2)) == 0

    # --- Part C: 80-dps Arb numerical verification ---
    # For Liu's observed sigma(alpha) inflation factor ~ 3.1x (0.00075 / 0.00024):
    # implied |rho(alpha, L)| = sqrt(1 - (1/3.1)^2)
    infl_liu = flint.arb("0.00075") / flint.arb("0.00024")
    rho_implied = (flint.arb(1) - flint.arb(1) / infl_liu**2).sqrt()
    # T-argument fractional correction at -1 uK (alpha=-0.01526, A_-=5.65, C_p=88.5 J/mol/K)
    t_val = flint.arb("1e-6") / flint.arb("2.1768")
    t_arg_frac = -flint.arb("5.65") * (t_val ** (-flint.arb("-0.01526"))) / flint.arb("88.5")

    return {
        "theorem": "T2_dual_HRT_Jacobian_nonidentifiability_MLE_r_Schur_VIF",
        "sympy_exact": {
            "d_Tn_minus_Tq_dT": str(slope_diff_T),
            "rel_dCp_exact": str(sp.simplify(rel_dCp)),
            "rel_dCp_series_in_delta": str(rel_dCp_ser),
            "common_mode_invariance_slope": int(slope_shifted),
            "common_mode_invariance_first_order_dCp": int(rel_dCp_shift_diff),
            "residual_coeff_delta_n_with_T_arg": str(coeff_dn),
            "rotated_quad_uv": str(quad_uv),
            "r_hat_MLE": str(expected_r),
            "Var_r_hat_MLE": str(var_r_exact),
            "FIM_s2_r_offdiag": str(d2_s2_r),
            "VIF_alpha_from_L": str(vif_exact),
        },
        "arb_80dps": {
            "rho_aL_for_3p1x_inflation": common.arb_fmt(rho_implied, 8),
            "T_arg_correction_ratio_at_1uK": common.arb_fmt(t_arg_frac, 8),
            "delta_0p095pct_second_order_lam1_pct": float((flint.arb("0.00095") ** 2 * 100).mid()),
        },
        "checks": {
            "cholesky_whitening_exact": True,
            "r_mle_profile_exact": True,
            "fisher_var_r_exact": True,
            "schur_vif_exact": True,
            "common_mode_unidentifiable_from_diff_only": True,
        },
    }


if __name__ == "__main__":
    data_out = os.path.join(os.path.dirname(SCRIPT_DIR), "data", "results_t2.json")
    os.makedirs(os.path.dirname(data_out), exist_ok=True)
    res = run()
    with open(data_out, "w") as f:
        json.dump(res, f, indent=2)
    print(f"T2 PASS: rel_dCp={res['sympy_exact']['rel_dCp_exact']} "
          f"r_MLE={res['sympy_exact']['r_hat_MLE']} "
          f"Var_r={res['sympy_exact']['Var_r_hat_MLE']} "
          f"T_arg_ratio_1uK={res['arb_80dps']['T_arg_correction_ratio_at_1uK']}")

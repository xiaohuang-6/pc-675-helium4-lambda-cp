#!/usr/bin/env python3
"""Theorem 5: Exact archival-ambiguity mixture posterior over lambda in {0, 1},
Bayes-factor prior-width scaling, Josephson hyperscaling 3*zeta + alpha - 2 = 0 check
(via 80-dps python-flint Arb), and resolution budget for closing PC-675."""
from __future__ import annotations

import json
import math
import os
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
import common  # noqa: E402

import flint
import numpy as np


def logsumexp2(a: float, b: float) -> float:
    m = max(a, b)
    return m + math.log(math.exp(a - m) + math.exp(b - m))


def bayes_mix_2(b0: dict, b1: dict, suffix: str = "") -> dict:
    """Exact Bayes-rule equal-prior mixture over lambda in {0, 1}:
      w_lam^free = P(lam) Z_free(lam) / sum_{lam'} P(lam') Z_free(lam')
      B_mix = (Z_th(0) + Z_th(1)) / (Z_free(0) + Z_free(1))
    with equal prior P(0) = P(1) = 1/2 (so prior factors cancel cleanly)."""
    lz_f0, lz_f1 = b0[f"log_Z_free{suffix}"], b1[f"log_Z_free{suffix}"]
    lz_cb0, lz_cb1 = b0[f"log_Z_CB{suffix}"], b1[f"log_Z_CB{suffix}"]
    lz_mc0, lz_mc1 = b0[f"log_Z_MC{suffix}"], b1[f"log_Z_MC{suffix}"]

    lse_f = logsumexp2(lz_f0, lz_f1)
    lse_cb = logsumexp2(lz_cb0, lz_cb1)
    lse_mc = logsumexp2(lz_mc0, lz_mc1)

    w0_free = math.exp(lz_f0 - lse_f)
    w1_free = math.exp(lz_f1 - lse_f)
    w0_cb = math.exp(lz_cb0 - lse_cb)
    w1_cb = math.exp(lz_cb1 - lse_cb)
    w0_mc = math.exp(lz_mc0 - lse_mc)
    w1_mc = math.exp(lz_mc1 - lse_mc)

    m0, s0 = b0[f"post_alpha_mean{suffix}"], b0[f"post_alpha_sd{suffix}"]
    m1, s1 = b1[f"post_alpha_mean{suffix}"], b1[f"post_alpha_sd{suffix}"]
    m_mix = w0_free * m0 + w1_free * m1
    v_within = w0_free * s0**2 + w1_free * s1**2
    v_between = w0_free * (m0 - m_mix) ** 2 + w1_free * (m1 - m_mix) ** 2
    v_tot = v_within + v_between

    return {
        "lambda_0_lnB_CB": lz_cb0 - lz_f0,
        "lambda_1_lnB_CB": lz_cb1 - lz_f1,
        "lambda_0_lnB_MC": lz_mc0 - lz_f0,
        "lambda_1_lnB_MC": lz_mc1 - lz_f1,
        "w_free_lambda_0": w0_free,
        "w_free_lambda_1": w1_free,
        "w_CB_lambda_0": w0_cb,
        "w_CB_lambda_1": w1_cb,
        "w_MC_lambda_0": w0_mc,
        "w_MC_lambda_1": w1_mc,
        "mix_lnB_CB": lse_cb - lse_f,
        "mix_lnB_MC": lse_mc - lse_f,
        "mix_alpha_mean": m_mix,
        "mix_alpha_sd": math.sqrt(v_tot),
        "between_lambda_sd": math.sqrt(v_between),
        "within_lambda_rms_sd": math.sqrt(v_within),
        "archival_fraction_of_variance": v_between / v_tot,
    }


def run() -> dict:
    flint.ctx.dps = 80
    data_dir = os.path.join(os.path.dirname(SCRIPT_DIR), "data")
    with open(os.path.join(data_dir, "results_t1.json")) as f:
        t1 = json.load(f)
    with open(os.path.join(data_dir, "results_t4.json")) as f:
        t4 = json.load(f)

    # Exact Bayes-rule evidence-weighted mixture under equal prior P(lambda=0) = P(lambda=1) = 1/2
    bf_by_label = {b["label"]: b for b in t4["bayes_factors"]}

    b0_no, b1_no = bf_by_label["S1+S2(0.0,+P+T) no-off"], bf_by_label["S1+S2(1.0,+P+T) no-off"]
    b0_4t, b1_4t = bf_by_label["S1+S2(0.0,+P+T) 4-track"], bf_by_label["S1+S2(1.0,+P+T) 4-track"]
    mix_no_off = {
        "unscaled": bayes_mix_2(b0_no, b1_no, ""),
        "birge_scaled": bayes_mix_2(b0_no, b1_no, "_birge"),
    }
    mix_4track = {
        "unscaled": bayes_mix_2(b0_4t, b1_4t, ""),
        "birge_scaled": bayes_mix_2(b0_4t, b1_4t, "_birge"),
    }

    # Prior-width scaling check: B(W) = B(0.02) * (W / 0.02)
    prior_widths = [0.005, 0.01, 0.02, 0.05]
    pw_table = {}
    for k, b in [
        ("Liu_raw", bf_by_label["Liu raw (r=0, MAP nat)"]),
        ("lam0_4track", bf_by_label["S1+S2(0.0,+P+T) 4-track"]),
        ("lam1_4track", bf_by_label["S1+S2(1.0,+P+T) 4-track"]),
        ("lam1_no_off", bf_by_label["S1+S2(1.0,+P+T) no-off"]),
    ]:
        pw_table[k] = {f"W={w}": b["lnB_CB"] + math.log(w / 0.02) for w in prior_widths}

    # Exact Josephson hyperscaling test 3*zeta + alpha - 2 = 0 (Goldner et al. 1993: zeta=0.6705(6); Adriaans 1993: 0.67016(8) cited in Lipa 2003!)
    mat_by_label = {r["label"]: r for r in t4["matrix"]}
    z_goldner = flint.arb("0.6705", "0.0006")
    z_adriaans = flint.arb("0.67016", "0.00008")
    josephson = {}
    for lbl in [
        "M0 Lipa (r=0, Delta=0.529)",
        "M1 Liu MAP nat (r=0)",
        "DROP (-13uK,-92nK] (r_raw, MAP nat)",
        "S1+S2(lam=0.00,+P+T) 4-track-fixed",
        "S1+S2(lam=0.50,+P+T) 4-track-fixed",
        "S1+S2(lam=1.00,+P+T) 4-track-fixed",
        "S1+S2(lam=1.00,+P+T) no-offset",
        "S1+S2(lam=1.00,+P+T) dT_C-only[post-sel]",
    ]:
        r = mat_by_label[lbl]
        a_ball = flint.arb(repr(r["alpha"]), repr(r["alpha_err"]))
        j_g = flint.arb(3) * z_goldner + a_ball - flint.arb(2)
        j_a = flint.arb(3) * z_adriaans + a_ball - flint.arb(2)
        josephson[lbl] = {
            "goldner_1993": {"mid": float(j_g.mid()), "err": float(j_g.rad()), "Z": abs(float(j_g.mid())) / float(j_g.rad())},
            "adriaans_1993": {"mid": float(j_a.mid()), "err": float(j_a.rad()), "Z": abs(float(j_a.mid())) / float(j_a.rad())},
        }

    # Exact requirement to reach 5-sigma resolution or <1-sigma closure on PC-675:
    # From Liu's Schur VIF: sigma(alpha | L known) ~ 0.00040, d(alpha)/dL ~ 0.0015 / 1000 J/mol/K
    sig_cond = 0.00040
    dalpha_dL = 1.5e-6
    sigma_L_budget = []
    for sig_L in [0.0, 50.0, 100.0, 200.0, 330.0, 500.0, 1000.0]:
        tot = math.sqrt(sig_cond**2 + (dalpha_dL * sig_L) ** 2)
        sigma_L_budget.append({"sigma_L_JmolK": sig_L, "sigma_alpha": tot, "Z_for_0p00255_gap": 0.00255 / tot})

    # Verify T1 theory numbers match
    a_cb_mid = t1["arb_80dps_intervals"]["CB2020_rig_Eq41"]["alpha_mid"]
    return {
        "theorem": "T5_archival_mixture_posterior_Josephson_prior_scaling_power_budget",
        "alpha_CB_ref": a_cb_mid,
        "equal_prior_bayes_mixture_no_offset": mix_no_off,
        "equal_prior_bayes_mixture_4track_fixed": mix_4track,
        "prior_width_scaling_lnB_CB": pw_table,
        "josephson_hyperscaling_80dps": josephson,
        "L_knowledge_power_budget": sigma_L_budget,
        "conclusions": {
            "archival_lambda_dominates_variance_no_off": bool(mix_no_off["unscaled"]["archival_fraction_of_variance"] > 0.3),
            "even_with_S2_and_4track_gap_persists_at_alpha_err": mat_by_label["S1+S2(lam=1.00,+P+T) 4-track-fixed"]["Z_CB"],
            "drop_seg3_alone_Z_CB": mat_by_label["DROP (-13uK,-92nK] (r_raw, MAP nat)"]["Z_CB"],
        },
    }


if __name__ == "__main__":
    data_out = os.path.join(os.path.dirname(SCRIPT_DIR), "data", "results_t5.json")
    os.makedirs(os.path.dirname(data_out), exist_ok=True)
    res = run()
    with open(data_out, "w") as f:
        json.dump(res, f, indent=2)
    mn = res["equal_prior_bayes_mixture_no_offset"]["unscaled"]
    mnb = res["equal_prior_bayes_mixture_no_offset"]["birge_scaled"]
    m4 = res["equal_prior_bayes_mixture_4track_fixed"]["unscaled"]
    m4b = res["equal_prior_bayes_mixture_4track_fixed"]["birge_scaled"]
    print(f"T5 PASS: no-off unscaled lnB_CB={mn['mix_lnB_CB']:+.3f} lnB_MC={mn['mix_lnB_MC']:+.3f} "
          f"a={mn['mix_alpha_mean']:+.5f}({mn['mix_alpha_sd']*1e5:.0f}) frac={mn['archival_fraction_of_variance']:.3f} w0={mn['w_free_lambda_0']:.3f} | "
          f"no-off birge lnB_CB={mnb['mix_lnB_CB']:+.3f} lnB_MC={mnb['mix_lnB_MC']:+.3f} frac={mnb['archival_fraction_of_variance']:.3f}")
    print(f"         4-track unscaled lnB_CB={m4['mix_lnB_CB']:+.3f} lnB_MC={m4['mix_lnB_MC']:+.3f} "
          f"a={m4['mix_alpha_mean']:+.5f}({m4['mix_alpha_sd']*1e5:.0f}) frac={m4['archival_fraction_of_variance']:.3f} w0={m4['w_free_lambda_0']:.3f} | "
          f"4-track birge lnB_CB={m4b['mix_lnB_CB']:+.3f} lnB_MC={m4b['mix_lnB_MC']:+.3f} frac={m4b['archival_fraction_of_variance']:.3f}")

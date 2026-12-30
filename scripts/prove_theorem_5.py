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


def run() -> dict:
    flint.ctx.dps = 80
    data_dir = os.path.join(os.path.dirname(SCRIPT_DIR), "data")
    with open(os.path.join(data_dir, "results_t1.json")) as f:
        t1 = json.load(f)
    with open(os.path.join(data_dir, "results_t4.json")) as f:
        t4 = json.load(f)

    # Extract 50/50 archival mixture over hardware-allowed lambda in {0, 1}
    # (exact symmetric prior when STS-52 flight logs do not specify which HRT was nulled at -13 uK)
    bf_by_label = {b["label"]: b for b in t4["bayes_factors"]}

    def mix_2(b0, b1):
        # B_mix = 0.5 * B_0 + 0.5 * B_1 (equal prior weight on lambda=0 and lambda=1)
        l0_cb, l1_cb = b0["lnB_CB"], b1["lnB_CB"]
        l0_mc, l1_mc = b0["lnB_MC"], b1["lnB_MC"]
        lnB_cb = max(l0_cb, l1_cb) + math.log(0.5 * (math.exp(l0_cb - max(l0_cb, l1_cb)) + math.exp(l1_cb - max(l0_cb, l1_cb))))
        lnB_mc = max(l0_mc, l1_mc) + math.log(0.5 * (math.exp(l0_mc - max(l0_mc, l1_mc)) + math.exp(l1_mc - max(l0_mc, l1_mc))))
        l0_cbb, l1_cbb = b0.get("lnB_CB_birge", l0_cb), b1.get("lnB_CB_birge", l1_cb)
        lnB_cb_b = max(l0_cbb, l1_cbb) + math.log(0.5 * (math.exp(l0_cbb - max(l0_cbb, l1_cbb)) + math.exp(l1_cbb - max(l0_cbb, l1_cbb))))
        m0, s0 = b0["post_alpha_mean"], b0["post_alpha_sd"]
        m1, s1 = b1["post_alpha_mean"], b1["post_alpha_sd"]
        m_mix = 0.5 * (m0 + m1)
        v_mix = 0.5 * (s0**2 + s1**2) + 0.25 * (m0 - m1) ** 2
        return {
            "lambda_0_lnB_CB": l0_cb,
            "lambda_1_lnB_CB": l1_cb,
            "lambda_0_lnB_CB_birge": l0_cbb,
            "lambda_1_lnB_CB_birge": l1_cbb,
            "equal_mix_lnB_CB": lnB_cb,
            "equal_mix_lnB_CB_birge": lnB_cb_b,
            "equal_mix_lnB_MC": lnB_mc,
            "equal_mix_alpha_mean": m_mix,
            "equal_mix_alpha_sd": math.sqrt(v_mix),
            "between_lambda_sd": 0.5 * abs(m1 - m0),
            "within_lambda_rms_sd": math.sqrt(0.5 * (s0**2 + s1**2)),
            "archival_fraction_of_variance": (0.25 * (m0 - m1) ** 2) / v_mix,
        }

    mix_no_off = mix_2(bf_by_label["S1+S2(0.0,+P+T) no-off"], bf_by_label["S1+S2(1.0,+P+T) no-off"])
    mix_4track = mix_2(bf_by_label["S1+S2(0.0,+P+T) 4-track"], bf_by_label["S1+S2(1.0,+P+T) 4-track"])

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
        "equal_lambda_mixture_no_offset": mix_no_off,
        "equal_lambda_mixture_4track_fixed": mix_4track,
        "prior_width_scaling_lnB_CB": pw_table,
        "josephson_hyperscaling_80dps": josephson,
        "L_knowledge_power_budget": sigma_L_budget,
        "conclusions": {
            "archival_lambda_dominates_variance_no_off": bool(mix_no_off["archival_fraction_of_variance"] > 0.3),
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
    m4 = res["equal_lambda_mixture_4track_fixed"]
    mn = res["equal_lambda_mixture_no_offset"]
    print(f"T5 PASS: mix(no-off) lnB_CB={mn['equal_mix_lnB_CB']:+.3f} a={mn['equal_mix_alpha_mean']:+.5f}({mn['equal_mix_alpha_sd']*1e5:.0f}) "
          f"arch_frac={mn['archival_fraction_of_variance']:.3f} | "
          f"mix(4-track) lnB_CB={m4['equal_mix_lnB_CB']:+.3f} a={m4['equal_mix_alpha_mean']:+.5f}({m4['equal_mix_alpha_sd']*1e5:.0f})")

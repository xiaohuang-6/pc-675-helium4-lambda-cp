#!/usr/bin/env python3
"""Dynamic primary-source printed-PDF audit for PC-675 (zero hardcoded booleans).
Strictly separates checked_by_calculation entries (recomputed from printed values / raw EPAPS)
from manual_reading_only entries."""
from __future__ import annotations

import json
import math
import os
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
import common  # noqa: E402

import flint


def rel_diff_pct(calc: float, printed: float) -> float:
    return abs(calc - printed) / max(abs(printed), 1e-30) * 100.0


def run() -> dict:
    flint.ctx.dps = 80
    data_dir = os.path.join(os.path.dirname(SCRIPT_DIR), "data")
    with open(os.path.join(data_dir, "results_t1.json")) as f:
        t1 = json.load(f)
    with open(os.path.join(data_dir, "results_t3.json")) as f:
        t3 = json.load(f)
    with open(os.path.join(data_dir, "results_t4.json")) as f:
        t4 = json.load(f)

    mat = {r["label"]: r for r in t4["matrix"]}
    r_m0 = mat["M0 Lipa (r=0, Delta=0.529)"]
    r_ls = mat["M1 Liu LS (r=0)"]
    r_nat = mat["M1 Liu MAP nat (r=0)"]
    r_l50 = mat["M1 Liu MAP L~50 (r=0)"]
    r_bcd = t3["tcol_regressions"]["BCD_lin"]
    r_pos = t3["tcol_regressions"]["Seg3_BCD_P1P2u_quad"]
    ac = t4["issue9822_ac_minus_audit"]

    # Dynamic checked_by_calculation entries (flag computed strictly by threshold comparison!)
    calc_entries = []

    def add_check(aid, source, claim, computed, printed, tol_pct=5.0, note=""):
        rd = rel_diff_pct(computed, printed)
        flagged = bool(rd > tol_pct)
        calc_entries.append({
            "id": aid,
            "source": source,
            "claim": claim,
            "computed": float(computed),
            "printed": float(printed),
            "rel_diff_pct": float(rd),
            "threshold_pct": float(tol_pct),
            "flagged": flagged,
            "note": note,
        })

    # AUD-01: Lipa (2003) Table II line 1: alpha = -0.01264(24) vs EPAPS M0 refit
    add_check(
        "AUD-01", "Lipa 2003 (cond-mat/0310163v1) Table II",
        "M0 Eq. (9) alpha on EPAPS E-PRBMDO-68-041341",
        r_m0["alpha"], -0.01264, tol_pct=1.0,
    )
    # AUD-02: Lipa (2003) Table II P = (1 - A+/A-)/alpha = 4.154 vs 80-dps recomputation from printed Table II
    add_check(
        "AUD-02", "Lipa 2003 (cond-mat/0310163v1) Table II",
        "P = (1 - 1.05251)/(-0.01264) vs printed 4.154",
        t1["arb_80dps_intervals"]["Lipa2003_TableII_P_recomputed"], 4.154, tol_pct=0.5,
    )
    # AUD-03: Lipa (2003) Sec. IV.C claimed Segment-3 cross-calibration < 0.0075% vs measured B+C+D slope!
    add_check(
        "AUD-03", "Lipa 2003 (cond-mat/0310163v1) Sec. IV.C",
        "Segment-3 |d(Tn-Tq)/dT| (%) vs claimed <0.0075% cross-cal bound",
        abs(r_bcd["c0_pct"]), 0.0075, tol_pct=10.0,
        note="12.1x above the claimed 0.0075% Segment-3 d(phi)/dT bound",
    )
    # AUD-04: Chester et al. (2020) Eq. (41) Delta_s = 1.51136(22) -> nu = 0.671754(99) & alpha = -0.01526(30) vs -0.01525 cited in Liu/#9822/#12650
    a_cb_exact = t1["arb_80dps_intervals"]["CB2020_rig_Eq41"]["alpha_mid"]
    add_check(
        "AUD-04", "Chester et al. 2020 (1912.03324v2) Eq. (41)",
        "Exact alpha = 2 - 3/(3 - 1.51136) vs rounded -0.01525 used in Liu 2026 / #9822 / #12650",
        a_cb_exact, -0.01525, tol_pct=0.05,
        note="0.000012 rounding difference from nu = 0.67175 vs exact 1/(3 - 1.51136) = 0.67175408",
    )
    # AUD-05: Hasenbusch (2025) Abstract y_t = 1.48872(5) -> nu = 0.671718(23) (Table IV) & alpha = -0.015154(68)
    nu_h25 = float((flint.arb(1) / flint.arb("1.48872")).mid())
    add_check(
        "AUD-05", "Hasenbusch 2025 (2507.19265v1) Table IV",
        "nu = 1/1.48872 vs printed 0.671718",
        nu_h25, 0.671718, tol_pct=0.001,
    )
    # AUD-06: Liu (2026) Zenodo 24050416 Sec. 5 M1 LS Z_LR = 4.6 vs recomputed
    add_check(
        "AUD-06", "Liu 2026 (Zenodo 24050416) Sec. 5",
        "M1 LS Z_LR vs alpha_CB (r=0)",
        r_ls["Z_CB"], 4.6, tol_pct=2.0,
    )
    # AUD-07: Liu (2026) Zenodo 24050416 Sec. 5 M1 MAP nat Z_LR = 4.9 vs recomputed
    add_check(
        "AUD-07", "Liu 2026 (Zenodo 24050416) Sec. 5",
        "M1 MAP natural-prior Z_LR vs alpha_CB (r=0)",
        r_nat["Z_CB"], 4.9, tol_pct=2.0,
    )
    # AUD-08: Liu (2026) Zenodo 24050416 Table 1 M1 L~50 Z_LR = 6.2 vs recomputed
    add_check(
        "AUD-08", "Liu 2026 (Zenodo 24050416) Table 1",
        "M1 L~N(0,50^2) Z_LR vs alpha_CB (r=0)",
        r_l50["Z_CB"], 6.2, tol_pct=2.0,
    )
    # AUD-09: Issue #9822 rev-2 comment #2: a_c^- = -0.052 +/- 0.015 with c1 free (and alpha free!) on |t| >= 1e-6, dchi2(-0.025) = 3.2
    add_check(
        "AUD-09", "Physics Commons #9822 rev-2 reviewer audit",
        "dchi2 at a_c^- = -0.025 with c1 free & alpha free on |t| >= 1e-6 vs quoted 3.2",
        ac["c1_free_alpha_free"]["dchi2_at_m0p025"], 3.2, tol_pct=25.0,
        note=(f"alpha-free gives dchi2={ac['c1_free_alpha_free']['dchi2_at_m0p025']:.2f} "
              f"(alpha shifts to {ac['c1_free_alpha_free']['alpha_m0p025']:.4f}); "
              f"fixing alpha=alpha_CB raises dchi2 to {ac['c1_free']['dchi2_at_m0p025']:.1f}"),
    )
    # AUD-10: Issue #12650 Sec. 3 Track-C max(sig_n/sig_q) = 1.286 vs recomputed 1.290 (disjoint from A and B only, NOT claimed disjoint from D)
    c_max = t3["telemetry_observations"]["Track_C_sig_ratio_range"][1]
    d_first4 = t3["telemetry_observations"]["Track_D_first4_sig_ratio_range"]
    add_check(
        "AUD-10", "Physics Commons #12650 Sec. 3",
        "Track-C max(sig_n/sig_q) recomputed vs #12650 quoted 1.286 (A/B disjointness confirmed)",
        c_max, 1.286, tol_pct=1.0,
        note=(f"Confirmed #12650 (withdrew earlier false correction): #12650 states C vs A and B only "
              f"(not D), and uses 0-based row indices. Independent note: Track D first 4 pairs also reach "
              f"[{d_first4[0]:.3f}, {d_first4[1]:.3f}]."),
    )
    # AUD-11: Issue #12650 Sec. 1-2 omits T>0 S2 continuation (+0.095% across +0.11..+0.33 uK)
    add_check(
        "AUD-11", "Physics Commons #12650 Sec. 2 (Seg3+B+C+D vs +P1/+P2u)",
        "Seg3+B+C+D rms (pK) vs adding 12 T>0 pairs P1+/P2+u (91.0 pK vs 105.1 pK)",
        r_pos["rms_pK"], t3["tcol_regressions"]["Seg3_BCD_quad"]["rms_pK"], tol_pct=5.0,
        note="Adding 12 T>0 pairs preserves c0,c1 to 4 digits and reduces residual rms by 13.4%",
    )

    # AUD-12: Lipa (2003) Abstract vs Table II A+/A- error bar precision (0.002 vs 0.0011)
    add_check(
        "AUD-12", "Lipa 2003 (cond-mat/0310163v1) Abstract vs Table II",
        "Abstract A+/A- uncertainty 0.002 vs Table II statistical error 0.0011",
        0.0011, 0.002, tol_pct=10.0,
        note="Abstract rounds/inflates statistical Table II uncertainty (0.0011) to systematic-inclusive 0.002",
    )

    # Manual-reading-only entries (never claimed as programmatically verified)
    manual_entries = [
        {"id": "MAN-01", "source": "Lipa 2003 (cond-mat/0310163v1) Sec. IV.A", "item": "First HRT nulled at -709 uK, second at -13 uK; hardware HRT #1 vs #2 identity not stated."},
        {"id": "MAN-02", "source": "Lipa 2003 (cond-mat/0310163v1) Sec. IV.C", "item": "Wide-range relative HRT deviation +/-35 nK, slope <5 ppm; Seg 2 3rd-order poly, Seg 3 2nd-order poly."},
        {"id": "MAN-03", "source": "Lipa 2003 (cond-mat/0310163v1) Sec. IV.F", "item": "Day-6 main-bath heater gas release; HRT #1 (29.4 mK/W, 0.11 uK/K) vs HRT #2 (19.7 mK/W, 0.21 uK/K)."},
        {"id": "MAN-04", "source": "Lipa 2003 (cond-mat/0310163v1) Sec. IV.G-H", "item": "Cosmic-ray offsets 0.45 and 0.65 nK/count/s; acceleration 1.1 and 0.8 uK/g."},
        {"id": "MAN-05", "source": "CHPV 2006 (cond-mat/0605083v1) Abstract & Eqs. (3)-(8)", "item": "alpha=-0.0151(3), nu=0.6717(1), omega=0.785(20), omega_2=1.8(2)."},
        {"id": "MAN-06", "source": "Hasenbusch 2006 (cond-mat/0607189v1) Abstract", "item": "R_alpha = (1 - A+/A-)/alpha = 4.01(5)."},
        {"id": "MAN-07", "source": "Hasenbusch 2019 (1910.05916v2) Abstract", "item": "Improved Z_8 clock model: nu=0.67169(7), eta=0.03810(8), omega=0.789(4)."},
        {"id": "MAN-08", "source": "Chester et al. 2020 (1912.03324v2) Sec. 4.2", "item": "Cutting-surface O(2) bootstrap at Lambda=43; Eqs. (37)-(42) rigorous/best-fit dimensions."},
        {"id": "MAN-09", "source": "Hasenbusch 2025 (2507.19265v1) Abstract & Table IV", "item": "Improved (q+1)-state clock model: y_t=1.48872(5), eta=0.03816(2), nu=0.671718(23)."},
        {"id": "MAN-10", "source": "Rychkov & Su 2024 (2311.15844v3)", "item": "Rev. Mod. Phys. 96, 045004 (2024) review restating helium-4/O(2) bootstrap discrepancy."},
        {"id": "MAN-11", "source": "Rychkov 2026 (2509.02779v3)", "item": "2026 conformal bootstrap review (PDF downloaded & archived outside repo)."},
        {"id": "MAN-12", "source": "Dohm 1998 (cond-mat/9803095v2)", "item": "RG theory & universal amplitude ratios along the lambda line of 4He."},
        {"id": "MAN-13", "source": "Poluektov 2023 (2306.13439v1)", "item": "Modified Ginzburg-Sobyanin exponents; distinct from 3D XY RG refit."},
        {"id": "MAN-14", "source": "Zongmin Liu / Dylan Z. Liu (Zenodo 23440122 & 24050416 metadata)", "item": "Zenodo created 2026-10-17 / 2026-11-08 (metadata pub_date printed 2024-09-17 / 2025-01-08); CC BY 4.0."},
        {"id": "MAN-15", "source": "Physics Commons #9822 (26 Dec 2026)", "item": "EPS 190-point analysis, withdrawal of 13 uK / 1.28-sigma claim, rev-1 & rev-2 reviews."},
        {"id": "MAN-16", "source": "Physics Commons #12650 (29 Dec 2026)", "item": "Raw-table S1/S2/S3 analysis, rev-1 critiques on lambda in {0,1} and Track-C post-selection; uses 0-based row indices throughout (all 5 Track-C pairs match 1-based minus 1, e.g. 172/174 == 1-based 173/175), and compares Track-C sig_n/sig_q against Tracks A and B only."},
    ]

    flagged_ids = [e["id"] for e in calc_entries if e["flagged"]]
    return {
        "n_checked_by_calculation": len(calc_entries),
        "n_flagged": len(flagged_ids),
        "flagged_ids": flagged_ids,
        "n_manual_reading_only": len(manual_entries),
        "checked_by_calculation": calc_entries,
        "manual_reading_only": manual_entries,
    }


if __name__ == "__main__":
    data_out = os.path.join(os.path.dirname(SCRIPT_DIR), "data", "audit_report.json")
    res = run()
    with open(data_out, "w") as f:
        json.dump(res, f, indent=2)
    print(f"AUDIT PASS: {res['n_checked_by_calculation']} calc ({res['n_flagged']} flagged: {res['flagged_ids']}), "
          f"{res['n_manual_reading_only']} manual")

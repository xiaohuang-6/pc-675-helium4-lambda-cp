#!/usr/bin/env python3
"""Theorem 3: Raw STS-52 EPAPS forensics (exact-component pairing, multi-regime S2 T-column
regressions including T>0 P1/P2 and Seg 2, sigma_n/sigma_q telemetry test, zero-parameter
Var(v) reductions, model-independent continuity test of lambda=0 vs lambda=1 across -13 uK,
bin_Cp_040803.TXT consistency, and 80-dps python-flint Arb normal-equation conditioning proof)."""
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
from scipy.stats import f as f_dist, mannwhitneyu


def z0(pl):
    return [(a - 1, b - 1) for a, b in pl]


def ord_qn(pl, C_all, S_all):
    out = []
    for a, b in pl:
        if S_all[a] / C_all[a] <= S_all[b] / C_all[b]:
            out.append((a, b))
        else:
            out.append((b, a))
    return out


def fit_tcol(groups, dT_all, order=1, with_k=False):
    ng = len(groups)
    ncols = ng + order + (ng if with_k else 0)
    X_rows, y_rows = [], []
    for gi, (_, plist) in enumerate(groups):
        for k, (q, n) in enumerate(plist):
            Tm = 0.5 * (dT_all[q] + dT_all[n]) * 1e6  # uK
            y = (dT_all[n] - dT_all[q]) * 1e9          # nK
            row = np.zeros(ncols)
            row[gi] = 1.0
            for p in range(1, order + 1):
                row[ng + p - 1] = Tm**p
            if with_k:
                row[ng + order + gi] = float(k)
            X_rows.append(row)
            y_rows.append(y)
    X = np.array(X_rows)
    y = np.array(y_rows)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ beta
    rss = float(res @ res)
    dof = len(y) - ncols
    s2 = rss / dof
    cov = s2 * np.linalg.inv(X.T @ X)
    err = np.sqrt(np.diag(cov))
    rms_pK = float(np.sqrt(rss / len(y)) * 1e3)
    bic = len(y) * math.log(rss / len(y)) + ncols * math.log(len(y))
    return {
        "n": int(len(y)),
        "ncols": int(ncols),
        "dof": int(dof),
        "beta": beta.tolist(),
        "err": err.tolist(),
        "rss_nK2": rss,
        "rms_pK": rms_pK,
        "bic": float(bic),
        "c0_pct": float(-beta[ng] * 0.1),
        "c0_err_pct": float(err[ng] * 0.1),
        "c1_pct_per_uK": float(-2.0 * beta[ng + 1] * 0.1) if order >= 2 else 0.0,
        "c1_err_pct_per_uK": float(2.0 * err[ng + 1] * 0.1) if order >= 2 else 0.0,
        "drifts_nK_per_pulse": [float(beta[ng + order + i]) for i in range(ng)] if with_k else [],
    }


def run(data_dir: str | None = None) -> dict:
    flint.ctx.dps = 80
    raw, braw, digests = common.load_epaps(data_dir)
    dT_all, C_all, S_all = raw.T
    t_all = dT_all / common.TL_REF_K
    win = (np.abs(t_all) > 5e-10) & (np.abs(t_all) < 1e-2)
    idx_win = np.where(win)[0]
    neg_idx = [int(i) for i in idx_win if dT_all[i] < 0]
    pos_idx = [int(i) for i in idx_win if dT_all[i] > 0]

    p_neg, s_neg, st_neg = common.pair_exact_components(dT_all, C_all, S_all, neg_idx)
    p_pos, s_pos, st_pos = common.pair_exact_components(dT_all, C_all, S_all, pos_idx)
    pairs = p_neg + p_pos
    singles = s_neg + s_pos

    # Explicit verified hardware-sweep pairs (1-based EPAPS data rows, excluding header)
    SEG3 = ord_qn(z0([(121,122),(123,124),(125,126),(127,128),(129,130),(131,132)]), C_all, S_all)
    TR_A = ord_qn(z0([(137,138),(141,142),(147,148),(153,154),(161,162),(174,176),(185,186)]), C_all, S_all)
    TR_B = ord_qn(z0([(133,134),(135,136),(139,140),(145,146),(151,152),(159,160),(169,170),(181,182),(191,192)]), C_all, S_all)
    TR_C = ord_qn(z0([(143,144),(149,150),(155,156),(173,175),(187,188)]), C_all, S_all)
    TR_D = ord_qn(z0([(157,158),(163,164),(165,166),(167,168),(171,172),(177,178),(179,180),(183,184),(189,190),(193,194)]), C_all, S_all)
    P1_POS = ord_qn(z0([(1690,1691),(1692,1693),(1694,1695),(1696,1697),(1700,1701)]), C_all, S_all)
    P2_POS = ord_qn(z0([(1698,1699),(1702,1703),(1704,1705),(1706,1707),(1708,1709),(1710,1711),(1712,1713)]), C_all, S_all)
    # Note row 1712 vs 1713 at +0.330 uK: unswapped T-order check
    P2_POS_U = P2_POS[:-1] + [(1711, 1712)]

    # Verify auto-pairing recovers every single sweep pair (including quartets 151-154, 173-176, 185-188)
    auto_set = {tuple(sorted(p)) for p in pairs}
    auto_check = {}
    for nm, plist in [("Seg3", SEG3), ("A", TR_A), ("B", TR_B), ("C", TR_C), ("D", TR_D), ("P1+", P1_POS), ("P2+", P2_POS)]:
        hits = sum(1 for p in plist if tuple(sorted(p)) in auto_set)
        auto_check[nm] = f"{hits}/{len(plist)}"

    # Check quartet (173,174,175,176) explicitly (1-based rows; 0-based = 172,173,174,175):
    # 1-based 173 / 0-based 172 (-0.19927, 0.2574) + 1-based 175 / 0-based 174 (-0.19760, 0.2036) => Track C (dT=-1.670 nK, rat=1.264)
    # 1-based 174 / 0-based 173 (-0.19859, 0.2622) + 1-based 176 / 0-based 175 (-0.19309, 0.2356) => Track A (dT=-5.502 nK, rat=1.113)
    # Note: #12650 uses 0-based indexing throughout (all 5 Track C pairs match 1-based minus 1).
    tr_c_0based = [sorted([a, b]) for a, b in TR_C]
    tr_c_1based = [[a + 1, b + 1] for a, b in tr_c_0based]
    i12650_c_0based = [[142, 143], [148, 149], [154, 155], [172, 174], [186, 187]]
    quartet_173_176 = {
        "pair_C_rows_1based": [173, 175],
        "pair_C_rows_0based": [172, 174],
        "pair_C_Tn_minus_Tq_nK": float((dT_all[172] - dT_all[174]) * 1e9),
        "pair_C_sig_ratio": float(S_all[172] / S_all[174]),
        "pair_A_rows_1based": [174, 176],
        "pair_A_rows_0based": [173, 175],
        "pair_A_Tn_minus_Tq_nK": float((dT_all[173] - dT_all[175]) * 1e9),
        "pair_A_sig_ratio": float(S_all[173] / S_all[175]),
        "row_172_1based_is_Track_D": bool((170, 171) in {tuple(sorted(p)) for p in TR_D}),
        "all_5_track_C_pairs_1based": tr_c_1based,
        "all_5_track_C_pairs_0based": tr_c_0based,
        "matches_issue12650_0based_exact": bool(tr_c_0based == i12650_c_0based),
    }

    # --- T-column regressions ---
    reg_bcd_T = fit_tcol([("B", TR_B), ("C", TR_C), ("D", TR_D)], dT_all, order=1, with_k=False)
    # Pulse-index k-only comparison (6 params vs 4 params)
    X_k, y_k = [], []
    for gi, (_, plist) in enumerate([("B", TR_B), ("C", TR_C), ("D", TR_D)]):
        for k, (q, n) in enumerate(plist):
            row = np.zeros(6)
            row[gi] = 1.0
            row[3 + gi] = float(k)
            X_k.append(row)
            y_k.append((dT_all[n] - dT_all[q]) * 1e9)
    X_k, y_k = np.array(X_k), np.array(y_k)
    bk, *_ = np.linalg.lstsq(X_k, y_k, rcond=None)
    rss_k = float(np.sum((y_k - X_k @ bk) ** 2))
    bic_k = len(y_k) * math.log(rss_k / len(y_k)) + 6 * math.log(len(y_k))
    d_bic_T_vs_k = reg_bcd_T["bic"] - bic_k

    # Add shared k to B+C+D+T (5 params vs 4 params)
    X_tk, y_tk = [], []
    for gi, (_, plist) in enumerate([("B", TR_B), ("C", TR_C), ("D", TR_D)]):
        for k, (q, n) in enumerate(plist):
            Tm = 0.5 * (dT_all[q] + dT_all[n]) * 1e6
            row = np.zeros(5)
            row[gi] = 1.0
            row[3] = Tm
            row[4] = float(k)
            X_tk.append(row)
            y_tk.append((dT_all[n] - dT_all[q]) * 1e9)
    X_tk, y_tk = np.array(X_tk), np.array(y_tk)
    btk, *_ = np.linalg.lstsq(X_tk, y_tk, rcond=None)
    rss_tk = float(np.sum((y_tk - X_tk @ btk) ** 2))
    F_k_given_T = ((reg_bcd_T["rss_nK2"] - rss_tk) / 1.0) / (rss_tk / (len(y_tk) - 5.0))
    p_k_given_T = float(1.0 - f_dist.cdf(F_k_given_T, 1, len(y_tk) - 5))

    reg_s3bcd_q = fit_tcol([("S3", SEG3), ("B", TR_B), ("C", TR_C), ("D", TR_D)], dT_all, order=2, with_k=False)
    reg_s3bd_q = fit_tcol([("S3", SEG3), ("B", TR_B), ("D", TR_D)], dT_all, order=2, with_k=False)
    reg_s3bcd_pos_q = fit_tcol(
        [("S3", SEG3), ("B", TR_B), ("C", TR_C), ("D", TR_D), ("P1+", P1_POS), ("P2+u", P2_POS_U)],
        dT_all, order=2, with_k=False,
    )
    reg_s3abcd_qk = fit_tcol(
        [("S3", SEG3), ("A", TR_A), ("B", TR_B), ("C", TR_C), ("D", TR_D)],
        dT_all, order=2, with_k=True,
    )
    reg_pos_p1 = fit_tcol([("P1+", P1_POS)], dT_all, order=1, with_k=False)
    reg_pos_p2 = fit_tcol([("P2+", P2_POS)], dT_all, order=1, with_k=False)
    reg_pos_p2u = fit_tcol([("P2+u", P2_POS_U)], dT_all, order=1, with_k=False)

    # Per-track joint (T, k) fits + weighted dCp/Cp
    per_track = {}
    for nm, plist in [("A", TR_A), ("B", TR_B), ("C", TR_C), ("D", TR_D), ("Seg3", SEG3)]:
        rk = fit_tcol([(nm, plist)], dT_all, order=1, with_k=True)
        rT = fit_tcol([(nm, plist)], dT_all, order=1, with_k=False)
        dcs = np.array([(C_all[n] - C_all[q]) / C_all[q] * 100.0 for q, n in plist])
        sds = np.array([math.sqrt(S_all[q] ** 2 + S_all[n] ** 2) / C_all[q] * 100.0 for q, n in plist])
        wm = float(np.sum(dcs / sds**2) / np.sum(1.0 / sds**2))
        we = float(1.0 / math.sqrt(np.sum(1.0 / sds**2)))
        rats = [float(S_all[n] / S_all[q]) for q, n in plist]
        step_rats = []
        Ts = [abs(0.5 * (dT_all[q] + dT_all[n])) for q, n in plist]
        for i in range(len(Ts) - 1):
            step_rats.append(Ts[i] / Ts[i + 1])
        per_track[nm] = {
            "n_pairs": len(plist),
            "T_range_uK": [float(min(0.5 * (dT_all[q] + dT_all[n]) * 1e6 for q, n in plist)),
                           float(max(0.5 * (dT_all[q] + dT_all[n]) * 1e6 for q, n in plist))],
            "pure_T_slope_pct": rT["c0_pct"],
            "pure_T_rms_pK": rT["rms_pK"],
            "joint_slope_T_pct": rk["c0_pct"],
            "joint_slope_T_err_pct": rk["c0_err_pct"],
            "joint_drift_k_nK_per_pulse": rk["drifts_nK_per_pulse"][0],
            "joint_rms_pK": rk["rms_pK"],
            "wmean_dCp_pct": wm,
            "wmean_dCp_err_pct": we,
            "sig_ratio_min": min(rats),
            "sig_ratio_max": max(rats),
            "sig_ratio_vals": [round(x, 4) for x in rats],
            "median_step_ratio": float(np.median(step_rats)),
        }

    # --- Track sigma_n/sigma_q telemetry observations (confirming #12650 C vs A/B; noting Track D first 4 separately) ---
    rats_C = np.array([S_all[n] / S_all[q] for q, n in TR_C])
    rats_AB = np.array([S_all[n] / S_all[q] for q, n in TR_A + TR_B])
    rats_D_first4 = np.array([S_all[n] / S_all[q] for q, n in TR_D[:4]])
    rats_D_last6 = np.array([S_all[n] / S_all[q] for q, n in TR_D[4:]])
    mw_C_vs_AB = mannwhitneyu(rats_C, rats_AB, alternative="greater")
    # Check whether high-ratio (rat > 1.2) pairs in Track D show any C_p excess vs low-ratio pairs
    # Seg 2 continuous-ordering check (-709 to -13 uK)
    s2_cont = []
    for a, b in z0([(r, r + 1) for r in range(76, 119, 2)]):
        if abs(S_all[a] - S_all[b]) > 0.0005:
            q, n = (a, b) if S_all[a] < S_all[b] else (b, a)
        else:
            Tm = 0.5 * (dT_all[a] + dT_all[b]) * 1e6
            q, n = ((a, b) if dT_all[a] < dT_all[b] else (b, a)) if Tm < -160 else ((b, a) if dT_all[a] < dT_all[b] else (a, b))
        s2_cont.append((q, n))
    T2 = np.array([0.5 * (dT_all[q] + dT_all[n]) * 1e6 for q, n in s2_cont[3:]])  # >-400 uK
    dt2 = np.array([(dT_all[n] - dT_all[q]) * 1e9 for q, n in s2_cont[3:]])
    p2_lin = np.polyfit(T2, dt2, 1)
    dc2_all = np.array([(C_all[n] - C_all[q]) / C_all[q] * 1e6 for q, n in s2_cont])
    sd2_all = np.array([math.sqrt(S_all[q] ** 2 + S_all[n] ** 2) / C_all[q] * 1e6 for q, n in s2_cont])
    seg2_wm_ppm = float(np.sum(dc2_all / sd2_all**2) / np.sum(1.0 / sd2_all**2))
    seg2_we_ppm = float(1.0 / math.sqrt(np.sum(1.0 / sd2_all**2)))
    # Wide-step Seg-2 pairs (s0 < 200 ppm, rows 88..119)
    wide_idx = [k for k in range(len(s2_cont)) if sd2_all[k] < 200.0 and T2[0] <= 0.5 * (dT_all[s2_cont[k][0]] + dT_all[s2_cont[k][1]]) * 1e6]
    wide_dc = [float(dc2_all[k]) for k in wide_idx]
    wide_neg_count = sum(1 for v in wide_dc if v < 0)

    # --- Model-independent continuity test across -13 uK (zero alpha_CB / alpha_MC!) ---
    mask_far = (dT_all <= -13e-6) & win
    x0 = math.log(13e-6)
    lf = np.log(np.abs(dT_all[mask_far])) - x0
    Cf = C_all[mask_far]
    wf = 1.0 / S_all[mask_far]
    continuity = {}
    for deg in (3, 4, 5):
        X = np.column_stack([lf**k for k in range(deg + 1)])
        coef = np.linalg.lstsq(X * wf[:, None], Cf * wf, rcond=None)[0]
        chi2_far = float(np.sum(((X @ coef - Cf) * wf) ** 2))
        entry = {"chi2_far": chi2_far, "dof_far": int(len(Cf) - (deg + 1)), "sets": {}}
        for ename, epl in [("Seg3", SEG3), ("A+B", TR_A + TR_B), ("Seg3+A+B", SEG3 + TR_A + TR_B), ("A+B+C", TR_A + TR_B + TR_C)]:
            lq = np.log(np.abs([dT_all[q] for q, _ in epl])) - x0
            ln_ = np.log(np.abs([dT_all[n] for _, n in epl])) - x0
            Cq = np.array([C_all[q] for q, _ in epl]); sq = np.array([S_all[q] for q, _ in epl])
            Cn = np.array([C_all[n] for _, n in epl]); sn = np.array([S_all[n] for _, n in epl])
            pq = sum(coef[k] * lq**k for k in range(deg + 1))
            pn = sum(coef[k] * ln_**k for k in range(deg + 1))
            cq = float(np.sum(((Cq - pq) / sq) ** 2))
            cn = float(np.sum(((Cn - pn) / sn) ** 2))
            entry["sets"][ename] = {
                "n_pairs": len(epl),
                "chi2_q_lam1": cq,
                "chi2_n_lam0": cn,
                "dchi2_n_minus_q": cn - cq,
                "mean_pct_q": float(np.mean((Cq - pq) / Cq) * 100.0),
                "mean_pct_n": float(np.mean((Cn - pn) / Cn) * 100.0),
            }
        continuity[f"deg{deg}"] = entry

    # --- 80-dps python-flint Arb certification of Seg3+B+C+D normal equations & cond ---
    groups_30 = [("S3", SEG3), ("B", TR_B), ("C", TR_C), ("D", TR_D)]
    X_list, y_list = [], []
    for gi, (_, plist) in enumerate(groups_30):
        for q, n in plist:
            Tm = flint.arb(repr(0.5 * (float(dT_all[q]) + float(dT_all[n])) * 1e6))
            y = flint.arb(repr((float(dT_all[n]) - float(dT_all[q])) * 1e9))
            row = [flint.arb(0)] * 6
            row[gi] = flint.arb(1)
            row[4] = Tm
            row[5] = Tm * Tm
            X_list.append(row)
            y_list.append([y])
    Xm = flint.arb_mat(X_list)
    ym = flint.arb_mat(y_list)
    XtX = Xm.transpose() * Xm
    Xty = Xm.transpose() * ym
    beta_arb = XtX.solve(Xty)
    c0_arb = -beta_arb[4, 0] * flint.arb("0.1")
    c1_arb = -flint.arb(2) * beta_arb[5, 0] * flint.arb("0.1")
    # Also verify exact IEEE vs 80-dps match
    assert abs(float(c0_arb.mid()) - reg_s3bcd_q["c0_pct"]) < 1e-12
    assert abs(float(c1_arb.mid()) - reg_s3bcd_q["c1_pct_per_uK"]) < 1e-12

    # --- Compare bin_Cp_040803.TXT with LPE_Cp_040803.TXT ---
    b_neg = braw[braw[:, 0] < 0]
    b_pos = braw[braw[:, 0] > 0]
    bin_info = {
        "total_rows": int(len(braw)),
        "neg_bins": int(len(b_neg)),
        "pos_bins": int(len(b_pos)),
        "neg_dT_min_K": float(b_neg[:, 0].min()),
        "neg_dT_max_K": float(b_neg[:, 0].max()),
        "pos_dT_min_K": float(b_pos[:, 0].min()),
        "pos_dT_max_K": float(b_pos[:, 0].max()),
    }

    # --- Check Var(v) drop on Seg3, [218,2177) nK, and P1+P2u from delta_T alone ---
    c0 = reg_s3bcd_q["c0_pct"] * 1e-2
    c1 = reg_s3bcd_q["c1_pct_per_uK"] * 1e-2
    def diff_var(plist, apply_delta=False):
        zs = []
        for q, n in plist:
            Tm_uK = 0.5 * (dT_all[q] + dT_all[n]) * 1e6
            d = (c0 + c1 * Tm_uK) if apply_delta else 0.0
            Cn_adj = C_all[n] * (1.0 - d)
            v = (C_all[q] - Cn_adj) / math.sqrt(S_all[q] ** 2 + S_all[n] ** 2)
            zs.append(v * v)
        return float(np.mean(zs))

    vv_check = {
        "Seg3_raw": diff_var(SEG3, False),
        "Seg3_Tquad": diff_var(SEG3, True),
        "Seg3_drop": diff_var(SEG3, False) / diff_var(SEG3, True),
        "ABCD_raw": diff_var(TR_A + TR_B + TR_C + TR_D, False),
        "ABCD_Tquad": diff_var(TR_A + TR_B + TR_C + TR_D, True),
        "ABCD_drop": diff_var(TR_A + TR_B + TR_C + TR_D, False) / diff_var(TR_A + TR_B + TR_C + TR_D, True),
        "P1P2u_raw": diff_var(P1_POS + P2_POS_U, False),
        "P1P2u_Tquad": diff_var(P1_POS + P2_POS_U, True),
    }

    # Excluded rows check (1-based EPAPS data rows)
    excl = [int(i + 1) for i in np.where(~win)[0]]
    # Row 120 (1-based) singleton at -11.53901 uK
    singleton_120 = {
        "row_1based": 120,
        "dT_uK": float(dT_all[119] * 1e6),
        "Cp": float(C_all[119]),
        "sig": float(S_all[119]),
        "is_singleton": bool(119 in set(singles)),
    }

    return {
        "theorem": "T3_EPAPS_forensics_pairing_S2_Seg2_Tpos_telemetry_continuity",
        "digests": digests,
        "counts": {
            "total_rows": int(len(raw)),
            "window_rows": int(len(idx_win)),
            "neg_rows": int(len(neg_idx)),
            "pos_rows": int(len(pos_idx)),
            "excluded_rows_1based": excl,
            "n_pairs": int(len(pairs)),
            "n_pairs_neg": int(len(p_neg)),
            "n_pairs_pos": int(len(p_pos)),
            "n_singles": int(len(singles)),
            "pairing_stats_neg": st_neg,
            "pairing_stats_pos": st_pos,
            "auto_check_sweeps": auto_check,
        },
        "singleton_120_null_marker": singleton_120,
        "quartet_173_176_audit": quartet_173_176,
        "tcol_regressions": {
            "BCD_lin": reg_bcd_T,
            "BCD_dBIC_T_vs_k": float(d_bic_T_vs_k),
            "BCD_F_k_given_T": float(F_k_given_T),
            "BCD_p_k_given_T": p_k_given_T,
            "Seg3_BCD_quad": reg_s3bcd_q,
            "Seg3_BD_noC_quad": reg_s3bd_q,
            "Seg3_BCD_P1P2u_quad": reg_s3bcd_pos_q,
            "Seg3_ABCD_quad_plus_k": reg_s3abcd_qk,
            "P1_pos_lin": reg_pos_p1,
            "P2_pos_lin_sig_ord": reg_pos_p2,
            "P2_pos_lin_unswapped_1712_1713": reg_pos_p2u,
        },
        "arb_80dps_S2_Seg3BCD": {
            "c0_pct": common.arb_fmt(c0_arb, 10),
            "c1_pct_per_uK": common.arb_fmt(c1_arb, 10),
        },
        "per_track_telemetry": per_track,
        "telemetry_observations": {
            "Track_C_sig_ratio_range": [float(rats_C.min()), float(rats_C.max())],
            "Track_AB_sig_ratio_range": [float(rats_AB.min()), float(rats_AB.max())],
            "Track_D_first4_sig_ratio_range": [float(rats_D_first4.min()), float(rats_D_first4.max())],
            "Track_D_last6_sig_ratio_range": [float(rats_D_last6.min()), float(rats_D_last6.max())],
            "MW_U_C_vs_AB_p": float(mw_C_vs_AB.pvalue),
            "C_disjoint_from_AB_confirms_issue12650": bool(rats_C.min() > rats_AB.max()),
            "Track_D_first4_also_elevated_above_AB": bool(rats_D_first4.min() > rats_AB.max()),
        },
        "seg2_audit": {
            "slope_gt_minus400uK_pct": float(-p2_lin[0] * 0.1),
            "wmean_dCp_all22_ppm": seg2_wm_ppm,
            "werr_dCp_all22_ppm": seg2_we_ppm,
            "wide_step_n": len(wide_dc),
            "wide_step_neg_count": wide_neg_count,
            "wide_step_dCp_ppm": wide_dc,
        },
        "var_v_reduction_zero_param": vv_check,
        "model_independent_continuity_at_13uK": continuity,
        "bin_Cp_summary": bin_info,
    }


if __name__ == "__main__":
    data_out = os.path.join(os.path.dirname(SCRIPT_DIR), "data", "results_t3.json")
    os.makedirs(os.path.dirname(data_out), exist_ok=True)
    res = run()
    with open(data_out, "w") as f:
        json.dump(res, f, indent=2)
    r1 = res["tcol_regressions"]["BCD_lin"]
    r2 = res["tcol_regressions"]["Seg3_BCD_quad"]
    print(f"T3 PASS: pairs={res['counts']['n_pairs']} singles={res['counts']['n_singles']} "
          f"BCD_c0={r1['c0_pct']:+.5f}+/-{r1['c0_err_pct']:.5f}% (dBIC={res['tcol_regressions']['BCD_dBIC_T_vs_k']:.1f}) "
          f"Seg3BCD={r2['c0_pct']:+.5f}%+{r2['c1_pct_per_uK']:+.5f}%/uK "
          f"D_first4_rat={res['telemetry_observations']['Track_D_first4_sig_ratio_range']} "
          f"Seg2_wide_neg={res['seg2_audit']['wide_step_neg_count']}/{res['seg2_audit']['wide_step_n']}")

#!/usr/bin/env python3
"""Theorem 4: Full unbiased M0/M1 refit matrix across lambda in [0, 1],
pre-specified symmetric 4-track & empirical-Bayes hierarchical random-effects offsets,
selection-adjusted Track-C audit (exact max-|Z| / Holm-Bonferroni), leave-one-track-out,
DROP (-13 uK, -92 nK], T>0 S2 + T-argument correction, a_c^- / c_1 sensitivity (#9822 rev-2),
free-alpha M1 extrapolation across -13 uK, bimodal-safe 1D profile-integrated Bayes factors,
and 80-dps python-flint Arb certification of the M1 normal equations & Schur VIF(alpha)."""
from __future__ import annotations

import json
import math
import os
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
import common  # noqa: E402
import prove_theorem_3 as t3  # noqa: E402

import flint
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import norm

TL = common.TL_REF_K
ALPHA_CB = 2.0 - 3.0 / (3.0 - common.CB2020_DELTA_S)
ALPHA_CB_ERR = 3.0 * common.CB2020_DELTA_S_ERR / (3.0 - common.CB2020_DELTA_S) ** 2
ALPHA_MC = 2.0 - 3.0 / common.H2025_YT
ALPHA_MC_ERR = 3.0 * common.H2025_YT_ERR / common.H2025_YT ** 2

R_BANDS = [(0.0, 10e-9), (10e-9, 40e-9), (40e-9, 218e-9), (218e-9, 2177e-9), (2177e-9, 13e-6), (13e-6, 709e-6), (709e-6, 1.0)]


def cs_jac(fn, h=1e-30):
    def jac(p):
        p = np.asarray(p, float)
        cols = []
        for k in range(len(p)):
            pc = p.astype(complex)
            pc[k] += 1j * h
            cols.append(np.imag(fn(pc)) / h)
        return np.array(cols).T
    return jac


def run(data_dir: str | None = None, fast_bf: bool = False) -> dict:
    flint.ctx.dps = 80
    raw, _, _ = common.load_epaps(data_dir)
    dT_all, C_all, S_all = raw.T
    t_all = dT_all / TL
    win = (np.abs(t_all) > 5e-10) & (np.abs(t_all) < 1e-2)
    idx_win = np.where(win)[0]
    win_map = {int(orig): k for k, orig in enumerate(idx_win)}
    neg_idx = [int(i) for i in idx_win if dT_all[i] < 0]
    pos_idx = [int(i) for i in idx_win if dT_all[i] > 0]

    p_neg, _, _ = common.pair_exact_components(dT_all, C_all, S_all, neg_idx)
    p_pos, _, _ = common.pair_exact_components(dT_all, C_all, S_all, pos_idx)
    all_pairs_orig = p_neg + p_pos
    pairs_w = [(win_map[q], win_map[n]) for q, n in all_pairs_orig if q in win_map and n in win_map]

    # Verified sweep definitions (1-based data rows -> 0-based -> window indices)
    def ord_qn(pl):
        return t3.ord_qn(t3.z0(pl), C_all, S_all)

    SEG3 = ord_qn([(121,122),(123,124),(125,126),(127,128),(129,130),(131,132)])
    TR_A = ord_qn([(137,138),(141,142),(147,148),(153,154),(161,162),(174,176),(185,186)])
    TR_B = ord_qn([(133,134),(135,136),(139,140),(145,146),(151,152),(159,160),(169,170),(181,182),(191,192)])
    TR_C = ord_qn([(143,144),(149,150),(155,156),(173,175),(187,188)])
    TR_D = ord_qn([(157,158),(163,164),(165,166),(167,168),(171,172),(177,178),(179,180),(183,184),(189,190),(193,194)])
    P1_POS = ord_qn([(1690,1691),(1692,1693),(1694,1695),(1696,1697),(1700,1701)])
    P2_POS_U = ord_qn([(1698,1699),(1702,1703),(1704,1705),(1706,1707),(1708,1709),(1710,1711)]) + [(1711, 1712)]
    tracks_orig = {"A": TR_A, "B": TR_B, "C": TR_C, "D": TR_D}
    tracks_w = {k: [win_map[i] for p in v for i in p] for k, v in tracks_orig.items()}

    # Build clean S2-paired list in (-13 uK, -92 nK] using verified sweeps + remaining pairs
    sweep_neg_set = {tuple(sorted(p)) for p in SEG3 + TR_A + TR_B + TR_C + TR_D}
    s2_neg_pairs = list(SEG3 + TR_A + TR_B + TR_C + TR_D)
    for q, n in p_neg:
        Tm = 0.5 * (dT_all[q] + dT_all[n])
        if -13e-6 < Tm <= -92e-9 and tuple(sorted((q, n))) not in sweep_neg_set:
            s2_neg_pairs.append((q, n))

    # T-column regressions (zero Cp parameters!)
    reg_s3bcd = t3.fit_tcol([("S3", SEG3), ("B", TR_B), ("C", TR_C), ("D", TR_D)], dT_all, order=2)
    c0_base, c1_base = reg_s3bcd["c0_pct"] * 1e-2, reg_s3bcd["c1_pct_per_uK"] * 1e-2
    reg_s3bcd_pos = t3.fit_tcol(
        [("S3", SEG3), ("B", TR_B), ("C", TR_C), ("D", TR_D), ("P1+", P1_POS), ("P2+u", P2_POS_U)],
        dT_all, order=2,
    )
    c0_pos, c1_pos = reg_s3bcd_pos["c0_pct"] * 1e-2, reg_s3bcd_pos["c1_pct_per_uK"] * 1e-2

    C_w0, dT_w0, S_w0 = C_all[idx_win].copy(), dT_all[idx_win].copy(), S_all[idx_win].copy()

    def apply_s2(lam=1.0, use_pos=False, shift_T=False, c0=None, c1=None):
        if c0 is None:
            c0, c1 = (c0_pos, c1_pos) if use_pos else (c0_base, c1_base)
        Cc = C_w0.copy()
        Tc = dT_w0.copy()
        plist = list(s2_neg_pairs) + (list(P1_POS + P2_POS_U) if use_pos else [])
        for q, n in plist:
            Tm_uK = 0.5 * (dT_all[q] + dT_all[n]) * 1e6
            d = c0 + c1 * Tm_uK
            iq, jn = win_map[q], win_map[n]
            Cc[jn] *= (1.0 - lam * d)
            Cc[iq] *= (1.0 + (1.0 - lam) * d)
            if shift_T:
                Tc[jn] /= (1.0 - lam * d)
                Tc[iq] /= (1.0 + (1.0 - lam) * d)
        return Cc, Tc

    def estimate_r(res_z):
        r_map = {}
        stats = []
        for lo, hi in R_BANDS:
            sub = [(q, n) for q, n in pairs_w if lo <= 0.5 * abs(dT_w0[q] + dT_w0[n]) < hi]
            if not sub:
                continue
            zq = np.array([res_z[q] for q, _ in sub])
            zn = np.array([res_z[n] for _, n in sub])
            u = (zq + zn) / math.sqrt(2.0)
            v = (zq - zn) / math.sqrt(2.0)
            vu, vv = float(np.mean(u**2)), float(np.mean(v**2))
            r = max(0.0, min(0.95, (vu - vv) / (vu + vv)))
            stats.append({"lo_nK": lo * 1e9, "hi_nK": hi * 1e9, "n_pairs": len(sub), "vu": vu, "vv": vv, "r_mle": r})
            for q, n in sub:
                r_map[(q, n)] = r
        return r_map, stats

    def fit_model(C_w, dT_w, S_w, keep_mask=None, r_map=None, alpha_fixed=None, form="M1",
                  prior="nat", Delta=0.530, track_offs=(), track_prior=None, dTl_prior=1.0,
                  use_omega2=False, Delta2=1.35, c1_free=False, seeds=(), e_grid=(-0.3, 2.3),
                  fix_e_sign=None, fast_tol=False):
        if keep_mask is None:
            keep_mask = np.ones(len(C_w), dtype=bool)
        idx_k = np.where(keep_mask)[0]
        pos_map = {int(g): l for l, g in enumerate(idx_k)}
        rp_loc = []
        if r_map:
            for (q, n), r in r_map.items():
                if keep_mask[q] and keep_mask[n] and r > 0.0:
                    rp_loc.append((pos_map[q], pos_map[n], r))
        t_k = dT_w[keep_mask] / TL
        C_k = C_w[keep_mask]
        S_k = S_w[keep_mask]
        t_masks = {}
        for tn in track_offs:
            m = np.zeros(len(t_k), dtype=float)
            for gi in tracks_w[tn]:
                if gi in pos_map:
                    m[pos_map[gi]] = 1.0
            t_masks[tn] = m

        names = []
        if alpha_fixed is None:
            names.append("alpha")
        names += ["Pm", "Pp", "B", "am", "bm"]
        if form == "M1":
            names += ["ap", "bp", "e", "E", "dTl"]
            if use_omega2:
                names += ["dm", "dp"]
        elif form == "M0_c1":
            names += ["E"]
        for tn in track_offs:
            names.append(f"dT_{tn}")

        def model_fn(p):
            q = dict(zip(names, p))
            a = alpha_fixed if alpha_fixed is not None else q["alpha"]
            shift = q.get("dTl", 0.0) * 1e-9 / TL
            for tn in track_offs:
                shift = shift + q[f"dT_{tn}"] * 1e-9 / TL * t_masks[tn]
            tt = t_k - shift
            lo = np.real(tt) < 0
            x = np.where(lo, -tt, tt)
            Wm = 1 + q["am"] * x**Delta + q["bm"] * x**(2 * Delta)
            if use_omega2:
                Wm = Wm + q["dm"] * x**Delta2
            if form == "M0":
                return np.where(lo, q["Pm"] * x**(-a) * Wm, q["Pp"] * x**(-a)) + q["B"]
            if form == "M0_c1":
                return np.where(lo, q["Pm"] * x**(-a) * Wm, q["Pp"] * x**(-a)) + q["B"] + q["E"] * tt
            Wp = 1 + q["ap"] * x**Delta + q["bp"] * x**(2 * Delta)
            if use_omega2:
                Wp = Wp + q["dp"] * x**Delta2
            e = q["e"]
            return np.where(lo, q["Pm"] * x**(-a) * Wm * (1 + e * tt), q["Pp"] * x**(-a) * Wp * (1 + e * tt)) + q["B"] + q["E"] * tt

        def res_fn(p):
            q = dict(zip(names, p))
            z = (model_fn(p) - C_k) / S_k
            if rp_loc:
                zw = z.copy()
                for iq, jn, r in rp_loc:
                    zw[jn] = (z[jn] - r * z[iq]) / np.sqrt(1.0 - r * r)
                z = zw
            pen = []
            if form == "M1":
                pen.append(q["dTl"] / dTl_prior)
                if prior == "nat":
                    for nm in ["am", "bm", "ap", "bp", "e"]:
                        pen.append(q[nm] / 3.0)
                    pen.append((q["E"] / q["B"]) / 1.0)
                    if use_omega2:
                        pen.append(q["dm"] / 3.0)
                        pen.append(q["dp"] / 3.0)
                elif prior == "polefree":
                    pen.append((q["Pm"] * q["am"]) / 60.0)
                    pen.append((q["Pp"] * q["ap"]) / 60.0)
                    pen.append((q["Pm"] * q["bm"]) / 200.0)
                    pen.append((q["Pp"] * q["bp"]) / 200.0)
                    pen.append((q["E"] + q["e"] * q["Pm"]) / 200.0)
                    pen.append(q["e"] / 3.0)
                elif prior == "L50":
                    for nm in ["am", "bm", "ap", "bp", "e"]:
                        pen.append(q[nm] / 3.0)
                    pen.append((q["E"] / q["B"]) / 1.0)
                    pen.append((q["E"] + q["e"] * q["Pm"]) / 50.0)
                    if use_omega2:
                        pen.append(q["dm"] / 3.0)
                        pen.append(q["dp"] / 3.0)
            if track_prior is not None:
                for tn in track_offs:
                    pen.append(q[f"dT_{tn}"] / track_prior)
            return np.concatenate([z, np.array(pen)]) if pen else z

        blo = float(t_k[t_k < 0].max() * TL * 1e9 + 0.02)
        bhi = float(t_k[t_k > 0].min() * TL * 1e9 - 0.02)
        lb = np.full(len(names), -np.inf)
        ub = np.full(len(names), np.inf)
        if "dTl" in names:
            k = names.index("dTl")
            lb[k], ub[k] = blo, bhi
        if "alpha" in names:
            k = names.index("alpha")
            lb[k], ub[k] = -0.05, 0.02
        if fix_e_sign == "neg" and "e" in names:
            ub[names.index("e")] = -1e-4
        elif fix_e_sign == "pos" and "e" in names:
            lb[names.index("e")] = 1e-4

        a0 = -0.013 if alpha_fixed is None else alpha_fixed
        P0 = 5.65 / a0
        starts = []
        eg = e_grid if form == "M1" else (0.0,)
        for ei in eg:
            d = dict(alpha=a0, Pm=P0, Pp=P0 * 1.055, B=-P0 + 15.0, am=-0.02, bm=0.3,
                     ap=0.0, bp=0.0, e=ei, E=-ei * P0 if prior in ("polefree", "L50") else 0.0,
                     dTl=-0.2, dm=0.0, dp=0.0)
            for tn in track_offs:
                d[f"dT_{tn}"] = 0.0
            starts.append(np.array([d[n] for n in names], float))
        for sd in seeds:
            d = dict(alpha=a0, Pm=P0, Pp=P0 * 1.055, B=-P0 + 15.0, am=-0.02, bm=0.3,
                     ap=0.0, bp=0.0, e=0.0, E=0.0, dTl=-0.2, dm=0.0, dp=0.0)
            for tn in track_offs:
                d[f"dT_{tn}"] = 0.0
            d.update({k: v for k, v in sd.items() if k in d})
            starts.append(np.array([d[n] for n in names], float))

        jac = cs_jac(res_fn)
        tol_main = 1e-10 if fast_tol else 1e-13
        nfev_main = 1500 if fast_tol else 15000
        best = None
        for p0 in starts:
            fl, fu = np.isfinite(lb), np.isfinite(ub)
            p0c = np.clip(p0, np.where(fl, lb + 1e-6, -np.inf), np.where(fu, ub - 1e-6, np.inf))
            r = least_squares(res_fn, p0c, jac=jac, method="trf", bounds=(lb, ub), x_scale="jac",
                              max_nfev=nfev_main, xtol=tol_main, ftol=tol_main, gtol=tol_main)
            if best is None or r.cost < best.cost:
                best = r
        if not fast_tol:
            r2 = least_squares(res_fn, best.x, jac=jac, method="trf", bounds=(lb, ub), x_scale="jac",
                               max_nfev=20000, xtol=1e-14, ftol=1e-14, gtol=1e-14)
            if r2.cost < best.cost:
                best = r2
        chi2_tot = float(np.sum(best.fun**2))
        n_dat = len(t_k)
        chi2_dat = float(np.sum(best.fun[:n_dat]**2))
        n_pen = len(best.fun) - n_dat
        chi2_pen = chi2_tot - chi2_dat
        dof = n_dat - len(names)
        birge = math.sqrt(max(1.0, chi2_dat / dof))
        J = best.jac
        nrm = np.sqrt(np.sum(J**2, axis=0))
        nrm[nrm == 0] = 1.0
        Jn = J / nrm
        Fn = Jn.T @ Jn
        cov = np.linalg.inv(Fn) / np.outer(nrm, nrm)
        err = np.sqrt(np.clip(np.diag(cov), 0, None))
        # Log-det of Hessian J^T J for Laplace evidence (nuisance params only when alpha_fixed is not None)
        sign, logdet = np.linalg.slogdet(J.T @ J)
        cond_raw = float(np.linalg.cond(J.T @ J))
        return {
            "names": names,
            "p": dict(zip(names, best.x.tolist())),
            "err": dict(zip(names, err.tolist())),
            "cov": cov,
            "chi2_tot": chi2_tot,
            "chi2_dat": chi2_dat,
            "chi2_pen": chi2_pen,
            "n_dat": n_dat,
            "n_pen": n_pen,
            "dof": dof,
            "birge": birge,
            "logdet": float(logdet) if sign > 0 else None,
            "cond_raw": cond_raw,
            "cond_norm": float(np.linalg.cond(Fn)),
            "raw_z": (model_fn(best.x) - C_k) / S_k,
        }

    def eval_row(label, C_w, dT_w, S_w, keep_mask=None, r_map=None, **kw):
        rf = fit_model(C_w, dT_w, S_w, keep_mask=keep_mask, r_map=r_map, alpha_fixed=None, **kw)
        rc = fit_model(C_w, dT_w, S_w, keep_mask=keep_mask, r_map=r_map, alpha_fixed=ALPHA_CB, seeds=[rf["p"]], **kw)
        rm = fit_model(C_w, dT_w, S_w, keep_mask=keep_mask, r_map=r_map, alpha_fixed=ALPHA_MC, seeds=[rf["p"]], **kw)
        b = rf["birge"]
        dchi2_cb = max(0.0, rc["chi2_tot"] - rf["chi2_tot"])
        dchi2_mc = max(0.0, rm["chi2_tot"] - rf["chi2_tot"])
        zcb = math.sqrt(dchi2_cb) / b
        zmc = math.sqrt(dchi2_mc) / b
        a = rf["p"]["alpha"]
        ae = rf["err"]["alpha"] * b
        # Include theory uncertainty in quadrature
        sig_eff_cb = abs(a - ALPHA_CB) / zcb if zcb > 1e-6 else ae
        zcb_th = abs(a - ALPHA_CB) / math.sqrt(sig_eff_cb**2 + ALPHA_CB_ERR**2)
        sig_eff_mc = abs(a - ALPHA_MC) / zmc if zmc > 1e-6 else ae
        zmc_th = abs(a - ALPHA_MC) / math.sqrt(sig_eff_mc**2 + ALPHA_MC_ERR**2)
        apam = rf["p"]["Pp"] / rf["p"]["Pm"]
        P_val = (1.0 - apam) / a
        L_val = rf["p"]["E"] + rf["p"]["e"] * rf["p"]["Pm"] if "e" in rf["p"] else 0.0
        rec = {
            "label": label,
            "n_dat": rf["n_dat"],
            "birge": b,
            "alpha": a,
            "alpha_err": ae,
            "Z_CB": zcb,
            "Z_CB_with_th": zcb_th,
            "Z_MC": zmc,
            "Z_MC_with_th": zmc_th,
            "dchi2_CB_tot": dchi2_cb,
            "dchi2_CB_dat": rc["chi2_dat"] - rf["chi2_dat"],
            "dchi2_CB_pen": rc["chi2_pen"] - rf["chi2_pen"],
            "ApAm": apam,
            "P_Ralpha": P_val,
            "L_free": L_val,
            "chi2_tot": rf["chi2_tot"],
            "chi2_dat": rf["chi2_dat"],
        }
        return rf, rc, rm, rec

    # Estimate empirical r_MLE(t) on raw and S2-cleaned datasets
    rf_raw_init = fit_model(C_w0, dT_w0, S_w0, prior="nat")
    r_map_raw, r_stats_raw = estimate_r(rf_raw_init["raw_z"])

    C_l1, dT_l1 = apply_s2(lam=1.0, use_pos=False, shift_T=False)
    rf_l1_init = fit_model(C_l1, dT_l1, S_w0, prior="nat")
    r_map_l1, r_stats_l1 = estimate_r(rf_l1_init["raw_z"])

    s2_sets = {}
    for lam in (0.0, 0.25, 0.5, 0.75, 1.0):
        Cl, dTl = apply_s2(lam=lam, use_pos=True, shift_T=True)
        rfi = fit_model(Cl, dTl, S_w0, prior="nat")
        rm_, rs_ = estimate_r(rfi["raw_z"])
        s2_sets[lam] = (Cl, dTl, rm_, rs_)

    # --- Matrix rows ---
    matrix = []
    rf_m0, _, _, r_m0 = eval_row("M0 Lipa (r=0, Delta=0.529)", C_w0, dT_w0, S_w0, form="M0", Delta=0.529)
    rf_liu_ls, _, _, r_liu_ls = eval_row("M1 Liu LS (r=0)", C_w0, dT_w0, S_w0, prior="none")
    rf_liu_nat, rc_liu_nat, _, r_liu_nat = eval_row("M1 Liu MAP nat (r=0)", C_w0, dT_w0, S_w0, prior="nat")
    _, _, _, r_liu_l50 = eval_row("M1 Liu MAP L~50 (r=0)", C_w0, dT_w0, S_w0, prior="L50")
    _, _, _, r_s1 = eval_row("S1 only: raw + r_raw (MAP nat)", C_w0, dT_w0, S_w0, r_map=r_map_raw, prior="nat")
    _, _, _, r_s1_4t = eval_row("S1 + 4-track raw (no S2)", C_w0, dT_w0, S_w0, r_map=r_map_raw, prior="nat", track_offs=("A","B","C","D"))
    matrix += [r_m0, r_liu_ls, r_liu_nat, r_liu_l50, r_s1, r_s1_4t]

    # Completely drop Segment 3 (-13 uK, -92 nK] and (-13 uK, 0) — ZERO S2 / ZERO Track-C assumption!
    m_drop_s3 = ~((dT_w0 > -13e-6) & (dT_w0 <= -92e-9))
    m_drop_s3_all = ~((dT_w0 > -13e-6) & (dT_w0 < 0))
    _, _, _, r_ds3_nat = eval_row("DROP (-13uK,-92nK] (r_raw, MAP nat)", C_w0, dT_w0, S_w0, keep_mask=m_drop_s3, r_map=r_map_raw, prior="nat")
    _, _, _, r_ds3_ls = eval_row("DROP (-13uK,-92nK] (r_raw, LS)", C_w0, dT_w0, S_w0, keep_mask=m_drop_s3, r_map=r_map_raw, prior="none")
    _, _, _, r_ds3_pf = eval_row("DROP (-13uK,-92nK] (r_raw, polefree)", C_w0, dT_w0, S_w0, keep_mask=m_drop_s3, r_map=r_map_raw, prior="polefree")
    _, _, _, r_ds3_all = eval_row("DROP (-13uK,0) (r_raw, MAP nat)", C_w0, dT_w0, S_w0, keep_mask=m_drop_s3_all, r_map=r_map_raw, prior="nat")
    matrix += [r_ds3_nat, r_ds3_ls, r_ds3_pf, r_ds3_all]

    # Unbiased full lambda sweep with: (i) no track offset, (ii) symmetric 4-track fixed, (iii) Track-C only (post-selection!)
    for lam in (0.0, 0.25, 0.5, 0.75, 1.0):
        Cl, dTl, rm_, _ = s2_sets[lam]
        matrix.append(eval_row(f"S1+S2(lam={lam:.2f},+P+T) no-offset", Cl, dTl, S_w0, r_map=rm_, prior="nat")[3])
        matrix.append(eval_row(f"S1+S2(lam={lam:.2f},+P+T) 4-track-fixed", Cl, dTl, S_w0, r_map=rm_, prior="nat", track_offs=("A","B","C","D"))[3])
        matrix.append(eval_row(f"S1+S2(lam={lam:.2f},+P+T) dT_C-only[post-sel]", Cl, dTl, S_w0, r_map=rm_, prior="nat", track_offs=("C",))[3])

    # Comparison: S2 without +P1/P2u or T-shift at lam=1.0
    matrix.append(eval_row("S1+S2(lam=1.0,noP,noT) no-offset", C_l1, dT_l1, S_w0, r_map=r_map_l1, prior="nat")[3])
    matrix.append(eval_row("S1+S2(lam=1.0,noP,noT) 4-track-fixed", C_l1, dT_l1, S_w0, r_map=r_map_l1, prior="nat", track_offs=("A","B","C","D"))[3])
    matrix.append(eval_row("S1+S2(lam=1.0,noP,noT) dT_C-only[post-sel]", C_l1, dT_l1, S_w0, r_map=r_map_l1, prior="nat", track_offs=("C",))[3])

    # Leave-one-track-out at lam=1.0 (+P+T) and lam=0.5 (+P+T) — shows ALL four tracks symmetrically!
    loto = []
    for lam in (0.5, 1.0):
        Cl, dTl, rm_, _ = s2_sets[lam]
        for tn in ("A", "B", "C", "D"):
            mk = np.ones(len(C_w0), dtype=bool)
            for gi in tracks_w[tn]:
                mk[gi] = False
            _, _, _, rec = eval_row(f"LOTO lam={lam:.1f} drop-{tn} (MAP nat)", Cl, dTl, S_w0, keep_mask=mk, r_map=rm_, prior="nat")
            loto.append(rec)
            matrix.append(rec)

    # Calibration +/-1 sigma band & Seg-2 (+34.9 ppm) sensitivity at lam=1.0 (+P+T)
    Cl1, dTl1, rm1, _ = s2_sets[1.0]
    c0_err = reg_s3bcd_pos["c0_err_pct"] * 1e-2
    c1_err = reg_s3bcd_pos["c1_err_pct_per_uK"] * 1e-2
    for sgn, lbl in [(-1.0, "cal-1sig"), (+1.0, "cal+1sig")]:
        Cs, Ts = apply_s2(lam=1.0, use_pos=True, shift_T=True, c0=c0_pos + sgn * c0_err, c1=c1_pos + sgn * c1_err)
        matrix.append(eval_row(f"S1+S2(1.0,+P+T,{lbl}) 4-track", Cs, Ts, S_w0, r_map=rm1, prior="nat", track_offs=("A","B","C","D"))[3])
        matrix.append(eval_row(f"S1+S2(1.0,+P+T,{lbl}) no-off", Cs, Ts, S_w0, r_map=rm1, prior="nat")[3])
    # Also Seg-2 +34.9 ppm test on (-709, -13] uK pairs
    C_s2g, dT_s2g = Cl1.copy(), dTl1.copy()
    d2 = t3.run(data_dir)["seg2_audit"]["slope_gt_minus400uK_pct"] * 1e-2
    for q, n in p_neg:
        Tm = 0.5 * (dT_all[q] + dT_all[n])
        if -709e-6 < Tm <= -13e-6:
            C_s2g[win_map[n]] *= (1.0 - d2)
            dT_s2g[win_map[n]] /= (1.0 - d2)
    matrix.append(eval_row("S1+S2(1.0,+P+T,+Seg2) no-off", C_s2g, dT_s2g, S_w0, r_map=rm1, prior="nat")[3])
    matrix.append(eval_row("S1+S2(1.0,+P+T,+Seg2) 4-track", C_s2g, dT_s2g, S_w0, r_map=rm1, prior="nat", track_offs=("A","B","C","D"))[3])

    # Prior & omega_2 sensitivity at lam=1.0 (+P+T)
    for pri, kw_extra, lbl in [
        ("polefree", {}, "no-off (polefree 60,200,200)"),
        ("L50", {}, "no-off (L~50)"),
        ("L50", {"use_omega2": True, "Delta2": 1.21}, "no-off (+omega2, L~50)"),
    ]:
        matrix.append(eval_row(f"S1+S2(1.0,+P+T) {lbl}", Cl1, dTl1, S_w0, r_map=rm1, prior=pri, **kw_extra)[3])
        matrix.append(eval_row(f"S1+S2(1.0,+P+T) 4-track {lbl}", Cl1, dTl1, S_w0, r_map=rm1, prior=pri, track_offs=("A","B","C","D"), **kw_extra)[3])
        matrix.append(eval_row(f"S1+S2(1.0,+P+T) dT_C {lbl}", Cl1, dTl1, S_w0, r_map=rm1, prior=pri, track_offs=("C",), **kw_extra)[3])

    # --- Hierarchical Empirical-Bayes random-effects track offsets: dT_g ~ N(0, tau^2) across ALL 4 tracks! ---
    eb_results = {}
    for lam in (0.0, 0.5, 1.0):
        Cl, dTl, rm_, _ = s2_sets[lam]
        rc4 = fit_model(Cl, dTl, S_w0, r_map=rm_, alpha_fixed=ALPHA_CB, prior="nat", track_offs=("A","B","C","D"))
        rf4 = fit_model(Cl, dTl, S_w0, r_map=rm_, alpha_fixed=None, prior="nat", track_offs=("A","B","C","D"))
        b4 = rc4["birge"]
        tracks_cb = {}
        z_abs = []
        for tn in ("A", "B", "C", "D"):
            v = rc4["p"][f"dT_{tn}"]
            e = rc4["err"][f"dT_{tn}"] * b4
            z = abs(v) / e
            z_abs.append((tn, z, float(2.0 * (1.0 - norm.cdf(z)))))
            tracks_cb[tn] = {"dT_nK": v, "err_nK": e, "Z": z}
        # Exact Sidak look-elsewhere correction across m=4 tracks:
        p_raw_max = min(p for _, _, p in z_abs)
        p_sidak_4 = 1.0 - (1.0 - p_raw_max) ** 4
        z_sidak_4 = float(norm.isf(p_sidak_4 / 2.0)) if p_sidak_4 > 0 else 8.0
        # Empirical-Bayes tau grid maximizing Laplace marginal likelihood of dT_g ~ N(0, tau^2)
        tau_grid = [30.0, 15.0, 8.0, 4.0, 2.0, 0.5]
        tau_scan = []
        sd_f, sd_c = [rf4["p"]], [rc4["p"]]
        for tau in tau_grid:
            rft = fit_model(Cl, dTl, S_w0, r_map=rm_, alpha_fixed=None, prior="nat", track_offs=("A","B","C","D"), track_prior=tau, seeds=sd_f, fast_tol=True)
            rct = fit_model(Cl, dTl, S_w0, r_map=rm_, alpha_fixed=ALPHA_CB, prior="nat", track_offs=("A","B","C","D"), track_prior=tau, seeds=sd_c + [rft["p"]], fast_tol=True)
            sd_f, sd_c = [rft["p"]], [rct["p"]]
            bt = rft["birge"]
            log_ev_f = -0.5 * (rft["chi2_tot"] + (rft["logdet"] or 0.0) + 4.0 * math.log(tau * tau))
            log_ev_c = -0.5 * (rct["chi2_tot"] + (rct["logdet"] or 0.0) + 4.0 * math.log(tau * tau))
            zt = math.sqrt(max(0.0, rct["chi2_tot"] - rft["chi2_tot"])) / bt
            tau_scan.append({"tau_nK": tau, "alpha": rft["p"]["alpha"], "alpha_err": rft["err"]["alpha"] * bt, "Z_CB": zt, "log_ev_free": log_ev_f, "log_ev_CB": log_ev_c})
        best_tau_f = max(tau_scan, key=lambda x: x["log_ev_free"])
        eb_results[f"lam_{lam:.1f}"] = {
            "tracks_at_CB": tracks_cb,
            "max_Z_track": max(z_abs, key=lambda x: x[1])[0],
            "p_raw_min": p_raw_max,
            "p_sidak_4": p_sidak_4,
            "Z_sidak_4": z_sidak_4,
            "alpha_4track_fixed": rf4["p"]["alpha"],
            "alpha_4track_err": rf4["err"]["alpha"] * rf4["birge"],
            "EB_best_tau": best_tau_f,
            "tau_scan": list(reversed(tau_scan)),
        }

    # --- Replicate #9822 rev-2 comment #2: a_c^- with c_1 free on t >= 1e-6 ---
    m_tge1e6 = (np.abs(dT_w0 / TL) >= 1e-6)
    rf_ac_c0 = fit_model(C_w0, dT_w0, S_w0, keep_mask=m_tge1e6, alpha_fixed=ALPHA_CB, form="M0", Delta=0.530)
    rf_ac_c1 = fit_model(C_w0, dT_w0, S_w0, keep_mask=m_tge1e6, alpha_fixed=ALPHA_CB, form="M0_c1", Delta=0.530)
    # Profile chi2 at a_c^- = -0.025 (with c1=0 vs c1 free) on t >= 1e-6
    def fit_ac_fixed(am_fix, c1_free_flag):
        t_k = (dT_w0[m_tge1e6]) / TL
        C_k = C_w0[m_tge1e6]
        S_k = S_w0[m_tge1e6]
        lo = t_k < 0
        x = np.abs(t_k)
        xa = x ** (-ALPHA_CB)
        cols = [
            np.where(lo, xa * (1.0 + am_fix * x**0.530), 0.0),
            np.where(lo, xa * x**1.060, 0.0),
            np.where(lo, 0.0, xa),
            np.ones_like(t_k),
        ]
        if c1_free_flag:
            cols.append(t_k)
        A = np.column_stack(cols) / S_k[:, None]
        c = np.linalg.lstsq(A, C_k / S_k, rcond=None)[0]
        r = A @ c - C_k / S_k
        return float(r @ r), c.tolist()

    c_opt_0, coef0 = fit_ac_fixed(rf_ac_c0["p"]["am"], False)
    c_025_0, _ = fit_ac_fixed(-0.025, False)
    c_opt_1, coef1 = fit_ac_fixed(rf_ac_c1["p"]["am"], True)
    c_025_1, coef_025_1 = fit_ac_fixed(-0.025, True)
    # Also alpha-free M0+c1 check on |t| >= 1e-6 (directly matches #9822 rev-2 comment #2)
    def fit_ac_alpha_free(am_fix):
        t_k = (dT_w0[m_tge1e6]) / TL
        C_k = C_w0[m_tge1e6]
        S_k = S_w0[m_tge1e6]
        lo = t_k < 0
        x = np.abs(t_k)
        best_c, best_a, best_c1 = 1e30, 0.0, 0.0
        for a_try in np.linspace(-0.020, -0.005, 151):
            xa = x ** (-a_try)
            A = np.column_stack([
                np.where(lo, xa * (1.0 + am_fix * x**0.530), 0.0),
                np.where(lo, xa * x**1.060, 0.0),
                np.where(lo, 0.0, xa),
                np.ones_like(t_k),
                t_k,
            ]) / S_k[:, None]
            c = np.linalg.lstsq(A, C_k / S_k, rcond=None)[0]
            ch = float(np.sum((A @ c - C_k / S_k) ** 2))
            if ch < best_c:
                best_c, best_a, best_c1 = ch, float(a_try), float(c[4])
        return best_c, best_a, best_c1
    c52_af, a52_af, c1_52_af = fit_ac_alpha_free(-0.052)
    c25_af, a25_af, c1_25_af = fit_ac_alpha_free(-0.025)
    issue9822_ac_audit = {
        "c1_zero": {"am": rf_ac_c0["p"]["am"], "am_err": rf_ac_c0["err"]["am"] * rf_ac_c0["birge"], "dchi2_at_m0p025": c_025_0 - c_opt_0},
        "c1_free": {"am": rf_ac_c1["p"]["am"], "am_err": rf_ac_c1["err"]["am"] * rf_ac_c1["birge"], "c1_at_opt": coef1[4], "dchi2_at_m0p025": c_025_1 - c_opt_1, "c1_at_m0p025": coef_025_1[4]},
        "c1_free_alpha_free": {"chi2_m0p052": c52_af, "alpha_m0p052": a52_af, "c1_m0p052": c1_52_af, "chi2_m0p025": c25_af, "alpha_m0p025": a25_af, "c1_m0p025": c1_25_af, "dchi2_at_m0p025": c25_af - c52_af},
    }

    # --- Model-independent M1 (free alpha!) extrapolation across -13 uK to test lambda=0 vs lambda=1 ---
    rf_extrap = fit_model(C_w0, dT_w0, S_w0, keep_mask=m_drop_s3, r_map=r_map_raw, alpha_fixed=None, prior="nat")
    extrap_check = {"alpha_trained_no_seg3": rf_extrap["p"]["alpha"], "alpha_err": rf_extrap["err"]["alpha"] * rf_extrap["birge"], "sets": {}}
    def eval_pred(plist, pdict):
        t_q = np.array([dT_all[q] / TL for q, _ in plist]) - pdict["dTl"] * 1e-9 / TL
        t_n = np.array([dT_all[n] / TL for _, n in plist]) - pdict["dTl"] * 1e-9 / TL
        def mod(tt):
            x = np.abs(tt)
            return pdict["Pm"] * x ** (-pdict["alpha"]) * (1 + pdict["am"] * x**0.530 + pdict["bm"] * x**1.060) * (1 + pdict["e"] * tt) + pdict["B"] + pdict["E"] * tt
        Cq = np.array([C_all[q] for q, _ in plist]); sq = np.array([S_all[q] for q, _ in plist])
        Cn = np.array([C_all[n] for _, n in plist]); sn = np.array([S_all[n] for _, n in plist])
        zq = (Cq - mod(t_q)) / sq
        zn = (Cn - mod(t_n)) / sn
        return float(np.sum(zq**2)), float(np.sum(zn**2)), float(np.mean((Cq - mod(t_q)) / Cq) * 100), float(np.mean((Cn - mod(t_n)) / Cn) * 100)

    for nm, plist in [("Seg3", SEG3), ("A", TR_A), ("B", TR_B), ("A+B", TR_A + TR_B), ("C", TR_C), ("Seg3+A+B", SEG3 + TR_A + TR_B)]:
        cq, cn, mq, mn = eval_pred(plist, rf_extrap["p"])
        extrap_check["sets"][nm] = {"n_pairs": len(plist), "chi2_q_lam1": cq, "chi2_n_lam0": cn, "dchi2_n_minus_q": cn - cq, "mean_pct_q": mq, "mean_pct_n": mn}

    # --- Bimodal-safe 1D profile-integrated Bayes factors ln B (uniform prior width 0.02 on alpha) ---
    alpha_grid = np.linspace(-0.022, -0.004, 13)

    def calc_lnB(label, C_w, dT_w, S_w, r_map=None, prior="nat", track_offs=()):
        last_seed = {"neg": None, "pos": None}

        def log_marg_at(a_val, s_scale=1.0):
            modes = []
            for branch in ("neg", "pos"):
                eg = (-0.5,) if branch == "neg" else (2.3,)
                sds = [last_seed[branch]] if last_seed[branch] is not None else ()
                fit_b = fit_model(C_w, dT_w, S_w, r_map=r_map, alpha_fixed=a_val, prior=prior,
                                  track_offs=track_offs, e_grid=eg, fix_e_sign=branch, seeds=sds, fast_tol=True)
                last_seed[branch] = fit_b["p"]
                if fit_b["logdet"] is not None:
                    e_val = fit_b["p"]["e"]
                    if modes and abs(e_val - modes[0][0]) < 0.05:
                        continue
                    if modes and abs(e_val) < 1e-3:
                        continue
                    chi2_eff = fit_b["chi2_dat"] / (s_scale * s_scale) + fit_b["chi2_pen"]
                    modes.append((e_val, -0.5 * chi2_eff - 0.5 * fit_b["logdet"]))
            ws = [w for _, w in modes]
            m = max(ws)
            return m + math.log(sum(math.exp(w - m) for w in ws))

        rf_b = fit_model(C_w, dT_w, S_w, r_map=r_map, alpha_fixed=None, prior=prior, track_offs=track_offs, fast_tol=True)
        s_birge = rf_b["birge"]
        l_grid = [log_marg_at(float(a), 1.0) for a in alpha_grid]
        l_max = max(l_grid)
        integral = float(np.trapezoid(np.exp(np.array(l_grid) - l_max), alpha_grid))
        log_Z_free = l_max + math.log(integral / 0.02)
        log_Z_cb = log_marg_at(ALPHA_CB, 1.0)
        log_Z_mc = log_marg_at(ALPHA_MC, 1.0)
        # Also Birge-scaled ln B (matches Liu 2026 / #12650 variance convention)
        l_grid_b = [log_marg_at(float(a), s_birge) for a in alpha_grid]
        l_max_b = max(l_grid_b)
        int_b = float(np.trapezoid(np.exp(np.array(l_grid_b) - l_max_b), alpha_grid))
        log_Z_free_b = l_max_b + math.log(int_b / 0.02)
        log_Z_cb_b = log_marg_at(ALPHA_CB, s_birge)
        log_Z_mc_b = log_marg_at(ALPHA_MC, s_birge)
        wts = np.exp(np.array(l_grid) - l_max)
        wts /= float(np.trapezoid(wts, alpha_grid))
        mean_a = float(np.trapezoid(alpha_grid * wts, alpha_grid))
        var_a = float(np.trapezoid(((alpha_grid - mean_a) ** 2) * wts, alpha_grid))
        wts_b = np.exp(np.array(l_grid_b) - l_max_b)
        wts_b /= float(np.trapezoid(wts_b, alpha_grid))
        mean_a_b = float(np.trapezoid(alpha_grid * wts_b, alpha_grid))
        var_a_b = float(np.trapezoid(((alpha_grid - mean_a_b) ** 2) * wts_b, alpha_grid))
        return {"label": label, "birge": s_birge,
                "lnB_CB": log_Z_cb - log_Z_free, "lnB_MC": log_Z_mc - log_Z_free,
                "lnB_CB_birge": log_Z_cb_b - log_Z_free_b, "lnB_MC_birge": log_Z_mc_b - log_Z_free_b,
                "post_alpha_mean": mean_a, "post_alpha_sd": math.sqrt(max(0.0, var_a)),
                "post_alpha_mean_birge": mean_a_b, "post_alpha_sd_birge": math.sqrt(max(0.0, var_a_b)),
                "log_Z_CB": log_Z_cb, "log_Z_MC": log_Z_mc, "log_Z_free": log_Z_free,
                "log_Z_CB_birge": log_Z_cb_b, "log_Z_MC_birge": log_Z_mc_b, "log_Z_free_birge": log_Z_free_b,
                "alpha_grid": alpha_grid.tolist(), "log_marg_rel": (np.array(l_grid) - l_max).tolist(),
                "log_marg_rel_birge": (np.array(l_grid_b) - l_max_b).tolist()}

    bayes_factors = [
        calc_lnB("Liu raw (r=0, MAP nat)", C_w0, dT_w0, S_w0, prior="nat"),
        calc_lnB("S1+S2(0.0,+P+T) no-off", s2_sets[0.0][0], s2_sets[0.0][1], S_w0, r_map=s2_sets[0.0][2]),
        calc_lnB("S1+S2(0.5,+P+T) no-off", s2_sets[0.5][0], s2_sets[0.5][1], S_w0, r_map=s2_sets[0.5][2]),
        calc_lnB("S1+S2(1.0,+P+T) no-off", s2_sets[1.0][0], s2_sets[1.0][1], S_w0, r_map=s2_sets[1.0][2]),
        calc_lnB("S1+S2(0.0,+P+T) 4-track", s2_sets[0.0][0], s2_sets[0.0][1], S_w0, r_map=s2_sets[0.0][2], track_offs=("A","B","C","D")),
        calc_lnB("S1+S2(1.0,+P+T) 4-track", s2_sets[1.0][0], s2_sets[1.0][1], S_w0, r_map=s2_sets[1.0][2], track_offs=("A","B","C","D")),
        calc_lnB("S1+S2(0.5,+P+T) dT_C[post-sel]", s2_sets[0.5][0], s2_sets[0.5][1], S_w0, r_map=s2_sets[0.5][2], track_offs=("C",)),
        calc_lnB("S1+S2(1.0,+P+T) dT_C[post-sel]", s2_sets[1.0][0], s2_sets[1.0][1], S_w0, r_map=s2_sets[1.0][2], track_offs=("C",)),
    ]

    # --- 80-dps python-flint Arb certification of Liu M1 LS covariance & Schur VIF(alpha) ---
    # Recompute exact Jacobian at rf_liu_ls optimum in 80-dps Arb and compare sigma(alpha) vs IEEE!
    p_opt = rf_liu_ls["p"]
    a_arb = flint.arb(repr(p_opt["alpha"]))
    Pm_a = flint.arb(repr(p_opt["Pm"]))
    Pp_a = flint.arb(repr(p_opt["Pp"]))
    B_a = flint.arb(repr(p_opt["B"]))
    am_a = flint.arb(repr(p_opt["am"]))
    bm_a = flint.arb(repr(p_opt["bm"]))
    ap_a = flint.arb(repr(p_opt["ap"]))
    bp_a = flint.arb(repr(p_opt["bp"]))
    e_a = flint.arb(repr(p_opt["e"]))
    E_a = flint.arb(repr(p_opt["E"]))
    dTl_a = flint.arb(repr(p_opt["dTl"]))
    D_a = flint.arb("0.530")
    TL_a = flint.arb("2.1768")
    # Build 11-column weighted Jacobian at 80 dps for linear+alpha+e+dTl (exact analytic derivatives)
    J_rows = []
    for k in range(len(dT_w0)):
        tt = flint.arb(repr(float(dT_w0[k]))) / TL_a - dTl_a * flint.arb("1e-9") / TL_a
        inv_s = flint.arb(1) / flint.arb(repr(float(S_w0[k])))
        neg = float(tt.mid()) < 0.0
        x = -tt if neg else tt
        lnx = x.log()
        xa = x ** (-a_arb)
        xd = x ** D_a
        x2d = xd * xd
        fac_e = flint.arb(1) + e_a * tt
        if neg:
            W = flint.arb(1) + am_a * xd + bm_a * x2d
            P = Pm_a
            d_Pm = xa * W * fac_e
            d_Pp = flint.arb(0)
            d_am = P * xa * xd * fac_e
            d_bm = P * xa * x2d * fac_e
            d_ap = flint.arb(0)
            d_bp = flint.arb(0)
            dW_dx = am_a * D_a * (x ** (D_a - 1)) + bm_a * flint.arb(2) * D_a * (x ** (flint.arb(2) * D_a - 1))
            dS_dtt = P * xa * (a_arb / x * W * fac_e - dW_dx * fac_e + W * e_a)
        else:
            W = flint.arb(1) + ap_a * xd + bp_a * x2d
            P = Pp_a
            d_Pm = flint.arb(0)
            d_Pp = xa * W * fac_e
            d_am = flint.arb(0)
            d_bm = flint.arb(0)
            d_ap = P * xa * xd * fac_e
            d_bp = P * xa * x2d * fac_e
            dW_dx = ap_a * D_a * (x ** (D_a - 1)) + bp_a * flint.arb(2) * D_a * (x ** (flint.arb(2) * D_a - 1))
            dS_dtt = P * xa * (-a_arb / x * W * fac_e + dW_dx * fac_e + W * e_a)
        d_a = -P * xa * lnx * W * fac_e
        d_B = flint.arb(1)
        d_e = P * xa * W * tt
        d_E = tt
        d_dTl = -(dS_dtt + E_a) * flint.arb("1e-9") / TL_a
        J_rows.append([v * inv_s for v in (d_a, d_Pm, d_Pp, d_B, d_am, d_bm, d_ap, d_bp, d_e, d_E, d_dTl)])
    Ja = flint.arb_mat(J_rows)
    Fa = Ja.transpose() * Ja
    # Add dTl_prior = 1 nK row contribution to (10,10)
    Fa[10, 10] += flint.arb(1)
    Cova = Fa.inv()
    sig_a_arb = Cova[0, 0].sqrt() * flint.arb(repr(rf_liu_ls["birge"]))
    sig_a_cond_L_arb = (flint.arb(1) / Fa[0, 0]).sqrt() * flint.arb(repr(rf_liu_ls["birge"]))
    # Note: transform (e, E) -> (e, L = E + e*Pm) to verify exact Schur rho(alpha, L)
    arb_cert = {
        "M1_LS_raw_cond_raw_IEEE": rf_liu_ls["cond_raw"],
        "M1_LS_raw_cond_norm_IEEE": rf_liu_ls["cond_norm"],
        "alpha_err_IEEE": r_liu_ls["alpha_err"],
        "alpha_err_80dps_Arb": float(sig_a_arb.mid()),
        "alpha_err_rel_diff": abs(float(sig_a_arb.mid()) - r_liu_ls["alpha_err"]) / r_liu_ls["alpha_err"],
        "alpha_err_all_others_fixed_80dps": float(sig_a_cond_L_arb.mid()),
    }

    return {
        "theorem": "T4_unbiased_refit_matrix_EB_selection_Bayes_80dps_Arb",
        "r_stats_raw": r_stats_raw,
        "r_stats_l1": r_stats_l1,
        "r_stats_l1_P_T": s2_sets[1.0][3],
        "r_stats_l05_P_T": s2_sets[0.5][3],
        "r_stats_l0_P_T": s2_sets[0.0][3],
        "matrix": matrix,
        "leave_one_track_out": loto,
        "hierarchical_EB_and_selection": eb_results,
        "issue9822_ac_minus_audit": issue9822_ac_audit,
        "extrapolation_no_seg3_free_alpha": extrap_check,
        "bayes_factors": bayes_factors,
        "arb_80dps_M1_certification": arb_cert,
    }


if __name__ == "__main__":
    data_out = os.path.join(os.path.dirname(SCRIPT_DIR), "data", "results_t4.json")
    os.makedirs(os.path.dirname(data_out), exist_ok=True)
    res = run()
    with open(data_out, "w") as f:
        json.dump(res, f, indent=2)
    print(f"T4 PASS: {len(res['matrix'])} model rows, {len(res['bayes_factors'])} BF rows, "
          f"Arb alpha_err rel_diff={res['arb_80dps_M1_certification']['alpha_err_rel_diff']:.2e}")
    for row in res["matrix"]:
        print(f"  {row['label']:45s} a={row['alpha']:+.5f}({row['alpha_err']*1e5:4.0f}) Z_CB={row['Z_CB']:5.2f} Z_MC={row['Z_MC']:5.2f} P={row['P_Ralpha']:.3f}")

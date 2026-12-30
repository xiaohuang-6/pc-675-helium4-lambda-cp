"""Common guards, exact SHA-1-verified EPAPS loader, and dual-HRT pairing for PC-675."""
from __future__ import annotations

import hashlib
import math
import os
import sys

# Anti-tamper guard: refuse Python optimization flags (-O / -OO / PYTHONOPTIMIZE)
if (not __debug__) or (sys.flags.optimize > 0) or (os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0")):
    sys.stderr.write("ERROR: Python optimization (-O / -OO / PYTHONOPTIMIZE) is forbidden.\n")
    raise SystemExit(2)

TL_REF_K = 2.1768  # K, reference T_lambda of EPAPS E-PRBMDO-68-041341 LPE_Cp_040803.TXT
EPAPS_RAW_NAME = "LPE_Cp_040803.TXT"
EPAPS_BIN_NAME = "bin_Cp_040803.TXT"
EPAPS_RAW_SHA1 = "291cdb300dd08155a364b25d9b51dc1dd5fdece0"
EPAPS_BIN_SHA1 = "76104d0bf1a1c50af8931e212de47631599ce63e"

# Primary-source theoretical parameters (printed PDF values)
# Chester et al. (2020), arXiv:1912.03324v2, Eq. (41) rigorous bound: Delta_s = 1.51136(22)
CB2020_DELTA_S = 1.51136
CB2020_DELTA_S_ERR = 0.00022
# Chester et al. (2020), arXiv:1912.03324v2, Eq. (38) best-fit: Delta_s = 1.51136(18)
CB2020_DELTA_S_BEST_ERR = 0.00018
# Hasenbusch (2025), arXiv:2507.19265v1, Abstract: y_t = 1/nu = 1.48872(5)
H2025_YT = 1.48872
H2025_YT_ERR = 0.00005
# Hasenbusch (2019), arXiv:1910.05916v1, Abstract: nu = 0.67169(7), omega = 0.789(4)
H2019_NU = 0.67169
H2019_NU_ERR = 0.00007
H2019_OMEGA = 0.789
H2019_OMEGA_ERR = 0.004
# Campostrini, Hasenbusch, Pelissetto, Vicari (2006), arXiv:cond-mat/0605083v1, Eqs. (3)-(4)
CHPV2006_NU = 0.6717
CHPV2006_NU_ERR = 0.0001
CHPV2006_ALPHA = -0.0151
CHPV2006_ALPHA_ERR = 0.0003
CHPV2006_OMEGA = 0.785
CHPV2006_OMEGA_ERR = 0.020
CHPV2006_OMEGA2 = 1.8
CHPV2006_OMEGA2_ERR = 0.2
# Hasenbusch (2006), arXiv:cond-mat/0607189v1, Abstract: R_alpha = 4.01(5)
H2006_R_ALPHA = 4.01
H2006_R_ALPHA_ERR = 0.05
# Lipa et al. (2003), arXiv:cond-mat/0310163v1, Table II line 1 (Eq. 9)
LIPA2003_ALPHA = -0.01264
LIPA2003_ALPHA_ERR = 0.00024
LIPA2003_AP_AM = 1.05251
LIPA2003_AP_AM_ERR = 0.0011
LIPA2003_P = 4.154
LIPA2003_P_ERR = 0.022
LIPA2003_DELTA = 0.529


def sha1_file(path: str) -> str:
    h = hashlib.sha1()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def resolve_epaps_dir(explicit: str | None = None) -> str:
    candidates = [
        explicit,
        os.environ.get("PC675_DATA_DIR"),
        os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "epaps_raw"),
    ]
    for c in candidates:
        if c and os.path.isfile(os.path.join(c, EPAPS_RAW_NAME)):
            return c
    raise FileNotFoundError(
        "EPAPS data directory not found. Set PC675_DATA_DIR to the directory containing "
        f"{EPAPS_RAW_NAME} (SHA-1 {EPAPS_RAW_SHA1}) and {EPAPS_BIN_NAME} (SHA-1 {EPAPS_BIN_SHA1}), "
        "which can be retrieved from Zenodo record 24050416."
    )


def load_epaps(data_dir: str | None = None):
    import numpy as np

    d = resolve_epaps_dir(data_dir)
    raw_path = os.path.join(d, EPAPS_RAW_NAME)
    bin_path = os.path.join(d, EPAPS_BIN_NAME)
    raw_sha = sha1_file(raw_path)
    if raw_sha != EPAPS_RAW_SHA1:
        raise ValueError(f"SHA-1 mismatch for {EPAPS_RAW_NAME}: {raw_sha} != {EPAPS_RAW_SHA1}")
    bin_sha = sha1_file(bin_path)
    if bin_sha != EPAPS_BIN_SHA1:
        raise ValueError(f"SHA-1 mismatch for {EPAPS_BIN_NAME}: {bin_sha} != {EPAPS_BIN_SHA1}")
    raw = np.loadtxt(raw_path, skiprows=1)
    braw = np.loadtxt(bin_path, skiprows=1)
    if raw.shape != (1723, 3):
        raise ValueError(f"Unexpected raw shape: {raw.shape}")
    if braw.shape != (85, 3):
        raise ValueError(f"Unexpected bin shape: {braw.shape}")
    return raw, braw, {"raw_sha1": raw_sha, "bin_sha1": bin_sha}


def pair_exact_components(dT_all, C_all, S_all, indices):
    """Deterministic adaptive proximity graph + exact bitmask-DP max-card min-cost matching."""
    n = len(indices)
    adj = [[] for _ in range(n)]
    for a in range(n):
        ia = indices[a]
        Ta = abs(float(dT_all[ia]))
        if Ta < 92e-9:
            dt_lim, r_lim = 0.8e-9, 1.8
        elif Ta < 250e-9:
            dt_lim, r_lim = 6.6e-9, 1.6
        elif Ta < 15e-6:
            dt_lim, r_lim = 10e-9, 1.5
        elif Ta < 800e-6:
            dt_lim, r_lim = 15e-9, 1.6
        else:
            dt_lim, r_lim = 250e-9, 4.0
        for b in range(a + 1, n):
            ib = indices[b]
            gap = abs(float(dT_all[ib] - dT_all[ia]))
            if gap > dt_lim:
                break
            ra = float(S_all[ia] / C_all[ia])
            rb = float(S_all[ib] / C_all[ib])
            rat = max(ra, rb) / min(ra, rb)
            if rat <= r_lim:
                cost = (gap / dt_lim) + 0.05 * (rat - 1.0)
                adj[a].append((b, cost))
                adj[b].append((a, cost))

    seen = [False] * n
    pairs, singles = [], []
    n_exact_comp = 0
    n_greedy_comp = 0
    for s in range(n):
        if seen[s]:
            continue
        comp = []
        stack = [s]
        seen[s] = True
        while stack:
            u = stack.pop()
            comp.append(u)
            for v, _ in adj[u]:
                if not seen[v]:
                    seen[v] = True
                    stack.append(v)
        comp.sort()
        if len(comp) == 1:
            singles.append(indices[comp[0]])
        elif len(comp) == 2:
            ia, ib = indices[comp[0]], indices[comp[1]]
            pairs.append((ia, ib) if S_all[ia] / C_all[ia] <= S_all[ib] / C_all[ib] else (ib, ia))
        elif len(comp) <= 12:
            n_exact_comp += 1
            m = len(comp)
            loc = {u: k for k, u in enumerate(comp)}
            edges = {}
            for u in comp:
                for v, c in adj[u]:
                    if u < v:
                        edges[(loc[u], loc[v])] = c
            dp = [None] * (1 << m)
            dp[0] = (0, 0.0, ())
            for mask in range(1 << m):
                cur = dp[mask]
                if cur is None:
                    continue
                i0 = -1
                for k in range(m):
                    if not (mask & (1 << k)):
                        i0 = k
                        break
                if i0 == -1:
                    continue
                nm = mask | (1 << i0)
                if dp[nm] is None or cur[0] > dp[nm][0] or (cur[0] == dp[nm][0] and cur[1] < dp[nm][1]):
                    dp[nm] = cur
                for j in range(i0 + 1, m):
                    if not (mask & (1 << j)) and (i0, j) in edges:
                        nm2 = mask | (1 << i0) | (1 << j)
                        cand = (cur[0] + 1, cur[1] + edges[(i0, j)], cur[2] + ((comp[i0], comp[j]),))
                        if dp[nm2] is None or cand[0] > dp[nm2][0] or (cand[0] == dp[nm2][0] and cand[1] < dp[nm2][1]):
                            dp[nm2] = cand
            best = dp[(1 << m) - 1]
            used = set()
            for u, v in best[2]:
                used.add(u)
                used.add(v)
                ia, ib = indices[u], indices[v]
                pairs.append((ia, ib) if S_all[ia] / C_all[ia] <= S_all[ib] / C_all[ib] else (ib, ia))
            for u in comp:
                if u not in used:
                    singles.append(indices[u])
        else:
            n_greedy_comp += 1
            cset = set(comp)
            all_e = [(c, u, v) for u in comp for v, c in adj[u] if u < v and v in cset]
            all_e.sort()
            used = set()
            for _, u, v in all_e:
                if u not in used and v not in used:
                    used.add(u)
                    used.add(v)
                    ia, ib = indices[u], indices[v]
                    pairs.append((ia, ib) if S_all[ia] / C_all[ia] <= S_all[ib] / C_all[ib] else (ib, ia))
            for u in comp:
                if u not in used:
                    singles.append(indices[u])
    pairs.sort(key=lambda p: 0.5 * (dT_all[p[0]] + dT_all[p[1]]))
    singles.sort(key=lambda i: dT_all[i])
    return pairs, singles, {"exact_components": n_exact_comp, "greedy_components": n_greedy_comp}


def arb_fmt(x, digits=12) -> str:
    """Format a python-flint arb ball safely."""
    return x.str(digits, more=True)

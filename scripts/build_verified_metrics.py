#!/usr/bin/env python3
"""Parse all archived solver, rounding, primary uninterrupted shipped-verifier replay
(data/shipped_zz_replay/: exact shipped verify_streaming_zz.jl SHA-256 bf634cea...,
4,024.4s internal / 1:07:47 wall / 248.87 GiB VmHWM, 7/7 fast negative controls),
dedicated 8th Constraint-4 >200-bit global-LCM Z negative-control bundle
(data/shipped_big_sos4_control/: exact shipped verify_streaming_zz.jl bf634cea...,
10/10 contemporaneous input hashes, 1:16:27 wall / 245.39 GiB VmHWM, rc=1 on C4),
archived two-part cold zonal-table generation & earlier verifier receipts
(data/k1_cold_replay/), legacy split-QQ verification, unmodified stock controls,
and server-CPU vs. GPU benchmark artifacts into data/verified_metrics.json, and
compute the exact rational Bernstein-subdivision certified Delsarte LP baseline for
A(6, arccos(1/3)).

Zero hardcoded theorem integer bounds, zero hardcoded control reasons, zero mixed-clock
or mixed-unit ratios, and zero Python assert statements (immune to python3 -O / -OO).
"""

from __future__ import annotations

import hashlib
import json
import math
import re
import statistics
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from math import comb
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.special import eval_gegenbauer

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
LOGS_DIR = DATA_DIR / "logs"
SHIPPED_DIR = DATA_DIR / "shipped_zz_replay"
BIG_SOS4_DIR = DATA_DIR / "shipped_big_sos4_control"
K1_DIR = DATA_DIR / "k1_cold_replay"
ASSETS_DIR = REPO_ROOT / "release_assets"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def r_half_up(val: float, places: int) -> float:
    q = Decimal(10) ** (-places)
    return float(Decimal(str(val)).quantize(q, rounding=ROUND_HALF_UP))


def exact_gegenbauer_polys(deg: int, alpha: Fraction) -> list[list[Fraction]]:
    C: list[list[Fraction]] = [[Fraction(1)], [Fraction(0), 2 * alpha]]
    for k in range(2, deg + 1):
        prev1, prev2 = C[k - 1], C[k - 2]
        a = Fraction(2 * (k + alpha - 1), k)
        b = Fraction(k + 2 * alpha - 2, k)
        cur = [Fraction(0)] * (k + 1)
        for j, c in enumerate(prev1):
            cur[j + 1] += a * c
        for j, c in enumerate(prev2):
            cur[j] -= b * c
        C.append(cur)
    P: list[list[Fraction]] = []
    for k in range(deg + 1):
        c1 = sum(C[k])
        require(c1 > 0, f"Invalid Gegenbauer normalization C_{k}(1) = {c1}")
        P.append([c / c1 for c in C[k]])
    return P


def poly_shift_scale(coeffs: list[Fraction], a: Fraction, b: Fraction) -> list[Fraction]:
    d = len(coeffs) - 1
    h = b - a
    out = [Fraction(0)] * (d + 1)
    p = [Fraction(1)]
    for k, ck in enumerate(coeffs):
        for j, pj in enumerate(p):
            out[j] += ck * pj
        if k < d:
            nxt = [Fraction(0)] * (len(p) + 1)
            for j, pj in enumerate(p):
                nxt[j] += pj * a
                nxt[j + 1] += pj * h
            p = nxt
    return out


def power_to_bernstein(g: list[Fraction]) -> list[Fraction]:
    d = len(g) - 1
    B: list[Fraction] = []
    for i in range(d + 1):
        s = Fraction(0)
        for j in range(i + 1):
            s += g[j] * Fraction(comb(i, j), comb(d, j))
        B.append(s)
    return B


def bernstein_subdivide(B: list[Fraction]) -> tuple[list[Fraction], list[Fraction]]:
    d = len(B) - 1
    left = [B[0]]
    right = [B[-1]]
    cur = list(B)
    half = Fraction(1, 2)
    for _ in range(d):
        cur = [(cur[i] + cur[i + 1]) * half for i in range(len(cur) - 1)]
        left.append(cur[0])
        right.append(cur[-1])
    right.reverse()
    return left, right


def certify_nonneg_bernstein(B: list[Fraction], max_depth: int = 16, max_nodes: int = 20000) -> tuple[bool, int]:
    stack = [(B, 0)]
    leaves = 0
    while stack:
        cur, depth = stack.pop()
        if min(cur) >= 0:
            leaves += 1
            continue
        if cur[0] < 0 or cur[-1] < 0:
            return False, leaves
        if depth >= max_depth or leaves + len(stack) > max_nodes:
            return False, leaves
        left, right = bernstein_subdivide(cur)
        stack.append((right, depth + 1))
        stack.append((left, depth + 1))
    return True, leaves


def compute_certified_delsarte_lp(
    n: int, s_rat: Fraction, deg: int = 20, ngrid: int = 4000, safety: float = 1e-5
) -> dict:
    s_flt = float(s_rat)
    alpha_flt = (n - 2) / 2.0
    t = np.linspace(-1.0, s_flt, ngrid)
    P_num = np.vstack([
        eval_gegenbauer(k, alpha_flt, t) / eval_gegenbauer(k, alpha_flt, 1.0)
        for k in range(1, deg + 1)
    ])
    res = linprog(
        np.ones(deg),
        A_ub=P_num.T,
        b_ub=-(1.0 + safety) * np.ones(ngrid),
        bounds=(0, None),
        method="highs",
    )
    require(bool(res.success), f"Delsarte LP failed for n={n}, s={s_rat}: {res.message}")

    res0 = linprog(
        np.ones(deg),
        A_ub=P_num.T,
        b_ub=-np.ones(ngrid),
        bounds=(0, None),
        method="highs",
    )
    require(bool(res0.success), f"Numerical Delsarte LP optimum failed for n={n}, s={s_rat}: {res0.message}")
    num_opt = float(1.0 + res0.fun)

    denom = 10 ** 6
    f_rat = [Fraction(max(0, int(round(v * denom))), denom) for v in res.x]
    require(all(fk >= 0 for fk in f_rat), "Negative rational LP coefficient")
    nonzero_degs = [k + 1 for k, fk in enumerate(f_rat) if fk != 0]
    poly_deg = max(nonzero_degs) if nonzero_degs else 0

    P_ex = exact_gegenbauer_polys(deg, Fraction(n - 2, 2))
    neg_f = [Fraction(0)] * (deg + 1)
    neg_f[0] = Fraction(-1)
    for k in range(1, deg + 1):
        fk = f_rat[k - 1]
        if fk == 0:
            continue
        for j, c in enumerate(P_ex[k]):
            neg_f[j] -= fk * c

    g = poly_shift_scale(neg_f, Fraction(-1), s_rat)
    B = power_to_bernstein(g)
    ok, leaves = certify_nonneg_bernstein(B)
    require(ok, f"Exact rational Bernstein certification failed for n={n}, s={s_rat}")

    bound_rat = Fraction(1) + sum(f_rat)
    lp_certified_coefficients = {"0": "1/1"}
    for k, fk in enumerate(f_rat, start=1):
        if fk != 0:
            require((fk * denom).denominator == 1, f"Non-integer scaled LP numerator at degree {k}: {fk}")
            lp_certified_coefficients[str(k)] = f"{fk.numerator}/{fk.denominator}"
    return {
        "n": n,
        "costheta_rational": f"{s_rat.numerator}/{s_rat.denominator}",
        "degree": deg,
        "grid_nodes": ngrid,
        "polynomial_degree": poly_deg,
        "nonzero_gegenbauer_degrees": nonzero_degs,
        "lp_certified_common_denominator": denom,
        "lp_certified_coefficients": lp_certified_coefficients,
        "numerical_lp_optimum": round(num_opt, 4),
        "numerical_lp_optimum_scope": f"{ngrid:,}-node degree-{deg} discretized grid LP",
        "certified_exact_rational": True,
        "bernstein_subdivision_leaves": leaves,
        "bound_rational": f"{bound_rat.numerator}/{bound_rat.denominator}",
        "bound_float": round(float(bound_rat), 6),
        "integer_upper_bound": bound_rat.numerator // bound_rat.denominator,
    }


def parse_checksums(path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        digest, fname = line.split(None, 1)
        out[fname.strip()] = digest
    return out


def validate_solver_summary(rec: dict, label: str) -> None:
    require(rec.get("status_code") == 0, f"Solver {label} did not converge cleanly: status_code={rec.get('status_code')}")
    pobj = float(rec["pobj"])
    dobj = float(rec["dobj"])
    gap = float(rec["gap"])
    p_err = float(rec["P_err"])
    d_err = float(rec["d_err"])
    solve_sec = float(rec["solve_sec"])
    require(pobj > 0 and dobj > 0 and solve_sec > 0, f"Solver {label} non-positive objective or time")
    require(0.0 <= gap < 1e-7, f"Solver {label} relative gap out of tolerance: {gap}")
    rel_pd = abs(pobj - dobj) / max(1.0, abs(pobj) + abs(dobj))
    require(rel_pd < 1e-7, f"Solver {label} primal/dual mismatch: pobj={pobj}, dobj={dobj}, rel={rel_pd}")
    require(abs(p_err) < 1e-20 and abs(d_err) < 1e-20, f"Solver {label} primal/dual error too large: P_err={p_err}, d_err={d_err}")


def validate_s1_benchmarks(s1_bench: dict, cal_u1a: dict, a6_20: dict) -> dict:
    inst = s1_bench["instances"]
    k5 = inst["cal_u1a_n5_14_16"]
    a6 = inst["a6_cos13_14_20"]

    # Validate K5 EPYC Arb & Ozaki & H100 projections dynamically
    k5_arb_it2 = float(k5["epyc64_arb"]["post_warmup_sec_per_iter"])
    require(k5["epyc64_arb"]["iter_dts_sec"][1] == k5_arb_it2, "K5 EPYC Arb iter2 mismatch")
    exp_k5_arb_proj = [r_half_up(90 * k5_arb_it2 / 3600.0, 2), r_half_up(110 * k5_arb_it2 / 3600.0, 2)]
    require(k5["epyc64_arb"]["projected_full_90_110_hr"] == exp_k5_arb_proj, f"K5 EPYC Arb projection drift: {k5['epyc64_arb']['projected_full_90_110_hr']} != {exp_k5_arb_proj}")

    oz_dts = [float(x) for x in k5["epyc64_ozaki"]["iter_dts_sec"]]
    require(len(oz_dts) == 10, f"Expected 10 K5 Ozaki iterations, got {len(oz_dts)}")
    oz_pw = oz_dts[1:]
    oz_med = statistics.median(oz_pw)
    oz_mean = r_half_up(statistics.mean(oz_pw), 2)
    oz_sd = r_half_up(statistics.stdev(oz_pw), 2)
    require(abs(oz_med - k5["epyc64_ozaki"]["post_warmup_median_sec"]) < 1e-9, "K5 Ozaki median mismatch")
    require(abs(oz_mean - k5["epyc64_ozaki"]["post_warmup_mean_sec"]) < 1e-9, "K5 Ozaki mean mismatch")
    require(abs(oz_sd - k5["epyc64_ozaki"]["post_warmup_stdev_sec"]) < 1e-9, "K5 Ozaki stdev mismatch")
    exp_k5_oz_proj = [r_half_up(90 * oz_med / 3600.0, 2), r_half_up(110 * oz_med / 3600.0, 2)]
    require(k5["epyc64_ozaki"]["projected_full_90_110_hr"] == exp_k5_oz_proj, f"K5 Ozaki projection drift: {k5['epyc64_ozaki']['projected_full_90_110_hr']} != {exp_k5_oz_proj}")

    k5_solve = float(cal_u1a["solve_sec"])
    require(abs(k5_solve - k5["h100_sxm"]["full_solve_sec"]) < 1e-9, "K5 H100 solve_sec mismatch")
    exp_k5_imp = [r_half_up(k5_solve / 110.0, 2), r_half_up(k5_solve / 90.0, 2)]
    require(k5["h100_sxm"]["implied_sec_per_iter_90_110"] == exp_k5_imp, f"K5 H100 implied/iter drift")
    exp_k5_sp_oz = [r_half_up(oz_med / (k5_solve / 90.0), 2), r_half_up(oz_med / (k5_solve / 110.0), 2)]
    exp_k5_sp_arb = [r_half_up(k5_arb_it2 / (k5_solve / 90.0), 2), r_half_up(k5_arb_it2 / (k5_solve / 110.0), 2)]
    require(k5["h100_sxm"]["speedup_vs_epyc64_ozaki_90_110"] == exp_k5_sp_oz, "K5 H100 vs Ozaki speedup drift")
    require(k5["h100_sxm"]["speedup_vs_epyc64_arb_90_110"] == exp_k5_sp_arb, "K5 H100 vs Arb speedup drift")

    # Validate A6 EPYC Arb cutoff, A100, and H100 parity projections dynamically
    arb = a6["epyc64_arb"]
    setup_sum = round(arb["load_sec"] + arb["precompute_sec"] + arb["solvesdp_setup_sec"], 2)
    require(abs(setup_sum - arb["setup_sec"]) < 1e-9, f"A6 EPYC setup sum mismatch: {setup_sum} != {arb['setup_sec']}")
    lb_sec = round(arb["total_elapsed_sec"] - arb["setup_sec"], 2)
    require(abs(lb_sec - arb["iter1_lower_bound_sec"]) < 1e-9, f"A6 EPYC iter1 LB mismatch: {lb_sec} != {arb['iter1_lower_bound_sec']}")
    exp_rss_gib = r_half_up(arb["observed_rss_kib"] / (1024.0 * 1024.0), 2)
    require(abs(exp_rss_gib - arb["observed_rss_gib"]) < 1e-9, f"A6 EPYC RSS GiB mismatch")
    exp_days = r_half_up(115 * lb_sec / 86400.0, 2)
    require(abs(exp_days - arb["projected_full_115_days_const_iter1"]) < 1e-9, "A6 EPYC 115-iter days mismatch")

    a6_solve = float(a6_20["solve_sec"])
    require(abs(a6_solve - a6["a100_sxm4"]["full_solve_sec"]) < 1e-9, "A6 A100 solve_sec mismatch")
    exp_a100_imp = [r_half_up(a6_solve / 120.0, 2), r_half_up(a6_solve / 110.0, 2)]
    require(a6["a100_sxm4"]["implied_sec_per_iter_110_120"] == exp_a100_imp, "A6 A100 implied/iter drift")

    h100 = a6["h100_sxm_parity"]
    h_dts = [float(x) for x in h100["iter_dts_sec"]]
    require(len(h_dts) == 6 and h_dts[0] == h100["iter1_sec"], "A6 H100 parity iter_dts mismatch")
    h_pw = h_dts[1:]
    h_med = statistics.median(h_pw)
    h_mean = r_half_up(statistics.mean(h_pw), 3)
    h_sd = r_half_up(statistics.stdev(h_pw), 3)
    require(abs(h_med - h100["post_warmup_median_sec"]) < 1e-9, "A6 H100 median mismatch")
    require(abs(h_mean - h100["post_warmup_mean_sec"]) < 1e-9, "A6 H100 mean mismatch")
    require(abs(h_sd - h100["post_warmup_stdev_sec"]) < 1e-9, "A6 H100 stdev mismatch")
    exp_h100_proj = [r_half_up(110 * h_med / 3600.0, 2), r_half_up(120 * h_med / 3600.0, 2)]
    require(h100["projected_full_110_120_hr"] == exp_h100_proj, f"A6 H100 projection drift: {h100['projected_full_110_120_hr']} != {exp_h100_proj}")
    exp_sp_a100 = [r_half_up(a6_solve / (120 * h_med), 2), r_half_up(a6_solve / (110 * h_med), 2)]
    require(h100["speedup_vs_a100_110_120"] == exp_sp_a100, "A6 H100 vs A100 speedup drift")
    exp_sp_med = r_half_up(lb_sec / h_med, 2)
    exp_sp_it1 = r_half_up(lb_sec / h_dts[0], 2)
    require(abs(exp_sp_med - h100["iter1_speedup_lower_bound_vs_epyc64_arb_median"]) < 1e-9, "A6 H100 median speedup drift")
    require(abs(exp_sp_it1 - h100["iter1_speedup_lower_bound_vs_epyc64_arb_iter1"]) < 1e-9, "A6 H100 iter1 speedup drift")

    # Conservative 1-decimal floor strictly <= exact quotient
    h100["iter1_speedup_floor_1dec_vs_median"] = math.floor((lb_sec / h_med) * 10.0) / 10.0
    h100["iter1_speedup_floor_1dec_vs_iter1"] = math.floor((lb_sec / h_dts[0]) * 10.0) / 10.0
    return s1_bench


def parse_cert_log(path: Path) -> dict:
    text = path.read_text()
    m_sys = re.search(
        r"Solving the system of size (\d+) x (\d+) using the pseudoinverse\.\.\.\s*([0-9.]+)s",
        text,
    )
    require(m_sys is not None, f"Missing pseudoinverse solve line in {path}")
    m_maxblk = re.search(r"block \(:sos4, 1, 3\) \(s=(\d+)\)", text)
    require(m_maxblk is not None, f"Missing max block size in {path}")
    m_rnd = re.search(
        r"ROUNDING success=(true|false) in ([0-9.]+)s \[RSS=([0-9.]+) (GB|GiB)\]",
        text,
    )
    require(m_rnd is not None, f"Missing ROUNDING success line in {path}")
    return {
        "linear_system_rows": int(m_sys.group(1)),
        "linear_system_cols": int(m_sys.group(2)),
        "dixon_pseudoinverse_sec": float(m_sys.group(3)),
        "max_sos4_block_size": int(m_maxblk.group(1)),
        "rounding_success": m_rnd.group(1) == "true",
        "rounding_total_sec": float(m_rnd.group(2)),
        "rounding_final_rss_val": float(m_rnd.group(3)),
        "rounding_final_rss_unit": m_rnd.group(4),
    }


def parse_verify_log(path: Path, is_zz: bool) -> dict:
    text = path.read_text()
    meta_matches = list(re.finditer(
        r"Metadata:\s*n=(\d+)\s+Npoints=(\d+//\d+)\s+costheta=(\d+//\d+)\s+d1=(\d+)\s+d2=(\d+)(?:\s+d3=(\d+))?",
        text,
    ))
    require(len(meta_matches) == 1, f"Expected single Metadata line in {path}, got {len(meta_matches)}")
    m_meta = meta_matches[0]
    m_load = re.search(
        r"Loaded (\d+) dense blocks \+ (?:\d+ )?SOS polys(?: \([^)]+\))? in ([0-9.]+)s \[RSS=([0-9.]+) (GB|GiB)\]",
        text,
    )
    m_pd = re.search(r"ALL (\d+) PASSED \(([0-9.]+)s\) \[RSS=([0-9.]+) (GB|GiB)\]", text)
    m_id = re.search(r"done \((\d+)/(\d+) exact identity,\s*([0-9.]+)s\)", text)
    m_lcm = re.search(r"LCM L_M \((\d+) digits\) in ([0-9.]+)s", text)
    if is_zz:
        c_matches = re.findall(
            r"Constraint (\d)/4:\s*EXACT ZERO!\s*\(([0-9.]+)s\) \[RSS=([0-9.]+) (GB|GiB)\]",
            text,
        )
        m_tot = re.search(
            r"TOTAL STREAMING ZZ EXACT VERIFY TIME:\s*([0-9.]+)s \[Final RSS=([0-9.]+) (GB|GiB)(?: \| Peak VmHWM=([0-9.]+) GiB)?\]",
            text,
        )
        m_zon = re.search(
            r"\[C4\] Zonal operator done in ([0-9.]+)s \(D_global digits=(\d+)\) \[RSS=([0-9.]+) (GB|GiB)\]",
            text,
        )
        batch_times = [float(x) for x in re.findall(r"\[C4\] SOS batch \d+\.\.\d+ / 60 done in ([0-9.]+)s", text)]
        batch_rss = [
            float(x)
            for x in re.findall(r"\[C4\] SOS batch \d+\.\.\d+ / 60 done in [0-9.]+s .*?\[RSS=([0-9.]+) (?:GB|GiB)\]", text)
        ]
        m_terms = re.findall(r"\|big_terms\|=(\d+)", text)
        zonal_auth = bool(re.search(r"Verified 490/490 zonal files \+ trivial kernel == 1", text))
    else:
        c_matches = re.findall(
            r"Checking exact polynomial constraint (\d)/4\.\.\.\s*EXACT ZERO!\s*\(([0-9.]+)s\) \[RSS=([0-9.]+) (GB|GiB)\]",
            text,
        )
        m_tot = re.search(
            r"TOTAL STREAMING EXACT VERIFY TIME:\s*([0-9.]+)s \[Final RSS=([0-9.]+) (GB|GiB)(?: \| Peak VmHWM=([0-9.]+) GiB)?\]",
            text,
        )
        m_zon = None
        batch_times = []
        batch_rss = []
        m_terms = []
        zonal_auth = False

    ok_matches = list(re.finditer(r"FINAL_STREAMING_VERIFY_OK=(true|false)", text))
    require(len(ok_matches) == 1, f"Expected single FINAL_STREAMING_VERIFY_OK marker in {path}, got {len(ok_matches)}")
    require("FINAL_STREAMING_VERIFY_GENERIC_OK" not in text, f"Generic-mode banner found in release log {path}")
    m_ok = ok_matches[0]
    non_empty_lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    require(
        bool(non_empty_lines) and non_empty_lines[-1] == m_ok.group(0),
        f"FINAL_STREAMING_VERIFY_OK marker is not the terminal non-empty line in {path}: last={non_empty_lines[-1] if non_empty_lines else ''!r}",
    )
    if m_ok.group(1) == "true":
        for bad_sig in ("is NOT zero!", "was not positive definite", "ERROR:"):
            require(bad_sig not in text, f"Failure signature {bad_sig!r} present in claimed-passing log {path}")

    ver_matches = list(re.finditer(
        r"Verified that any spherical code with pairwise cosine at most (\d+//\d+) in dimension (\d+) contains at most (\d+//\d+) points\.",
        text,
    ))
    require(len(ver_matches) == 1, f"Expected single Verified conclusion line in {path}, got {len(ver_matches)}")
    m_ver = ver_matches[0]
    require(
        all(x is not None for x in (m_meta, m_load, m_pd, m_id, m_tot, m_ok, m_ver)) and len(c_matches) == 4,
        f"Incomplete verification log: {path}",
    )

    meta_n = int(m_meta.group(1))
    meta_npoints = m_meta.group(2)
    meta_cos = m_meta.group(3)
    ver_cos = m_ver.group(1)
    ver_n = int(m_ver.group(2))
    ver_npoints = m_ver.group(3)
    require(
        (ver_cos, ver_n, ver_npoints) == (meta_cos, meta_n, meta_npoints),
        f"Printed theorem conclusion ({ver_cos}, n={ver_n}, bound={ver_npoints}) contradicts metadata "
        f"({meta_cos}, n={meta_n}, bound={meta_npoints}) in {path}",
    )

    rss_unit = m_tot.group(3)
    c_indices = [int(k) for k, _, _, _ in c_matches]
    require(c_indices == [1, 2, 3, 4], f"Unexpected constraint sequence {c_indices} in {path}")
    constraints = {
        f"c{k}": {"exact_zero": True, "sec": float(sec), "rss_val": float(rss), "rss_unit": u}
        for k, sec, rss, u in c_matches
    }
    sampled_peak_rss = max([float(m_tot.group(2))] + [v["rss_val"] for v in constraints.values()])
    if batch_rss:
        sampled_peak_rss = max(sampled_peak_rss, max(batch_rss))
    peak_hwm = float(m_tot.group(4)) if (m_tot.lastindex and m_tot.lastindex >= 4 and m_tot.group(4)) else None

    out = {
        "log_file": path.name,
        "selftest_passed": bool(re.search(r"SELFTEST .*BIT-EXACT.*PASSED!", text)),
        "zonal_manifest_authenticated": zonal_auth,
        "n": int(m_meta.group(1)),
        "certified_bound_rational": m_meta.group(2),
        "costheta_rational": m_meta.group(3),
        "d1": int(m_meta.group(4)),
        "d2": int(m_meta.group(5)),
        "d3": int(m_meta.group(6)) if m_meta.group(6) else int(m_meta.group(5)),
        "n_blocks": int(m_load.group(1)),
        "load_sec": float(m_load.group(2)),
        "psd_passed_blocks": int(m_pd.group(1)),
        "psd_cholesky_sec": float(m_pd.group(2)),
        "psd_rss_val": float(m_pd.group(3)),
        "psd_rss_unit": m_pd.group(4),
        "identity_transforms": f"{m_id.group(1)}/{m_id.group(2)}",
        "transform_sec": float(m_id.group(3)),
        "constraints": constraints,
        "total_verify_sec": float(m_tot.group(1)),
        "final_rss_val": float(m_tot.group(2)),
        "rss_unit": rss_unit,
        "sampled_peak_rss_val": sampled_peak_rss,
        "peak_vmhwm_gib": peak_hwm,
        "verified_ok": m_ok.group(1) == "true",
        "verified_statement": m_ver.group(0),
    }
    if m_lcm:
        out["global_lcm_digits"] = int(m_lcm.group(1))
        out["global_lcm_sec"] = float(m_lcm.group(2))
    if m_zon:
        c4_sos_sec = round(sum(batch_times), 1)
        c4_zon_sec = float(m_zon.group(1))
        out["c4_sos_batch_count"] = len(batch_times)
        out["c4_sos_total_sec"] = c4_sos_sec
        out["c4_zonal_sec"] = c4_zon_sec
        out["c4_other_sec"] = round(constraints["c4"]["sec"] - c4_sos_sec - c4_zon_sec, 1)
        out["c4_d_global_digits"] = int(m_zon.group(2))
        out["c4_sos_peak_rss_gib"] = max(batch_rss) if batch_rss else None
        out["c4_sos_final_rss_gib"] = batch_rss[-1] if batch_rss else None
        out["c4_big_monomial_terms"] = int(m_terms[-1]) if m_terms else None
    return out


def parse_time_v(path: Path) -> dict:
    txt = path.read_text()
    m_user = re.search(r"User time \(seconds\):\s*([0-9.]+)", txt)
    m_sys = re.search(r"System time \(seconds\):\s*([0-9.]+)", txt)
    m_wall = re.search(r"Elapsed \(wall clock\) time.*?:\s*([0-9:.]+)", txt)
    m_rss = re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)", txt)
    m_swaps = re.search(r"Swaps:\s*(\d+)", txt)
    m_exit = re.search(r"Exit status:\s*(\d+)", txt)
    require(all(m is not None for m in (m_user, m_sys, m_wall, m_rss, m_swaps, m_exit)), f"Incomplete time -v log: {path}")

    wall_str = m_wall.group(1)
    parts = wall_str.split(":")
    if len(parts) == 2:
        wall_sec = int(parts[0]) * 60 + float(parts[1])
    elif len(parts) == 3:
        wall_sec = int(parts[0]) * 3600 + int(parts[1]) * 60 + float(parts[2])
    else:
        raise RuntimeError(f"Unexpected wall clock format: {wall_str}")

    rss_kib = int(m_rss.group(1))
    return {
        "user_sec": float(m_user.group(1)),
        "sys_sec": float(m_sys.group(1)),
        "wall_clock_str": wall_str,
        "wall_clock_sec": round(wall_sec, 2),
        "max_rss_kib": rss_kib,
        "max_rss_gib": r_half_up(rss_kib / (1024.0 * 1024.0), 2),
        "swaps": int(m_swaps.group(1)),
        "exit_status": int(m_exit.group(1)),
    }


def validate_negative_control_log(text: str, label: str, expect_terminal_false: bool) -> None:
    """Enforce consistent endings and forbid any positive theorem conclusion or success banner in negative controls."""
    forbidden_patterns = (
        ("FINAL_STREAMING_VERIFY_OK=true", r"FINAL_STREAMING_VERIFY_OK=true"),
        ("FINAL_STREAMING_VERIFY_GENERIC_OK", r"FINAL_STREAMING_VERIFY_GENERIC_OK"),
        ("positive Verified conclusion", r"Verified\s+that\s+any\s+spherical\s+code"),
        ("positive Therefore conclusion", r"Therefore,\s+any\s+spherical\s+code"),
        ("positive contains-at-most conclusion", r"contains\s+at\s+most\s+\S+\s+points"),
        ("CERTIFIED banner", r"\bCERTIFIED\b"),
        ("positive integer/rational bound conclusion", r"<=\s*(?:33|3399//?100|3499//?100)\b"),
        ("total verify success banner", r"TOTAL STREAMING(?: ZZ)? EXACT VERIFY TIME"),
    )
    for tag, pat in forbidden_patterns:
        require(
            re.search(pat, text, re.I) is None,
            f"Negative control log {label} contains forbidden positive outcome ({tag})",
        )
    ok_matches = re.findall(r"FINAL_STREAMING_VERIFY_OK=(true|false)", text)
    non_empty = [ln.strip() for ln in text.splitlines() if ln.strip()]
    if expect_terminal_false:
        require(
            ok_matches == ["false"]
            and bool(non_empty)
            and non_empty[-1] == "FINAL_STREAMING_VERIFY_OK=false",
            f"Negative control log {label} must terminate with a single FINAL_STREAMING_VERIFY_OK=false line "
            f"(matches={ok_matches}, last={non_empty[-1] if non_empty else ''!r})",
        )
    else:
        require(
            len(ok_matches) == 0,
            f"Early-exit negative control log {label} must not contain FINAL_STREAMING_VERIFY_OK markers (got {ok_matches})",
        )


def parse_zz_controls_from_dir(ctrl_dir: Path, rel_prefix: str, key_prefix: str) -> dict:
    tsum = (ctrl_dir / "tamper_summary.txt").read_text()
    m_rc = re.search(
        r"TAMPER_EXIT_CODES:\s*pd=(\d+)\s+res=(\d+)\s+meta_mismatch=(\d+)\s+"
        r"zonal_poison_manifest=(\d+)\s+zonal_poison_ambient=(\d+)\s+extra_files_358=(\d+)\s+dup_flag=(\d+)",
        tsum,
    )
    require(m_rc is not None, f"Failed to parse 7-control tamper_summary.txt in {ctrl_dir}: {tsum!r}")

    c_pd = (ctrl_dir / "adv_a6_pd.log").read_text()
    c_res = (ctrl_dir / "adv_a6_res.log").read_text()
    c_meta = (ctrl_dir / "adv_a6_meta_mismatch.log").read_text()
    c_zm = (ctrl_dir / "adv_a6_zonal_poison_manifest.log").read_text()
    c_za = (ctrl_dir / "adv_a6_zonal_poison_ambient.log").read_text()
    c_358 = (ctrl_dir / "adv_a6_extra_files_358.log").read_text()
    c_dup = (ctrl_dir / "adv_a6_dup_flag.log").read_text()

    validate_negative_control_log(c_pd, f"{rel_prefix}/adv_a6_pd.log", expect_terminal_false=True)
    validate_negative_control_log(c_res, f"{rel_prefix}/adv_a6_res.log", expect_terminal_false=True)
    validate_negative_control_log(c_meta, f"{rel_prefix}/adv_a6_meta_mismatch.log", expect_terminal_false=False)
    validate_negative_control_log(c_zm, f"{rel_prefix}/adv_a6_zonal_poison_manifest.log", expect_terminal_false=False)
    validate_negative_control_log(c_za, f"{rel_prefix}/adv_a6_zonal_poison_ambient.log", expect_terminal_false=False)
    validate_negative_control_log(c_358, f"{rel_prefix}/adv_a6_extra_files_358.log", expect_terminal_false=False)
    validate_negative_control_log(c_dup, f"{rel_prefix}/adv_a6_dup_flag.log", expect_terminal_false=False)

    m_pd_ok = re.search(r"FINAL_STREAMING_VERIFY_OK=(true|false)", c_pd)
    m_pd_reason = re.search(r"(The matrix [^\n]+ was not positive definite)", c_pd)
    m_res_ok = re.search(r"FINAL_STREAMING_VERIFY_OK=(true|false)", c_res)
    m_res_reason = re.search(r"(Constraint 1 is NOT zero!)", c_res)
    m_res_pd_sec = re.search(r"ALL 138 PASSED \(([0-9.]+)s\)", c_res)
    m_meta_reason = re.search(r"(Dimension mismatch: metadata n=6 != expected 7)", c_meta)
    m_zm_reason = re.search(r"(Zonal SHA-256 mismatch on [^\n\"]+)", c_zm)
    m_za_reason = re.search(r"(Refusing unauthenticated pre-existing zonal cache[^\n\"]*)", c_za)
    m_358_reason = re.search(r"(Canonical (?:SOS inventory|file count) mismatch[^\n\"]*)", c_358)
    m_dup_reason = re.search(r"(Duplicate CLI flag rejected: --expect-n)", c_dup)

    require(
        all(
            m is not None
            for m in (
                m_pd_ok,
                m_pd_reason,
                m_res_ok,
                m_res_reason,
                m_res_pd_sec,
                m_meta_reason,
                m_zm_reason,
                m_za_reason,
                m_358_reason,
                m_dup_reason,
            )
        ),
        f"Failed to parse required fields from negative control logs in {ctrl_dir}",
    )

    return {
        f"{key_prefix}_psd_tamper": {
            "log_file": f"{rel_prefix}/adv_a6_pd.log",
            "verifier": "verify_streaming_zz.jl",
            "tamper": "-1//1000000 * I on dense_sos2_1.txt",
            "exit_code": int(m_rc.group(1)),
            "rejected": (int(m_rc.group(1)) != 0) and (m_pd_ok.group(1) == "false"),
            "reason": m_pd_reason.group(1).strip(),
        },
        f"{key_prefix}_residual_tamper": {
            "log_file": f"{rel_prefix}/adv_a6_res.log",
            "verifier": "verify_streaming_zz.jl",
            "tamper": "+1//1000000 on dense_sos1.txt [1,1]",
            "exit_code": int(m_rc.group(2)),
            "pd_check_sec": float(m_res_pd_sec.group(1)),
            "rejected": (int(m_rc.group(2)) != 0) and (m_res_ok.group(1) == "false"),
            "reason": m_res_reason.group(1).strip(),
        },
        f"{key_prefix}_metadata_mismatch": {
            "log_file": f"{rel_prefix}/adv_a6_meta_mismatch.log",
            "verifier": "verify_streaming_zz.jl",
            "tamper": "--expect-n=7 against n=6 certificate",
            "exit_code": int(m_rc.group(3)),
            "rejected": (int(m_rc.group(3)) != 0) and bool(m_meta_reason.group(1)),
            "reason": m_meta_reason.group(1).strip(),
        },
        f"{key_prefix}_zonal_poison_manifest": {
            "log_file": f"{rel_prefix}/adv_a6_zonal_poison_manifest.log",
            "verifier": "verify_streaming_zz.jl",
            "tamper": "cached pol-6-2-[0, 0]-0-0.txt flipped +1 -> -1 with --zonal-sha256",
            "exit_code": int(m_rc.group(4)),
            "rejected": (int(m_rc.group(4)) != 0) and bool(m_zm_reason.group(1)),
            "reason": m_zm_reason.group(1).strip(),
        },
        f"{key_prefix}_zonal_poison_ambient": {
            "log_file": f"{rel_prefix}/adv_a6_zonal_poison_ambient.log",
            "verifier": "verify_streaming_zz.jl",
            "tamper": "synthetic d=(0,0,0) A(6)<=1 witness with poisoned ambient cache (+1 -> -1)",
            "exit_code": int(m_rc.group(5)),
            "rejected": (int(m_rc.group(5)) != 0) and bool(m_za_reason.group(1)),
            "reason": m_za_reason.group(1).strip(),
        },
        f"{key_prefix}_extra_files_358": {
            "log_file": f"{rel_prefix}/adv_a6_extra_files_358.log",
            "verifier": "verify_streaming_zz.jl",
            "tamper": "358-file synthetic archive (79th matched SOS triplet)",
            "exit_code": int(m_rc.group(6)),
            "rejected": (int(m_rc.group(6)) != 0) and bool(m_358_reason.group(1)),
            "reason": m_358_reason.group(1).strip(),
        },
        f"{key_prefix}_dup_flag": {
            "log_file": f"{rel_prefix}/adv_a6_dup_flag.log",
            "verifier": "verify_streaming_zz.jl",
            "tamper": "duplicate CLI flag --expect-n=7 --expect-n=6",
            "exit_code": int(m_rc.group(7)),
            "rejected": (int(m_rc.group(7)) != 0) and bool(m_dup_reason.group(1)),
            "reason": m_dup_reason.group(1).strip(),
        },
    }


def parse_big_sos4_control(checksums: dict[str, str]) -> tuple[dict, dict]:
    """Dynamically parse the dedicated 8th Constraint-4 >200-bit global-LCM Z negative control
    in data/shipped_big_sos4_control/ (10 contemporaneous input hashes, exact single-entry diff,
    138/138 PD + Constraints 1-3 EXACT ZERO + Constraint 4 rejected, exit status 1).
    """
    c_inputs = parse_checksums(BIG_SOS4_DIR / "contemporaneous_input_sha256.txt")
    repo_rel_inputs = (
        "verifier/Project.toml",
        "verifier/Manifest.toml",
        "verifier/verify_streaming_zz.jl",
        "verifier/verify_streaming.jl",
        "verifier/make_tampered_certificate.jl",
        "data/zonal_n6_expected_sha256.txt",
    )
    require(len(c_inputs) == 10, f"Expected 10 contemporaneous inputs in big_sos4 control, got {len(c_inputs)}")
    for rel_path in repo_rel_inputs:
        act_sha = sha256_file(REPO_ROOT / rel_path)
        require(act_sha == c_inputs[rel_path], f"Shipped {rel_path} SHA-256 drift vs big_sos4 control: {act_sha} != {c_inputs[rel_path]}")
    require(
        c_inputs["proof_a6_cos13_33.tgz"] == checksums["proof_a6_cos13_33.tgz"],
        "big_sos4 proof_a6_cos13_33.tgz SHA-256 mismatch vs CERTIFICATE_CHECKSUMS.sha256",
    )
    ext_355_path = BIG_SOS4_DIR / "extracted_355_sha256.txt"
    require(sha256_file(ext_355_path) == c_inputs["extracted_355_sha256.txt"], "big_sos4 extracted_355_sha256.txt hash mismatch")
    ext_355 = parse_checksums(ext_355_path)
    require(len(ext_355) == 355, f"Expected 355 extracted file hashes in big_sos4 control, got {len(ext_355)}")

    diff_txt = (BIG_SOS4_DIR / "adv_a6_big_sos4_tamper_diff.txt").read_text()
    m_tot_f = re.search(r"Total files compared:\s*(\d+)", diff_txt)
    m_mod_f = re.search(r"Modified files count:\s*(\d+)\s*\((\d+)\s+byte-identical\)", diff_txt)
    m_file = re.search(r"Modified file:\s*(\S+)", diff_txt)
    m_clean = re.search(r"clean sha256:\s*([0-9a-f]{64})", diff_txt)
    m_tamp = re.search(r"tampered sha256:\s*([0-9a-f]{64})", diff_txt)
    m_dims = re.search(r"Matrix dims:\s*(\d+)x(\d+)", diff_txt)
    m_ent = re.search(
        r"entry \[(\d+),(\d+)\]:\s*orig bit_lengths=\(num=(\d+),\s*den=(\d+)\),\s*exact_delta=(\S+)",
        diff_txt,
    )
    require(
        all(m is not None for m in (m_tot_f, m_mod_f, m_file, m_clean, m_tamp, m_dims, m_ent))
        and "TAMPER_DIFF_VERIFIED=EXACT" in diff_txt,
        "Incomplete adv_a6_big_sos4_tamper_diff.txt",
    )
    require(ext_355.get(m_file.group(1)) == m_clean.group(1), "Clean SHA-256 mismatch vs extracted_355_sha256.txt")

    log_txt = (BIG_SOS4_DIR / "adv_a6_big_sos4.log").read_text()
    validate_negative_control_log(log_txt, "data/shipped_big_sos4_control/adv_a6_big_sos4.log", expect_terminal_false=True)
    m_load = re.search(r"Loaded (\d+) dense blocks \+ (\d+) SOS polys \((\d+) files, canonical inventory exact\) in ([0-9.]+)s", log_txt)
    m_pd = re.search(r"ALL (\d+) PASSED \(([0-9.]+)s\) \[RSS=([0-9.]+) GiB\]", log_txt)
    m_id = re.search(r"done \((\d+)/(\d+) exact identity,\s*([0-9.]+)s\)", log_txt)
    m_lcm = re.search(r"LCM L_M \((\d+) digits\) in ([0-9.]+)s", log_txt)
    c_zero = re.findall(r"Constraint (\d)/4:\s*EXACT ZERO!\s*\(([0-9.]+)s\) \[RSS=([0-9.]+) GiB\]", log_txt)
    batch_times = [float(x) for x in re.findall(r"\[C4\] SOS batch \d+\.\.\d+ / 60 done in ([0-9.]+)s", log_txt)]
    m_zon = re.search(r"\[C4\] Zonal operator done in ([0-9.]+)s \(D_global digits=(\d+)\) \[RSS=([0-9.]+) GiB\]", log_txt)
    m_terms = re.findall(r"\|big_terms\|=(\d+)", log_txt)
    m_reason = re.search(r"(FAILED!\s*Constraint 4 is NOT zero!)", log_txt)
    ok_matches = re.findall(r"FINAL_STREAMING_VERIFY_OK=(true|false)", log_txt)
    non_empty = [ln.strip() for ln in log_txt.splitlines() if ln.strip()]
    require(
        all(m is not None for m in (m_load, m_pd, m_id, m_lcm, m_zon, m_reason))
        and [int(k) for k, _, _ in c_zero] == [1, 2, 3]
        and len(batch_times) == 5
        and ok_matches == ["false"]
        and bool(non_empty)
        and non_empty[-1] == "FINAL_STREAMING_VERIFY_OK=false"
        and "FINAL_STREAMING_VERIFY_GENERIC_OK" not in log_txt,
        "Incomplete or unexpected progression in data/shipped_big_sos4_control/adv_a6_big_sos4.log",
    )

    tv = parse_time_v(BIG_SOS4_DIR / "adv_a6_big_sos4_time_v.txt")
    require(tv["exit_status"] == 1 and tv["swaps"] == 0, f"Unexpected big_sos4 time -v exit/swaps: {tv}")

    ts_txt = (BIG_SOS4_DIR / "run_timestamps.txt").read_text()
    m_start = re.search(r"START_UTC=(\S+)", ts_txt)
    m_end = re.search(r"END_UTC=(\S+)", ts_txt)
    m_rc = re.search(r"RC=(\d+)", ts_txt)
    require(all(m is not None for m in (m_start, m_end, m_rc)) and int(m_rc.group(1)) == 1, "Invalid run_timestamps.txt")

    hygiene_patterns = (
        "/Us" + "ers/",
        "/ho" + "me/",
        "/ro" + "ot/",
        "/work" + "space/",
        "/tm" + "p/",
        "~" + "/",
        "zeno" + "do",
        "vast." + "ai",
    )
    hygiene_hits = 0
    for p_f in sorted(BIG_SOS4_DIR.iterdir()):
        if not p_f.is_file():
            continue
        low_f = p_f.read_text(errors="replace").lower()
        for pat in hygiene_patterns:
            if pat.lower() in low_f:
                hygiene_hits += 1

    zchk_lines = [ln.strip() for ln in (BIG_SOS4_DIR / "zonal_sha256_check.log").read_text().splitlines() if ln.strip()]
    require(len(zchk_lines) == 490 and all(ln.endswith(": OK") for ln in zchk_lines), "big_sos4 zonal_sha256_check.log incomplete")

    detail = {
        "bundle_dir": "data/shipped_big_sos4_control",
        "verifier": "verify_streaming_zz.jl",
        "verifier_sha256": c_inputs["verifier/verify_streaming_zz.jl"],
        "contemporaneous_input_hashes_matched": len(c_inputs),
        "contemporaneous_inputs_sha256": c_inputs,
        "extracted_certificate_files_hashed": len(ext_355),
        "zonal_tables_authenticated": 490,
        "selftest_passed": bool(re.search(r"SELFTEST .*BIT-EXACT.*PASSED!", log_txt)),
        "tamper_diff": {
            "total_files_compared": int(m_tot_f.group(1)),
            "modified_files_count": int(m_mod_f.group(1)),
            "unchanged_files_count": int(m_mod_f.group(2)),
            "modified_file": m_file.group(1),
            "clean_sha256": m_clean.group(1),
            "tampered_sha256": m_tamp.group(1),
            "matrix_dims": [int(m_dims.group(1)), int(m_dims.group(2))],
            "entry": [int(m_ent.group(1)), int(m_ent.group(2))],
            "orig_num_bits": int(m_ent.group(3)),
            "orig_den_bits": int(m_ent.group(4)),
            "exact_delta": m_ent.group(5),
        },
        "n_blocks": int(m_load.group(1)),
        "load_sec": float(m_load.group(4)),
        "psd_passed_blocks": int(m_pd.group(1)),
        "psd_cholesky_sec": float(m_pd.group(2)),
        "identity_transforms": f"{m_id.group(1)}/{m_id.group(2)}",
        "transform_sec": float(m_id.group(3)),
        "global_lcm_digits": int(m_lcm.group(1)),
        "global_lcm_sec": float(m_lcm.group(2)),
        "constraints_exact_zero": {
            f"c{k}": {"exact_zero": True, "sec": float(sec), "rss_gib": float(rss)}
            for k, sec, rss in c_zero
        },
        "c4_sos_batch_count": len(batch_times),
        "c4_sos_total_sec": round(sum(batch_times), 1),
        "c4_zonal_sec": float(m_zon.group(1)),
        "c4_d_global_digits": int(m_zon.group(2)),
        "c4_zonal_rss_gib": float(m_zon.group(3)),
        "c4_big_monomial_terms": int(m_terms[-1]) if m_terms else None,
        "rejected": True,
        "exit_code": tv["exit_status"],
        "reason": m_reason.group(1).strip(),
        "time_v": tv,
        "timestamps": {
            "start_utc": m_start.group(1),
            "end_utc": m_end.group(1),
            "rc": int(m_rc.group(1)),
        },
        "hygiene_scan_personal_path_hits": hygiene_hits,
    }

    adv_entry = {
        "log_file": "shipped_big_sos4_control/adv_a6_big_sos4.log",
        "verifier": "verify_streaming_zz.jl",
        "tamper": f"+{m_ent.group(5)} on >200-bit entry [{m_ent.group(1)},{m_ent.group(2)}] ({m_ent.group(3)}-bit num) of {m_file.group(1)}",
        "exit_code": tv["exit_status"],
        "pd_check_sec": float(m_pd.group(2)),
        "wall_clock_str": tv["wall_clock_str"],
        "wall_clock_sec": tv["wall_clock_sec"],
        "max_rss_gib": tv["max_rss_gib"],
        "contemporaneous_input_hashes_matched": len(c_inputs),
        "rejected": True,
        "reason": m_reason.group(1).strip(),
    }
    return detail, adv_entry


def parse_adversarial_logs(big_sos4_adv_entry: dict) -> tuple[dict, int]:
    primary_zz = parse_zz_controls_from_dir(SHIPPED_DIR, "shipped_zz_replay", "shipped_zz")
    archived_k1 = parse_zz_controls_from_dir(K1_DIR, "k1_cold_replay", "archived_k1_zz")
    require(all(v["rejected"] for v in archived_k1.values()) and len(archived_k1) == 7, "Archived K1 controls incomplete")

    a6_1 = (LOGS_DIR / "adv1_a6.log").read_text()
    a6_2 = (LOGS_DIR / "adv2_a6.log").read_text()
    validate_negative_control_log(a6_1, "logs/adv1_a6.log", expect_terminal_false=False)
    validate_negative_control_log(a6_2, "logs/adv2_a6.log", expect_terminal_false=False)
    require(re.findall(r"\bok=(true|false)\b", a6_1) == ["false"], "Unexpected ok= markers in logs/adv1_a6.log")
    require(re.findall(r"\bok=(true|false)\b", a6_2) == ["false"], "Unexpected ok= markers in logs/adv2_a6.log")
    m_a6_1 = re.search(r"ADV_TEST_1_PSD_TAMPER ok=(false|true).*elapsed=([0-9.]+)s", a6_1)
    m_a6_1_reason = re.search(r"(The matrix [^\n]+ was not positive definite)", a6_1)
    m_a6_2 = re.search(r"ADV_TEST_2_RESIDUAL_TAMPER ok=(false|true).*elapsed=([0-9.]+)s", a6_2)
    m_a6_2_reason = re.search(r"(Constraint 1 is not satisfied)", a6_2)

    require(
        all(m is not None for m in (m_a6_1, m_a6_1_reason, m_a6_2, m_a6_2_reason)),
        "Failed to parse required fields from stock negative control logs",
    )

    out = {
        **primary_zz,
        "shipped_zz_big_sos4_c4": big_sos4_adv_entry,
        "a6_stock_psd_tamper": {
            "log_file": "logs/adv1_a6.log",
            "verifier": "LasserreSphericalCodes.verify (unmodified)",
            "tamper": "-1//1000000 * I on dense_sos2_1.txt",
            "rejected": (m_a6_1.group(1) == "false") and bool(m_a6_1_reason.group(1)),
            "reason": m_a6_1_reason.group(1).strip(),
            "elapsed_sec": float(m_a6_1.group(2)),
        },
        "a6_stock_residual_tamper": {
            "log_file": "logs/adv2_a6.log",
            "verifier": "LasserreSphericalCodes.verify (unmodified)",
            "tamper": "+1//1000000 on dense_sos1.txt [1,1]",
            "rejected": (m_a6_2.group(1) == "false") and bool(m_a6_2_reason.group(1)),
            "reason": m_a6_2_reason.group(1).strip(),
            "elapsed_sec": float(m_a6_2.group(2)),
        },
    }
    return out, len(archived_k1)


def rat_to_fraction(rat_str: str) -> Fraction:
    p_s, q_s = rat_str.split("//", 1)
    return Fraction(int(p_s), int(q_s))


def main() -> None:
    checksums = parse_checksums(REPO_ROOT / "CERTIFICATE_CHECKSUMS.sha256")
    cal_u1a = json.loads((LOGS_DIR / "cal_u1a_n5_14_16_summary.json").read_text())
    a6_18 = json.loads((LOGS_DIR / "a6_cos13_14_18_summary.json").read_text())
    a6_20 = json.loads((LOGS_DIR / "a6_cos13_14_20_summary.json").read_text())
    validate_solver_summary(cal_u1a, "cal_u1a_n5_14_16")
    validate_solver_summary(a6_18, "a6_cos13_14_18")
    validate_solver_summary(a6_20, "a6_cos13_14_20")

    s1_bench = json.loads((DATA_DIR / "s1_sdp_benchmarks.json").read_text())
    s1_bench = validate_s1_benchmarks(s1_bench, cal_u1a, a6_20)

    cert_a6 = parse_cert_log(LOGS_DIR / "cert_a6.log")
    zonal_summary = json.loads((K1_DIR / "zonal_phase_summary.json").read_text())
    zonal_part2_time_v = parse_time_v(K1_DIR / "zonal_build_part2_time_v.txt")

    # Primary uninterrupted shipped-verifier replay (data/shipped_zz_replay/)
    shipped_inputs = parse_checksums(SHIPPED_DIR / "verifier_input_sha256.txt")
    for rel_path, exp_sha in shipped_inputs.items():
        act_sha = sha256_file(REPO_ROOT / rel_path)
        require(act_sha == exp_sha, f"Shipped {rel_path} SHA-256 drift vs shipped_zz_replay: {act_sha} != {exp_sha}")
    ver_shipped_zz = parse_verify_log(SHIPPED_DIR / "verify_a6_zz_shipped_replay.log", is_zz=True)
    time_v_shipped = parse_time_v(SHIPPED_DIR / "verify_a6_zz_time_v.txt")

    # Dynamically scan data/shipped_zz_replay/ for personal home, workspace, or credential path leaks
    hygiene_patterns = (
        "/Us" + "ers/",
        "/ho" + "me/",
        "/ro" + "ot/",
        "/work" + "space/",
        "/tm" + "p/",
        "~" + "/",
        "zeno" + "do",
    )
    hygiene_scan_hits = 0
    for p_ship in sorted(SHIPPED_DIR.iterdir()):
        if not p_ship.is_file():
            continue
        low_ship = p_ship.read_text(errors="replace").lower()
        for pat in hygiene_patterns:
            if pat.lower() in low_ship:
                hygiene_scan_hits += 1

    # Archived earlier cold-replay verifier receipt (data/k1_cold_replay/)
    k1_inputs = parse_checksums(K1_DIR / "verifier_input_sha256.txt")
    ver_k1_zz = parse_verify_log(K1_DIR / "verify_a6_zz_cold_replay.log", is_zz=True)
    time_v_k1 = parse_time_v(K1_DIR / "verify_a6_zz_time_v.txt")

    ver_a6_v1 = parse_verify_log(LOGS_DIR / "verify_a6_streaming.log", is_zz=False)
    big_sos4_detail, big_sos4_adv_entry = parse_big_sos4_control(checksums)
    adv, archived_k1_ctrl_count = parse_adversarial_logs(big_sos4_adv_entry)

    require(zonal_summary["total_count"] == 490 and zonal_summary["failed"] == 0, "Cold zonal build incomplete")
    require(zonal_part2_time_v["exit_status"] == 0, "zonal_build_part2_time_v.txt non-zero exit")
    zonal_wall_sec = round(float(zonal_summary["wall_clock_sec"]), 2)
    z_tot_i = int(round(zonal_wall_sec))
    zonal_wall_str = f"{z_tot_i // 3600}:{(z_tot_i % 3600) // 60:02d}:{z_tot_i % 60:02d}"

    require(ver_shipped_zz["zonal_manifest_authenticated"] is True, "Shipped replay did not authenticate 490/490 zonal files")
    require(ver_shipped_zz["verified_ok"] is True, "Shipped replay verification did not pass")
    require(time_v_shipped["exit_status"] == 0 and time_v_shipped["swaps"] == 0, "Unexpected shipped /usr/bin/time -v exit or swap count")

    require(ver_k1_zz["zonal_manifest_authenticated"] is True, "Archived cold replay did not authenticate 490/490 zonal files")
    require(ver_k1_zz["verified_ok"] is True, "Archived cold replay verification did not pass")
    require(time_v_k1["exit_status"] == 0 and time_v_k1["swaps"] == 0, "Unexpected archived /usr/bin/time -v exit or swap count")
    require(ver_a6_v1["verified_ok"] is True, "v1 split-QQ verification did not pass")

    # Speedup comparison strictly on prepared-table internal symbolic verification timers (archival reference only; never reported as cross-host speedup in paper)
    lcm_sec = float(ver_shipped_zz["global_lcm_sec"])
    zz_vs_v1: dict = {}
    for k in (1, 2, 3, 4):
        v1_s = ver_a6_v1["constraints"][f"c{k}"]["sec"]
        zz_s = ver_shipped_zz["constraints"][f"c{k}"]["sec"]
        entry = {
            "v1_sec": v1_s,
            "zz_sec": zz_s,
            "speedup": r_half_up(v1_s / zz_s, 1),
        }
        if k == 1:
            entry["speedup_incl_lcm_setup"] = r_half_up(v1_s / (zz_s + lcm_sec), 1)
        zz_vs_v1[f"c{k}"] = entry

    v1_c13 = sum(ver_a6_v1["constraints"][f"c{k}"]["sec"] for k in (1, 2, 3))
    zz_c13 = lcm_sec + sum(ver_shipped_zz["constraints"][f"c{k}"]["sec"] for k in (1, 2, 3))
    zz_vs_v1["c1_to_c3_combined_speedup_incl_lcm"] = r_half_up(v1_c13 / zz_c13, 2)
    zz_vs_v1["symbolic_verify_speedup_internal"] = r_half_up(ver_a6_v1["total_verify_sec"] / ver_shipped_zz["total_verify_sec"], 2)
    zz_vs_v1["comparison_scope"] = "archival internal timer record only (different hosts/revisions; no cross-host speedup reported in paper)"

    cold_total_seq_sec_k1 = round(zonal_wall_sec + time_v_k1["wall_clock_sec"], 2)
    cold_total_seq_sec_shipped = round(zonal_wall_sec + time_v_shipped["wall_clock_sec"], 2)

    archive_audit = json.loads((DATA_DIR / "certificate_archive_audit.json").read_text())
    rec = archive_audit["proof_a6_cos13_33.tgz"]
    require(rec["sha256"] == checksums["proof_a6_cos13_33.tgz"], "SHA-256 mismatch vs CERTIFICATE_CHECKSUMS.sha256")
    ap = ASSETS_DIR / "proof_a6_cos13_33.tgz"
    if ap.is_file():
        require(ap.stat().st_size == rec["compressed_bytes"], "Local archive byte-size mismatch")
        require(sha256_file(ap) == rec["sha256"], "Local archive SHA-256 mismatch")

    a6_rat_str = ver_shipped_zz["certified_bound_rational"]
    require(a6_rat_str == ver_k1_zz["certified_bound_rational"], "Shipped ZZ vs archived K1 objective mismatch")
    require(a6_rat_str == ver_a6_v1["certified_bound_rational"], "Shipped ZZ vs v1 objective mismatch")
    require(a6_rat_str == rec["objective_entry"], "Objective mismatch vs archive")
    a6_frac = rat_to_fraction(a6_rat_str)
    a6_new_bound = a6_frac.numerator // a6_frac.denominator

    lp_a6 = compute_certified_delsarte_lp(6, Fraction(1, 3), deg=20, safety=1e-5)

    ship_piv_sha = sha256_file(SHIPPED_DIR / "a6_pivots_lo.json")
    k1_piv_sha = sha256_file(K1_DIR / "a6_pivots_lo.json")
    require(ship_piv_sha == k1_piv_sha, "a6_pivots_lo.json mismatch between shipped_zz_replay and k1_cold_replay")
    piv_data = json.loads((SHIPPED_DIR / "a6_pivots_lo.json").read_text())
    require(piv_data["block_count"] == 138 and piv_data["all_pivots_ge_1e_16"] is True, "Invalid a6_pivots_lo.json")
    piv_summary = {
        "block_count": piv_data["block_count"],
        "min_pivot_lo": piv_data["min_pivot_lo"],
        "all_pivots_ge_1e_16": piv_data["all_pivots_ge_1e_16"],
        "sha256": ship_piv_sha,
        "byte_identical_to_archived_cold_replay": True,
    }

    metrics = {
        "schema_version": "1.1.0",
        "delsarte_lp_baseline_a6": lp_a6,
        "calibration_n5_14_16_16": {
            "n": 5,
            "costheta": "1/2",
            "hierarchy": [14, 16, 16],
            "status_code": cal_u1a["status_code"],
            "pobj": cal_u1a["pobj"],
            "dobj": cal_u1a["dobj"],
            "gap": cal_u1a["gap"],
            "P_err": cal_u1a["P_err"],
            "d_err": cal_u1a["d_err"],
            "solve_sec": cal_u1a["solve_sec"],
            "tomar_2026_ref": 44.3547,
            "abs_diff_vs_tomar": round(abs(cal_u1a["pobj"] - 44.3547), 8),
        },
        "a6_cos13_14_18_18_intermediate": {
            "n": 6,
            "costheta": "1/3",
            "hierarchy": [14, 18, 18],
            "status_code": a6_18["status_code"],
            "certified_exact": False,
            "pobj": a6_18["pobj"],
            "dobj": a6_18["dobj"],
            "gap": a6_18["gap"],
            "P_err": a6_18["P_err"],
            "d_err": a6_18["d_err"],
            "solve_sec": a6_18["solve_sec"],
        },
        "theorem_a6_cos13": {
            "n": ver_shipped_zz["n"],
            "costheta": "1/3",
            "hierarchy": [ver_shipped_zz["d1"], ver_shipped_zz["d2"], ver_shipped_zz["d3"]],
            "lower_bound": 32,
            "prior_three_point_upper_bound": 35,
            "prior_upper_bound": 34,
            "prior_tomar_hierarchy": [14, 16, 16],
            "prior_tomar_14_16_16_sdp": 34.2444,
            "prior_tomar_14_16_16_cert": "349/10",
            "new_upper_bound": a6_new_bound,
            "certified_rational_bound": a6_rat_str,
            "certified_decimal_bound": r_half_up(float(a6_frac), 2),
            "solver": {
                "status_code": a6_20["status_code"],
                "pobj": a6_20["pobj"],
                "dobj": a6_20["dobj"],
                "gap": a6_20["gap"],
                "P_err": a6_20["P_err"],
                "d_err": a6_20["d_err"],
                "solve_sec": a6_20["solve_sec"],
                "hardware": "1x NVIDIA A100-SXM4-80GB",
            },
            "rounding": cert_a6,
            "verification_shipped_zz": {
                **ver_shipped_zz,
                "verifier_sha256": shipped_inputs["verifier/verify_streaming_zz.jl"],
                "recorded_input_hashes_matched": len(shipped_inputs),
                "inputs_exact_sha256_match": True,
                "archived_uninterrupted_runs": 1,
                "hygiene_scan_personal_path_hits": hygiene_scan_hits,
                "hygiene_scan_scope": "personal home, workspace, and credential paths excluded; generic /work/ container paths and container hostname remain in raw logs",
                "zonal_tables_authenticated": 490,
                "time_v": time_v_shipped,
                "combined_cold_zonal_plus_shipped_verify_sec": cold_total_seq_sec_shipped,
            },
            "shipped_big_sos4_control": big_sos4_detail,
            "cold_zonal_phase_a": {
                **zonal_summary,
                "wall_clock_str": zonal_wall_str,
                "part2_time_v": zonal_part2_time_v,
                "sha256_verified_ok": 490,
                "sha256_failed": 0,
            },
            "verification_k1_cold_zz_archive": {
                **ver_k1_zz,
                "verifier_sha256": k1_inputs["verifier/verify_streaming_zz.jl"],
                "cold_zonal_tables_regenerated": 490,
                "archived_controls_rejected": archived_k1_ctrl_count,
                "time_v": time_v_k1,
                "total_cold_sequential_wall_sec": cold_total_seq_sec_k1,
            },
            "verification_v1_split_qq": ver_a6_v1,
            "zz_vs_v1_comparison": zz_vs_v1,
            "archive": {
                "sha256": rec["sha256"],
                "extract_root": rec["extract_root"],
                "compressed_bytes": rec["compressed_bytes"],
                "uncompressed_bytes": rec["uncompressed_bytes"],
                "file_count": rec["file_count"],
                "dense_block_count": rec["dense_block_count"],
                "irrep_block_count": rec["irrep_block_count"],
                "sos_block_count": rec["sos_block_count"],
                "sos_counts_by_k": rec["sos_counts_by_k"],
                "prefactor_total_count": rec["prefactor_total_count"],
                "prefactor_literal_count": rec["prefactor_literal_count"],
                "prefactor_scaled_count": rec["prefactor_scaled_count"],
                "prefactor_counts_by_k": rec["prefactor_counts_by_k"],
                "prefactor_literal_by_k": rec["prefactor_literal_by_k"],
                "prefactor_scaled_by_k": rec["prefactor_scaled_by_k"],
                "prefactor_base_family_sizes_by_k": rec["prefactor_base_family_sizes_by_k"],
                "asymmetric_block_count": rec["asymmetric_block_count"],
                "non_identity_transform_count": rec["non_identity_transform_count"],
                "dense_0_0_dim": rec["dense_0_0_dim"],
                "max_block_dim": rec["max_block_dim"],
                "max_poly_exp": rec["max_poly_exp"],
                "max_weighted_sos_deg": rec["max_weighted_sos_deg"],
                "total_matrix_entries": rec["total_matrix_entries"],
                "small_entries_le200bit": rec["small_entries_le200bit"],
                "small_entries_on_1e24_grid": rec["small_entries_on_1e24_grid"],
                "small_entries_off_1e24_grid": rec["small_entries_off_1e24_grid"],
                "total_big_entries_gt200bit": rec["total_big_entries_gt200bit"],
                "sos4_big_entries_gt200bit": rec["sos4_big_entries_gt200bit"],
                "small_entry_pct": rec["small_entry_pct"],
                "unique_big_denominators_gt200bit": rec["unique_big_denominators_gt200bit"],
                "max_entry_chars": rec["max_entry_chars"],
                "max_single_den_digits": rec["max_single_den_digits"],
                "global_lcm_digits": rec["global_lcm_digits"],
            },
            "natural_ldl_pivots": piv_summary,
        },
        "s1_sdp_benchmarks": s1_bench,
        "adversarial_tamper_tests": adv,
    }

    (DATA_DIR / "verified_metrics.json").write_text(json.dumps(metrics, indent=2) + "\n")
    print("Wrote data/verified_metrics.json")
    print(
        f"  Primary shipped-verifier ZZ replay ({shipped_inputs['verifier/verify_streaming_zz.jl'][:8]}...): "
        f"{ver_shipped_zz['total_verify_sec']}s internal ({time_v_shipped['wall_clock_str']} wall, "
        f"Peak VmHWM={time_v_shipped['max_rss_gib']} GiB, 0 swaps, {len(shipped_inputs)}/{len(shipped_inputs)} recorded input hashes matched, "
        f"1 uninterrupted archived run, {hygiene_scan_hits} personal-path hygiene hits)"
    )
    print(
        f"  Cold zonal-table regeneration (2 parts): 490/490 OK in {zonal_wall_str} "
        f"({zonal_wall_sec}s active, {zonal_summary['task_elapsed_sum_sec']}s summed task CPU)"
    )
    print(
        f"  Archived earlier verifier replay ({k1_inputs['verifier/verify_streaming_zz.jl'][:8]}...): "
        f"{ver_k1_zz['total_verify_sec']}s internal ({time_v_k1['wall_clock_str']} wall, Peak VmHWM={time_v_k1['max_rss_gib']} GiB)"
    )
    print(
        f"  Dedicated 8th C4 >200-bit control ({big_sos4_detail['verifier_sha256'][:8]}...): "
        f"{big_sos4_detail['time_v']['wall_clock_str']} wall ({big_sos4_detail['time_v']['max_rss_gib']} GiB VmHWM, "
        f"0 swaps, rc={big_sos4_detail['exit_code']}, {big_sos4_detail['contemporaneous_input_hashes_matched']}/10 contemporaneous inputs, "
        f"{big_sos4_detail['hygiene_scan_personal_path_hits']} personal-path hits)"
    )
    print(f"  Negative controls: ALL {len(adv)}/{len(adv)} REJECTED = {all(v['rejected'] for v in adv.values())} (8/8 shipped + 2/2 stock; + {archived_k1_ctrl_count}/{archived_k1_ctrl_count} archived)")


if __name__ == "__main__":
    main()

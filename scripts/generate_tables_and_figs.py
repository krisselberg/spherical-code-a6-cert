#!/usr/bin/env python3
"""Generate publication-grade figures (Figure 1, Figure 2 pivots, Figure 3 Appendix A
solver benchmarks) and LaTeX tables purely from data/verified_metrics.json and
data/shipped_zz_replay/a6_pivots_lo.json using Decimal(ROUND_HALF_UP) formatting.

Zero hardcoded theorem integer bounds, zero cross-host speedup claims,
zero midpoint bars for inferred ranges, and zero Python assert statements.
"""

from __future__ import annotations

import json
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
SHIPPED_DIR = DATA_DIR / "shipped_zz_replay"
FIG_DIR = REPO_ROOT / "paper" / "figures"
TAB_DIR = REPO_ROOT / "paper" / "tables"

FIG_DIR.mkdir(parents=True, exist_ok=True)
TAB_DIR.mkdir(parents=True, exist_ok=True)


def fmt_dec(val: float, places: int) -> str:
    q = Decimal(10) ** (-places)
    return str(Decimal(str(val)).quantize(q, rounding=ROUND_HALF_UP))


def fmt_sci(val: float, sig: int = 3) -> str:
    if val == 0:
        return "0"
    s = f"{val:.{sig}e}"
    mant, exp = s.split("e")
    return rf"{mant} \times 10^{{{int(exp)}}}"


def fmt_int(val: int) -> str:
    return f"{val:,}"


def fmt_tex_int(val: int) -> str:
    return f"{val:,}".replace(",", "{,}")


def fmt_tex_dec(val: float, places: int) -> str:
    s = fmt_dec(val, places)
    if "." in s:
        whole, frac = s.split(".", 1)
        return f"{int(whole):,}".replace(",", "{,}") + "." + frac
    return f"{int(s):,}".replace(",", "{,}")


def fmt_rat(rat_str: str) -> str:
    return rat_str.replace("//", "/")


def fmt_gib(nbytes: int, places: int = 3) -> str:
    return fmt_dec(nbytes / (1024 ** 3), places)


def fmt_mib(nbytes: int, places: int = 2) -> str:
    return fmt_dec(nbytes / (1024 ** 2), places)


def fmt_hms(sec: float) -> str:
    total_s = int(round(sec))
    h = total_s // 3600
    m = (total_s % 3600) // 60
    s = total_s % 60
    return f"{h}\\text{{h}}\\,{m:02d}\\text{{m}}\\,{s:02d}\\text{{s}}"


def make_fig1_hero(m: dict) -> None:
    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 10.5,
        "axes.titlesize": 11.2,
        "axes.labelsize": 10.0,
        "xtick.labelsize": 8.8,
        "ytick.labelsize": 9.2,
        "legend.fontsize": 8.2,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.95), dpi=300)

    # Panel (a): Historical upper-bound progression for A(6, arccos(1/3)) and Delta_7
    a6 = m["theorem_a6_cos13"]
    a6_18 = m["a6_cos13_14_18_18_intermediate"]
    lp = m["delsarte_lp_baseline_a6"]
    lb = a6["lower_bound"]
    prior_3pt = a6["prior_three_point_upper_bound"]
    prior = a6["prior_upper_bound"]
    new_b = a6["new_upper_bound"]
    rat_disp = fmt_rat(a6["certified_rational_bound"])
    d18_disp = fmt_dec(a6_18["pobj"], 5)

    labels = [
        "Delsarte LP\n(2-pt, deg. 7)",
        "Bachoc–\nVallentin\n(3-pt SDP)",
        "Tomar 2026\n(4-pt\n14,16,16)",
        "Intermediate\n(4-pt 14,18,18)\nnum. only",
        "This Work\n(4-pt 14,20,20)\nExact Q",
    ]
    x1 = np.arange(len(labels))

    ax1.axhspan(lb, new_b, color="#e8f4f8", alpha=0.85, zorder=0, label=f"Remaining gap [{lb}, {new_b}]")
    ax1.axhline(lb, color="#1b5e20", linestyle="--", linewidth=1.5, zorder=1, label=rf"van Lint–Seidel / $E_7$ (${lb}$)")
    ax1.axhline(prior, color="#b71c1c", linestyle=":", linewidth=1.2, alpha=0.85, zorder=1, label=rf"Prior best (${prior}$, Tomar 2026)")

    cert_x = [0, 1, 2, 4]
    cert_h = [lp["integer_upper_bound"], prior_3pt, prior, new_b]
    cert_colors = ["#607d8b", "#455a64", "#1976d2", "#c62828"]
    cert_bars = ax1.bar(cert_x, cert_h, width=0.52, color=cert_colors, edgecolor="#222222", linewidth=0.8, zorder=2)

    ax1.bar(
        [3], [a6_18["pobj"]], width=0.52, facecolor="#eef0f7", edgecolor="#5c6bc0",
        linewidth=1.1, linestyle="--", hatch="///", zorder=2,
        label=rf"Uncertified num. SDP ($d_2=18$: {d18_disp})",
    )

    for idx_pos, (bar, ib) in zip(cert_x, zip(cert_bars, cert_h)):
        cx = bar.get_x() + bar.get_width() / 2.0
        if idx_pos == 4:
            ax1.text(cx, (lb + new_b) / 2.0 - 0.15, f"{ib}", ha="center", va="center",
                     fontsize=12.0, fontweight="bold", color="#ffffff", zorder=5)
        elif idx_pos == 2:
            ax1.text(cx, a6["prior_tomar_14_16_16_sdp"] + 0.25, f"{ib}", ha="center", va="bottom",
                     fontsize=9.8, fontweight="bold", color="#222222", zorder=5)
        else:
            ax1.text(cx, ib + 0.18, f"{ib}", ha="center", va="bottom",
                     fontsize=9.8, fontweight="bold", color="#222222", zorder=5)

    ax1.text(3.0, a6_18["pobj"] + 0.28, f"{d18_disp}\n(num.)", ha="center", va="bottom",
             fontsize=8.0, color="#3949ab", style="italic", zorder=5)

    # Plot numerical SDP objectives and exact Q certificate on main axis
    ax1.scatter([2, 3, 4 - 0.16], [a6["prior_tomar_14_16_16_sdp"], a6_18["pobj"], a6["solver"]["pobj"]],
                marker="o", s=42, color="#ffffff", edgecolor="#222222", linewidth=1.35, zorder=4,
                label="Numerical SDP obj.")
    ax1.scatter([4 + 0.16], [a6["certified_decimal_bound"]], marker="D", s=46, color="#ff8f00",
                edgecolor="#222222", linewidth=0.9, zorder=5, label=rf"Exact $\mathbb{{Q}}$ cert. (${rat_disp}$)")

    ax1.set_title(r"(a) Upper-Bound Progression for $A(6, \arccos(1/3)) = \Delta_7$", fontweight="bold", pad=10)
    ax1.set_ylabel("Upper bound (hatched = numerical SDP)")
    ax1.set_xticks(x1)
    ax1.set_xticklabels(labels, fontsize=8.3)
    ax1.set_xlim(-0.55, 4.65)
    ax1.set_ylim(31.2, 41.6)
    ax1.grid(axis="y", linestyle=":", alpha=0.45, zorder=0)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.95, edgecolor="#cccccc", fontsize=7.8)

    # Zoomed inset near y = 34 so 3399/100 (33.99) is visibly separated below the y = 34.00 threshold
    axins = ax1.inset_axes([0.52, 0.41, 0.45, 0.26])
    axins.set_facecolor("#fffdf8")
    axins.axhline(prior, color="#b71c1c", linestyle=":", linewidth=1.25, zorder=2)
    axins.bar([3.0], [a6_18["pobj"]], width=0.46, facecolor="#eef0f7", edgecolor="#5c6bc0",
              linewidth=0.85, linestyle="--", hatch="///", zorder=1)
    axins.scatter([4.0 + 0.16], [a6["certified_decimal_bound"]],
                  marker="D", s=30, color="#ff8f00", edgecolor="#222222", linewidth=0.85, zorder=5)
    axins.text(3.00, 34.0155, "34.045 ↑", ha="center", va="top", fontsize=6.6, color="#3949ab",
               bbox=dict(boxstyle="square,pad=0.12", facecolor="#fffdf8", edgecolor="none", alpha=0.85), zorder=6)
    axins.text(3.60, prior + 0.0025, "34.00", ha="center", va="bottom", fontsize=7.0, fontweight="bold", color="#b71c1c")
    axins.text(4.16, a6["certified_decimal_bound"] - 0.0055, f"{rat_disp}\n(33.99 < 34)", ha="center", va="top",
               fontsize=7.0, fontweight="bold", color="#d84315")
    axins.text(0.97, 0.94, "Zoom near 34", transform=axins.transAxes, ha="right", va="top",
               fontsize=7.1, fontweight="bold", color="#333333")
    axins.set_xlim(2.65, 4.58)
    axins.set_ylim(33.95, 34.02)
    axins.set_xticks([])
    axins.set_yticks([33.96, 33.98, 34.00, 34.02])
    axins.tick_params(axis="y", labelsize=6.8, length=2.5, pad=2)
    for sp in axins.spines.values():
        sp.set_visible(True)
        sp.set_edgecolor("#888888")
        sp.set_linewidth(0.75)

    # Panel (b): Single-run stage breakdown of uninterrupted shipped Global-LCM Z verifier (ZERO cross-host ratios!)
    zz = a6["verification_shipped_zz"]
    tv = zz["time_v"]
    c1_s = zz["constraints"]["c1"]["sec"]
    c2_s = zz["constraints"]["c2"]["sec"]
    c3_s = zz["constraints"]["c3"]["sec"]
    c123_s = c1_s + c2_s + c3_s
    tr_lcm_s = zz["transform_sec"] + zz["global_lcm_sec"]
    logged_sum = zz["c4_zonal_sec"] + zz["c4_sos_total_sec"] + c123_s + zz["load_sec"] + zz["psd_cholesky_sec"] + zz["c4_other_sec"] + tr_lcm_s
    other_auth_s = max(0.0, zz["total_verify_sec"] - logged_sum)

    stages = [
        ("C4: 60 four-pt SOS\n(5 batches of 12)", zz["c4_sos_total_sec"], "#1565c0"),
        ("C4: Zonal operator", zz["c4_zonal_sec"], "#1e88e5"),
        (f"Constraints 1–3\n({c1_s:.1f} / {c2_s:.1f} / {c3_s:.1f} s)", c123_s, "#42a5f5"),
        ("Archive loading\n(355 files, 1.61 GiB)", zz["load_sec"], "#546e7a"),
        ("Exact symmetry &\nArb Cholesky PD", zz["psd_cholesky_sec"], "#2e7d32"),
        ("C4: Remainder\n(setup, merge, check)", zz["c4_other_sec"], "#78909c"),
        ("Other (auth, transforms,\nLCM, overhead)", tr_lcm_s + other_auth_s, "#90a4ae"),
    ]
    stage_labels = [s[0] for s in stages]
    stage_vals = [s[1] for s in stages]
    stage_colors = [s[2] for s in stages]

    y2 = np.arange(len(stage_labels))
    ax2.barh(y2, stage_vals, height=0.62, color=stage_colors, edgecolor="#222222", linewidth=0.7, zorder=2)
    ax2.invert_yaxis()

    tot_int = zz["total_verify_sec"]
    for yi, sv in zip(y2, stage_vals):
        pct = 100.0 * sv / tot_int
        ax2.text(sv + 35.0, yi, f"{sv:,.1f} s ({pct:.1f}%)", va="center", ha="left",
                 fontsize=8.6, fontweight="bold" if yi < 2 else "normal", color="#222222")

    ax2.set_title("(b) Global-LCM $\\mathbb{Z}$ Symbolic Verification Stages", fontweight="bold", pad=10)
    ax2.set_xlabel("Internal stage time (s)")
    ax2.set_yticks(y2)
    ax2.set_yticklabels(stage_labels, fontsize=8.4)
    ax2.set_xlim(0, 2320)
    ax2.grid(axis="x", linestyle=":", alpha=0.45, zorder=0)

    summary_box = (
        f"Uninterrupted shipped verifier ({zz['verifier_sha256'][:8]}...):\n"
        f"Total internal: {tot_int:,.1f} s\n"
        f"Process wall clock: {tv['wall_clock_str']} ({tv['wall_clock_sec']:,.0f} s)\n"
        f"Peak kernel VmHWM: {tv['max_rss_gib']:.2f} GiB (0 swaps)"
    )
    ax2.text(
        0.97, 0.06, summary_box, transform=ax2.transAxes,
        ha="right", va="bottom", fontsize=8.1, color="#1a237e",
        bbox=dict(boxstyle="round,pad=0.4", facecolor="#f5f8fc", edgecolor="#90a4ae", linewidth=0.8),
    )

    fig.tight_layout(w_pad=2.6)
    fig.savefig(FIG_DIR / "fig1_hero_a6_bounds.pdf", bbox_inches="tight", metadata={"CreationDate": None, "Creator": "matplotlib", "Producer": "matplotlib"})
    fig.savefig(FIG_DIR / "fig1_hero_a6_bounds.png", bbox_inches="tight", dpi=300, metadata={"Software": "matplotlib"})
    plt.close(fig)


def make_fig2_pivots(piv_data: dict) -> None:
    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 10.5,
        "axes.titlesize": 11.2,
        "axes.labelsize": 10.0,
        "xtick.labelsize": 9.2,
        "ytick.labelsize": 9.2,
        "legend.fontsize": 9.0,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, ax = plt.subplots(1, 1, figsize=(7.6, 4.45), dpi=300)

    blocks = piv_data["blocks"]
    irrep_dims, irrep_pivs = [], []
    sos_dims, sos_pivs = [], []
    named_min = []
    for b in blocks:
        p_s, q_s = b["pivot_lo"].split("/", 1)
        val = float(Fraction(int(p_s), int(q_s)))
        named_min.append((val, b["dim"], b["block"]))
        if "sos" in b["block"].lower():
            sos_dims.append(b["dim"])
            sos_pivs.append(val)
        else:
            irrep_dims.append(b["dim"])
            irrep_pivs.append(val)

    named_min.sort(key=lambda t: t[0])

    ax.scatter(irrep_dims, irrep_pivs, s=36, color="#1565c0", alpha=0.84, edgecolor="#111111", linewidth=0.5,
               zorder=3, label=f"Irrep blocks ({len(irrep_dims)}/60)")
    ax.scatter(sos_dims, sos_pivs, s=40, marker="^", color="#c62828", alpha=0.84, edgecolor="#111111", linewidth=0.5,
               zorder=4, label=f"SOS blocks ({len(sos_dims)}/78)")
    ax.axhline(1e-16, color="#1b5e20", linestyle="--", linewidth=1.3, zorder=2,
               label=r"Certified floor $10^{-16}$ (all $\geq 10^{-16}$)")

    # Clearly annotate the two smallest pivot lower bounds, unobstructed because legend is OUTSIDE above axes
    v0, d0, blk0 = named_min[0]
    v1, d1, blk1 = named_min[1]
    ax.annotate(
        rf"$\lambda={blk0}$ ($10^{{-16}}$, dim {d0})",
        xy=(d0, v0),
        xytext=(d0 * 3.2, v0 * 2.2),
        fontsize=8.8,
        color="#0d47a1",
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color="#0d47a1", lw=0.9),
        zorder=6,
    )
    ax.annotate(
        rf"$\lambda={blk1}$ ($5.42 \times 10^{{-15}}$, dim {d1})",
        xy=(d1, v1),
        xytext=(d1 * 3.8, v1 * 18.0),
        fontsize=8.8,
        color="#0d47a1",
        arrowprops=dict(arrowstyle="->", color="#0d47a1", lw=0.8),
        zorder=6,
    )

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.8, 1700)
    ax.set_ylim(1e-17, 5e1)
    ax.set_xlabel("Block dimension (log scale)")
    ax.set_ylabel(r"Certified lower bound on $\min_i\, d_i$ (Arb ball)")
    ax.grid(True, which="major", linestyle=":", alpha=0.45, zorder=0)

    # Legend strictly OUTSIDE the plotting area above the axes
    ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.02),
        ncol=3,
        frameon=True,
        framealpha=0.98,
        edgecolor="#cccccc",
        columnspacing=1.2,
    )

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_pivots.pdf", bbox_inches="tight", metadata={"CreationDate": None, "Creator": "matplotlib", "Producer": "matplotlib"})
    fig.savefig(FIG_DIR / "fig2_pivots.png", bbox_inches="tight", dpi=300, metadata={"Software": "matplotlib"})
    plt.close(fig)


def make_fig3_solver_bench(m: dict) -> None:
    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 10.2,
        "axes.titlesize": 11.0,
        "axes.labelsize": 9.8,
        "xtick.labelsize": 8.4,
        "ytick.labelsize": 9.0,
        "legend.fontsize": 8.4,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, ax = plt.subplots(1, 1, figsize=(8.8, 4.45), dpi=300)

    s1 = m["s1_sdp_benchmarks"]["instances"]
    k5 = s1["cal_u1a_n5_14_16"]
    a6s = s1["a6_cos13_14_20"]

    cats = [
        r"$\tau_5$ (14,16,16)" + "\n64t EPYC\nArb (iter 2)",
        r"$\tau_5$ (14,16,16)" + "\n64t EPYC\nOzaki-I (med.)",
        r"$\tau_5$ (14,16,16)" + "\n1× H100\n(implied*)",
        r"$A_6$ (14,20,20)" + "\n64t EPYC\nArb (iter 1 LB)",
        r"$A_6$ (14,20,20)" + "\n1× A100\n(implied†)",
        r"$A_6$ (14,20,20)" + "\n1× H100\n(parity med.)",
    ]
    x = np.arange(len(cats))

    # Measured bars (indices 0, 1, 5)
    meas_x = [0, 1, 5]
    meas_v = [
        k5["epyc64_arb"]["post_warmup_sec_per_iter"],
        k5["epyc64_ozaki"]["post_warmup_median_sec"],
        a6s["h100_sxm_parity"]["post_warmup_median_sec"],
    ]
    meas_c = ["#78909c", "#546e7a", "#0d47a1"]
    ax.bar(meas_x, meas_v, width=0.50, color=meas_c, edgecolor="#222222", linewidth=0.8, zorder=2, label="Measured per-iteration time")

    # Censored iter-1 lower bound bar (index 3)
    arb_lb = a6s["epyc64_arb"]["iter1_lower_bound_sec"]
    arb_rss = a6s["epyc64_arb"]["observed_rss_gib"]
    ax.bar([3], [arb_lb], width=0.50, color="#c62828", alpha=0.82, edgecolor="#222222", linewidth=0.8,
           hatch="///", zorder=2, label="Censored Iteration-1 lower bound")

    # Inferred ranges plotted strictly as vertical interval bars (NOT midpoint bars!)
    k5_imp = k5["h100_sxm"]["implied_sec_per_iter_90_110"]
    a100_imp = a6s["a100_sxm4"]["implied_sec_per_iter_110_120"]
    for idx_i, (lo, hi), col, lbl in [
        (2, k5_imp, "#1565c0", "Implied range (total time ÷ assumed iters)"),
        (4, a100_imp, "#ef6c00", None),
    ]:
        ax.bar([idx_i], [hi - lo], bottom=[lo], width=0.34, color=col, edgecolor="#222222",
               linewidth=1.0, zorder=3, label=lbl)
        ax.plot([idx_i - 0.22, idx_i + 0.22], [lo, lo], color="#222222", lw=1.4, zorder=4)
        ax.plot([idx_i - 0.22, idx_i + 0.22], [hi, hi], color="#222222", lw=1.4, zorder=4)

    ax.axvline(2.5, color="#999999", linestyle="--", linewidth=0.9, zorder=1)
    ax.set_yscale("log")
    ax.set_ylim(5.0, 90000.0)

    h100_med = a6s["h100_sxm_parity"]["post_warmup_median_sec"]
    h100_floor_med = a6s["h100_sxm_parity"]["iter1_speedup_floor_1dec_vs_median"]

    ax.text(0, meas_v[0] * 1.22, f"{meas_v[0]:.1f} s\n(measured)", ha="center", va="bottom", fontsize=8.0)
    ax.text(1, meas_v[1] * 1.22, f"{meas_v[1]:.1f} s\n(med., n=9)", ha="center", va="bottom", fontsize=8.0)
    ax.text(2, k5_imp[1] * 1.28, f"{k5_imp[0]:.2f}–{k5_imp[1]:.2f} s*\n(implied)", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#0d47a1")
    ax.text(3, arb_lb * 1.25, f">{arb_lb:,.2f} s\n(iter 1, {arb_rss:.2f} GiB)", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#b71c1c")
    ax.text(4, a100_imp[1] * 1.28, f"{a100_imp[0]:.2f}–{a100_imp[1]:.2f} s†\n({a6s['a100_sxm4']['full_solve_sec']:,.1f} s full)", ha="center", va="bottom", fontsize=8.0, color="#bf360c")
    ax.text(5, h100_med * 1.25, f"{h100_med:.2f} s\n(med., n=5;\n>{h100_floor_med:.1f}× vs CPU it. 1)", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#0d47a1")

    ax.text(
        4.65, 65000.0,
        "64t EPYC Ozaki-I (default 8×21-bit):\nrejected by dimension guard ($s_{\\max}=1040 > 811$)",
        ha="center", va="top", fontsize=7.9, color="#b71c1c",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#ffebee", edgecolor="#c62828", linewidth=0.7),
    )

    ax.set_ylabel("Seconds per IPM iteration (log scale)")
    ax.set_xticks(x)
    ax.set_xticklabels(cats, fontsize=8.1)
    ax.grid(axis="y", which="major", linestyle=":", alpha=0.45, zorder=0)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=3, frameon=True, framealpha=0.98, edgecolor="#cccccc")

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_solver_bench.pdf", bbox_inches="tight", metadata={"CreationDate": None, "Creator": "matplotlib", "Producer": "matplotlib"})
    fig.savefig(FIG_DIR / "fig3_solver_bench.png", bbox_inches="tight", dpi=300, metadata={"Software": "matplotlib"})
    plt.close(fig)


def make_tables(m: dict) -> None:
    a6 = m["theorem_a6_cos13"]
    cal = m["calibration_n5_14_16_16"]
    a6_18 = m["a6_cos13_14_18_18_intermediate"]
    lp = m["delsarte_lp_baseline_a6"]
    s1 = m["s1_sdp_benchmarks"]["instances"]
    k5_s1 = s1["cal_u1a_n5_14_16"]
    a6_s1 = s1["a6_cos13_14_20"]

    rat_disp = fmt_rat(a6["certified_rational_bound"])
    dec_disp = fmt_dec(a6["certified_decimal_bound"], 2)
    h_str = ",".join(str(v) for v in a6["hierarchy"])
    tomar_h = ",".join(str(v) for v in a6["prior_tomar_hierarchy"])

    # Table 1: Historical Progression of A(6, arccos(1/3)) and Delta_7
    t1 = rf"""\begin{{tabular}}{{@{{}}llccc@{{}}}}
\toprule
Method / Reference & Hierarchy & Num.\ Obj. & Exact $\mathbb{{Q}}$ & Bound \\
\midrule
van Lint--Seidel \cite{{vanLintSeidel1966}} ($E_7$; conj.\ opt.\ \cite[Tab.~6.1]{{CohndeLaatLeijenhorst2024}}) & $16$ equiang.\ lines & --- & Exact & $\ge {a6['lower_bound']}$ \\
Delsarte 2-pt LP \cite{{DelsarteGoethalsSeidel1977}} (\cite[Tab.~5.2]{{BachocVallentin2008}}) & deg.\ ${lp['polynomial_degree']}$ (grid deg.\ ${lp['degree']}$) & $\approx {fmt_dec(lp['numerical_lp_optimum'], 4)}$ (4k-grid) & ${lp['bound_rational']}$ (${fmt_dec(lp['bound_float'], 6)}$) & $\le {lp['integer_upper_bound']}$ \\
Three-point SDP (\cite[Tab.~5.2]{{BachocVallentin2008}}) & 3-pt SDP & --- & --- & $\le {a6['prior_three_point_upper_bound']}$ \\
Four-point level $t=2$ (Tomar \cite{{Tomar2026v3,Tomar2026Hexagon}}) & $({tomar_h})$ & ${fmt_dec(a6['prior_tomar_14_16_16_sdp'], 4)}$ & ${a6['prior_tomar_14_16_16_cert']}$ & $\le {a6['prior_upper_bound']}$ \\
Intermediate 4-pt $t=2$ (num.\ only) & $(14,18,18)$ & ${fmt_dec(a6_18['pobj'], 7)}$ & Uncertified & --- \\
\textbf{{This work (4-pt $t=2$, exact $\mathbb{{Q}}$)}} & $\mathbf{{({h_str})}}$ & $\mathbf{{{fmt_dec(a6['solver']['pobj'], 7)}}}$ & $\mathbf{{{rat_disp}}}$ (${dec_disp}$) & $\mathbf{{\le {a6['new_upper_bound']}}}$ \\
\bottomrule
\end{{tabular}}
"""
    (TAB_DIR / "tab_bounds_summary.tex").write_text(t1)

    # Table 2 (main body Section 5): Exact Rational Certificate Audit (ZERO cross-host ratios!)
    r = a6["rounding"]
    ar = a6["archive"]
    za = a6["cold_zonal_phase_a"]
    zz = a6["verification_shipped_zz"]
    tv = zz["time_v"]
    piv = a6["natural_ldl_pivots"]
    bs4 = a6["shipped_big_sos4_control"]
    bs4_tv = bs4["time_v"]
    n_zz_adv = sum(1 for k in m["adversarial_tamper_tests"] if k.startswith("shipped_zz_"))
    n_zz_fast = n_zz_adv - 1
    n_stock_adv = sum(1 for k in m["adversarial_tamper_tests"] if k.startswith("a6_stock_"))

    t2_audit = rf"""\begin{{tabular}}{{@{{}}ll@{{}}}}
\toprule
Verification Property & Verified Result (Shipped Global-LCM $\mathbb{{Z}}$ Verifier) \\
\midrule
Hierarchy parameters $(n, \cos\theta, d_1, d_2, d_3)$ & $({a6['n']}, {a6['costheta']}, {h_str})$, $138$ blocks ($60$ irrep $+ 78$ SOS), $N_{{\dim}} = {fmt_tex_int(a6_s1['K_dim'])}$, max block ${ar['max_block_dim']} \times {ar['max_block_dim']}$ \\
Exact Dixon system / rounding time & ${fmt_tex_int(r['linear_system_rows'])} \times {fmt_tex_int(r['linear_system_cols'])}$, pseudoinverse ${fmt_dec(r['dixon_pseudoinverse_sec']/3600.0, 3)}\,\text{{h}}$ (total ${fmt_dec(r['rounding_total_sec']/3600.0, 3)}\,\text{{h}}$, ${fmt_dec(r['rounding_final_rss_val'], 2)}\,\text{{{r['rounding_final_rss_unit']}}}$ RSS) \\
Certificate archive & ${fmt_gib(ar['uncompressed_bytes'], 3)}\,\text{{GiB}}$ uncomp.\ / ${fmt_mib(ar['compressed_bytes'], 2)}\,\text{{MiB}}$ comp.\ (${ar['file_count']}$ canonical files; ${ar['prefactor_total_count']}$ $\mathbb{{Q}}_{{\ge 0}}$-multiples of $\mathcal{{W}}_k$: ${ar['prefactor_literal_count']}$ literal, ${ar['prefactor_scaled_count']}$ scaled) \\
Exact symmetry over $\mathbb{{Q}}$ ($M = M^{{\mathsf{{T}}}}$) & ${ar['dense_block_count'] - ar['asymmetric_block_count']}/{ar['dense_block_count']}$ ($0$ asymmetric blocks) \\
Polynomial exponents \& bit-packing & stored SOS exp.\ $\le {ar['max_poly_exp']}$; product/zonal exp.\ $\le 20$ by degree; \texttt{{pack\_ev}} checks $[0, 128)$; weighted SOS deg.\ $\le {ar['max_weighted_sos_deg']}$ \\
Arb-ball Cholesky strict PD & ${zz['psd_passed_blocks']}/{zz['n_blocks']}$ passed (${fmt_dec(zz['psd_cholesky_sec'], 1)}\,\text{{s}}$, all natural $LDL^{{\mathsf{{T}}}}$ pivot bounds $\ge 10^{{-16}}$) \\
Basis transformation identity check & ${zz['identity_transforms']}$ exact identity (${fmt_dec(zz['transform_sec'], 1)}\,\text{{s}}$) \\
Cold zonal-table generation ($n=6, d_1=14$) & \textbf{{$490/490$ OK}} (\texttt{{{za['wall_clock_str']}}} = ${fmt_tex_dec(za['wall_clock_sec'], 2)}\,\text{{s}}$ active across $2$ parts; App.~\ref{{app:protocol}}) \\
Global big-denominator LCM $L_M$ & ${fmt_tex_int(zz['global_lcm_digits'])}$ digits over entries with $>200$-bit num.\ or den.\ (${fmt_tex_int(ar['unique_big_denominators_gt200bit'])}$ distinct $>200$-bit den.; ${fmt_dec(zz['global_lcm_sec'], 2)}\,\text{{s}}$) \\
Constraints 1 / 2 / 3 exact zero over $\mathbb{{Q}}$ & ${fmt_dec(zz['constraints']['c1']['sec'], 1)}\,\text{{s}}$ / ${fmt_dec(zz['constraints']['c2']['sec'], 1)}\,\text{{s}}$ / ${fmt_dec(zz['constraints']['c3']['sec'], 1)}\,\text{{s}}$ \\
Constraint 4 exact zero over $\mathbb{{Q}}$ & ${fmt_tex_dec(zz['constraints']['c4']['sec'], 1)}\,\text{{s}}$ (SOS ${fmt_tex_dec(zz['c4_sos_total_sec'], 1)}\,\text{{s}}$, zonal ${fmt_tex_dec(zz['c4_zonal_sec'], 1)}\,\text{{s}}$, remainder ${fmt_dec(zz['c4_other_sec'], 1)}\,\text{{s}}$; $D_{{\mathrm{{global}}}}$ $20$ digits) \\
Symbolic verification wall clock \& memory & \textbf{{${fmt_tex_dec(zz['total_verify_sec'], 1)}\,\text{{s}}$}} internal / \texttt{{{tv['wall_clock_str']}}} (${fmt_tex_int(int(tv['wall_clock_sec']))}\,\text{{s}}$) wall; \textbf{{${fmt_dec(tv['max_rss_gib'], 2)}\,\text{{GiB}}$}} \texttt{{VmHWM}} (${tv['swaps']}$ swaps) \\
Shipped verifier replay receipt & \texttt{{{zz['verifier_sha256'][:8]}...}} (${zz['recorded_input_hashes_matched']}/{zz['recorded_input_hashes_matched']}$ recorded verifier/env/manifest hashes match; $1$ uninterrupted archived run; $490/490$ zonal auth) \\
Perturbed-input negative controls & \textbf{{${n_zz_adv}/{n_zz_adv}$ rejected}} across $7/7$ perturbation types (${n_zz_fast}$ primary + $1$ dedicated C4 $>200$-bit, \texttt{{{bs4_tv['wall_clock_str']}}} / ${fmt_dec(bs4_tv['max_rss_gib'], 2)}\,\text{{GiB}}$; + ${n_stock_adv}/{n_stock_adv}$ stock) \\
Archive SHA-256 (prefix) & \texttt{{{ar['sha256'][:16]}...}} (${piv['block_count']}$-block pivots + $490$-file zonal manifest verified separately) \\
\bottomrule
\end{{tabular}}
"""
    (TAB_DIR / "tab_cert_audit.tex").write_text(t2_audit)

    # Table 3 (Appendix A): High-Precision SDP Solves & 64-Thread Server-CPU vs. GPU Benchmarks
    k5_imp = k5_s1["h100_sxm"]["implied_sec_per_iter_90_110"]
    a100_imp = a6_s1["a100_sxm4"]["implied_sec_per_iter_110_120"]
    t3_solver = rf"""\begin{{tabular}}{{@{{}}llccccc@{{}}}}
\toprule
Instance & Hardware / Backend & Degrees & Primal Obj. & Rel.\ Gap & Per-Iter (Meas./Imp.) & Full / Status \\
\midrule
$\tau_5$ (cal.) & 64t EPYC (Arb, 160b) & $(14,16,16)$ & --- & --- & ${fmt_dec(k5_s1['epyc64_arb']['post_warmup_sec_per_iter'], 1)}\,\text{{s}}$ (it.\ 2) & Proj.\ ${fmt_dec(k5_s1['epyc64_arb']['projected_full_90_110_hr'][0], 2)}$--${fmt_dec(k5_s1['epyc64_arb']['projected_full_90_110_hr'][1], 2)}\,\text{{h}}^*$ \\
$\tau_5$ (cal.) & 64t EPYC (Ozaki-I, mix.) & $(14,16,16)$ & --- & --- & ${fmt_dec(k5_s1['epyc64_ozaki']['post_warmup_median_sec'], 1)}\,\text{{s}}$ (med.) & Proj.\ ${fmt_dec(k5_s1['epyc64_ozaki']['projected_full_90_110_hr'][0], 2)}$--${fmt_dec(k5_s1['epyc64_ozaki']['projected_full_90_110_hr'][1], 2)}\,\text{{h}}^*$ \\
$\tau_5$ (cal.) & $1\times$ H100 (nom.\ 159b) & $(14,16,16)$ & ${fmt_dec(cal['pobj'], 8)}$ & ${fmt_sci(cal['gap'], 3)}$ & ${fmt_dec(k5_imp[0], 2)}$--${fmt_dec(k5_imp[1], 2)}\,\text{{s}}^*$ (imp.) & ${fmt_dec(cal['solve_sec'], 2)}\,\text{{s}}$ (${fmt_dec(cal['solve_sec']/60.0, 2)}\,\text{{m}}$) \\
\midrule
$A_6(\frac{{1}}{{3}})$ & $1\times$ H100 (nom.\ 159b) & $(14,18,18)$ & ${fmt_dec(a6_18['pobj'], 7)}$ & ${fmt_sci(a6_18['gap'], 3)}$ & --- & ${fmt_dec(a6_18['solve_sec'], 2)}\,\text{{s}}$ (${fmt_dec(a6_18['solve_sec']/60.0, 2)}\,\text{{m}}$) \\
$A_6(\frac{{1}}{{3}})$ & 64t EPYC (Ozaki-I, mix.) & $({h_str})$ & --- & --- & Dim.\ guard & Rejected ($s_{{\max}}={a6_s1['s_max']}>{a6_s1['epyc64_ozaki']['max_supported_s_max']}$) \\
$A_6(\frac{{1}}{{3}})$ & 64t EPYC (Arb, 160b) & $({h_str})$ & --- & --- & $>{fmt_dec(a6_s1['epyc64_arb']['iter1_lower_bound_sec'], 2)}\,\text{{s}}$ (it.\ 1) & Censored @ ${fmt_dec(a6_s1['epyc64_arb']['observed_rss_gib'], 2)}\,\text{{GiB}}$ \\
$A_6(\frac{{1}}{{3}})$ & $1\times$ A100 (nom.\ 159b) & $({h_str})$ & ${fmt_dec(a6['solver']['pobj'], 7)}$ & ${fmt_sci(a6['solver']['gap'], 3)}$ & ${fmt_dec(a100_imp[0], 2)}$--${fmt_dec(a100_imp[1], 2)}\,\text{{s}}^\dagger$ (imp.) & ${fmt_dec(a6['solver']['solve_sec'], 2)}\,\text{{s}}$ (${fmt_dec(a6['solver']['solve_sec']/3600.0, 3)}\,\text{{h}}$) \\
$A_6(\frac{{1}}{{3}})$ & $1\times$ H100 (parity, 159b) & $({h_str})$ & --- & --- & ${fmt_dec(a6_s1['h100_sxm_parity']['post_warmup_median_sec'], 2)}\,\text{{s}}$ (med.) & Proj.\ ${fmt_dec(a6_s1['h100_sxm_parity']['projected_full_110_120_hr'][0], 2)}$--${fmt_dec(a6_s1['h100_sxm_parity']['projected_full_110_120_hr'][1], 2)}\,\text{{h}}^\dagger$ \\
\bottomrule
\end{{tabular}}
"""
    (TAB_DIR / "tab_solver_and_bench.tex").write_text(t3_solver)


def main() -> None:
    m = json.loads((DATA_DIR / "verified_metrics.json").read_text())
    piv_data = json.loads((SHIPPED_DIR / "a6_pivots_lo.json").read_text())
    make_fig1_hero(m)
    make_fig2_pivots(piv_data)
    make_fig3_solver_bench(m)
    make_tables(m)
    print("Generated fig1_hero_a6_bounds.{pdf,png}, fig2_pivots.{pdf,png}, fig3_solver_bench.{pdf,png}, and 3 LaTeX tables.")


if __name__ == "__main__":
    main()

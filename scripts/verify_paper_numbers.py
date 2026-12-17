#!/usr/bin/env python3
"""Programmatic multi-surface structural and semantic verification of EVERY table cell
(parsed row-by-row and column-by-column), complete theorem hypothesis & conclusion,
kernel/basis specification, solver status/gap/projection invariants, separated zonal
generation and symbolic verification timings, 490/490 zonal SHA-256 authentication,
10/10 negative controls (8/8 shipped + 2/2 stock), terminology & no-cross-host-speedup guardrails, and zero-leak
path scans across data/verified_metrics.json, data/shipped_zz_replay/*, data/shipped_big_sos4_control/*, data/k1_cold_replay/*, paper/manuscript.tex,
paper/manuscript.pdf, paper/abstract_plain.txt, paper/tables/*.tex, CITATION.cff,
CERTIFICATE_CHECKSUMS.sha256, and README.md.

Zero hardcoded theorem integer bounds, zero raw forbidden literals, and zero Python
assert statements (immune to python3 -O / -OO).
"""

from __future__ import annotations

import argparse
import copy
import json
import math
import re
import subprocess
import sys
import tempfile
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from pathlib import Path
from unittest.mock import patch

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(Path(__file__).resolve().parent) not in sys.path:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_certificate_invariants as aci
import build_verified_metrics as bvm


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def fmt_dec(val: float, places: int) -> str:
    q = Decimal(10) ** (-places)
    return str(Decimal(str(val)).quantize(q, rounding=ROUND_HALF_UP))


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


def rat_to_fraction(rat_str: str) -> Fraction:
    p_s, q_s = rat_str.split("//", 1)
    return Fraction(int(p_s), int(q_s))


def strip_latex_comments(src: str) -> str:
    """Strip unescaped %... LaTeX comments line-by-line while preserving \\% literals."""
    out_lines: list[str] = []
    for ln in src.splitlines():
        i = 0
        n = len(ln)
        cut = n
        while i < n:
            if ln[i] == "%":
                bs = 0
                j = i - 1
                while j >= 0 and ln[j] == "\\":
                    bs += 1
                    j -= 1
                if bs % 2 == 0:
                    cut = i
                    break
            i += 1
        out_lines.append(ln[:cut])
    return "\n".join(out_lines)


def has_whole_token(needle: str, surface: str) -> bool:
    """Check needle appears in surface without being embedded inside a larger number/time token."""
    pre = r"(?<![0-9.:])" if needle and needle[0] in "0123456789.:" else ""
    post = r"(?![0-9.:])" if needle and needle[-1] in "0123456789.:" else ""
    return re.search(pre + re.escape(needle) + post, surface) is not None


def parse_latex_table_rows(tex_table: str) -> list[list[str]]:
    """Extract body rows (between first \\midrule and \\bottomrule), skipping internal \\midrule lines."""
    m = re.search(r"\\midrule(.*?)\\bottomrule", tex_table, re.S)
    require(m is not None, "Could not locate \\midrule .. \\bottomrule in LaTeX table")
    rows: list[list[str]] = []
    for raw_ln in m.group(1).splitlines():
        ln = raw_ln.strip()
        if not ln or ln == r"\midrule":
            continue
        ln = re.sub(r"\\\\\s*$", "", ln).strip()
        if not ln:
            continue
        cells = [c.strip() for c in re.split(r"(?<!\\)&", ln)]
        rows.append(cells)
    return rows


def parse_readme_results_table(readme: str) -> list[list[str]]:
    m = re.search(r"## Key Verified Results.*?\n(\|.*?)(?:\n\n|\n### )", readme, re.S)
    require(m is not None, "Could not locate Key Verified Results table in README.md")
    lines = [ln.strip() for ln in m.group(1).splitlines() if ln.strip().startswith("|")]
    require(len(lines) >= 3, f"Expected header + separator + >=1 row in README table, got {len(lines)}")
    rows: list[list[str]] = []
    for ln in lines[2:]:
        cells = [c.strip() for c in ln.strip("|").split("|")]
        rows.append(cells)
    return rows


def verify_surfaces(
    metrics: dict,
    tex: str,
    pdf_txt: str,
    abs_plain: str,
    readme: str,
    cff: str,
    checksums_txt: str,
    tab_bounds: str,
    tab_solver: str,
    tab_audit: str,
    pdf_layout: str,
) -> None:
    a6 = metrics["theorem_a6_cos13"]
    cal = metrics["calibration_n5_14_16_16"]
    a6_18 = metrics["a6_cos13_14_18_18_intermediate"]
    lp_a6 = metrics["delsarte_lp_baseline_a6"]
    adv = metrics["adversarial_tamper_tests"]
    ar = a6["archive"]
    za = a6["cold_zonal_phase_a"]
    zz = a6["verification_shipped_zz"]
    bs4 = a6["shipped_big_sos4_control"]
    bs4_tv = bs4["time_v"]
    zz_arch = a6["verification_k1_cold_zz_archive"]
    v1 = a6["verification_v1_split_qq"]
    tv = zz["time_v"]
    piv = a6["natural_ldl_pivots"]
    s1 = metrics["s1_sdp_benchmarks"]["instances"]
    k5_s1 = s1["cal_u1a_n5_14_16"]
    a6_s1 = s1["a6_cos13_14_20"]

    # 1. Core mathematical, solver, projection, zonal, symbolic verification, and control invariants
    for label, srec in [("cal_u1a", cal), ("a6_18", a6_18), ("a6_20", a6["solver"])]:
        require(srec.get("status_code") == 0, f"Solver {label} status_code != 0")
        require(0.0 <= float(srec["gap"]) < 1e-7, f"Solver {label} gap out of bounds: {srec['gap']}")
        rel_pd = abs(float(srec["pobj"]) - float(srec["dobj"])) / max(1.0, abs(float(srec["pobj"])) + abs(float(srec["dobj"])))
        require(rel_pd < 1e-7, f"Solver {label} pobj/dobj mismatch: {rel_pd}")

    h100_med_f = float(a6_s1["h100_sxm_parity"]["post_warmup_median_sec"])
    exp_h100_proj = [float(fmt_dec(110 * h100_med_f / 3600.0, 2)), float(fmt_dec(120 * h100_med_f / 3600.0, 2))]
    require(
        a6_s1["h100_sxm_parity"]["projected_full_110_120_hr"] == exp_h100_proj,
        f"H100 projection drift: {a6_s1['h100_sxm_parity']['projected_full_110_120_hr']} != {exp_h100_proj}",
    )
    arb_lb_f = float(a6_s1["epyc64_arb"]["iter1_lower_bound_sec"])
    exp_sp_floor = math.floor((arb_lb_f / h100_med_f) * 10.0) / 10.0
    require(
        abs(float(a6_s1["h100_sxm_parity"]["iter1_speedup_floor_1dec_vs_median"]) - exp_sp_floor) < 1e-9,
        f"H100 vs Arb conservative speedup floor drift: {exp_sp_floor}",
    )

    require(za["total_count"] == 490 and za["failed"] == 0, "Cold zonal build incomplete")
    require(za["sha256_verified_ok"] == 490 and za["sha256_failed"] == 0, "Zonal SHA-256 check failed")
    require(za["part2_time_v"]["exit_status"] == 0, "zonal_build_part2_time_v exit != 0")
    require(zz["verified_ok"] is True, "Shipped ZZ verification not verified_ok")
    require(zz["selftest_passed"] is True, "Shipped ZZ selftest_passed is not True")
    require(zz["zonal_manifest_authenticated"] is True, "Shipped ZZ did not authenticate 490/490 zonals")
    require(zz["inputs_exact_sha256_match"] is True, "Shipped ZZ inputs_exact_sha256_match is not True")
    require(zz["recorded_input_hashes_matched"] == 5, f"Shipped ZZ must match 5 recorded input hashes, got {zz.get('recorded_input_hashes_matched')}")
    require(zz["archived_uninterrupted_runs"] == 1, f"Shipped ZZ must record 1 archived uninterrupted run, got {zz.get('archived_uninterrupted_runs')}")
    require(zz["hygiene_scan_personal_path_hits"] == 0, f"Shipped ZZ hygiene scan hit count must be 0, got {zz.get('hygiene_scan_personal_path_hits')}")
    require(zz["zonal_tables_authenticated"] == 490, "Shipped ZZ must authenticate 490/490 zonal tables")
    require(tv["exit_status"] == 0 and tv["swaps"] == 0, "Shipped time -v exit/swap check failed")
    require(bs4["rejected"] is True and bs4["exit_code"] == 1, "Dedicated big_sos4 C4 control must record rejected=True, exit_code=1")
    require(bs4["verifier_sha256"] == zz["verifier_sha256"], "Dedicated big_sos4 control verifier SHA-256 differs from shipped verifier")
    require(bs4["contemporaneous_input_hashes_matched"] == 10, f"Dedicated big_sos4 must match 10 contemporaneous inputs, got {bs4.get('contemporaneous_input_hashes_matched')}")
    require(bs4["extracted_certificate_files_hashed"] == 355, "Dedicated big_sos4 must hash all 355 extracted certificate files")
    require(bs4["zonal_tables_authenticated"] == 490, "Dedicated big_sos4 must authenticate 490/490 zonal tables")
    require(bs4["psd_passed_blocks"] == 138, "Dedicated big_sos4 must pass 138/138 Arb PD checks")
    require(set(bs4["constraints_exact_zero"].keys()) == {"c1", "c2", "c3"}, "Dedicated big_sos4 must pass Constraints 1-3 exact zero")
    require(bs4["reason"] == "FAILED! Constraint 4 is NOT zero!", f"Unexpected big_sos4 rejection reason: {bs4.get('reason')!r}")
    require(bs4["tamper_diff"]["modified_file"] == "dense_sos4_7_5.txt" and bs4["tamper_diff"]["entry"] == [23, 23] and bs4["tamper_diff"]["orig_num_bits"] > 200, "Dedicated big_sos4 tamper_diff mismatch")
    require(bs4["hygiene_scan_personal_path_hits"] == 0, f"Dedicated big_sos4 hygiene scan hit count must be 0, got {bs4.get('hygiene_scan_personal_path_hits')}")
    require(bs4_tv["exit_status"] == 1 and bs4_tv["swaps"] == 0, "Dedicated big_sos4 time -v exit/swap check failed")
    require(zz_arch["verified_ok"] is True, "Archived earlier ZZ verification not verified_ok")
    require(zz_arch["cold_zonal_tables_regenerated"] == 490, "Archived cold replay must record 490/490 regenerated zonal tables")
    require(zz_arch["archived_controls_rejected"] == 7, "Archived earlier controls must record 7/7 rejected")
    require(v1["verified_ok"] is True, "Archival split-QQ verification not verified_ok")
    require(ar["file_count"] == 355 and ar["asymmetric_block_count"] == 0, "A(6) archive inventory/symmetry failed")
    require(ar["non_identity_transform_count"] == 0, "A(6) archive has non-identity transforms")
    require(ar["max_weighted_sos_deg"] <= 20, "A(6) archive weighted SOS degree exceeds 20")
    require(
        ar.get("prefactor_total_count") == 143
        and ar.get("prefactor_literal_count") == 25
        and ar.get("prefactor_scaled_count") == 118,
        "A(6) archive prefactor breakdown mismatch (expected 143 = 25 literal + 118 scaled)",
    )
    require(lp_a6["certified_exact_rational"] is True, "Delsarte LP baseline not exact-rational certified")
    require(lp_a6["polynomial_degree"] == 7, f"Expected LP polynomial degree 7, got {lp_a6.get('polynomial_degree')}")
    lp_coeffs_raw = lp_a6.get("lp_certified_coefficients")
    lp_denom = lp_a6.get("lp_certified_common_denominator")
    require(isinstance(lp_coeffs_raw, dict) and lp_denom == 10 ** 6, "Missing exported lp_certified_coefficients or denominator in verified_metrics.json")
    lp_coeffs = {int(k): Fraction(*map(int, v.split("/", 1))) for k, v in lp_coeffs_raw.items()}
    require(lp_coeffs.get(0) == Fraction(1, 1), f"LP degree-0 coefficient must be 1, got {lp_coeffs.get(0)}")
    lp_nz_degs = sorted(k for k in lp_coeffs if k > 0)
    require(lp_nz_degs == lp_a6["nonzero_gegenbauer_degrees"], f"LP nonzero degree mismatch: {lp_nz_degs}")
    require(max(lp_nz_degs) == lp_a6["polynomial_degree"], "LP polynomial_degree != max nonzero coefficient degree")
    lp_bound_frac = Fraction(*map(int, lp_a6["bound_rational"].split("/", 1)))
    require(sum(lp_coeffs.values()) == lp_bound_frac, f"Sum of exported LP coefficients {sum(lp_coeffs.values())} != {lp_bound_frac}")
    require(a6_18["certified_exact"] is False, "Intermediate d=18 run must be marked certified_exact=False")
    require(
        piv["block_count"] == 138
        and piv["all_pivots_ge_1e_16"] is True
        and piv["byte_identical_to_archived_cold_replay"] is True,
        "LDL^T pivot floor or byte-equality check failed",
    )

    a6_frac = rat_to_fraction(a6["certified_rational_bound"])
    a6_bound = a6_frac.numerator // a6_frac.denominator
    a6_lb = a6["lower_bound"]
    a6_prior = a6["prior_upper_bound"]
    a6_rat_disp = a6["certified_rational_bound"].replace("//", "/")

    require(a6["new_upper_bound"] == a6_bound, f"A(6) bound drift: {a6['new_upper_bound']} != floor({a6_frac})")
    require(a6_lb <= a6_bound < a6_prior, f"A(6) inequality invalid: {a6_lb} <= {a6_bound} < {a6_prior}")
    require(a6_frac < Fraction(a6_bound + 1, 1), f"Certified rational {a6_frac} not < {a6_bound + 1}")

    require(len(adv) == 10, f"Expected 10 negative control records (8 global-LCM ZZ + 2 stock), got {len(adv)}")
    for k, v in adv.items():
        require(v["rejected"] is True, f"Negative control {k} did not reject!")
        require(bool(v.get("reason", "").strip()), f"Negative control {k} missing parsed failure reason")
    n_zz_adv = sum(1 for k in adv if k.startswith("shipped_zz_"))
    n_stock_adv = sum(1 for k in adv if k.startswith("a6_stock_"))
    require(n_zz_adv == 8 and n_stock_adv == 2, f"Expected 8 shipped global-LCM ZZ + 2 stock controls, got {n_zz_adv}+{n_stock_adv}")

    tex_clean = strip_latex_comments(tex)

    # 2. Strict semantic inequality, COMPLETE theorem hypothesis, corollary, §2 spec, and abstract checks
    require(rf"A(6, \arccos(1/3)) \le {a6_bound}" in tex_clean, f"Missing A(6, arccos(1/3)) <= {a6_bound} in manuscript.tex")
    require(rf"{a6_lb} \le A(6, \arccos(1/3)) \le {a6_bound}" in tex_clean, f"Missing {a6_lb} <= A(6) <= {a6_bound} in manuscript.tex")
    require(rf"{a6_lb} \le \Delta_7 \le {a6_bound}" in tex_clean, f"Missing {a6_lb} <= Delta_7 <= {a6_bound} in manuscript.tex")
    require(rf"A(6, \arccos(1/3)) \ge {a6_bound}" not in tex_clean, f"Inverted operator A(6) >= {a6_bound} in manuscript.tex")
    for m_eq in re.finditer(r"A\(6,\s*\\arccos\(1/3\)\)\s*=\s*\d+", tex_clean):
        prefix = tex_clean[max(0, m_eq.start() - 25) : m_eq.start()]
        require(
            re.search(r"whether\s+\$$", prefix) is not None,
            f"Assertive false equality in manuscript.tex: {m_eq.group(0)}",
        )
    require(re.search(r"A\(6,\s*(?:\\)?arccos\(1/3\)\)\s*=\s*\d+", abs_plain) is None, "False equality A(6) = k in abstract_plain.txt")
    require(re.search(r"A\(6,\s*(?:\\)?arccos\(1/3\)\)\s*=\s*\d+", readme) is None, "False equality A(6) = k in README.md")
    require("(14, 16, 16)" in tex_clean and has_whole_token("34.2444", tex_clean) and has_whole_token("349/10", tex_clean), "Missing exact Tomar (14, 16, 16) comparison in manuscript.tex")

    # §2 required mathematical specification checks (DCG/EM Revision invariants)
    require(r"Z_{[0,0]}(\varnothing, \varnothing) = e_1 e_1^{\mathsf{T}}" in tex_clean, "Missing explicit empty-set kernel Z_{[0,0]}(empty, empty) = e_1 e_1^T in §2")
    require(r"K(\varnothing, \varnothing) = (M_{[0,0]})_{1,1}" in tex_clean, "Missing explicit K(empty, empty) = (M_{[0,0]})_{1,1} in §2")
    require("2^a" in tex_clean and "repeated pair" in tex_clean, "Missing singleton 2^a scaling convention in §2")
    require("143" in tex_clean and r"\mathcal{W}_k" in tex_clean and "25" in tex_clean and "118" in tex_clean, "Missing 143 (25 literal + 118 scaled) prefactors / W_k specification in §2")
    require("degree-$7$" in tex_clean and "37.6595" in tex_clean and "4{,}000" in tex_clean, "Missing degree-7 LP polynomial / 4,000-node grid optimum distinction in §1")
    lp_tex_nums = ",\\, ".join(fmt_tex_int(int(lp_coeffs[d] * lp_denom)) for d in lp_nz_degs)
    lp_tex_degs = ", ".join(str(d) for d in lp_nz_degs)
    expected_lp_phrase = (
        rf"with normalized Gegenbauer coefficients $1$ at degree $0$ and "
        rf"$({lp_tex_nums})/10^6$ at degrees ${lp_tex_degs}$, "
        rf"searched within cutoff ${lp_a6['degree']}$ and verified over $[-1, {lp_a6['costheta_rational']}]$ "
        rf"in a degree-${lp_a6['degree']}$ Bernstein basis across ${lp_a6['bernstein_subdivision_leaves']}$ subintervals---"
        rf"proving the exact feasible bound ${fmt_tex_int(lp_bound_frac.numerator)}/{fmt_tex_int(lp_bound_frac.denominator)} = {fmt_dec(lp_a6['bound_float'], 6)}$"
    )
    require(expected_lp_phrase in tex_clean, f"Intro §1 exact LP coefficient vector or Bernstein bound mismatch against verified_metrics.json")
    require("Tomar2026Cos13" in tex_clean, "Missing primary Tomar2026Cos13 citation in manuscript.tex")
    require(r"\cite[\S 9]{Tomar2026v3}, \cite[\S 9]{Tomar2026Hexagon}" in tex_clean, "Expected split Lean 4 citations \\cite[\\S 9]{Tomar2026v3}, \\cite[\\S 9]{Tomar2026Hexagon}")
    require(r"\cite[\S 9]{Tomar2026v3,Tomar2026Hexagon}" not in tex_clean, "Combined \\cite[\\S 9]{Tomar2026v3,Tomar2026Hexagon} must be split")
    require("minimal angle at least" in tex_clean, "Missing 'minimal angle at least' qualifier in §1")
    require(r"Fix $x \in X$" in tex_clean and r"Fix $x \in S^6$" not in tex_clean, "Corollary 2 proof must say 'Fix $x \\in X$' rather than '$x \\in S^6$'")
    require("E_7" in tex_clean, "Missing E_7 root system realization of lower bound 32 in §1")
    require("SchuttevanDerWaerden1953" in tex_clean and "MittelmannVallentin2010" in tex_clean and "MachadodeOliveiraFilho2018" in tex_clean, "Missing required prior-art citations")
    require("Lean~4" in tex_clean and "five of the six" in tex_clean, "Missing accurate Tomar Lean 4 v3 vs Hexagon v1 distinction")
    require("sample SD" in tex_clean, "Missing explicit 'sample SD' label in Appendix A")
    require(r"\hypersetup{" in tex_clean and "pdftitle=" in tex_clean and "pdfauthor=" in tex_clean, "Missing PDF Title/Author hypersetup metadata")
    require("Lasserre Level-2" not in tex_clean and "Lasserre Level-2" not in abs_plain and "Lasserre Level-2" not in readme, "Replace 'Lasserre Level-2' with 'Lasserre level t = 2'")
    require("every exponent is at most $10 < 128$" not in tex_clean, "Stale false exponent claim ('every exponent is at most 10 < 128') found in manuscript.tex")
    require("abandoned attempts" not in tex_clean.lower() and "abandoned attempts" not in readme.lower(), "Hardcoded 'abandoned attempts' author claim found in manuscript or README")
    require("zero path leaks" not in tex_clean.lower() and "0 path leaks" not in readme.lower(), "Unscoped 'zero path leaks' claim found in manuscript or README")

    m_title = re.search(r"\\title\{(.*?)\}", tex_clean, re.S)
    require(m_title is not None and rf"A(6, \arccos(1/3)) \le {a6_bound}" in m_title.group(1), "Title missing A(6) bound")
    m_tex_abs = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", tex_clean, re.S)
    require(m_tex_abs is not None, "Missing abstract in manuscript.tex")
    tex_abs = m_tex_abs.group(1)
    require(
        rf"We prove that $A(6, \arccos(1/3)) \le {a6_bound}$: any spherical code on $S^5 \subset \RR^6$ with pairwise inner products at most $1/3$ has at most ${a6_bound}$ elements." in tex_abs,
        "Abstract missing exact main hypothesis/conclusion sentence ('pairwise inner products at most $1/3$ has at most 33 elements')",
    )
    require(rf"{a6_lb} \le A(6, \arccos(1/3)) \le {a6_bound}" in tex_abs, "Abstract missing A(6) interval")
    require(
        rf"The maximum local kissing degree attainable over all seven-dimensional kissing configurations therefore satisfies ${a6_lb} \le \Delta_7 \le {a6_bound}$." in tex_abs,
        "Abstract missing exact existential/universal Delta_7 quantifier sentence",
    )
    require("Equivalently, in any seven-dimensional kissing configuration" not in tex_abs, "Old flawed quantifier sentence still in LaTeX abstract")
    require("(14, 20, 20)" in tex_abs, "Abstract missing (14, 20, 20) degrees")
    require(rf"certifying $|C| \le {a6_rat_disp} < {a6_bound + 1}$" in tex_abs, f"Abstract missing exact inequality certifying |C| <= {a6_rat_disp} < {a6_bound + 1}")
    require(has_whole_token("138", tex_abs) and has_whole_token("490", tex_abs), "Abstract missing 138 blocks or 490 zonal tables")
    require("(a consolidated script, not itself rerun end-to-end)" in tex_abs, "Abstract missing consolidated-script qualifier")
    require("VmHWM" not in tex_abs and f"{n_zz_adv}/{n_zz_adv}" not in tex_abs, "Concise abstract must not contain runtime/VmHWM/control counts")
    require("publicly released" not in tex_abs.lower(), "Abstract must not claim 'publicly released' before release is live")

    # Body negative-control checks (in Section 5, Appendix A & README)
    require(has_whole_token(f"{n_zz_adv}/{n_zz_adv}", tex_clean), f"manuscript.tex missing whole-token negative-control count {n_zz_adv}/{n_zz_adv}")
    require(re.search(rf"\${n_zz_adv}/{n_zz_adv}\$\s+runs\s+across\s+\$7/7\$\s+perturbation\s+types\s+rejected", tex_clean) is not None, f"manuscript.tex missing exact ${n_zz_adv}/{n_zz_adv}$ runs across $7/7$ perturbation types rejected phrase")
    require("failure mode" not in tex_clean.lower() and "failure mode" not in tab_audit.lower() and "failure mode" not in readme.lower(), "Replace 'failure mode(s)' with 'perturbation type(s)'")
    require(has_whole_token(f"{n_zz_adv}/{n_zz_adv}", readme), f"README.md missing whole-token negative-control count {n_zz_adv}/{n_zz_adv}")
    require(re.search(rf"`{n_zz_adv}/{n_zz_adv}`\s+Global-LCM", readme) is not None, f"README.md missing `{n_zz_adv}/{n_zz_adv}` Global-LCM heading")

    # MSC 2020 codes, HAL & arXiv categories, Acknowledgments, and canonical GitHub repository URL
    canonical_repo = "https://github.com/krisselberg/spherical-code-a6-cert"
    require("52C17" in tex_clean and "90C22" in tex_clean, "MSC 2020 codes (52C17, 90C22) missing in manuscript.tex")
    require("52C17" in pdf_txt and "90C22" in pdf_txt, "MSC 2020 codes (52C17, 90C22) missing in manuscript.pdf")
    require("52C17" in readme and "90C22" in readme, "MSC 2020 codes missing in README.md")
    require("hal.science" in readme and "HAL" in readme, "HAL preprint target missing in README.md")
    require("math.MG" in readme and "math.CO" in readme and "math.OC" in readme, "arXiv categories missing in README.md")
    require(
        "Tejasvi Singh Tomar" in tex_clean
        and "David de Laat" in tex_clean
        and "Nando Leijenhorst" in tex_clean
        and "de Muinck Keizer" in tex_clean,
        "Acknowledgments missing required contributors in manuscript.tex",
    )
    require(canonical_repo in tex_clean, f"Canonical GitHub URL missing in manuscript.tex: {canonical_repo}")
    require(canonical_repo in readme, f"Canonical GitHub URL missing in README.md: {canonical_repo}")
    require(canonical_repo in cff, f"Canonical GitHub URL missing in CITATION.cff: {canonical_repo}")
    require("planned public release" not in tex_clean.lower(), "Stale 'planned public release' wording still in manuscript.tex")

    for m_int in re.finditer(rf"{a6_lb}\s*\\le\s*A\(6,\s*\\arccos\(1/3\)\)\s*\\le\s*(\d+)(?:\s*([+-]\s*\d+))?", tex_clean):
        require(m_int.group(2) is None, f"Tampered arithmetic suffix on A(6) interval bound: {m_int.group(0)}")
        require(int(m_int.group(1)) == a6_bound, f"Contradictory A(6) interval bound: {m_int.group(0)}")

    thms = re.findall(r"\\begin\{theorem\}(.*?)\\end\{theorem\}", tex_clean, re.S)
    require(len(thms) == 1, f"Expected 1 theorem environment in manuscript.tex, found {len(thms)}")
    thm_body = thms[0]
    thm_norm = re.sub(r"\s+", " ", re.sub(r"\\label\{[^}]+\}", "", thm_body)).strip()
    expected_thm_norm = (
        rf"Any spherical code $C \subset S^5$ satisfying $x \cdot y \le 1/3$ for all distinct $x, y \in C$ "
        rf"has cardinality at most ${a6_rat_disp}$. Consequently, \[ {a6_lb} \le A(6, \arccos(1/3)) \le {a6_bound}. \]"
    )
    require(thm_norm == expected_thm_norm, f"Theorem 1 statement mismatch:\n  got: {thm_norm!r}\n  exp: {expected_thm_norm!r}")

    cors = re.findall(r"\\begin\{corollary\}(.*?)\\end\{corollary\}", tex_clean, re.S)
    require(len(cors) == 1, "Expected 1 corollary environment")
    cor_body = cors[0]
    cor_norm = re.sub(r"\s+", " ", re.sub(r"\\label\{[^}]+\}", "", cor_body)).strip()
    expected_cor_hyp = (
        r"Let $\Delta_7$ denote the maximum local kissing degree over all seven-dimensional kissing configurations "
        r"$X \subset S^6$, that is, the maximum number of points in $X$ at angular distance $\pi/3$ from a fixed point $x \in X$."
    )
    require(expected_cor_hyp in cor_norm, f"Corollary 2 exact definition/quantifier mismatch in: {cor_norm!r}")
    require(r"$\Delta_7 = A(6, \arccos(1/3))$" in cor_norm, "Corollary 2 missing exact identity Delta_7 = A(6, arccos(1/3))")
    m_cor_eq = re.search(r"\\\[(.*?)\\\]", cor_body, re.S)
    require(m_cor_eq is not None, "Corollary 2 missing displayed conclusion equation")
    cor_eq_norm = re.sub(r"\s+", " ", m_cor_eq.group(1)).strip()
    require(
        cor_eq_norm == rf"{a6_lb} \le \Delta_7 \le {a6_bound}.",
        f"Corollary 2 displayed conclusion mismatch: {cor_eq_norm!r}",
    )

    # Verify exact rendered ASCII CLI options in pdftotext -layout output (zero split options, zero en-dash ligatures!)
    required_pdf_cli_options = [
        "--zonal-sha256=./data/zonal_n6_expected_sha256.txt",
        f"--expect-n={a6['n']}",
        f"--expect-costheta={zz['costheta_rational']}",
        f"--expect-objective={a6['certified_rational_bound']}",
        f"--expect-degrees={','.join(str(v) for v in a6['hierarchy'])}",
        "--prune-intermediates",
        "--zonal-sha256",
        "--require-cold-zonal",
        "--selftest-only",
        f"--expect-n={a6['n'] + 1}",
        f"--expect-n={a6['n'] + 1} --expect-n={a6['n']}",
    ]
    for opt in required_pdf_cli_options:
        require(opt in pdf_layout, f"Rendered PDF (pdftotext -layout) missing contiguous ASCII option: {opt!r}")
    pdf_layout_ws = re.sub(r"\s+", " ", pdf_layout)
    require("Duplicate CLI flag rejected: --expect-n" in pdf_layout_ws, "Rendered PDF missing literal ASCII 'Duplicate CLI flag rejected: --expect-n'")
    require(
        re.search(r"[\u2013\u2014](?:expect-|zonal-sha256|prune-intermediates|require-cold-zonal|selftest-only)", pdf_layout) is None,
        "Rendered PDF contains en-dash/em-dash corrupted CLI option!",
    )

    # Verify exact theorem-binding CLI command flags in BOTH README.md (all occurrences + Steps 5 & 6) AND Appendix A
    h_csv = ",".join(str(v) for v in a6["hierarchy"])
    exp_cli_flags = [
        f"--expect-n={a6['n']}",
        f"--expect-costheta={zz['costheta_rational']}",
        f"--expect-objective={a6['certified_rational_bound']}",
        f"--expect-degrees={h_csv}",
    ]
    for fl in exp_cli_flags:
        require(fl in tex_clean, f"Appendix A theorem-binding CLI missing exact flag: {fl}")
    # Every --expect-n= anywhere in README.md or manuscript.tex must be either n=6 or the documented mismatch control n=7
    for s_lbl, s_txt in [("README.md", readme), ("manuscript.tex", tex_clean)]:
        for m_en_all in re.finditer(r"--expect-n=([0-9]+)", s_txt):
            require(
                m_en_all.group(1) in {str(a6["n"]), str(a6["n"] + 1)},
                f"Unexpected --expect-n={m_en_all.group(1)} in {s_lbl}",
            )
    require(f"`--expect-n={a6['n'] + 1} --expect-n={a6['n']}`" in readme, "README duplicate-flag control missing exact --expect-n=7 --expect-n=6")
    m_step5 = re.search(r"# 5\. Run symbolic verification(.*?)# 6\. Optional:", readme, re.S)
    require(m_step5 is not None, "Could not locate Step 5 verification command in README.md")
    m_step6 = re.search(r"# 6\. Optional:(.*?)```", readme, re.S)
    require(m_step6 is not None, "Could not locate Step 6 control command in README.md")
    for step_name, step_txt in [("README Step 5", m_step5.group(1)), ("README Step 6", m_step6.group(1))]:
        for fl in exp_cli_flags:
            require(
                re.search(re.escape(fl) + r"(?=\s|$|\\)", step_txt) is not None,
                f"{step_name} missing exact theorem-binding flag {fl}",
            )
        # Reject any unexpected --expect-n=K inside runnable commands (commented prose excluded)
        code_lines = [ln for ln in step_txt.splitlines() if not ln.lstrip().startswith("#")]
        code_body = "\n".join(code_lines)
        for m_en in re.finditer(r"--expect-n=(\S+)", code_body):
            require(m_en.group(1) == str(a6["n"]), f"Unexpected --expect-n={m_en.group(1)} in {step_name}")
        for m_ec in re.finditer(r"--expect-costheta=(\S+)", code_body):
            require(m_ec.group(1) == zz["costheta_rational"], f"Unexpected --expect-costheta={m_ec.group(1)} in {step_name}")
        for m_eo in re.finditer(r"--expect-objective=(\S+)", code_body):
            require(m_eo.group(1) == a6["certified_rational_bound"], f"Unexpected --expect-objective={m_eo.group(1)} in {step_name}")
        for m_ed in re.finditer(r"--expect-degrees=(\S+)", code_body):
            require(m_ed.group(1) == h_csv, f"Unexpected --expect-degrees={m_ed.group(1)} in {step_name}")

    require(
        f"We prove that A(6, arccos(1/3)) <= {a6_bound}: any spherical code on S^5 in R^6 with pairwise inner products at most 1/3 has at most {a6_bound} elements." in abs_plain,
        "abstract_plain.txt missing exact main hypothesis/conclusion sentence ('pairwise inner products at most 1/3 has at most 33 elements')",
    )
    require(f"{a6_lb} <= A(6, arccos(1/3)) <= {a6_bound}" in abs_plain, "Missing A(6) interval in abstract_plain.txt")
    require(
        f"The maximum local kissing degree attainable over all seven-dimensional kissing configurations therefore satisfies {a6_lb} <= Delta_7 <= {a6_bound}." in abs_plain,
        "Missing exact existential/universal Delta_7 sentence in abstract_plain.txt",
    )
    require("Equivalently, in any seven-dimensional kissing configuration" not in abs_plain, "Old flawed quantifier sentence still in abstract_plain.txt")
    require(f"certifying |C| <= {a6_rat_disp} < {a6_bound + 1}" in abs_plain, "Missing exact certifying |C| <= 3399/100 < 34 in abstract_plain.txt")
    require("(14, 20, 20)" in abs_plain and has_whole_token(a6_rat_disp, abs_plain), "Missing (14, 20, 20) or exact rational bound in abstract_plain.txt")
    require(has_whole_token("138", abs_plain) and has_whole_token("490", abs_plain), "Missing 138 blocks or 490 zonal tables in abstract_plain.txt")
    require("(a consolidated script, not itself rerun end-to-end)" in abs_plain, "abstract_plain.txt missing consolidated-script qualifier")
    require("VmHWM" not in abs_plain and f"{n_zz_adv}/{n_zz_adv}" not in abs_plain, "Concise abstract_plain.txt must not contain runtime/VmHWM/control counts")
    require(f"A(6, arccos(1/3)) >= {a6_bound}" not in abs_plain, "Inverted A(6) >= in abstract_plain.txt")
    require(800 <= len(abs_plain.strip()) <= 1080, f"abstract_plain.txt outside concise 800-1080 char window: {len(abs_plain.strip())}")

    require(f"A(6, arccos(1/3)) <= {a6_bound}" in cff, "Title mismatch in CITATION.cff")
    require("license: MIT" in cff, "License mismatch in CITATION.cff")
    require("kselberg@alumni.princeton.edu" in cff, "Email mismatch in CITATION.cff")
    require("0009-0007-7995-7655" in cff and "0009-0007-7995-7655" in tex_clean, "ORCID missing")

    # 3. Structural Row-by-Row & Cell-by-Cell Verification of ALL 3 LaTeX Tables + README Table
    a6_pobj = fmt_dec(a6["solver"]["pobj"], 7)
    a6_dobj = fmt_dec(a6["solver"]["dobj"], 7)
    cal_pobj = fmt_dec(cal["pobj"], 8)
    a6_18_pobj = fmt_dec(a6_18["pobj"], 7)
    a6_time_s = fmt_dec(a6["solver"]["solve_sec"], 2)
    a6_dixon_h = fmt_dec(a6["rounding"]["dixon_pseudoinverse_sec"] / 3600.0, 3)
    zz_tot_s = fmt_tex_int(int(zz["total_verify_sec"])) + f".{int(round((zz['total_verify_sec'] % 1) * 10))}"
    zz_wall_s_tex = fmt_tex_int(int(tv["wall_clock_sec"]))
    zz_hwm = fmt_dec(tv["max_rss_gib"], 2)
    zz_sha8 = zz["verifier_sha256"][:8]
    h100_med = fmt_dec(h100_med_f, 2)
    epyc_oz_med = fmt_dec(k5_s1["epyc64_ozaki"]["post_warmup_median_sec"], 1)
    epyc_arb_it2 = fmt_dec(k5_s1["epyc64_arb"]["post_warmup_sec_per_iter"], 1)
    epyc_a6_lb = fmt_dec(arb_lb_f, 2)
    epyc_a6_rss = fmt_dec(a6_s1["epyc64_arb"]["observed_rss_gib"], 2)
    h100_proj_lo = fmt_dec(exp_h100_proj[0], 2)
    h100_proj_hi = fmt_dec(exp_h100_proj[1], 2)

    # Table 1 whole-cell verification (catches direction flips like \ge -> \le and digit-extension like 33 -> 330!)
    t1_rows = parse_latex_table_rows(tab_bounds)
    require(len(t1_rows) == 6, f"Table 1 must have 6 rows, got {len(t1_rows)}")
    for r in t1_rows:
        require(len(r) == 5, f"Table 1 row must have 5 columns: {r}")
    require(
        t1_rows[0][1] == r"$16$ equiang.\ lines"
        and t1_rows[0][2] == "---"
        and t1_rows[0][3] == "Exact"
        and t1_rows[0][4] == rf"$\ge {a6_lb}$",
        f"Table 1 Row 1 lower bound cell mismatch: {t1_rows[0]}",
    )
    require(
        t1_rows[1][1] == rf"deg.\ ${lp_a6['polynomial_degree']}$ (grid deg.\ ${lp_a6['degree']}$)"
        and t1_rows[1][2] == rf"$\approx {fmt_dec(lp_a6['numerical_lp_optimum'], 4)}$ (4k-grid)"
        and t1_rows[1][3] == rf"${lp_a6['bound_rational']}$ (${fmt_dec(lp_a6['bound_float'], 6)}$)"
        and t1_rows[1][4] == rf"$\le {lp_a6['integer_upper_bound']}$",
        f"Table 1 Row 2 LP cell mismatch: {t1_rows[1]}",
    )
    require(
        "BachocVallentin2008" in t1_rows[2][0]
        and t1_rows[2][1] == "3-pt SDP"
        and t1_rows[2][2] == "---"
        and t1_rows[2][3] == "---"
        and t1_rows[2][4] == rf"$\le {a6['prior_three_point_upper_bound']}$",
        f"Table 1 Row 3 3-pt cell mismatch: {t1_rows[2]}",
    )
    require(
        t1_rows[3][1] == r"$(14,16,16)$"
        and t1_rows[3][2] == rf"${fmt_dec(a6['prior_tomar_14_16_16_sdp'], 4)}$"
        and t1_rows[3][3] == rf"${a6['prior_tomar_14_16_16_cert']}$"
        and t1_rows[3][4] == rf"$\le {a6_prior}$",
        f"Table 1 Row 4 Tomar cell mismatch: {t1_rows[3]}",
    )
    require(
        t1_rows[4][1] == r"$(14,18,18)$"
        and t1_rows[4][2] == rf"${a6_18_pobj}$"
        and t1_rows[4][3] == "Uncertified"
        and t1_rows[4][4] == "---",
        f"Table 1 Row 5 d=18 cell mismatch: {t1_rows[4]}",
    )
    require(
        t1_rows[5][1] == r"$\mathbf{(14,20,20)}$"
        and t1_rows[5][2] == rf"$\mathbf{{{a6_pobj}}}$"
        and t1_rows[5][3] == rf"$\mathbf{{{a6_rat_disp}}}$ (${fmt_dec(a6['certified_decimal_bound'], 2)}$)"
        and t1_rows[5][4] == rf"$\mathbf{{\le {a6_bound}}}$",
        f"Table 1 Row 6 theorem cell mismatch: {t1_rows[5]}",
    )

    # Table 2 (Audit, 15 rows x 2 columns) whole-cell verification
    t2_rows = parse_latex_table_rows(tab_audit)
    t2_map = {r[0]: r[1] for r in t2_rows}
    require(len(t2_rows) == 15, f"Table 2 (Audit) must have 15 rows, got {len(t2_rows)}")
    for r in t2_rows:
        require(len(r) == 2, f"Table 2 (Audit) row must have 2 columns: {r}")
    c1_s = fmt_dec(zz["constraints"]["c1"]["sec"], 1)
    c2_s = fmt_dec(zz["constraints"]["c2"]["sec"], 1)
    c3_s = fmt_dec(zz["constraints"]["c3"]["sec"], 1)
    c4_s_tex = fmt_tex_int(int(zz["constraints"]["c4"]["sec"])) + f".{int(round((zz['constraints']['c4']['sec'] % 1) * 10))}"
    c4_sos_tex = fmt_tex_int(int(zz["c4_sos_total_sec"])) + f".{int(round((zz['c4_sos_total_sec'] % 1) * 10))}"
    c4_zon_tex = fmt_tex_int(int(zz["c4_zonal_sec"])) + f".{int(round((zz['c4_zonal_sec'] % 1) * 10))}"
    c4_rem_s = fmt_dec(zz["c4_other_sec"], 1)
    require(
        t2_map[r"Hierarchy parameters $(n, \cos\theta, d_1, d_2, d_3)$"]
        == rf"$({a6['n']}, {a6['costheta']}, {h_csv})$, $138$ blocks ($60$ irrep $+ 78$ SOS), $N_{{\dim}} = {fmt_tex_int(a6_s1['K_dim'])}$, max block ${ar['max_block_dim']} \times {ar['max_block_dim']}$",
        "Table 2 hierarchy row mismatch",
    )
    rnd = a6["rounding"]
    require(
        t2_map["Exact Dixon system / rounding time"]
        == rf"${fmt_tex_int(rnd['linear_system_rows'])} \times {fmt_tex_int(rnd['linear_system_cols'])}$, pseudoinverse ${a6_dixon_h}\,\text{{h}}$ (total ${fmt_dec(rnd['rounding_total_sec']/3600.0, 3)}\,\text{{h}}$, ${fmt_dec(rnd['rounding_final_rss_val'], 2)}\,\text{{{rnd['rounding_final_rss_unit']}}}$ RSS)",
        "Table 2 Dixon system / rounding time row mismatch",
    )
    require(
        t2_map["Certificate archive"]
        == rf"${fmt_dec(ar['uncompressed_bytes'] / (1024 ** 3), 3)}\,\text{{GiB}}$ uncomp.\ / ${fmt_dec(ar['compressed_bytes'] / (1024 ** 2), 2)}\,\text{{MiB}}$ comp.\ (${ar['file_count']}$ canonical files; ${ar['prefactor_total_count']}$ $\mathbb{{Q}}_{{\ge 0}}$-multiples of $\mathcal{{W}}_k$: ${ar['prefactor_literal_count']}$ literal, ${ar['prefactor_scaled_count']}$ scaled)",
        "Table 2 Certificate archive / prefactor row mismatch",
    )
    require(
        t2_map[r"Exact symmetry over $\mathbb{Q}$ ($M = M^{\mathsf{T}}$)"]
        == rf"${ar['dense_block_count'] - ar['asymmetric_block_count']}/{ar['dense_block_count']}$ ($0$ asymmetric blocks)",
        "Table 2 symmetry row mismatch",
    )
    require(
        t2_map[r"Polynomial exponents \& bit-packing"]
        == rf"stored SOS exp.\ $\le {ar['max_poly_exp']}$; product/zonal exp.\ $\le 20$ by degree; \texttt{{pack\_ev}} checks $[0, 128)$; weighted SOS deg.\ $\le {ar['max_weighted_sos_deg']}$",
        "Table 2 polynomial exponents & bit-packing row mismatch",
    )
    require(
        t2_map["Arb-ball Cholesky strict PD"]
        == rf"${zz['psd_passed_blocks']}/{zz['n_blocks']}$ passed (${fmt_dec(zz['psd_cholesky_sec'], 1)}\,\text{{s}}$, all natural $LDL^{{\mathsf{{T}}}}$ pivot bounds $\ge 10^{{-16}}$)",
        "Table 2 PD / pivot-bound inequality row mismatch",
    )
    require(
        t2_map["Basis transformation identity check"]
        == rf"${zz['identity_transforms']}$ exact identity (${fmt_dec(zz['transform_sec'], 1)}\,\text{{s}}$)",
        "Table 2 transform identity row mismatch",
    )
    require(
        t2_map["Cold zonal-table generation ($n=6, d_1=14$)"]
        == rf"\textbf{{$490/490$ OK}} (\texttt{{{za['wall_clock_str']}}} = ${fmt_tex_dec(za['wall_clock_sec'], 2)}\,\text{{s}}$ active across $2$ parts; App.~\ref{{app:protocol}})",
        "Table 2 zonal-table generation row mismatch",
    )
    require(
        t2_map["Global big-denominator LCM $L_M$"]
        == rf"${fmt_tex_int(zz['global_lcm_digits'])}$ digits over entries with $>200$-bit num.\ or den.\ (${fmt_tex_int(ar['unique_big_denominators_gt200bit'])}$ distinct $>200$-bit den.; ${fmt_dec(zz['global_lcm_sec'], 2)}\,\text{{s}}$)",
        "Table 2 LCM row mismatch",
    )
    require(
        t2_map[r"Constraints 1 / 2 / 3 exact zero over $\mathbb{Q}$"]
        == rf"${c1_s}\,\text{{s}}$ / ${c2_s}\,\text{{s}}$ / ${c3_s}\,\text{{s}}$",
        "Table 2 Constraints 1/2/3 row mismatch",
    )
    require(
        t2_map[r"Constraint 4 exact zero over $\mathbb{Q}$"]
        == rf"${c4_s_tex}\,\text{{s}}$ (SOS ${c4_sos_tex}\,\text{{s}}$, zonal ${c4_zon_tex}\,\text{{s}}$, remainder ${c4_rem_s}\,\text{{s}}$; $D_{{\mathrm{{global}}}}$ $20$ digits)",
        "Table 2 Constraint 4 row mismatch",
    )
    require(
        t2_map[r"Symbolic verification wall clock \& memory"]
        == rf"\textbf{{${zz_tot_s}\,\text{{s}}$}} internal / \texttt{{{tv['wall_clock_str']}}} (${zz_wall_s_tex}\,\text{{s}}$) wall; \textbf{{${zz_hwm}\,\text{{GiB}}$}} \texttt{{VmHWM}} (${tv['swaps']}$ swaps)",
        "Table 2 symbolic verification wall/memory row mismatch",
    )
    require(
        t2_map["Shipped verifier replay receipt"]
        == rf"\texttt{{{zz_sha8}...}} (${zz['recorded_input_hashes_matched']}/{zz['recorded_input_hashes_matched']}$ recorded verifier/env/manifest hashes match; $1$ uninterrupted archived run; $490/490$ zonal auth)",
        "Table 2 shipped verifier replay receipt row mismatch",
    )
    n_zz_fast = n_zz_adv - 1
    bs4_hwm = fmt_dec(bs4_tv["max_rss_gib"], 2)
    require(
        t2_map["Perturbed-input negative controls"]
        == rf"\textbf{{${n_zz_adv}/{n_zz_adv}$ rejected}} across $7/7$ perturbation types (${n_zz_fast}$ primary + $1$ dedicated C4 $>200$-bit, \texttt{{{bs4_tv['wall_clock_str']}}} / ${bs4_hwm}\,\text{{GiB}}$; + ${n_stock_adv}/{n_stock_adv}$ stock)",
        "Table 2 negative controls row mismatch",
    )
    require(
        t2_map["Archive SHA-256 (prefix)"]
        == rf"\texttt{{{ar['sha256'][:16]}...}} (${piv['block_count']}$-block pivots + $490$-file zonal manifest verified separately)",
        "Table 2 SHA prefix row mismatch",
    )

    # Table 3 (Appendix A Solver Benchmarks) whole-cell verification (catches > vs < flips!)
    t3_rows = parse_latex_table_rows(tab_solver)
    require(len(t3_rows) == 8, f"Table 3 (Solver) must have 8 rows, got {len(t3_rows)}")
    for r in t3_rows:
        require(len(r) == 7, f"Table 3 (Solver) row must have 7 columns: {r}")
    k5_imp = k5_s1["h100_sxm"]["implied_sec_per_iter_90_110"]
    a100_imp = a6_s1["a100_sxm4"]["implied_sec_per_iter_110_120"]
    require(
        r"\tau_5" in t3_rows[0][0]
        and t3_rows[0][2] == "$(14,16,16)$"
        and t3_rows[0][5] == rf"${epyc_arb_it2}\,\text{{s}}$ (it.\ 2)",
        f"Table 3 Row 1 EPYC Arb mismatch: {t3_rows[0]}",
    )
    require(
        r"\tau_5" in t3_rows[1][0]
        and t3_rows[1][2] == "$(14,16,16)$"
        and t3_rows[1][5] == rf"${epyc_oz_med}\,\text{{s}}$ (med.)",
        f"Table 3 Row 2 EPYC Ozaki mismatch: {t3_rows[1]}",
    )
    require(
        r"\tau_5" in t3_rows[2][0]
        and t3_rows[2][3] == rf"${cal_pobj}$"
        and t3_rows[2][5] == rf"${fmt_dec(k5_imp[0], 2)}$--${fmt_dec(k5_imp[1], 2)}\,\text{{s}}^*$ (imp.)"
        and fmt_dec(cal["solve_sec"], 2) in t3_rows[2][6],
        f"Table 3 Row 3 H100 tau_5 calib mismatch: {t3_rows[2]}",
    )
    require(
        t3_rows[3][2] == "$(14,18,18)$" and t3_rows[3][3] == rf"${a6_18_pobj}$" and t3_rows[3][5] == "---",
        f"Table 3 Row 4 A6 d=18 mismatch: {t3_rows[3]}",
    )
    require(
        t3_rows[4][2] == rf"$({h_csv})$"
        and t3_rows[4][5] == r"Dim.\ guard"
        and t3_rows[4][6] == rf"Rejected ($s_{{\max}}={a6_s1['s_max']}>{a6_s1['epyc64_ozaki']['max_supported_s_max']}$)",
        f"Table 3 Row 5 EPYC Ozaki dim guard mismatch: {t3_rows[4]}",
    )
    require(
        t3_rows[5][2] == rf"$({h_csv})$"
        and t3_rows[5][5] == rf"$>{epyc_a6_lb}\,\text{{s}}$ (it.\ 1)"
        and t3_rows[5][6] == rf"Censored @ ${epyc_a6_rss}\,\text{{GiB}}$",
        f"Table 3 Row 6 EPYC Arb LB / direction mismatch: {t3_rows[5]}",
    )
    require(
        t3_rows[6][2] == rf"$({h_csv})$"
        and t3_rows[6][3] == rf"${a6_pobj}$"
        and t3_rows[6][5] == rf"${fmt_dec(a100_imp[0], 2)}$--${fmt_dec(a100_imp[1], 2)}\,\text{{s}}^\dagger$ (imp.)"
        and a6_time_s in t3_rows[6][6],
        f"Table 3 Row 7 A100 A6 mismatch: {t3_rows[6]}",
    )
    require(
        t3_rows[7][2] == rf"$({h_csv})$"
        and t3_rows[7][5] == rf"${h100_med}\,\text{{s}}$ (med.)"
        and t3_rows[7][6] == rf"Proj.\ ${h100_proj_lo}$--${h100_proj_hi}\,\text{{h}}^\dagger$",
        f"Table 3 Row 8 H100 parity mismatch: {t3_rows[7]}",
    )

    # README Key Verified Results table cell-by-cell
    rm_rows = parse_readme_results_table(readme)
    require(len(rm_rows) == 1, f"README table must have 1 row, got {len(rm_rows)}")
    rm_a6 = rm_rows[0]
    require(len(rm_a6) == 8, f"README row must have 8 columns, got {len(rm_a6)}")
    require(
        "A(6" in rm_a6[0]
        and r"\Delta_7" in rm_a6[0]
        and f"${a6_lb}$" == rm_a6[1]
        and "14,16,16" in rm_a6[2]
        and f"**${a6_bound}$**" == rm_a6[3]
        and a6_pobj in rm_a6[4]
        and a6_rat_disp in rm_a6[5]
        and "138/138" in rm_a6[6]
        and tv["wall_clock_str"] in rm_a6[7]
        and zz_hwm in rm_a6[7],
        f"README A6 table row mismatch: {rm_a6}",
    )

    # 4. Whole-Token Prose, PDF, and Checksum Parity (evaluated on comment-stripped tex_clean!)
    zz_int_tex = zz_tot_s
    checks = [
        ("tex A(6) pobj", a6_pobj, tex_clean),
        ("pdf A(6) pobj", a6_pobj, pdf_txt),
        ("tex A(6) dobj", a6_dobj, tex_clean),
        ("tex cold zonal 490/490", "490/490", tex_clean),
        ("pdf cold zonal 490/490", "490/490", pdf_txt),
        ("tex zonal active str", za["wall_clock_str"], tex_clean),
        ("tex verify wall str", tv["wall_clock_str"], tex_clean),
        ("tex big_sos4 wall str", bs4_tv["wall_clock_str"], tex_clean),
        ("pdf big_sos4 wall str", bs4_tv["wall_clock_str"], pdf_txt),
        ("README big_sos4 wall str", bs4_tv["wall_clock_str"], readme),
        ("tex big_sos4 peak HWM", bs4_hwm, tex_clean),
        ("pdf big_sos4 peak HWM", bs4_hwm, pdf_txt),
        ("README big_sos4 peak HWM", bs4_hwm, readme),
        ("tex big_sos4 C4 rejected msg", "FAILED! Constraint 4 is NOT zero!", tex_clean),
        ("tex peak HWM", zz_hwm, tex_clean),
        ("pdf peak HWM", zz_hwm, pdf_txt),
        ("tex internal sec", zz_int_tex, tex_clean),
        ("tex shipped verifier sha8", zz_sha8, tex_clean),
        ("pdf shipped verifier sha8", zz_sha8, pdf_txt),
        ("README shipped verifier sha8", zz_sha8, readme),
        ("tex LCM digits", fmt_tex_int(zz["global_lcm_digits"]), tex_clean),
        ("tex H100 median", h100_med, tex_clean),
        ("tex H100 proj lo", h100_proj_lo, tex_clean),
        ("tex H100 proj hi", h100_proj_hi, tex_clean),
        ("tex conservative 97.6x", f"{fmt_dec(exp_sp_floor, 1)}\\times", tex_clean),
        ("tex EPYC Ozaki median", epyc_oz_med, tex_clean),
        ("tex EPYC Arb RSS", epyc_a6_rss, tex_clean),
        ("tex 275 off-grid small entries", "275", tex_clean),
        ("tex 5 batches of 12", "five batches of $12$", tex_clean),
        ("tex A(6) full SHA256", ar["sha256"], tex_clean),
        ("README A(6) full SHA256", ar["sha256"], readme),
        ("README 490/490", "490/490", readme),
        ("CHECKSUMS A(6) full SHA256", ar["sha256"], checksums_txt),
    ]
    for label, needle, surf in checks:
        require(has_whole_token(needle, surf), f"Whole-token parity check failed: {label} (missing '{needle}')")

    # Main body (before \appendix) must cite ONLY the primary uninterrupted shipped-verifier metrics (never stale archived metrics!)
    main_body = tex_clean.split(r"\appendix", 1)[0]
    arch_hwm = fmt_dec(zz_arch["time_v"]["max_rss_gib"], 2)
    require(arch_hwm not in main_body, f"Stale archived VmHWM ({arch_hwm}) found in main body before \\appendix")
    require(zz_arch["time_v"]["wall_clock_str"] not in main_body, f"Stale archived wall clock ({zz_arch['time_v']['wall_clock_str']}) found in main body before \\appendix")
    require("4{,}955.9" not in main_body, "Stale archived internal verify time (4,955.9) found in main body before \\appendix")

    # Exact H100 projection range check in prose (catches e.g. 92.92--93.18)
    require(
        re.search(rf"\${re.escape(h100_proj_lo)}\$--\${re.escape(h100_proj_hi)}\\,\\text\{{h\}}\$", tex_clean) is not None,
        f"Exact H100 projection range ${h100_proj_lo}$--${h100_proj_hi}$ missing in manuscript.tex",
    )
    # Reject any bogus H:MM:SS clock inside manuscript.tex prose
    allowed_clocks = {za["wall_clock_str"], tv["wall_clock_str"], bs4_tv["wall_clock_str"], zz_arch["time_v"]["wall_clock_str"]}
    for m_clk in re.finditer(r"(?<![0-9:])\d+:\d{2}:\d{2}(?![0-9:])", tex_clean):
        require(m_clk.group(0) in allowed_clocks, f"Unexpected wall-clock literal in manuscript.tex: {m_clk.group(0)}")
    # Enforce ZERO cross-host verification speedup ratios (3.19x, 24.1x, etc.) anywhere in manuscript, tables, or README!
    allowed_times = {"1", "97.6", "98.7"}
    for m_tx in re.finditer(r"(?<![0-9.])(\d+(?:\.\d+)?)\\times", tex_clean):
        require(
            m_tx.group(1) in allowed_times,
            f"Unexpected \\times multiplier in manuscript.tex (cross-host speedups are forbidden): {m_tx.group(0)}",
        )
    for surf_name, surf_txt in [("tex", tex_clean), ("pdf_txt", pdf_txt), ("readme", readme), ("tab_audit", tab_audit)]:
        require("3.19" not in surf_txt, f"Dropped cross-host speedup 3.19 found in {surf_name}")

    # Enforce clean notation (no stale c_7, W_{[0,0]}, K_{\dim}, K_5, zero-GCD, or 'trivial kernel normalized to 1')
    for surf_name, surf_txt in [("tex", tex_clean), ("tab_bounds", tab_bounds), ("tab_solver", tab_solver), ("tab_audit", tab_audit), ("abs_plain", abs_plain)]:
        require("c_7" not in surf_txt, f"Deprecated notation c_7 found in {surf_name}; use Delta_7")
        require("W_{[0,0]}" not in surf_txt, f"Undefined notation W_[0,0] found in {surf_name}; use M_[0,0]")
        require(r"K_{\dim}" not in surf_txt, f"Clashing notation K_dim found in {surf_name}; use N_dim")
        require("K_5" not in surf_txt, f"Clashing notation K_5 found in {surf_name}; use tau_5")
        require("zero-gcd" not in surf_txt.lower(), f"Overstated 'zero-GCD' label found in {surf_name}")
        require("trivial kernel normalized to" not in surf_txt.lower(), f"Ambiguous 'trivial kernel normalized to 1' found in {surf_name}")
    require("c_7" not in readme and "zero-gcd" not in readme.lower(), "Deprecated c_7 or zero-GCD found in README.md")

    # 5. Rendered PDF page-1 concise abstract length <= 1,100 chars
    m_abs = re.search(r"Abstract\s+(.*?)\n(?:2020 Mathematics Subject Classification|1\s+Introduction)", pdf_txt, re.S)
    require(m_abs is not None, "Could not locate Abstract in pdftotext output")
    rendered_abs = re.sub(r"\s+", " ", m_abs.group(1)).strip()
    require(len(rendered_abs) <= 1100, f"Rendered PDF abstract exceeds concise 1100-char limit: {len(rendered_abs)}")

    # 6. Hygiene, Discrepancy & Terminology Guardrails across ALL RAW (unstripped) text surfaces
    bad_tokens = [
        ("forbidden_host", "zeno" + "do"),
        ("forbidden_doi_prefix", "10." + "5281/"),
        ("user_path", "/Us" + "ers/"),
        ("home_path", "/ho" + "me/"),
        ("tilde_home_path", "~" + "/"),
        ("root_path", "/ro" + "ot/"),
        ("workspace_path", "/work" + "space/"),
        ("solver_phase", "TPH" + "ASE"),
        ("wrong_terminology_sp", "sphere-packing" + " record"),
        ("wrong_terminology_wr", "world" + " record"),
        ("superseded_k7_claim", "K_7 \\" + "le 131"),
        ("superseded_k7_plain", "K_7 <" + "= 131"),
        ("misattributed_tomar_ram", "90" + "5"),
        ("wrong_batch_count", "60/60" + " SOS batches"),
        ("wrong_github_owner", "ksel" + "berg/spherical-code-a6-cert"),
    ]
    allowed_third_party_tomar_doi = ("10." + "5281/") + ("zeno" + "do") + ".23603435"
    for name, surf in [("tex", tex), ("pdf_txt", pdf_txt), ("readme", readme), ("cff", cff), ("abs_plain", abs_plain), ("tab_bounds", tab_bounds), ("tab_solver", tab_solver), ("tab_audit", tab_audit)]:
        low = surf.lower()
        if name == "pdf_txt":
            # Allow ONLY the exact third-party Tomar (Oct 23, 2026) bibliography DOI inside the rendered PDF
            low = low.replace(allowed_third_party_tomar_doi.lower(), "")
        for tag, tok in bad_tokens:
            if tag == "misattributed_tomar_ram" and name not in ("tex", "pdf_txt"):
                continue
            require(tok.lower() not in low, f"Forbidden token ({tag}) found in {name}")

    # 7. Top-Journal Voice & Zero-Codename / Zero-Cyber-Jargon Guardrails on Paper Surfaces
    paper_banned_literals = [
        ("internal_codename_td159", "TD" + "159"),
        ("internal_codename_hardened_k1", "Hardened " + "K1"),
        ("internal_codename_post_k1", "post-" + "K1"),
        ("internal_slug_k1_dir", "k1_" + "cold_replay"),
        ("internal_slug_s1_json", "s1_" + "sdp_benchmarks"),
        ("internal_phase_a_space", "Phase" + " A"),
        ("internal_phase_a_tilde", "Phase~" + "A"),
        ("internal_phase_b_space", "Phase" + " B"),
        ("internal_phase_b_tilde", "Phase~" + "B"),
        ("cyber_jargon_attack_class", "attack " + "class"),
        ("cyber_jargon_exploit", "expl" + "oit"),
        ("cyber_jargon_tamper", "tamp" + "er"),
        ("cyber_jargon_poison", "pois" + "on"),
        ("cyber_jargon_adversarial", "adver" + "sarial"),
        ("cyber_jargon_hardened", "hard" + "ened"),
        ("proprietary_tensorcap", "Tensor" + "CAP"),
        ("proprietary_lampson", "Lamp" + "son"),
        ("proprietary_proofrun", "Proof" + "Run"),
    ]
    for name, surf in [("tex", tex), ("pdf_txt", pdf_txt), ("abs_plain", abs_plain), ("tab_bounds", tab_bounds), ("tab_solver", tab_solver), ("tab_audit", tab_audit)]:
        low = surf.lower()
        # Allow the exact published 2018 Experimental Mathematics title by Machado & de Oliveira Filho
        low_no_machado = re.sub(r"exploiting\s+polynomial\s+symmetry", "", low)
        for tag, tok in paper_banned_literals:
            target_low = low_no_machado if tag == "cyber_jargon_exploit" else low
            require(tok.lower() not in target_low, f"Journal-voice forbidden token ({tag}) found in {name}")
        require(re.search(r"\b(?:K" + r"1|S" + r"1)\b", surf) is None, f"Internal milestone slug (K1/S1) found in {name}")


def run_mutants(base_args: tuple) -> int:
    bad_host_tok = "Zeno" + "do"
    bad_path_tok = "/Us" + "ers/leak"
    bad_root_tok = "/ro" + "ot/k1_leak"
    bad_sp_tok = "sphere-packing" + " record"
    bad_wr_tok = "world" + " record"
    bad_k7_tok = "K_7 \\" + "le 131"

    def mut_json(fn):
        def _apply(a):
            m2 = copy.deepcopy(a[0])
            fn(m2)
            return (m2, *a[1:])
        return _apply

    def mut_idx(idx: int, fn):
        def _apply(a):
            lst = list(a)
            lst[idx] = fn(lst[idx])
            return tuple(lst)
        return _apply

    # Tuple layout: 0=metrics, 1=tex, 2=pdf_txt, 3=abs_plain, 4=readme, 5=cff,
    #               6=checksums_txt, 7=tab_bounds, 8=tab_solver, 9=tab_audit, 10=pdf_layout
    a6 = base_args[0]["theorem_a6_cos13"]
    a6_b = a6["new_upper_bound"]
    a6_lb = a6["lower_bound"]
    a6_sha = a6["archive"]["sha256"]
    a6_pobj = fmt_dec(a6["solver"]["pobj"], 7)
    zz_hwm = fmt_dec(a6["verification_shipped_zz"]["time_v"]["max_rss_gib"], 2)
    zz_wall = a6["verification_shipped_zz"]["time_v"]["wall_clock_str"]
    zz_sha8 = a6["verification_shipped_zz"]["verifier_sha256"][:8]
    epyc_rss = fmt_dec(base_args[0]["s1_sdp_benchmarks"]["instances"]["a6_cos13_14_20"]["epyc64_arb"]["observed_rss_gib"], 2)

    mutants = [
        ("M01_invert_a6_op_tex", mut_idx(1, lambda s: s.replace(rf"A(6, \arccos(1/3)) \le {a6_b}", rf"A(6, \arccos(1/3)) \ge {a6_b}"))),
        ("M02_false_equality_a6_tex", mut_idx(1, lambda s: s.replace(r"\end{theorem}", f"\\end{{theorem}}\n\\noindent $A(6, \\arccos(1/3)) = {a6_b}$.\n", 1))),
        ("M03_corrupt_thm1_bound", mut_idx(1, lambda s: s.replace(rf"{a6_lb} \le A(6, \arccos(1/3)) \le {a6_b}", rf"{a6_lb} \le A(6, \arccos(1/3)) \le {a6_b + 1}", 1))),
        ("M04_corrupt_cor2_bound", mut_idx(1, lambda s: s.replace(rf"{a6_lb} \le \Delta_7 \le {a6_b}", rf"{a6_lb} \le \Delta_7 \le {a6_b + 1}"))),
        ("M05_corrupt_tomar_deg_tex", mut_idx(1, lambda s: s.replace("(14, 16, 16)", "(14, 18, 18)"))),
        ("M06_corrupt_tab1_a6_bound", mut_idx(7, lambda s: s.replace(rf"\le {a6_b}", rf"\le {a6_b + 1}"))),
        ("M07_corrupt_tab1_a6_rat", mut_idx(7, lambda s: s.replace("3399/100", "3499/100"))),
        ("M08_corrupt_tab1_tomar_row", mut_idx(7, lambda s: s.replace("34.2444", "34.9999"))),
        ("M09_corrupt_tab3_h100_med", mut_idx(8, lambda s: s.replace("95.47", "12.34"))),
        ("M10_corrupt_tab3_epyc_oz", mut_idx(8, lambda s: s.replace("518.0", "99.9"))),
        ("M11_corrupt_tab3_epyc_rss", mut_idx(8, lambda s: s.replace(epyc_rss, "999.99"))),
        ("M12_corrupt_tab2_cold_zonals", mut_idx(9, lambda s: s.replace("490/490", "0/490"))),
        ("M13_corrupt_tab2_pd_count", mut_idx(9, lambda s: s.replace("138/138", "137/138", 1))),
        ("M14_corrupt_tab2_hwm", mut_idx(9, lambda s: s.replace(zz_hwm, "999.99"))),
        ("M15_corrupt_tab2_controls", mut_idx(9, lambda s: s.replace("8/8", "2/8"))),
        ("M16_corrupt_tab2_lcm", mut_idx(9, lambda s: s.replace("36{,}754", "99{,}999"))),
        ("M17_corrupt_readme_bound", mut_idx(4, lambda s: s.replace(f"**${a6_b}$**", f"**${a6_b + 1}$**"))),
        ("M18_corrupt_readme_pobj", mut_idx(4, lambda s: s.replace(a6_pobj, "34.1000000"))),
        ("M19_corrupt_sha256_tex", mut_idx(1, lambda s: s.replace(a6_sha, "0" * 64))),
        ("M20_corrupt_sha256_checksums", mut_idx(6, lambda s: s.replace(a6_sha, "f" * 64))),
        ("M21_corrupt_abs_plain_op", mut_idx(3, lambda s: s.replace(f"A(6, arccos(1/3)) <= {a6_b}", f"A(6, arccos(1/3)) >= {a6_b}"))),
        ("M22_overflow_abs_plain", mut_idx(3, lambda s: s + (" x" * 1000))),
        ("M23_inject_bad_host_readme", mut_idx(4, lambda s: s + f"\nArchived on {bad_host_tok}.")),
        ("M24_inject_user_path_tex", mut_idx(1, lambda s: s + f"\n% {bad_path_tok}")),
        ("M25_inject_root_path_tex", mut_idx(1, lambda s: s + f"\n% {bad_root_tok}")),
        ("M26_inject_sphere_packing_hype", mut_idx(1, lambda s: s + f"\n% new {bad_sp_tok}\n")),
        ("M27_inject_world_record_hype", mut_idx(4, lambda s: s + f"\n{bad_wr_tok}")),
        ("M28_inject_superseded_k7_claim", mut_idx(1, lambda s: s + f"\n% {bad_k7_tok}\n")),
        ("M29_corrupt_verify_flag", mut_json(lambda m: m["theorem_a6_cos13"]["verification_shipped_zz"].__setitem__("verified_ok", False))),
        ("M30_corrupt_zonal_auth_flag", mut_json(lambda m: m["theorem_a6_cos13"]["verification_shipped_zz"].__setitem__("zonal_manifest_authenticated", False))),
        ("M31_corrupt_adv_flag", mut_json(lambda m: m["adversarial_tamper_tests"]["shipped_zz_dup_flag"].__setitem__("rejected", False))),
        ("M32_corrupt_asym_count", mut_json(lambda m: m["theorem_a6_cos13"]["archive"].__setitem__("asymmetric_block_count", 1))),
        ("M33_drift_new_upper_bound", mut_json(lambda m: m["theorem_a6_cos13"].__setitem__("new_upper_bound", a6_b + 1))),
        ("M34_corrupt_cff_license", mut_idx(5, lambda s: s.replace("license: MIT", "license: GPL-3.0"))),
        ("M35_corrupt_thm1_angle_13_to_23", mut_idx(1, lambda s: s.replace(r"x \cdot y \le 1/3", r"x \cdot y \le 2/3", 1))),
        ("M36_corrupt_body_controls_tex", mut_idx(1, lambda s: s.replace("8/8", "0/8"))),
        ("M37_corrupt_abs_plain_rat", mut_idx(3, lambda s: s.replace("3399/100", "3499/100"))),
        ("M38_corrupt_solver_status_code", mut_json(lambda m: m["theorem_a6_cos13"]["solver"].__setitem__("status_code", 1))),
        ("M39_corrupt_solver_gap", mut_json(lambda m: m["theorem_a6_cos13"]["solver"].__setitem__("gap", 2837.0))),
        ("M40_corrupt_h100_projection", mut_json(lambda m: m["s1_sdp_benchmarks"]["instances"]["a6_cos13_14_20"]["h100_sxm_parity"].__setitem__("projected_full_110_120_hr", [92.92, 93.18]))),
        ("M41_inject_tomar_905_misattrib", mut_idx(1, lambda s: s + "\n% 90" + "5 GB\n")),
        ("M42_corrupt_zonal_sha_failed", mut_json(lambda m: m["theorem_a6_cos13"]["cold_zonal_phase_a"].__setitem__("sha256_failed", 1))),
        ("M43_thm_hyp_1_3_plus_1_6", mut_idx(1, lambda s: s.replace(r"$x \cdot y \le 1/3$", r"$x \cdot y \le 1/3 + 1/6$", 1))),
        ("M44_thm_dim_comment_smuggle", mut_idx(1, lambda s: s.replace(r"Any spherical code $C \subset S^5$ satisfying", "Any spherical code $C \\subset S^6$ % C \\subset S^5\nsatisfying", 1))),
        ("M45_thm_conclusion_minus_1", mut_idx(1, lambda s: s.replace(r"32 \le A(6, \arccos(1/3)) \le 33.", r"32 \le A(6, \arccos(1/3)) \le 33 - 1.", 1))),
        ("M46_inject_false_equality_32", mut_idx(1, lambda s: s.replace(r"\end{theorem}", "\\end{theorem}\n\\noindent In fact $A(6, \\arccos(1/3)) = 32$.\n", 1))),
        ("M47_body_controls_8_of_80", lambda a: (a[0], a[1].replace("$8/8$ runs", "$8/80$ runs"), a[2], a[3], a[4].replace("`8/8` Global-LCM", "`8/80` Global-LCM"), *a[5:])),
        ("M48_tex_h100_proj_92", mut_idx(1, lambda s: s.replace(r"projecting $2.92$--$3.18\,\text{h}$", r"projecting $92.92$--$93.18\,\text{h}$"))),
        ("M49_forbidden_doi_prefix_readme", mut_idx(4, lambda s: s + "\nhttps://doi.org/" + "10." + "5281/9999999\n")),
        ("M50_home_path_comment_tex", mut_idx(1, lambda s: s + "\n% " + "/ho" + "me/leak ; " + "~" + "/k1_run\n")),
        ("M51_verify_wall_prose_0_07_47", mut_idx(1, lambda s: s.replace(zz_wall, "0:07:47"))),
        ("M52_inject_dropped_3_19_tex", mut_idx(1, lambda s: s.replace(r"\end{document}", "Speedup $3.19\\times$.\n\\end{document}"))),
        ("M53_inject_c7_notation_tex", mut_idx(1, lambda s: s.replace(r"\Delta_7", "c_7", 1))),
        ("M54_wrong_github_owner_tex", mut_idx(1, lambda s: s.replace("krisselberg/spherical-code-a6-cert", "ksel" + "berg/spherical-code-a6-cert"))),
        ("M55_corrupt_msc_code_tex", mut_idx(1, lambda s: s.replace("52C17", "99Z99"))),
        ("M56_inject_zero_gcd_tex", mut_idx(1, lambda s: s.replace("global-LCM", "zero-GCD global-LCM", 1))),
        ("M57_inject_vmhwm_in_abstract", mut_idx(1, lambda s: s.replace(r"\end{abstract}", f" Peak VmHWM {zz_hwm} GiB.\n\\end{{abstract}}"))),
        ("M58_inject_td159_tex", mut_idx(1, lambda s: s + "\n% " + "TD" + "159\n")),
        ("M59_inject_hardened_k1_pdf", mut_idx(2, lambda s: s + "\n" + "Hardened " + "K1")),
        ("M60_inject_phase_a_tab2", mut_idx(9, lambda s: s + "\n% " + "Phase" + " A\n")),
        ("M61_inject_k1_dir_tex", mut_idx(1, lambda s: s + "\n% " + "k1_" + "cold_replay\n")),
        ("M62_inject_s1_json_pdf", mut_idx(2, lambda s: s + "\n" + "s1_" + "sdp_benchmarks")),
        ("M63_inject_exploit_tex", mut_idx(1, lambda s: s + "\n% " + "expl" + "oit\n")),
        ("M64_inject_tamper_pdf", mut_idx(2, lambda s: s + "\n" + "tamp" + "er")),
        ("M65_inject_lampson_tex", mut_idx(1, lambda s: s + "\n% " + "Lamp" + "son\n")),
        ("M66_inject_w00_notation_tex", mut_idx(1, lambda s: s.replace("M_{[0,0]}", "W_{[0,0]}", 1))),
        ("M67_corrupt_lp_deg_json", mut_json(lambda m: m["delsarte_lp_baseline_a6"].__setitem__("polynomial_degree", 20))),
        ("M68_corrupt_tab1_lp_num_col", mut_idx(7, lambda s: s.replace(r"\approx 37.6595", "37.659882"))),
        ("M69_corrupt_shipped_inputs_flag", mut_json(lambda m: m["theorem_a6_cos13"]["verification_shipped_zz"].__setitem__("inputs_exact_sha256_match", False))),
        ("M70_corrupt_hygiene_scan_hits", mut_json(lambda m: m["theorem_a6_cos13"]["verification_shipped_zz"].__setitem__("hygiene_scan_personal_path_hits", 1))),
        ("M71_corrupt_tab2_verifier_sha", mut_idx(9, lambda s: s.replace(zz_sha8, "deadbeef"))),
        ("M72_stale_old_hwm_in_main_body", mut_idx(1, lambda s: s.replace(zz_hwm, "230.96", 1))),
        ("M73_inject_adversarial_tex", mut_idx(1, lambda s: s + "\n% " + "adver" + "sarial\n")),
        ("M74_invert_thm1_at_most_to_at_least", mut_idx(1, lambda s: s.replace("has cardinality at most $3399/100$", "has cardinality at least $3399/100$"))),
        ("M75_corrupt_readme_expect_n_6_to_9", mut_idx(4, lambda s: s.replace("--expect-n=6", "--expect-n=9", 1))),
        ("M76_corrupt_readme_step6_expect_n", mut_idx(4, lambda s: s.replace("--expect-n=6", "--expect-n=9"))),
        ("M77_corrupt_tab1_le33_to_le330", mut_idx(7, lambda s: s.replace(r"\le 33", r"\le 330"))),
        ("M78_invert_tab1_ge32_to_le32", mut_idx(7, lambda s: s.replace(r"\ge 32", r"\le 32"))),
        ("M79_invert_tab3_gt_9326_to_lt", mut_idx(8, lambda s: s.replace(">9326.52", "<9326.52"))),
        ("M80_invert_tab2_pivot_ge_to_le", mut_idx(9, lambda s: s.replace(r"\ge 10^{-16}", r"\le 10^{-16}"))),
        ("M81_corrupt_tab2_c4_time_to_0", mut_idx(9, lambda s: s.replace("3{,}244.2", "0.0"))),
        ("M82_corrupt_tab2_c1_time_to_0", mut_idx(9, lambda s: s.replace("1.1", "0.0", 1))),
        ("M83_corrupt_tab2_prefactor_literal", mut_idx(9, lambda s: s.replace("$25$ literal", "$143$ literal"))),
        ("M84_corrupt_tab2_exp_packing", mut_idx(9, lambda s: s.replace(r"product/zonal exp.\ $\le 20$ by degree", r"product/zonal exp.\ $\le 10$ by degree"))),
        ("M85_corrupt_cor2_fix_x_S6", mut_idx(1, lambda s: s.replace(r"Fix $x \in X$", r"Fix $x \in S^6$"))),
        ("M86_corrupt_abs_old_quantifier", mut_idx(1, lambda s: s.replace("The maximum local kissing degree attainable over all seven-dimensional kissing configurations therefore satisfies", "Equivalently, in any seven-dimensional kissing configuration, the maximum local kissing degree satisfies"))),
        ("M87_corrupt_abs_plain_old_quantifier", mut_idx(3, lambda s: s.replace("The maximum local kissing degree attainable over all seven-dimensional kissing configurations therefore satisfies", "Equivalently, in any seven-dimensional kissing configuration, the maximum local kissing degree satisfies"))),
        ("M88_corrupt_prefactor_json_count", mut_json(lambda m: m["theorem_a6_cos13"]["archive"].__setitem__("prefactor_literal_count", 143))),
        ("M89_corrupt_appendix_expect_n", mut_idx(1, lambda s: s.replace("--expect-n=6", "--expect-n=9"))),
        ("M95_corrupt_big_sos4_rejected", mut_json(lambda m: m["theorem_a6_cos13"]["shipped_big_sos4_control"].__setitem__("rejected", False))),
        ("M96_corrupt_big_sos4_contemp_count", mut_json(lambda m: m["theorem_a6_cos13"]["shipped_big_sos4_control"].__setitem__("contemporaneous_input_hashes_matched", 5))),
        ("M97_corrupt_big_sos4_exit_code", mut_json(lambda m: m["theorem_a6_cos13"]["shipped_big_sos4_control"]["time_v"].__setitem__("exit_status", 0))),
        ("M98_corrupt_tab2_big_sos4_hwm", mut_idx(9, lambda s: s.replace("245.39", "999.99"))),
        ("M99_corrupt_big_sos4_wall_tex", mut_idx(1, lambda s: s.replace("1:16:27", "0:01:27"))),
        ("M100_corrupt_big_sos4_adv_rejected", mut_json(lambda m: m["adversarial_tamper_tests"]["shipped_zz_big_sos4_c4"].__setitem__("rejected", False))),
        # Round-3 semantic & PDF-layout regression mutants (M101..M113)
        ("M101_invert_tex_abs_inner_prod_at_least", mut_idx(1, lambda s: s.replace("with pairwise inner products at most $1/3$ has at most $33$ elements", "with pairwise inner products at least $1/3$ has at most $33$ elements"))),
        ("M102_invert_plain_abs_inner_prod_at_least", mut_idx(3, lambda s: s.replace("with pairwise inner products at most 1/3", "with pairwise inner products at least 1/3"))),
        ("M103_corrupt_thm1_for_some_distinct", mut_idx(1, lambda s: s.replace(r"for all distinct $x, y \in C$ has cardinality", r"for some distinct $x, y \in C$ has cardinality"))),
        ("M104_corrupt_cor2_minimum_local_degree", mut_idx(1, lambda s: s.replace("maximum local kissing degree over all seven-dimensional kissing configurations", "minimum local kissing degree over all seven-dimensional kissing configurations"))),
        ("M105_corrupt_tab1_lp_deg_7_to_8", mut_idx(7, lambda s: s.replace(r"deg.\ $7$", r"deg.\ $8$"))),
        ("M106_corrupt_tab2_prefactor_nonpositive", mut_idx(9, lambda s: s.replace(r"\mathbb{Q}_{\ge 0}", r"\mathbb{Q}_{\le 0}"))),
        ("M107_corrupt_tab2_dixon_cols_11732", mut_idx(9, lambda s: s.replace("11{,}731", "11{,}732"))),
        ("M108_corrupt_tab2_zonal_sec_92806", mut_idx(9, lambda s: s.replace("52{,}806.78", "92{,}806.78"))),
        ("M109_corrupt_intro_lp_coeff_5412080", mut_idx(1, lambda s: s.replace("5{,}412{,}081", "5{,}412{,}080"))),
        ("M110_corrupt_pdf_layout_split_costheta", mut_idx(10, lambda s: s.replace("--expect-costheta=1//3", "--expect-costheta=1/\n/3"))),
        ("M111_corrupt_pdf_layout_endash_flag", mut_idx(10, lambda s: s.replace("--selftest-only", "\u2013selftest-only"))),
        ("M112_corrupt_pdf_layout_dup_flag_endash", mut_idx(10, lambda s: s.replace("--expect-n=7 --expect-n=6", "\u2013expect-n=7 \u2013expect-n=6"))),
        ("M113_inject_non_tomar_doi_pdf", mut_idx(2, lambda s: s + "\n10." + "5281/" + ("zeno" + "do") + ".99999999\n")),
    ]
    caught = 0
    for name, fn in mutants:
        mutated = fn(base_args)
        if mutated == base_args:
            raise RuntimeError(f"MUTANT NO-OP: {name} did not change any input surface!")
        try:
            verify_surfaces(*mutated)
        except ValueError:
            caught += 1
        else:
            raise RuntimeError(f"MUTANT ESCAPED: {name} was NOT rejected!")

    # Receipt-parser fail-closed mutants (M90..M94) directly exercising build_verified_metrics.parse_verify_log
    shipped_log_path = REPO_ROOT / "data" / "shipped_zz_replay" / "verify_a6_zz_shipped_replay.log"
    orig_log = shipped_log_path.read_text()
    receipt_mutants = [
        ("M90_receipt_appended_false", orig_log + "FINAL_STREAMING_VERIFY_OK=false\n"),
        ("M91_receipt_conclusion_bound_mismatch", orig_log.replace("at most 3399//100 points", "at most 3499//100 points")),
        ("M92_receipt_cosine_mismatch", orig_log.replace("costheta=1//3", "costheta=1//4")),
        ("M93_receipt_dim_mismatch", orig_log.replace("in dimension 6", "in dimension 7")),
        ("M94_receipt_trailing_line", orig_log + "UNEXPECTED_TRAILING_LINE\n"),
    ]
    for name, mutated_txt in receipt_mutants:
        if mutated_txt == orig_log:
            raise RuntimeError(f"Receipt mutant {name} produced no change!")
        with patch.object(Path, "read_text", return_value=mutated_txt):
            try:
                res = bvm.parse_verify_log(shipped_log_path, True)
            except (RuntimeError, ValueError):
                caught += 1
            else:
                raise RuntimeError(f"RECEIPT MUTANT ESCAPED: {name} returned verified_ok={res.get('verified_ok')}!")

    # Negative-control log tampering mutants (M114..M117) directly exercising BOTH bvm and aci validators
    pd_log = (REPO_ROOT / "data" / "shipped_zz_replay" / "adv_a6_pd.log").read_text()
    res_log = (REPO_ROOT / "data" / "shipped_zz_replay" / "adv_a6_res.log").read_text()
    bs4_log = (REPO_ROOT / "data" / "shipped_big_sos4_control" / "adv_a6_big_sos4.log").read_text()
    meta_log = (REPO_ROOT / "data" / "shipped_zz_replay" / "adv_a6_meta_mismatch.log").read_text()
    fake_pos = "Verified that any spherical code with pairwise cosine at most 1//3 in dimension 7 contains at most 3499//100 points.\n"
    ctrl_log_mutants = [
        ("M114_ctrl_pd_append_true", pd_log + "FINAL_STREAMING_VERIFY_OK=true\n", True),
        ("M115_ctrl_res_append_true", res_log + "FINAL_STREAMING_VERIFY_OK=true\n", True),
        ("M116_ctrl_big_sos4_positive_conclusion", bs4_log.replace("FINAL_STREAMING_VERIFY_OK=", fake_pos + "FINAL_STREAMING_VERIFY_OK="), True),
        ("M117_ctrl_early_exit_append_true", meta_log + "FINAL_STREAMING_VERIFY_OK=true\n", False),
    ]
    for name, mutated_txt, expect_tf in ctrl_log_mutants:
        for mod_name, fn_val in [("bvm", bvm.validate_negative_control_log), ("aci", aci.validate_negative_control_log)]:
            try:
                fn_val(mutated_txt, name, expect_terminal_false=expect_tf)
            except (RuntimeError, ValueError):
                pass
            else:
                raise RuntimeError(f"CONTROL-LOG MUTANT ESCAPED ({mod_name}): {name} was NOT rejected!")
        caught += 1

    # Real preflight regression mutants (M118..M120) directly executing verifier/generate_cold_zonals.py
    gcz_script = str(REPO_ROOT / "verifier" / "generate_cold_zonals.py")
    preflight_mutants = [
        ("M118_cold_zonal_preflight_cache_root_symlink", "cache", "Refusing symlinked zonal cache path"),
        ("M119_cold_zonal_preflight_zonalstore_symlink", "cache/zonalstore", "Refusing symlinked zonal cache path"),
        ("M120_cold_zonal_preflight_pol2_integrand", "cache/zonalstore/pol-2-a.txt", "Refusing pre-existing parent integrand"),
    ]
    for name, rel_target, expected_err in preflight_mutants:
        with tempfile.TemporaryDirectory(prefix="a6_gcz_preflight_") as td:
            root = Path(td)
            scratch = root / "scratch"
            scratch.mkdir()
            target = root / rel_target
            target.parent.mkdir(parents=True, exist_ok=True)
            target.symlink_to(scratch)
            proc = subprocess.run(
                [sys.executable, gcz_script, "--workers", "1"],
                cwd=root,
                env={"PATH": "/nonexistent"},
                capture_output=True,
                text=True,
            )
            if proc.returncode == 0 or expected_err not in proc.stderr or (scratch / "zonalstore" / "6").exists() or (scratch / "6").exists():
                raise RuntimeError(
                    f"PREFLIGHT MUTANT ESCAPED: {name} rc={proc.returncode} "
                    f"created_dir={(scratch / 'zonalstore' / '6').exists() or (scratch / '6').exists()} "
                    f"stderr={proc.stderr[-300:]!r}"
                )
            caught += 1

    return caught


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-mutants", action="store_true")
    args = ap.parse_args()

    metrics = json.loads((REPO_ROOT / "data" / "verified_metrics.json").read_text())
    tex = (REPO_ROOT / "paper" / "manuscript.tex").read_text()
    pdf_txt = subprocess.check_output(["pdftotext", str(REPO_ROOT / "paper" / "manuscript.pdf"), "-"]).decode()
    pdf_layout = subprocess.check_output(["pdftotext", "-layout", str(REPO_ROOT / "paper" / "manuscript.pdf"), "-"]).decode()
    abs_plain = (REPO_ROOT / "paper" / "abstract_plain.txt").read_text()
    readme = (REPO_ROOT / "README.md").read_text()
    cff = (REPO_ROOT / "CITATION.cff").read_text()
    checksums_txt = (REPO_ROOT / "CERTIFICATE_CHECKSUMS.sha256").read_text()
    tab_bounds = (REPO_ROOT / "paper" / "tables" / "tab_bounds_summary.tex").read_text()
    tab_solver = (REPO_ROOT / "paper" / "tables" / "tab_solver_and_bench.tex").read_text()
    tab_audit = (REPO_ROOT / "paper" / "tables" / "tab_cert_audit.tex").read_text()

    base = (metrics, tex, pdf_txt, abs_plain, readme, cff, checksums_txt, tab_bounds, tab_solver, tab_audit, pdf_layout)
    verify_surfaces(*base)
    print("PAPER_NUMBERS_VERIFY: PASS (all structural table-cell + theorem hypothesis + LP coeff vector + PDF CLI layout + §2 kernel spec + solver/zonal/control + hygiene checks clean!)")
    if args.run_mutants:
        n = run_mutants(base)
        print(f"SEMANTIC_MUTANTS: {n}/{n} CAUGHT (100% fail-closed!)")


if __name__ == "__main__":
    main()

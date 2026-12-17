#!/usr/bin/env python3
"""Independently audit structural, algebraic, symmetry, canonical 355-file inventory,
weighted SOS degree ceiling, 10^-24 grid membership, primary uninterrupted
shipped-verifier replay receipts (data/shipped_zz_replay/), and archived two-part
cold zonal-generation provenance (data/k1_cold_replay/) directly on the
SHA-256-locked release certificate archive (proof_a6_cos13_33.tgz), writing
data/certificate_archive_audit.json.

Fail-closed by default: missing local release archive raises FileNotFoundError
unless --verify-existing-json is explicitly passed. Zero Python assert statements
(immune to python3 -O / -OO).
"""

from __future__ import annotations

import argparse
from fractions import Fraction
from functools import lru_cache
import hashlib
from itertools import combinations, permutations
import json
import math
import os
import re
import sys
import tarfile
from pathlib import Path

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(250000)


@lru_cache(maxsize=None)
def _pow10(k: int) -> int:
    return 10 ** k


def fast_int(s: str) -> int:
    """Divide-and-conquer decimal string-to-int."""
    n = len(s)
    if n <= 2048:
        return int(s)
    m = n >> 1
    return fast_int(s[:m]) * _pow10(n - m) + fast_int(s[m:])


REPO_ROOT = Path(__file__).resolve().parent.parent
ASSETS_DIR = REPO_ROOT / "release_assets"
OUT_PATH = REPO_ROOT / "data" / "certificate_archive_audit.json"
SHIPPED_DIR = REPO_ROOT / "data" / "shipped_zz_replay"
BIG_SOS4_DIR = REPO_ROOT / "data" / "shipped_big_sos4_control"
K1_DIR = REPO_ROOT / "data" / "k1_cold_replay"
PINNED_ZONAL_MANIFEST = REPO_ROOT / "data" / "zonal_n6_expected_sha256.txt"
VERIFIER_DIR = REPO_ROOT / "verifier"
GITHUB_ASSET_LIMIT_BYTES = 2 * (1024 ** 3)  # 2 GiB
TEN_24 = 10 ** 24

SHIPPED_LEAK_PATTERNS = (
    ("user_home_path", "/Us" + "ers/"),
    ("home_abs_path", "/ho" + "me/"),
    ("root_abs_path", "/ro" + "ot/"),
    ("workspace_path", "/work" + "space/"),
    ("tmp_abs_path", "/tm" + "p/"),
    ("tilde_home_path", "~" + "/"),
    ("forbidden_host", "zeno" + "do"),
)


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def parse_checksums(path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    for ln in path.read_text().splitlines():
        s = ln.strip()
        if not s:
            continue
        m = re.match(r"^([0-9a-fA-F]{64})\s+(.+)$", s)
        require(m is not None, f"Malformed checksum line in {path}: {ln!r}")
        d = m.group(1).lower()
        fn = m.group(2).strip()
        require(fn not in out, f"Duplicate filename in {path}: {fn}")
        out[fn] = d
    return out


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def expected_n6_zonal_filenames() -> set[str]:
    expected: set[str] = set()
    for a in range(15):
        for b in range(min(a, 14 - a) + 1):
            if a == b and a % 2 != 0:
                continue
            w = [k for k in range(a - b + 1) if (b + k) % 2 == 0]
            for i in range(len(w)):
                for j in range(i + 1):
                    expected.add(f"pol-6-2-[{a}, {b}]-{w[i]}-{w[j]}.txt")
    return expected


def expected_canonical_sos_keys() -> dict[int, set[str]]:
    return {
        1: {"sos1"},
        2: {f"sos2_{i}" for i in range(1, 3)},
        3: {f"sos3_{i}_{j}" for i in range(1, 6) for j in range(1, 4)},
        4: {f"sos4_{i}_{j}" for i in range(1, 13) for j in range(1, 6)},
    }


def expected_canonical_irrep_keys(d1: int = 14) -> set[str]:
    return {
        f"{a}_{b}"
        for a in range(d1 + 1)
        for b in range(min(a, d1 - a) + 1)
        if a != b or a % 2 == 0
    }


def _poly_add(p: dict[tuple[int, ...], Fraction], q: dict[tuple[int, ...], Fraction]) -> dict[tuple[int, ...], Fraction]:
    out = dict(p)
    for k, v in q.items():
        nv = out.get(k, Fraction(0)) + v
        if nv:
            out[k] = nv
        elif k in out:
            del out[k]
    return out


def _poly_mul(p: dict[tuple[int, ...], Fraction], q: dict[tuple[int, ...], Fraction]) -> dict[tuple[int, ...], Fraction]:
    out: dict[tuple[int, ...], Fraction] = {}
    for k1, v1 in p.items():
        for k2, v2 in q.items():
            kk = tuple(a + b for a, b in zip(k1, k2))
            nv = out.get(kk, Fraction(0)) + v1 * v2
            if nv:
                out[kk] = nv
            elif kk in out:
                del out[kk]
    return out


def _poly_scale(p: dict[tuple[int, ...], Fraction], c: Fraction) -> dict[tuple[int, ...], Fraction]:
    if c == 0:
        return {}
    return {k: v * c for k, v in p.items()}


def _perm_sign(perm: tuple[int, ...]) -> int:
    inv = 0
    n = len(perm)
    for i in range(n):
        for j in range(i + 1, n):
            if perm[i] > perm[j]:
                inv += 1
    return -1 if (inv % 2) else 1


def _gram_det_poly(mat: list[list[dict[tuple[int, ...], Fraction]]], nvars: int) -> dict[tuple[int, ...], Fraction]:
    m = len(mat)
    zero_key = (0,) * nvars
    acc: dict[tuple[int, ...], Fraction] = {}
    for perm in permutations(range(m)):
        term: dict[tuple[int, ...], Fraction] = {zero_key: Fraction(_perm_sign(perm))}
        for r, c in enumerate(perm):
            term = _poly_mul(term, mat[r][c])
            if not term:
                break
        if term:
            acc = _poly_add(acc, term)
    return acc


def _elem_sym_polys(polys: list[dict[tuple[int, ...], Fraction]], nvars: int) -> list[dict[tuple[int, ...], Fraction]]:
    zero_key = (0,) * nvars
    out: list[dict[tuple[int, ...], Fraction]] = []
    for r in range(1, len(polys) + 1):
        acc: dict[tuple[int, ...], Fraction] = {}
        for comb in combinations(polys, r):
            prod: dict[tuple[int, ...], Fraction] = {zero_key: Fraction(1)}
            for p in comb:
                prod = _poly_mul(prod, p)
            acc = _poly_add(acc, prod)
        out.append(acc)
    return out


@lru_cache(maxsize=None)
def expected_prefactor_families(cos_rat: Fraction = Fraction(1, 3)) -> dict[int, list[dict[tuple[int, ...], Fraction]]]:
    """Build the exact S_k-invariant prefactor families W_k over Q for k=1..4."""
    families: dict[int, list[dict[tuple[int, ...], Fraction]]] = {}
    for k in (1, 2, 3, 4):
        edges = list(combinations(range(k), 2))
        nvars = max(len(edges), 1)
        zero_key = (0,) * nvars
        one_p: dict[tuple[int, ...], Fraction] = {zero_key: Fraction(1)}
        W: list[dict[tuple[int, ...], Fraction]] = [one_p]
        if k >= 2:
            # Build k x k Gram matrix entries
            G: list[list[dict[tuple[int, ...], Fraction]]] = [[one_p if i == j else {} for j in range(k)] for i in range(k)]
            var_polys: list[dict[tuple[int, ...], Fraction]] = []
            for idx, (a, b) in enumerate(edges):
                ek = tuple(1 if t == idx else 0 for t in range(nvars))
                vp = {ek: Fraction(1)}
                var_polys.append(vp)
                G[a][b] = vp
                G[b][a] = vp
            if k >= 3:
                W.append(_gram_det_poly(G, nvars))
            # Pair interval weights w_{ij}(x) = (1 + x_{ij}) * (cos_rat - x_{ij})
            pair_weights = []
            for vp in var_polys:
                p1 = _poly_add(one_p, vp)
                p2 = _poly_add({zero_key: cos_rat}, _poly_scale(vp, Fraction(-1)))
                pair_weights.append(_poly_mul(p1, p2))
            W.extend(_elem_sym_polys(pair_weights, nvars))
            if k == 4:
                minors3 = []
                for sub in combinations(range(4), 3):
                    subG = [[G[r][c] for c in sub] for r in sub]
                    minors3.append(_gram_det_poly(subG, nvars))
                W.extend(_elem_sym_polys(minors3, nvars))
        families[k] = W
    return families


def parse_poly_block_exact(blk: list[str]) -> dict[tuple[int, ...], Fraction]:
    out: dict[tuple[int, ...], Fraction] = {}
    for ln in blk:
        toks = ln.split()
        c_tok = toks[0]
        if "//" in c_tok:
            p_s, q_s = c_tok.split("//", 1)
            c = Fraction(int(p_s), int(q_s))
        else:
            c = Fraction(int(c_tok), 1)
        exps = tuple(int(x) for x in toks[1:])
        nv = out.get(exps, Fraction(0)) + c
        if nv:
            out[exps] = nv
        elif exps in out:
            del out[exps]
    return out


def match_prefactor_in_Wk(poly: dict[tuple[int, ...], Fraction], Wk: list[dict[tuple[int, ...], Fraction]]) -> tuple[int, Fraction]:
    """Verify poly == c * w for a unique w in Wk and strictly positive rational c > 0."""
    require(bool(poly), "Zero prefactor polynomial encountered")
    poly_keys = set(poly.keys())
    matches = [idx for idx, w in enumerate(Wk) if set(w.keys()) == poly_keys]
    require(len(matches) == 1, f"Prefactor support matched {len(matches)} elements of W_k")
    idx = matches[0]
    w = Wk[idx]
    first_k = next(iter(poly))
    c = poly[first_k] / w[first_k]
    require(c > 0, f"Non-positive prefactor scalar {c}")
    for mon, coeff in poly.items():
        require(coeff == c * w[mon], f"Prefactor mismatch on monomial {mon}: {coeff} != {c} * {w[mon]}")
    return idx, c


def parse_zonal_manifest_normalized(path: Path) -> dict[str, str]:
    raw_map = parse_checksums(path)
    out: dict[str, str] = {}
    for raw_fn, digest in raw_map.items():
        fn = raw_fn[2:] if raw_fn.startswith("./") else raw_fn
        require("/" not in fn and "\\" not in fn and ".." not in fn, f"Invalid path in zonal manifest {path}: {raw_fn}")
        require(fn not in out, f"Duplicate normalized zonal key in {path}: {fn}")
        out[fn] = digest
    return out


def strip_julia_comments(src: str) -> str:
    """Strip line comments (#...) from Julia source (outside quoted strings) for structural checks."""
    out: list[str] = []
    for ln in src.splitlines():
        in_str = False
        esc = False
        cut = len(ln)
        for i, ch in enumerate(ln):
            if esc:
                esc = False
                continue
            if ch == "\\" and in_str:
                esc = True
                continue
            if ch == '"':
                in_str = not in_str
            elif ch == "#" and not in_str:
                cut = i
                break
        out.append(ln[:cut])
    return "\n".join(out)


def verify_shipped_verifier_security(path: Path, pinned_manifest_sha: str) -> None:
    """Enforce mandatory fail-closed security gates directly on shipped Julia verifiers."""
    require(path.is_file(), f"Missing shipped verifier: {path}")
    code = strip_julia_comments(path.read_text())
    checks = [
        ("pinned manifest constant", f'const PINNED_N6_ZONAL_MANIFEST_SHA256 = "{pinned_manifest_sha}"'),
        ("pinned manifest enforcement", "manifest_sha == PINNED_N6_ZONAL_MANIFEST_SHA256"),
        ("release-mode pinned digest wiring", "require_pinned_digest=!generic_mode"),
        ("release-mode mandatory zonal_sha256", "zonal_sha256 !== nothing"),
        ("cold-mode cache/ refusal", 'check_cold_zonal_clean("cache")'),
        ("cold-mode ispath/islink cache check", "ispath(cache_root) || islink(cache_root)"),
        ("pre-existing pol-2-* integrand guard", 'startswith(fn, "pol-2-") && endswith(fn, ".txt")'),
        ("exact symmetry check", "is_exact_symmetric(m)"),
        ("unmodified Arb Cholesky PD check", "L.checkpd_cholesky(m)"),
        ("exact identity transform check", "is_exact_identity(transformations[k])"),
        ("trivial zonal kernel == 1 guard", '(triv_val == rings[1](1)) || error("Trivial zonal kernel check failed:'),
        ("distinct generic-mode success banner", 'println("FINAL_STREAMING_VERIFY_GENERIC_OK=$ok")'),
        ("release-mode success banner", 'println("FINAL_STREAMING_VERIFY_OK=$ok")'),
    ]
    for label, needle in checks:
        require(needle in code, f"Shipped verifier {path.name} missing required security gate ({label})")
    require(
        code.count("verify_zonal_dir_exact(n, expected_zonals, zonal_manifest)") >= 2,
        f"Shipped verifier {path.name} missing pre/post TOCTOU verify_zonal_dir_exact calls",
    )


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


def verify_shipped_replay_checksums() -> None:
    """Verify the primary uninterrupted shipped-verifier replay bundle (data/shipped_zz_replay/):
    18/18 OUT_SHA256SUMS.txt, 5/5 exact byte-for-byte shipped verifier/manifest SHA-256 match,
    490/490 zonal auth, 138/138 PD + byte-identical a6_pivots_lo.json, 7/7 fail-closed negative
    controls, uninterrupted timing/VmHWM receipts, and 0 path leaks.
    """
    sums_path = SHIPPED_DIR / "OUT_SHA256SUMS.txt"
    require(sums_path.is_file(), f"Missing {sums_path}")
    ship_sums = parse_checksums(sums_path)
    require(len(ship_sums) == 18, f"Expected 18 shipped replay output files in OUT_SHA256SUMS.txt, got {len(ship_sums)}")
    actual_dir_files = {p.name for p in SHIPPED_DIR.iterdir() if p.is_file() and p.name != "OUT_SHA256SUMS.txt"}
    require(
        actual_dir_files == set(ship_sums.keys()),
        f"Unlisted or missing files in {SHIPPED_DIR}: extra={actual_dir_files - set(ship_sums.keys())}, "
        f"missing={set(ship_sums.keys()) - actual_dir_files}",
    )
    for fn, exp_sha in ship_sums.items():
        p = SHIPPED_DIR / fn
        require(p.is_file(), f"Missing shipped replay file: {p}")
        act = sha256_file(p)
        require(act == exp_sha, f"Shipped replay SHA-256 mismatch on {fn}: {act} != {exp_sha}")

    # Enforce 0 path leaks across every file in data/shipped_zz_replay/
    for p in sorted(SHIPPED_DIR.iterdir()):
        if not p.is_file():
            continue
        txt = p.read_text(errors="replace")
        low = txt.lower()
        for tag, pat in SHIPPED_LEAK_PATTERNS:
            require(pat.lower() not in low, f"Path/host leak ({tag}) detected in data/shipped_zz_replay/{p.name}")

    # Enforce 5/5 EXACT byte-for-byte SHA-256 match against shipped verifier/ + pinned zonal manifest
    v_inputs = parse_checksums(SHIPPED_DIR / "verifier_input_sha256.txt")
    expected_rel_inputs = {
        "verifier/Project.toml",
        "verifier/Manifest.toml",
        "verifier/verify_streaming_zz.jl",
        "verifier/verify_streaming.jl",
        "data/zonal_n6_expected_sha256.txt",
    }
    require(
        set(v_inputs.keys()) == expected_rel_inputs,
        f"shipped_zz_replay/verifier_input_sha256.txt key mismatch: got {sorted(v_inputs.keys())}",
    )
    for rel_path in sorted(expected_rel_inputs):
        local_p = REPO_ROOT / rel_path
        require(local_p.is_file(), f"Missing shipped verifier input: {local_p}")
        act = sha256_file(local_p)
        require(
            act == v_inputs[rel_path],
            f"Shipped {rel_path} SHA-256 differs from shipped_zz_replay receipt: {act} != {v_inputs[rel_path]}",
        )

    # Verify 490/490 exact zonal SHA-256 check transcript
    expected_z = expected_n6_zonal_filenames()
    chk_log = SHIPPED_DIR / "zonal_sha256_check.log"
    chk_lines = [ln.strip() for ln in chk_log.read_text().splitlines() if ln.strip()]
    ok_names: set[str] = set()
    for ln in chk_lines:
        require(ln.endswith(": OK"), f"Non-OK line in {chk_log}: {ln}")
        ok_names.add(ln[:-4].strip())
    require(
        len(chk_lines) == 490 and ok_names == expected_z,
        f"Expected 490/490 exact zonal keys in {chk_log}, got {len(ok_names)}/{len(chk_lines)}",
    )

    # Verify uninterrupted shipped replay log and /usr/bin/time -v receipt
    rep_txt = (SHIPPED_DIR / "verify_a6_zz_shipped_replay.log").read_text()
    require("SELFTEST eval_sos_block_zz BIT-EXACT" in rep_txt and "PASSED!" in rep_txt, "Missing selftest pass in shipped replay log")
    require("Authenticated 490/490 pre-generated zonal polynomial files against SHA-256 manifest" in rep_txt, "Missing 490/490 zonal auth in shipped replay log")
    require("ALL 138 PASSED" in rep_txt, "Missing ALL 138 PASSED in shipped replay log")
    require("TOTAL STREAMING ZZ EXACT VERIFY TIME: 4024.4s [Final RSS=146.99 GiB | Peak VmHWM=248.87 GiB]" in rep_txt, "Unexpected total/VmHWM in shipped replay log")
    meta_matches = re.findall(
        r"Metadata:\s*n=(\d+)\s+Npoints=(\d+//\d+)\s+costheta=(\d+//\d+)\s+d1=(\d+)\s+d2=(\d+)\s+d3=(\d+)",
        rep_txt,
    )
    require(len(meta_matches) == 1, f"Expected single Metadata line in shipped replay log, got {len(meta_matches)}")
    require(
        meta_matches[0] == ("6", "3399//100", "1//3", "14", "20", "20"),
        f"Unexpected Metadata tuple in shipped replay log: {meta_matches[0]}",
    )
    ver_matches = re.findall(
        r"Verified that any spherical code with pairwise cosine at most (\d+//\d+) in dimension (\d+) contains at most (\d+//\d+) points\.",
        rep_txt,
    )
    require(len(ver_matches) == 1, f"Expected single Verified conclusion line in shipped replay log, got {len(ver_matches)}")
    require(
        ver_matches[0] == ("1//3", "6", "3399//100"),
        f"Shipped replay conclusion contradicts metadata: {ver_matches[0]}",
    )
    ok_matches = re.findall(r"FINAL_STREAMING_VERIFY_OK=(true|false)", rep_txt)
    non_empty_lines = [ln.strip() for ln in rep_txt.splitlines() if ln.strip()]
    require(
        ok_matches == ["true"]
        and bool(non_empty_lines)
        and non_empty_lines[-1] == "FINAL_STREAMING_VERIFY_OK=true"
        and "FINAL_STREAMING_VERIFY_GENERIC_OK" not in rep_txt,
        "Shipped replay log must end with a single terminal FINAL_STREAMING_VERIFY_OK=true line",
    )

    tv_txt = (SHIPPED_DIR / "verify_a6_zz_time_v.txt").read_text()
    require("Elapsed (wall clock) time (h:mm:ss or m:ss): 1:07:47" in tv_txt, "Unexpected wall clock in shipped time -v receipt")
    require("Maximum resident set size (kbytes): 260956036" in tv_txt, "Unexpected Max RSS in shipped time -v receipt")
    require("Swaps: 0" in tv_txt and "Exit status: 0" in tv_txt, "Unexpected swap/exit in shipped time -v receipt")

    # Verify exact byte-equality of a6_pivots_lo.json against archived cold replay + schema invariants
    ship_piv = SHIPPED_DIR / "a6_pivots_lo.json"
    k1_piv = K1_DIR / "a6_pivots_lo.json"
    require(sha256_file(ship_piv) == sha256_file(k1_piv), "a6_pivots_lo.json differs between shipped_zz_replay and k1_cold_replay")
    piv_obj = json.loads(ship_piv.read_text())
    require(piv_obj.get("block_count") == 138 and piv_obj.get("all_pivots_ge_1e_16") is True, "Invalid shipped a6_pivots_lo.json")

    # Verify 7/7 fail-closed negative controls in shipped_zz_replay
    tsum = (SHIPPED_DIR / "tamper_summary.txt").read_text().strip()
    require(
        tsum == "TAMPER_EXIT_CODES: pd=1 res=1 meta_mismatch=1 zonal_poison_manifest=1 zonal_poison_ambient=1 extra_files_358=1 dup_flag=1",
        f"Unexpected shipped tamper_summary.txt: {tsum!r}",
    )
    ctrl_checks = [
        ("adv_a6_pd.log", "The matrix Any[:sos2, 1] was not positive definite", True),
        ("adv_a6_res.log", "Constraint 1 is NOT zero!", True),
        ("adv_a6_meta_mismatch.log", "Dimension mismatch: metadata n=6 != expected 7", False),
        ("adv_a6_zonal_poison_manifest.log", "Zonal SHA-256 mismatch on", False),
        ("adv_a6_zonal_poison_ambient.log", "Refusing unauthenticated pre-existing zonal cache", False),
        ("adv_a6_extra_files_358.log", "Canonical SOS inventory mismatch on constraint 1", False),
        ("adv_a6_dup_flag.log", "Duplicate CLI flag rejected: --expect-n", False),
    ]
    for fn, needle, expect_term_false in ctrl_checks:
        txt_c = (SHIPPED_DIR / fn).read_text()
        require(needle in txt_c, f"Missing fail-closed rejection signature in shipped_zz_replay/{fn}")
        validate_negative_control_log(txt_c, f"shipped_zz_replay/{fn}", expect_terminal_false=expect_term_false)


def verify_shipped_big_sos4_control(checksums: dict[str, str]) -> None:
    """Verify the dedicated 8th Constraint-4 >200-bit global-LCM Z negative-control bundle
    (data/shipped_big_sos4_control/): 10/10 OUT_SHA256SUMS.txt + no unlisted files,
    10/10 contemporaneous input SHA-256 matches (including shipped verify_streaming_zz.jl,
    proof_a6_cos13_33.tgz, LasserreSphericalCodes.zip, zonal_6.tgz, and extracted_355_sha256.txt),
    exact single-entry tamper diff on dense_sos4_7_5.txt [23,23] +(1//10^30), 490/490 zonal auth,
    138/138 PD + Constraints 1-3 EXACT ZERO + Constraint 4 rejected (rc=1, 1:16:27, 245.39 GiB,
    0 swaps), and 0 personal-path/host leaks.
    """
    sums_path = BIG_SOS4_DIR / "OUT_SHA256SUMS.txt"
    require(sums_path.is_file(), f"Missing {sums_path}")
    ctrl_sums = parse_checksums(sums_path)
    require(len(ctrl_sums) == 10, f"Expected 10 files in {sums_path}, got {len(ctrl_sums)}")
    actual_dir_files = {p.name for p in BIG_SOS4_DIR.iterdir() if p.is_file() and p.name != "OUT_SHA256SUMS.txt"}
    require(
        actual_dir_files == set(ctrl_sums.keys()),
        f"Unlisted or missing files in {BIG_SOS4_DIR}: extra={actual_dir_files - set(ctrl_sums.keys())}, "
        f"missing={set(ctrl_sums.keys()) - actual_dir_files}",
    )
    for fn, exp_sha in ctrl_sums.items():
        p = BIG_SOS4_DIR / fn
        require(p.is_file(), f"Missing big_sos4 control file: {p}")
        act = sha256_file(p)
        require(act == exp_sha, f"big_sos4 control SHA-256 mismatch on {fn}: {act} != {exp_sha}")

    # Enforce 0 path/host leaks across every file in data/shipped_big_sos4_control/
    extra_leak_patterns = SHIPPED_LEAK_PATTERNS + (("cloud_host", "vast." + "ai"),)
    for p in sorted(BIG_SOS4_DIR.iterdir()):
        if not p.is_file():
            continue
        low = p.read_text(errors="replace").lower()
        for tag, pat in extra_leak_patterns:
            require(pat.lower() not in low, f"Path/host leak ({tag}) detected in data/shipped_big_sos4_control/{p.name}")

    # Verify 10/10 contemporaneous_input_sha256.txt matches
    c_inputs = parse_checksums(BIG_SOS4_DIR / "contemporaneous_input_sha256.txt")
    repo_rel_inputs = (
        "verifier/Project.toml",
        "verifier/Manifest.toml",
        "verifier/verify_streaming_zz.jl",
        "verifier/verify_streaming.jl",
        "verifier/make_tampered_certificate.jl",
        "data/zonal_n6_expected_sha256.txt",
    )
    expected_keys = set(repo_rel_inputs) | {
        "proof_a6_cos13_33.tgz",
        "LasserreSphericalCodes.zip",
        "zonal_6.tgz",
        "extracted_355_sha256.txt",
    }
    require(
        set(c_inputs.keys()) == expected_keys,
        f"contemporaneous_input_sha256.txt key mismatch: got {sorted(c_inputs.keys())}",
    )
    for rel_path in repo_rel_inputs:
        local_p = REPO_ROOT / rel_path
        require(local_p.is_file(), f"Missing repo file for contemporaneous check: {local_p}")
        act = sha256_file(local_p)
        require(
            act == c_inputs[rel_path],
            f"Shipped {rel_path} SHA-256 differs from big_sos4 contemporaneous input receipt: {act} != {c_inputs[rel_path]}",
        )
    require(
        c_inputs["proof_a6_cos13_33.tgz"] == checksums["proof_a6_cos13_33.tgz"],
        "big_sos4 contemporaneous proof_a6_cos13_33.tgz SHA-256 differs from CERTIFICATE_CHECKSUMS.sha256",
    )
    require(
        c_inputs["LasserreSphericalCodes.zip"] == "2f806fac9f5f8644c53f9ad1590d920d346b61549d5d8860729ae6125a7568cc",
        "big_sos4 contemporaneous LasserreSphericalCodes.zip SHA-256 mismatch",
    )
    require(
        c_inputs["zonal_6.tgz"] == "43018e609bc31e64f60deeef58cd2b0ebc9b0bf5c1d1a449b2fc0761e28987f5",
        "big_sos4 contemporaneous zonal_6.tgz SHA-256 mismatch",
    )
    ext_355_path = BIG_SOS4_DIR / "extracted_355_sha256.txt"
    require(
        sha256_file(ext_355_path) == c_inputs["extracted_355_sha256.txt"],
        "big_sos4 extracted_355_sha256.txt SHA-256 differs from contemporaneous_input_sha256.txt",
    )
    ext_355_map = parse_checksums(ext_355_path)
    require(len(ext_355_map) == 355, f"Expected 355 entries in extracted_355_sha256.txt, got {len(ext_355_map)}")

    # Verify 490/490 exact zonal SHA-256 check transcript
    expected_z = expected_n6_zonal_filenames()
    chk_log = BIG_SOS4_DIR / "zonal_sha256_check.log"
    chk_lines = [ln.strip() for ln in chk_log.read_text().splitlines() if ln.strip()]
    ok_names: set[str] = set()
    for ln in chk_lines:
        require(ln.endswith(": OK"), f"Non-OK line in {chk_log}: {ln}")
        ok_names.add(ln[:-4].strip())
    require(
        len(chk_lines) == 490 and ok_names == expected_z,
        f"Expected 490/490 exact zonal keys in {chk_log}, got {len(ok_names)}/{len(chk_lines)}",
    )

    # Verify exact single-entry tamper diff on dense_sos4_7_5.txt [23,23] +(1//10^30)
    diff_txt = (BIG_SOS4_DIR / "adv_a6_big_sos4_tamper_diff.txt").read_text()
    for needle in (
        "Total files compared: 355",
        "Modified files count: 1 (354 byte-identical)",
        "Modified file: dense_sos4_7_5.txt",
        "Changed entries count: 1",
        "entry [23,23]: orig bit_lengths=(num=122031, den=122030), exact_delta=1/1000000000000000000000000000000",
        "TAMPER_DIFF_VERIFIED=EXACT",
    ):
        require(needle in diff_txt, f"Missing expected tamper diff line in adv_a6_big_sos4_tamper_diff.txt: {needle!r}")
    m_clean = re.search(r"clean sha256:\s*([0-9a-f]{64})", diff_txt)
    require(m_clean is not None, "Missing clean sha256 in adv_a6_big_sos4_tamper_diff.txt")
    require(
        ext_355_map.get("dense_sos4_7_5.txt") == m_clean.group(1),
        "dense_sos4_7_5.txt clean sha256 in tamper diff disagrees with extracted_355_sha256.txt",
    )

    # Verify verifier log progression: 138 PD passed, Constraints 1-3 EXACT ZERO, Constraint 4 rejected
    log_txt = (BIG_SOS4_DIR / "adv_a6_big_sos4.log").read_text()
    validate_negative_control_log(log_txt, "data/shipped_big_sos4_control/adv_a6_big_sos4.log", expect_terminal_false=True)
    for needle in (
        "SELFTEST eval_sos_block_zz BIT-EXACT",
        "PASSED!",
        "Metadata: n=6 Npoints=3399//100 costheta=1//3 d1=14 d2=20 d3=20",
        "Loaded 138 dense blocks + 78 SOS polys (355 files, canonical inventory exact)",
        "Authenticated 490/490 pre-generated zonal polynomial files against SHA-256 manifest",
        "ALL 138 PASSED (100.3s)",
        "done (138/138 exact identity,",
        "Computed exact global big-denominator LCM L_M (36756 digits)",
        "Constraint 1/4: EXACT ZERO!",
        "Constraint 2/4: EXACT ZERO!",
        "Constraint 3/4: EXACT ZERO!",
        "FAILED! Constraint 4 is NOT zero!",
    ):
        require(needle in log_txt, f"Missing expected progression signature in adv_a6_big_sos4.log: {needle!r}")
    ok_matches = re.findall(r"FINAL_STREAMING_VERIFY_OK=(true|false)", log_txt)
    non_empty_lines = [ln.strip() for ln in log_txt.splitlines() if ln.strip()]
    require(
        ok_matches == ["false"]
        and bool(non_empty_lines)
        and non_empty_lines[-1] == "FINAL_STREAMING_VERIFY_OK=false"
        and "FINAL_STREAMING_VERIFY_GENERIC_OK" not in log_txt,
        "adv_a6_big_sos4.log must terminate with a single FINAL_STREAMING_VERIFY_OK=false line",
    )

    # Verify /usr/bin/time -v receipt
    tv_txt = (BIG_SOS4_DIR / "adv_a6_big_sos4_time_v.txt").read_text()
    require("Elapsed (wall clock) time (h:mm:ss or m:ss): 1:16:27" in tv_txt, "Unexpected wall clock in adv_a6_big_sos4_time_v.txt")
    require("Maximum resident set size (kbytes): 257308712" in tv_txt, "Unexpected Max RSS in adv_a6_big_sos4_time_v.txt")
    require("Swaps: 0" in tv_txt and "Exit status: 1" in tv_txt, "Unexpected swap/exit in adv_a6_big_sos4_time_v.txt")


def verify_k1_bundle_checksums() -> None:
    """Verify archived two-part cold zonal generation files, 490/490 zonal manifest parity,
    and historical earlier verifier provenance in data/k1_cold_replay/.
    """
    sums_path = K1_DIR / "OUT_SHA256SUMS.txt"
    require(sums_path.is_file(), f"Missing {sums_path}")
    k1_sums = parse_checksums(sums_path)
    require(len(k1_sums) >= 20, f"Expected >= 20 K1 output files, got {len(k1_sums)}")
    for fn, exp_sha in k1_sums.items():
        p = K1_DIR / fn
        require(p.is_file(), f"Missing K1 cold-replay file: {p}")
        act = sha256_file(p)
        require(act == exp_sha, f"K1 SHA-256 mismatch on {fn}: {act} != {exp_sha}")

    # Verify archived K1 Phase B input digests are preserved verbatim AND lockfiles/manifest match bit-for-bit.
    # (The two Julia verifiers received a documented post-K1 cold-mode hardening commit; their archived K1
    # Phase B hashes remain unmodified in verifier_input_sha256.txt, while the shipped scripts are verified
    # directly for every fail-closed security gate above.)
    v_inputs = parse_checksums(K1_DIR / "verifier_input_sha256.txt")
    expected_rel_inputs = {
        "verifier/Project.toml",
        "verifier/Manifest.toml",
        "verifier/verify_streaming_zz.jl",
        "verifier/verify_streaming.jl",
        "data/zonal_n6_expected_sha256.txt",
    }
    require(
        set(v_inputs.keys()) == expected_rel_inputs,
        f"verifier_input_sha256.txt key mismatch: got {sorted(v_inputs.keys())}, expected {sorted(expected_rel_inputs)}",
    )
    pinned_manifest_sha = v_inputs["data/zonal_n6_expected_sha256.txt"]
    for rel_path in ("verifier/Project.toml", "verifier/Manifest.toml", "data/zonal_n6_expected_sha256.txt"):
        local_p = REPO_ROOT / rel_path
        require(local_p.is_file(), f"Missing shipped verifier input: {local_p}")
        act = sha256_file(local_p)
        require(act == v_inputs[rel_path], f"Shipped {rel_path} SHA-256 differs from K1 cold replay: {act} != {v_inputs[rel_path]}")

    require(
        v_inputs["verifier/verify_streaming_zz.jl"] == "1bd8f294e30aedc9aae6dd11cc3177ea02459a61287c68f58693c0a73781f236",
        "Archived K1 Phase B verify_streaming_zz.jl digest in verifier_input_sha256.txt was altered",
    )
    require(
        v_inputs["verifier/verify_streaming.jl"] == "fd2f081de69e0c88ab112a81bb7b9168c93d28a436614b392790f0b77292347f",
        "Archived K1 Phase B verify_streaming.jl digest in verifier_input_sha256.txt was altered",
    )
    verify_shipped_verifier_security(REPO_ROOT / "verifier" / "verify_streaming_zz.jl", pinned_manifest_sha)
    verify_shipped_verifier_security(REPO_ROOT / "verifier" / "verify_streaming.jl", pinned_manifest_sha)

    gcz_src = (REPO_ROOT / "verifier" / "generate_cold_zonals.py").read_text()
    require("glob.escape(" in gcz_src, "verifier/generate_cold_zonals.py missing glob.escape fix for --prune-intermediates")
    require('startswith("pol-2-")' in gcz_src, "verifier/generate_cold_zonals.py missing pre-existing pol-2-* integrand refusal guard")
    require("cache_root = Path(\"cache\")" in gcz_src and "is_symlink()" in gcz_src, "verifier/generate_cold_zonals.py missing top-level cache/ symlink refusal guard")

    k1_ctrl_checks = [
        ("adv_a6_pd.log", "The matrix Any[:sos2, 1] was not positive definite", True),
        ("adv_a6_res.log", "Constraint 1 is NOT zero!", True),
        ("adv_a6_meta_mismatch.log", "Dimension mismatch: metadata n=6 != expected 7", False),
        ("adv_a6_zonal_poison_manifest.log", "Zonal SHA-256 mismatch on", False),
        ("adv_a6_zonal_poison_ambient.log", "Refusing unauthenticated pre-existing zonal cache", False),
        ("adv_a6_extra_files_358.log", "Canonical ", False),
        ("adv_a6_dup_flag.log", "Duplicate CLI flag rejected: --expect-n", False),
    ]
    for fn, needle, expect_term_false in k1_ctrl_checks:
        txt_c = (K1_DIR / fn).read_text()
        require(needle in txt_c, f"Missing fail-closed rejection signature in k1_cold_replay/{fn}")
        validate_negative_control_log(txt_c, f"k1_cold_replay/{fn}", expect_terminal_false=expect_term_false)

    # Verify 490/490 cold-generated zonal polynomial hashes match derived keys AND pinned manifest
    expected_z = expected_n6_zonal_filenames()
    require(len(expected_z) == 490, f"Expected 490 derived zonal keys, got {len(expected_z)}")
    cold_map = parse_zonal_manifest_normalized(K1_DIR / "zonal_n6_cold_sha256.txt")
    pinned_map = parse_zonal_manifest_normalized(PINNED_ZONAL_MANIFEST)
    require(set(cold_map.keys()) == expected_z, "Cold zonal hash file keys do not match exact 490-file n=6 set")
    require(set(pinned_map.keys()) == expected_z, "Pinned zonal manifest keys do not match exact 490-file n=6 set")
    require(cold_map == pinned_map, "Cold zonal SHA-256 digests differ from pinned data/zonal_n6_expected_sha256.txt")

    # Verify clean 490/490 sha256sum -c transcript with ZERO failures
    chk_log = K1_DIR / "zonal_n6_sha256_check.log"
    require(chk_log.is_file(), f"Missing {chk_log}")
    chk_lines = [ln.strip() for ln in chk_log.read_text().splitlines() if ln.strip()]
    ok_lines = [ln for ln in chk_lines if ln.endswith(": OK")]
    require(len(chk_lines) == 490 and len(ok_lines) == 490, f"Expected 490/490 OK in {chk_log}, got {len(ok_lines)}/{len(chk_lines)}")

    zsum = json.loads((K1_DIR / "zonal_phase_summary.json").read_text())
    require(
        zsum.get("total_count") == 490 and zsum.get("failed") == 0 and abs(float(zsum.get("wall_clock_sec", 0.0)) - 52806.78) < 1e-6,
        f"Unexpected cold zonal_phase_summary.json: {zsum}",
    )


def is_big_tok(tok: str) -> bool:
    if "//" in tok:
        n_s, d_s = tok.split("//", 1)
    else:
        n_s, d_s = tok, "1"
    if len(d_s) > 61 or len(n_s.lstrip("-")) > 61:
        return True
    if len(d_s) < 60 and len(n_s.lstrip("-")) < 60:
        return False
    return abs(int(n_s)).bit_length() > 200 or int(d_s).bit_length() > 200


def is_on_1e24_grid(tok: str) -> bool:
    if "//" not in tok:
        return True
    n_s, d_s = tok.split("//", 1)
    d = int(d_s)
    if TEN_24 % d == 0:
        return True
    # Reduce just in case unreduced
    g = math.gcd(abs(int(n_s)), d)
    return TEN_24 % (d // g) == 0


def audit_tar_file(archive_name: str, tar_path: Path, expected_sha256: str) -> dict:
    compressed_bytes = tar_path.stat().st_size
    require(compressed_bytes < GITHUB_ASSET_LIMIT_BYTES, f"{archive_name} exceeds 2 GiB GitHub limit")
    actual_sha = sha256_file(tar_path)
    require(actual_sha == expected_sha256, f"SHA-256 mismatch on {archive_name}: {actual_sha} != {expected_sha256}")

    n_files = 0
    uncomp_bytes = 0
    dense_keys: set[str] = set()
    transform_keys: set[str] = set()
    poly_keys_by_k: dict[int, set[str]] = {1: set(), 2: set(), 3: set(), 4: set()}
    asym_blocks: list[str] = []
    non_ident_transforms: list[str] = []
    metadata_lines: list[str] | None = None
    obj_entry = ""
    max_block_dim = 0
    dense_0_0_dim = 0
    total_entries = 0
    total_big_entries = 0
    small_on_1e24_grid = 0
    small_off_1e24_grid = 0
    sos4_big_entries = 0
    big_dens_set: set[str] = set()
    max_tok_len = 0
    max_den_digits = 0
    max_poly_exp = 0
    max_weighted_sos_deg = 0
    prefactor_families = expected_prefactor_families(Fraction(1, 3))
    prefactor_counts_by_k: dict[int, int] = {1: 0, 2: 0, 3: 0, 4: 0}
    prefactor_literal_by_k: dict[int, int] = {1: 0, 2: 0, 3: 0, 4: 0}
    prefactor_scaled_by_k: dict[int, int] = {1: 0, 2: 0, 3: 0, 4: 0}
    prefactor_distinct_bases_by_k: dict[int, set[int]] = {1: set(), 2: set(), 3: set(), 4: set()}
    root_prefix = ""

    with tarfile.open(tar_path, mode="r:gz") as tf:
        for m in tf:
            if not m.isfile():
                continue
            n_files += 1
            uncomp_bytes += m.size
            bn = os.path.basename(m.name)
            if not root_prefix:
                root_prefix = os.path.dirname(m.name)
            extracted = tf.extractfile(m)
            require(extracted is not None, f"Failed to extract member {m.name} from {archive_name}")
            raw = extracted.read().decode("utf-8")

            if bn == "metadata.txt":
                require(metadata_lines is None, f"Duplicate metadata.txt in {archive_name}")
                metadata_lines = raw.splitlines()
            elif bn.startswith("dense_") and bn.endswith(".txt"):
                bkey = bn[len("dense_") : -4]
                require(bkey not in dense_keys, f"Duplicate dense block {bkey} in {archive_name}")
                dense_keys.add(bkey)
                lines = raw.splitlines()
                r, c = map(int, lines[0].split())
                require(len(lines) == r + 1, f"Trailing or truncated lines in {bn}: {len(lines)} != {r + 1}")
                if r != c:
                    asym_blocks.append(bn)
                    continue
                if r > max_block_dim:
                    max_block_dim = r
                if bn == "dense_0_0.txt":
                    dense_0_0_dim = r
                rows = [lines[i + 1].split() for i in range(r)]
                if bn == "dense_0_0.txt":
                    obj_entry = rows[0][0]
                is_sos4 = bn.startswith("dense_sos4_")
                sym_ok = True
                for i in range(r):
                    ri = rows[i]
                    require(len(ri) == r, f"Row length mismatch in {bn} row {i}")
                    total_entries += r
                    for j in range(r):
                        tok = ri[j]
                        if j > i and tok != rows[j][i]:
                            sym_ok = False
                        if len(tok) > max_tok_len:
                            max_tok_len = len(tok)
                        if is_big_tok(tok):
                            total_big_entries += 1
                            if is_sos4:
                                sos4_big_entries += 1
                            d_s = tok.split("//", 1)[1] if "//" in tok else "1"
                            if len(d_s) > max_den_digits:
                                max_den_digits = len(d_s)
                            big_dens_set.add(d_s)
                        else:
                            if is_on_1e24_grid(tok):
                                small_on_1e24_grid += 1
                            else:
                                small_off_1e24_grid += 1
                if not sym_ok:
                    asym_blocks.append(bn)
                del rows, lines
            elif bn.startswith("transform_") and bn.endswith(".txt"):
                bkey = bn[len("transform_") : -4]
                require(bkey not in transform_keys, f"Duplicate transform block {bkey} in {archive_name}")
                transform_keys.add(bkey)
                lines = raw.splitlines()
                r, c = map(int, lines[0].split())
                require(len(lines) == r + 1, f"Trailing or truncated lines in {bn}: {len(lines)} != {r + 1}")
                ok = r == c
                if ok:
                    for i in range(r):
                        toks = lines[i + 1].split()
                        if len(toks) != r:
                            ok = False
                            break
                        for j, tok in enumerate(toks):
                            exp_tok = "1" if i == j else "0"
                            if tok not in (exp_tok, f"{exp_tok}//1"):
                                ok = False
                                break
                        if not ok:
                            break
                if not ok:
                    non_ident_transforms.append(bn)
            elif bn.startswith("poly_") and bn.endswith(".txt"):
                parts = bn[:-4].split("_")
                k = int(parts[1])
                require(k in poly_keys_by_k, f"Unexpected constraint k={k} in {bn}")
                bkey = "_".join(parts[2:])
                require(bkey not in poly_keys_by_k[k], f"Duplicate poly key {bkey} in constraint {k}")
                poly_keys_by_k[k].add(bkey)
                lines = raw.splitlines()
                npref, vlen = map(int, lines[0].split())
                blocks: list[list[str]] = []
                cur: list[str] = []
                for ln in lines[1:]:
                    if ln.strip() == "":
                        blocks.append(cur)
                        cur = []
                    else:
                        s_ln = ln.strip()
                        cur.append(s_ln)
                        toks = s_ln.split()
                        if len(toks) >= 2:
                            for tok in toks[1:]:
                                e = int(tok)
                                if e > max_poly_exp:
                                    max_poly_exp = e
                if cur:
                    blocks.append(cur)
                require(len(blocks) == npref * (1 + vlen), f"Trailing/truncated poly blocks in {bn}: {len(blocks)} != {npref * (1 + vlen)}")

                def _pdeg(blk: list[str]) -> int:
                    if not blk:
                        return 0
                    return max(sum(int(x) for x in t.split()[1:]) for t in blk)

                for j in range(npref):
                    pd = _pdeg(blocks[j])
                    vd = max(_pdeg(blocks[npref + j * vlen + a]) for a in range(vlen))
                    wd = pd + 2 * vd
                    if wd > max_weighted_sos_deg:
                        max_weighted_sos_deg = wd
                    p_exact = parse_poly_block_exact(blocks[j])
                    base_idx, scale_c = match_prefactor_in_Wk(p_exact, prefactor_families[k])
                    prefactor_counts_by_k[k] += 1
                    prefactor_distinct_bases_by_k[k].add(base_idx)
                    if scale_c == 1:
                        prefactor_literal_by_k[k] += 1
                    else:
                        prefactor_scaled_by_k[k] += 1
            else:
                raise RuntimeError(f"Unrecognized file inside {archive_name}: {bn}")

    # Strict 2-line metadata contract
    require(metadata_lines is not None and len(metadata_lines) == 2, f"metadata.txt must have exact 2 lines in {archive_name}")
    require(metadata_lines[0] == "codebound", f"Invalid metadata header in {archive_name}: {metadata_lines[0]!r}")
    meta_parts = metadata_lines[1].split()
    require(len(meta_parts) == 6, f"Expected 6 metadata fields in {archive_name}, got {len(meta_parts)}")
    meta_n, meta_npoints, meta_cos, meta_d1, meta_d2, meta_d3 = (
        int(meta_parts[0]), meta_parts[1], meta_parts[2],
        int(meta_parts[3]), int(meta_parts[4]), int(meta_parts[5]),
    )
    require(
        (meta_n, meta_npoints, meta_cos, meta_d1, meta_d2, meta_d3) == (6, "3399//100", "1//3", 14, 20, 20),
        f"Unexpected metadata tuple in {archive_name}: {meta_parts}",
    )
    require(max_weighted_sos_deg <= meta_d3, f"Weighted SOS degree {max_weighted_sos_deg} exceeds d3={meta_d3}")

    # Exact canonical 355-file inventory (60 irreps + 1/2/15/60 SOS = 138 dense + 138 transform + 78 poly + 1 metadata)
    canon_sos = expected_canonical_sos_keys()
    canon_irreps = expected_canonical_irrep_keys(meta_d1)
    require(dense_keys == transform_keys, f"Dense/transform block mismatch in {archive_name}")
    all_poly_keys: set[str] = set()
    for k in (1, 2, 3, 4):
        require(poly_keys_by_k[k] == canon_sos[k], f"Non-canonical SOS keys for k={k} in {archive_name}")
        all_poly_keys |= poly_keys_by_k[k]
    dense_sos_keys = {k for k in dense_keys if "sos" in k}
    dense_irrep_keys = dense_keys - dense_sos_keys
    require(dense_sos_keys == all_poly_keys, f"SOS dense/poly mismatch in {archive_name}")
    require(dense_irrep_keys == canon_irreps, f"Irrep dense key mismatch in {archive_name}")
    require(n_files == 355, f"Expected canonical 355 files, got {n_files}")
    require(max_poly_exp < 128, f"Polynomial exponent {max_poly_exp} >= 128 in {archive_name}")

    L_M = 1
    for d_s in sorted(big_dens_set, key=len, reverse=True):
        d = fast_int(d_s)
        if L_M % d != 0:
            L_M = (L_M // math.gcd(L_M, d)) * d
    lcm_digits = len(str(L_M)) if big_dens_set else 0

    require(obj_entry == meta_npoints, f"Objective mismatch in {archive_name}: {obj_entry} != {meta_npoints}")
    require(not asym_blocks, f"Asymmetric matrices found in {archive_name}: {asym_blocks}")
    require(not non_ident_transforms, f"Non-identity transforms found in {archive_name}: {non_ident_transforms}")

    small_total = total_entries - total_big_entries
    require(small_on_1e24_grid + small_off_1e24_grid == small_total, "Small-entry grid partition mismatch")

    pref_total = sum(prefactor_counts_by_k.values())
    pref_literal = sum(prefactor_literal_by_k.values())
    pref_scaled = sum(prefactor_scaled_by_k.values())
    require(pref_literal + pref_scaled == pref_total, "Prefactor literal/scaled partition mismatch")

    return {
        "archive": archive_name,
        "sha256": actual_sha,
        "extract_root": root_prefix,
        "compressed_bytes": compressed_bytes,
        "uncompressed_bytes": uncomp_bytes,
        "file_count": n_files,
        "dense_block_count": len(dense_keys),
        "irrep_block_count": len(dense_irrep_keys),
        "sos_block_count": len(dense_sos_keys),
        "sos_counts_by_k": {str(k): len(poly_keys_by_k[k]) for k in (1, 2, 3, 4)},
        "transform_block_count": len(transform_keys),
        "poly_file_count": len(all_poly_keys),
        "prefactor_total_count": pref_total,
        "prefactor_literal_count": pref_literal,
        "prefactor_scaled_count": pref_scaled,
        "prefactor_counts_by_k": {str(k): prefactor_counts_by_k[k] for k in (1, 2, 3, 4)},
        "prefactor_literal_by_k": {str(k): prefactor_literal_by_k[k] for k in (1, 2, 3, 4)},
        "prefactor_scaled_by_k": {str(k): prefactor_scaled_by_k[k] for k in (1, 2, 3, 4)},
        "prefactor_base_family_sizes_by_k": {str(k): len(prefactor_distinct_bases_by_k[k]) for k in (1, 2, 3, 4)},
        "asymmetric_block_count": len(asym_blocks),
        "non_identity_transform_count": len(non_ident_transforms),
        "metadata": "\n".join(metadata_lines),
        "objective_entry": obj_entry,
        "dense_0_0_dim": dense_0_0_dim,
        "max_block_dim": max_block_dim,
        "max_poly_exp": max_poly_exp,
        "max_weighted_sos_deg": max_weighted_sos_deg,
        "total_matrix_entries": total_entries,
        "small_entries_le200bit": small_total,
        "small_entries_on_1e24_grid": small_on_1e24_grid,
        "small_entries_off_1e24_grid": small_off_1e24_grid,
        "total_big_entries_gt200bit": total_big_entries,
        "sos4_big_entries_gt200bit": sos4_big_entries,
        "small_entry_pct": round(100.0 * small_total / total_entries, 3),
        "unique_big_denominators_gt200bit": len(big_dens_set),
        "max_entry_chars": max_tok_len,
        "max_single_den_digits": max_den_digits,
        "global_lcm_digits": lcm_digits,
    }


def verify_existing_audit_json(checksums: dict[str, str]) -> None:
    require(OUT_PATH.is_file(), f"Missing {OUT_PATH}")
    data = json.loads(OUT_PATH.read_text())
    require(data.get("schema_version") == "1.1.0", f"Unexpected audit schema: {data.get('schema_version')}")
    fname = "proof_a6_cos13_33.tgz"
    require(fname in data, f"Missing {fname} in {OUT_PATH}")
    rec = data[fname]
    require(rec["sha256"] == checksums[fname], f"SHA-256 mismatch for {fname}")
    require(rec["file_count"] == 355, f"Expected canonical 355 files, got {rec['file_count']}")
    require(rec["irrep_block_count"] == 60 and rec["sos_block_count"] == 78, "Irrep/SOS canonical counts failed")
    require(rec["sos_counts_by_k"] == {"1": 1, "2": 2, "3": 15, "4": 60}, "Canonical SOS counts by k failed")
    require(rec["asymmetric_block_count"] == 0, f"Asymmetric blocks recorded for {fname}")
    require(rec["non_identity_transform_count"] == 0, f"Non-identity transforms recorded for {fname}")
    require(rec["dense_block_count"] == rec["transform_block_count"] == 138, f"Block count mismatch for {fname}")
    require(rec["poly_file_count"] == rec["sos_block_count"] == 78, f"Poly/SOS mismatch for {fname}")
    require(
        rec.get("prefactor_total_count") == 143
        and rec.get("prefactor_literal_count") == 25
        and rec.get("prefactor_scaled_count") == 118
        and rec["prefactor_literal_count"] + rec["prefactor_scaled_count"] == rec["prefactor_total_count"],
        f"Prefactor breakdown mismatch for {fname}: {rec.get('prefactor_total_count')} "
        f"(literal={rec.get('prefactor_literal_count')}, scaled={rec.get('prefactor_scaled_count')})",
    )
    require(rec["max_poly_exp"] < 128, f"Max poly exp >= 128 for {fname}")
    require(rec["max_weighted_sos_deg"] <= 20, f"Max weighted SOS deg > 20 for {fname}")
    meta_lines = rec["metadata"].splitlines()
    require(len(meta_lines) == 2 and meta_lines[0] == "codebound", "Strict 2-line metadata check failed")
    require(meta_lines[1].split() == ["6", "3399//100", "1//3", "14", "20", "20"], "Strict metadata fields check failed")
    require(rec["objective_entry"] == "3399//100", f"Objective mismatch in {fname}")
    require(
        rec["small_entries_on_1e24_grid"] + rec["small_entries_off_1e24_grid"] == rec["small_entries_le200bit"],
        "Small-entry grid accounting mismatch",
    )
    require(rec["compressed_bytes"] < GITHUB_ASSET_LIMIT_BYTES, "Archive exceeds 2 GiB GitHub limit")
    print(
        "EXISTING_AUDIT_JSON_VERIFY: PASS (355-file archive + 18/18 shipped replay [5/5 exact verifier SHA-256, "
        "7/7 controls, 0 leaks] + 10/10 big-sos4 C4 control [10/10 contemporaneous inputs, 0 leaks] + 490/490 cold zonals verified)."
    )


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--assets-dir", type=Path, default=ASSETS_DIR)
    ap.add_argument("--verify-existing-json", action="store_true")
    args = ap.parse_args()

    checksums = parse_checksums(REPO_ROOT / "CERTIFICATE_CHECKSUMS.sha256")
    require(list(checksums.keys()) == ["proof_a6_cos13_33.tgz"], "Unexpected keys in CERTIFICATE_CHECKSUMS.sha256")
    verify_shipped_replay_checksums()
    verify_shipped_big_sos4_control(checksums)
    verify_k1_bundle_checksums()

    if args.verify_existing_json:
        verify_existing_audit_json(checksums)
        return

    a6_p = args.assets_dir / "proof_a6_cos13_33.tgz"
    if not a6_p.is_file():
        raise FileNotFoundError(
            f"Missing release certificate archive {a6_p} (fail-closed; pass --verify-existing-json "
            "if auditing a lightweight clone without release_assets/)"
        )

    a6_rec = audit_tar_file("proof_a6_cos13_33.tgz", a6_p, checksums["proof_a6_cos13_33.tgz"])
    res = {
        "schema_version": "1.1.0",
        "proof_a6_cos13_33.tgz": a6_rec,
    }
    OUT_PATH.write_text(json.dumps(res, indent=2) + "\n")
    print(
        f"Wrote data/certificate_archive_audit.json (live full-archive audit): "
        f"files={a6_rec['file_count']}, asym={a6_rec['asymmetric_block_count']}/{a6_rec['dense_block_count']}, "
        f"non_id={a6_rec['non_identity_transform_count']}/{a6_rec['transform_block_count']}, "
        f"small_1e24={a6_rec['small_entries_on_1e24_grid']} (+{a6_rec['small_entries_off_1e24_grid']} off-grid), "
        f"max_wdeg={a6_rec['max_weighted_sos_deg']}, LCM={a6_rec['global_lcm_digits']} digits"
    )


if __name__ == "__main__":
    main()

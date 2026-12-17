#!/usr/bin/env python3
"""Generate or verify manifest_sha256.json, perform deep release-artifact hygiene scans
(covering tracked files, binary/CUDA/PTX/SASS extensions, PDF compressed streams,
preprint tarball members, archived logs, and full Git history), enforce
release_assets_sha256 and tracked_file_count strictly, and verify clean /tmp/
compilation directly from paper/spherical_code_a6_preprint.tar.gz.

Zero Python assert statements (immune to python3 -O / -OO).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import subprocess
import tarfile
import tempfile
import zlib
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
MANIFEST_PATH = REPO_ROOT / "manifest_sha256.json"
CHECKSUMS_PATH = REPO_ROOT / "CERTIFICATE_CHECKSUMS.sha256"
TARBALL_PATH = REPO_ROOT / "paper" / "spherical_code_a6_preprint.tar.gz"
ASSETS_DIR = REPO_ROOT / "release_assets"
GITHUB_ASSET_LIMIT_BYTES = 2 * (1024 ** 3)  # 2 GiB

FORBIDDEN_EXTS = (
    ".cu", ".cuh", ".ptx", ".sass", ".cubin", ".fatbin",
    ".pt", ".ckpt", ".mp4", ".so", ".dylib", ".a", ".o",
)

# Assembled via concatenation so this scanner itself never contains raw forbidden literals.
FORBIDDEN_PATTERNS = [
    ("user_home_path", "/Us" + "ers/"),
    ("home_abs_path", "/ho" + "me/"),
    ("root_abs_path", "/ro" + "ot/"),
    ("workspace_path", "/work" + "space/"),
    ("forbidden_host", "zeno" + "do"),
    ("ssh_key_ref", "ed25" + "519"),
    ("cloud_api_key_ref", "vast" + "_api"),
    ("solver_phase_trace", "TPH" + "ASE"),
]

FORBIDDEN_DOI_PREFIX = "10." + "5281/"
# Strictly allowlist ONLY the exact third-party primary bibliography DOI for Tomar (Oct 23, 2026)
# inside paper/references.bib, paper/manuscript.bbl, paper/manuscript.pdf, and the preprint tarball.
ALLOWED_THIRD_PARTY_TOMAR_DOI = FORBIDDEN_DOI_PREFIX + ("zeno" + "do") + ".23603435"
FORBIDDEN_TILDE_HOME = "~" + "/"

# Extra path-leak patterns forbidden inside archived data/ logs and receipts
LOG_FORBIDDEN_PATTERNS = [
    ("tmp_abs_path", "/tm" + "p/"),
    ("home_abs_path", "/ho" + "me/"),
]


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_checksums(path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    for line in path.read_text().splitlines():
        if line.strip():
            parts = line.split(None, 1)
            require(len(parts) == 2, f"Malformed checksum line in {path}: {line!r}")
            d, fn = parts[0], parts[1].strip()
            require(fn not in out, f"Duplicate entry in {path}: {fn}")
            out[fn] = d
    return out


def tracked_files() -> list[str]:
    out = subprocess.check_output(["git", "ls-files"], cwd=REPO_ROOT).decode()
    return sorted(f for f in out.splitlines() if f and f not in {"manifest_sha256.json", ".gitignore"})


def check_text_for_leaks(
    text: str,
    source_label: str,
    is_data_log: bool = False,
    allow_external_bib_doi: bool = False,
    check_tilde_home: bool = False,
) -> None:
    low = text.lower()
    if allow_external_bib_doi:
        low = low.replace(ALLOWED_THIRD_PARTY_TOMAR_DOI.lower(), "")
    for tag, pat in FORBIDDEN_PATTERNS:
        if pat.lower() in low:
            raise RuntimeError(f"Leak ({tag}) detected in {source_label}")
    if FORBIDDEN_DOI_PREFIX in low:
        raise RuntimeError(f"Forbidden DOI prefix detected in {source_label}")
    if check_tilde_home and FORBIDDEN_TILDE_HOME in text:
        raise RuntimeError(f"Home-relative path leak (tilde-slash) detected in {source_label}")
    if is_data_log:
        for tag, pat in LOG_FORBIDDEN_PATTERNS:
            if pat.lower() in low:
                raise RuntimeError(f"Log path leak ({tag}) detected in {source_label}")


def scan_pdf_bytes(raw: bytes, source_label: str, allow_external_bib_doi: bool = False) -> None:
    check_text_for_leaks(
        raw.decode("latin-1", errors="ignore"),
        f"{source_label} (raw PDF)",
        allow_external_bib_doi=allow_external_bib_doi,
    )
    for m in re.finditer(rb"stream\r?\n(.*?)\r?\nendstream", raw, re.S):
        stream_data = m.group(1)
        try:
            decomp = zlib.decompress(stream_data)
            check_text_for_leaks(
                decomp.decode("latin-1", errors="ignore"),
                f"{source_label} (PDF compressed stream)",
                allow_external_bib_doi=allow_external_bib_doi,
            )
        except zlib.error:
            pass


def build_tarball() -> None:
    paper_dir = REPO_ROOT / "paper"
    members = [
        "manuscript.tex",
        "manuscript.bbl",
        "references.bib",
        "figures/fig1_hero_a6_bounds.pdf",
        "figures/fig2_pivots.pdf",
        "figures/fig3_solver_bench.pdf",
        "tables/tab_bounds_summary.tex",
        "tables/tab_solver_and_bench.tex",
        "tables/tab_cert_audit.tex",
    ]
    env = dict(os.environ, COPYFILE_DISABLE="1")
    for cmd in (
        ["tar", "--no-xattrs", "--uid=0", "--gid=0", "-czf", str(TARBALL_PATH), "-C", str(paper_dir), *members],
        ["tar", "--no-xattrs", "-czf", str(TARBALL_PATH), "-C", str(paper_dir), *members],
        ["tar", "-czf", str(TARBALL_PATH), "-C", str(paper_dir), *members],
    ):
        try:
            subprocess.check_call(cmd, env=env, stderr=subprocess.DEVNULL)
            return
        except subprocess.CalledProcessError:
            continue
    raise RuntimeError("Failed to build preprint tarball")


def verify_tarball() -> None:
    require(TARBALL_PATH.is_file(), f"Missing tarball: {TARBALL_PATH}")
    with tarfile.open(TARBALL_PATH, "r:gz") as tf:
        for m in tf.getmembers():
            n = m.name
            require("._" not in n and ".DS_Store" not in n, f"macOS junk found in tarball: {n}")
            require("PaxHeader" not in n, f"Unexpected PaxHeader entry in tarball: {n}")
            pax = getattr(m, "pax_headers", None) or {}
            for pk in pax:
                require("xattr" not in pk.lower() and "apple" not in pk.lower(), f"macOS xattr header leaked: {pk}")
            require(not n.lower().endswith(FORBIDDEN_EXTS), f"Forbidden file inside tarball: {n}")
            if not m.isfile():
                continue
            fh = tf.extractfile(m)
            require(fh is not None, f"Could not extract {n} from tarball")
            raw = fh.read()
            if n.lower().endswith(".pdf"):
                scan_pdf_bytes(raw, f"tarball:{n}", allow_external_bib_doi=(n == "manuscript.pdf"))
            else:
                check_text_for_leaks(
                    raw.decode("utf-8", errors="ignore"),
                    f"tarball:{n}",
                    allow_external_bib_doi=(n in {"references.bib", "manuscript.bbl"}),
                    check_tilde_home=True,
                )

        with tempfile.TemporaryDirectory(prefix="a6_tarball_check_") as tmp:
            tf.extractall(tmp)
            tmp_p = Path(tmp)
            for m in tf.getmembers():
                if not m.isfile():
                    continue
                src_f = REPO_ROOT / "paper" / m.name
                require(src_f.is_file(), f"Tarball member {m.name} missing in paper/")
                require(
                    sha256_file(tmp_p / m.name) == sha256_file(src_f),
                    f"Byte-parity mismatch for tarball member {m.name}",
                )
            for _ in range(3):
                subprocess.check_call(
                    ["pdflatex", "-interaction=nonstopmode", "manuscript.tex"],
                    cwd=tmp,
                    stdout=subprocess.DEVNULL,
                    stderr=subprocess.DEVNULL,
                )
            log = (tmp_p / "manuscript.log").read_text(errors="replace")
            for bad in ("Overfull \\hbox", "Warning", "Undefined control", "! "):
                require(bad not in log, f"Tarball clean build log contains '{bad}'")
            built_pdf = tmp_p / "manuscript.pdf"
            require(built_pdf.is_file(), "Tarball clean build produced no manuscript.pdf")
            scan_pdf_bytes(built_pdf.read_bytes(), "tarball_clean_build:manuscript.pdf", allow_external_bib_doi=True)


def scan_git_history(head_only: bool = False) -> None:
    revs = ["HEAD"] if head_only else subprocess.check_output(["git", "rev-list", "--all"], cwd=REPO_ROOT).decode().splitlines()
    if not revs:
        return
    all_hist_files = subprocess.check_output(
        ["git", "log", "--all", "--pretty=format:", "--name-only"], cwd=REPO_ROOT
    ).decode().splitlines()
    for hf in all_hist_files:
        hf = hf.strip()
        if not hf:
            continue
        require(not hf.lower().endswith(FORBIDDEN_EXTS), f"Forbidden file extension in Git history: {hf}")
    allowed_git_bib_text = {"paper/references.bib", "paper/manuscript.bbl"}
    allowed_git_bib_bin = {"paper/manuscript.pdf", "paper/spherical_code_a6_preprint.tar.gz"}
    for tag, pat in FORBIDDEN_PATTERNS:
        res = subprocess.run(
            ["git", "grep", "-i", "-F", pat, *revs],
            cwd=REPO_ROOT,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        if res.returncode == 0 and res.stdout.strip():
            if tag != "forbidden_host":
                raise RuntimeError(f"Leak ({tag}) found in Git history:\n{res.stdout.strip()[:400]}")
            for line in res.stdout.splitlines():
                m_bin = re.match(r"^Binary file [^:]+:(.+) matches$", line)
                if m_bin:
                    require(
                        m_bin.group(1) in allowed_git_bib_bin,
                        f"Leak ({tag}) found in binary Git history file: {line}",
                    )
                    continue
                parts = line.split(":", 2)
                require(len(parts) == 3, f"Unexpected git grep output: {line}")
                _, fpath, content = parts
                require(
                    fpath in allowed_git_bib_text,
                    f"Leak ({tag}) found in Git history outside allowlisted bibliography files:\n{line[:400]}",
                )
                cleaned = content.lower().replace(ALLOWED_THIRD_PARTY_TOMAR_DOI.lower(), "")
                require(
                    pat.lower() not in cleaned,
                    f"Non-allowlisted ({tag}) occurrence found in Git history {fpath}:\n{line[:400]}",
                )


def scan_hygiene(files: list[str]) -> None:
    for f in files:
        require(not f.lower().endswith(FORBIDDEN_EXTS), f"Forbidden binary/CUDA/PTX/SASS file tracked: {f}")
    tars = [f for f in files if f.endswith((".tar.gz", ".tgz"))]
    require(tars == ["paper/spherical_code_a6_preprint.tar.gz"], f"Expected strictly 1 canonical tarball, found: {tars}")

    text_exts = {".py", ".jl", ".tex", ".bib", ".bbl", ".md", ".cff", ".txt", ".json", ".sh", ".log", ".sha256", ".toml"}
    for f in files:
        p = REPO_ROOT / f
        ext = p.suffix.lower()
        is_data_log = f.startswith("data/") and ext in {".log", ".txt", ".json"}
        allow_bib_doi = f in {"paper/references.bib", "paper/manuscript.bbl", "paper/manuscript.pdf"}
        check_tilde = not f.startswith("data/k1_cold_replay/")
        if ext == ".pdf":
            scan_pdf_bytes(p.read_bytes(), f, allow_external_bib_doi=allow_bib_doi)
        elif ext in text_exts or p.name in {"LICENSE"}:
            check_text_for_leaks(
                p.read_text(errors="ignore"),
                f,
                is_data_log=is_data_log,
                allow_external_bib_doi=allow_bib_doi,
                check_tilde_home=check_tilde,
            )
    scan_git_history(head_only=False)


def verify_local_release_assets(checksums: dict[str, str], require_assets: bool) -> str:
    fn = "proof_a6_cos13_33.tgz"
    p = ASSETS_DIR / fn
    if not p.is_file():
        if require_assets:
            raise FileNotFoundError(f"Missing required local release asset {p}")
        return "local_asset=skipped (not present; pass --require-assets for release gate)"
    sz = p.stat().st_size
    require(sz < GITHUB_ASSET_LIMIT_BYTES, f"Release asset {fn} ({sz} B) exceeds 2 GiB GitHub limit")
    actual = sha256_file(p)
    require(actual == checksums[fn], f"Local release asset SHA-256 mismatch on {fn}: {actual} != {checksums[fn]}")
    return "local_asset=1/1 verified"


def write_manifest() -> None:
    files = tracked_files()
    scan_hygiene(files)
    entries = {f: sha256_file(REPO_ROOT / f) for f in files}
    checksums = parse_checksums(CHECKSUMS_PATH)
    require(set(checksums.keys()) == {"proof_a6_cos13_33.tgz"}, f"Unexpected keys in CERTIFICATE_CHECKSUMS.sha256: {checksums}")
    manifest = {
        "schema_version": "1.1.0",
        "tracked_file_count": len(entries),
        "tracked_files_sha256": entries,
        "release_assets_sha256": checksums,
    }
    MANIFEST_PATH.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(f"Wrote manifest_sha256.json covering {len(entries)} tracked files + {len(checksums)} release asset checksum.")


def verify_manifest(require_assets: bool = False) -> None:
    files = tracked_files()
    scan_hygiene(files)
    manifest = json.loads(MANIFEST_PATH.read_text())
    expected = manifest.get("tracked_files_sha256")
    require(isinstance(expected, dict), "Missing tracked_files_sha256 in manifest_sha256.json")
    require(
        manifest.get("tracked_file_count") == len(expected) == len(files),
        f"tracked_file_count mismatch: manifest={manifest.get('tracked_file_count')}, "
        f"entries={len(expected)}, git={len(files)}",
    )
    if sorted(expected.keys()) != files:
        missing = set(files) - set(expected.keys())
        extra = set(expected.keys()) - set(files)
        raise RuntimeError(f"Manifest file set mismatch: missing={missing}, extra={extra}")
    for f, digest in expected.items():
        actual = sha256_file(REPO_ROOT / f)
        require(actual == digest, f"SHA-256 mismatch on {f}: {actual} != {digest}")

    checksums = parse_checksums(CHECKSUMS_PATH)
    manifest_assets = manifest.get("release_assets_sha256")
    require(manifest_assets == checksums, "release_assets_sha256 mismatch against CERTIFICATE_CHECKSUMS.sha256")
    require(len(manifest_assets) == 1, f"Expected 1 release asset checksum, got {len(manifest_assets)}")
    asset_status = verify_local_release_assets(checksums, require_assets=require_assets)
    verify_tarball()
    print(
        f"MANIFEST_AND_TARBALL_CHECK: PASS ({len(files)}/{len(files)} tracked SHA-256, "
        f"1/1 release_assets_sha256, {asset_status}, PDF streams + Git history + /tmp tarball clean!)"
    )


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--build-tarball", action="store_true")
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--require-assets", action="store_true")
    args = ap.parse_args()
    if args.build_tarball:
        build_tarball()
        print(f"Built {TARBALL_PATH} ({TARBALL_PATH.stat().st_size} bytes)")
    if args.write:
        write_manifest()
    if args.verify:
        verify_manifest(require_assets=args.require_assets)


if __name__ == "__main__":
    main()

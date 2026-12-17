#!/usr/bin/env python3
"""Consolidated DAG-scheduled cold zero-cache n=6, t=2, d1=14 zonal polynomial generator.

Consolidates the two-part Phase A K1 workflow (Part 1 run_cold_zonals.py + Part 2
finish_3_offdiag.py) into a single release script with bracket-safe intermediate
pruning (--prune-intermediates using glob.escape). Invokes unmodified
LasserreSphericalCodes.compute_PS(6, [a, b], 2, ws=[...]) starting from an empty
cache directory. Launches all 188 diagonal tasks in longest-processing-time-first
(LPT) order, and starts each of the 302 off-diagonal tasks immediately as soon as
both of its diagonal prerequisites finish. Every task writes one distinct file
(zero write races).
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import glob
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import threading
import time

# Priority hints from prior 128-vCPU EPYC timings so critical-path tasks launch at t=0
HEAVY_DIAG_HINTS = {
    (8, 6, 2): 13016,
    (9, 5, 3): 11940,
    (10, 4, 4): 8064,
    (10, 4, 6): 7026,
    (8, 5, 3): 4599,
    (10, 4, 2): 4376,
    (9, 5, 1): 4158,
    (11, 3, 5): 3927,
    (9, 4, 4): 3525,
    (11, 3, 7): 3475,
    (8, 6, 0): 2882,
    (11, 3, 3): 2509,
    (8, 5, 1): 2152,
    (9, 4, 2): 2143,
    (10, 3, 5): 1764,
    (12, 2, 6): 1429,
    (8, 4, 4): 1399,
    (10, 3, 3): 1369,
    (7, 6, 0): 1349,
    (10, 3, 7): 1322,
    (12, 2, 8): 1271,
    (12, 2, 4): 1166,
    (8, 4, 2): 1149,
    (10, 4, 0): 1135,
    (7, 5, 1): 1059,
    (11, 3, 1): 995,
    (9, 3, 5): 946,
    (11, 2, 6): 857,
    (9, 3, 3): 827,
    (12, 2, 10): 784,
}

HEAVY_OFFDIAG_HINTS = {
    (9, 5, 1, 3): 4000,
    (8, 6, 0, 2): 2571,
    (10, 4, 4, 6): 1200,
    (10, 4, 2, 4): 1100,
    (10, 4, 2, 6): 1000,
    (8, 5, 1, 3): 900,
}


def build_tasks(n: int = 6, t: int = 2, d1: int = 14):
    irreps = [
        (a, b)
        for a in range(d1 + 1)
        for b in range(min(a, d1 - a) + 1)
        if a != b or a % 2 == 0
    ]
    diag_tasks = []
    offdiag_tasks = []
    expected_files = set()
    for a, b in irreps:
        weven = [k for k in range(a - b + 1) if (b + k) % 2 == 0]
        for w in weven:
            fn = f"pol-{n}-{t}-[{a}, {b}]-{w}-{w}.txt"
            expected_files.add(fn)
            prio = HEAVY_DIAG_HINTS.get((a, b, w), (a + b) * 20 + b * 10 + w)
            diag_tasks.append((prio, a, b, w, fn))
        for i in range(len(weven)):
            for j in range(i):
                w1, w2 = weven[j], weven[i]  # w1 < w2
                fn = f"pol-{n}-{t}-[{a}, {b}]-{w2}-{w1}.txt"
                expected_files.add(fn)
                prio = HEAVY_OFFDIAG_HINTS.get((a, b, w1, w2), (a + b) * 20 + b * 10 + w2)
                offdiag_tasks.append((prio, a, b, w1, w2, fn))
    diag_tasks.sort(key=lambda x: -x[0])
    offdiag_tasks.sort(key=lambda x: -x[0])
    return irreps, diag_tasks, offdiag_tasks, expected_files


def prune_irrep_intermediates(zonalstore_dir: Path, a: int, b: int) -> int:
    """Safely delete intermediate pol-2-[a, b]-*.txt integrands using glob.escape on literal brackets."""
    if not zonalstore_dir.is_dir():
        return 0
    pattern = os.path.join(str(zonalstore_dir), glob.escape(f"pol-2-[{a}, {b}]-") + "*.txt")
    removed = 0
    for match_path in glob.glob(pattern):
        p = Path(match_path)
        if p.is_file():
            p.unlink(missing_ok=True)
            removed += 1
    return removed


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=96)
    ap.add_argument("--project", type=str, default="./verifier")
    ap.add_argument("--out-dir", type=str, default="./out")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--prune-intermediates", action="store_true", help="Delete cache/zonalstore/pol-2-[a, b]-*.txt integrands once all tasks for irrep [a, b] finish (estimated peak scratch < 40 GiB, unmeasured for consolidated wrapper)")
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    irreps, diag_tasks, offdiag_tasks, expected_files = build_tasks(6, 2, 14)

    sched_msg = f"Scheduled irreps={len(irreps)} diag={len(diag_tasks)} offdiag={len(offdiag_tasks)} total={len(expected_files)} workers={args.workers}\n"
    (out_dir / "zonal_n6_schedule.log").write_text(sched_msg)
    print(sched_msg.strip(), flush=True)

    if args.dry_run:
        (out_dir / "zonal_n6_diag.log").write_text(f"DRY_RUN diag={len(diag_tasks)} top={diag_tasks[0][1:4]}\n")
        (out_dir / "zonal_n6_offdiag.log").write_text(f"DRY_RUN offdiag={len(offdiag_tasks)} top={offdiag_tasks[0][1:5]}\n")
        (out_dir / "zonal_phase_summary.json").write_text(json.dumps({
            "dry_run": True,
            "irreps": len(irreps),
            "diag_count": len(diag_tasks),
            "offdiag_count": len(offdiag_tasks),
            "total_count": len(expected_files),
            "workers": args.workers,
            "failed": 0,
        }, indent=2) + "\n")
        return

    cache_root = Path("cache")
    zonalstore_root = cache_root / "zonalstore"
    cache_dir = zonalstore_root / "6"
    for p_chk in (cache_root, zonalstore_root, cache_dir):
        if p_chk.is_symlink():
            raise RuntimeError(f"Refusing symlinked zonal cache path for cold zonal build: {p_chk}")
    if cache_dir.exists() and any(cache_dir.iterdir()):
        raise RuntimeError(f"Refusing non-empty cache directory for cold zonal build: {cache_dir}")
    if zonalstore_root.exists():
        pre_integrands = [
            p.name for p in zonalstore_root.iterdir()
            if p.name.startswith("pol-2-") and p.name.endswith(".txt")
        ]
        if pre_integrands:
            raise RuntimeError(
                f"Refusing pre-existing parent integrand files ({len(pre_integrands)}) in {zonalstore_root} for cold zonal build"
            )
    cache_dir.mkdir(parents=True, exist_ok=True)

    env = dict(os.environ)
    env["JULIA_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["OMP_NUM_THREADS"] = "1"

    # Build offdiag dependency map: (a, b, w) -> list of offdiag tasks waiting on it
    waiting_offdiag = {}
    remaining_deps = {}
    remaining_per_irrep: dict[tuple[int, int], int] = {}
    for _, a, b, _, _ in diag_tasks:
        remaining_per_irrep[(a, b)] = remaining_per_irrep.get((a, b), 0) + 1
    for idx, task in enumerate(offdiag_tasks):
        prio, a, b, w1, w2, fn = task
        remaining_per_irrep[(a, b)] = remaining_per_irrep.get((a, b), 0) + 1
        remaining_deps[idx] = 2
        waiting_offdiag.setdefault((a, b, w1), []).append(idx)
        waiting_offdiag.setdefault((a, b, w2), []).append(idx)

    diag_log = (out_dir / "zonal_n6_diag.log").open("w")
    offdiag_log = (out_dir / "zonal_n6_offdiag.log").open("w")
    lock = threading.Lock()

    t0 = time.monotonic()
    completed_diag = 0
    completed_offdiag = 0
    failed = []
    ready_offdiag_queue: list[int] = []
    inflight = set()

    def run_julia_task(kind: str, a: int, b: int, ws: list[int], expected_fn: str):
        ws_str = "[" + ", ".join(str(x) for x in ws) + "]"
        code = (
            f"using LasserreSphericalCodes; const L = LasserreSphericalCodes; "
            f"t = @elapsed L.compute_PS(6, [{a}, {b}], 2, ws={ws_str}); "
            f"println(\"ZONAL_N6_DONE lam=[{a}, {b}] ws={ws_str} elapsed=$(round(t, digits=2))s\")"
        )
        cmd = ["julia", f"--project={args.project}", "-e", code]
        res = subprocess.run(cmd, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if res.returncode != 0:
            raise RuntimeError(f"Task {kind} [{a},{b}] ws={ws_str} failed rc={res.returncode}: {res.stderr[-500:]}")
        out_path = cache_dir / expected_fn
        if not out_path.is_file() or out_path.stat().st_size == 0:
            raise RuntimeError(f"Task {kind} [{a},{b}] ws={ws_str} did not produce {expected_fn}")
        done_line = ""
        for ln in res.stdout.splitlines():
            if ln.startswith("ZONAL_N6_DONE"):
                done_line = ln
        if not done_line:
            done_line = f"ZONAL_N6_DONE lam=[{a}, {b}] ws={ws_str} elapsed=unknown"
        return kind, a, b, ws, done_line

    # DAG executor with priority: ready off-diagonals with high hint launch immediately
    import heapq
    ready_heap = []
    seq = 0
    for prio, a, b, w, fn in diag_tasks:
        seq += 1
        heapq.heappush(ready_heap, (-prio, seq, "diag", a, b, [w], fn))

    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futures = {}

        def submit_available():
            while ready_heap and len(futures) < args.workers:
                _, _, kind, a, b, ws, fn = heapq.heappop(ready_heap)
                fut = ex.submit(run_julia_task, kind, a, b, ws, fn)
                futures[fut] = (kind, a, b, ws, fn)

        submit_available()
        while futures:
            done_batch = []
            for fut in as_completed(list(futures.keys())):
                done_batch.append(fut)
                break
            for fut in done_batch:
                meta = futures.pop(fut)
                try:
                    kind, a, b, ws, done_line = fut.result()
                except Exception as exc:
                    failed.append(f"{meta}: {exc}")
                    print(f"ERROR: {meta}: {exc}", file=sys.stderr, flush=True)
                    continue
                if kind == "diag":
                    completed_diag += 1
                    diag_log.write(done_line + "\n")
                    diag_log.flush()
                    # Unlock dependent off-diagonal tasks immediately!
                    w = ws[0]
                    for od_idx in waiting_offdiag.get((a, b, w), []):
                        remaining_deps[od_idx] -= 1
                        if remaining_deps[od_idx] == 0:
                            prio, oa, ob, w1, w2, ofn = offdiag_tasks[od_idx]
                            seq += 1
                            # Boost off-diagonals slightly once unlocked so heavy pairs never wait
                            heapq.heappush(ready_heap, (-(prio + 5000), seq, "offdiag", oa, ob, [w1, w2], ofn))
                else:
                    completed_offdiag += 1
                    offdiag_log.write(done_line + "\n")
                    offdiag_log.flush()
                remaining_per_irrep[(a, b)] -= 1
                if args.prune_intermediates and remaining_per_irrep[(a, b)] == 0:
                    prune_irrep_intermediates(Path("cache") / "zonalstore", a, b)
                tot = completed_diag + completed_offdiag
                if tot % 50 == 0 or tot == len(expected_files) or (kind == "diag" and (a, b, ws[0]) in {(8, 6, 2), (9, 5, 3)}):
                    el = time.monotonic() - t0
                    print(f"[PROGRESS] {tot}/{len(expected_files)} (diag={completed_diag}/188, offdiag={completed_offdiag}/302) elapsed={el:.1f}s | {done_line}", flush=True)
                submit_available()

    diag_log.close()
    offdiag_log.close()
    wall_sec = round(time.monotonic() - t0, 2)
    ru = resource.getrusage(resource.RUSAGE_CHILDREN)

    present = {p.name for p in cache_dir.iterdir() if p.is_file()}
    if failed:
        raise RuntimeError(f"Cold zonal build had {len(failed)} failed tasks: {failed[:5]}")
    if present != expected_files:
        raise RuntimeError(f"Zonal file set mismatch: missing={len(expected_files - present)}, extra={len(present - expected_files)}")

    summary = {
        "irreps": len(irreps),
        "diag_count": completed_diag,
        "offdiag_count": completed_offdiag,
        "total_count": len(present),
        "workers": args.workers,
        "failed": len(failed),
        "wall_clock_sec": wall_sec,
        "children_user_sec": round(ru.ru_utime, 2),
        "children_sys_sec": round(ru.ru_stime, 2),
        "children_cpu_total_sec": round(ru.ru_utime + ru.ru_stime, 2),
        "children_max_rss_kib": int(ru.ru_maxrss),
    }
    (out_dir / "zonal_phase_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"COLD_ZONAL_BUILD_OK: {len(present)}/490 files in {wall_sec:.2f}s wall ({summary['children_cpu_total_sec']:.2f}s CPU)", flush=True)


if __name__ == "__main__":
    main()

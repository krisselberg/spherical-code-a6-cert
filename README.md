<div align="center">

# An Exact Four-Point Semidefinite Proof of $A(6, \arccos(1/3)) \le 33$

**Standalone Exact-Rational Certificate, Global-LCM Integer-Accumulation Verifier, and Reproducible Verification Suite (`v1.0.0`)**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0007--7995--7655-green.svg)](https://orcid.org/0009-0007-7995-7655)
[![Manuscript PDF](https://img.shields.io/badge/Manuscript-PDF-red.svg)](paper/manuscript.pdf)

</div>

**Theorem.** Any spherical code $C \subset S^5 \subset \mathbb{R}^6$ with pairwise inner products $x \cdot y \le 1/3$ has cardinality at most $3399/100 < 34$. Together with the 1966 van Lint--Seidel 32-point construction (equivalently the local contact shell of the $E_7$ root system), this improves Tomar's October 23, 2026 bound ($34$, at degrees $(14,16,16)$; T. S. Tomar, *Spherical codes with minimal angle $\arccos(1/3)$ in dimensions four, five and six*, October 2026, incorporated into Tomar's `v3` release) to **$32 \le A(6, \arccos(1/3)) \le 33$** and sharpens the seven-dimensional maximum local kissing degree to **$32 \le \Delta_7 \le 33$**.

- **Preprint & Classification:** Primary preprint target on **HAL** (`hal.science`, CNRS Mathematics Archive, December 2026), with planned **arXiv** mirror (January 2027) in `math.MG` (primary), `math.CO` & `math.OC` (cross-list) · MSC 2020 `52C17` (primary), `90C22` (secondary).
- **Local paper, LP certificate, figures, tables & archived-record audit (`< 15 s`):**
  ```bash
  ./reproduce.sh
  ```
  *`./reproduce.sh` rebuilds `paper/manuscript.pdf`, figures, tables, the exact degree-7 Delsarte LP certification, and archived-record audits locally (pinned Python dependencies in [requirements.txt](requirements.txt); requires `pdftotext` and `pdflatex`/`bibtex`). Independently verifying the four polynomial identities and Arb ball Cholesky positive definiteness on `proof_a6_cos13_33.tgz` requires the separate Julia command below.*
- **Hardware needed for full exact SDP symbolic verification:** Linux `x86_64` with Julia `1.10.7` and **`~249 GiB` peak RAM** (`248.87 GiB` kernel `VmHWM`; `>= 256 GiB` host recommended, `1:07:47` / `4,067 s` wall clock, `4,024.4 s` internal time, `0` swaps) to verify the `717.23 MiB` exact rational certificate (`proof_a6_cos13_33.tgz`) using the exact shipped verifier (`bf634cea...`).
- **What you must trust (proof trust boundary):**
  1. **Four-point Lasserre level $t = 2$ soundness and zonal-kernel positivity:** Proposition 3 of [paper/manuscript.pdf](paper/manuscript.pdf) (de Laat--Vallentin 2015; de Laat--Leijenhorst--de Muinck Keizer 2024). SHA-256 authenticates the `490` zonal polynomial tables against [data/zonal_n6_expected_sha256.txt](data/zonal_n6_expected_sha256.txt), while their positive-type property rests on the cited representation-theoretic Gram construction and the correctness of the upstream `compute_PS` generator, `(i, j, h)` tuple indexing, singleton evaluation convention (Remark 1 of the manuscript), and evaluator.
  2. **Exact symmetry, Arb ball Cholesky PD, and upstream libraries:** Exact entrywise symmetry over $\mathbb{Q}$ (`138/138` blocks), exact verification of all `143` prefactors as nonnegative rational multiples of members of the respective $\mathcal{W}_k$ (`25` literal, `118` positively scaled), exact identity transforms (`138/138`), rigorous Arb midpoint-radius ball Cholesky certification (`checkpd_cholesky`), unmodified 4TU `LasserreSphericalCodes.zip` (SHA-256 `2f806fac...`, MIT License), pinned Julia `1.10.7` lockfiles ([verifier/Manifest.toml](verifier/Manifest.toml)), and FLINT exact integer/rational arithmetic.
  3. **Open verifier and SHA-256-locked certificate:** [verifier/verify_streaming_zz.jl](verifier/verify_streaming_zz.jl) (implementing global-LCM integer accumulation, Remark 2) and the `717.23 MiB` certificate archive (`proof_a6_cos13_33.tgz`). *Neither the nominal 159-bit triple-double GPU SDP solver nor the Dixon rounding script lies inside the mathematical trust boundary.*

<p align="center">
  <img src="paper/figures/fig1_hero_a6_bounds.png" width="96%" alt="Hero Figure: A(6, arccos(1/3)) <= 33 and Global-LCM Verification Stages"/>
</p>

## Key Verified Results

Runtime, memory, pivot, and archive numbers below are parsed from [data/verified_metrics.json](data/verified_metrics.json), [data/shipped_zz_replay/](data/shipped_zz_replay/), [data/shipped_big_sos4_control/](data/shipped_big_sos4_control/), [data/k1_cold_replay/](data/k1_cold_replay/), and [data/logs/](data/logs/) alongside static problem parameters and historical reference bounds (the classical two-point Delsarte LP baseline $A(6, \arccos(1/3)) \le 37$ from Bachoc--Vallentin 2008, Table 5.2, is independently certified over $\mathbb{Q}$ via a feasible exact rational **degree-7** polynomial---searched within cutoff $20$ and verified over $[-1, 1/3]$ via $13$ degree-$20$ Bernstein subintervals---proving $18{,}829{,}941/500{,}000 = 37.659882$, distinct from the numerical optimum $\approx 37.6595$ of the $4{,}000$-node degree-$20$ discretized grid LP):

| Problem | Lower Bound | Prior Best (Tomar 2026) | **New Certified Bound** | Numerical Primal Obj. | Exact $\mathbb{Q}$ Bound | Arb-Ball PD Blocks | Symbolic Verify / Peak `VmHWM` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $A(6, \arccos(1/3))$ ($= \Delta_7$) | $32$ | $34$ at $(14,16,16)$ | **$33$** | $33.9045267$ | $3399/100$ | $138/138$ ($217.8\,\text{s}$, bounds $\ge 10^{-16}$) | $4{,}024.4\,\text{s}$ (`1:07:47` wall) / $248.87\,\text{GiB}$ |

### Verification Integrity and Perturbed-Input Negative Controls (`8/8` Global-LCM $\mathbb{Z}$ Runs Across `7/7` Perturbation Types + `2/2` Separate Stock Runs)

- **Shipped Global-LCM $\mathbb{Z}$ verifier (`verifier/verify_streaming_zz.jl`, SHA-256 `bf634cea...`, `8/8` runs rejected, exit code `1` — `7` fast runs in the primary replay session + `1` dedicated Constraint 4 `>200`-bit run archived separately in `data/shipped_big_sos4_control/`):**
  1. Definiteness loss (`-1//1000000 * I` on `dense_sos2_1.txt`): rejected ([adv_a6_pd.log](data/shipped_zz_replay/adv_a6_pd.log)).
  2. Constraint 1 small-entry residual perturbation (`+1//1000000` on `dense_sos1.txt[1,1]`): cleared all `138` PD checks (`98.4 s`), rejected Constraint 1 ([adv_a6_res.log](data/shipped_zz_replay/adv_a6_res.log)).
  3. **Constraint 4 `>200`-bit global-LCM $\mathbb{Z}$ residual perturbation (dedicated run, `data/shipped_big_sos4_control/`):** adding `+1//10^30` exclusively to the `122,031`-bit entry `[23,23]` of `dense_sos4_7_5.txt` (`1/355` files modified, [adv_a6_big_sos4_tamper_diff.txt](data/shipped_big_sos4_control/adv_a6_big_sos4_tamper_diff.txt)) cleared all `138` PD checks (`100.3 s`), `138/138` identity transforms, `36,756`-digit `L_M`, and exact-zero Constraints 1--3 (`1.5 s`, `12.5 s`, `230.2 s`), then entered Constraint 4's global-LCM $\mathbb{Z}$ path and rejected with `FAILED! Constraint 4 is NOT zero!` / `FINAL_STREAMING_VERIFY_OK=false` (`1:16:27` = `4,587 s` wall, `245.39 GiB` `VmHWM`, `0` swaps, exit code `1`; [adv_a6_big_sos4.log](data/shipped_big_sos4_control/adv_a6_big_sos4.log), [adv_a6_big_sos4_time_v.txt](data/shipped_big_sos4_control/adv_a6_big_sos4_time_v.txt), `10/10` contemporaneous inputs hashed in [contemporaneous_input_sha256.txt](data/shipped_big_sos4_control/contemporaneous_input_sha256.txt)).
  4. Parameter mismatch (`--expect-n=7` against `n=6` certificate): rejected immediately ([adv_a6_meta_mismatch.log](data/shipped_zz_replay/adv_a6_meta_mismatch.log)).
  5. Altered zonal table (`pol-6-2-[0, 0]-0-0.txt` flipped `+1 -> -1`): rejected in BOTH manifest mode ([adv_a6_zonal_poison_manifest.log](data/shipped_zz_replay/adv_a6_zonal_poison_manifest.log)) AND ambient no-manifest mode on a synthetic `d=(0,0,0)` `A(6)<=1` certificate ([adv_a6_zonal_poison_ambient.log](data/shipped_zz_replay/adv_a6_zonal_poison_ambient.log)).
  6. Extraneous block addition (synthetic `358`-file archive with a 79th matched SOS triplet): rejected immediately by canonical `355`-file inventory check ([adv_a6_extra_files_358.log](data/shipped_zz_replay/adv_a6_extra_files_358.log)).
  7. Duplicate CLI flag specification (`--expect-n=7 --expect-n=6`): rejected immediately ([adv_a6_dup_flag.log](data/shipped_zz_replay/adv_a6_dup_flag.log)).
- **Unmodified stock `LasserreSphericalCodes.verify` (separate runs, `2/2` rejected):**
  - Definiteness perturbation rejected in `233.76 s` ([adv1_a6.log](data/logs/adv1_a6.log)); Constraint 1 residual perturbation rejected in `4,564.41 s` ([adv2_a6.log](data/logs/adv2_a6.log)).

## Quickstart

### 1. Rebuild Paper, Exact Degree-7 LP Certificate, Figures, Tables & Archived-Record Audits (Local CPU, `< 15 s`)

Requires Python 3.11+ with the pinned dependencies in [requirements.txt](requirements.txt) (`numpy==1.26.4`, `scipy==1.13.1`, `matplotlib==3.9.2`), `pdftotext` (Poppler), and `pdflatex` / `bibtex` (tested with **TeX Live 2026** / `pdfTeX 3.141592653-2.6-1.40.29`):

```bash
pip install -r requirements.txt
./reproduce.sh
```

*(Pass `--full-archive-audit` to re-scan all `1.608 GiB` of uncompressed certificate files entry-by-entry when `release_assets/proof_a6_cos13_33.tgz` is present locally.)*

### 2. Independently Verify the Exact Rational Certificate in Julia `1.10.7`

**Platform & resource requirements:** Verified natively on `x86_64-linux-gnu` with Julia `1.10.7`, `>= 256 GiB` RAM (kernel peak `VmHWM` = `248.87 GiB` for uninterrupted shipped-verifier symbolic verification), and either `< 3 GiB` scratch disk when using authenticated prepared zonal tables (Mode A) or an unmeasured estimate of `>= 40 GiB` scratch disk with `--prune-intermediates` (`>= 140 GiB` without pruning) for cold zonal generation (Mode B). *(See [verifier/UPSTREAM_REVISIONS.md](verifier/UPSTREAM_REVISIONS.md) for the macOS Apple Silicon `Arb_jll` `LC_RPATH` portability caveat.)*

**Certificate release asset (SHA-256 locked, `< 2 GiB`, archived for open release):**

```text
ca11dbc4ec256edf6eac6a93313bf1c32557434d8a1eeefe0fdb6e9305fdc99f  proof_a6_cos13_33.tgz  (752,066,341 B / 717.23 MiB compressed; 1.608 GiB uncompressed)
```

Download the release asset into `release_assets/` (from the GitHub Release page for `v1.0.0` at `https://github.com/krisselberg/spherical-code-a6-cert/releases/tag/v1.0.0`) and verify against [CERTIFICATE_CHECKSUMS.sha256](CERTIFICATE_CHECKSUMS.sha256):

```bash
mkdir -p release_assets
curl -fL --retry 3 -o release_assets/proof_a6_cos13_33.tgz \
  https://github.com/krisselberg/spherical-code-a6-cert/releases/download/v1.0.0/proof_a6_cos13_33.tgz
(cd release_assets && shasum -a 256 -c ../CERTIFICATE_CHECKSUMS.sha256)
```

Then run full independent verification in a clean working directory:

```bash
# 0. Create a fresh private working directory and set REPO to your clone path
REPO="$(pwd)"
WORK="$(mktemp -d)"
cd "$WORK"

# 1. Verify and unpack the exact rational certificate archive (extracts unpacked/proofs/6_33/)
cp "$REPO/release_assets/proof_a6_cos13_33.tgz" .
shasum -a 256 -c "$REPO/CERTIFICATE_CHECKSUMS.sha256"
mkdir -p unpacked && tar -xzf proof_a6_cos13_33.tgz -C unpacked

# 2. Fetch, SHA-256 verify, and unpack unmodified 4TU LasserreSphericalCodes.zip BEFORE instantiating
curl -fsSL "https://data.4tu.nl/file/74ce1c25-6fca-4680-8a36-e9c18e7e9594/6bdc4582-19fd-40e0-a8c7-6cdd42f149db" -o LasserreSphericalCodes.zip
echo "2f806fac9f5f8644c53f9ad1590d920d346b61549d5d8860729ae6125a7568cc  LasserreSphericalCodes.zip" | shasum -a 256 -c -
unzip -q LasserreSphericalCodes.zip

# 3. Copy pinned verifier project next to LasserreSphericalCodes/ (matches ../LasserreSphericalCodes path dep)
cp -R "$REPO/verifier" ./verifier
julia --project="$WORK/verifier" -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'
julia --project="$WORK/verifier" ./verifier/verify_streaming_zz.jl --selftest-only

# 4A. Mode A (Recommended — Authenticated Prepared-Table Verification, skips cold zonal build):
#     Fetch Tomar's v3 zonal_6.tgz, verify its SHA-256, and authenticate all 490/490 files
curl -fL --retry 3 -o zonal_6.tgz \
  https://github.com/tejasvi/kissing-numbers-lasserre/releases/download/v3/zonal_6.tgz
echo "43018e609bc31e64f60deeef58cd2b0ebc9b0bf5c1d1a449b2fc0761e28987f5  zonal_6.tgz" | shasum -a 256 -c -
tar -xzf zonal_6.tgz
(cd cache/zonalstore/6 && shasum -a 256 -c "$REPO/data/zonal_n6_expected_sha256.txt")

# 4B. Mode B (Alternative — Full Cold Zonal Build from scratch, 490/490 files -> ~14h on 96 vCPU):
#     Run instead of 4A to regenerate all 490 zonal tables with zero pre-cached inputs
# python3 ./verifier/generate_cold_zonals.py --workers 96 --project ./verifier --out-dir ./out --prune-intermediates
# (cd cache/zonalstore/6 && shasum -a 256 -c "$REPO/data/zonal_n6_expected_sha256.txt")

# 5. Run symbolic verification (binds all 4 theorem parameters + 490-file zonal SHA-256 manifest)
mkdir -p ./out
NEMO_THREADED=1 julia --project="$WORK/verifier" -t 24 \
  ./verifier/verify_streaming_zz.jl ./unpacked/proofs/6_33 \
  --zonal-sha256="$REPO/data/zonal_n6_expected_sha256.txt" \
  --expect-n=6 --expect-costheta=1//3 --expect-objective=3399//100 --expect-degrees=14,20,20 \
  --emit-pivots=./out/a6_pivots_lo.json

# 6. Optional: generate perturbed fail-closed control copies (all must exit rc=1)
#    Example below exercises the PD control (proof_adv_pd); substitute proof_adv_res (Constraint 1)
#    or proof_adv_big_sos4 (Constraint 4 >200-bit global-LCM Z control; ~1h16m, ~245 GiB RAM),
#    or pass --expect-n=7 / duplicate flags / a modified zonal file for the other modes.
julia ./verifier/make_tampered_certificate.jl ./unpacked/proofs/6_33 ./tamper_work
julia --project="$WORK/verifier" -t 8 ./verifier/verify_streaming_zz.jl ./tamper_work/proof_adv_pd \
  --zonal-sha256="$REPO/data/zonal_n6_expected_sha256.txt" \
  --expect-n=6 --expect-costheta=1//3 --expect-objective=3399//100 --expect-degrees=14,20,20
```

## Provenance

- **Primary Uninterrupted Shipped-Verifier Replay (`data/shipped_zz_replay/`, `18/18` SHA-256 verified):** One uninterrupted shipped-verifier run is archived, executing the **exact shipped** [verifier/verify_streaming_zz.jl](verifier/verify_streaming_zz.jl) (SHA-256 `bf634cea09932d368f27a7af4cf7358650fd2b3e62af4fd857f0789265e49945`). The five recorded verifier, environment, and zonal-manifest hashes in [verifier_input_sha256.txt](data/shipped_zz_replay/verifier_input_sha256.txt) (`verifier/{verify_streaming_zz.jl,verify_streaming.jl,Project.toml,Manifest.toml}` and `data/zonal_n6_expected_sha256.txt`) match the shipped files byte for byte, while the release certificate tarball (`ca11dbc4...`) and upstream 4TU source (`2f806fac...`) are verified separately via [CERTIFICATE_CHECKSUMS.sha256](CERTIFICATE_CHECKSUMS.sha256) and [verifier/UPSTREAM_REVISIONS.md](verifier/UPSTREAM_REVISIONS.md). Authenticating all `490/490` zonal files against `0ed18a4a...` before and after evaluation and clearing the `36,754`-digit global least common multiple $L_M$ of all entries with a `>200`-bit numerator or denominator (`3,769` distinct `>200`-bit denominators) across all `138` rational blocks into exact FLINT integer ($\mathbb{Z}$) arithmetic, it verified all `355` canonical files, all `143` prefactors as nonnegative rational multiples of members of the respective $\mathcal{W}_k$ (`25` literal, `118` positively scaled), exact symmetry over $\mathbb{Q}$, and Arb ball Cholesky PD (`217.8 s`, producing a byte-identical `a6_pivots_lo.json` with SHA-256 `60fd9e34...`) in **`4,024.4 s` internal time (`1:07:47` = `4,067 s` process wall clock, `248.87 GiB` kernel `VmHWM`, `0` swaps)**, alongside `7/7` fast fail-closed negative controls (`exit status 1`). Our hygiene scan reports zero personal home, workspace, or credential paths in `data/shipped_zz_replay/` (generic `/work/` container paths and the container hostname remain in the raw logs).
- **Dedicated Constraint 4 `>200`-Bit Global-LCM $\mathbb{Z}$ Negative Control (`data/shipped_big_sos4_control/`, `10/10` SHA-256 verified):** In a separate dedicated Linux run (`104` logical CPUs, Intel Xeon Platinum 8272CL, `1.5 TiB` RAM, Julia `1.10.7`, `24` threads), the exact shipped `bf634cea...` verifier executed `proof_adv_big_sos4` (perturbing only the `122,031`-bit entry `[23,23]` of `dense_sos4_7_5.txt` by `+1//10^30`, leaving the other `354` files byte-identical). All `10/10` contemporaneous inputs were hashed prior to execution in [contemporaneous_input_sha256.txt](data/shipped_big_sos4_control/contemporaneous_input_sha256.txt) (all five verifier/env/zonal-manifest files, `make_tampered_certificate.jl`, `proof_a6_cos13_33.tgz`, `LasserreSphericalCodes.zip`, `zonal_6.tgz`, and all `355` extracted certificate files in [extracted_355_sha256.txt](data/shipped_big_sos4_control/extracted_355_sha256.txt)). After passing `490/490` zonal authentication, `138/138` Arb PD (`100.3 s`), `138/138` identity transforms, `36,756`-digit `L_M`, and exact-zero Constraints 1--3 (`1.5 s`, `12.5 s`, `230.2 s`), Constraint 4 rejected with `FAILED! Constraint 4 is NOT zero!` / `FINAL_STREAMING_VERIFY_OK=false` (`1:16:27` = `4,587 s` wall clock, `245.39 GiB` / `257,308,712 KiB` `VmHWM`, `0` swaps, `Exit status: 1`; zero personal-path or cloud-host leaks).
- **Cold Zonal-Table Generation (`490/490 OK`, two parts, `data/k1_cold_replay/`):** Separately, all `490/490` $n = 6, d_1 = 14$ zonal polynomial files were regenerated from unmodified 4TU `LasserreSphericalCodes.zip` across two split-script parts prior to consolidation into [verifier/generate_cold_zonals.py](verifier/generate_cold_zonals.py): Part 1 (`run_cold_zonals.py`, 96 workers) generated `487/490` files in `27,425.7 s` before the `120 GB` host overlay filled with `117 GB` of `pol-2-*` intermediates and `3` off-diagonal tasks failed; after a `~24 min` manual pause to prune `117 GB` of completed intermediates, Part 2 (`finish_3_offdiag.py`) completed the remaining `3/490` files in `25,381.08 s`. Combined active generation runtime across the 2 parts was **`14h 40m 07s` (`52,806.78 s`, excluding the `~24 min` manual pause)**, after which `sha256sum -c` verified `490/490 OK` (`0` mismatches) against the pinned manifest [data/zonal_n6_expected_sha256.txt](data/zonal_n6_expected_sha256.txt) (`0ed18a4ab7fffdd1be9848a62d3642f8c0694941c26bafa2267f831c277f24ac`), matching Tomar's `v3` `zonal_6.tgz` (generated by the same upstream `LasserreSphericalCodes` code) byte-for-byte. The shipped [verifier/generate_cold_zonals.py](verifier/generate_cold_zonals.py) consolidates both parts with a `glob.escape` fix for `--prune-intermediates` (estimated `< 40 GiB` scratch, unmeasured for the consolidated wrapper) and rejects pre-existing `pol-2-*.txt` integrands.
- **Archived Earlier Verification Receipts (Historical Auditability):** In the earlier cold-replay session ([data/k1_cold_replay/](data/k1_cold_replay/)), an initial symbolic attempt terminated when it entered redundant `compute_PS` recomputation (`zonal_master_phase6a.log`, lines 208--224), after which an earlier verifier revision (`1bd8f294...`) completed in `4,955.9 s` internal (`1:23:24` = `5,004.0 s` wall, `230.96 GiB` `VmHWM`, `0` swaps; `16h 03m 31s` = `57,810.78 s` combined active in that session). Raw logs under `data/k1_cold_replay/` are preserved verbatim (including home-relative `k1_run` stack traces from that earlier host), whereas the primary shipped-verifier replay ([data/shipped_zz_replay/](data/shipped_zz_replay/)) archives one uninterrupted run of the exact shipped `bf634cea...` verifier (with zero personal home, workspace, or credential paths in our hygiene scan). For archival reference only, an earlier split-$\mathbb{Q}$ run (`verifier/verify_streaming.jl`) on a different host and revision completed in `15,800.8 s` (`4.389 h`) with `381.25 GB` sampled RSS; no cross-host speedup ratio is claimed. Descriptive untrusted solver CPU-vs.-GPU benchmark summaries are archived in [data/s1_sdp_benchmarks.json](data/s1_sdp_benchmarks.json).

## Repository Structure

```text
.
├── CERTIFICATE_CHECKSUMS.sha256          # Exact SHA-256 lock for proof_a6_cos13_33.tgz
├── CITATION.cff                          # Machine-readable citation metadata (v1.0.0)
├── LICENSE                               # MIT License
├── manifest_sha256.json                  # 100% SHA-256 manifest of tracked files + release asset
├── requirements.txt                      # Pinned Python deps (numpy, scipy, matplotlib)
├── reproduce.sh                          # Local paper, LP, figure, table & archived-record audit
├── data/
│   ├── verified_metrics.json             # Canonical metrics + exact degree-7 Bernstein LP + benchmarks
│   ├── certificate_archive_audit.json    # Live symmetry, canonical 355-file, 10^-24 grid & LCM audit
│   ├── zonal_n6_expected_sha256.txt      # Pinned 490/490 n=6, d_1=14 zonal polynomial SHA-256 manifest
│   ├── s1_sdp_benchmarks.json            # Descriptive 64t EPYC vs. A100/H100 solver benchmarks
│   ├── shipped_zz_replay/                # Primary 18/18 uninterrupted shipped-verifier receipts, 7/7 fast controls & pivots
│   ├── shipped_big_sos4_control/         # Dedicated 10/10 Constraint-4 >200-bit control (10/10 contemporaneous inputs)
│   ├── k1_cold_replay/                   # Archived 24/24 two-part cold zonal generation & earlier replay logs
│   └── logs/                             # Solver summaries, rounding log, archival split-Q & stock controls
├── verifier/
│   ├── Project.toml                      # Pinned Julia dependency specification (incl. SHA stdlib)
│   ├── Manifest.toml                     # Pinned Julia 1.10.7 lockfile
│   ├── UPSTREAM_REVISIONS.md             # Exact upstream 4TU LasserreSphericalCodes & CLRS hashes
│   ├── generate_cold_zonals.py           # DAG LPT parallel 490-file cold zonal scheduler (--prune-intermediates)
│   ├── verify_streaming_zz.jl            # Global-LCM integer-accumulation exact QQ verifier
│   ├── verify_streaming.jl               # Split-QQ streaming exact verifier
│   └── make_tampered_certificate.jl      # Perturbed PSD & residual control generator
├── scripts/
│   ├── audit_certificate_invariants.py   # Fail-closed archive + 18/18 replay + 10/10 C4 control + 24/24 cold zonal auditor
│   ├── build_verified_metrics.py         # Log parser + benchmark invariant checker + exact deg-7 LP certifier
│   ├── generate_tables_and_figs.py       # Generates Figures 1–3 and 3 LaTeX tables
│   ├── verify_paper_numbers.py           # Row/cell structural + theorem hypothesis + semantic-mutant audit
│   └── check_manifest.py                 # Manifest, PDF streams, Git history, zero-leak & /tmp tarball audit
└── paper/
    ├── manuscript.{tex,bbl,pdf}          # Publication-grade manuscript (0 warnings/overfulls)
    ├── references.bib                    # Primary-source bibliography
    ├── abstract_plain.txt                # Concise plain-text abstract (~950 chars)
    ├── spherical_code_a6_preprint.tar.gz # Canonical COPYFILE_DISABLE=1 preprint source tarball
    ├── figures/                          # Figures 1, 2 (pivots), and 3 (Appendix A solver benchmarks)
    └── tables/                           # Generated LaTeX tables (\input)
```

## Citation

```bibtex
@misc{Selberg2026A6SphericalCode,
  author = {Selberg, Kristoffer},
  title  = {An Exact Four-Point Semidefinite Proof of $A(6, \arccos(1/3)) \le 33$},
  year   = {2026},
  url    = {https://github.com/krisselberg/spherical-code-a6-cert},
  note   = {Preprint and standalone exact rational verification suite (v1.0.0)}
}
```

## License & Upstream Attribution

Released under the [MIT License](LICENSE). Adapted certificate-loading and verification routines in `verifier/verify_streaming_zz.jl` and `verifier/verify_streaming.jl` derive from `LasserreSphericalCodes.jl` by David de Laat, Nando M. Leijenhorst, and Willem H. H. de Muinck Keizer (4TU.ResearchData, Version 1, DOI `10.4121/74ce1c25-6fca-4680-8a36-e9c18e7e9594.v1`, MIT License).

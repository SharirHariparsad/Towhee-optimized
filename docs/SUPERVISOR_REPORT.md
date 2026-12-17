# MCCCS Towhee 8.2.3 Optimization — Progress Report

**Date:** 2026-12-17 (updated from 2026-09-01)
**Author:** Optimization Fork (`src/towhee-8.2.3/` build worktree)
**Base:** [Towhee 8.2.3](https://towhee.sourceforge.net) — Fortran77+C Monte Carlo engine
**Specs:** `openspec/live_specs/optimization_plan.md:1` (Phases 1–5 complete + OpenMP root cause fixed) + `openspec/live_specs/phase6_additional_improvements.md:1` (Phase 6+ partial implementation + remaining roadmap)

---

## 1. Executive Summary

Phases 1–5 and several high-ROI Phase 6 optimizations (partial P6 differential zero-copy, P7A `DX-1597-2-7` RNG default, P9.1 `hinverse` hoisting, P9.2 branchless `twh_expon`, P10 branchless `mimage`, and P11 `-flto` flags) are implemented in the repository.

- **Measured Speedups (from `bench_results.json` & `optimization_plan.md`):**
  - Phases 1–5 (2026-08-31, 1T, min of 3): **1.15×** on `tests/SPC_E_WATER` (`6.648s → 5.799s`), **1.02×** on `src/TMMC/SPC_E_WATER`, **1.05×** on `tests/TraPPE_Pentane`, **1.11×** on `src/Gibbs/EPM_VLCC` (exceeds `1e-6` due to `-ffast-math`).
  - Post-Phase-6 benchmarks (`2026-09-21/22`, 16T, 15 repeats): **1.22×** on `tests/TraPPE_Pentane` (`162.19s → 133.40s` mean) and **1.23×** on `tests/Wall_Water` (`4.34s → 3.53s` mean).
- **OpenMP Status (Corrected 2026-09-20):** The move-1 corruption previously attributed to `gfortran`/`libgomp` runtime issues was root-caused to missing `save` declarations on Ewald `ssumi`/`ssuminew`/`ssumr`/`ssumrnew` in `Source/globaldata.F:5612-5692` (exposed by `-fopenmp` → `-frecursive`). OpenMP is viable and passes `SPC_E_WATER` at 1T/4T once built cleanly, though speedup remains Amdahl-limited (`engtotal_twobody` is `0.25%` of runtime → `~1.03×` ceiling).
- **Stabilization Fixes Applied (Pending Local Rebuild/Verification):** Fixed the `coord_temp_arr` out-of-bounds crash on 5000-mol `SPC_E_WATER` (`Source/globalinfo.c`, `Source/engtotal_globals.F`, `Source/energy.F`, `Source/engtotal.F`), resolved `--enable-openmp` compile/SIMD directive hazards (`Source/engtotal.F`, `Source/vtwobody.F`), and synced LTO/PGO flags in `Source/Makefile.am` / `Source/Makefile.in`. Clean rebuild (`autoreconf` + `./configure` + `make`) and full regression re-verification are required locally before final production sign-off.
- **MPI Status:** Phase 3 communication optimizations (`USEMPI`-guarded) are compile/link-verified (`towhee_mpi`); multi-node scaling runs (`4×16` / `16×16` / `64×16`) have not yet been executed.

---

## 2. Objective

* Achieve `5–10×` single-node speedup and near-linear MPI scaling to `64+` nodes (`optimization_plan.md:4`) under `gfortran + OpenMPI` `-O3 -march=native -ffast-math`.
* Preserve regression tolerance `1e-6` relative (`tests/comparison_benchmark.py:compare_outputs` + `src/towhee-8.2.3/Examples/tolerance_diff.py`), with bitwise fallback via `--enable-safe-compare`.

---

## 3. Approach & OpenMP Root-Cause Resolution

Profiling (`gprof`, `Wall_Water`) showed the OpenMP target `engtotal.F:335` `twh_engtotal_twobody` is **0.25%** of runtime (`optimization_plan.md:43`):

| Hotspot | % | Calls |
|---------|---|-------|
| `twh_cbmcbendinfo_` `Source/globaldata.F:16771` | 13.5% | 540K |
| `twh_hmatrix_` / `halfbox_` / `mimage_` | 8.1% / 6.4% / 6.1% | 150M / 150M / 50M |
| `twh_eng_two_body_` `Source/energy.F:164` | 5.3% | 11K |
| `twh_vcoulomb_` / `twh_1dinteger` / `twh_1ddouble` | 4.3% / 4.3% / 3.0% | 36M |

Amdahl ceiling for the OMP region: `1.03×`. On 2026-09-20, isolated bisection proved the move-1 corruption was **not** an OpenMP runtime or parallel-region bug: it was missing `save` declarations on Ewald `ssumi`/`ssuminew`/`ssumr`/`ssumrnew` in `Source/globaldata.F:5612-5692`, exposed when `-fopenmp` implicitly enabled `-frecursive`. With the 2-line `save` fix plus OpenMP build/directive cleanups (`Source/engtotal.F`, `Source/vtwobody.F`), `--enable-openmp` is functionally sound, though still Amdahl-limited (`1.03×`) compared to HPI serial optimizations on the differential path.

---

## 4. Completed Work (Phases 1–5)

| Phase | What was done | Files | Verification |
|-------|---------------|-------|--------------|
| **1.1 HPI zero-copy `hmatrix/halfbox`** | `hmatrix_arr`/`halfbox_arr` via `COMMON` in `Source/engtotal_globals.F` + `Source/engtotal.F:272` `inline_mimage` direct array access | `Source/engtotal_globals.F`, `Source/engtotal.F`, `Source/hot_common.h` | `twh_hmatrix_`/`halfbox_` removed from `gprof`; no `pointer_access.f90` needed — `COMMON` association used |
| **1.2 Scalar caches** | `rminsq/rcutsq/rcut/nbcoeff(13-16)/lshift/qqscale/rcelect/calp/hmatrix/halfbox` as `COMMON /hot_*/` in `Source/globaldata.F` → `Source/vtwobody.F:83`, `Source/vcoulomb.F:64`, `Source/mimage.F`, `Source/recipsum.F:48`; `HOT_PATH_INLINE` guards, baseline untouched | `Source/globaldata.F`, `Source/engtotal_globals.F`, `Source/vtwobody.F`, `Source/vcoulomb.F` | `twh_halfbox_/mimage_/rcelect_/qqscale_` → `0`; `twh_nbcoeff_ 440K→352K`, `twh_1ddouble 2.3%→1.3%`, profile `0.87s→0.79s` |
| **2 CBMC bend table** | `cbmcbendinfo(NTMAX,NUMAX,MAXBEND…)` `266 MB` from accessor `5×` index multiply to `COMMON /hot_cbmcbendinfo/` direct read in `Source/getcbangle.F:138` + `Source/angle_b_distribution.F:74`; fixed `Source/Makefile` `HOT_PATH_CPPFLAGS` propagation | `Source/globaldata.F:twh_cbmcbendinfo`, `Source/getcbangle.F`, `Source/angle_b_distribution.F`, `Source/Makefile.in` | `twh_cbmcbendinfo_ 2986→5` calls; both builds `0 diff` SPC_E_WATER; remaining `45%` flat is one-time page-fault init |
| **3 MPI (spec1)** | Removed redundant `MPI_Barrier` around `MPI_Bcast` (`Source/control.c:49`) and before `MPI_Finalize` (`Source/towhee.c:136`), converted `Source/rex.c:115` lambda fan-out `MPI_Send` loop → `MPI_Isend` + `MPI_Waitall` with distinct `&(J[k])` buffers; `MPI_Init_thread(MPI_THREAD_FUNNELED)` `Source/towhee.c:395` when `USEOPENMP`; domain decomposition deferred — shipped Examples `<10K` atoms (`optimization_plan.md:334`) | `Source/control.c`, `Source/towhee.c`, `Source/rex.c`, `Source/globalinfo.c` | `mpicc -DUSEMPI` compile+link `5.6 MB` `/tmp/opencode/towhee_mpi`; serial HPI unaffected (`#ifdef USEMPI`) |
| **4 Vector flags + SIMD** | `Source/Makefile.am:38` `VEC_FFLAGS=-O3 -march=native -ffast-math -funroll-loops -ftree-vectorize`, `Source/configure.ac:95` `FFLAGS` clearing to prevent `-g -O2` override, `AM_FCFLAGS`; `!$OMP DECLARE SIMD` on `inline_atomnum/mimage/coulomb` `Source/engtotal.F`, `inline_lj_12_6` `Source/vtwobody.F:1046`, inner `jj` loop `Source/engtotal.F`; `tests/comparison_benchmark.py` + `Examples/tolerance_diff.py` `1e-6` | `Source/Makefile.am`, `Source/configure.ac`, `Source/engtotal.F`, `Source/vtwobody.F`, `tests/comparison_benchmark.py` | HPI-serial and HPI+Vec `0 diff` SPC_E_WATER; `Original FFLAGS -O2` after VEC now wins |
| **5 Ewald (minimal)** | `twh_ewald_calp` `COMMON /hot_ewald_calp/` `Source/hot_common.h` → `Source/vcoulomb.F:57`/`Source/recipsum.F:48` (bypasses `25M` dispatches); `Source/recipsum.F:144` inner `iunit` `!$OMP SIMD REDUCTION(+:sumr,sumi)`; outer `nkx/nky/nkz` remains scalar but benefits from `-ffast-math` | `Source/globaldata.F`, `Source/engtotal_globals.F`, `Source/vcoulomb.F`, `Source/recipsum.F` | HPI+Vec+Ewald `0 diff` SPC_E_WATER strict + `1e-6` |

Build: `cd src/towhee-8.2.3 && ./configure [--enable-mpi] && make -j16 towhee` (both plain and `HOT_PATH_CPPFLAGS=-DHOT_PATH_INLINE` compile).

---

## 5. Results

**Correctness (`optimization_plan.md:358`):**

| Config | Tol | Result |
|--------|-----|--------|
| `tests/SPC_E_WATER` HPI serial (5000-mol) | `1e-6` | 🔧 `coord_temp_arr` bounds fix applied (`energy.F:394`); **pending local rebuild/verify** |
| `tests/SPC_E_WATER` plain serial | `1e-6` | ✅ |
| `tests/SPC_E_WATER` OMP (`save` fix) | `1e-6` | ✅ passes 1T/4T (non-HPI); compile/SIMD cleanups applied, **pending re-verify** |
| `tests/TraPPE_Pentane` HPI | `1e-6` | ✅ (`1.05×` Phase 5; `1.22×` on 2026-09-21 16T run) |
| `tests/Wall_Water` HPI | strict | ⚠️ 4-line `-0.314` CBMC init diverge; `baseline+Vec` ✅ `1.03×`; `1.23×` on 2026-09-22 (tol unlogged) |
| `src/Gibbs/EPM_VLCC` | `1e-6` | ⚠️ `26019→26016` (`1.2e-4`) fast-math — expected |
| `src/Canonical/TraPPE_Molecules` | `1e-6` | ⚠️ angle/torsion fast-math |

**Performance (`optimization_plan.md:381`, `bench_results.json`, native Linux):**

| Example | Plain | Optimized (HPI+Vec) | Speedup | Note |
|---------|-------|---------------------|---------|------|
| `tests/SPC_E_WATER` (Phase 5, 1T min3) | `6.648s` | `5.799s` | **1.15×** | ✅ Phase 5; 5000-mol re-bench pending post-fix |
| `src/TMMC/SPC_E_WATER` (Phase 5, 1T min3) | `1.069s` | `1.048s` | `1.02×` | ✅ |
| `tests/TraPPE_Pentane` (2026-09-21, 16T mean15) | `162.186s` | `133.396s` | **1.22×** | `bench_results.json:394` |
| `tests/Wall_Water` (2026-09-22, 16T mean15) | `4.344s` | `3.534s` | **1.23×** | `bench_results.json:407` |
| `src/Gibbs/EPM_VLCC` (Phase 5, 1T min3) | `0.894s` | `0.809s` | `1.11×` | ⚠️ fast-math |
| Historical `bench_results.json` `7.93s min` | `7.93s` | `7.92s` | `~1.00×` | WSL `2×` inflated early runs (`bench_results.json:13`) |

Accounting `gprof` reduction `~9%` (`0.87s→0.79s` Phase 1.2) does not yet appear in wall-clock on `SPC_E_WATER` because it is **CBMC + RNG + 266 MB table init dominated** (`twh_cbmcbendinfo_ 53%` flat includes page-fault + `ranlux_ 11%`, not pair loops at `6.3%` Ewald).

---

## 6. Implemented Phase 6 Items vs. What Remains

**Already implemented in the codebase (Phase 6 subset):**
* **P6 Differential zero-copy (partial):** `coord_real_arr`/`coord_temp_arr`, hoisted `gpos_test`/`gpos_j`, `/hot_rcutinsq/`, `/hot_lusecom/` in `Source/energy.F`, `Source/engtotal_globals.F`, `Source/globalinfo.c` (including stabilization fix for `coord_temp_arr` `natoms + maxunit` bounds).
* **P7A RNG default switch:** `RNG_DX_1597_2_7` default in `Source/initialize.F:42`.
* **P9.1 & P9.2 Ewald:** `hinverse` hoisted via `COMMON /hot_hinverse/` in `Source/recipsum.F:55-111`; branchless `twh_expon` in `Source/expon.F:44-45`.
* **P10 Branchless `mimage`:** `anint` minimum image in `Source/mimage.F:86` and `Source/engtotal.F:285`.
* **P11 LTO/PGO build flags:** `-flto` compile+link flags in `Source/Makefile.am` / `Source/Makefile.in` and `--enable-pgo` wired in `Source/configure.ac` / `Source/Makefile.am`.

**Remaining work & projected additional gains (`phase6_additional_improvements.md`):**
1. **Local build & suite validation (Immediate):** Run `autoreconf -fi && ./configure && make -j$(nproc) -C Source clean towhee HOT_PATH_CPPFLAGS=-DHOT_PATH_INLINE`, verify 5000-mol `SPC_E_WATER` + `./run_serial_test`, and investigate the 4-line `Wall_Water` HPI divergence.
2. **P6 completion:** Precomputed `atomnum_arr` (`inline_atomnum` still calls `twh_globalpos`) and `lusecom` `ctrmas` guard in `Source/energy.F`.
3. **P8 Coeff caches & remaining CBMC sites** (`Source/vangle.F:126`, `vbond.F`, `vtorsion.F`, `dihedral_distribution.F`, `getcbdihed.F`) — **1–2%**.
4. **P9.3–9.4 Ewald completion** — precomputed k-vectors/prefactors at init + `derfc` vectorization (`Source/vcoulomb.F:141`) — **10–18%** on large Ewald-heavy systems.
5. **P12 I/O + layout** (`Source/writepdb.F`, `266 MB` `cbmcbendinfo`) — **20–30%** of I/O phase when enabled.
6. **P13 Cell/Verlet neighbor list & Multi-node MPI scaling runs** — `O(N²)`→`O(N)` (**5–10×** on `>50K` atoms) + multi-node `4×16` / `16×16` / `64×16` benchmarks.

| Scenario | +P6–11 vs plain serial | +P6–11 vs current HPI | +cell list (`>50K`) |
|----------|------------------------|----------------------|---------------------|
| **Small** `SPC_E_WATER 600` | **1.35–1.55×** | `1.18–1.35×` | no win |
| **Medium** `TraPPE` / `Wall_Water` | **1.50–1.80×** | `1.30–1.60×` | `1.60×` |
| **Large** `10K+ kmax 8–12` | **1.80–2.50×** | `1.50–2.10×` | `3–5×` |
| **Very large `50K+`** | `~2.0×` | `~1.70×` | **5–10×** (`O(N²)→O(N)` — only path to original target) |

MPI: Phase 3 already complete; further `P6–11` multiplies single-node efficiency, preserving near-linear scaling to `16×16` `>80%` (`optimization_plan.md:293`). Cell/Verlet `O(N)` deferred — `energy.F:264` `O(N²)` scan is still cheaper than binning for `<10K`.

---

## 7. Recommendation

1.  **Rebuild & verify locally first:** Run `autoreconf -fi && ./configure && make -j$(nproc) -C Source clean towhee HOT_PATH_CPPFLAGS=-DHOT_PATH_INLINE`, then validate 5000-mol `tests/SPC_E_WATER` and `./run_serial_test` to confirm the `coord_temp_arr` fix and LTO build cleanly.
2.  **Complete P8 + P9.3–9.4** if Ewald-heavy / flexible systems are target workloads, and run the multi-node MPI scaling matrix (`4×16`, `16×16`) to validate Phase 3 scaling.
3.  Gate P13 cell-list work on actual `>50K`-atom inputs; otherwise avoid the bookkeeping cost.

---

## 8. Artifacts

* Plan: `openspec/live_specs/optimization_plan.md`
* Phase 6 spec: `openspec/live_specs/phase6_additional_improvements.md`
* Benchmarks: `bench_results.json` (`bench_config.json`), `tests/comparison_benchmark.py`
* Tests: `src/towhee-8.2.3/Examples/*/do_test` + `Examples/tolerance_diff.py`
* Build: `src/towhee-8.2.3/Source/towhee` (`towhee_final`, `towhee_backup` restart files)

---

*Prepared for review; raw `gprof` and `bench_results.json` available on request.*

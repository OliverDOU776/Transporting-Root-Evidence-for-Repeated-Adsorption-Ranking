# Exact Window Top-k Queries over Implicit Equilibrium Rankings with Finite Support: code and data

This folder holds the code, processed data, result records and number generators behind the paper (IEEE TKDE submission).
Every number in the paper is a LaTeX macro in `paper/generated/*.tex`. The scripts in `paper/scripts/` regenerate those
files from the result records in `results/`. The folder keeps the project's layout, so relative paths inside the scripts
(`ROOT = Path(__file__).resolve().parents[2]`) work from here. Run every command below from this folder.

## Contents

| Path | What it is |
|---|---|
| `code/collapse_cpp/cindex.cpp`, `wop.cpp` | C++ global index (v7k) and exact window operator (v5), the versions frozen for the confirmatory runs |
| `code/collapse_cpp/cindex_cpp.py`, `wop_cpp.py` | ctypes wrappers (library paths can be overridden with `CINDEX_LIB` / `WOP_LIB`) |
| `code/collapse_cpp/cindex_v2_firstz.cpp`, `cindex_v5_zcapge.cpp` | two archived index versions, kept only as positive controls for the hazard and cap-boundary fixtures (see "Code versions") |
| `code/collapse/` | Python index (`cindex.py`, used by the rational oracle), Python operator (`wop_core.py`), window comparison harness (`window_cmp.py`), scaling harness (`scaling.py`), tests |
| `code/window/wcore.py` | pool loading (artifact filter, cDFT deduplication), PWL isotherm primitives, exact engine entry point |
| `code/engine/`, `code/bench/bench_single.py`, `code/baselines/`, `c13/fast_r4/` | exact binary IAST engine (referee at every witness; index-free lattice), its RUPTURA-derived header, and the modules and file it loads at import time. `bench_single.py` reads `c13/fast_r4/results/mechanism/raw/workload.jsonl` (8 point-query streams from an earlier study) on import; no result in the paper uses those streams |
| `code/oracle2d/`, `code/oracle2d_g5/run_g5.py` | independent 2D tie/support-arrangement oracle (protocol gate G5) and its runner |
| `code/antoine/` | Raoult dew-point (Antoine) stress test. Its pressure domain comes from `results/dp1/dp1_kill_clean_EXPLORATORY.json`; only the field `window.P_bar` is read. That file is the output of an earlier exploratory study, `DP_CLEAN=1 python -B code/analysis/dp_kill.py <out.json>` (about 1 min). The included script is a later revision: it added a comparison tolerance. Rerun for this release, it reproduces the file except that three G3 visit counts differ by 1 and the run time differs; `window` is identical |
| `code/analysis/summ_wcmp.py` | the analysis script frozen with the protocol; `results/analysis/summ_frozen/summ_wcmp_conf1.txt` is its output |
| `code/checks/filter_probe*.py` | floating-point filter probes (need `make diag`) |
| `code/prep/` | data preparation from the public sources |
| `data/` | cDFT pool and the inventories of every pool (the NIST pools are rebuilt by `fetch_data.sh`) |
| `results/` | the result records read by `paper/scripts` |
| `paper/scripts/` | macro and table generators, and the post hoc scripts that produced their non-confirmatory inputs |
| `paper/generated/` | the macro files as used in the submitted manuscript |
| `paper/figures/`, `paper/figdata/` | scripts and data for Figures 1-4, and the four figure PDFs |
| `notes/` | the frozen confirmatory protocol (`PROTOCOL_window_v1.md`), the protocol's freeze entry from the project log (`PLAN.md`), and the list of comment-only edits made for this release (`comment_edits_20261204.tsv`) |
| `Makefile`, `fetch_data.sh`, `requirements.txt` | build, data rebuild, Python packages |

The manuscript sources are not included.

## Requirements

- Python 3.12 (the runs used 3.12.14) with the packages in `requirements.txt`: numpy 2.5.5 (everything), scipy 1.18.1
  (2D oracle), mpmath 1.4.1 (three fixture/check scripts), chemicals 1.5.2 with pandas 3.1.1 (Antoine test),
  matplotlib 3.11.2 and pymupdf 2.2 (figures only). The macro generators need numpy, and `fixture_subfloor.py` also needs
  mpmath.
- g++ with C++17 and libquadmath (the runs used GCC 15.2.0 on x86-64 Linux), and `make`.

## Build

```
make           # code/collapse_cpp/libcindex.so, libwop.so, libcindex_v5_zcapge.so; code/engine/_iast_engine_tkde.so
make diag      # optional: code/collapse_cpp/libcindex_diag.so (FILT_DIAG build for the filter probes)
```

The flags are those recorded in the source headers: index `g++ -O3 -march=native -shared -fPIC ... -lquadmath`; operator
`g++ -O3 -march=native -std=c++17 -shared -fPIC`; engine `g++ -O3 -std=c++17 -shared -fPIC -ffp-contract=off -frounding-math
... -lquadmath`. On the original host these builds reproduce the libraries used in the runs byte for byte (sha256 prefixes
libcindex.so 4a8fdff5fa6a, libwop.so 42edc006744f, _iast_engine_tkde.so 534deebb5c8c, libcindex_v5_zcapge.so acb27e92e60f).
`-march=native` makes the binaries host-specific; another CPU or compiler gives different bytes. Most macro generators only
read result files. `make_curation_macros.py`, `make_cascade_bound.py` and `fixture_subfloor.py` import `code/window/wcore.py`,
and that module can load the exact engine. If `_iast_engine_tkde.so` is missing or older than its source, the engine
compiles itself on first use.

## Data

| Pool | File the code reads | In this folder? | Source | Licence |
|---|---|---|---|---|
| NIST CO2 pairs (CO2/CH4, CO2/N2, CO2/H2) | `c13/data/nist.json` (a symlink to `data/processed_nist/nist.json`) | **No**: rebuild with `fetch_data.sh` | NIST/ARPA-E Database of Novel and Emerging Adsorbent Materials (NIST ISODB), DOI 10.18434/t43882; GitHub mirror `NIST-ISODB/isodb-library`, commit `9e1ee472967d66ec7845e23c5d5b986eca5ff020` | No redistribution licence found (see below) |
| NIST other pairs (CH4/N2, C2H6/C2H4, C3H6/C3H8, CH4/H2, N2/O2, C3H8/CH4) | `data/processed_nist_multi/nist_multi.json` | **No**: rebuild with `fetch_data.sh` | same snapshot | same |
| cDFT CH4/N2, 298.15 K (4,616 pairs; 3,999 after the parent-refcode deduplication in `wcore.load_pool("cdftd", ...)`) | `data/processed_granderath/cdft_ch4n2.json` | Yes (19 MB) | Granderath, Rehner, Gross, Dufour-Décieux, Bardow, *Mol. Syst. Des. Eng.* 11 (2026) 1056-1067, DOI 10.1039/d6me00066e; data: Zenodo DOI 10.5281/zenodo.21132903, file `CoRE_MOF_cDFT_isotherms.zip` (sha256 639768b6...) | CC-BY-4.0 |
| Antoine constants (5,804 compounds) | loaded at run time from the installed `chemicals` package (`Vapor Pressure/Landolt_antoine_V20.tsv`) | Not copied | `chemicals` 1.5.2 (C. Bell et al., Zenodo DOI 10.5281/zenodo.20585671), which compiles the Landolt-Börnstein Group IV volume 20 Antoine tables (K. R. Hall, ed., 1999-2001) | package: MIT |

**NIST ISODB.** The snapshot contains no licence file. NIST hosting alone does not make the data public domain, and the
isotherms are digitized from third-party articles. We found no statement that allows redistribution, so the processed
NIST pools are not included. `fetch_data.sh` downloads the pinned snapshot and rebuilds both files with the scripts in
`code/prep/`. It then checks them against the SHA-256 values recorded when the runs were made (nist.json `4038035763ae...`,
nist_multi.json `58e55d4247fe...`). The inventories (`data/processed_nist/nist_inventory.json`,
`c13/data/nist_inventory.json`, `data/processed_nist_multi/nist_multi_inventory.json`) contain only counts and hashes and are
included. Curation rules are in the docstrings of `code/prep/prepare_nist_rooted.py` and `code/prep/prepare_nist_multi.py`.

**cDFT pool (Granderath et al.).** The pool is redistributed under CC-BY-4.0 with attribution to the authors above. Changes
made by `code/prep/prepare_granderath.py`: only converged points are kept, pressure is converted from Pa to bar, points with
non-positive pressure or loading are dropped, exact duplicate pressures are merged and curves with a disagreeing duplicate are
dropped, at least 6 points per gas are required, and CH4 and N2 curves of the same structure ID are paired. `fetch_data.sh
--cdft` rebuilds it from the Zenodo file and checks the output (`bb9423d516f2...`).

```
bash fetch_data.sh            # NIST pools (an 18 MB download, 54,419 files and about 330 MB unpacked; the rebuild takes about 7 min)
bash fetch_data.sh --cdft     # also rebuild the cDFT pool from Zenodo
# already downloaded copies:  ISODB_SRC=<folder holding Library/> CDFT_ZIP=<zip> bash fetch_data.sh --cdft
```

Each line of the script's final check must read `OK`. For this release, `bash fetch_data.sh --cdft` was run in a clean copy
with both downloads: all four outputs matched the recorded SHA-256 values (36 min in total on a network file system,
most of it unpacking and reading the snapshot).

## Regenerate the macro files from the included results

`make_diag2_macros.py`, `make_diag3_macros.py` and `make_diag4_macros.py` refuse to overwrite an existing output. The first
command therefore removes the generated files and the derived intermediates, so that a stale copy cannot hide a broken
generator. The order matters: `make_result_macros.py` reads `results/analysis/timing_cells.json`, and the later scripts read
`conf1_cells.json` and `more_summary.json`.

```
make
export PYTHONDONTWRITEBYTECODE=1
rm -f paper/generated/*.tex results/analysis/{timing_cells,conf1_cells,more_summary,cascade_bound,fixture_subfloor}.json \
      paper/figdata/results_summary.json
python -B paper/scripts/make_timing_macros.py     # timing.tex, results/analysis/timing_cells.json
python -B paper/scripts/make_result_macros.py     # results.tex, tab_main.tex, tab_workloads.tex, results/analysis/conf1_cells.json
python -B paper/scripts/make_more_macros.py       # results2.tex, results/analysis/more_summary.json, paper/figdata/results_summary.json
python -B paper/scripts/make_supp_tables.py       # tab_supp_cells.tex, tab_supp_ladder.tex, tab_supp_samplers.tex, teaser.tex
python -B paper/scripts/make_diag2_macros.py      # diag2.tex
python -B paper/scripts/make_diag3_macros.py      # diag3.tex
python -B paper/scripts/make_diag4_macros.py      # diag4.tex
python -B paper/scripts/make_diag_macros.py       # diag.tex
python -B paper/scripts/make_checks_macros.py     # checks.tex (parses results/window/logs/gates_v11/*.log)
python -B paper/scripts/make_contract_macros.py   # contract.tex
python -B paper/scripts/make_filter_macros.py     # filter.tex
python -B paper/scripts/make_prune_macros.py      # prune.tex
python -B paper/scripts/fixture_subfloor.py       # fixture.tex, results/analysis/fixture_subfloor.json (runs a small fixture)
# need the NIST pools (bash fetch_data.sh first):
python -B paper/scripts/make_curation_macros.py   # curation.tex
python -B paper/scripts/make_cascade_bound.py     # cascade.tex, results/analysis/cascade_bound.json (about 30 s)
# reads notes/PROTOCOL_window_v1.md, the frozen protocol:
python -B paper/scripts/make_protocol_macros.py   # protocol.tex
```

All except `make_cascade_bound.py` finish in a few seconds. Compare the result with the shipped copies, for example by
regenerating in a copy of this folder and running `diff -r`. For this release the sequence was run in a clean copy, with the
NIST and cDFT pools rebuilt by `fetch_data.sh`. All 21 macro files and the derived intermediates (`timing_cells.json`,
`conf1_cells.json`, `more_summary.json`, `cascade_bound.json`, `fixture_subfloor.json`, `results_summary.json`) came out
byte-identical to the shipped copies. On 2026-12-04, after the comment edits described under "Code versions", the sequence
was run again in a fresh clone with the protocol file from `notes/` and the same NIST rebuild: the four libraries rebuilt to
the hashes listed in the `Makefile`, the quickstart test passed, and no tracked file changed.

## Figures

The figure scripts read `paper/figdata/*.json` and `paper/generated/results2.tex`. They set the font to Calibri, load it
from `paper/refs/fonts/*.TTF` and assert that the PDF embeds it. Calibri is a Microsoft font and is not redistributed here:
put licensed copies of the Calibri TTF files in `paper/refs/fonts/` before running.

```
python -B paper/figures/fig1_optC.py   && cp paper/figures/fig1_optC.pdf paper/figures/fig1.pdf
python -B paper/figures/fig2_curves.py                       # fig2_curves.pdf (layout B, fig2_curves_B.py)
python -B paper/figures/fig3_optC.py   && cp paper/figures/fig3_optC.pdf paper/figures/fig3.pdf
python -B paper/figures/fig4_scaling.py                      # fig4_scaling.pdf
```

Figure data:
- `paper/figdata/fig1_window.json`: `python -B paper/scripts/make_fig1_data.py nistm CH4/N2 273 w0.6_h0.6_c3 1
  paper/figdata/fig1_window.json results/window/wcmp_conf1_nistm_CH4N2_273.jsonl`. The window was chosen by a rule fixed
  after the confirmatory run and before drawing: among the primary windows at k = 1 where the time-matched lattice misses
  at least one possible winner, the window with the median missed area (lower median; ties by pool order, then window
  name). This script needs the NIST pools.
- `fig2_curves.json`: `python -B paper/scripts/make_fig2_data.py` (needs the NIST pools).
- `fig3_example.json`: `python -B paper/scripts/make_fig3_data.py` (exact rational arithmetic, no data).
- `results_summary.json`: written by `make_more_macros.py`.

All three data scripts reproduce the shipped JSON files byte for byte. With Calibri installed, the four figure scripts
reproduce the shipped PDFs: rendered at 150 dpi, the pages are pixel-identical.

## Fast tests

Each of these takes under about 75 s on one core (run after `make`). The expected totals are those of the gate run
before the protocol freeze; the parsed copies are in `results/window/logs/gates_v11/`.

```
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p out
python -B code/collapse/test_oracle_rational.py dense   --op py  --out out/g4_dense_py.json     # G4: 1,145 cases, 0 missing/extra/witness failures, 13 below resolution
python -B code/collapse/test_oracle_rational.py dense   --op cpp --out out/g4_dense_cpp.json
python -B code/collapse/test_oracle_rational.py kinetic --op py  --out out/g4_kinetic_py.json
python -B code/collapse/test_oracle_rational.py kinetic --op cpp --out out/g4_kinetic_cpp.json
python -B code/collapse/test_cpp_hazard.py out/cpp_hazard.json out/hazard_oldlib            # G7: current 426 cases 0 failing; archived first-z control 192 failing
python -B code/collapse/test_fixture_zcap.py installed out/fixture_zcap.json                # fixture Z: 168 cases, 0 failing
CINDEX_LIB=code/collapse_cpp/libcindex_v5_zcapge.so \
python -B code/collapse/test_fixture_zcap.py installed out/fixture_zcap_control_v5.json     # positive control: 12 failing (prints FAIL lines)
python -B code/collapse/test_fixture_ties.py out/fixture_ties.json                          # fixture T: 96 cases, 0 failing
python -B code/collapse/test_fixtures_r6.py                                                 # G8 fixtures (writes results/window/fixtures_r6.json)
python -B code/collapse/test_wop_cpp_eq.py 1 10                                             # C++ vs Python operator: 180/180 equal
python -B code/collapse/test_window_tiny.py 5 3 kinetic                                     # exhaustive tiny-window oracle (writes results/window/wtiny3_*.json)
python -B code/collapse/test_tiny.py                                                        # Python index vs per-row oracle
python -B code/collapse/test_kin_tiny.py 1 10                                               # kinetic build vs brute oracle
python -B code/window/test_dext.py                                                          # fixed-threshold verifier
python -B paper/scripts/check_monotone_bump.py                                              # Prop. 6.2 construction (mpmath): ALL PASS
```

With the NIST pools present, `code/collapse_cpp/test_cpp.py`, `code/collapse/test_build.py` and `code/collapse/test_pools.py`
check the compiled and Python builds on real pools (usage lines in their docstrings).

## Rerun the experiments

All timed runs were single-threaded processes, each pinned to its own core with `taskset -c <core>`, with
`OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=1`. Reported times are per-thread CPU time; wall time is stored beside
them as a contamination flag. The harnesses **append** to their output files, so use a new tag or seed, or move the shipped
record aside, before rerunning into this folder. Runs on NIST pools need `fetch_data.sh` first. The times given are
wall-clock times of the original single-threaded runs on a 2-socket, 32-core Intel Xeon Platinum 8568Y+ host. Each harness
was also smoke-tested from a clean copy of this folder with throwaway seeds.

**Confirmatory window comparison** (protocol seed 20261128; 72 windows per pool and k; `WCMP_REPS=3` timing repeats). Output
`results/window/wcmp_<tag>_<src>_<fam>_<T>.jsonl`; the shipped records use tag `conf1`. From 2 min (C3H8/CH4) to 46 min (cDFT
all structures) per pool, about 3.7 CPU-hours for all 13:

```
cd code/collapse
export WCMP_REPS=3 PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
D=grid:20261128:8; TAG=rerun1
python -P window_cmp.py nist  CO2/CH4   298    $D 1,10,50 33,129 $TAG
python -P window_cmp.py nist  CO2/N2    298    $D 1,10,50 33,129 $TAG
python -P window_cmp.py nist  CO2/CH4   273    $D 1,10,50 33,129 $TAG
python -P window_cmp.py nistm CH4/N2    298    $D 1,10,50 33,129 $TAG
python -P window_cmp.py nistm CH4/N2    273    $D 1,10,50 33,129 $TAG
python -P window_cmp.py nistm C2H6/C2H4 298    $D 1,10    33,129 $TAG
python -P window_cmp.py nistm C3H6/C3H8 298    $D 1,10    33,129 $TAG
python -P window_cmp.py cdftd CH4/N2    298.15 $D 1,10,50 33     $TAG
python -P window_cmp.py cdft  CH4/N2    298.15 $D 1,10,50 33     $TAG
python -P window_cmp.py nist  CO2/H2    298    $D 1,10,50 33,129 $TAG
python -P window_cmp.py nistm CH4/H2    298    $D 1,10,50 33,129 $TAG
python -P window_cmp.py nistm N2/O2     298    $D 1,10    33,129 $TAG
python -P window_cmp.py nistm C3H8/CH4  298    $D 1,10    33,129 $TAG
```

**Scaling** (synthetic pools from real row pairs, seed 20261130; output `results/window/scaling_<src>_<fam>_s<seed>.jsonl`).
About 1.8 h (NIST-derived) and 2.1 h (cDFT-derived). Memory is the constraint: in a pre-freeze rehearsal with N up to
10^6, peak resident memory was 36.6 GB (NIST-derived) and 46.6 GB (cDFT-derived):

```
cd code/collapse
python -P scaling.py nist  CO2/CH4 298    352,1000,3000,10000,30000,100000,300000,1000000  20261130
python -P scaling.py cdftd CH4/N2  298.15 3999,1000,3000,10000,30000,100000,300000,1000000 20261130
```

**Antoine stress test** (seed 20261129, 18 windows, 33 x 33 lattice; output `results/antoine/astress_<tag>_s<seed>.jsonl`;
about 1.8 h):

```
cd code/antoine && python -P antoine_stress.py 20261129 2 rerun1 0:18 33
```

**Independent 2D oracle, G5** (198 cases: 8 primary pools, each k, 9 windows; per-case limit 1,200 s of process CPU time;
per pool from under a minute to 3.6 h for the cDFT pool). For each pool index `pi` in 0-7, run the oracle and then the
comparison with the Python and the compiled operator:

```
python -P code/oracle2d_g5/run_g5.py 20261128 20261131 results/g5conf1 oracle  $pi
python -P code/oracle2d_g5/run_g5.py 20261128 20261131 results/g5conf1 compare $pi
```

`run_g5.py` accepts the confirmatory seeds (20261128, 20261131) only if `notes/PLAN.md` holds the freeze line for the
sha256 of `notes/PROTOCOL_window_v1.md`. Both files are included (`notes/PLAN.md` holds only that freeze entry of the
project log). Throwaway seeds also run, e.g. `run_g5.py 4242 4243 results/g5smoke oracle 6` followed by `compare 6` (about
20 s). `python -B paper/scripts/g5_area_agree.py` then compares per-answer areas
with the oracle (`results/analysis/g5_area_agree.json`).

**Pre-freeze gates** (G4, G7, fixtures T/Z/r6) are the commands under "Fast tests". The gate run also ran fixture T
against three archived index versions (v5, v7, v7i; all three stopped at the 300 s limit) and an operator regression
against an archived operator. Those sources are not included, and no macro reads their output.

**Post hoc analyses after the confirmatory runs** (descriptive; they import `code/` read-only):

```
for f in results/window/wcmp_conf1_*.jsonl; do s=$(basename $f .jsonl); s=${s#wcmp_conf1_}
  python -B paper/scripts/retime2_sweep.py conf1 $s      # per-window plan re-timing, about 20 min for all 13 pools
  python -B paper/scripts/prune_timing.py $s             # matched pruning timing, about 1.5 min for all 13 pools
done
python -B paper/scripts/retime2_sweep.py scaling nist  CO2/CH4 298 20261130    # about 2.4 h
python -B paper/scripts/retime2_sweep.py scaling cdftd CH4/N2  298 20261130    # stopped after 2 of 27 (window, k) jobs at N = 10^6 ...
python -B paper/scripts/retime2_scaling_part.py cdftd CH4/N2 298 20261130 1000000 2 10    # ... and finished in three parts
python -B paper/scripts/retime2_scaling_part.py cdftd CH4/N2 298 20261130 1000000 10 18   #     (about 7 min per window)
python -B paper/scripts/retime2_scaling_part.py cdftd CH4/N2 298 20261130 1000000 18 27
python -B paper/scripts/diag_plan_status.py                # results/analysis/plan_status_r3.jsonl, _summary.json
python -B paper/scripts/diag_coincident_order_plans_v2.py  # results/analysis/coincident_order_plans_r2b.json
python -B paper/scripts/diag_flag_attribution.py           # results/analysis/flag_attribution_r2.json
python -B paper/scripts/fixture_contact.py                 # results/analysis/fixture_contact.json
python -B paper/scripts/fixture_contact_exact.py           # results/analysis/fixture_contact_exact.json
python -B paper/scripts/fixture_subfloor_plans_v2.py       # results/analysis/fixture_subfloor_plans_v2.json
```

These scripts refuse to overwrite their outputs. `make_more_macros.py` reads the three part files directly
(the merge script named in the docstring of `retime2_scaling_part.py` was never written and is not needed).

For this release the six analysis scripts, `g5_area_agree.py` and `code/analysis/summ_wcmp.py` (`python -B
code/analysis/summ_wcmp.py results/window/wcmp_conf1_*.jsonl`) were rerun from a clean copy, and their outputs were
compared with the shipped files:
- byte-identical: the `summ_wcmp.py` output, `coincident_order_plans_r2b.json`, `flag_attribution_r2.json`,
  `fixture_contact.json`, `fixture_contact_exact.json` and `fixture_subfloor_plans_v2.json`;
- `g5_area_agree.json` differs only in its run timestamp, and `plan_status_r3_summary.json` only in run times;
- in `plan_status_r3.jsonl`, the fields `closure` and `g` differ by about 1e-16 to 1e-14 in some rows. The script sums
  label areas in set order, and that order depends on Python's string-hash seed (`PYTHONHASHSEED`). Two reruns with
  different seeds also differ from each other. `diag3.tex`, which reads this file, is identical for every rerun.

`retime2_sweep.py conf1` and `prune_timing.py` were also rerun on the smallest pool. They completed with labels equal,
as the scripts assert; their timings differ from run to run by nature.

**Floating-point filter probes** (`make diag` first). They are descriptive and are not part of the confirmatory protocol.
The shipped probes were taken with FILT_DIAG builds of earlier index versions: `results/window/v7j/` (13 pools and 18
Antoine rosters), `v7h/` (synthetic 10^4 and 10^5 rows), `v7i/` (synthetic 10^6 rows). For this release they were rerun with
the FILT_DIAG build of the final source on the 13 pools, the 18 Antoine rosters, and the two synthetic families at 10^4
and 10^5 rows.
Every rerun gave the shipped values exactly: events, refinements, unresolved, near_tangent, number of comparisons,
largest binary64 error and largest double-double error. The 10^6 synthetic probes were not rerun.
Commands with the final source are below. The 13-pool probe takes about 1 min, the Antoine probe about 3 min, and each
synthetic line under 1.5 min. For the 10^6 probes, use `1000000` as the N list, as for v7i. In the v7i record the 10^6
diagnostic build took 95 s (cDFT-derived) and 265 s (NIST-derived).

```
python -B code/checks/filter_probe.py code/collapse_cpp/libcindex_diag.so out/filter_probe.json v7k=code/collapse_cpp/libcindex.so
python -B code/checks/filter_probe_synth.py code/collapse_cpp/libcindex_diag.so out/fprobe_synth_nist.json  synth nist  CO2/CH4 298    10000,100000 991
python -B code/checks/filter_probe_synth.py code/collapse_cpp/libcindex_diag.so out/fprobe_synth_cdftd.json synth cdftd CH4/N2  298.15 10000,100000 991
python -B code/checks/filter_probe_synth.py code/collapse_cpp/libcindex_diag.so out/fprobe_antoine.json antoine 4242 2 0:18
```

## Code versions

All code here is the version that produced the frozen confirmatory results. The protocol was frozen on 2026-11-28 at
03:07:07Z. The confirmatory launch log hashed every source, library and wrapper of the index, operator, harnesses and Antoine test; the
sources matched those hashes until 2026-12-04, when the comments and docstrings of 33 files (14 under `code/`, 19 under
`paper/scripts/`) were edited for this public release to remove internal process tags (tool and review-round labels). No
code changed: the Python syntax trees are identical once docstrings are blanked, the C++ token streams are identical, and
the rebuilt libraries keep the hashes below. `notes/comment_edits_20261204.tsv` lists each edited file with its sha256 before
and after; the earlier versions are at commit 63fcff6 of this repository. The hashes below, and those in the gate logs under
`results/window/logs/gates_v11/`, are the ones recorded before the edits (`cindex.cpp` and `wop.cpp` are among the edited files).
- Index `cindex.cpp` v7k: sha256 `84b4cef5b45e...`, library `4a8fdff5fa6a...`.
- Operator `wop.cpp` v5: `ca2e7ad0d914...`, library `42edc006744f...`.
- 2D oracle: `driver.py` `13206feec0a9...`, `ocore.py` `4fa6c9ef045e...`, `xing.py` `25ccf838a462...`,
  `arr.py` `1a24d66743bb...`.
- G5 runner `run_g5.py`: `0b7a48b3a3e3...`.

The project folder also holds earlier index, operator and harness versions (`*_v1_*` to `*_v7j_*`) and alternative engine builds;
they are left out. The deliberate exceptions and the edited files are:

- `code/collapse_cpp/cindex_v2_firstz.cpp`: the archived first-z index. `test_cpp_hazard.py` compiles it as the positive control of
  the hazard family (protocol gate G7); it fails 192 of 426 cases (`checks.tex`).
- `code/collapse_cpp/cindex_v5_zcapge.cpp`: the index before the strict alive-test fix, positive control of fixture Z (12 of 168
  cases fail). These two produce the control numbers in `checks.tex`, so they must differ from the final version.
- `results/window/v7k/hash_regress_v7j_v7k.json`: the two `path` fields held absolute library paths on the original host.
  They now hold `code/collapse_cpp/libcindex_v7j.so` and `code/collapse_cpp/libcindex_v7k.so`; nothing else changed
  (sha256 `14c6e953235a...` before, `a5abca471de5...` after). `make_filter_macros.py` reads only `all_identical` and `pools`.
- `code/oracle2d/driver.py` and `ocore.py` differ from the frozen files in one line each, plus a comment line saying so. The frozen files set the project root
  to an absolute path on the original host; here it is derived from the file location. Nothing else changed. The frozen
  sha256 values are given above; the files here hash to `69c1036985b9...` and `65c831974ae0...`.

The floating-point filter probes in `results/window/v7h|v7i|v7j/` were taken with FILT_DIAG builds of index versions v7h,
v7i and v7j. Those sources are not included. The later versions changed the following:
- v7h to v7i: an identical-from test for Antoine rows whose coefficients agree. PWL index arrays are bit-identical on all
  13 pools.
- v7i to v7j: a closed form for rows whose two tables are identical, and a termination guard. Index arrays are
  bit-identical on 12 of 13 pools; on NIST CO2/N2 the label sets are identical.
- v7j to v7k: a thread-CPU clock. Index arrays are bit-identical on all 13 pools
  (`results/window/v7k/hash_regress_v7j_v7k.json`, asserted by `make_filter_macros.py`).

The final source reproduces the probe values; see "Floating-point filter probes" above for what was rerun.

## Notes

- `results/window/logs/gates_v11/` holds the eight gate-run outputs that `make_checks_macros.py` parses. They are the only
  log files in this folder.
- `make_protocol_macros.py` asserts constants against `notes/PROTOCOL_window_v1.md`, and `run_g5.py` checks the freeze line
  in `notes/PLAN.md`. The protocol file is the frozen one, unchanged (sha256
  `b2e5974eac70ee6e6f3e0eefead534db033c82ddcded5f3040dd9e9017ced799`, freeze line dated 2026-11-28T03:07:07Z). Other dated
  "PLAN" references in code comments point to entries of the full project log, which is not included.
- `code/baselines/ruptura_finite_pwl.hpp` is adapted from RUPTURA (MIT; notice in `code/baselines/RUPTURA_LICENSE.md`,
  provenance in `UPSTREAM_PROVENANCE.md`) and is compiled into the exact engine.

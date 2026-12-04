# Confirmatory protocol: exact window top-k on binary equilibrium rankings (v1)

Status: written 2026-11-27 after the throwaway pilot (seed 777), revised before the freeze as logged in notes/PLAN.md. It is
frozen by the line `FROZEN <date -u> sha256=<sha256 of this whole file>` in notes/PLAN.md. No confirmatory window (seed below) is drawn
or run before that line exists. Any later change is logged as an amendment with its reason, and the frozen text stays intact.

## 1. Claims, alternative explanations, and the experiment that excludes each

| # | Claim (what the paper will say if supported) | Alternative a reviewer will raise | Experiment that excludes it |
|---|---|---|---|
| C1 | The operator returns exactly the generic answers of (W, k): the top-k sets attained on regions of positive area. It returns an interior witness for each, under the stated binary64 resolution (events merged within 4e-13 relative in z, regions below 1e-12 of area(Q) dropped). Curve comparisons at a common abscissa are decided in binary64 when \|ln v_i − ln v_j\| > 1e-11 and otherwise re-evaluated in double-double arithmetic (about 106-bit; agrees with a binary128 evaluation to ≤ 2.2e-26) from the same table data (floating-point filter). Segment integrals are evaluated in a cancellation-free form (π = Π_k + q_k L + s p_k (e^L − 1 − L), L = ln(p/p_k)). Largest binary64 error of the difference over every comparison of every build, against binary128: 1.9e-14 on the 13 pools, ≤ 5.0e-14 on synthetic pools of 1e4 to 1e6 rows, ≤ 1.2e-14 on 18 Antoine rosters (an empirical bound, not a proof); on the joint Henry prefix v_j is evaluated in closed form, so rows with equal Henry ratios tie exactly and are ordered by ID; a row whose two tables are identical has v_j(z) = z exactly and is evaluated so (NIST CO2/N2 row 85; no pool has a row whose tables are truncated copies of each other), so it ties exactly with other v = z rows. | Tests and operator share code or assumptions. The pools happen to avoid hard cases. | (a) Independent exact-rational oracle (Fraction geometry, high-precision roots, constructed hard cases). It is written by an agent that never read the operator. (b) Independent 2D tie/support-arrangement oracle on real PWL pools, sharing no code with index or operator, on every tractable confirmatory window. (c) Exact engine evaluated at every witness. (d) Regression fixtures that fail on v2 and pass now. |
| C2 | Sampling the window misses answers. At the operator's own cost, lattices and adaptive refinement miss answer sets; we report how often they also miss possible winners or falsely certify certain winners. | The misses are only combinations, so no harm is done. | Report missed sets, PW false negatives and CW false positives separately. Claim material-level misses only where they are measured. |
| C3 | A reusable global index pays off over an exact per-window computation after Q* windows. | The per-window baseline is handicapped. | The baseline uses the same certified sweep code, restricted to its sound shortlist and reachable z range, with K = k. It gets the best of Gc 8/32/128 per window and is charged only that work. We state where it wins (Q = 1). |
| C4 | Cost is governed by support lines, faces and visited slabs, not by N. | The synthetic scaling rows are unrealistic. | Scaling generator from real row pairs. Compare synthetic vs real events and relevant caps per row at equal N. |
| C5 | Limits are stated: two-sided support, k > N, truncated tables. | The method is oversold. | Antoine stress test (Section 8). The k ≤ N rule. CRAFTED/hMOF only as a truncation diagnostic, with no speed claims. |

## 2. Workloads

- **Primary (owner decision): the seven NIST experimental pools.** Data: `nist.json` (CO2 families) and `nist_multi.json`, artifact filter of `wcore.load_pool`. Final N per pool:
  - CO2/CH4 298 K: 352
  - CO2/N2 298 K: 290
  - CO2/CH4 273 K: 241
  - CH4/N2 298 K: 178
  - CH4/N2 273 K: 72
  - C2H6/C2H4 298 K: 47
  - C3H6/C3H8 298 K: 36

  That is five pools at 298 K and two at 273 K. Gas orientation is as stored. Reversed orientations never count as extra families.
- **Primary (owner decision): Granderath cDFT CH4/N2 at 298.15 K, deduplicated to 3,999 parent refcodes.** Priority ASR > FSR > ION, then id; declared at PLAN 14:31Z. Report the low-uptake sieve stratum separately. The all-ID pool (4,616) appears only in a sensitivity column.
- **Extra (rule-selected; not part of the owner's primary set):** every further unordered NIST family with at least 30 pairs at 298 K: CO2/H2 (78), CH4/H2 (63), N2/O2 (33), C3H8/CH4 (31).
- **Scaling:** `code/collapse/scaling.py` from NIST CO2/CH4 and cdftd, N ∈ {N_source (352 / 3,999), 1e3, 3e3, 1e4, 3e4, 1e5, 3e5, 1e6}, confirmatory seed 20261130 (synthetic at N_source vs the real pool = realism check of C4) (the
  seed-2026 runs started before this freeze are the pilot and are not reported). Descriptive only: build seconds, events, relevant
  caps, bytes, per-window operator time and sweep time vs N on the 9 fixed shape windows (design seed 4242), plus the gates.
- **Antoine stress test:** Section 8.

## 3. Windows

- **Domain:** log P over [ln 0.01, ln 10] (bar); y (mole fraction of component a) over [0.01, 0.99], linear.
- **Design:**
  - width fraction of the log P range ∈ {0.05, 0.20, 0.60};
  - height fraction of the y range ∈ {0.05, 0.20, 0.60};
  - all 9 combinations × 8 lower-left corners, drawn uniformly over the feasible corner set;
  - 72 windows per pool, generated by `window_cmp.design("grid:<seed>:8")`.
- **Confirmatory seed:** 20261128. Never used before freezing. The pilot seed 777 is excluded.
- **Named anchors (exploratory, reported separately):** near, far, feed, onebar (wcore.WINDOWS).

## 4. k, index and operator parameters

- k ∈ {1, 10, 50}, restricted to k ≤ N. C2H6/C2H4 and C3H6/C3H8 therefore get k = 1 and 10 only.
- **Global index:** C++ `cindex.cpp` (frozen: source sha12 84b4cef5b45e, `libcindex.so` 4a8fdff5fa6a built with `g++ -O3 -march=native -shared -fPIC ... -lquadmath`, reproducible bit for bit), sha12 recorded at the run. Parameters:
  - K = 50, Gc = 128, tol = 1e-13;
  - zmin = 1e-7, zmax = 1.0001 · max_j U_j;
  - caps from the converged inverse.
- **Operator:** C++ `wop.cpp` (v5 = v4 plus the thread-CPU clock of Section 9; v4: v3 labels and witnesses, bit-identical on 156 regression cases, plus exact per-answer areas in
  f-space and in (ln P, y), resolution flags and per-face label counts; frozen: `wop.cpp` ca2e7ad0d914, `libwop.so` 42edc006744f, built with `g++ -O3 -march=native -std=c++17 -shared -fPIC`, reproducible bit for bit), sha12 recorded. Parameters: eps = 1e-12 (vertex on
  line), area_rel = 1e-12 (per piece). It is timed WITH areas (its full output); the per-window sweep also returns areas.

## 5. Comparators (all on the same host, same pool tables)

- **sweep:** exact per-window baseline without a global index, as in C3.
- **ilat_n:** lattice of n × n index point queries in (log P, y), n ∈ {3, 5, 9, 17, 33, 65, 129, 257}.
  - Charged only the C++ point-query core time, which favours the sampler.
  - Underfill rosters come from the R_k support test.
- **elat_n:** exact-engine lattice (the status quo with no index), n = 33 on all pools and n = 129 on the NIST pools (timed once),
  cold solves (warm starts were measured before the freeze and are not faster: cold/warm time 0.91–1.00, identical labels).
- **adapt_D:** corner-plus-centre adaptive quadtree on index points, D ∈ {4, 6, 8}.
  - A cell stops when its 5 probes agree.
  - Charged only point-query core time.
- **ilat_tm (primary sampler):** the index lattice with n* = max(2, ⌊√(t_op / c)⌋), c = per-point C++ core cost of the same
  window's 257² lattice (median of 3), t_op = the operator's core time (with areas). **adapt_tm:** level-order corner-plus-centre refinement without a depth limit, stopped at
  the same probe budget n². Both are charged only C++ point-query core time.
- **centre:** one point query at the window centre.
- **frozen-cutoff model, descriptive:** the cutoff is frozen at the window centre's z_k and answers change only through support
  (supported short rows win, larger caps first; the rest are filled by v_j(z_c) at the frozen cutoff), evaluated on a 129²
  lattice. Reported as *frozen-cutoff agreement* only; it is NOT read causally (GPT r6: it can miss a label with zero crossings).
  The direct test of cutoff-driven change is E8.
- **hyb2 / ftvw (ICDE certifiers):** only after their inverse is switched to the converged one. They are reported on the named anchors, as certified-area fraction vs depth.
- **2D tie/support arrangement (independent oracle):** on the subset fixed in Section 7a; a correctness gate and a cost reference.

## 6. Metrics and primary endpoints (per pool and k; windows are the unit)

Per window × k:
- exact operator: |A| (answer sets), underfill sets, |PW|, |CW|, lines, faces, predicates, core µs;
- sweep: equality and seconds;
- each sampler: answers found, missing sets, PW false negatives, CW false positives, seconds.

Time-matched samplers: ilat_tm and adapt_tm (Section 5). The coarse-ladder matches (largest n in NL, largest D) are kept as
secondary rows. Missed answers are also measured by their exact (ln P, y) area as a fraction of the window.

Endpoints:

| ID | Endpoint |
|---|---|
| E1 | Fraction of windows where ilat_tm misses ≥ 1 answer set; also the pooled share of answer sets missed (Σ missed / Σ |A|). |
| E1b | Missed area: per window the total and the largest (ln P, y) area of answers ilat_tm misses (median, p90, max). |
| E2 | Fraction of windows where ilat_tm has ≥ 1 PW false negative. |
| E3 | Fraction of windows where ilat_tm has ≥ 1 CW false positive. |
| E4 | E1–E3 for adapt_tm, ilat_129 and elat_33 (fixed-budget status quo). |
| E5 | Reuse (t_sweep = the sweep's C++ sub-index build + its operator core time; its Python pre-step is reported, not charged): cumulative break-even q* = the first q with Σ_{i≤q} (t_sweep,i − t_op,i) ≥ B_I over the windows of one k in a seeded order (seed 20261128), "never" if not reached; also B_I / mean saving; per-window Q* medians kept as secondary. Index bytes and peak build RSS reported. |
| E6 | Operator core time (with areas): median and p95; lines, faces, pieces, predicates. |
| E7 | Descriptive: frozen-cutoff agreement (share of exact answer sets the frozen-cutoff model reproduces; its PW false negatives). |
| E9 | Cost to completeness: the smallest ladder n (NL) whose lattice finds every exact answer set ("not by 257" otherwise), and that lattice's time / t_op (median, p90). |
| E10 | Descriptive (untimed), effect of T2: support lines crossing W and faces of their arrangement inside W (1 + s + interior intersections) for the R_k lines versus for every row supported somewhere in W; median and p90 of the face ratio per pool × k. |
| E8 | Descriptive, cutoff-driven change under fixed support: fraction of windows with a support face that holds ≥ 2 answers, the (ln P, y) area of such faces, and the share of answers that occur in them. |

Uncertainty: per-pool fractions with Wilson 95% intervals (windows as units); pooled over pools only as a descriptive median.

## 7. Correctness gates (must all be zero; any non-zero value is reported with its cause and blocks the corresponding claim)

| ID | Gate |
|---|---|
| G1 | Engine witness failures, over all labels of all confirmatory windows. |
| G2 | Sweep ≠ exact, over all windows × k. |
| G3 | Range counters: below_zmin, beyond, and build near_tangent and unresolved. A width-tol order check within 1e-9 (relative) of an exact tie of the pair (rows coinciding up to a shared knot) is counted as tie_junction instead of near_tangent and is reported, not gated (NIST CH4/H2 298: 4 before the freeze; binary128 D keeps one sign through each). Antoine rows with equal coefficients and different validity limits coincide identically from max(L_i, L_j); the crossing search skips such intervals (before this, 1-20 unresolved per Antoine roster). The kinetic sweep stops a coarse cell after 10^6 + 50 n^2 swaps (n = rows in the cell's list) and counts it as unresolved (swap_guard; never reached before the freeze after the identical-table closed form, without which a sweep sub-index on NIST CO2/N2 chased double-double noise between two v = z rows without end). The per-window sweep's sub-index counters are recorded: a window whose sweep sub-index has unresolved > 0 counts here and is excluded from E5 (count reported). |
| G4 | Rational-oracle missing, plus extra-not-true-at-witness, plus witness failures: both builds, with the Python operator and with the compiled operator (`--op cpp`), on the frozen libraries. |
| G5 | 2D-oracle missing, plus witness failures, on the windows selected by the rule fixed at the freeze (Section 7a). |
| G6 | Antoine: witness failures in (b) and disagreements in (d) that are not within resolution, over all confirmatory windows (within-resolution mismatches of (b) and (d) are reported, not gated). |
| G7 | C++ index hazard family (`code/collapse/test_cpp_hazard.py`, current library): missing and witness failures; the archived first-z library must fail (positive control). Fixture Z (`code/collapse/test_fixture_zcap.py`, caps exactly on coarse-cell boundaries): 0 failing on the current library; the pre-fix library (`cindex_v5_zcapge.cpp`) fails (positive control). Fixture T (`code/collapse/test_fixture_ties.py`, rows tied on a shared-first-point Henry prefix, shared and staggered variants, and the identab variant with two identical-table rows): 0 failing on the current library; the library without the filter (`cindex_v7_henry.cpp`) fails on the shared and staggered variants (positive control; FAIL lines in its log, because it then does not finish identab within 300 s and writes no JSON), and the library without the identical-table closed form (v7i) does not finish identab within 300 s (positive control). |
| G8 | Resolution and coverage, every confirmatory window × k: ambiguous support tests = 0, and the answer areas plus dropped tiny pieces sum to the window area within 1e-8 (relative; largest gap seen before the freeze 1.6e-10); point-query RANGE statuses = 0. Fixtures `code/collapse/test_fixtures_r6.py` must pass (the narrow-window case must be flagged, never silently incomplete). |

## 7a. G5 subset (fixed before any confirmatory run)

For each of the 8 primary pools and each k of that pool: the 9 windows obtained by taking, for each of the 9 shapes, the corner
index c = rng.integers(8) drawn in shape order with `numpy.random.default_rng(20261131)` (one draw per (pool, k, shape), pools
in the Section 2 order, then k ascending). Oracle mode tight, per-case deadline 1200 s of process CPU time. Reported: attempted, completed, timed
out; missing, extra (not true at its witness) and witness failures over completed cases; per-answer f-space area differences.
A timed-out case is neither a pass nor a failure and is listed.
Oracle parameters (the driver defaults): CMAX 40, LMAX 24, n0 8, DMAX 16, seed 1000 + k; per-case deadline 1200 s of process CPU
time (ITIMER_PROF; `phase_oracle(..., clock="cpu")`, added by the orchestrator before the freeze so that host contention cannot
time a case out; the oracle logic is unchanged; ITIMER_PROF sums all threads, so G5 jobs run with OMP_NUM_THREADS =
OPENBLAS_NUM_THREADS = MKL_NUM_THREADS = 1); jobs on
cores 0-15 while conf1 runs on cores 16-31. Oracle code (sha256, first 12): driver.py 13206feec0a9 (2d619aaebbf9 before the
deadline-clock argument), ocore.py 4fa6c9ef045e,
xing.py 25ccf838a462, arr.py 1a24d66743bb; runner code/oracle2d_g5/run_g5.py 0b7a48b3a3e3. Before the freeze this oracle
found 0 missing / 0 extra / 0 witness failures on the 59 compared development cases of 5 pools (results/oracle2d/summary.json; 7,429 answers) and the cdftd
far k 50 window was intractable at these limits (41% of the area covered in 2400 s), so timeouts are expected on the largest
cdftd cases.

## 8. Antoine stress test (two-sided support; never a screening claim)

**Data:** chemicals 1.5.2 Landolt Antoine table (sha256 b2933c604d56…), cleaned as recorded in PLAN 11:36Z (validity rule plus
Tmin > 1 K, end pressures in [1e-2, 1e8] Pa): 5,804 compounds, 8,272,348 pairs with joint range ≥ 10 K; component a = lower vapour
pressure at the joint-range midpoint (DP-1). Ranking = dew-point liquid fraction x_a descending = root z = p_a(T*) ascending.

**Windows:** the Section 3 design on the DP-1 pressure window (0.017–1.70 bar, log P) and y ∈ [0.01, 0.99]; 18 windows = 9 shapes x
2 corners, seed 20261129; k = 1/10/50; lattice n = 33. Code `code/antoine/antoine_stress.py`, index `AntoineIndex` (cindex.cpp,
AntCurves). Pilot seed 778 is excluded.

**Row classes per window (exact at the four vertices, since each support set is a strip between two lines):** nowhere supported;
roster = lower-supported throughout W and supported somewhere (its upper support line may cross W: the one-sided case, covered by
the theory); lower-crossing = the lower support line crosses W (outside the one-sided theory).

| Item | Measured |
|---|---|
| (a) | Filter time over all 8.27M pairs, peak RSS, counts: throughout, nowhere, roster, roster rows whose upper line crosses W, lower-crossing. |
| (b) | Roster index (K = 50): build seconds, events, caps, near-tangent, unresolved; operator labels, core µs, lines, faces for k = 1/10/50. Witness check of ≤ 200 labels per k: exact top-k at the witness over the supported roster under the index's (root, local id) order (roots by bisection in T). A mismatch whose k-th and (k+1)-th roots differ by ≤ 1e-10 relative is reported as *within resolution* (duplicated or near-duplicated Antoine curves), otherwise as a *failure*. min_gap is reported. |
| (c) | On the 33² lattice: the fraction of points where a lower-crossing pair, supported at the point, has a root below the roster's k-th root (it would enter the two-sided top-k), and the number of distinct such rows. Candidates are pre-filtered soundly (max(L_j, root_j(f_lo)) < k-th roster root at f_hi). |
| (d) | At 3 lattice points per window and k: the compound-cached exact full scan over all supported pairs (seconds per point) and its agreement with the (c) path, both under the (root, ID) order: rows tied at the k-th root (identical Antoine rows, from compounds that share (A, B, C) under different CAS numbers: 35 groups, 90 of 5,804 compounds) are resolved by ID; the scan's untied count is recorded. A disagreement whose swapped rows all have roots within 1e-10 (relative) of the scan's k-th root is reported as *within resolution*, as in (b). |

**Reading:** (b) is the exact one-sided claim on a roster of millions of rows; (c) is the measured scope limit of two-sided
support (no exact two-sided window claim is made); (d) is the per-point cost of the exact scan without an index.

## 9. Timing environment

- The host is shared (32 cores, load average ~17 at the pilot; 210-254 on 2026-11-28 00:20-01:00 UTC, when another session's
  multi-threaded jobs floated over all cores; ~4 at 01:13 UTC after those jobs ended; the load at the freeze and at the launch
  is recorded in PLAN and in results/conf1/RUN.log). Each pool runs as one single-threaded process pinned with `taskset -c` to its own core; pools run
  concurrently on distinct cores. Every reported time (operator core, index lattices, adaptive, centre, sweep for each Gc, global
  build) is the median of 3 repeats (`WCMP_REPS=3`); labels of the repeats must agree. The engine lattices are timed once.
  Affinity and load average are recorded in each output header.
- Clock: every reported time is the per-thread CPU time of that single-threaded process (C++ `clock_gettime(CLOCK_THREAD_CPUTIME_ID)`
  inside `wop_run2` and `ci_point_t2`; Python `time.thread_time()` around the global and sub-index builds, the sweep pre-step and
  the engine lattices; the engine runs in-process), so time-slicing by other tenants does not enter it. In the window
  comparison and the scaling outputs wall time is recorded beside each (`us_wall`, `seconds_wall`, `build_wall`) as a
  contamination flag; the Antoine test records CPU time only, with affinity and load average in its header. Before the freeze:
  one CPU-clock read costs 0.22 µs and two consecutive reads differ by 0.27 µs, so a one-point query (1.19 µs CPU, 1.53 µs wall)
  carries a clock floor of ~20% and a five-point call (2.75 µs) ~10%: the centre and adaptive times are upper bounds by about
  that much. The per-point cost c of ilat_tm comes from the 66,049-point lattice (CPU / wall = 1.000), where the floor is
  negligible. Topology (lscpu): 2 sockets x 16 cores, 1 thread per core (no SMT); NUMA node 0 = cores 0-15, node 1 = cores
  16-31, ~128 GB each. conf1 runs on node 1 and the G5 oracle on node 0. Memory is not bound, so an allocation beyond node 1's
  free memory falls back to node 0 (the two 1e6 scaling jobs peaked at 36.6 and 46.6 GB in the throwaway rehearsal; node 1
  had 103 GB free before the freeze). Shared last-level cache and memory bandwidth among the processes on one socket are not
  removed by this clock.
- Operator and index point queries are both timed inside C++ (`wop_run2`, `ci_point_t2`; thread CPU and wall), so the time-matched sampler is charged the
  same way as the operator. The global build is timed around its C++ call. The sweep is charged its C++ sub-index build and its
  operator core time only; its Python pre-step (shortlist and one exact solve at the upper corner over all N rows, e.g. ~30 ms on
  cDFT) is recorded but not charged, which favours the sweep.
- Scaling (Section 2) and the Antoine test (Section 8) are timed once per item (descriptive, not endpoints), with the same clock.

## 10. Pre-declared readings

- **If E2 = E3 = 0 on every pool and k:** the paper claims completeness, witnesses and the answer map at the cost of an n*² lattice. It says that on these workloads equal-cost sampling recovers all possible and certain winners while missing E1 of the answer sets. The value claimed is certification and the map, not material discovery.
- **If E2 or E3 > 0 somewhere:** report the fractions with intervals, and state that equal-cost sampling can miss possible winners or falsely certify certain ones in those pools.
- **If the median Q* > 100 at every k:** the paper states that the global index is for repeated-window workloads, and recommends the per-window sweep for single windows.
- **Any non-zero gate:** fix, rerun everything affected, log an amendment. A claim whose gate is non-zero at submission is withdrawn.

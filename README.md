<div align="center">

# Exact Window Top-k Queries over Implicit Equilibrium Rankings with Finite Support

<p><a href="mailto:zijia.wang@said.oxford.edu">Zijia Wang</a><sup>1</sup>, <a href="mailto:haoliang.hong@eng.ox.ac.uk">Haoliang Hong</a><sup>1</sup>, <a href="mailto:lixuhui25@mails.ucas.ac.cn">Xuhui Li</a><sup>2</sup>, <a href="mailto:j.bai22@imperial.ac.uk">Jingyang Bai</a><sup>3</sup>, <a href="mailto:binjian.nie@eng.ox.ac.uk">Binjian Nie</a><sup>1,∗</sup></p>

<sup>1</sup>University of Oxford, United Kingdom · <sup>2</sup>University of Chinese Academy of Sciences, China · <sup>3</sup>Imperial College London, United Kingdom

<sup>∗</sup>Corresponding author: [binjian.nie@eng.ox.ac.uk](mailto:binjian.nie@eng.ox.ac.uk)

[Preprint](docs/assets/paper.pdf) · [Supplementary material](docs/assets/supplementary.pdf) · [Project page](https://oliverdou776.github.io/Transporting-Root-Evidence-for-Repeated-Adsorption-Ranking/) · [Code and data](tkde/) · [Earlier manuscript](#earlier-manuscript) · [BibTeX](#citation)

</div>

> This work has been submitted to the IEEE for possible publication. Copyright may be transferred without notice, after which this version may no longer be accessible.

**For binary mixtures under one-sided table support, we compute every positive-area top-*k* set across a continuous window of operating pressure and feed composition, returning each answer's area, an interior witness, and the window's possible and certain winners.**

<p align="center"><img src="docs/assets/fig1.png" alt="Figure 1 of the paper: (a) winner map over one real window where sixteen materials each rank first on some region, equal-cost lattice dots, and thin missed strips for materials 63 and 60; (b) zoom into both missed strips passing between lattice points; (c) windows missing an answer of the binary64 operator's map holding at least 0.1% of the (ln P, y) window against median paired cost relative to that operator per k, with hollow markers for the index-free grid of exact solves." width="900"></p>

**Figure 1.** In one real window, sixteen materials each rank first on some region, and a lattice budgeted from the operator's CPU time never sees two of them (materials 63 and 60). Their regions are thin strips passing between its points, each no larger than about one lattice cell in area. Panel (a) maps winners, lattice dots, and missed strips; (b) zooms into both. Panel (c) plots windows missing an answer of the binary64 operator's map holding at least 0.1% of the (ln *P*, *y*) window against median paired cost relative to that operator per *k* (hollow: index-free grid of exact solves).

## Abstract

Adsorption screening databases rank candidate materials by equilibrium separation scores that vary continuously with operating pressure and feed composition. Engineering decisions span a continuous operating window, yet each material's score is the implicit root of a nonlinear equilibrium equation over measured tables with finite pressure caps, placing window queries beyond linear-weight indexes and leaving point grids without completeness guarantees. For binary mixtures under one-sided table support, equilibrium ranking at any feed reduces to threshold selection on a single query-independent family of strictly increasing one-dimensional curves, where only caps ranked within the top *k* at their own endpoint can alter cutoffs or underfill. Pairing a shallow-level kinetic index with a support-arrangement window operator, or an index-free per-window plan for isolated queries, computes every positive-area top-*k* set with its area, witness, and possible and certain winners in real arithmetic given exact event primitives, while our binary64 prototype reports the window share it discards. On seven experimental isotherm pools and a simulated database, a lattice of point evaluations budgeted from the operator's CPU time misses an answer covering at least 0.1% of the window in up to 11% of windows. At the first successful density of our tested ladder, known only in hindsight, lattices finding every such answer have median paired runtime ratios up to 97 relative to the operator, whereas the operator finishes in milliseconds. On a Raoult dew-point stress test across millions of compound pairs, the operator records no witness failure, matches full scans at every probed feed on lower-supported rosters, and marks the two-sided support boundary.

## Main results

Given *N* one-sided rows, a compact convex feed polygon *Q*, and *k*, pairing a shallow-level kinetic index with a support-arrangement window operator, or running an index-free per-window plan for isolated queries, partitions *Q* into regions of constant top-*k* answer.

- **Window query and completeness.** The window top-*k* query returns every top-*k* set that holds on a region of positive area, with an interior witness and the region's area, plus possible winners (union of all answers) and certain winners (intersection). Explicit reporting can require quadratically many labels in the number of support lines crossing the window, and a bounded number of point probes can miss a positive-area label.
- **Correctness and verification.** The global-index operator and the per-window plan return the same label sets on all 2,520 adsorption queries, and every witness our window operator returns passes an independent equilibrium re-solve. An exact rational oracle over 1,145 cases in 7 families finds zero witness failures and zero unpredicted discrepancies; over 8,456 answers in 191 cases, the operator's per-answer feed-space areas match the oracle's within 8.6 × 10⁻¹³ of area(*Q*).
- **Point sampling.** At *k* = 1, 10, 50, equal-cost lattices of index point probes miss an answer covering at least 0.1% of the (ln *P*, *y*) window in 5%, 11%, and 9% of primary windows, while the index-free 33 × 33 grid of exact solves misses such an answer in 1%, 19%, and 48% of windows. At the first successful density of the tested ladder, known only in hindsight, lattices finding every answer covering at least 0.1% of the window have median paired runtime ratios of 21, 97, and 16 relative to the operator.
- **Support-line pruning.** Relative to arranging all *N* support lines crossing *Q*, *R*<sub>*k*</sub> pruning cuts arrangement faces by median factors of 41.3, 5.7, and 1.5 at *k* = 1, 10, 50.
- **Scale.** On synthetic pools scaled to 1,000,000 materials, index size and build time grow sublinearly in pool size while window queries remain in milliseconds, repaying index construction after 2 to 3 windows.
- **Raoult stress test.** Across 8,272,348 compound pairs from 5,804 compounds over 18 windows, the lower-supported roster has a median 3.7 million rows, builds in a median 8 s, and answers window queries in medians of 5.7, 7.9, and 28.7 ms (*k* = 1, 10, 50). Verification logs 0 witness failures over 8,968 checks and matches full scans at all 162 of 162 probed feeds.

<p align="center"><img src="docs/assets/fig2.png" alt="Figure 2 of the paper" width="760"></p>

**Figure 2.** A row's root is where its curve *v*<sub>*j*</sub> meets the feed curve *φ*<sub>*f*</sub>, so the top *k* are rows on or above *φ*<sub>*f*</sub> at cutoff *z*<sub>*k*</sub>, while gray curves ending below *φ*<sub>*f*</sub> have no root. Panel (a) marks caps *U*<sub>*j*</sub> (filled dots) and roots *Z*<sub>*j*</sub> (open circles), and panel (b) zooms around *z*₃: rows 1 and 2 cross left of *z*₃, row 3 crosses at *z*₃, and row 7 right.

<p align="center"><img src="docs/assets/fig3.png" alt="Figure 3 of the paper" width="760"></p>

**Figure 3.** Along the shared axis *z*, the index stores the curve order on each slab between events. The window operator maps each relevant cap to a support line and each slab event to a strip boundary in feed space, labeling every piece with one top-*k* answer and an interior witness. Panel (a) shows two curves (*k* = 1), cap and crossing events, and slab lists; panel (b) partitions *Q* into blue {1}, ochre {2}, and hatched underfill regions with witness dots.

<p align="center"><img src="docs/assets/fig4.png" alt="Figure 4 of the paper" width="760"></p>

**Figure 4.** Index build time grows sublinearly in *N* and window-operator time stays in milliseconds, whereas at 1,000,000 materials the per-window plan (fixed *G*<sub>*c*</sub> = 32, shortlist step charged) takes 12 to 27 s per window, so the index repays its build after 2 to 3 windows. On experimental-derived (solid) and simulated-derived (dashed, from 1,000 materials) synthetic pools, (a) plots build time and largest-size event counts and (b) compares window time per *k*.

## Scope and limitations

The theory covers binary mixtures under one-sided table support: the partition is exact in real arithmetic given exact event primitives, while the binary64 prototype reports the window share it discards. Each plan marks a query RESOLVED when its own diagnostics pass and INCOMPLETE otherwise; RESOLVED means these diagnostics passed and is not a certificate, whereas an INCOMPLETE result gives no soundness guarantee for its returned labels, PW, or CW (on the additional pools, 504 of 720 global-index and 664 per-window queries are RESOLVED). Lower-crossing rows with two-sided support fall outside the one-sided theorems, and in the Raoult stress test such excluded rows enter the two-sided top-*k* at a median 11%, 51%, and 94% of lattice points (*k* = 1, 10, 50). Pools in which many more materials stay competitive within a coarse cell would raise build and query cost. The stress test evaluates scope and scale only, with no separation screening claim, and all scores are equilibrium scores rather than process performance.

## Code and data

The folder [`tkde/`](tkde/) holds the C++ index and window operator sources, the Python experiment code, the processed cDFT pool, the scripts that rebuild the NIST pools from their public source, the result records, and the scripts that regenerate every number and figure in the paper; [`tkde/README.md`](tkde/README.md) gives the commands.

```bash
git clone https://github.com/OliverDOU776/Transporting-Root-Evidence-for-Repeated-Adsorption-Ranking.git
cd Transporting-Root-Evidence-for-Repeated-Adsorption-Ranking/tkde
python -m pip install -r requirements.txt
make                    # C++ index, window operator and exact engine
bash fetch_data.sh      # rebuild the NIST pools from the public ISODB snapshot
mkdir -p out
python -B code/collapse/test_oracle_rational.py dense --op cpp --out out/g4_dense_cpp.json
```

## Earlier manuscript

An earlier, different manuscript from the same project, "Transporting Root Evidence for Repeated Adsorption Ranking", remains available as a [PDF](docs/assets/earlier-version.pdf), with its Python package (`src/`, `examples/`, `evidence/`), its [README](earlier_version/README.md) and its [interactive explorer](https://oliverdou776.github.io/Transporting-Root-Evidence-for-Repeated-Adsorption-Ranking/explorer/).

## Citation

```bibtex
@misc{wang2026window,
  title  = {Exact Window Top-k Queries over Implicit Equilibrium Rankings with Finite Support},
  author = {Wang, Zijia and Hong, Haoliang and Li, Xuhui and Bai, Jingyang and Nie, Binjian},
  year   = {2026},
  note   = {Preprint},
  url    = {https://oliverdou776.github.io/Transporting-Root-Evidence-for-Repeated-Adsorption-Ranking/}
}
```

See [NOTICE.md](NOTICE.md) for attribution and data licences.

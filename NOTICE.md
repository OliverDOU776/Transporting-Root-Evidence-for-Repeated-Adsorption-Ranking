# Attribution and licensing scope

Project software and website: Copyright 2026 Zijia Wang.
Manuscript authors: Zijia Wang, Haoliang Hong, Xuhui Li, Jingyang Bai, and Binjian Nie.
This release does not declare a blanket license for the project-authored
source, paper or results. Making the repository public does not change the
upstream terms below.

## TKDE paper release (`tkde/`)

- **cDFT pool.** `tkde/data/processed_granderath/cdft_ch4n2.json` is derived from
  M. Granderath, P. Rehner, J. Gross, V. Dufour-Décieux and A. Bardow, "Data for
  process-level screening of metal-organic frameworks for adsorption separation
  using 3D classical density functional theory", Zenodo, DOI
  10.5281/zenodo.21132903, licensed under Creative Commons Attribution 4.0
  International (CC BY 4.0). It is redistributed under that licence; the
  changes made to the original data are listed in `tkde/README.md` (Data).
- **NIST ISODB pools.** The NIST/ARPA-E Database of Novel and Emerging Adsorbent
  Materials (DOI 10.18434/t43882) carries no redistribution licence that we could
  find, and its isotherms are digitized from third-party articles. The processed
  NIST pools are therefore not included; `tkde/fetch_data.sh` rebuilds them from
  the public snapshot. The included result records, inventories and figure data
  contain identifiers, counts, areas, timings and derived curves, not isotherm
  tables.
- **Antoine constants** are loaded at run time from the installed `chemicals`
  package (MIT) and are not copied here.
- **RUPTURA.** `tkde/code/baselines/ruptura_finite_pwl.hpp` is adapted from
  RUPTURA; its MIT notice is retained in `tkde/code/baselines/RUPTURA_LICENSE.md`
  and the adaptation is described in `UPSTREAM_PROVENANCE.md` beside it.
- **Fonts.** The figure scripts use Calibri, which is not redistributed.

## Earlier manuscript (`src/`, `examples/`, `evidence/`, `docs/explorer/`, `docs/media/`)

The finite-PWL RUPTURA baseline is adapted from upstream RUPTURA algorithms.
Its original MIT copyright and permission notice is retained beside the header
at `src/root_transport/native/baselines/RUPTURA_LICENSE.md`. The local adaptation
and bibliographic context are documented in `UPSTREAM_PROVENANCE.md` in that
directory. That upstream permission notice remains applicable to those parts.

The illustrative demo curves are generated locally by the included example.
The curated evidence contains derived timing summaries, not redistributed
isotherm snapshots. CRAFTED data retain the upstream CDLA-Sharing-1.0 terms;
no blanket NIST redistribution license or public-domain status is inferred.
Acquire and use any third-party curve data under the original terms and
attribution requirements. See the paper references for the data sources.

The project page is an original implementation. It borrows organizational
ideas from academic project pages rather than copying their source or media.

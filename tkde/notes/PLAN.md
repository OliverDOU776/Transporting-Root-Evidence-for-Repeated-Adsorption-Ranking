# Project log: excerpt (the protocol freeze entry only)

This file holds one entry of the project log, copied verbatim: the freeze of `notes/PROTOCOL_window_v1.md`.
`code/oracle2d_g5/run_g5.py` reads its `FROZEN` line before it accepts the confirmatory seeds. Other dated "PLAN" references in
code comments point to entries of the full log, which is not part of this release.

## 2026-11-28T03:07:07Z freeze
- Pre-freeze edits to the protocol: Section 9 states the topology (no SMT, NUMA node 0 = cores 0-15, node 1 = cores 16-31;
  memory not bound). Checks: lscpu (1 thread per core); no "draft"/"not frozen" text left; no file under results/ named for
  conf1 or the confirmatory seeds 20261128-20261131; every code file hashed by gates_v11 is unchanged (sha256sum -c, 71 files),
  libcindex.so 4a8fdff5fa6a, libwop.so 42edc006744f, cindex.cpp 84b4cef5b45e, wop.cpp ca2e7ad0d914, and nothing under code/
  changed after gates_v11 started (01:20:01Z; only runs/*launch*.sh at 01:20:43-49Z). Analysis script
  code/analysis/summ_wcmp.py sha256 c866a4cd13d071c33e32d1e05237c7b9a8d246541b939d5b8e3d8f1578271273 (not in the launchers' sha lists). Load at freeze: 0.32 0.61 1.15.
FROZEN 2026-11-28T03:07:07Z sha256=b2e5974eac70ee6e6f3e0eefead534db033c82ddcded5f3040dd9e9017ced799

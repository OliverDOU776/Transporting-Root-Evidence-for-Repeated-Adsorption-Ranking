"""EXPLORATORY single-thread lifecycle timing (not a frozen protocol).

One process, pinned to the least-busy allowed core (sampled from /proc/stat). Arms run in rotated,
alternately reversed order per block. Each lifecycle is paid from engine construction to the last answer.
Records wall time per phase, thread CPU time, and load average; checks every answer against the
cold batch reference (top-k id sets).
Usage: bench_single.py <out_dir> <dataset> <stream> <k> <blocks> [arm ...]
stream: near | far (archived 64-query streams) | grid_near | grid_far (32x32 serpentine) | gridNN_near ... ; suffix _shuf = same
        cells in a fixed random order (PCG64 20261127)
dataset: crafted | nist | hmof (all 131,249 CO2/CH4 pairs) | hmof16k (PCG64 9201701 subsample of 16,010 hMOF CO2/CH4 pairs)
Planned-seed arms (map known in advance): dc_AxB / dcf_AxB / dct_AxB = A equal-log-P x B equal-y blocks, each seeded at its
dominating corner (max f1, max f2; THEORY T6b) with history / flat / transport traversal; lad_AxB = seed at (max P, min y) of the block.
"""
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
ENGINE_DIR = os.environ.get("TKDE_ENGINE_DIR", str(ROOT / "code/engine"))
sys.path.insert(0, ENGINE_DIR)
import iast_engine_tkde as tk  # noqa: E402
sys.modules["iast_engine"] = tk
sys.path.insert(0, str(ROOT / "c13/fast_r4"))
import run_campaign_full as rc  # noqa: E402

SEED = tuple(float(v) for v in os.environ.get("TKDE_SEED", "0.3,0.15").split(","))
W = {json.loads(l)["case_id"]: json.loads(l) for l in open(ROOT / "c13/fast_r4/results/mechanism/raw/workload.jsonl")}
ARMS = {  # name: (method, lean, seeded, history)
    "lean_cap": ("indexed_cap", True, False, False),
    "seed_transport": ("indexed_transport", False, True, False),
    "seed_roots": ("indexed_roots", False, True, False),
    "seed_history": ("indexed_history", False, True, True),
    "seed_history_roots": ("indexed_history_roots", False, True, True),
    "seed_flat_roots": ("indexed_flat_roots", False, True, True),
    "od_transport": ("indexed_transport", False, False, False),  # seed-free: evidence acquired on demand
    "od_roots": ("indexed_roots", False, False, False),
    "batch_cold": (None, False, False, False),
    "batch_warm": (None, False, False, False),
    "batch_start": (None, False, False, False),
    "batch_both": (None, False, False, False),
}
# Rent-or-buy re-seeding (ski rental): re-seed at the current cell when the work paid since the last seed reaches the work the
# last seed cost; the re-seed (a full solve at this cell) also answers this cell. Work is counted in potential probes, with a
# seed probe weighted OMEGA = 0.2 of a query probe (CRAFTED, 2026-11-27: full solves 0.30-0.34 us/probe at four seeds;
# history queries 1.2-1.7 us/probe on the archived near/far streams). Deterministic: replays exactly.
OMEGA = 0.2
ROB = {"seed_flat_rob": "indexed_flat_roots", "seed_hist_rob": "indexed_history_roots", "seed_trans_rob": "indexed_transport"}
for _a, _m in ROB.items():
    ARMS[_a] = (_m, False, True, _m != "indexed_transport")
PLAN = {"dc": "indexed_history_roots", "dcf": "indexed_flat_roots", "dct": "indexed_transport", "lad": "indexed_history_roots"}


def arm_spec(arm):
    if arm in ARMS:
        return ARMS[arm]
    kind, ab = arm.split("_"); assert kind in PLAN, arm
    return (PLAN[kind], False, True, PLAN[kind] != "indexed_transport")


def plan_groups(qs, arm):
    """Partition query positions into A x B blocks (equal log P, equal y) and give each block its seed condition."""
    kind, ab = arm.split("_"); A, B = map(int, ab.split("x"))
    P = np.array([q[0] for q in qs]); Y = np.array([q[1] for q in qs]); lp = np.log(P)
    bp = np.minimum(A - 1, ((lp - lp.min()) / max(np.ptp(lp), 1e-300) * A).astype(int))
    by = np.minimum(B - 1, ((Y - Y.min()) / max(np.ptp(Y), 1e-300) * B).astype(int))
    groups = []
    for j in range(B):
        for i in range(A):
            idx = np.flatnonzero((bp == i) & (by == j))
            if not len(idx):
                continue
            if kind == "lad":
                seed = (float(P[idx].max()), float(Y[idx].min()))
            else:
                f1, f2 = float((P[idx] * Y[idx]).max()), float((P[idx] * (1 - Y[idx])).max())
                seed = (f1 + f2, f1 / (f1 + f2))
            groups.append((seed, idx.tolist()))
    return groups


def load(dataset):
    if dataset in ("crafted", "nist"):
        data = json.loads((ROOT / f"c13/data/{dataset}.json").read_text())
        _, _, curves, pairs = rc.prepare(data, dataset, 353 if dataset == "nist" else 16010)
        return curves, pairs
    d = json.loads((ROOT / "data/processed_hmof/hmof.json").read_text())
    pr = [p for p in d["pairs"] if p["family"] == "CO2/CH4"]
    if dataset == "hmof16k":
        pr = [pr[int(j)] for j in np.random.Generator(np.random.PCG64(9201701)).permutation(len(pr))[:16010]]
    else:
        assert dataset == "hmof", dataset
    keep = sorted({c for p in pr for c in (p["i"], p["j"])}); m = {c: j for j, c in enumerate(keep)}
    return [d["curves"][c] for c in keep], [[m[p["i"]], m[p["j"]]] for p in pr]


def ref_scores(dataset, sname, curves, pairs):
    """Cold exhaustive scores for the unshuffled stream, cached on disk (shuffled streams permute columns)."""
    base = sname.replace("_shuf", ""); f = ROOT / f"results/ref_scores/{dataset}_{base}.npy"
    if f.exists():
        S = np.load(f)
    else:
        f.parent.mkdir(parents=True, exist_ok=True); qs = stream(dataset, len(pairs), base)
        e = tk.IASTEngine(curves, pairs); S, _ = e.batch_scores(np.array([q[0] for q in qs]), np.array([q[1] for q in qs]), warm=0); e.close()
        np.save(f, S)
    return S[:, shuffle_perm(sname, S.shape[1])]


def shuffle_perm(sname, m):
    return np.random.Generator(np.random.PCG64(20261127)).permutation(m) if sname.endswith("_shuf") else np.arange(m)
WARM = {"batch_cold": 0, "batch_warm": 1, "batch_start": 2, "batch_both": 3}


def cpu_busy():
    def snap():
        out = {}
        for line in open("/proc/stat"):
            if line.startswith("cpu") and line[3].isdigit():
                f = line.split(); v = list(map(int, f[1:]))
                out[int(f[0][3:])] = (sum(v), v[3] + v[4])
        return out
    a = snap(); time.sleep(0.5); b = snap()
    return {c: 1 - (b[c][1] - a[c][1]) / max(1, b[c][0] - a[c][0]) for c in a}


CLAIMS = ROOT / "logs/cpu_claims"


def claim_cpus(count, pid=None):
    """Claim `count` distinct least-busy cores (never core 0) with O_EXCL files; stale claims of dead pids are taken over."""
    import atexit
    CLAIMS.mkdir(parents=True, exist_ok=True)
    busy = cpu_busy(); allowed = os.sched_getaffinity(0); got = []
    for v, c in sorted((v, c) for c, v in busy.items() if c in allowed and c != 0):
        if len(got) == count:
            break
        f = CLAIMS / str(c)
        for _ in range(2):
            try:
                fd = os.open(f, os.O_CREAT | os.O_EXCL | os.O_WRONLY); os.write(fd, str(os.getpid()).encode()); os.close(fd)
                got.append((c, v)); atexit.register(lambda f=f: f.unlink(missing_ok=True)); break
            except FileExistsError:
                try:
                    owner = int(f.read_text() or 0); os.kill(owner, 0)
                    break  # live owner
                except (ProcessLookupError, ValueError):
                    f.unlink(missing_ok=True)
    if len(got) < count:
        raise RuntimeError(f"only {len(got)} free cores")
    return got


def pick_cpu():
    (c, v), = claim_cpus(1)
    os.sched_setaffinity(0, {c}); return c, v


def stream(dataset, n, name):
    if name.endswith("_shuf"):
        qs = stream(dataset, n, name[: -len("_shuf")]); return [qs[i] for i in shuffle_perm(name, len(qs))]
    if name in ("near", "far"):
        return [(q["P"], q["y"]) for q in W[f"{dataset}_{name}_s0_n{n}_k1"]["queries"]]
    g = 32
    if name.startswith("grid") and name[4:6].isdigit():
        g = int(name[4:6])
    box = name.split("_")[1]
    Pr, yr = ((0.3, 1.4), (0.12, 0.28)) if box == "near" else ((0.1, 4.0), (0.02, 0.70))
    Ps = np.geomspace(*Pr, g); ys = np.linspace(*yr, g)
    qs = []
    for i, y in enumerate(ys):
        row = Ps if i % 2 == 0 else Ps[::-1]
        qs += [(float(P), float(y)) for P in row]
    return qs


def topk_sets(S, k):
    out = []
    for j in range(S.shape[1]):
        col = np.where(np.isnan(S[:, j]), -np.inf, S[:, j])
        o = np.lexsort((np.arange(len(col)), -col))[:k]
        out.append(frozenset(o[np.isfinite(col[o])].tolist()))
    return out


def lifecycle(arm, curves, pairs, qs, k):
    method, lean, seeded, hist = arm_spec(arm)
    n = len(pairs); c0 = time.thread_time(); t0 = time.perf_counter(); la0 = os.getloadavg()[0]
    e = tk.IASTEngine(curves, pairs, lean_cap=lean)
    if method:
        e.prepare_cap_index()
    e.reset_anchors(); e.set_anchor_updates(True)
    t1 = time.perf_counter(); prev = np.empty(0, dtype=np.int64)
    planned = arm not in ARMS
    if seeded and not planned:
        seed = e.query(SEED[0], SEED[1], n, "warm_full", tol=1e-12); prev = seed["pair_indices"][:k]; seed_probes = seed["stats"]["pi_probes"]
    H = e.prepare_history_index() if hist and not planned else None
    t2 = time.perf_counter(); answers = []; visits = probes = 0; reseeds = 0; rent = 0
    if planned:
        answers = [None] * len(qs)
        for (sP, sy), idx in plan_groups(qs, arm):
            e.reset_anchors(); full = e.query(sP, sy, n, "warm_full", tol=1e-12); reseeds += 1
            probes += full["stats"]["pi_probes"]; visits += full["stats"]["pairs_seen"]; prev = full["pair_indices"][:k]
            if hist:
                H = e.prepare_history_index()
            for j in idx:
                P, y = qs[j]; r = e.query(P, y, k, method, order=prev, tol=1e-12); prev = r["pair_indices"]
                answers[j] = frozenset(prev.tolist()); visits += r["stats"]["pairs_seen"]; probes += r["stats"]["pi_probes"]
    elif method and arm in ROB:
        for P, y in qs:
            if rent >= OMEGA * seed_probes:
                e.reset_anchors(); full = e.query(P, y, n, "warm_full", tol=1e-12)
                if hist:
                    e.prepare_history_index()
                prev = full["pair_indices"][:k]; reseeds += 1; rent = 0; seed_probes = full["stats"]["pi_probes"]
                answers.append(frozenset(prev.tolist())); probes += full["stats"]["pi_probes"]; visits += full["stats"]["pairs_seen"]
                continue
            r = e.query(P, y, k, method, order=prev, tol=1e-12); prev = r["pair_indices"]
            answers.append(frozenset(prev.tolist())); visits += r["stats"]["pairs_seen"]; probes += r["stats"]["pi_probes"]
            rent += r["stats"]["pi_probes"]
    elif method:
        for P, y in qs:
            r = e.query(P, y, k, method, order=prev, tol=1e-12); prev = r["pair_indices"]
            answers.append(frozenset(prev.tolist())); visits += r["stats"]["pairs_seen"]; probes += r["stats"]["pi_probes"]
    else:
        S, st = e.batch_scores(np.array([q[0] for q in qs]), np.array([q[1] for q in qs]), warm=WARM[arm])
        answers = topk_sets(S, k); visits = st["pairs_seen"]; probes = st["pi_probes"]
    t3 = time.perf_counter(); e.close(); t4 = time.perf_counter(); c1 = time.thread_time()
    return answers, dict(arm=arm, setup=t1 - t0, seed=t2 - t1, queries=t3 - t2, teardown=t4 - t3, total=t4 - t0,
                         cpu=c1 - c0, load_before=la0, load_after=os.getloadavg()[0], history_size=H, visits=visits, pi_probes=probes, reseeds=reseeds)


def main():
    out, dataset, sname, k, blocks = Path(sys.argv[1]), sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
    arms = sys.argv[6:] or list(ARMS)
    out.mkdir(parents=True, exist_ok=True)
    cpu, busy = pick_cpu()
    curves, pairs = load(dataset)
    qs = stream(dataset, len(pairs), sname)
    ref = topk_sets(ref_scores(dataset, sname, curves, pairs), k)  # cached cold exhaustive reference
    lifecycle(arms[0], curves, pairs, qs[: min(len(qs), 16)], k)  # warm-up
    f = (out / f"{dataset}_{sname}_k{k}.jsonl").open("a")
    meta = dict(dataset=dataset, stream=sname, k=k, n=len(pairs), m=len(qs), cpu=cpu, cpu_busy_at_pick=busy, nproc=os.cpu_count(),
                engine_sha=__import__("hashlib").sha256((Path(ENGINE_DIR) / "iast_engine_tkde.cpp").read_bytes()).hexdigest(), seed=SEED, omega=OMEGA, status="EXPLORATORY")
    f.write(json.dumps({"meta": meta}) + "\n")
    for b in range(blocks):
        seq = arms[b % len(arms):] + arms[:b % len(arms)]
        if b % 2:
            seq = seq[::-1]
        for arm in seq:
            ans, row = lifecycle(arm, curves, pairs, qs, k)
            row.update(block=b, mismatches=sum(a != r for a, r in zip(ans, ref)))
            f.write(json.dumps(row) + "\n"); f.flush()
            print(json.dumps({kk: (round(v, 4) if isinstance(v, float) else v) for kk, v in row.items()}), flush=True)
    print("BENCH_DONE", dataset, sname, k)


if __name__ == "__main__":
    main()

import os
import signal
import time
from multiprocessing import Pool

import numpy as np
from scipy.integrate import solve_ivp

import succession_phase_diagram_row2 as m2
from succession_phase_diagram_row1 import classify_state, classify_grid_point
from tau_lib import time_to_equilibrium, summarise, BIOMASS_THRESHOLD

grid_n = int(os.environ.get("GRID_N", 50))
n_ics = int(os.environ.get("N_ICS", 6))
t_max = float(os.environ.get("T_MAX", 36500))
n_chunks = int(os.environ.get("N_CHUNKS", 1))
D1 = float(os.environ.get("D1", 5e-4))
I_FIXED = float(os.environ.get("I_FIXED", 0.001))
MM = float(os.environ.get("MM", 500.0))
WET_MAX = float(os.environ.get("WET_MAX", 300.0))
M0 = float(os.environ.get("M0", m2.base_params['m0']))
TAG = os.environ.get("TAG", "")
SNAP_YEARS = [float(x) for x in os.environ.get("SNAP_YEARS", "").split(",") if x.strip()]
SNAP_NAMES = [f"category_y{y:g}" for y in SNAP_YEARS]
SNAP_DAYS = [int(round(y * 365)) for y in SNAP_YEARS]
OUTDIR = os.environ.get("OUTDIR", "results")
N_WORKERS = int(os.environ.get("SLURM_CPUS_PER_TASK", os.cpu_count()))
DAY_TIMEOUT = int(os.environ.get("DAY_TIMEOUT", 30))
SOLVERS = ("LSODA", "Radau", "BDF")

POINTS_CSV = os.environ.get("POINTS_CSV", "")
POINT_INDEX_BASE = 1_000_000
ONLY_INDICES = os.environ.get("ONLY_INDICES", "")

wet_vals = np.linspace(0.0, WET_MAX, grid_n)
gamma_vals = np.linspace(0.0, 3.0, grid_n)

def build_combos():
    if POINTS_CSV:
        import csv
        with open(POINTS_CSV, newline="") as f:
            rows = list(csv.DictReader(f))
        return {POINT_INDEX_BASE + k: (float(r["wet"]), float(r["gamma"]))
                for k, r in enumerate(rows)}
    full = {c * grid_n + g: (wet_vals[c], gamma_vals[g])
            for c in range(grid_n) for g in range(grid_n)}
    if ONLY_INDICES:
        with open(ONLY_INDICES) as f:
            keep = {int(line) for line in f if line.strip()}
        if keep - set(full):
            raise SystemExit(f"{ONLY_INDICES} has indices outside the "
                             f"{grid_n}x{grid_n} grid")
        return {i: full[i] for i in sorted(keep)}
    return full

class DayTimeout(Exception):
    pass

def _on_alarm(signum, frame):
    raise DayTimeout()

def integrate_day(y, p):
    signal.signal(signal.SIGALRM, _on_alarm)
    for method in SOLVERS:
        signal.alarm(DAY_TIMEOUT)
        try:
            sol = solve_ivp(m2.rhs, (0, 1.0), y, args=(p,), method=method,
                            rtol=1e-7, atol=1e-9)
            if sol.success:
                return sol.y[:, -1], method
        except DayTimeout:
            pass
        finally:
            signal.alarm(0)
    raise RuntimeError("all solvers failed")

def eval_grid_point(args):
    i, wetv, gammav = args
    p = dict(m2.base_params)
    p['I'] = I_FIXED
    p['m0'] = M0
    p['d1'] = D1
    p['gamma'] = gammav

    n_days = int(round(t_max))
    rng = np.random.RandomState(i)
    outcomes, taus, cens, succ = [], [], [], []
    snap_out = [[] for _ in SNAP_DAYS]
    n_fallback, n_failed = 0, 0
    for ic in range(n_ics):
        y0 = rng.uniform(0.0, 0.05, 6)
        snap_state = [(0.0, 0.0)] * len(SNAP_DAYS)
        if wetv <= 0:
            B0f, B1f, tau, c = 0.0, 0.0, 0.0, False
        else:
            rain = m2.make_rain(n_days, wetv, rng, map_mm=MM)
            try:
                y = y0.copy()
                B0_t = np.empty(n_days)
                B1_t = np.empty(n_days)
                for d, P in enumerate(rain):
                    p['P'] = float(P)
                    y, method = integrate_day(y, p)
                    if method != SOLVERS[0]:
                        n_fallback += 1
                        print(f"    fallback: wet={wetv:.4g} gamma={gammav:.4g} ic={ic} "
                              f"day={d} -> {method}", flush=True)
                    B0_t[d] = max(y[0], 0.0)
                    B1_t[d] = max(y[1], 0.0)
                B0f, B1f = B0_t[-1], B1_t[-1]
                snap_state = [(B0_t[min(k, n_days) - 1], B1_t[min(k, n_days) - 1])
                              for k in SNAP_DAYS]
                if not (np.isfinite(B0f) and np.isfinite(B1f)):
                    B0f = B1f = 0.0
                    tau, c = 0.0, False
                else:
                    t_arr = np.arange(n_days, dtype=float)
                    tau, c = time_to_equilibrium(t_arr, B0_t, B1_t, require_b1=True)
            except RuntimeError:
                n_failed += 1
                print(f"    FAILED: wet={wetv:.4g} gamma={gammav:.4g} ic={ic} day={d} "
                      f"(all of {SOLVERS})", flush=True)
                continue
            except Exception:
                B0f = B1f = 0.0
                tau, c = 0.0, False
        outcomes.append(classify_state(B0f, B1f))
        for k, (b0, b1) in enumerate(snap_state):
            snap_out[k].append(classify_state(b0, b1))
        taus.append(tau)
        cens.append(c)
        succ.append(B1f >= BIOMASS_THRESHOLD)
    tau_med, fcen, fsucc = summarise(taus, cens, succ)
    cat = classify_grid_point(set(outcomes)) if outcomes else "failed"
    snaps = tuple(classify_grid_point(set(o)) if o else "failed" for o in snap_out)
    return i, cat, tau_med, fcen, fsucc, n_fallback, n_failed, snaps

if __name__ == "__main__":
    import sys
    tid = os.environ.get("SLURM_ARRAY_TASK_ID", sys.argv[1] if len(sys.argv) > 1 else "")
    if not tid:
        raise SystemExit(f"set SLURM_ARRAY_TASK_ID or pass a chunk index 1-{n_chunks}")
    chunk = int(tid)
    if not (1 <= chunk <= n_chunks):
        raise SystemExit(f"chunk {chunk} out of range 1-{n_chunks}")

    combos = build_combos()
    idx = np.array_split(np.array(sorted(combos)), n_chunks)[chunk - 1]
    tasks = [(int(i), combos[i][0], combos[i][1]) for i in idx]

    mode = (f"points from {POINTS_CSV}" if POINTS_CSV else
            f"grid indices from {ONLY_INDICES}" if ONLY_INDICES else "full grid")
    print(f"gamma x wet chunk {chunk}/{n_chunks}: {len(tasks)} of {len(combos)} points ({mode})")
    print(f"grid_n={grid_n} n_ics={n_ics} t_max={t_max} I={I_FIXED} m0={M0} wet<={WET_MAX} d1={D1} "
          f"mm={MM} workers={N_WORKERS}")
    print(f"{len(tasks)*n_ics} stochastic runs in this chunk, day timeout {DAY_TIMEOUT}s",
          flush=True)

    os.makedirs(OUTDIR, exist_ok=True)
    out = os.path.join(OUTDIR, f"phase_gamma_wet{TAG}_chunk{chunk:03d}.npz")
    partial = os.path.join(OUTDIR, f"phase_gamma_wet{TAG}_partial{chunk:03d}.npz")
    if os.path.exists(out):
        raise SystemExit(f"{out} already exists -- chunk {chunk} is complete")

    got = {}
    if os.path.exists(partial):
        d = np.load(partial, allow_pickle=True)
        for k, i in enumerate(d["index"]):
            got[int(i)] = (str(d["category"][k]), float(d["tau"][k]),
                           float(d["frac_censored"][k]), float(d["frac_succession"][k]),
                           int(d["n_fallback"][k]), int(d["n_failed"][k]),
                           tuple(str(d[nm][k]) for nm in SNAP_NAMES))
        print(f"resuming: {len(got)} points already done in {partial}", flush=True)

    def save(path):
        order = sorted(got)
        tmp = path + ".tmp.npz"
        np.savez(tmp,
                 index=np.array(order),
                 wet=np.array([combos[i][0] for i in order]),
                 gamma=np.array([combos[i][1] for i in order]),
                 category=np.array([got[i][0] for i in order]),
                 tau=np.array([got[i][1] for i in order]),
                 frac_censored=np.array([got[i][2] for i in order]),
                 frac_succession=np.array([got[i][3] for i in order]),
                 n_fallback=np.array([got[i][4] for i in order]),
                 n_failed=np.array([got[i][5] for i in order]),
                 **{nm: np.array([got[i][6][k] for i in order])
                    for k, nm in enumerate(SNAP_NAMES)})
        os.replace(tmp, path)

    todo = [t for t in tasks if t[0] not in got]
    t0 = time.time()
    with Pool(N_WORKERS, maxtasksperchild=50) as pool:
        for n_done, (i, *res) in enumerate(pool.imap_unordered(eval_grid_point, todo), 1):
            got[i] = tuple(res)
            save(partial)
            el = time.time() - t0
            print(f"  {len(got)}/{len(tasks)}  wet={combos[i][0]:.4g} gamma={combos[i][1]:.4g}"
                  f" -> {res[0]}  ({el:.0f}s elapsed)", flush=True)

    print(f"chunk {chunk} done in {time.time()-t0:.0f}s; "
          f"{sum(g[4] for g in got.values())} fallback days, "
          f"{sum(g[5] for g in got.values())} failed ICs")
    save(out)
    os.remove(partial)
    print(f"Saved {out}")

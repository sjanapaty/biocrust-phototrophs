import csv
import os
import time
from itertools import product
from multiprocessing import Pool

import numpy as np
from scipy.integrate import solve_ivp

from r_params import read_r_params

biomass_threshold = 1.0

n_ics = int(os.environ.get("N_ICS", 8))
grid_n = int(os.environ.get("GRID_N", 300))
t_max = float(os.environ.get("T_MAX", 1000))
OUTDIR = os.environ.get("OUTDIR", ".")

N_WORKERS = int(os.environ.get("SLURM_CPUS_PER_TASK", os.cpu_count()))

I_vals = np.linspace(0.0, 0.01, grid_n)
d1_vals = np.linspace(0.0, 0.0005, grid_n)

base_params = read_r_params("default_params_row1")

def rhs(t, y, p):
    B0 = max(y[0], 0.0)
    B1 = max(y[1], 0.0)
    O0, O1 = y[2], y[3]
    N = max(y[4], 0.0)

    q0 = 1.0 / p['w0']
    q1 = 1.0 / p['w1']

    crowd0 = 1.0 - (B0 + p['alpha01'] * B1) / p['K0']
    crowd1 = 1.0 - (B1 + p['alpha10'] * B0) / p['K1']

    photo0 = 0.5 * p['G0'] * crowd0
    photo1 = 0.5 * p['G1'] * crowd1

    upt_pot0 = p['V0'] * N / (N + p['c0'])
    upt_pot1 = p['V1'] * N / (N + p['c1'])

    F0 = (photo0 - p['w0'] * upt_pot0) / (p['theta'] + p['w0'])
    F0 = min(max(F0, 0.0), p['Fmax'])

    F0_ret = (1 - p['lambda']) * F0

    gC0 = photo0 - p['theta'] * F0
    gC1 = photo1
    gN0 = p['w0'] * (upt_pot0 + F0_ret)
    gN1 = p['w1'] * upt_pot1

    g0 = min(gC0, gN0)
    g1 = min(gC1, gN1)

    growth0 = g0 * B0
    growth1 = g1 * B1
    pos0, neg0 = max(growth0, 0.0), max(-growth0, 0.0)
    pos1, neg1 = max(growth1, 0.0), max(-growth1, 0.0)

    demand0 = q0 * pos0
    demand1 = q1 * pos1
    fix0 = F0 * B0
    fix0_ret = F0_ret * B0
    fix0_leak = p['lambda'] * F0 * B0
    uptake0 = max(demand0 - fix0_ret, 0.0)
    leak0 = max(fix0_ret - demand0, 0.0) + fix0_leak
    uptake1 = demand1

    M0 = (p['mu0'] + p['d0']) * B0
    M1 = (p['mu1'] + p['d1']) * B1

    dB0 = growth0 - M0
    dB1 = growth1 - M1
    dO0 = M0 + neg0 - (p['m0'] + p['phi']) * O0
    dO1 = M1 + neg1 - (p['m1'] + p['phi']) * O1
    dN = (p['I'] + p['m0'] * q0 * O0 + p['m1'] * q1 * O1
          - uptake0 - uptake1 + leak0 - p['k'] * N)

    return [dB0, dB1, dO0, dO1, dN]

def classify_state(B0, B1, thresh=biomass_threshold):
    b0 = B0 >= thresh
    b1 = B1 >= thresh
    if not b0 and not b1:
        return "bare"
    if b0 and not b1:
        return "cyanobacteria"
    if b1 and not b0:
        return "moss"
    return "coexistence"

def classify_grid_point(states_seen):
    if "coexistence" in states_seen:
        return "coexistence_involved"
    if states_seen == {"cyanobacteria", "moss"}:
        return "true_bistable"
    if states_seen == {"bare", "cyanobacteria", "moss"}:
        return "bare_B0_B1_mix"
    if states_seen == {"bare", "cyanobacteria"}:
        return "bare_B0_mix"
    if states_seen == {"bare", "moss"}:
        return "bare_B1_mix"
    if states_seen == {"bare"}:
        return "bare"
    if states_seen == {"cyanobacteria"}:
        return "cyanobacteria"
    if states_seen == {"moss"}:
        return "moss"
    raise ValueError(f"unclassified state combination: {states_seen}")

def eval_grid_point(args):
    i, Ival, d1val = args
    p = dict(base_params)
    p['I'] = Ival
    p['d1'] = d1val

    rng = np.random.RandomState(i)
    outcomes = []
    for _ in range(n_ics):
        y0 = rng.uniform(0.0, 0.05, 5)
        try:
            sol = solve_ivp(rhs, (0, t_max), y0, args=(p,), method="LSODA",
                            rtol=1e-8, atol=1e-10)
            B0f, B1f = max(sol.y[0, -1], 0.0), max(sol.y[1, -1], 0.0)
            if not (np.isfinite(B0f) and np.isfinite(B1f)):
                B0f = B1f = 0.0
        except Exception:
            B0f = B1f = 0.0
        outcomes.append(classify_state(B0f, B1f))

    return i, Ival, d1val, classify_grid_point(set(outcomes))

category_order = ["bare", "cyanobacteria", "moss", "true_bistable",
                   "bare_B0_mix", "bare_B1_mix", "bare_B0_B1_mix",
                   "coexistence_involved"]

if __name__ == "__main__":
    grid = list(product(I_vals, d1_vals))
    tasks = [(i, Iv, d1v) for i, (Iv, d1v) in enumerate(grid)]

    print(f"grid_n={grid_n} n_ics={n_ics} t_max={t_max}")
    print(f"Using {N_WORKERS} worker processes")
    print(f"Scanning {len(tasks)} grid points x {n_ics} ICs = "
          f"{len(tasks) * n_ics} ODE solves...", flush=True)
    t0 = time.time()

    results = [None] * len(tasks)
    with Pool(N_WORKERS, maxtasksperchild=200) as pool:
        for n_done, (i, Iv, d1v, category) in enumerate(
                pool.imap_unordered(eval_grid_point, tasks), 1):
            results[i] = (Iv, d1v, category)
            if n_done % 1000 == 0 or n_done == len(tasks):
                elapsed = time.time() - t0
                print(f"  {n_done}/{len(tasks)}  ({elapsed:.0f}s elapsed, "
                      f"~{elapsed/n_done*len(tasks):.0f}s total est.)", flush=True)

    print(f"Done in {time.time()-t0:.0f}s")

    I_arr = np.array([r[0] for r in results])
    d1_arr = np.array([r[1] for r in results])
    category_arr = np.array([r[2] for r in results])

    for cat in category_order:
        print(f"  {cat}: {np.sum(category_arr == cat)}")

    os.makedirs(OUTDIR, exist_ok=True)
    base = os.path.join(OUTDIR, "phase_row1_I_d1")

    np.savez(base + ".npz", I=I_arr, d1=d1_arr, category=category_arr)

    with open(base + ".csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["I", "d1", "category"])
        for Iv, d1v, c in zip(I_arr, d1_arr, category_arr):
            w.writerow([Iv, d1v, c])

    from openpyxl import Workbook
    wb = Workbook()
    ws = wb.active
    ws.title = "phase_row1_I_d1"
    ws.append(["I", "d1", "category"])
    for Iv, d1v, c in zip(I_arr, d1_arr, category_arr):
        ws.append([float(Iv), float(d1v), str(c)])
    wb.save(base + ".xlsx")
    print(f"Saved {base}.{{npz,csv,xlsx}}")

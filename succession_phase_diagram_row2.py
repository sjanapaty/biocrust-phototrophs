import csv
import os
import time
from itertools import product
from multiprocessing import Pool

import numpy as np
from scipy.integrate import solve_ivp

from r_params import read_r_params
from succession_phase_diagram_row1 import (
    classify_state, classify_grid_point, category_order,
)

n_ics = int(os.environ.get("N_ICS", 8))
grid_n = int(os.environ.get("GRID_N", 300))
t_max = float(os.environ.get("T_MAX", 500))
SHARED_RAIN = os.environ.get("SHARED_RAIN", "0") == "1"
OUTDIR = os.environ.get("OUTDIR", ".")

N_WORKERS = int(os.environ.get("SLURM_CPUS_PER_TASK", os.cpu_count()))

wet_vals = np.linspace(5.0, 150.0, grid_n)
d1_vals = np.linspace(0.0, 0.0005, grid_n)

base_params = read_r_params("default_params_new")

storm_shape_a = 2.222
mm_per_year = 500.0
g_per_m2_per_mm = 1000.0

def G0(H, p):
    return p['theta_g0'] * H / (H + p['k_g0'])

def G1(H, p):
    return p['theta_g1'] * H / (H + p['k_g1'])

def f_fix(H, p):
    return p['f'] * H / (H + p['k_f'])

def W_uptake(H, p):
    return H / (H + p['k_w'])

def rhs(t, y, p):
    B0 = max(y[0], 0.0)
    B1 = max(y[1], 0.0)
    O0, O1 = y[2], y[3]
    N = max(y[4], 0.0)
    H = max(y[5], 0.0)

    q0 = 1.0 / p['w0']
    q1 = 1.0 / p['w1']

    Fceil = f_fix(H, p)
    WH = W_uptake(H, p)
    WM = H / (H + p['k_g0'])

    crowd0 = 1.0 - (B0 + p['alpha01'] * B1) / p['K0']
    crowd1 = 1.0 - (B1 + p['alpha10'] * B0) / p['K1']

    photo0 = 0.5 * G0(H, p) * crowd0
    photo1 = 0.5 * G1(H, p) * crowd1

    upt_pot0 = p['V0'] * N / (N + p['c0']) * WH
    upt_pot1 = p['V1'] * N / (N + p['c1']) * WH

    fH = (photo0 - p['w0'] * upt_pot0) / (p['theta'] + p['w0'])
    fH = min(max(fH, 0.0), Fceil)

    fH_ret = (1 - p['lambda']) * fH

    gC0 = photo0 - p['theta'] * fH
    gC1 = photo1
    gN0 = p['w0'] * (upt_pot0 + fH_ret)
    gN1 = p['w1'] * upt_pot1

    g0 = min(gC0, gN0)
    g1 = min(gC1, gN1)

    growth0 = g0 * B0
    growth1 = g1 * B1
    pos0, neg0 = max(growth0, 0.0), max(-growth0, 0.0)
    pos1, neg1 = max(growth1, 0.0), max(-growth1, 0.0)

    demand0 = q0 * pos0
    demand1 = q1 * pos1
    fix0 = fH * B0
    fix0_ret = fH_ret * B0
    fix0_leak = p['lambda'] * fH * B0
    uptake0 = max(demand0 - fix0_ret, 0.0)
    leak0 = max(fix0_ret - demand0, 0.0) + fix0_leak
    uptake1 = demand1

    M0 = (p['mu0'] + p['d0']) * B0
    M1 = (p['mu1'] + p['d1']) * B1

    dB0 = growth0 - M0
    dB1 = growth1 - M1
    dO0 = M0 + neg0 - (p['m0'] * WM + p['phi']) * O0
    dO1 = M1 + neg1 - (p['m1'] * WM + p['phi']) * O1
    dN = (p['I'] + p['m0'] * WM * q0 * O0 + p['m1'] * WM * q1 * O1
          - uptake0 - uptake1 + leak0 - p['k'] * N)
    dH = min(p['P'], p['s'] + p['r0'] * B0 + p['r1'] * B1) - p['gamma'] * H

    return [dB0, dB1, dO0, dO1, dN, dH]

def calibrate_storm_high(mm_per_year, rain_days_per_year, shape_a=storm_shape_a):
    target_annual = mm_per_year * g_per_m2_per_mm
    mean_storm_depth = target_annual / rain_days_per_year
    return mean_storm_depth * (shape_a ** 2 + 1)

def sample_storm_depth(storm_high, rng):
    r = rng.beta(storm_shape_a, 1.0)
    return storm_high * (1 - r ** (1 / storm_shape_a))

def make_rain(n_days, rain_days_per_year, rng, map_mm=None):
    if rain_days_per_year <= 0:
        return np.zeros(n_days)
    storm_high = calibrate_storm_high(
        mm_per_year if map_mm is None else map_mm, rain_days_per_year)
    p_rain_day = rain_days_per_year / 365.0
    return np.array([
        sample_storm_depth(storm_high, rng) if rng.rand() < p_rain_day else 0.0
        for _ in range(n_days)
    ])

def simulate(y0, rain, p, day_length=1.0):
    y = np.asarray(y0, dtype=float).copy()
    t_now = 0.0
    for P in rain:
        p['P'] = float(P)
        sol = solve_ivp(rhs, (t_now, t_now + day_length), y, args=(p,),
                        method="LSODA", rtol=1e-7, atol=1e-9)
        y = sol.y[:, -1]
        t_now += day_length
    return y

def eval_grid_point(args):
    i, wet, d1val = args
    p = dict(base_params)
    p['d1'] = d1val

    n_days = int(round(t_max))
    rng = np.random.RandomState(i)
    shared = make_rain(n_days, wet, rng) if SHARED_RAIN else None

    outcomes = []
    for _ in range(n_ics):
        y0 = rng.uniform(0.0, 0.05, 6)
        rain = shared if shared is not None else make_rain(n_days, wet, rng)
        try:
            yf = simulate(y0, rain, p)
            B0f, B1f = max(yf[0], 0.0), max(yf[1], 0.0)
            if not (np.isfinite(B0f) and np.isfinite(B1f)):
                B0f = B1f = 0.0
        except Exception:
            B0f = B1f = 0.0
        outcomes.append(classify_state(B0f, B1f))

    return i, wet, d1val, classify_grid_point(set(outcomes))

if __name__ == "__main__":
    grid = list(product(wet_vals, d1_vals))
    tasks = [(i, w, d) for i, (w, d) in enumerate(grid)]

    print(f"grid_n={grid_n} n_ics={n_ics} t_max={t_max} shared_rain={SHARED_RAIN}")
    print(f"Using {N_WORKERS} worker processes")
    print(f"Scanning {len(tasks)} grid points x {n_ics} ICs = "
          f"{len(tasks) * n_ics} day-by-day stochastic runs...", flush=True)
    t0 = time.time()

    results = [None] * len(tasks)
    with Pool(N_WORKERS, maxtasksperchild=50) as pool:
        for n_done, (i, w, d1v, category) in enumerate(
                pool.imap_unordered(eval_grid_point, tasks), 1):
            results[i] = (w, d1v, category)
            if n_done % 500 == 0 or n_done == len(tasks):
                elapsed = time.time() - t0
                print(f"  {n_done}/{len(tasks)}  ({elapsed:.0f}s elapsed, "
                      f"~{elapsed/n_done*len(tasks):.0f}s total est.)", flush=True)

    print(f"Done in {time.time()-t0:.0f}s")

    wet_arr = np.array([r[0] for r in results])
    d1_arr = np.array([r[1] for r in results])
    category_arr = np.array([r[2] for r in results])

    for cat in category_order:
        print(f"  {cat}: {np.sum(category_arr == cat)}")

    os.makedirs(OUTDIR, exist_ok=True)
    base = os.path.join(OUTDIR, "phase_row2_wet_d1")

    np.savez(base + ".npz", wet=wet_arr, d1=d1_arr, category=category_arr)

    with open(base + ".csv", "w", newline="") as f:
        w_ = csv.writer(f)
        w_.writerow(["wet", "d1", "category"])
        for wv, d1v, c in zip(wet_arr, d1_arr, category_arr):
            w_.writerow([wv, d1v, c])

    from openpyxl import Workbook
    wb = Workbook()
    ws = wb.active
    ws.title = "phase_row2_wet_d1"
    ws.append(["wet", "d1", "category"])
    for wv, d1v, c in zip(wet_arr, d1_arr, category_arr):
        ws.append([float(wv), float(d1v), str(c)])
    wb.save(base + ".xlsx")
    print(f"Saved {base}.{{npz,csv,xlsx}}")

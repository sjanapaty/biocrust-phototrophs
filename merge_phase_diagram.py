import csv
import glob
import os

import numpy as np

from run_phase_diagram import build_combos, POINTS_CSV, SNAP_NAMES, OUTDIR, TAG

ALLOW_MISSING = os.environ.get("ALLOW_MISSING", "0") == "1"

combos = build_combos()
expected_points = len(combos)

files = sorted(glob.glob(os.path.join(OUTDIR, f"phase_gamma_wet{TAG}_chunk*.npz")))
if ALLOW_MISSING:
    for f in sorted(glob.glob(os.path.join(OUTDIR, f"phase_gamma_wet{TAG}_partial*.npz"))):
        n = os.path.basename(f).rsplit("_partial", 1)[1][:3]
        if not os.path.exists(os.path.join(OUTDIR, f"phase_gamma_wet{TAG}_chunk{n}.npz")):
            files.append(f)
if not files:
    raise SystemExit(f"no chunk files found in {OUTDIR!r}")

print(f"found {len(files)} chunk files")

idx, wet, gamma, cat, tau, fcen, fsucc = [], [], [], [], [], [], []
snap = {nm: [] for nm in SNAP_NAMES}
for f in files:
    d = np.load(f, allow_pickle=True)
    idx.append(d["index"]); wet.append(d["wet"]); gamma.append(d["gamma"])
    cat.append(d["category"]); tau.append(d["tau"])
    fcen.append(d["frac_censored"]); fsucc.append(d["frac_succession"])
    for nm in SNAP_NAMES:
        snap[nm].append(d[nm])
    print(f"  {os.path.basename(f)}: {len(d['index'])} points")

idx = np.concatenate(idx); wet = np.concatenate(wet)
gamma = np.concatenate(gamma); cat = np.concatenate(cat)
tau = np.concatenate(tau); fcen = np.concatenate(fcen); fsucc = np.concatenate(fsucc)
snap = {nm: np.concatenate(v) for nm, v in snap.items()}

if len(np.unique(idx)) != len(idx):
    raise SystemExit("duplicate grid indices across chunks -- were some tasks rerun "
                     "with a different N_CHUNKS?")

unexpected = sorted(set(idx.tolist()) - set(combos))
if unexpected:
    raise SystemExit(f"{len(unexpected)} chunk points aren't in this layout (first few: "
                     f"{unexpected[:10]}) -- do GRID_N/POINTS_CSV/ONLY_INDICES/TAG match the run?")
missing = sorted(set(combos) - set(idx.tolist()))
if missing and ALLOW_MISSING:
    m = np.array(missing)
    print(f"\nALLOW_MISSING: filling {len(m)} of {expected_points} points as 'missing'")
    idx = np.concatenate([idx, m])
    wet = np.concatenate([wet, [combos[i][0] for i in missing]])
    gamma = np.concatenate([gamma, [combos[i][1] for i in missing]])
    cat = np.concatenate([cat.astype(str), np.full(len(m), "missing")])
    tau = np.concatenate([tau, np.full(len(m), np.nan)])
    fcen = np.concatenate([fcen, np.full(len(m), np.nan)])
    fsucc = np.concatenate([fsucc, np.full(len(m), np.nan)])
    snap = {nm: np.concatenate([v.astype(str), np.full(len(m), "missing")])
            for nm, v in snap.items()}
elif missing:
    raise SystemExit(
        f"{len(missing)} of {expected_points} grid points missing "
        f"(first few: {missing[:10]}). Rerun the chunks that did not finish.")

order = np.argsort(idx)
idx = idx[order]
wet, gamma, cat = wet[order], gamma[order], cat[order]
tau, fcen, fsucc = tau[order], fcen[order], fsucc[order]
snap = {nm: v[order] for nm, v in snap.items()}

extra_cols, extra = [], [[] for _ in idx]
if POINTS_CSV:
    from run_phase_diagram import POINT_INDEX_BASE
    with open(POINTS_CSV, newline="") as f:
        reader = csv.DictReader(f)
        prows = list(reader)
    extra_cols = [c for c in reader.fieldnames if c not in ("wet", "gamma")]
    extra = [[prows[int(i) - POINT_INDEX_BASE][c] for c in extra_cols] for i in idx]

print(f"\nmerged {len(cat)} points")
for c in sorted(set(cat.tolist())):
    print(f"  {c}: {int((cat == c).sum())}")
succ_tau = tau[tau > 0]
if len(succ_tau):
    q = np.percentile(succ_tau, [5, 50, 95])
    print(f"tau over succeeding cells: median {q[1]:,.0f} d (5-95%: {q[0]:,.0f} - {q[2]:,.0f} d)")

out = os.path.join(OUTDIR, f"phase_gamma_wet{TAG}.csv")
with open(out, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(extra_cols + ["wet", "gamma", "category", "tau", "frac_censored",
                             "frac_succession"] + SNAP_NAMES)
    for k, (a, b, c, t, fc, fs) in enumerate(zip(wet, gamma, cat, tau, fcen, fsucc)):
        w.writerow(extra[k] + [a, b, c, t, fc, fs] + [snap[nm][k] for nm in SNAP_NAMES])
print(f"Saved {out}")

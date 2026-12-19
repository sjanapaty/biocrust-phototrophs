import argparse
import os
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import h5py
import numpy as np

BUCKET = "https://nex-gddp-cmip6.s3.amazonaws.com/NEX-GDDP-CMIP6"
MODELS = {
    "IPSL-CM6A-LR":  ("r1i1p1f1", "gr"),
    "MPI-ESM1-2-HR": ("r1i1p1f1", "gn"),
    "MRI-ESM2-0":    ("r1i1p1f1", "gn"),
    "UKESM1-0-LL":   ("r1i1p1f2", "gn"),
    "MIROC6":        ("r1i1p1f1", "gn"),
}
PERIODS = {
    "hist":   ("historical", range(1995, 2015)),
    "ssp245": ("ssp245",     range(2041, 2061)),
    "ssp585": ("ssp585",     range(2041, 2061)),
}
VERSION = "v2.0"
WET_THRESH = 1.0 / 86400.0

OUTDIR = os.path.join(os.environ.get("OUTDIR", "."), "nex_wetdays")

def url_for(model, scen, year):
    member, grid = MODELS[model]
    fn = f"pr_day_{model}_{scen}_{member}_{grid}_{year}_{VERSION}.nc"
    return f"{BUCKET}/{model}/{scen}/{member}/pr/{fn}"

def count_year(model, scen, year):
    out = os.path.join(OUTDIR, f"{model}_{scen}_{year}.npz")
    if os.path.exists(out):
        return out, "skip"
    tmp = out + ".nc.part"
    for attempt in range(5):
        try:
            urllib.request.urlretrieve(url_for(model, scen, year), tmp)
            break
        except Exception as e:
            if attempt == 4:
                raise RuntimeError(f"{model} {scen} {year}: {e}") from e
            time.sleep(10 * (attempt + 1))
    with h5py.File(tmp, "r") as f:
        pr = f["pr"]
        nday = pr.shape[0]
        wet = np.zeros(pr.shape[1:], dtype=np.int16)
        for i in range(0, nday, 30):
            wet += (pr[i:i + 30] >= WET_THRESH).sum(axis=0, dtype=np.int16)
        lat, lon = f["lat"][:], f["lon"][:]
    os.remove(tmp)
    np.savez_compressed(out, wet=wet, ndays=nday, lat=lat, lon=lon)
    return out, f"{nday} days, wet-day mean {wet.mean():.1f}"

def period_summary(model, pname):
    scen, years = PERIODS[pname]
    files = [os.path.join(OUTDIR, f"{model}_{scen}_{y}.npz") for y in years]
    if not all(os.path.exists(f) for f in files):
        return False
    tot_wet, tot_days = 0, 0
    for f in files:
        d = np.load(f)
        tot_wet = tot_wet + d["wet"].astype(np.int32)
        tot_days += int(d["ndays"])
        lat, lon = d["lat"], d["lon"]
    np.savez_compressed(os.path.join(OUTDIR, f"{model}_{pname}.npz"),
                        wet_frac=(tot_wet / tot_days).astype(np.float32),
                        ndays=tot_days, lat=lat, lon=lon)
    return True

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--test", action="store_true", help="one year only")
    ap.add_argument("--workers", type=int, default=4, help="parallel downloads")
    args = ap.parse_args()
    os.makedirs(OUTDIR, exist_ok=True)

    jobs = [(m, scen, y) for m in MODELS for scen, years in PERIODS.values()
            for y in years]
    if args.test:
        jobs = [("MRI-ESM2-0", "historical", 2014)]
    print(f"{len(jobs)} model-years -> {OUTDIR}", flush=True)

    t0 = time.time()
    with ThreadPoolExecutor(args.workers) as ex:
        futs = {ex.submit(count_year, *j): j for j in jobs}
        for n, fut in enumerate(futs, 1):
            m, s, y = futs[fut]
            try:
                _, msg = fut.result()
                print(f"[{n}/{len(jobs)}] {m} {s} {y}: {msg} "
                      f"({(time.time() - t0) / 60:.1f} min)", flush=True)
            except Exception as e:
                print(f"[{n}/{len(jobs)}] FAILED {m} {s} {y}: {e}", flush=True)

    if args.test:
        return
    missing = []
    for m in MODELS:
        for p in PERIODS:
            if not period_summary(m, p):
                missing.append(f"{m}/{p}")
    if missing:
        print("incomplete (rerun to fill in):", ", ".join(missing))
        sys.exit(1)
    print("all periods complete; copy the nex_wetdays/<model>_<period>.npz "
          "files (15 of them) to ~/Downloads/nex_wetdays/")

if __name__ == "__main__":
    main()

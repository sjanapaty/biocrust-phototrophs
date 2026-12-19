import os

import numpy as np
import pandas as pd
import rasterio

WET_TIF = os.environ.get("WET_TIF", "wetdays_1995_2014_0p25deg.tif")
EVAP_TIF = os.environ.get("EVAP_TIF", "evap_rate_0p25deg.tif")
EVAP_TIF_DIVISOR = float(os.environ.get("EVAP_TIF_DIVISOR", 1095))
DEP = os.path.expanduser(os.environ.get("DEPOSITION_DIR", "~/Downloads"))
OUT = os.environ.get("OUT", "site_climate.csv")

CORRECTIONS = {
    (48.43, 111.56): dict(Lat=49.43, Long=-111.56),
    (-23.0102, 18.3036): dict(Lat=-23.7313, Long=20.5520),
    (20.4, 104.9): dict(Lat=25.15, Long=107.98333),
    (40.35, 109.85): dict(category="B1"),
}

def load(path):
    with rasterio.open(path) as r:
        b = r.bounds
        if not (-181 < b.left < -179 and 179 < b.right < 181):
            raise SystemExit(f"{path} is not on a -180..180 longitude grid: {b}")
        return r.read(1, masked=True).astype(float).filled(np.nan), r.transform

def sample(path, lon, lat):
    a, tr = load(path)
    cols, rows = ~tr * (np.asarray(lon, float), np.asarray(lat, float))
    rows = np.floor(rows).astype(int).clip(0, a.shape[0] - 1)
    cols = np.floor(cols).astype(int) % a.shape[1]
    v = a[rows, cols]
    for k in np.where(np.isnan(v))[0]:
        for d in range(1, 9):
            rr = np.arange(rows[k] - d, rows[k] + d + 1).clip(0, a.shape[0] - 1)
            cc = np.arange(cols[k] - d, cols[k] + d + 1) % a.shape[1]
            box = a[np.ix_(rr, cc)]
            if np.isfinite(box).any():
                dist = np.hypot(*np.meshgrid(np.arange(-d, d + 1), np.arange(-d, d + 1), indexing="ij"))
                v[k] = box.flat[np.nanargmin(np.where(np.isfinite(box), dist, np.nan))]
                print(f"  {path}: no value at {lat[k]:.3f}, {lon[k]:.3f}; used a cell {d} step(s) away")
                break
    return v

frames = []
for fn in ("deposition_c.xlsx", "deposition_n.xlsx"):
    d = pd.read_excel(os.path.join(DEP, fn), sheet_name="Sheet1").rename(columns={"B0 or B1": "category"})
    d["source"] = fn
    frames.append(d)
s = pd.concat(frames, ignore_index=True)
s = s[s.category.isin(["B0", "B1"])].dropna(subset=["Lat", "Long", "wetdays_2025", "PET"]).reset_index(drop=True)

dep = pd.read_csv(os.path.join(DEP, "inorganic_N_deposition.csv"), usecols=["latitude", "longitude", "tot_2016"])
for (lat, lon), new in CORRECTIONS.items():
    k = s.index[(s.source == "deposition_n.xlsx") & np.isclose(s.Lat, lat, atol=1e-3) & np.isclose(s.Long, lon, atol=1e-3)]
    assert len(k) == 1, (lat, lon, len(k))
    for col, v in new.items():
        s.loc[k, col] = v
    if "Lat" in new:
        dlon = (dep.longitude - new["Long"] + 180) % 360 - 180
        s.loc[k, "I_Model"] = dep.tot_2016[((dep.latitude - new["Lat"]) ** 2 + dlon ** 2).idxmin()] / 365000
        s.loc[k, ["wetdays_2025", "PET"]] = np.nan

out = s[["source", "category", "Lat", "Long", "I_Model"]].copy()
out["wet"] = sample(WET_TIF, s.Long.values, s.Lat.values)
out["gamma"] = sample(EVAP_TIF, s.Long.values, s.Lat.values) * EVAP_TIF_DIVISOR / 1095
out["wet_old"], out["gamma_old"] = s.wetdays_2025, s.PET / 1095
assert len(out) == 274 and out[["wet", "gamma"]].notna().all().all()
out.to_csv(OUT, index=False)
print(f"wrote {OUT}: {len(out)} sites, wet days from {WET_TIF}")

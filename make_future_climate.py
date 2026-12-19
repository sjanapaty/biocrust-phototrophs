import io
import os
import sys
import urllib.request
import zipfile

import numpy as np
import pandas as pd
import rasterio

MODELS = ["IPSL-CM6A-LR", "MPI-ESM1-2-HR", "MRI-ESM2-0", "UKESM1-0-LL", "MIROC6"]
SSPS = ["ssp245", "ssp585"]
NEX_DIR = os.path.expanduser(os.environ.get("NEX_DIR", "~/Downloads/nex_wetdays"))
WC_DIR = os.path.expanduser(os.environ.get("WC_DIR", "~/Downloads/worldclim"))
WC_BASE = "https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_10m_{v}.zip"
WC_FUT = ("https://geodata.ucdavis.edu/cmip6/10m/{m}/{s}/"
          "wc2.1_10m_{v}_{m}_{s}_2041-2060.tif")
DAYS = np.array([31, 28.25, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31])
MID_DOY = np.cumsum(DAYS) - DAYS / 2

def fetch(url, path):
    if not os.path.exists(path):
        print("  downloading", url, flush=True)
        urllib.request.urlretrieve(url, path + ".part")
        os.replace(path + ".part", path)
    return path

def read_monthly(v, model=None, ssp=None):
    os.makedirs(WC_DIR, exist_ok=True)
    if model is None:
        z = fetch(WC_BASE.format(v=v), os.path.join(WC_DIR, f"wc2.1_10m_{v}.zip"))
        with zipfile.ZipFile(z) as zf:
            bands = []
            for k in range(1, 13):
                with rasterio.open(io.BytesIO(zf.read(f"wc2.1_10m_{v}_{k:02d}.tif"))) as r:
                    a = r.read(1, masked=True)
                    bands.append(a.filled(np.nan).astype(np.float32))
                    tr = r.transform
        return np.stack(bands), tr
    f = fetch(WC_FUT.format(v=v, m=model, s=ssp),
              os.path.join(WC_DIR, f"wc2.1_10m_{v}_{model}_{ssp}_2041-2060.tif"))
    with rasterio.open(f) as r:
        a = r.read(masked=True)
        return a.filled(np.nan).astype(np.float32), r.transform

def extraterrestrial_radiation(lat_deg):
    phi = np.radians(lat_deg)[None, :]
    J = MID_DOY[:, None]
    dr = 1 + 0.033 * np.cos(2 * np.pi * J / 365)
    delta = 0.409 * np.sin(2 * np.pi * J / 365 - 1.39)
    ws = np.arccos(np.clip(-np.tan(phi) * np.tan(delta), -1, 1))
    return (24 * 60 / np.pi) * 0.0820 * dr * (
        ws * np.sin(phi) * np.sin(delta) + np.cos(phi) * np.cos(delta) * np.sin(ws))

def hargreaves_annual(tmin, tmax, lat):
    ra = extraterrestrial_radiation(lat)[:, :, None]
    tmean = (tmin + tmax) / 2
    pet_day = 0.0023 * 0.408 * ra * (tmean + 17.8) * np.sqrt(np.clip(tmax - tmin, 0, None))
    pet_day = np.clip(pet_day, 0, None)
    return (pet_day * DAYS[:, None, None]).sum(axis=0)

def worldclim_pet(model=None, ssp=None):
    tmin, tr = read_monthly("tmin", model, ssp)
    tmax, _ = read_monthly("tmax", model, ssp)
    nlat, nlon = tmin.shape[1:]
    lat = tr.f + tr.e * (np.arange(nlat) + 0.5)
    lon = tr.c + tr.a * (np.arange(nlon) + 0.5)
    return hargreaves_annual(tmin, tmax, lat), lat, lon

def cell_means(field, lat, lon, pts, halfwidths=(0.5, 1.0, 1.5, 3.0)):
    lon = np.where(lon > 180, lon - 360, lon)
    order = np.argsort(lon); lon = lon[order]; field = field[:, order]
    lat_order = np.argsort(lat); lat = lat[lat_order]; field = field[lat_order]
    out = np.full(len(pts), np.nan)
    for k, (x, y) in enumerate(zip(pts["lon"].to_numpy(), pts["lat"].to_numpy())):
        for h in halfwidths:
            i0, i1 = np.searchsorted(lat, [y - h, y + h])
            j0, j1 = np.searchsorted(lon, [x - h, x + h])
            block = field[i0:i1, j0:j1]
            if block.size and np.isfinite(block).any():
                out[k] = np.nanmean(block)
                break
    return out

def main():
    pts = pd.read_csv("global_grid_points_1deg.csv")
    print(f"{len(pts)} present-day land cells")

    print("PET 1970-2000 (WorldClim, Hargreaves)")
    pet0, wlat, wlon = worldclim_pet()
    pet0_cells = cell_means(pet0, wlat, wlon, pts)

    have_nex = all(os.path.exists(os.path.join(NEX_DIR, f"{m}_{p}.npz"))
                   for m in MODELS for p in ["hist"] + SSPS)
    if have_nex:
        hist = {m: np.load(os.path.join(NEX_DIR, f"{m}_hist.npz")) for m in MODELS}
    else:
        print(f"WARNING: nex_wetdays.py summaries not all in {NEX_DIR} -- "
              "wet days left at present-day values (PET check only)")

    for ssp in SSPS:
        print(f"\n== {ssp}")
        pets = []
        for m in MODELS:
            p, _, _ = worldclim_pet(m, ssp)
            pets.append(cell_means(p, wlat, wlon, pts))
            print(f"  {m}: median PET ratio {np.nanmedian(pets[-1] / pet0_cells):.3f}")
        pet_ratio = np.nanmean(pets, axis=0) / pet0_cells
        n_nochange = (~np.isfinite(pet_ratio)).sum()
        if n_nochange:
            print(f"  {n_nochange} cells with no WorldClim data within 3 deg: PET unchanged")
        pet_ratio = np.where(np.isfinite(pet_ratio), pet_ratio, 1.0)

        if have_nex:
            dws = []
            for m in MODELS:
                f = np.load(os.path.join(NEX_DIR, f"{m}_{ssp}.npz"))
                d = 365 * (f["wet_frac"] - hist[m]["wet_frac"])
                dws.append(cell_means(d, f["lat"], f["lon"], pts))
                print(f"  {m}: median wet-day change {np.nanmedian(dws[-1]):+.1f} d/yr")
            dws = np.array(dws)
            d_wet = np.nan_to_num(np.nanmean(dws, axis=0))
            n_drier = (dws < 0).sum(axis=0)
        else:
            d_wet = np.zeros(len(pts)); n_drier = np.full(len(pts), -1)

        out = pd.DataFrame({
            "lon": pts["lon"], "lat": pts["lat"],
            "wet": np.clip(np.rint(pts["wet"] + d_wet), 0, 365).astype(int),
            "gamma": pts["gamma"] * pet_ratio,
            "wet_now": pts["wet"], "gamma_now": pts["gamma"],
            "d_wet": d_wet, "pet_ratio": pet_ratio, "n_drier": n_drier})
        fn = f"global_grid_points_1deg_{ssp}.csv"
        out.to_csv(fn, index=False)
        print(f"  ensemble: PET ratio median {np.median(pet_ratio):.3f} "
              f"(5-95%: {np.percentile(pet_ratio, 5):.3f}-{np.percentile(pet_ratio, 95):.3f}), "
              f"wet-day change median {np.median(d_wet):+.1f} d/yr")
        print(f"  gamma > 3 (outside the phase table): now {(pts['gamma'] > 3).sum()}, "
              f"future {(out['gamma'] > 3).sum()} cells")
        print(f"  wrote {fn}")
    if not have_nex:
        sys.exit("\nPET part done; rerun once the NEX wet-day summaries are in place.")

if __name__ == "__main__":
    main()

import datetime as dt
import os
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import numcodecs
import numpy as np
import rasterio
from rasterio.transform import from_origin

BASE = ("https://storage.googleapis.com/weatherbench2/datasets/era5/"
        "1959-2023_01_10-wb13-6h-1440x721.zarr/")
OUTDIR = "era5_wetdays_wb2"
WET_M = 0.001
WORKERS = int(os.environ.get("WORKERS", 12))
codec = numcodecs.Blosc()

def get(path, tries=6):
    for k in range(tries):
        try:
            with urllib.request.urlopen(BASE + path, timeout=60) as r:
                return r.read()
        except Exception:
            if k == tries - 1:
                raise
            time.sleep(2 ** k)

def array(path, dtype):
    return np.frombuffer(codec.decode(get(path)), dtype)

lat, lon = array("latitude/0", "<f4"), array("longitude/0", "<f4")
assert lat.size == 721 and lon.size == 1440 and lon[0] == 0 and np.allclose(np.diff(lon), 0.25)
t0 = array("time/0", "<i8")
assert t0[0] == 0 and (np.diff(t0) == 6).all()

def wet_on(day):
    stamp = dt.datetime.combine(day + dt.timedelta(days=1), dt.time())
    i = int((stamp - dt.datetime(1959, 1, 1)).total_seconds() // 3600 // 6)
    p = array(f"total_precipitation_24hr/{i}.0.0", "<f4").reshape(721, 1440)
    if not np.isfinite(p).all():
        raise RuntimeError(f"{day}: missing values")
    return p >= WET_M

years = [int(a) for a in sys.argv[1:]]
os.makedirs(OUTDIR, exist_ok=True)
for y in range(years[0], years[-1] + 1):
    out = f"{OUTDIR}/wetfrac_{y}.tif"
    if os.path.exists(out):
        print(f"{y}: done already")
        continue
    start = time.time()
    days = [dt.date(y, 1, 1) + dt.timedelta(d) for d in range((dt.date(y + 1, 1, 1) - dt.date(y, 1, 1)).days)]
    count = np.zeros((721, 1440), np.int32)
    with ThreadPoolExecutor(WORKERS) as ex:
        for j in range(0, len(days), 48):
            for w in ex.map(wet_on, days[j:j + 48]):
                count += w
    frac = (count / len(days)).astype("float32")
    if lat[0] < lat[-1]:
        frac = frac[::-1]
    frac = np.roll(frac, 720, axis=1)
    with rasterio.open(out + ".part", "w", driver="GTiff", height=721, width=1440, count=1, dtype="float32",
                       crs="EPSG:4326", transform=from_origin(-180.125, 90.125, 0.25, 0.25), compress="deflate") as r:
        r.write(frac, 1)
    os.replace(out + ".part", out)
    print(f"{y}: {len(days)} days, mean wet fraction {frac.mean():.3f}, {(time.time()-start)/60:.1f} min", flush=True)

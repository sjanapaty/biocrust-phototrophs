import os

import pandas as pd

from map_edges import GRIDS, snap

HERE = os.path.dirname(os.path.abspath(__file__))
PHASE_DIR = os.path.expanduser(os.environ.get("PHASE_DIR", os.path.join(HERE, "phase_tables")))
OUT_DIR = os.path.expanduser(os.environ.get("OUT_DIR", HERE))
RESULT = ["category", "tau", "frac_censored", "frac_succession"]
OUT = {"present": "global_map_lookup.csv", "ssp245": "global_map_lookup_ssp245.csv"}

def load(fn, source):
    d = pd.read_csv(os.path.join(PHASE_DIR, fn))
    bad = d["category"].isin(["missing", "failed"])
    if bad.any():
        raise SystemExit(f"{fn}: {bad.sum()} points are missing/failed")
    d["kw"], d["kg"] = (d.wet * 1e4).round().astype(int), (d.gamma * 1e4).round().astype(int)
    d["source"] = source
    return d[["kw", "kg", "source"] + RESULT]

points = pd.concat([load("phase_gamma_wet_I0p001.csv", "table"),
                    load("phase_gamma_wet_I0p001_edges.csv", "edges")])
assert not points.duplicated(["kw", "kg"]).any()

for name, fn in GRIDS.items():
    cells = pd.read_csv(os.path.join(HERE, fn))[["lon", "lat", "wet", "gamma"]]
    cells["table_wet"], cells["table_gamma"], in_table = snap(cells.wet, cells.gamma)
    cells["kw"] = (cells.table_wet * 1e4).round().astype(int)
    cells["kg"] = (cells.table_gamma * 1e4).round().astype(int)
    out = cells.merge(points, on=["kw", "kg"], how="left", validate="many_to_one")
    if out.category.isna().any():
        raise SystemExit(f"{name}: {out.category.isna().sum()} cells have no simulated point")
    assert ((out.source == "table").to_numpy() == in_table).all()
    path = os.path.join(OUT_DIR, OUT[name])
    out[["lon", "lat", "wet", "gamma"] + RESULT + ["table_wet", "table_gamma", "source"]].to_csv(path, index=False)
    print(f"\n{name}: {len(out)} cells {out.source.value_counts().to_dict()}")
    print(out.category.value_counts().to_string())
    print("wrote", path)

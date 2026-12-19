import os

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import shapely
from shapely import STRtree

ECOREGIONS = os.path.expanduser(
    os.environ.get("ECOREGIONS", "~/Downloads/resolve_ecoregions_2017.parquet"))
CELLS = os.environ.get("CELLS", "global_map_lookup.csv")
OUT = os.environ.get("OUT", "global_map_biomes.csv")

t = pq.read_table(ECOREGIONS, columns=["ECO_NAME", "BIOME_NUM", "BIOME_NAME", "SHAPE"])
polys = shapely.from_wkb(np.array(t["SHAPE"].to_pylist(), dtype=object))
eco = np.array(t["ECO_NAME"].to_pylist(), dtype=object)
bnum = np.array(t["BIOME_NUM"].to_pylist(), dtype=float)
bname = np.array(t["BIOME_NAME"].to_pylist(), dtype=object)
print(f"{len(polys)} ecoregions from {ECOREGIONS}")

cells = pd.read_csv(CELLS)[["lon", "lat"]]
pts = shapely.points(cells["lon"].values, cells["lat"].values)
pi, gi = STRtree(polys).query(pts, predicate="intersects")
first = pd.Series(gi, index=pi).groupby(level=0).first()

cells["biome_num"] = np.nan
cells["biome_name"] = ""
cells["eco_name"] = ""
cells.loc[first.index, "biome_num"] = bnum[first.values]
cells.loc[first.index, "biome_name"] = bname[first.values]
cells.loc[first.index, "eco_name"] = eco[first.values]

cells.to_csv(OUT, index=False)
print(f"{len(cells)} cells, {len(first)} matched, {len(cells) - len(first)} in no polygon")
print(cells["biome_name"].replace("", "(none)").value_counts().to_string())
print(f"wrote {OUT}")

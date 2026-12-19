import os
import numpy as np
import pandas as pd
pd.set_option("display.width", 200, "display.max_columns", 20)
from map_edges import snap

D = os.path.expanduser(os.environ.get("PHASE_DIR", "phase_tables"))
rd = lambda f: pd.read_csv(os.path.join(D, f))
S = {"bare": "bare", "bare_B0_mix": "bare", "bare_B1_mix": "bare", "bare_B0_B1_mix": "bare",
     "cyanobacteria": "B0", "moss": "B1", "coexistence_involved": "coex", "true_bistable": "bistable"}
ORDER = ["bare", "B0", "coex", "bistable", "B1"]
state = lambda c: pd.Categorical(c.map(S), categories=ORDER)

print("=== Fig 2: % of phase-diagram cells in each state (2,500 cells each)")
for lab, tag in [("A I=.001 m0=.03", "_I0p001"), ("B I=.01  m0=.03", "_I0p01"),
                 ("C I=.001 m0=.02", "_I0p001_m0p02"), ("D I=.001 m0=.05", "_I0p001_m0p05")]:
    t = rd(f"phase_gamma_wet{tag}.csv"); t["s"] = state(t.category)
    print(lab, (100 * t.s.value_counts(normalize=True).reindex(ORDER)).round(1).to_dict(),
          "| bare up to wet =", round(t[t.s == "bare"].wet.max(), 1),
          "| all-bare up to", round(t[t.category == "bare"].wet.max(), 1))
t = rd("phase_gamma_wet_I0p001.csv"); t["s"] = state(t.category)

print("\n=== Fig 1C (25 yr)")
y = rd("phase_gamma_wet_I0p001_y50.csv")
for c in ["category_y25", "category"]:
    print(c, y[c].value_counts().to_dict())

print("\n=== tau (yr), Fig 1E")
tau = t[t.tau > 0].tau / 365
m = t[(t.s == "B1")].tau / 365
print("all tau>0: n", len(tau), tau.describe().round(1).to_dict()); print("B1 cells only", m.describe().round(1).to_dict())
print("censored fraction among tau>0 cells:", (t[t.tau > 0].frac_censored > 0).mean().round(2))

print("\n=== Sites (nearest point of the phase table, as fig1.R)")
s = pd.read_csv("site_climate.csv")
w, g = np.sort(t.wet.unique()), np.sort(t.gamma.unique())
t["k"] = list(zip(np.searchsorted(w, t.wet), np.searchsorted(g, t.gamma)))
lut = t.set_index("k").s
s["p"] = [lut[(int(np.clip(round(a / w[1]), 0, 49)), int(np.clip(round(b / g[1]), 0, 49)))] for a, b in zip(s.wet, s.gamma)]
print("sites outside table: wet>303 %d, gamma>3.03 %d, wet<5.5 %d" % ((s.wet > 303).sum(), (s.gamma > 3.03).sum(), (s.wet < 5.5).sum()))
print(pd.crosstab(s.p, s.category))
q = s[s.p.isin(["B0", "B1"])]
print("accuracy outside coex %.3f (n=%d); correct/all %.3f" % ((q.p.astype(str) == q.category).mean(), len(q), (s.p.astype(str) == s.category).mean()))
for k in ["B0", "B1"]:
    tp = ((s.p.astype(str) == k) & (s.category == k)).sum()
    print(k, "precision %.3f recall %.3f (all) %.3f (outside coex)" % (tp / (s.p.astype(str) == k).sum(), tp / (s.category == k).sum(), tp / (q.category == k).sum()))

print("\n=== World map")
bio = pd.read_csv("global_map_biomes.csv")[["lon", "lat", "biome_name"]]
G = {"Deserts & Xeric Shrublands": "Desert", "Boreal Forests/Taiga": "Boreal forest", "Tundra": "Tundra",
     "Temperate Grasslands, Savannas & Shrublands": "Grassland",
     "Tropical & Subtropical Grasslands, Savannas & Shrublands": "Grassland",
     "Mediterranean Forests, Woodlands & Scrub": "Mediterranean"}
for b in ["Moist Broadleaf", "Dry Broadleaf", "Coniferous"]: G[f"Tropical & Subtropical {b} Forests"] = "Tropical forest"
for b in ["Broadleaf & Mixed", "Conifer"]: G[f"Temperate {b} Forests"] = "Temperate forest"
def cells(fn):
    d = pd.read_csv(fn).merge(bio, on=["lon", "lat"], how="left", validate="one_to_one")
    r = np.radians
    d["area"] = 6371.0088**2 * r(1) * (np.sin(r(d.lat + .5)) - np.sin(r(d.lat - .5))) / 1e6
    d["s"] = state(d.category); d["biome"] = d.biome_name.map(G); d["tau_yr"] = d.tau / 365
    return d
P, F = cells("global_map_lookup.csv"), cells("global_map_lookup_ssp245.csv")
assert (P[["lon", "lat"]] == F[["lon", "lat"]]).all().all()
pct = lambda a: (100 * a / a.sum()).round(1).to_dict()
for n, d in [("present", P), ("ssp245", F)]:
    print(n, "% of land area", pct(d.groupby("s", observed=False).area.sum()), "% of cells", pct(d.s.value_counts()))
    print("  outside phase table: %d cells (%.1f%%)" % ((d.source == "edges").sum(), 100 * (d.source == "edges").mean()))
tab = P.pivot_table(index="biome", columns="s", values="area", aggfunc="sum", observed=False).fillna(0)
print((100 * tab.div(tab.sum(axis=1), axis=0)).round(1))
print("area per state, share by biome (%)"); print((100 * tab / tab.sum()).round(1))
all_b = P.assign(b=P.biome_name.fillna("(none)")).pivot_table(index="b", columns="s", values="area", aggfunc="sum", observed=False).fillna(0)
all_b["total"] = all_b.sum(axis=1)
print("every RESOLVE biome, 10^6 km2"); print(all_b.round(2))
print("B1 share of forest+tundra groups pooled: %.1f%%" % (100 * tab.loc[["Boreal forest", "Temperate forest", "Tropical forest", "Tundra"], "B1"].sum() / tab.loc[["Boreal forest", "Temperate forest", "Tropical forest", "Tundra"]].to_numpy().sum()))

print("\n=== Change under SSP2-4.5")
ch = P.s.astype(str) != F.s.astype(str)
print("cells changed %d of %d = %.1f%%; %.1f%% of land area" % (ch.sum(), len(P), 100 * ch.mean(), 100 * P.area[ch].sum() / P.area.sum()))
T = pd.DataFrame({"a": P.s.astype(str), "b": F.s.astype(str), "area": P.area, "biome": P.biome, "bn": P.biome_name})[ch.values]
x = T.groupby(["a", "b"]).area.agg(["size", "sum"]).sort_values("sum", ascending=False)
x["%cells"] = 100 * x["size"] / len(T); x["%area"] = 100 * x["sum"] / T.area.sum(); print(x.round(1))
rank = {"bare": 0, "B0": 1, "coex": 2, "bistable": 2, "B1": 3}
d = T.b.map(rank) - T.a.map(rank)
for n, k in [("towards earlier stage", d < 0), ("towards later", d > 0), ("coex<->bistable", d == 0)]:
    print("%s: %d cells (%.1f%%), %.2f x10^6 km2 (%.1f%%)" % (n, k.sum(), 100 * k.mean(), T.area[k].sum(), 100 * T.area[k].sum() / T.area.sum()))
tf = F.pivot_table(index="biome", columns="s", values="area", aggfunc="sum", observed=False).fillna(0)
print("net change 10^6 km2"); print((tf - tab).round(2))
print("net change, all land", (F.groupby("s", observed=False).area.sum() - P.groupby("s", observed=False).area.sum()).round(2).to_dict())
print("changed area by biome, % of changed"); print((100 * T.fillna({"bn": "(none)"}).groupby("bn").area.sum() / T.area.sum()).round(1).sort_values(ascending=False))
print("B0<->B1 directly:", len(T[(T.a == "B0") & (T.b == "B1") | (T.a == "B1") & (T.b == "B0")]))
dw, pr = (lambda q: (q.d_wet, q.pet_ratio))(pd.read_csv("global_grid_points_1deg_ssp245.csv"))
print("median d_wet %.1f, median PET ratio %.3f" % (dw.median(), pr.median()))

print("\n=== Is the projected change real or run-to-run noise?")
dn, dg = F.wet - P.wet, F.gamma - P.gamma
drier, wetter = (dn <= 0) & (dg >= 0), (dn >= 0) & (dg <= 0)
R = F.s.astype(str).map(rank) - P.s.astype(str).map(rank)
for n, k in [("all cells", dn == dn), ("drier on both axes", drier), ("wetter on both axes", wetter), ("mixed", ~drier & ~wetter)]:
    print("%s: %d cells, later %d, earlier %d" % (n, k.sum(), ((R > 0) & k).sum(), ((R < 0) & k).sum()))
same = (P.table_wet == F.table_wet) & (P.table_gamma == F.table_gamma)
print("cells matched to the same simulated point in both periods: %.0f%%" % (100 * same.mean()))

print("\n=== Biomes left out of Fig 3B/D")
P["b2"] = P.biome.fillna(P.biome_name.where(P.biome_name.notna(), "(no ecoregion / N/A)")); F["b2"] = P.b2
a, b = (d.pivot_table(index="b2", columns="s", values="area", aggfunc="sum", observed=False).fillna(0) for d in (P, F))
print(a.assign(total=a.sum(axis=1)).round(2)); print("net change"); print((b - a).round(2))
z = a.drop(index="(no ecoregion / N/A)"); print("B0 share by biome, all land with a biome"); print((100 * z.B0 / z.B0.sum()).round(1).to_dict())
cb = z.coex + z.bistable; print("coex+bistable share", (100 * cb / cb.sum()).round(1).to_dict())
grp = tab.coex + tab.bistable; print("same, seven groups", (100 * grp / grp.sum()).round(1).to_dict())
print("total area", P.area.sum().round(1), "| with a biome", z.to_numpy().sum().round(1), "| seven groups", tab.to_numpy().sum().round(1))

print("\n=== Rainfall check: 75 cells at 250 and 1,000 mm/yr vs 500 (same storms, depths scaled)")
t["kk"] = list(zip(t.wet.round(4), t.gamma.round(4)))
for mm in ["P250", "P1000"]:
    v = rd(f"phase_gamma_wet_I0p001_{mm}.csv"); v["kk"] = list(zip(v.wet.round(4), v.gamma.round(4)))
    v["s2"] = state(v.category); m = v.merge(t[["kk", "s"]], on="kk", validate="one_to_one")
    d = m.s2.astype(str).map(rank) - m.s.astype(str).map(rank)
    print(mm, "unchanged %d of %d; earlier stage %d, later %d" % ((m.s2.astype(str) == m.s.astype(str)).sum(), len(m), (d < 0).sum(), (d > 0).sum()))
    for lo, hi in [(0, 83), (83, 167), (167, 301)]:
        k = (m.wet > lo) & (m.wet <= hi); print("   wet %d-%d: changed %d of %d" % (lo, hi, (k & (m.s2.astype(str) != m.s.astype(str))).sum(), k.sum()))

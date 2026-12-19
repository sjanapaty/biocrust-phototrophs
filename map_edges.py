import numpy as np
import pandas as pd

GRID_N, WET_MAX, GAMMA_MAX = 50, 300.0, 3.0
DW, DG = WET_MAX / (GRID_N - 1), GAMMA_MAX / (GRID_N - 1)
GRIDS = {"present": "global_grid_points_1deg.csv", "ssp245": "global_grid_points_1deg_ssp245.csv"}

def snap(wet, gamma):
    wet, gamma = np.asarray(wet, float), np.asarray(gamma, float)
    assert np.allclose(wet, np.rint(wet)), "map wet days should be whole numbers"
    dry = (wet >= 1) & (wet <= 5)
    w = np.where(dry, wet, np.rint(wet / DW) * DW)
    row = np.rint(gamma / DG)
    in_table = ~dry & (np.rint(wet / DW) <= GRID_N - 1) & (row <= GRID_N - 1)
    return np.round(w, 6), np.round(row * DG, 6), in_table

if __name__ == "__main__":
    need = []
    for name, fn in GRIDS.items():
        d = pd.read_csv(fn)
        w, g, ok = snap(d.wet, d.gamma)
        print(f"{name}: {len(d)} cells, {(~ok).sum()} outside the table ({100 * (~ok).mean():.1f}%)")
        need.append(pd.DataFrame({"wet": w[~ok], "gamma": g[~ok]}))
    p = pd.concat(need).drop_duplicates().sort_values(["wet", "gamma"]).reset_index(drop=True)
    p["reason"] = np.select([p.wet <= 5, p.gamma > GAMMA_MAX + 1e-6], ["dry", "evaporative"], "wet")
    p.to_csv("map_edge_points.csv", index=False)
    print(f"map_edge_points.csv: {len(p)} points", p.reason.value_counts().to_dict(),
          f"| wet to {p.wet.max():.0f}, gamma to {p.gamma.max():.2f}")
    idx = [c * GRID_N + r for c in range(1, GRID_N, 2) for r in (8, 25, 41)]
    with open("precip_check_indices.txt", "w") as f:
        f.write("\n".join(map(str, sorted(idx))) + "\n")
    print(f"precip_check_indices.txt: {len(idx)} cells, gamma =", [round(r * DG, 2) for r in (8, 25, 41)])

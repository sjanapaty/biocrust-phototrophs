Code and data for *A C-N-Water Model Predicts the Global Distribution of Biocrust Phototrophs*.

## Requirements

- Python 3 with numpy, scipy, pandas, rasterio, shapely
- R with ggplot2, cowplot, patchwork, deSolve, sf, rnaturalearth, terra

## Redrawing the figures

All the phase tables the paper uses are in `phase_tables/`, so the figures can be redrawn without running any simulations. 

| Figure | Command | Inputs |
|---|---|---|
| Fig 1 | `Rscript fig1.R` | `phase_tables/`, `site_climate.csv`, `main_figure_merged.R`, `phase_lib.R` (reruns a 110-year simulation, about 5 min) |
| Fig 2 | `Rscript fig2_phase.R` | `phase_tables/`, `phase_lib.R` |
| Fig 3 | `Rscript fig3.R` | `global_map_lookup.csv`, `global_map_lookup_ssp245.csv`, `global_map_biomes.csv`, `site_climate.csv` |

Use `run_all.sh` to rerun the simulations behind each table:

```
./run_all.sh list               # the tables, their settings and what each is used for
./run_all.sh I0p001 test        # a quick check that everything runs
./run_all.sh I0p001             # run one table on this machine
./run_all.sh I0p001 slurm       # or as a Slurm array job, then: ./run_all.sh I0p001 merge
```

The model itself is in `succession_phase_diagram_row1.py`, `succession_phase_diagram_row2.py` and `tau_lib.py`, with parameters in `r_params.py`. `run_phase_diagram.py` runs a table and `merge_phase_diagram.py` merges the components.

## Climate data and maps

These scripts replicate the climate inputs:

- `era5_wetdays_wb2.py`, `make_wetdays_year.R`: wet days per year from ERA5, 1995–2014
- `make_land_maps_0p25deg.R`, `make_land_maps_1deg.R`: land-masked 0.25° and 1° maps, and `global_grid_points_1deg.csv`
- `make_future_climate.py`, `nex_wetdays.py`: SSP2-4.5 climate, giving `global_grid_points_1deg_ssp245.csv`
- `map_edges.py`: map cells outside the phase-table grid (`map_edge_points.csv`) and the points used for the rainfall check (`precip_check_indices.txt`)
- `global_map_lookup.py`: matches each map cell to the phase tables
- `make_global_map_biomes.py`: assigns a biome to each cell
- `extract_site_climate.py`: climate at the field sites (`site_climate.csv`)

`evap_rate_0p25deg.tif` is the evaporation-rate map.

## License

MIT; see `LICENSE`.

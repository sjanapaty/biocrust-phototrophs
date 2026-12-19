# Biocrust phototrophs: a carbon-nitrogen-water model

Code and data for *A C-N-Water Model Predicts the Global Distribution of Biocrust Phototrophs*.

The model simulates cyanobacteria and moss on a daily time step with stochastic rainfall. The phase tables give the predicted community at each point in climate space, set by the number of wet days and by gamma (evaporative demand). Matching each land cell's climate to these tables produces the global maps.

## Requirements

- Python 3 with numpy, scipy, pandas, rasterio, shapely
- R with ggplot2, cowplot, patchwork, deSolve, sf, rnaturalearth, terra

## Redrawing the figures

All the phase tables the paper uses are in `phase_tables/`, so the figures can be redrawn without running any simulations. Run each command from the repository root.

| Figure | Command | Inputs |
|---|---|---|
| Fig 1 | `Rscript fig1.R` | `phase_tables/`, `site_climate.csv`, `main_figure_merged.R`, `phase_lib.R` (reruns a 110-year simulation, about 5 min) |
| Fig 2 | `Rscript fig2_phase.R` | `phase_tables/`, `phase_lib.R` |
| Fig 3 | `Rscript fig3.R` | `global_map_lookup.csv`, `global_map_lookup_ssp245.csv`, `global_map_biomes.csv`, `site_climate.csv` |

`python3 paper_numbers.py` prints the numbers quoted in the text.

## Regenerating the phase tables

Use `run_all.sh` to rerun the simulations behind each table:

```
./run_all.sh list               # the tables, their settings and what each is used for
./run_all.sh I0p001 test        # a quick check that everything runs
./run_all.sh I0p001             # run one table on this machine
./run_all.sh I0p001 slurm       # or as a Slurm array job, then: ./run_all.sh I0p001 merge
```

Each table is a 50 × 50 grid with 6 replicates, simulated for 100 years. On one machine a full table takes many CPU-hours, so a cluster is the practical way to run it. Every point is seeded by its index, so the results do not depend on how the work is split up. Output goes to `results/`.

The model itself is in `succession_phase_diagram_row1.py`, `succession_phase_diagram_row2.py` and `tau_lib.py`, with parameters in `r_params.py`. `run_phase_diagram.py` runs a table and `merge_phase_diagram.py` assembles the pieces.

## Climate data and maps

These scripts rebuild the climate inputs. They download source data, and some need several GB.

- `era5_wetdays_wb2.py`, `make_wetdays_year.R`: wet days per year from ERA5, 1995–2014
- `make_land_maps_0p25deg.R`, `make_land_maps_1deg.R`: land-masked 0.25° and 1° maps, and `global_grid_points_1deg.csv`
- `make_future_climate.py`, `nex_wetdays.py`: SSP2-4.5 climate, giving `global_grid_points_1deg_ssp245.csv`
- `map_edges.py`: map cells outside the phase-table grid (`map_edge_points.csv`) and the points used for the rainfall check (`precip_check_indices.txt`)
- `global_map_lookup.py`: matches each map cell to the phase tables
- `make_global_map_biomes.py`: assigns a biome to each cell
- `extract_site_climate.py`: climate at the field sites (`site_climate.csv`)

`evap_rate_0p25deg.tif` is the evaporation-rate map that these scripts read.

## License

MIT; see `LICENSE`.

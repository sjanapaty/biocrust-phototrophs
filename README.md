Code and data for *A C-N-Water Model Predicts the Global Distribution of Biocrust Phototrophs*.

To redraw the figures, see the files below:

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

The model code is in `succession_phase_diagram_row1.py`, `succession_phase_diagram_row2.py` and `tau_lib.py`. Parameters are in `r_params.py`.

The climate inputs into the map are `era5_wetdays_wb2.py` and `make_wetdays_year.R` for wet days per year from ERA5 (1995–2014); make_future_climate.py` and `nex_wetdays.py` for SSP2-4.5 climate; `extract_site_climate.py`, which contains the climate data from the field sites; and `evap_rate_0p25deg.tif` for the evaporation-rate map. Other files necessary to assemble the global map are:

- `make_land_maps_0p25deg.R`
- `make_land_maps_1deg.R`
- `global_grid_points_1deg.csv`
- `map_edges.py` and `map_edge_points.csv`
- `global_map_lookup.py`
- `make_global_map_biomes.py`


## License

MIT; see `LICENSE`.

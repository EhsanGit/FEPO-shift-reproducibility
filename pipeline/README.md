# Analysis pipeline

The scripts in `analysis/` compute all results of the manuscript from the FEPO output ([doi:10.5281/zenodo.24108130](https://doi.org/10.5281/zenodo.24108130)). `build_data.py` then collects the plotting-stage data in `data/maps/` and `data/tables/`. They are the scripts used for the study on the EVE cluster of the UFZ. The only changes are these:

- The shift metrics can read the mask of the Iberian Peninsula from `data/static/roi_mask_iberia.nc`, instead of building it from the HydroBASINS outline.
- The folder of the FEPO input fields is an argument of `fepo_climate_drivers.py` (`--fepo_input`).
- `fepo_wet_dry.py` runs without the climate files and then computes only the leave-one-year-out trends.

The usage lines in the docstrings keep the paths on EVE. `run_pipeline.py` runs all steps with the paths of this repository:

```bash
python download_data.py                    # FEPO output into data/fepo_output/
python pipeline/run_pipeline.py            # analysis into work/
python build_data.py --src work            # plotting-stage data into data/
```

The first two steps read all daily FEPO files (24 files, about 15 GB) and take one to two hours on one core with about 20 GB of memory. The yearly results are cached in `work/`, so a rerun only computes what is missing; `--from N` restarts at step N. All steps used the conda environment of `environment.yml` (Python 3.10, numpy 2.2, pandas 2.3, scipy 1.15, xarray 2025.6, dask 2025.12).

## Steps

| Step | Script | Output in `work/` | Content |
|---|---|---|---|
| 1 | `fepo_shift_multiyear.py` (uses `fepo_spatiotemporal_shift_revised.py`) | `fepo_shift_multiyear_thr{1,0.5,2}/` | density-weighted centroid, northern front (95th percentile of the density-weighted latitude above the threshold) and occupied area on the 15th of each month, yearly means for the whole year and April–October, Theil–Sen trends, Mann–Kendall and Pettitt tests, for the thresholds 1 (main), 0.5 and 2 |
| 2 | `fepo_diagnostics.py` | `fepo_diagnostics_thr1/` | yearly maps: mean April–October log density, density on the 15th of each month, hotspot frequency and intensity, probability of presence, season start and end; per year: means over the Iberian Peninsula and the density-weighted mean elevation (`data/static/elevation.nc`) |
| 3 | `fepo_hotspot_clusters.py`, `fepo_cluster_shift.py` | `fepo_hotspot_clusters/` | hotspots of each year (10 % highest cells of the range), persistent hotspots (at least half of the years), clusters (at least 100 connected cells), latitudinal profile; per cluster the yearly centroid and front of the hotspots inside its zone (20 cells) and their trends |
| 4 | `fepo_climate_drivers.py`, `fepo_climate_trend.py` | `fepo_climate_drivers/` | April–October temperature, precipitation and soil water of the FEPO input per year, their trends, and their relation to the change of the densities. Needs `--fepo-input` (not public) |
| 5 | `fepo_wet_dry.py` | `fepo_wet_dry/` | leave-one-year-out trends of the fronts and centroids; with the climate of step 4 also the wet and dry years |
| 6 | `fepo_elevation_trend.py`, `fepo_period_length.py` | `fepo_diagnostics_thr1/elevation_trend.csv`, `fepo_period_length/` | trend of the density-weighted mean elevation; sensitivity to the length of the early and late periods (3, 5, 7, 10 years) |
| 7 | `fepo_fdr.py` | `fepo_hotspot_clusters/fdr.csv` | Benjamini–Hochberg q-values of all trend tests, one family per table or figure |
| 8 | `fepo_hotspot_clusters.py`, `fepo_cluster_shift.py` | `fepo_sensitivity/top*_p*/`, `fepo_sensitivity/buffer{10,40}/` | other hotspot definitions (share 5 or 20 %, persistence 0.3 or 0.7) and zones of 10 and 40 cells |
| 9 | `fepo_sensitivity.py` | `fepo_sensitivity/` | summary tables of the threshold and hotspot sensitivity |

`trendtest.py` holds the trend test used by all scripts: the Theil–Sen slope and the Mann–Kendall test after trend-free prewhitening (Yue et al. 2002), and the Benjamini–Hochberg q-values. `figures/style.py` is the plotting style of the working figures that steps 3 and 4 write to `work/figures/`; the manuscript figures are made by `scripts/` from `data/`.

## Inputs besides the FEPO output

- `data/static/roi_mask_iberia.nc`: mask of the Iberian Peninsula on the FEPO grid (cell centres inside the HydroBASINS outline). The FEPO output on Zenodo is already clipped with the same outline.
- `data/static/elevation.nc`: elevation of the mHM input DEM (1/512°) at the nearest point of each FEPO cell.
- Step 4 reads the daily FEPO input fields: `Meteorology/{tavg,tmin,tmax,pre}.nc` (EMO-1) and `Hydrology/SWC_L01.nc`, `SWC_L02.nc` (mHM soil water), scaled to 0–1 as FEPO reads them. They are not public. Without them, step 4 is skipped and `data/` keeps the climate results of the manuscript.

The trap data used in the manuscript are not public and are not part of this repository. These are the FEPO training data (Table 1, sites in Fig. D2) and the CLIMOS light-trap catches of 2023–2024 (Table 4, Fig. D2).

## Check

The whole pipeline was run on EVE from the 24 Zenodo files (checksums verified against the record), with the FEPO input fields for step 4, followed by `build_data.py` (2 h 8 min on one core). All maps and 21 of the 28 tables in `data/` are identical to that run; six tables differ by less than 1e-10, from the order of floating-point sums. `diag_yearly.csv` is taken from that run: in the earlier files, the column `mean_p_pres_apr_oct` of some years came from a previous formula of the probability of presence. This column is not used in the manuscript, and all its other columns agree.

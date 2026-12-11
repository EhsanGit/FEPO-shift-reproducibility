# FEPO shift: reproducing the figures and tables

This repository contains the code to reproduce the figures, tables and statistics of

> Modiri, E., Soheili, M., Maia, C., Berriatua, E., Blesic, S., and Samaniego, L.: *Climate-driven redistribution of predicted phlebotomine sand fly densities in the Iberian Peninsula*, Climatic Change (submitted).

The study analyses the daily densities of *Phlebotomus papatasi*, *P. perniciosus* and *P. sergenti* predicted by the FEPO model (Sandfly Extreme Population Prediction model, [doi:10.5281/zenodo.24088777](https://doi.org/10.5281/zenodo.24088777)) on a 1/64° grid of the Iberian Peninsula for 1999–2022. From the April–October densities it computes the density-weighted centroid, the northern front, the occupied area and the density-weighted mean elevation of each species and their trends. It also identifies persistent hotspots and follows their movement, compares the early (1999–2005) and late (2016–2022) periods along the latitude, and relates the changes to the climate of the model input.

The analysis starts from the FEPO output, which is archived on Zenodo ([doi:10.5281/zenodo.24108130](https://doi.org/10.5281/zenodo.24108130), about 15 GB). The data at the plotting stage, about 14 MB, are part of this repository. All figures and tables can therefore be made without downloading the FEPO output.

## Quick start

```bash
git clone https://github.com/EhsanGit/FEPO-shift-reproducibility.git
cd FEPO-shift-reproducibility
conda env create -f environment.yml
conda activate fepo_shift
python run_all.py            # all figures and tables into output/, from data/maps/ and data/tables/
```

Each script can also be run on its own, for example `python scripts/fig03_hotspot_clusters.py`. Figures are written to `output/figures/` (PNG at 300 dpi and PDF) under the file names of the manuscript. Tables are written to `output/tables/` as CSV and as LaTeX rows in the format of the manuscript. A full `run_all.py` takes about two minutes.

To redo the analysis from the FEPO output:

```bash
python download_data.py              # FEPO output from Zenodo into data/fepo_output/ (about 15 GB)
python pipeline/run_pipeline.py      # analysis into work/ (one to two hours, about 20 GB of memory)
python build_data.py --src work      # plotting-stage data into data/maps/ and data/tables/
python run_all.py
```

## Contents

```
fshift/              shared helpers: paths, plotting style, number formats of the tables
scripts/             one script per figure or table (list below)
data/maps/           plotting-stage maps (netCDF)
data/tables/         plotting-stage tables of the analysis (CSV)
data/static/         mask and elevation on the FEPO grid, used by pipeline/
download_data.py     fetches the FEPO output from Zenodo into data/fepo_output/
build_data.py        builds data/maps/ and data/tables/ from the analysis output
run_all.py           runs every script in scripts/ in order
pipeline/            the analysis from the FEPO output to the plotting-stage data (see pipeline/README.md)
environment.yml      conda environment
```

### Figures and tables

| Script | Manuscript item | Output |
|---|---|---|
| `fig01_change_maps.py` | Fig. 1: change of the mean April–October log density, 1999–2005 to 2016–2022 | `fig_change_maps` |
| `fig02_profiles.py` | Fig. 2: latitudinal profiles of the density change and trend, and of the change of temperature, precipitation and soil water | `fig_profiles` |
| `fig03_hotspot_clusters.py` | Fig. 3: persistent hotspots, density change and trend per cluster | `fig_hotspot_clusters` |
| `fig04_cluster_shift.py` | Fig. 4: zones of the clusters, yearly hotspot centroids, trends of front and centroid | `fig_cluster_shift` |
| `tab02_trends.py` | Table 2: trends of centroid, front, occupied area and elevation, change points | `tab02_trends.tex/.csv` |
| `tab03_wet_dry.py` | Table 3: densities in wet and dry years per latitude zone; the wet and dry years | `tab03_wet_dry.tex/.csv` |
| `tabA1_threshold.py` | Table A1: trends of front and area for three density thresholds | `tabA1_threshold.tex/.csv` |
| `tabA2_hotspot_definition.py` | Table A2: hotspot clusters for five hotspot definitions | `tabA2_hotspot_definition.tex/.csv` |
| `tabB1_period_length.py` | Table B1: sensitivity to the length of the early and late periods | `tabB1_period_length.tex/.csv` |
| `figC1_hotspot_scheme.py` | Fig. C1: detection and movement of the hotspots on a synthetic field | `fig_hotspot_scheme` |
| `figD1_mean_density.py` | Fig. D1: mean April–October log density | `fig_mean_density` |
| `figD2_zoom_clusters.py` | Fig. D2: hotspot clusters of *P. perniciosus* in the south-east (without the trap sites, see below) | `fig_zoom_clusters` |
| `figD3_climate_change.py` | Fig. D3: change of temperature, precipitation and soil water of the model input | `fig_climate_change` |
| `figD4_phenology.py` | Fig. D4: log density of *P. perniciosus* on the 15th of each month | `fig_phenology` |
| `num_results_text.py` | numbers in the text of Sects. 3.1 and 3.3–3.5 and Appendix A (cluster trends with q < 0.05, size of the zone, climate trends and correlations, leave-one-year-out trends) | `results_text_numbers.txt` |

Not reproduced by this repository:

- Table 1 describes the data and contains no results. Its numbers of training samples and sites come from the FEPO training data.
- Table 4 compares the predicted densities with light-trap catches of 2023–2024 at 131 sites, and Fig. D2 of the manuscript also shows the trap sites of the FEPO training data and of these campaigns. The trap data are not public and are not part of this repository, so `figD2_zoom_clusters.py` draws the figure without the trap sites.
- The climate of the model input (Fig. 2c–e, Fig. D3, Table 3 and the climate numbers of Sect. 3.4) comes from the meteorological and soil water fields that FEPO reads as predictors, which are not public. The plotting-stage results of this step are part of `data/`; `pipeline/run_pipeline.py --fepo-input DIR` recomputes them where the fields are available.

The figure scripts are those used for the manuscript, with only the input and output paths changed.

## Input data

| Folder | Content |
|---|---|
| `data/maps/` | change of the mean density (Fig. 1), clusters and hotspot frequency (Figs. 3, 4, D2), mean density (Fig. D1), seasonal course (Fig. D4), climate change of the model input (Fig. D3) |
| `data/tables/` | shift metrics and trends for the thresholds 0.5, 1 and 2, yearly diagnostics, elevation trend, clusters and their movement, latitudinal profiles, FDR q-values, sensitivity tests, period length, wet and dry years, leave-one-year-out trends, climate trends and correlations |
| `data/static/` | mask of the Iberian Peninsula and elevation on the FEPO grid, for `pipeline/` |
| `data/fepo_output/` | FEPO output from Zenodo, after `download_data.py` (not in the repository) |

`data/README_data.md` describes every file and column. `data/inputs.txt` gives the source of every file with its MD5 checksum.

The maps use coastlines, borders and, in Fig. D2, provincial borders and towns from Natural Earth through cartopy, which downloads them on first use. Figures were checked against those of the manuscript on macOS with the environment above. The manuscript used Helvetica (`.ttf` files in `~/.fonts`); without them, the figures use Arial or DejaVu Sans, which changes the size of the figures by a few pixels.

## Citation

If you use this code, please cite the article and this repository ([doi:10.5281/zenodo.25075842](https://doi.org/10.5281/zenodo.25075842)); see `CITATION.cff`. If you use the FEPO output, please also cite the dataset ([doi:10.5281/zenodo.24108130](https://doi.org/10.5281/zenodo.24108130)).

## Licence

Code: MIT (see `LICENSE`). Data in `data/` and on Zenodo: CC BY 4.0.

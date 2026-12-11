# Plotting-stage data for: Climate-driven redistribution of predicted phlebotomine sand fly densities in the Iberian Peninsula

These files are the input of the figure and table scripts in `scripts/`. They were derived from the FEPO output ([doi:10.5281/zenodo.24108130](https://doi.org/10.5281/zenodo.24108130)) by the analysis in `pipeline/` and collected with `build_data.py`. `inputs.txt` gives the source of every file with its MD5 checksum.

Licence: CC BY 4.0. Author: Ehsan Modiri, Helmholtz Centre for Environmental Research - UFZ (ORCID 0000-0002-4432-0343).

## Conventions

- Species: `sp_00` *Phlebotomus papatasi*, `sp_01` *P. perniciosus*, `sp_02` *P. sergenti* (`sp_03`, *P. tobbi*, appears only in the shift metrics; FEPO predicts no densities for it in the Iberian Peninsula).
- Density: the FEPO output, the log density ln(1 + sand flies per trap per night), written D̃ in the manuscript.
- Grid: the FEPO grid of 1/64° (0.015625°), 499 × 817 cells, 36.0–43.78°N and 9.52°W–3.23°E (cell centres), clipped to the Iberian Peninsula. Coordinates `lat`, `lon` in degrees (WGS84).
- Season: April–October. Early period 1999–2005, late period 2016–2022, all years 1999–2022.
- Threshold: 1 (presence if the log density is at least 1) unless stated otherwise.
- Trends: Theil–Sen slope per decade with the Mann–Kendall p-value after trend-free prewhitening (`pipeline/analysis/trendtest.py`); `p` is that p-value, `q` the Benjamini–Hochberg q-value.
- Latitudes are converted to km with 111.2 km per degree.
- Clusters are numbered from north to south within each species.

## maps/

| File | Variables |
|---|---|
| `change_maps.nc` | `sp_0X_change`: mean log density of the late minus the early period (mean of a year over the 15th of April to October, the dates of the shift metrics); NaN where both are 0 (outside the modelled range). Fig. 1 |
| `clusters.nc` | `sp_0X_hotspot_freq`: share of the years in which the cell is among the 10 % highest cells of the range (NaN outside the range); `sp_0X_cluster`: number of the persistent hotspot cluster (hotspot in at least half of the years, connected cells, at least 100 cells), 0 outside; `sp_0X_change`: mean April–October log density of the late minus the early period. Figs. 3, 4, D2 |
| `mean_density.nc` | `sp_0X_mean`: mean April–October log density 1999–2022; `land`: 1 where FEPO has output. Figs. D1, D2 |
| `phenology.nc` | `sp_01_mid15` (month, lat, lon): log density of *P. perniciosus* on the 15th of each month, mean over 1999–2022. Fig. D4 |
| `climate_change.nc` | change from the early to the late period of the model input: `tavg_K` April–October mean temperature (K), `pre_mm` April–October precipitation (mm), `swc_l01_mm`, `swc_l02_mm` April–October mean soil water at 0–5 and 5–15 cm (mm). Fig. D3 |

## tables/

| File | Columns |
|---|---|
| `metrics_yearly_thr1.csv` | per `year`, `species` and `season` (`year`: all months, `apr_oct`): `n_days` (15th of each month), `lat_centroid`, `lon_centroid` (density-weighted centroid, degrees), `mass` (sum of the weights), `lat_front_q95` (northern front: 95th percentile of the density-weighted latitude of the cells at or above the threshold), `occupied_area_km2_thr1.0` (area at or above the threshold), each the mean over the dates of the season |
| `trends_thr0.5.csv`, `trends_thr1.csv`, `trends_thr2.csv` | trends of these metrics for the thresholds 0.5, 1 and 2, per `species`, `season` and `metric`: `years`, `n`, `slope_per_decade` with its 95 % interval (`slope_lo`, `slope_hi`), `kendall_tau`, `p_mann_kendall`, Pettitt change point (`change_point_year`, first year after the change, and `p_pettitt`), `mean_before`, `mean_after` (means before and after the change point), `km_per_decade` (latitudes). Tables 2, A1 |
| `diag_yearly.csv` | per `year` and `species`: `mean_density_apr_oct` (mean over the cells), `mean_p_pres_apr_oct` (mean probability of at least one sand fly per trap night), `mean_hot_freq` (share of the April–October days at or above the threshold), `occupied_share`, `mean_active_days`, `median_season_start`, `median_season_end` (day of the year), `mean_gap_days`, `share_north_42` (share of the density north of 42°N), `elev_weighted_m` (density-weighted mean elevation, m), `elev_q95_occupied_m` |
| `elevation_trend.csv` | trend of `elev_weighted_m` per `species`: `mean_m`, `slope_m_per_decade` (`lo`, `hi`), `p_mann_kendall`, `r1` (lag-one autocorrelation of the residuals), `change_point_year`, `p_pettitt`. Table 2 |
| `lat_profile.csv` | per `species` and 0.5° band (`lat_band`, centre; bands with at least 50 cells of the range): `cells`, mean April–October log density of the `early` and `late` period, `change`, `trend_per_decade`, `p`. Fig. 2a, b |
| `hotspots_yearly.csv` | per `species` and `year`: density-weighted centroid of the hotspot cells (`hot_lat`, `hot_lon`), `hot_share_north_42`, `hot_lat_q95`, `hot_threshold` (log density of the 90th percentile) |
| `clusters_sp_0X.csv` | per `cluster` and `year`: `cells`, `area_km2`, density-weighted centroid of the cluster cells (`lat_c`, `lon_c`), `mean_density`; trend of the mean density (`density_trend_per_decade`, `p`) and of the centroid latitude (`lat_shift_km_per_decade`). Fig. 3 |
| `cluster_shift_sp_0X.csv` | per `cluster` and `year`, for the hotspots of the year inside the zone of the cluster (its cells and all cells within 20 cells, each cell to the nearest cluster; empty if fewer than 5 cells): density-weighted centroid (`lat_c`, `lon_c`), northern front `front_q95` (95th percentile of the latitude), `hot_area_km2`, `zone_lat` (mean latitude of the zone). Figs. 4, D2 |
| `cluster_shift_trends.csv` | per `species`, `cluster` and `period` (`all` years, `from_2010`): `n_years`, `zone_lat`, `zone_lon`, trends of the centroid (`lat_c_trend`, km per decade, `lat_c_p`), of the front (`front_q95_trend`, `front_q95_p`) and of the hotspot area (`hot_area_km2_trend`, km² per decade, `hot_area_km2_p`). Fig. 4 |
| `cluster_shift_trends_buffer10.csv`, `cluster_shift_trends_buffer40.csv` | the same for zones of 10 and 40 cells (Appendix A) |
| `fdr.csv` | all trend tests of the manuscript by `family` (`table1`: Table 2; `cluster_density`: Fig. 3; `cluster_centroid`, `cluster_front`: Fig. 4), `species`, `test`: `slope_per_decade`, `p`, `q` (Benjamini–Hochberg within the family), `sig_p`, `sig_q` (below 0.05) |
| `sensitivity_threshold.csv` | per `threshold` and `species`: `front_km_decade`, `front_p`, `area_pct_decade` (% of the mean before the change point), `area_p`, `area_mean_km2`. Table A1 |
| `sensitivity_hotspots.csv` | per hotspot definition (`top`: share of the highest cells, `persist`: share of the years) and `species`: number of `clusters`, clusters whose centroid moved north or south with p < 0.05 (`north_p05`, `south_p05`), the northernmost cluster (`northernmost_lat`, `northernmost_km_decade`, `northernmost_p`), and the clusters east of 3.5°W and south of 38.5°N (`se_clusters`, `se_mean_km_decade`). Table A2 |
| `period_length.csv` | per `species` and period length `years` (3, 5, 7, 10; `early`, `late`): `median_abs_change`, `median_se` (standard error of the difference of two means from the interannual standard deviation), `median_ratio`, `share_p05` (Welch t-test), and the agreement with 7 years (`map_r`, `map_same_sign`, `profile_r`, `profile_same_sign`). Table B1 |
| `jackknife_trends.csv` | leave-one-year-out trends of the front and the centroid (April–October, km per decade) per `species` and `metric`: `slope_all`, `p_all`, `slope_min`, `slope_max`, `p_max`, `n_p05` (cases with p < 0.05 of `n`), `most_influential_year`, `slope_without_it`. Sect. 3.5 |
| `wet_dry_years.csv` | per `year`: April–October precipitation `pre_mm`, soil water at 5–15 cm `swc2_mm` and mean temperature `tavg_C` over the Iberian Peninsula (model input), mean April–October log density per species over the peninsula and the zones south of 38°N, 38–40.5°N and north of 40.5°N (`sp_0X_<zone>`), `class` (`wet`, `dry`: wettest and driest third of `swc2_mm`; `normal`), anomalies of the three climate variables. Sect. 3.5 |
| `wet_dry_density.csv` | per `species` and `zone`: mean density anomaly in `wet` and `dry` years, correlation of the yearly density with the soil water (`r_swc2`) and the temperature (`r_tavg`). Table 3 |
| `climate_trend.csv` | trend of the model input climate per `variable` (`tavg`, `tmin`, `tmax` in °C; `pre`, `SWC_L01`, `SWC_L02` in mm) and `zone`: `years`, `mean`, `slope_per_decade` (`lo`, `hi`), `p_mann_kendall`. Sect. 3.4 |
| `drivers_profile.csv` | per `species` and 0.5° band: change from the early to the late period of the density (`d_density`) and of the climate (`d_<variable>`, in the 0–1 scaling of the FEPO input: multiply temperatures by 90 for K, `pre` by 200 and `SWC_L01`, `SWC_L02` by 40 and 70 for mm). Fig. 2c–e |
| `drivers_spatial.csv` | per `species`: standardised regression of the cell changes of the density on the climate changes (every 4th cell of the range; `n_cells`, `R2`, `beta_<variable>`) and correlations `r_<variable>` |
| `drivers_temporal.csv` | per `species`: the same for the yearly band anomalies pooled over the 0.5° bands (`n`, `R2`, `beta_<variable>`, `r_<variable>`) and partial correlations `pr_<x>\|<z>` (density and x after removing the linear effect of z). Sect. 3.4 |

The climate files (`climate_change.nc`, `climate_trend.csv`, `drivers_*.csv`, `wet_dry_*.csv`) come from the meteorological (EMO-1) and soil water (mHM) fields that FEPO reads as predictors. These fields are not public.

## static/

Used by `pipeline/` only.

| File | Content |
|---|---|
| `roi_mask_iberia.nc` | `roi_mask`: 1 where the cell centre lies inside the outline of the Iberian Peninsula (HydroBASINS, Lehner and Grill 2013), as applied to the shift metrics |
| `elevation.nc` | `elevation` (m): elevation of the nearest point of the 1/512° digital elevation model of the mHM input, used for the density-weighted mean elevation |

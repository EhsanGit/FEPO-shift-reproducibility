#!/usr/bin/env python3
"""
Trend of the climate of the Iberian Peninsula over the years with FEPO output, from the FEPO inputs: April-October mean
of the mean, minimum and maximum temperature, April-October sum of the precipitation and April-October mean of the
soil water of the two upper mHM layers (clim_<year>.nc of fepo_climate_drivers.py), averaged over the land cells of the
peninsula and over three latitude zones (south of 38 N, 38-40.5 N, north of 40.5 N). Theil-Sen slope per decade and
prewhitened Mann-Kendall p (trendtest.theil_mk), in physical units (K, mm).
Output: <clim>/../climate_trend.csv.
Usage: python fepo_climate_trend.py --clim /data/planet4health/fepo_climate_drivers/yearly \
    --diag /data/planet4health/fepo_diagnostics_thr1
"""
import os
import sys
import glob
import argparse
import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from trendtest import theil_mk  # noqa: E402
from fepo_climate_drivers import UNSCALE  # noqa: E402

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("--clim", required=True); p.add_argument("--diag", required=True)
a = p.parse_args()
files = sorted(glob.glob(os.path.join(a.clim, "clim_*.nc")))
years = np.array([int(os.path.basename(f)[5:9]) for f in files])
d0 = sorted(glob.glob(os.path.join(a.diag, "yearly", "diag_*.nc")))[0]
land = xr.open_dataset(d0)["sp_01_mean_apr_oct"].notnull()          # cells of the peninsula with FEPO output
lat2 = xr.broadcast(land.lat, land.lon)[0]
zones = {"peninsula": land, "south (<38N)": land & (lat2 < 38), "centre (38-40.5N)": land & (lat2 >= 38) & (lat2 < 40.5),
         "north (>=40.5N)": land & (lat2 >= 40.5)}
rows = []
for v in ["tavg", "tmin", "tmax", "pre", "SWC_L01", "SWC_L02"]:
    for z, m in zones.items():
        x = np.array([float(xr.open_dataset(f)[v].where(m.values).mean()) for f in files]) * UNSCALE[v]
        if v.startswith("t"):
            x = x - 40.0                                                 # temperatures were scaled as (T + 40) / 90
        s, lo, hi, pv, r1 = theil_mk(years, x)
        rows.append({"variable": v, "zone": z, "years": len(years), "mean": x.mean(), "slope_per_decade": s * 10,
                     "lo": lo * 10, "hi": hi * 10, "p_mann_kendall": pv})
T = pd.DataFrame(rows)
T.to_csv(os.path.join(os.path.dirname(os.path.abspath(a.clim)), "climate_trend.csv"), index=False)
pd.set_option("display.width", 200)
print(T.round(3).to_string(index=False))

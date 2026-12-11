"""Repository-relative locations of the input data and generated outputs.

Author: Ehsan Modiri - UFZ
Date: 2026-12-11
"""

from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / 'data'
MAP_DIR = DATA_DIR / 'maps'
TAB_DIR = DATA_DIR / 'tables'
FIG_DIR = ROOT / 'output' / 'figures'
TABLE_DIR = ROOT / 'output' / 'tables'

FIG_DIR.mkdir(parents=True, exist_ok=True)
TABLE_DIR.mkdir(parents=True, exist_ok=True)

SPECIES = {'sp_00': 'P. papatasi', 'sp_01': 'P. perniciosus', 'sp_02': 'P. sergenti'}


def data_file(*parts):
    """Path to an input file under data/, with a clear error if it is missing."""
    path = DATA_DIR.joinpath(*parts)
    if not path.exists():
        raise FileNotFoundError(f'{path} not found. The plotting-stage data are part of the repository; '
                                'rebuild them with build_data.py if they were removed.')
    return path


def table(name):
    """CSV table of the analysis (data/tables/<name>.csv)."""
    import pandas as pd
    return pd.read_csv(data_file('tables', f'{name}.csv'))


def maps(name):
    """netCDF maps (data/maps/<name>.nc)."""
    import xarray as xr
    return xr.open_dataset(data_file('maps', f'{name}.nc'))

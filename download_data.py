"""Download the FEPO output (daily sand fly densities for the Iberian Peninsula, 1999-2022) from Zenodo into
data/fepo_output/, for the full analysis in pipeline/. The figure and table scripts do not need it: they read the
plotting-stage data in data/maps/ and data/tables/, which are part of this repository.

Inputs:  the Zenodo dataset record ZENODO_RECORD (doi:10.5281/zenodo.24108130), 24 files, about 15 GB
Outputs: data/fepo_output/FEPO_<year>.nc

Usage:
    python download_data.py                  all years
    python download_data.py --years 2021 2022

Author: Ehsan Modiri - UFZ
Date: 2026-12-11
"""

import argparse
import hashlib
import sys
from pathlib import Path

import requests

# Zenodo record of the FEPO output (doi:10.5281/zenodo.24108130); the latest version is downloaded.
ZENODO_RECORD = '24108130'
OUT_DIR = Path(__file__).resolve().parent / 'data' / 'fepo_output'


def checksum(path, algo):
    digest = hashlib.new(algo)
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            digest.update(chunk)
    return digest.hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--years', type=int, nargs='+', default=None, help='only these years')
    a = p.parse_args()
    response = requests.get(f'https://zenodo.org/api/records/{ZENODO_RECORD}/versions/latest', timeout=60)
    response.raise_for_status()
    files = sorted(response.json()['files'], key=lambda e: e['key'])
    if a.years:
        files = [e for e in files if any(str(y) in e['key'] for y in a.years)]
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print(f'{len(files)} files, {sum(e["size"] for e in files) / 1e9:.1f} GB')
    for entry in files:
        name = entry['key']
        target = OUT_DIR / name
        algo, expected = entry['checksum'].split(':', 1)
        if target.exists() and target.stat().st_size == entry['size'] and checksum(target, algo) == expected:
            print(f'{name}: already present')
            continue
        print(f'{name}: downloading ({entry["size"] / 1e6:.0f} MB)', flush=True)
        part = target.with_suffix(target.suffix + '.part')
        with requests.get(entry['links']['self'], stream=True, timeout=600) as r:
            r.raise_for_status()
            with open(part, 'wb') as f:
                for chunk in r.iter_content(chunk_size=1 << 20):
                    f.write(chunk)
        if checksum(part, algo) != expected:
            part.unlink()
            sys.exit(f'{name}: checksum mismatch, please run download_data.py again')
        part.rename(target)
    print(f'FEPO output ready in {OUT_DIR}')


if __name__ == '__main__':
    sys.exit(main())

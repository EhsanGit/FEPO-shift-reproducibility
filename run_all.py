"""Run every figure and table script in scripts/ in order.

Inputs:  data/maps/, data/tables/ (part of the repository)
Outputs: output/figures/ and output/tables/

Author: Ehsan Modiri - UFZ
Date: 2026-12-11
"""

import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
env = dict(os.environ, MPLBACKEND='Agg')
failed = []
for script in sorted((ROOT / 'scripts').glob('*.py')):
    print(f'=== {script.name}', flush=True)
    if subprocess.run([sys.executable, str(script)], cwd=ROOT, env=env).returncode != 0:
        failed.append(script.name)
print('\nAll scripts finished.' if not failed else f'\nFailed: {", ".join(failed)}')
sys.exit(1 if failed else 0)

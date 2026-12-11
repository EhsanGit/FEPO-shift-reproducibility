"""Number formats of the manuscript tables.

Author: Ehsan Modiri - UFZ
Date: 2026-12-11
"""

import math

SPN = {'sp_00': r'\spn{P.~papatasi}', 'sp_01': r'\spn{P.~perniciosus}', 'sp_02': r'\spn{P.~sergenti}'}


def num(x, d=1):
    """Signed number with d decimals, minus in math mode as in the manuscript; -0.0 is written 0.0."""
    s = f'{x:.{d}f}'
    if float(s) == 0:
        s = s.lstrip('-')
    return f'${s}$' if s.startswith('-') else s


def pval(p):
    """p-value: <0.001, three decimals below 0.01, otherwise two."""
    if p is None or (isinstance(p, float) and math.isnan(p)):
        return '--'
    if p < 0.001:
        return '$<$0.001'
    return f'{p:.3f}' if p < 0.0095 else f'{p:.2f}'


def plain(s):
    """LaTeX cell as plain text for the CSV output."""
    return s.replace('$<$', '<').replace('$', '').replace(r'\textbf{', '').replace('}', '').replace(r'\,', ' ')

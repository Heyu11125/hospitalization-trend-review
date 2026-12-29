"""Check the four recheck rules against cases worked by hand. Needs no study data.
Usage: python3 code_v6/tests/test_quota.py"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path[:0] = [str(Path(__file__).parent), str(Path(__file__).resolve().parents[1]/'analysis')]
from hand_cases import ROWS, EXPECTED
from v51_quota import select, indicator

COLUMNS = ['sample', 'week_end', 'first_release', 'region', 'X0', 'Z0', 'X3', 'Z3', 'XR', 'ZR']
frame = pd.DataFrame(ROWS, columns=COLUMNS); checks = 0
for (sample, quota), want in EXPECTED.items():
    f = frame[frame['sample'] == sample].reset_index(drop=True)
    _, p = select(f, quota if quota == 'observed' else int(quota))
    y, e0, e3 = (np.asarray(v, float) for v in (indicator(f.XR, f.ZR), indicator(f.X0, f.Z0), indicator(f.X3, f.Z3)))
    e0, e3 = abs(e0 - y), abs(e3 - y)
    for r, rule in enumerate('RDPC'):
        probs, errors = want[rule]
        assert np.allclose(p[r], probs, rtol=0, atol=1e-12), (sample, quota, rule, p[r], probs)
        assert abs((e0*(1 - p[r]) + e3*p[r]).sum() - errors) < 1e-9, (sample, quota, rule)
        checks += len(probs) + 1
print(len(EXPECTED), 'cases,', checks, 'values match')

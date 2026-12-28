"""C minus P by quarter: omit one quarter, or keep only one, with error counts, percentage points and intervals.

Slots are assigned on the full calendar and are not reallocated when a quarter is omitted.
Intervals use the stored 2,000 four-week block draws and recompute the denominator in each draw.
Draws without any week in the required quarters are dropped, so those intervals are conditional; C_P_B counts the draws kept (2,000 for the full year).
Each cell is also checked: quarterly differences add up to the full year, and omit = full year minus only.
Usage: python3 -B v51_n10_quarters.py CODE_DIR ROOT OUT [added_sensitivity.csv]
CODE_DIR is this folder. With the fourth argument, the omit-one-quarter extremes are checked cell by cell.
"""
import sys
from pathlib import Path

if len(sys.argv) < 4:
    sys.exit(__doc__)

sys.path.insert(0, sys.argv[1])
import numpy as np
import pandas as pd
from v51_core import Calendar, SERIES, SHARES, Study, write
from v51_quota import Allocation

root, out = Path(sys.argv[2]), Path(sys.argv[3])
out.mkdir(parents=True, exist_ok=True)
study, rows = Study(root), []
for tag in SERIES:
    f, y, a, e0, e3, g = study.setup(tag)
    alloc, cal = Allocation(f), Calendar(f, study.wt(tag))
    q = pd.PeriodIndex(pd.to_datetime(f.week_end), freq="Q").astype(str).to_numpy()
    for share in SHARES:
        _, p = alloc.select(share)
        # Rows of p are R, D, P, C. With g = e0 - e3 the expected errors of a rule are sum(e0 - p*g),
        # so C minus P is sum((p[2] - p[3]) * g). The sign is checked below from the definition.
        v = (p[2] - p[3]) * g
        err = [((1 - p[j]) * e0 + p[j] * e3).sum() for j in (2, 3)]
        if abs((err[1] - err[0]) - v.sum()) > 1e-8:
            raise RuntimeError(f"Wrong sign or value for C minus P: {tag} {share}")
        for setting, mask in [("all", np.ones(len(f), bool))] + [
                (f"{kind} {k}", (q != k) if kind == "omit" else (q == k))
                for k in sorted(set(q)) for kind in ("omit", "only")]:
            if not mask.any():
                raise RuntimeError(f"Empty quarter setting: {tag} {setting}")
            row = dict(sample=tag, budget=share, setting=setting, n=int(mask.sum()),
                       errors_C_P=float(v[mask].sum()))
            cal.add(row, "C_P", v, mask)
            if not np.isfinite([row["C_P"], row["C_P_lo"], row["C_P_hi"]]).all() or (
                    setting == "all" and row["C_P_B"] != 2000):
                raise RuntimeError(f"Missing values or too few draws: {tag} {share} {setting}")
            rows.append(row)
for tag in SERIES:
    for share in SHARES:
        d = {r["setting"]: r for r in rows if r["sample"] == tag and r["budget"] == share}
        only = {k[5:]: r for k, r in d.items() if k.startswith("only ")}
        gap = [d["all"]["errors_C_P"] - sum(r["errors_C_P"] for r in only.values())]
        gap += [d["all"]["errors_C_P"] - r["errors_C_P"] - d[f"omit {k}"]["errors_C_P"] for k, r in only.items()]
        if sum(r["n"] for r in only.values()) != d["all"]["n"] or max(map(abs, gap)) > 1e-8:
            raise RuntimeError(f"Quarters do not add up: {tag} {share} {gap}")
if len(sys.argv) > 4:
    new = pd.DataFrame(rows)
    old = pd.read_csv(sys.argv[4], encoding="utf-8-sig", dtype={"budget": str})
    old = old[old["check"] == "Omit one quarter"]
    if set(zip(old["sample"], old["budget"])) != {(t, str(b)) for t in SERIES for b in SHARES}:
        raise RuntimeError("Omit-one-quarter rows are incomplete")
    worst = 0.0
    for r in old.itertuples():
        z = new[(new["sample"] == r.sample) & (new["budget"].astype(str) == r.budget)
                & new["setting"].str.startswith("omit")]["C_P"]
        worst = max(worst, abs(z.min() - r.omit_min), abs(z.max() - r.omit_max))
    if len(old) != 21 or not worst < 1e-8:      # not an assert, which -O would drop
        raise RuntimeError(f"Mismatch: {len(old)} cells, largest difference {worst}")
    print(f"The 21 omit-one-quarter extremes match; largest difference {worst:.1e}")
write(rows, out, "added_quarters.csv")      # written only after all checks pass

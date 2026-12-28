"""Changes in selection probabilities and net corrections (N8)."""
import numpy as np

from v51_quota import Allocation
from v51_core import SERIES, SHARES, Study, Calendar, paths, write


def run(root, out):
    study = Study(root)
    rows = []
    for tag in SERIES:
        f, y, a, _, _, g = study.setup(tag)
        cal = Calendar(f, study.wt(tag))
        plan = Allocation(f)
        fixed = g == 1
        for b in SHARES:
            k, prob = plan.select(b)
            change = prob[3]-prob[2]
            added, removed = np.maximum(change, 0), np.maximum(-change, 0)
            row = dict(sample=tag, budget=b, slots=k, exchanged=added.sum())
            for name, w in (("in", added), ("out", removed)):
                row[name+"_net"] = w @ g
                row[name+"_fix_fn"] = (w*fixed) @ y
                row[name+"_fix_fp"] = (w*fixed) @ (1-y)
                row[name+"_new"] = (w*(g == -1)).sum()
            row["share_corrections_missed"] = (fixed*y).sum()/fixed.sum() if fixed.any() else np.nan
            cal.add(row, "yield_declines", g, a == 1)
            cal.add(row, "yield_others", g, a == 0)
            rows.append(row)
    write(rows, out, "added_exchanged_slots.csv")


if __name__ == "__main__":
    run(*paths())

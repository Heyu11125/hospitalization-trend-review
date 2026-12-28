"""N9. Allocate on all reports, compare on paired complete reference records."""
import numpy as np
from v51_core import Calendar, Study, SERIES, SHARES, paths, write
from v51_quota import Allocation, indicator, within

COLUMNS = ["sample","budget","age","n_total","n_common","slots","C_P","C_P_lo","C_P_hi","C_P_B","note"]
AGES = {28:"28", 40:"R", 60:"60"}


def compare(tag, f, weights):
    base = dict(sample=tag, n_total=len(f), n_common=0)
    ok = np.ones(len(f), dtype=bool)
    missing = []
    for age, suffix in AGES.items():
        fields = ["X"+suffix,"Z"+suffix]
        if not set(fields).issubset(f.columns):
            missing.append(str(age))
        else:
            valid = f[fields].notna().all(axis=1).to_numpy()
            if not valid.any():
                missing.append(str(age))
            ok &= valid
    if missing or not ok.any():
        reason = "Missing paired references at " + ", ".join(missing) + " days" if missing else "No records common to all three ages"
        return [dict(base, note=reason)]
    base["n_common"] = int(ok.sum())
    cal = Calendar(f, weights)
    plan = Allocation(f)
    a3 = indicator(f.X3, f.Z3)
    gains = {}
    for age, suffix in AGES.items():
        ref = indicator(f.loc[ok,"X"+suffix], f.loc[ok,"Z"+suffix])
        gains[age] = np.zeros(len(f))
        gains[age][ok] = within(ref, plan.a[ok], a3[ok])[2]
    rows = []
    for b in SHARES:
        slots, p = plan.select(b)
        for age, gain in gains.items():
            row = dict(base, budget=b, age=age, slots=slots, note="")
            cal.add(row, "C_P", (p[2]-p[3])*gain, ok)
            rows.append(row)
    return rows


def run(root, out):
    study = Study(root)
    rows = []
    for tag in SERIES:
        rows.extend(compare(tag, study.frame(tag), study.wt(tag)))
    write([{key:row.get(key) for key in COLUMNS} for row in rows], out, "added_common_references.csv")


if __name__ == "__main__":
    run(*paths())

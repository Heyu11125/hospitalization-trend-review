"""N1 capacity and N2 chronological evaluation with legacy reference checks."""
import numpy as np
import pandas as pd
from v51_core import Calendar, Study, COMBINED, ORDER, SERIES, SPLIT, gen, time_split, paths, write
from v51_quota import Allocation, BUDGETS, RULES


def run(root, out):
    study = Study(root)
    cap, split = [], []
    PAIRS = [('P', 'D'), ('C', 'D'), ('C', 'P'), ('P', 'R'), ('C', 'R')]
    for tag in SERIES + list(COMBINED):
        f, y, a, e0, e3, g = study.setup(tag)
        cal = Calendar(f, study.wt(tag))
        allocation = Allocation(f)
        for budget in BUDGETS:
            k, p = allocation.select(budget)
            err = dict(zip(RULES, e0 - p * g))
            q = dict(sample=tag, budget=budget, n=len(f), slots=k, day0=int(e0.sum()), day3=int(e3.sum()))
            for r in RULES:
                q[r + '_err'], q[r + '_fp'], q[r + '_fn'] = err[r].sum(), err[r] @ (1 - y), err[r] @ y
            for u, v in PAIRS:
                cal.add(q, f'{u}_{v}', err[u] - err[v])
            dfp, dfn = q['C_fp'] - q['P_fp'], q['P_fn'] - q['C_fn']
            q['breakeven_fp_per_fn_C_vs_P'] = dfn / dfp if dfp > 1e-9 and dfn > 1e-9 else np.nan
            cap.append(q)
    # Chronological check. Same split as Table S18. Selection uses only weeks that were mature before the first later reading.
    for tag in SPLIT:
        f, y, a, e0, e3, g = study.setup(tag)
        allocation = Allocation(f)
        i, old, ev = time_split(f, tag)
        n = f[ev].week_end.nunique()
        cal = Calendar(f[ev], gen(n, 4, [41, 2026, i, n]))
        for budget in ['observed', 25, 50, 75]:
            _, p = allocation.select(budget)
            err = dict(zip(RULES, e0 - p * g))
            for u, v in [('C', 'D'), ('C', 'P')]:
                A, B = err[u][old].sum(), err[v][old].sum()
                X, Y = err[u][ev].sum(), err[v][ev].sum()
                q = dict(sample=tag, budget=budget, menu=f'{v} vs {u}', train_weeks=f.week_end[old].nunique(), test_weeks=n, test_n=int(ev.sum()),
                         test_slots=p[1][ev].sum(), train_alt=B, train_C=A, test_alt=Y, test_C=X)
                q['chosen'] = 'tie' if abs(A - B) < 1e-8 else (u if A < B else v)
                q['chosen_better_later'] = 'tie' if q['chosen'] == 'tie' or abs(X - Y) < 1e-8 else str((q['chosen'] == u) == (X < Y))
                cal.add(q, 'C_minus_alt', (err[u] - err[v])[ev])
                split.append(q)
    cap = pd.DataFrame(cap)
    split = pd.DataFrame(split)
    validate(root, cap, split)
    write(cap, out, "added_fixed_quota_rules.csv")
    write(split, out, "added_chronological_checks.csv")


def validate(root, cap, split):
    """Reject missing or repeated reference keys as well as numerical drift."""
    ref = pd.read_csv(root / 'tables_ref/capacity.csv')
    fixed = cap[(cap.budget != "observed") & cap["sample"].isin(ORDER)]
    m = fixed.assign(capacity=fixed.budget.astype(int)).merge(
        ref, on=["sample", "capacity"], suffixes=("", "_ref"),
        how="outer", validate="one_to_one", indicator=True
    )
    assert len(m) == 126 and m._merge.eq("both").all()
    assert np.allclose(m[["C_D", "C_D_lo", "C_D_hi"]],
                       m[["near_flag", "near_flag_lo", "near_flag_hi"]], rtol=0, atol=1e-8)
    t = pd.read_csv(root / 'tables_ref/time_split.csv').set_index('sample')
    if not t.index.is_unique or set(t.index) != set(SPLIT):
        raise ValueError('time_split.csv must contain exactly the five split series')
    s = split[(split.budget == 'observed') & (split.menu == 'D vs C')].set_index('sample').loc[t.index]
    assert np.allclose(s[['train_alt', 'train_C', 'test_alt', 'test_C', 'C_minus_alt', 'C_minus_alt_lo', 'C_minus_alt_hi']],
                       t[['D_train', 'C_train', 'D', 'C', 'C_minus_D', 'C_minus_D_lo', 'C_minus_D_hi']], rtol=0, atol=1e-8)
    print('Passed: 126 fixed-quota cells and 5 rows of Table S18 match the reference estimates and intervals')



if __name__ == "__main__":
    run(*paths())

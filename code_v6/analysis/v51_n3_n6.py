"""Paired composition, sensitivities, delay and multiple comparisons (N3–N6)."""
from fractions import Fraction
import warnings

import numpy as np
import pandas as pd

from v51_core import Calendar, Study, ORDER, FLU, SERIES, SHARES, adjust, gen, paths, write
from v51_quota import Allocation, indicator, select, within


def gap_summary(values):
    good = values[1:][np.isfinite(values[1:])]
    lo, hi = np.quantile(good, [.025, .975]) if len(good) else (np.nan, np.nan)
    return dict(gap=values[0], lo=lo, hi=hi, draws=len(good))


def n3(study, out):
    """Compare missed-decline shares among initial errors on paired US calendars."""
    covid, y, _, e0, *_ = study.setup("HHS2022")
    flu, yf, _, ef, *_ = study.setup(FLU)
    fields = ["week_end", "region", "first_release"]
    assert np.array_equal(covid[fields].to_numpy(), flu[fields].to_numpy())
    cal = Calendar(covid, study.wt("HHS2022"))
    weights = np.vstack([np.ones(cal.n), cal.w])
    parts = []
    for frame, target, errors in [(covid, y, e0), (flu, yf, ef)]:
        quarter = pd.to_datetime(frame.week_end).dt.quarter.to_numpy()
        cell = 10*quarter + np.digitize(frame.Z0, [1, 10, 30, 50])
        parts.append({
            k: (weights @ cal.week(errors*target*(cell == k)), weights @ cal.week(errors*(cell == k)))
            for k in set(cell)
        })
    # Fix the set of shared cells using the point estimates, then resample in pairs.
    shared = [k for k in sorted(set(parts[0]) & set(parts[1]))
              if parts[0][k][1][0] > 0 and parts[1][k][1][0] > 0]
    if not shared:
        raise ValueError("no shared initial-error cells")
    den = np.array([[p[k][1] for k in shared] for p in parts])
    num = np.array([[p[k][0] for k in shared] for p in parts])
    with np.errstate(divide="ignore", invalid="ignore"):
        full = [100*sum(v[0] for v in p.values())/sum(v[1] for v in p.values()) for p in parts]
        support = [100*sum(p[k][0] for k in shared)/sum(p[k][1] for k in shared) for p in parts]
        mix = (den/den.sum(1, keepdims=True)).mean(0)
        standardized = 100*(mix[None]*num/den).sum(1)

    rows, gaps = [], []
    shared_n = den[:, :, 0].sum(1)
    for name, values, counts in [
        ("Full sample, unstandardized", full, [e0.sum(), ef.sum()]),
        ("Common strata, unstandardized", support, shared_n),
        ("Common strata, standardized", standardized, shared_n),
    ]:
        gaps.append(values[0]-values[1])
        rows.append(dict(analysis=name, covid_errors=int(counts[0]), flu_errors=int(counts[1]),
                         covid_share=values[0][0], flu_share=values[1][0], **gap_summary(gaps[-1])))
    for name, change in [("Change from restricting to common strata", gaps[0]-gaps[1]),
                         ("Change from reweighting within strata", gaps[1]-gaps[2])]:
        rows.append(dict(analysis=name, **gap_summary(change)))
    write(rows, out, "added_common_strata.csv")


def n4(study, out):
    """Age-specific availability follows N4. See N9 for joint eligibility."""
    rows = []
    for tag in SERIES:
        f, *_, g = study.setup(tag)
        base = Calendar(f, study.wt(tag))
        plans = {h: Allocation(f, h) for h in (5, 10, 15)}
        keep = (f.Z0 >= 10).to_numpy()
        reduced = Allocation(f[keep].reset_index(drop=True))
        quarters = pd.to_datetime(f.week_end).dt.to_period("Q").astype(str).to_numpy()
        for b in SHARES:
            def add(kind, setting, vec, mask=None, cal=base):
                row = dict(sample=tag, budget=b, check=kind, setting=setting)
                cal.add(row, "C_P", vec, mask)
                rows.append(row)

            pc = {h: plan.select(b)[1][2:] for h, plan in plans.items()}
            v = (pc[10][0]-pc[10][1])*g
            for length in (2, 4, 8):
                add("Block length", length, v, cal=Calendar(f, study.wt(tag, length)))
            for h, (p, c) in pc.items():
                initial = plans[h].a
                later = indicator(f.X3, f.Z3, h)
                for age in ("28", "R", "60"):
                    if "X"+age not in f:
                        continue
                    x, z = f["X"+age], f["Z"+age]
                    ok = x.notna().to_numpy()
                    if not np.array_equal(ok, z.notna().to_numpy()):
                        warnings.warn(f"N4 {tag} age={age}: unequal availability. Using legacy X-only mask.")
                    ref = indicator(x.fillna(0), z.fillna(0), h)
                    gain = within(ref, initial, later)[2]
                    days = "40" if age == "R" else age
                    add("Threshold by reference age", f"{h}%/{days}d", (p-c)*gain, ok)

            # Only the Z0 restriction changes the pool on which seats are assigned.
            p, c = reduced.select(b)[1][2:]
            u = np.zeros(len(f))
            u[keep] = (p-c)*g[keep]
            add("Z0>=10 (reallocate slots)", "", u, keep)
            for kind, lab in [("Omit one region (fixed allocation)", f.region.to_numpy()), ("Omit one quarter", quarters)]:
                each = [100*v[lab != t].mean() for t in np.unique(lab)]
                rows.append(dict(sample=tag, budget=b, check=kind, setting=f"{len(each)} omissions",
                                 C_P=100*v.mean(), omit_min=min(each), omit_max=max(each)))
    write(rows, out, "added_sensitivity.csv")


def n5(study, out):
    rows = []
    for tag in SERIES:
        f, y, _, e0, e3, g = study.setup(tag)
        cal = Calendar(f, study.wt(tag))
        e1 = (indicator(f.X1, f.Z1) != y).astype(int)
        slots, probs = select(f, Fraction(1, 3))
        p, c = e0 - probs[2:]*g
        row = dict(sample=tag, n=len(f), region_days_all1=len(f), region_days_select=3*slots,
                   day0=e0.sum(), all_day1=e1.sum(), P_third=p.sum(), C_third=c.sum(), all_day3=e3.sum())
        cal.add(row, "P_minus_day1", p-e1)
        cal.add(row, "C_minus_day1", c-e1)
        rows.append(row)
    write(rows, out, "added_one_day_delay.csv")


def n6(study, out):
    """Use the original 2,000 blocks plus 8,000 more for the 18-test family."""
    family = []
    cluster = dict(seen=0, unseen=0, later_seen=1, later_unseen=1, HHS2022=2, CH21all=3)
    for tag in ORDER:
        f, *_, g = study.setup(tag)
        plan = Allocation(f)
        cal = Calendar(f, study.wt(tag))
        extra = gen(cal.n, 4, [20261224, 6, cluster[tag]], draws=8000)
        cal.w = np.vstack([cal.w, extra])
        for b in SHARES:
            p, c = plan.select(b)[1][2:]
            v = 100*cal.ratio((p-c)*g, np.ones(len(f)))
            tail = (abs(v[1:]-v[0]) >= abs(v[0])-1e-10).sum()
            family.append(dict(sample=tag, budget=b, C_P=v[0], lo_10000=np.quantile(v[1:], .025),
                               hi_10000=np.quantile(v[1:], .975), p=(1+tail)/10001))
    table = pd.DataFrame(family)
    table["holm"], table["bh"] = adjust(table.p.to_numpy())
    write(table, out, "added_adjusted_p_values.csv")


if __name__ == "__main__":
    root, out = paths()
    study = Study(root)
    for job in (n3, n4, n5, n6):
        job(study, out)

"""N7 original P/C split checks plus separately keyed D/C selection frequencies."""
import warnings
import numpy as np

from v51_core import Calendar, Study, SPLIT, SHARES, gen, time_split, paths, write
from v51_quota import Allocation


def choices(difference):
    # The first element is the observed contrast, not a resampled draw.
    x = difference[1:]
    if not np.isfinite(x).all():
        raise ValueError("invalid early-period draw")
    return np.where(x < -1e-12, 1., np.where(x > 1e-12, 0., .5))


def run(root, out):
    study = Study(root)
    rows, dc, audit = [], [], []
    for tag in SPLIT:
        f, _, _, _, _, g = study.setup(tag)
        i, old, ev = time_split(f, tag)
        early, late = f[old].reset_index(drop=True), f[ev].reset_index(drop=True)
        nt, ne = early.week_end.nunique(), late.week_end.nunique()
        ct = Calendar(early, gen(nt, 4, [20261224, 7, i, nt]))
        ce = Calendar(late, gen(ne, 4, [41, 2026, i, ne]))
        continuous, restart = Allocation(f), Allocation(late)
        for b in SHARES:
            _, p = continuous.select(b)
            total_restart, q = restart.select(b)
            v = (p[2] - p[3]) * g
            r = (q[2] - q[3]) * g[ev]
            tr = ct.ratio(v[old], np.ones(len(early)))
            te = ce.ratio(v[ev], np.ones(len(late)))
            pick_c = choices(tr)
            gain = -(2*pick_c - 1) * te[1:] * 100
            # Legacy N7 used int(sum(float weights)). Retain that field for replay.
            slots, reset = int(p[1][ev].sum()), int(q[1].sum())
            total = continuous.slots_in(b, ev)
            match = slots == total and reset == total_restart
            if not match:
                warnings.warn(f"{tag} {b}%: truncated N7 slot count, use integer audit")
            audit.append(dict(sample=tag, budget=b, slots=total, slots_restart=total_restart,
                              matches_legacy=match))
            rows.append(dict(sample=tag, budget=b, test_C_P=100*te[0], test_C_P_restart=100*r.mean(),
                             slots=slots, slots_restart=reset, train_C_P=100*tr[0],
                             share_P=(pick_c == 0).mean(), share_tie=(pick_c == .5).mean(),
                             share_C=(pick_c == 1).mean(), advantage_mean=gain.mean(),
                             adv_lo=np.quantile(gain, .025), adv_hi=np.quantile(gain, .975)))
            pick_dc = choices(ct.ratio(((p[1]-p[3])*g)[old], np.ones(len(early))))
            dc.append(dict(sample=tag, budget=b, share_D=(pick_dc == 0).mean(),
                           share_tie=(pick_dc == .5).mean(), share_C=(pick_dc == 1).mean()))
    write(rows, out, "added_selection_stability_P.csv")
    write(dc, out, "added_selection_stability_D.csv")
    write(audit, out, "check_N7_slots.csv")


if __name__ == "__main__":
    run(*paths())

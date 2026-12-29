"""Original batch invariants on the nine study series."""
import numpy as np
import pandas as pd
from v51_quota import Allocation, BUDGETS
from v51_core import COMBINED, FLU, SERIES, Study, paths


def run(root, out):
    study = Study(root)
    # Archive-specific checks from analyse.py and rebuild_archives.py.
    sizes = dict(seen=360, unseen=120, later_seen=1164, later_unseen=388,
                 HHS2022=2600, CH21all=1300)
    assert study.panel.groupby("sample").size().to_dict() == sizes
    for first, second in COMBINED.values():
        assert np.array_equal(study.wt(first), study.wt(second))
    n_batch = 0
    rows = []
    for tag in SERIES + list(COMBINED):
        f, y, a, e0, e3, g = study.setup(tag)
        assert not f.duplicated(['week_end', 'region']).any()
        v = f[['X0', 'Z0', 'X3', 'Z3', 'XR', 'ZR']].to_numpy(float)
        assert np.isfinite(v).all() and (v >= 0).all() and (v == v.round()).all()
        assert f.groupby('week_end').first_release.nunique().eq(1).all()              # one batch per week
        plan = Allocation(f)
        for b in BUDGETS:
            k, p = plan.select(b)
            prior = spent = 0
            assert (p >= 0).all() and (p <= 1 + 1e-12).all()
            for _, ix in f.groupby(['week_end', 'first_release'], sort=True).indices.items():
                m, A = len(ix), int(a[ix].sum())
                prior += m
                K = A if b == 'observed' else (prior*b + 50)//100 - spent
                spent += K
                n_batch += 1
                assert np.allclose(p[:, ix].sum(1), K, rtol=0, atol=1e-12)  # every rule uses exactly the slots of each batch
                for r in (1, 2):
                    assert np.isclose(p[r, ix] @ a[ix], min(A, K))      # D and P serve initial declines first
                if K == A:
                    assert np.array_equal(p[1, ix], a[ix]) and np.array_equal(p[2, ix], a[ix])                    # P equals D with one slot per initial decline
            e = e0 - p*g
            fp, fn = e @ (1-y), e @ y
            assert np.allclose(fp + fn, e.sum(1)) and np.isclose((e[3]-e[1]).sum(), (e[3]-e[2]).sum() + (e[2]-e[1]).sum())
            w_in, w_out = np.maximum(p[3]-p[2], 0), np.maximum(p[2]-p[3], 0)
            assert np.isclose(w_in.sum(), w_out.sum()) and (w_in[a == 1] < 1e-12).all() and (w_out[a == 0] < 1e-12).all()   # slots move only from declines to other reports
            assert np.isclose(w_in@g - w_out@g, e[2].sum() - e[3].sum())
            rows.append(dict(sample=tag, budget=b, d_fp=fp[3]-fp[2], d_fn=fn[2]-fn[3]))
    print('Batch checks passed:', n_batch, 'batches')
    c, u = study.setup('HHS2022')[0], study.setup(FLU)[0]
    assert (c[['week_end', 'region', 'first_release']].to_numpy() == u[['week_end', 'region', 'first_release']].to_numpy()).all()
    print('US COVID-19 and influenza rows are aligned')
    d = pd.DataFrame(rows)
    d = d[d.budget.isin([25, 50, 75])]
    print('d_fp = FP(C) - FP(P), d_fn = FN(P) - FN(C)')
    print(d.round(2).to_string())


if __name__ == "__main__":
    run(*paths())

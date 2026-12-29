"""How the p values of the 18 comparisons of C with P change with block length.

Same method as added_adjusted_p_values.csv: two-sided p values from centered deviations, 10,000 draws, Holm over 18 comparisons.
Block lengths are 2, 4 and 8 weeks. The first 2,000 draws use the stored weights and 8,000 are added.
Four-week blocks reuse the original seed and must reproduce that file; other lengths add the length to the seed.
Five more seeds show whether the number of comparisons meeting the Holm criterion is stable.
blocks_that_fit counts whole nonoverlapping blocks, not blocks per draw.
C minus P is sum((p_P - p_C) * g) with g = e0 - e3; the sign is checked in v51_n10_quarters.py.
Usage: python3 -B v51_n11_block_length.py CODE_DIR ROOT OUT added_adjusted_p_values.csv
"""
import sys
from pathlib import Path

if len(sys.argv) < 5:
    sys.exit(__doc__)

sys.path.insert(0, sys.argv[1])
import numpy as np
import pandas as pd
from v51_core import Calendar, ORDER, SHARES, Study, adjust, gen, write
from v51_quota import Allocation

CLUSTER = dict(seen=0, unseen=0, later_seen=1, later_unseen=1, HHS2022=2, CH21all=3)
root, out = Path(sys.argv[2]), Path(sys.argv[3])
out.mkdir(parents=True, exist_ok=True)
study = Study(root)
vectors = {}
for tag in ORDER:
    f, *_, g = study.setup(tag)
    plan = Allocation(f)
    pairs = {b: plan.select(b)[1][2:] for b in SHARES}
    vectors[tag] = f, {b: (p - c) * g for b, (p, c) in pairs.items()}


def family(length, extra_seed=()):
    rows = []
    for tag in ORDER:
        f, vec = vectors[tag]
        cal = Calendar(f, study.wt(tag, length))
        seed = [20261224, 6, CLUSTER[tag], *([] if length == 4 else [length]), *extra_seed]
        cal.w = np.vstack([cal.w, gen(cal.n, length, seed, draws=8000)])
        for b in SHARES:
            v = 100 * cal.ratio(vec[b], np.ones(len(f)))
            if len(v) != 10001 or not np.isfinite(v).all():
                raise RuntimeError(f"Wrong number of draws or missing values: {tag} {b} {length}")
            tail = int((abs(v[1:] - v[0]) >= abs(v[0]) - 1e-10).sum())
            rows.append(dict(sample=tag, budget=b, block_weeks=length, blocks_that_fit=cal.n // length,
                             C_P=v[0], p=(1 + tail) / 10001))
    t = pd.DataFrame(rows)
    t["holm"] = adjust(t.p.to_numpy())[0]
    return t


base = {n: family(n) for n in (2, 4, 8)}
old = pd.read_csv(sys.argv[4], encoding="utf-8-sig")
new = base[4]
same = list(zip(old["sample"], old.budget)) == list(zip(new["sample"], new.budget))
gap = max(abs(old[c] - new[c]).max() for c in ("C_P", "p", "holm")) if same else np.inf
if len(old) != 18 or not gap < 1e-8:            # not an assert, which -O would drop
    raise RuntimeError(f"Four-week blocks do not reproduce the reference: largest difference {gap}")
print(f"Four-week blocks reproduce the reference; largest difference {gap:.1e}")
write(pd.concat(base.values()), out, "added_block_lengths.csv")
for n, t in base.items():
    hit = t[t.holm < .05]
    print(n, "week blocks, meeting Holm:", len(hit), [f"{r.sample}{r.budget}" for r in hit.itertuples()],
          "| US:", [f"{r.budget}% p={r.p:.4f} Holm={r.holm:.4f}" for r in t[t["sample"] == "HHS2022"].itertuples()])
for n in (2, 4, 8):
    seen = []
    for k in range(1, 6):
        t = family(n, (99, k))
        us = t[(t["sample"] == "HHS2022") & (t.budget == 25)].holm.item()
        seen.append(f"{(t.holm < .05).sum()} meet Holm; US 25% {us:.3f}")
    print(n, "week blocks, other seeds:", seen)

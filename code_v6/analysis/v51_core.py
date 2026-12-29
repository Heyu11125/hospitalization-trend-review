"""Study panels, paired calendar resampling and CLI helpers. No import-time I/O."""
from argparse import ArgumentParser
import math
from pathlib import Path

import numpy as np
import pandas as pd

from v51_quota import KEY, labels

ORDER = ["seen", "unseen", "later_seen", "later_unseen", "HHS2022", "CH21all"]
FLU = "HHS_flu_2022"
SERIES = ORDER + [FLU]
COMBINED = {"DE2024": ORDER[:2], "DElater": ORDER[2:4]}
SPLIT = ["HHS2022", "later_seen", "later_unseen", "CH21all", FLU]
SHARES = (25, 50, 75)


def paths():
    if not __debug__:
        raise RuntimeError("run without -O")
    parser = ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    return args.root.resolve(), args.out.resolve()


def write(rows, output, name):
    data = pd.DataFrame(rows)
    data.to_csv(output/name, index=False, float_format="%.10g")
    print(f"{name}: {len(data)}")


def checked(frame):
    if frame.empty or frame[KEY].isna().any().any() or frame.duplicated(KEY).any():
        raise ValueError("empty panel, missing keys or duplicate records")
    return frame


def source_frames(root):
    d = root/"data"
    frame = pd.read_csv(d/"panel.csv", dtype={"sample":str,"region":str})
    flu = pd.read_csv(d/"revision/flu_daily.csv", dtype={"region":str})
    flu["sample"] = FLU
    return checked(frame), checked(flu)


class Study:
    def __init__(self, root):
        self.root = root
        self.panel, self.flu = source_frames(root)
        if set(self.panel["sample"]) != set(ORDER):
            raise ValueError("expected six samples in data/panel.csv")
        with np.load(root/"data/blocks.npz", allow_pickle=False) as z:
            self.weights = {k:z[k] for k in z.files if k.endswith(("_2", "_4", "_8"))}

    def frame(self, tag):
        if tag == FLU:
            f = self.flu
        else:
            f = self.panel[self.panel["sample"].isin(COMBINED.get(tag, [tag]))]
        f = f.sort_values(["week_end", "region"]).reset_index(drop=True)
        if f.empty or f.duplicated(["week_end","region"]).any():
            raise ValueError(f"empty or repeated region-week: {tag}")
        return f

    def wt(self, tag, length=4):
        key = {FLU:"HHS2022", "DE2024":"seen", "DElater":"later_seen"}.get(tag, tag)
        return self.weights[f"{key}_{length}"]

    def setup(self, tag):
        frame = self.frame(tag)
        return frame, *labels(frame)


def time_split(f, tag):
    """The quota clock continues across the maturity gap unless explicitly reset."""
    i = 0 if tag == FLU else SPLIT.index(tag)
    offset = 26 if tag in ("HHS2022", FLU) else (52 if tag.startswith("later") else 25)
    start = sorted(f.week_end.unique())[offset]
    ev = (f.week_end >= start).to_numpy()
    deadline = pd.to_datetime(f.first_release[ev]).min()
    old = ~ev & (pd.to_datetime(f.week_end) + pd.Timedelta(days=40) < deadline).to_numpy()
    return i, old, ev


# Numerical kernels adapted from analyse.py. Keep the same ordering of operations.
def div(x, y):
    a, b = np.broadcast_arrays(x, y)
    return np.divide(a, b, out=np.full(a.shape, np.nan), where=b > 0)


def record(row, name, value, boots):
    good = np.asarray(boots)[np.isfinite(boots)]
    lo, hi = np.quantile(good, [.025, .975]) if len(good) else (np.nan, np.nan)
    row.update({name: value, name+"_lo": lo, name+"_hi": hi, name+"_B": len(good)})


def gen(n, length, seed, draws=2000):
    """Sample contiguous blocks and trim the final block to the calendar length."""
    start = np.random.default_rng(seed).integers(
        0, n-length+1, size=(draws, math.ceil(n/length))
    )
    ix = (start[:, :, None] + np.arange(length)).reshape(draws, -1)[:, :n]
    weights = np.zeros((draws, n))
    np.add.at(weights, (np.arange(draws)[:, None], ix), 1)
    return weights


class Calendar:
    """Aggregate all regions by week before applying shared bootstrap weights."""

    def __init__(self, frame, weights):
        self.dates, self.ix = np.unique(frame.week_end.to_numpy(), return_inverse=True)
        self.n = len(self.dates)
        assert np.all(np.diff(np.array(self.dates, dtype="datetime64[D]")).astype(int) == 7)
        self.w = np.asarray(weights, dtype=float)
        assert self.w.shape == (2000, self.n) and (self.w.sum(1) == self.n).all()

    def week(self, x):
        return np.bincount(self.ix, weights=np.asarray(x, float), minlength=self.n)

    def ratio(self, u, v):
        x, y = self.week(u), self.week(v)
        return np.r_[div(x.sum(), y.sum()), div(self.w @ x, self.w @ y)]

    def add(self, row, name, x, mask=None, factor=100):
        if mask is None:
            mask = np.ones(len(self.ix))
        z = factor * self.ratio(np.where(mask, x, 0), mask)
        record(row, name, z[0], z[1:])


def adjust(p):
    """Same tie order and correction factors as multiplicity.adjust."""
    idx = np.argsort(p, kind="stable")
    m = len(p)
    holm, bh = np.zeros(m), np.zeros(m)
    holm[idx] = np.minimum(1., np.maximum.accumulate(np.arange(m, 0, -1)*p[idx]))
    ranked = m*p[idx]/np.arange(1, m+1)
    bh[idx] = np.minimum(1., np.minimum.accumulate(ranked[::-1])[::-1])
    return holm, bh

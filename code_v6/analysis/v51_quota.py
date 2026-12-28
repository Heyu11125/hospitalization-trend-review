"""One series per call. Integer percent, Fraction share or explicit ordered batch quotas."""
from decimal import Decimal, InvalidOperation
from fractions import Fraction
from numbers import Integral

import numpy as np

RULES = "RDPC"
BUDGETS = ("observed", *range(0, 101, 5))
KEY = ["sample", "week_end", "first_release", "region"]
COUNTS = ["X0", "Z0", "X3", "Z3", "XR", "ZR"]


def integer(value):
    if isinstance(value, Integral) and not isinstance(value, bool):
        if value >= 0:
            return int(value)
    else:
        try:
            x = Decimal(str(value))
            if x.is_finite() and x >= 0 and x == x.to_integral_value():
                return int(x)
        except (InvalidOperation, ValueError):
            pass
    raise ValueError(f"expected a nonnegative integer, got {value!r}")


def threshold(h):
    h = integer(h)
    if h >= 100:
        raise ValueError("h must be in [0, 100)")
    return 100 - h


def indicator(x, z, h=10):
    factor = threshold(h)
    counts = ((integer(i), integer(j)) for i, j in zip(x, z, strict=True))
    return np.fromiter((v > 0 and 100*u <= factor*v for u, v in counts), dtype=int)


def within(y, initial, later):
    early = (initial != y).astype(int)
    late = (later != y).astype(int)
    return early, late, early - late


def labels(frame, h=10):
    y, a, b = (indicator(frame["X"+k], frame["Z"+k], h) for k in ("R", "0", "3"))
    return y, a, *within(y, a, b)


def ranked(scores):
    """Sort once and define ties by exact equality."""
    order = sorted(range(len(scores)), key=scores.__getitem__)
    groups = []
    j = 0
    while j < len(order):
        end = j+1
        while end < len(order) and scores[order[j]] == scores[order[end]]:
            end += 1
        groups.append((j, end, order[j:end]))
        j = end
    return groups


def distribute(groups, k, m):
    result = np.zeros(m)
    for lo, hi, members in groups:
        if lo >= k:
            break
        result[members] = min(k-lo, hi-lo) / (hi-lo)
    return result


class Allocation:
    """Cache exact ranks across budgets. Output columns preserve input order."""
    def __init__(self, frame, h=10):
        self.n = len(frame)
        fields = KEY[1:3]
        if frame[fields].isna().any().any():
            raise ValueError("missing batch key")
        if "region" in frame and frame.duplicated(KEY[1:]).any():
            raise ValueError("duplicate report within a batch")
        factor = threshold(h)
        counts = [(integer(x), integer(z)) for x, z in zip(frame.X0, frame.Z0)]
        self.a = np.array([int(z > 0 and 100*x <= factor*z) for x, z in counts], dtype=int)
        self.batches = []
        groups = frame.groupby(fields, sort=True, observed=True).indices
        for key in sorted(groups):
            ix = groups[key]
            if not len(ix):
                continue
            dist = []
            for i in ix:
                x, z = counts[i]
                left, right = 100*x, factor*z
                dist.append(Fraction(abs(left-right), left+right) if left+right else Fraction(1))
            priority = (1-self.a[ix]).tolist()
            ranks = (ranked(priority), ranked(list(zip(priority, dist))), ranked(dist))
            self.batches.append((key, ix, int(self.a[ix].sum()), ranks))

    def quotas(self, budget):
        if isinstance(budget, str) and budget == "observed":
            return [n for _, _, n, _ in self.batches]
        if isinstance(budget, (str, Integral, Fraction)):
            share = budget if isinstance(budget, Fraction) else Fraction(integer(budget), 100)
            if not 0 <= share <= 1:
                raise ValueError("budget out of range")
            a, b = share.numerator, share.denominator
            seen = previous = 0
            slots = []
            for _, ix, _, _ in self.batches:
                seen += len(ix)
                target = (2*a*seen+b) // (2*b)
                slots.append(target-previous)
                previous = target
        else:
            slots = [integer(k) for k in budget]
        if len(slots) != len(self.batches):
            raise ValueError("one quota required per ordered batch")
        for k, (key, ix, _, _) in zip(slots, self.batches):
            if not 0 <= k <= len(ix):
                raise ValueError(f"invalid quota for batch {key}")
        return slots

    def select(self, budget):
        slots = self.quotas(budget)
        pi = np.zeros((4, self.n))
        for k, (key, ix, _, ranks) in zip(slots, self.batches):
            m = len(ix)
            pi[0, ix] = k/m
            for j, rank in enumerate(ranks, 1):
                pi[j, ix] = distribute(rank, k, m)
            if not np.allclose(pi[:, ix].sum(1), k, rtol=0, atol=1e-12*max(1, m)):
                raise ArithmeticError(f"slot mismatch: {key}")
        return sum(slots), pi

    def slots_in(self, budget, mask):
        total = 0
        for k, (key, ix, _, _) in zip(self.quotas(budget), self.batches):
            if mask[ix].all():
                total += k
            elif mask[ix].any():
                raise ValueError(f"partial batch: {key}")
        return total


def select(frame, budget, h=10):
    """Return total slots and a 4 × n matrix of probabilities in R,D,P,C order."""
    return Allocation(frame, h).select(budget)

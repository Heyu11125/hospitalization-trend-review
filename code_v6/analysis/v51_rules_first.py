"""Python-side replay of the shared ten-column input. No bootstrap required."""
import csv
from pathlib import Path
from argparse import ArgumentParser
from math import fsum

import pandas as pd

from v51_quota import KEY, RULES, BUDGETS, Allocation, labels
from v51_export import normalize


def run(source, out):
    frame = normalize(pd.read_csv(source, dtype=str, keep_default_na=False))
    out.mkdir(parents=True, exist_ok=True)
    files = (out/"python_pi.csv", out/"python_errors.csv")
    if source.resolve() in [p.resolve() for p in files]:
        raise ValueError("output would overwrite the input")
    with files[0].open("w", encoding="utf-8", newline="") as prob, \
            files[1].open("w", encoding="utf-8", newline="") as counts:
        pw, ew = csv.writer(prob), csv.writer(counts)
        pw.writerow([*KEY, "budget", "rule", "pi"])
        ew.writerow(["sample", "budget", "rule", "expected_errors"])
        for tag, sample in frame.groupby("sample", sort=False):
            sample = sample.reset_index(drop=True)
            plan = Allocation(sample)
            _, _, e0, e3, _ = labels(sample)
            ids = list(sample[KEY].itertuples(index=False, name=None))
            for budget in BUDGETS:
                _, probs = plan.select(budget)
                for rule, p in zip(RULES, probs):
                    pw.writerows((*key, budget, rule, format(v, ".17g")) for key, v in zip(ids, p))
                    errors = fsum((1-p)*e0 + p*e3)
                    ew.writerow([tag, budget, rule, format(errors, ".17g")])


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    run(args.source, args.out)

"""Compare by report and sample keys, independently of file order. Exit 1 on differences."""
import argparse
import csv
from itertools import product
from math import isfinite
from pathlib import Path

from v51_quota import BUDGETS, KEY, RULES

GRID = list(product(map(str, BUDGETS), RULES))
INDEX = {pair: i for i, pair in enumerate(GRID)}
FIELDS = KEY + ["budget", "rule", "quantity", "python", "R", "absolute_difference", "issue"]


def rows(path, fields):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        if not reader.fieldnames or not set(fields).issubset(reader.fieldnames):
            raise ValueError(f"{path}: missing required columns")
        if len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError(f"{path}: duplicate header")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"{path}: malformed row {reader.line_num}")
            yield row


def load(path, keys, name):
    data = {}
    for row in rows(path, keys + ["budget", "rule", name]):
        key = tuple(row[x] for x in keys)
        j = INDEX.get((row["budget"], row["rule"]))
        if j is None or not all(k.strip() for k in key):
            raise ValueError(f"{path}: invalid key {key} {row['budget']} {row['rule']}")
        if key not in data:
            data[key] = [None] * len(GRID)
        if data[key][j] is not None:
            raise ValueError(f"{path}: duplicate {key} {GRID[j]}")
        try:
            data[key][j] = float(row[name])
        except ValueError:
            data[key][j] = float("nan")
    return data


def compare(py, r, source=None):
    expected = set()
    if source is not None:
        for row in rows(source, KEY):
            key = tuple(row[x] for x in KEY)
            if key in expected or not all(v.strip() for v in key):
                raise ValueError(f"invalid input key {key}")
            expected.add(key)
        if not expected:
            raise ValueError("no input rows")
    bad = 0
    failed = set()
    output = py/"v51_mismatches.csv"
    if source and source.resolve() == output.resolve():
        raise ValueError("output would overwrite the input")
    with output.open("w", encoding="utf-8", newline="") as log:
        writer = csv.writer(log)
        writer.writerow(FIELDS)
        for suffix, name, keys, tol in (("pi", "pi", KEY, 1e-12),
                                        ("errors", "expected_errors", ["sample"], 1e-9)):
            left = load(py/f"python_{suffix}.csv", keys, name)
            right = load(r/f"r_{suffix}.csv", keys, name)
            if name == "pi":
                if source is None:
                    expected = left.keys() | right.keys()
                if not expected:
                    raise ValueError("no reports")
            else:
                expected = {(k[0],) for k in expected}
            empty = [None] * len(GRID)
            maximum = count = 0
            for key in sorted(expected | left.keys() | right.keys()):
                ids = key if name == "pi" else (*key, "", "", "")
                x, y = left.get(key, empty), right.get(key, empty)
                for j, (budget, rule) in enumerate(GRID):
                    a, b = x[j], y[j]
                    diff = None
                    if key not in expected:
                        issue = "unexpected key"
                    elif a is None or b is None:
                        issue = "missing " + "/".join(t for t,v in (("Python",a),("R",b)) if v is None)
                    elif not (isfinite(a) and isfinite(b)) or min(a,b) < 0 or (name == "pi" and max(a,b) > 1):
                        issue = "invalid value"
                    else:
                        diff = abs(a-b)
                        maximum = max(maximum, diff)
                        count += 1
                        if diff <= tol:
                            continue
                        issue = "outside tolerance"
                    writer.writerow([*ids, budget, rule, name, a, b, diff, issue])
                    bad += 1
                    if name == "pi":
                        failed.add(key[:3])
            print(f"{name}: {count} compared, max_abs={maximum:.3g}, atol={tol:g}")
            if name == "pi":
                del left, right
    print(f"mismatches={bad}, batches_with_pi_mismatches={len(failed)}")
    return bad


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("python_dir", type=Path)
    parser.add_argument("r_dir", type=Path)
    parser.add_argument("--input", type=Path, help="also catch reports missing on both sides")
    args = parser.parse_args()
    if compare(args.python_dir, args.r_dir, args.input):
        raise SystemExit(1)

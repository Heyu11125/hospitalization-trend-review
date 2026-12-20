"""Compare two readings against a later reference, using integer weekly counts."""
import argparse
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

FIELDS = "sample X0 Z0 X3 Z3 XR ZR".split()
# Invented examples only. Current and preceding weeks may both be revised.
EXAMPLES = [
    ("demo", 85, 100, 99, 100, 100, 101),  # apparent decline withdrawn
    ("demo", 95, 100, 88, 100, 89, 100),   # missed decline recovered
    ("demo", 95, 100, 90, 100, 95, 100),   # new false decline
    ("demo", 0, 0, 0, 0, 0, 0),            # no positive previous count
]


def decline(current, previous):
    return previous > 0 and 10 * current <= 9 * previous


def summarize(rows):
    totals = defaultdict(Counter)
    for line, row in enumerate(rows, start=2):
        try:
            sample = row["sample"].strip()
            numbers = [int(row[key]) for key in FIELDS[1:]]
            if not sample or min(numbers) < 0:
                raise ValueError
        except (KeyError, AttributeError, ValueError, TypeError) as exc:
            raise ValueError(f"Invalid sample or count on CSV line {line}") from exc
        first, later, ref = [decline(*numbers[j:j+2]) for j in (0, 2, 4)]
        group = totals[sample]
        group["n"] += 1
        group["initial"] += first != ref
        group["later"] += later != ref
        if first != ref and later == ref:
            group["recovered" if ref else "withdrawn"] += 1
        group["new"] += first == ref and later != ref
    if not totals:
        raise ValueError("No records to compare")
    return totals


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", nargs="?", type=Path, help="CSV with " + ", ".join(FIELDS))
    args = parser.parse_args()
    if args.panel:
        with args.panel.open(encoding="utf-8-sig", newline="") as stream:
            groups = summarize(csv.DictReader(stream))
    else:
        print("Illustrative counts only")
        groups = summarize(dict(zip(FIELDS, row)) for row in EXAMPLES)
    print("sample,n,initial_errors,day3_errors,withdrawn,recovered,new_errors,gain_pp")
    for sample, s in groups.items():
        gain = s["initial"] - s["later"]
        assert gain == s["withdrawn"] + s["recovered"] - s["new"]
        csv.writer(sys.stdout, lineterminator="\n").writerow(
            [sample, s["n"], s["initial"], s["later"], s["withdrawn"],
             s["recovered"], s["new"], f'{100 * gain / s["n"]:.2f}']
        )


if __name__ == "__main__":
    main()

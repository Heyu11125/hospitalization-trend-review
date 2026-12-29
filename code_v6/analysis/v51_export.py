"""Export identifier and count columns only, without scores, labels or ranks."""
import argparse
from pathlib import Path

import pandas as pd

from v51_core import COMBINED, checked, source_frames
from v51_quota import KEY, COUNTS, integer


def normalize(frame):
    checked(frame)
    if set(frame.columns) != set(KEY + COUNTS):
        raise ValueError(f"expected only {KEY + COUNTS}")
    for name in KEY:
        if frame[name].astype(str).str.strip().eq("").any():
            raise ValueError("empty " + name)
    for name in COUNTS:
        frame[name] = frame[name].map(integer)
        if (frame[name] >= 10**14).any():
            raise ValueError(f"{name} exceeds the shared 14-digit count range")
    return frame


def export(root, out, pooled=False):
    main, flu = source_frames(root)
    pieces = [f[KEY + COUNTS] for f in (main, flu)]
    if pooled:
        for tag, members in COMBINED.items():
            if not set(members).issubset(set(main["sample"])):
                raise ValueError(f"missing members of {tag}")
            group = main.loc[main["sample"].isin(members), KEY + COUNTS]
            pieces.append(group.assign(sample=tag))
    reports = normalize(pd.concat(pieces, ignore_index=True))
    out.mkdir(parents=True, exist_ok=True)
    reports.to_csv(out/"rule_input.csv", index=False)
    print(f"rule_input.csv: {len(reports)} reports, {reports['sample'].nunique()} samples")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--pooled", action="store_true", help="also export DE2024 and DElater")
    args = parser.parse_args()
    export(args.root, args.out, args.pooled)

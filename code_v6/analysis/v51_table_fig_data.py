"""Build the four manuscript data views from already exported N tables.

Run: python -B v51_table_fig_data.py <replay_root> <output_dir>
All inputs and outputs are in output_dir. No panel or analysis code is loaded.
Percent budgets are target shares. Error differences are percentage points.
"""
import argparse
import csv
from itertools import product
from math import isclose, isfinite
from pathlib import Path

FLU = "HHS_flu_2022"
COVID = ("seen", "unseen", "later_seen", "later_unseen", "HHS2022", "CH21all")
SERIES = (*COVID, FLU)
SPLIT = ("HHS2022", "later_seen", "later_unseen", "CH21all", FLU)
SHARES = ("25", "50", "75")
GRID = tuple(map(str, range(0, 101, 5)))


def keyed(folder, name, samples, budgets, menus=()):
    """Key only the requested design, requiring exactly one row per expected key."""
    expected = set(product(samples, budgets, menus) if menus else product(samples, budgets))
    selected = {}
    with (folder / name).open(encoding="utf-8-sig", newline="") as source:
        for row in csv.DictReader(source):
            if None in row or None in row.values():
                raise ValueError(f"{name}: malformed CSV row")
            if row["sample"] not in samples or row["budget"] not in budgets:
                continue  # exclude pooled samples and observed quotas from fixed-share views
            key = (row["sample"], row["budget"])
            if menus:
                key += (row["menu"],)
            if key in selected or key not in expected:
                raise ValueError(f"{name}: duplicate or unexpected key {key}")
            selected[key] = row
    missing = expected.difference(selected)
    if missing:
        raise ValueError(f"{name}: missing keys {sorted(missing)}")
    return selected


def same(a, b, label):
    # The source CSVs round values to 10 significant digits.
    if not isclose(float(a), float(b), abs_tol=1e-8, rel_tol=0):
        raise ValueError(f"{label}: inconsistent source values {a} vs {b}")


def shares(row, alt):
    parts = [row[f"share_{alt}"], row["share_tie"], row["share_C"]]
    if not all(0 <= float(x) <= 1 for x in parts):
        raise ValueError("Invalid resampling share")
    same(sum(map(float, parts)), 1, (row["sample"], row["budget"], alt))
    return parts


def table3(n1, n6):
    for q, sample in product(SHARES, SERIES):
        r = n1[sample, q]
        holm, note = "", ""
        if sample == FLU:
            note = "Influenza is outside the family of 18 COVID-19 comparisons adjusted by Holm"
        else:
            family = n6[sample, q]
            same(r["C_P"], family["C_P"], ("N1/N6 C_P", sample, q))
            holm = family["holm"]
            if not 0 <= float(holm) <= 1:
                raise ValueError(f"Invalid Holm p at {sample}, {q}")
        # N6 supplies only Holm p. Never use its 10,000-draw limits here.
        yield {k: r[k] for k in ("sample", "budget", "slots", "n", "P_err", "C_err",
                                  "C_P", "C_P_lo", "C_P_hi")} | dict(holm=holm, note=note)


def table4(n2, n7, dc):
    for sample, q in product(SPLIT, SHARES):
        p, d = (n2[sample, q, menu] for menu in ("P vs C", "D vs C"))
        out = dict(sample=sample, budget=q)
        for col in ("train_weeks", "test_weeks", "test_slots", "test_n", "test_C"):
            same(p[col], d[col], (sample, q, col))
            if col != "test_C":
                out[col] = p[col]
        same(p["C_minus_alt"], n7[sample, q]["test_C_P"], ("N2/N7 C_P", sample, q))
        for alt, info, draws in (("P", p, n7), ("D", d, dc)):
            if info["chosen"] not in (alt, "C", "tie"):
                raise ValueError(f"Invalid choice at {sample}, {q}, {alt}")
            out[f"chosen_{alt}C"] = info["chosen"]
            out[f"test_{alt}"] = info["test_alt"]
            out["test_C"] = info["test_C"]
            for suffix in ("", "_lo", "_hi"):
                out[f"C_{alt}{suffix}"] = info[f"C_minus_alt{suffix}"]
            a, tie, c = shares(draws[sample, q], alt)
            out.update({f"share_{alt}": a, f"share_tie_{alt}C": tie, f"share_C_{alt}C": c})
        yield out


def figure3(n1):
    for sample, q, rule in product(SERIES, GRID, "RDPC"):
        r = n1[sample, q]
        n, e = int(r["n"]), float(r[f"{rule}_err"])
        if not n > 0 or not isfinite(e) or not 0 <= e <= n:
            raise ValueError(f"Invalid denominator or errors at {sample}, {q}, {rule}")
        yield dict(sample=sample, budget=q, rule=rule, error_pct=100 * e / n)


def figure4(n1, n8):
    # The two group means describe all reports in each group, regardless of quota.
    for sample, group in product(SERIES, ("declines", "others")):
        key = f"yield_{group}"
        cols = (key, key + "_lo", key + "_hi")
        values = {tuple(n8[sample, q][col] for col in cols) for q in SHARES}
        if len(values) != 1:
            raise ValueError(f"N8: {key} changed with budget in {sample}")
        value, lo, hi = values.pop()
        yield dict(panel="a", sample=sample, group=group, budget="", net_per_100=value,
                   lo=lo, hi=hi, slots="", exchanged="", fix_fn="", fix_fp="", new="", net="")
    # in/out use expected shifted slot mass. These are counts, not group means.
    us = ("HHS2022", "25")
    r = n8[us]
    same(r["slots"], n1[us]["slots"], "N1/N8 slots")
    for direction in ("in", "out"):
        counts = {col: r[f"{direction}_{col}"] for col in ("fix_fn", "fix_fp", "new", "net")}
        yield dict(panel="b", sample=us[0], group=direction, budget=us[1],
                   net_per_100="", lo="", hi="", slots=r["slots"], exchanged=r["exchanged"],
                   **counts)


def build(folder):
    folder = Path(folder)
    n1 = keyed(folder, "added_fixed_quota_rules.csv", SERIES, GRID)
    n2 = keyed(folder, "added_chronological_checks.csv", SPLIT, SHARES, ("P vs C", "D vs C"))
    n6 = keyed(folder, "added_adjusted_p_values.csv", COVID, SHARES)
    n7 = keyed(folder, "added_selection_stability_P.csv", SPLIT, SHARES)
    dc = keyed(folder, "added_selection_stability_D.csv", SPLIT, SHARES)
    n8 = keyed(folder, "added_exchanged_slots.csv", SERIES, SHARES)
    views = {
        "table3.csv": list(table3(n1, n6)), "table4.csv": list(table4(n2, n7, dc)),
        "plot_quota_curves.csv": list(figure3(n1)), "plot_net_corrections.csv": list(figure4(n1, n8)),
    }
    for name, rows in views.items():
        with (folder / name).open("w", encoding="utf-8-sig", newline="") as dest:
            writer = csv.DictWriter(dest, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        print(f"{name}: {len(rows)} rows")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("replay_root", help="kept for a uniform command line; not read")
    parser.add_argument("output_dir", type=Path)
    build(parser.parse_args().output_dir)


if __name__ == "__main__":
    main()

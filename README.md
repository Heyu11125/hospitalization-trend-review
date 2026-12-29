# Rechecking weekly hospitalization trends

Python and R code for *Prioritizing rechecks of weekly hospitalization classifications under fixed quotas: revision direction and comparative evidence from three countries* (manuscript v6.3, which redraws the figures of v6.2 from the same tables).

A reported weekly decline can disappear when the current count rises, and a missed one can emerge when a reported count falls. The analysis follows **both weeks** across releases and compares rules for choosing which reports to recheck three days later when only a fixed share can wait.

| Rule | Order of rechecks |
| --- | --- |
| R | Random |
| D | Initial declines first, in random order |
| P | Initial declines first, then by distance from the threshold |
| C | All reports together, by distance from the threshold |

## Contents

| Folder | Content |
| --- | --- |
| [code_v6](code_v6) | Fixed-quota rules, chronological checks, adjusted p values, other added analyses and a second implementation in R |
| [code_v6/figures_r](code_v6/figures_r) | R code for all 20 figures (Figs. 1–5 and S1–S15) |
| [code_v6/figures](code_v6/figures) | Earlier Python versions of the v6.2 figures, kept for reference |
| [code](code) | The 37 scripts of v4.2, unchanged. They produce the tables that the added analyses and figures build on |
| [quickstart.py](quickstart.py) | A four-record example with invented counts |

## Checks that need no data

```sh
python -m pip install -r code_v6/requirements.txt
python -B code_v6/tests/test_quota.py
python -B quickstart.py
```

The first check compares the four rules with 18 cases worked by hand, including ties, zero counts and quotas that split a tied group.

## Rebuild the added tables and the figures

```sh
bash code_v6/run_all.sh ROOT OUT
```

ROOT holds the replication data (`data/`, `tables/` and `expected/`), which are not included in this repository, and OUT is a new folder. The run takes about a minute. It rebuilds 12 added tables, compares the Python and R results report by report, draws the figures in R and compares the tables with `expected/`. It stops at the first failure, and `OUT/logs` keeps the output of each step. The study used Python 3.14.7, R 4.6.1 with svglite 2.2.2 and ragg 1.5.2, and the Arial font. [run_all.R](code_v6/figures_r/run_all.R) lists the options for drawing selected figures. It stops if labels in a figure overlap. We tested the figure code on macOS only.

| Output in OUT/results | Content |
| --- | --- |
| added_fixed_quota_rules.csv | Expected errors under R, D, P and C at each quota, with paired intervals |
| added_chronological_checks.csv | Rules chosen on earlier weeks and assessed on later weeks |
| added_selection_stability_P.csv, added_selection_stability_D.csv | How often resampled earlier weeks chose each rule |
| added_adjusted_p_values.csv, added_block_lengths.csv | The 18 comparisons of C with P, Holm and BH adjustment, and 2-, 4- and 8-week blocks |
| added_one_day_delay.csv | Rechecking one third of reports against delaying every report by one day |
| added_sensitivity.csv, added_quarters.csv, added_common_references.csv | Thresholds, reference ages, small counts, omitted regions and quarters |
| added_common_strata.csv, added_exchanged_slots.csv | Mix of initial errors, and reports exchanged between P and C |

The v4.2 workflow in `code/` starts from the full review package and has its own [requirements](requirements.txt).

## Data sources and reuse

Counts come from the [Robert Koch Institute](https://doi.org/10.5281/zenodo.25317093), the [German Hospitalization Nowcast Hub](https://github.com/KITmetricslab/hospitalization-nowcast-hub/tree/7314dc60985981fdd144453e4fcf820e95a32b99), [US HHS via Delphi COVIDcast](https://cmu-delphi.github.io/delphi-epidata/api/covidcast-signals/hhs.html) and the [Swiss Federal Office of Public Health](https://opendata.swiss/en/dataset/covid-19-schweiz). A fresh download may reflect later revisions.

The [MIT license](LICENSE) covers the authors' software and its documentation. Source data, third-party software and the manuscript retain their own terms. Please cite the repository URL and the release tag or commit.

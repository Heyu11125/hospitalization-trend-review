# Rechecking weekly hospitalization trends

Python and R code for *Revision direction and local review priorities in weekly hospitalization reports* (manuscript v4.2).

A weekly decline can disappear when the current count rises. It can also emerge when a previously reported count falls. The analysis follows **both weeks** across releases. We compare two ways to allocate the same number of reviews. One prioritizes apparent declines. The other prioritizes reports closest to the threshold. The weekly quota can track the number of apparent declines or cover a fixed share of reports.

For Figure 5 and Table S13, select the seven strategies in `plus_closest` from the outputs of [loss_maps.py](code/loss_maps.py) and [revision.py](code/revision.py). The cost grid varies the price of a missed decline and the cost of waiting. The resampling analysis holds both prices fixed and reselects the lowest-loss strategy in each draw.

## Try a four-record example

Python 3.12 is sufficient for both commands. Run them from the repository root.

```sh
python -B code/check_delivery.py
python -B quickstart.py
```

The first command checks the SHA-256 manifest. The second uses invented counts. One false decline disappears, one missed decline is recovered and one new error appears. Disagreement falls from two of four records to one of four, a gain of 25 percentage points.

To use your own data, run `python -B quickstart.py path/to/panel.csv`. Supply one row per region and week with these columns. Counts must be nonnegative integers.

| Column | Meaning |
| --- | --- |
| sample | Group to summarize separately |
| X0, Z0 | Current and preceding weekly counts at first availability |
| X3, Z3 | Both counts three days later |
| XR, ZR | Both counts at the reference age, 40 days in the study |

The decline indicator is one when `Z > 0` and `10 * X <= 9 * Z`. All other pairs, including a zero preceding count, have indicator zero. Gain is the fall in the proportion of classifications that disagree with the reference, multiplied by 100. The example computes paired point estimates. Block intervals and policy comparisons are part of the full analysis.

## Study workflow

The 37 scripts in [code](code) match the study scripts supplied for peer review. This public repository includes the software and example. The separate replication package contains the dated analysis panels, frozen estimates, protocol files, expected results and detailed instructions. A fresh download of a surveillance series may reflect later revisions.

| Task | Start here |
| --- | --- |
| Core estimates and calendar block resampling | [analyse.py](code/analyse.py) |
| Matched US series and error decomposition | [paired_streams.py](code/paired_streams.py), [composition.py](code/composition.py) |
| Review priorities, losses and multiple comparisons | [review_value.py](code/review_value.py), [loss_maps.py](code/loss_maps.py), [multiplicity.py](code/multiplicity.py) |
| Refit public comparators | [refit_models.py](code/refit_models.py), [R adapter](code/refit/public_models.R) |
| Figures and numerical checks | [figures.py](code/figures.py), [verify.py](code/verify.py), [verify.R](code/verify.R) |

With the full replication package, run the following in an extracted working copy containing `data/`, `protocol/` and `code/`. The reference environment used Python 3.12.14, R 4.6.0 and Arial. Omit `--R` to skip the independent base R checks. Keep Python assertions enabled.

```sh
python -m pip install -r requirements.txt
python -B code/run.py --R
```

See `REPRODUCE.md` in that package for the optional refits and source reconstruction. The main analysis reads archived estimates. Refitting additionally requires [baselinenowcast](https://github.com/epinowcast/baselinenowcast) and [DelphiRF](https://github.com/cmu-delphi/DelphiRF).

## Sources and reuse

The main series come from the [Robert Koch Institute](https://github.com/robert-koch-institut/COVID-19-Hospitalisierungen_in_Deutschland), [US HHS via Delphi COVIDcast](https://cmu-delphi.github.io/delphi-epidata/api/covidcast-signals/hhs.html) and [Swiss Federal Office of Public Health](https://opendata.swiss/en/dataset/covid-19-schweiz). The [MIT license](LICENSE) covers the authors’ software and accompanying code documentation. Source data, third-party software and the manuscript retain their own terms. Please cite the repository URL and commit when reporting results based on this code.


## Additional analyses

With the confidential analysis inputs, the standard run also evaluates count strata, changes in their composition, substitutions of each weekly count, chronological priority selection for COVID-19 and US influenza and model comparisons using common update dates. The reviewer package contains these derived inputs and the expected outputs. The public example requires no research data.

To refit the annual and per-reading comparisons from the reviewer package, run `python -B code/annual_models.py` there using the same R packages as for `refit_models.py`. The two commands support the same optional `--cache` and `--work-dir` arguments on Windows. The annual comparison holds training dates and update frequency fixed across three methods. The per-reading comparison estimates the delay distribution and the ratio on the same complete histories at each day-3 reading.

#!/usr/bin/env bash
# Rebuild the added tables and all figures except Fig. 2.
# Usage: bash code_v6/run_all.sh ROOT OUT
#   ROOT  folder with data/ and tables/ (see README, "Data")
#   OUT   new or empty output folder
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "${1:?folder with data/ and tables/}" && pwd)
mkdir -p "${2:?output folder}"; out=$(cd "$2" && pwd)
[[ -z $(ls -A "$out") ]] || { echo "Output folder must be empty" >&2; exit 1; }
export PYTHONOPTIMIZE=0 MPLCONFIGDIR="$out/cache" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
code="$here/analysis"; res="$out/results"; mkdir -p "$res" "$out/logs"
# The checks compare new values with the archived capacity.csv and time_split.csv.
work="$out/root"; mkdir -p "$work/tables_ref"; ln -s "$root/data" "$work/data"; ln -s "$root/tables" "$work/tables"
cp "$root/tables/capacity.csv" "$root/tables/time_split.csv" "$work/tables_ref/"
job() { local name=$1; shift; "$@" > "$out/logs/$name.txt" 2>&1 || { echo "FAILED: $name (see logs/$name.txt)" >&2; return 1; }; echo "done: $name"; }
finish() { local bad=0 p; for p in "$@"; do wait "$p" || bad=1; done; [[ $bad == 0 ]] || exit 1; }
pids=()
for j in n1_n2 n3_n6 n7 n8 batch_tests common_refs; do job "$j" python3 -B "$code/v51_$j.py" "$work" "$res" & pids+=($!); done
finish "${pids[@]}"
job table_fig_data python3 -B "$code/v51_table_fig_data.py" "$work" "$res"
job export python3 -B "$code/v51_export.py" "$work" "$res" --pooled
pids=()
job quarters python3 -B "$code/v51_n10_quarters.py" "$code" "$work" "$res" "$res/added_sensitivity.csv" & pids+=($!)
job block_lengths python3 -B "$code/v51_n11_block_length.py" "$code" "$work" "$res" "$res/added_adjusted_p_values.csv" & pids+=($!)
job rules_python python3 -B "$code/v51_rules_first.py" "$res/rule_input.csv" "$res" & pids+=($!)
job rules_r Rscript --vanilla "$code/v51_rules_second.R" "$res/rule_input.csv" "$res" & pids+=($!)
job figures python3 -B "$here/figures/run_all.py" --tables "$root/tables" --panel "$root/data/panel.csv" --new "$res" --out "$out/figures" & pids+=($!)
finish "${pids[@]}"
job compare python3 -B "$code/v51_compare.py" "$res" "$res" --input "$res/rule_input.csv"
if [[ -d "$root/expected" ]]; then python3 -B "$here/check_results.py" "$res" "$root/expected"; fi

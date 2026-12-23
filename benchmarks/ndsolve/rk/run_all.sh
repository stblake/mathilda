#!/bin/sh
# Run the three sides of the explicit-method sweep back to back (so the time
# ratios are taken under the same load) and write results_*.tsv here.
#   sh run_all.sh [mathilda-binary] [python] [wolframscript]
HERE=$(cd "$(dirname "$0")" && pwd)
M=${1:-$HERE/../../../Mathilda}
PY=${2:-$HERE/../../.venv/bin/python}
WS=${3:-/Applications/Mathematica.app/Contents/MacOS/wolframscript}
"$M" -file "$HERE/bench_mathilda.m" > "$HERE/results_mathilda.tsv" 2>&1
"$PY" -I "$HERE/bench_scipy.py" > "$HERE/results_scipy.tsv" 2>&1
[ -x "$WS" ] && "$WS" -file "$HERE/bench_reference.wls" 2>/dev/null | grep -v '^$' | grep -v '::' > "$HERE/results_reference.tsv"

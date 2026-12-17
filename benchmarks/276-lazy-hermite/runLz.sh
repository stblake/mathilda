#!/bin/bash
# runLz.sh: every corpus case end to end, once with the integral basis
# ("Trager") and once with Bronstein's lazy Hermite reduction ("BronsteinLazy"),
# one process per run.  Usage: benchmarks/276-lazy-hermite/runLz.sh  (repo root)
cd "$(dirname "$0")/../.." || exit 1
D=benchmarks/276-lazy-hermite; out=$D/results/$(date +%Y-%m-%d)-lazy-raw.tsv
echo -e "case\tfamily\tsetting\ttotal_s\troute\tresult\tleaves" > $out
n=$(grep -c '^ {"' $D/corpus.m); nx=12
one() {  # $1 index, $2 useX, $3 setting
  cf=$(mktemp).m
  { echo "caseIdx = $1; useX = $2; ap = \"$3\";"; cat $D/caseLz.m; } > $cf
  r=$(timeout 700 ./Mathilda -file $cf 2>&1 | grep "^RESULT|" | head -1)
  rm -f $cf
  [ -z "$r" ] && r="RESULT|case$1|?|$3|||NO-RESULT|"
  IFS='|' read -r _ nm fam s tt route ok lc <<< "$r"
  echo -e "$nm\t$fam\t$s\t$tt\t$route\t$ok\t$lc" >> $out
}
for i in $(seq 1 $((n - nx))); do one $i False Trager; one $i False BronsteinLazy; done
for i in $(seq 1 $nx); do one $i True Trager; one $i True BronsteinLazy; done
echo "$out"

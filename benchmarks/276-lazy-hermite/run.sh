#!/bin/bash
# run.sh: each corpus case in its own process; stage times from the verbose trace.
# Usage: benchmarks/276-lazy-hermite/run.sh [first last]   (from the repo root)
cd "$(dirname "$0")/../.." || exit 1
D=benchmarks/276-lazy-hermite; out=$D/results/$(date +%Y-%m-%d)-raw.tsv
n=$(grep -c '^ {"' $D/corpus.m); a=${1:-1}; b=${2:-$n}
echo -e "case\tfamily\tirreducible\ttotal_s\tbasis_s\thermite_s\tresult\tleaves" > $out
for i in $(seq $a $b); do
  log=$(mktemp); cf=$(mktemp).m
  { echo "caseIdx = $i;"; cat $D/case.m; } > $cf
  timeout 700 ./Mathilda -file $cf > $log 2>&1
  bs=$(grep -o "integral basis at the shifted curve)   \[[0-9.]* s\]" $log | grep -o "[0-9.]* s" | awk '{s+=$1} END {print s+0}')
  hs=$(grep -o "hermiteReduce (general record)   \[[0-9.]* s\]" $log | grep -o "[0-9.]* s" | awk '{s+=$1} END {print s+0}')
  r=$(grep "^RESULT|" $log | head -1)
  IFS='|' read -r _ nm fam irr tt ok lc <<< "$r"
  [ -z "$nm" ] && nm="case$i" && ok="NO-RESULT"
  echo -e "$nm\t$fam\t$irr\t$tt\t$bs\t$hs\t$ok\t$lc" >> $out
  rm -f $log $cf
done
echo "$out"

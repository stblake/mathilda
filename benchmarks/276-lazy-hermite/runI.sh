#!/bin/bash
# runI.sh: Phase 0 of BronsteinLazy -- the suitable basis (I-basis, RR-3562 Sec 3)
# alone on the shifted curve, one process per case, with the full record built
# beside it as a check (integrality of every I-basis element, and the derivation
# against one rebuilt from the power basis).
# Usage: benchmarks/276-lazy-hermite/runI.sh [families [first]]   (from the repo root)
#   families: a regex on the family letter, default "S|D|M|P|X" (K needs the
#   pipeline's number-field setup and is measured end to end in Phase 2).
cd "$(dirname "$0")/../.." || exit 1
D=benchmarks/276-lazy-hermite; out=$D/results/$(date +%Y-%m-%d)-I-raw.tsv
fams=${1:-S|D|M|P|X}
[ "${2:-1}" = 1 ] && echo -e "case\tfamily\tpower_s\tsuitable_s\tsteps\tdegE0\tdegE\tE0_multiplicities\tchecked\tfull_record_s" > $out
[ "${2:-1}" = 1 ] || true
fam_of() {  # $1 index, $2 useX: the family letter from corpus.m, without running anything
  if [ "$2" = True ]; then echo X; else
    grep '^ {"' $D/corpus.m | head -$((n - nx)) | sed -n "${1}p" | sed 's/^ {"[^"]*", *"\([A-Z]\)".*/\1/'; fi
}
run() {  # $1 index, $2 useX
  [[ "$(fam_of $1 $2)" =~ ^($fams)$ ]] || return 0
  cf=$(mktemp).m
  { echo "caseIdx = $1; useX = $2; check = True;"; cat $D/caseI.m; } > $cf
  r=$(timeout 700 ./Mathilda -file $cf 2>&1 | grep "^RESULT|" | head -1)
  rm -f $cf
  [ -z "$r" ] && r="RESULT|case$1|?|||||||NO-RESULT|"
  IFS='|' read -r _ nm fam p s st e0 e mult ok full <<< "$r"
  [[ "$fam" =~ ^($fams)$ || "$fam" == "?" ]] && echo -e "$nm\t$fam\t$p\t$s\t$st\t$e0\t$e\t$mult\t$ok\t$full" >> $out
}
n=$(grep -c '^ {"' $D/corpus.m); nx=12
first=${2:-1}
for i in $(seq $first $((n - nx))); do run $i False; done
for i in $(seq 1 $nx); do run $i True; done
echo "$out"

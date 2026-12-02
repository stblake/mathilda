#!/bin/bash
# The whole table: every family size, msolve and Mathilda, GF(p) and Q,
# DRL and Lex.  One Mathilda process at a time, at most 4 worker threads
# (MATHILDA_MP_THREADS=4): the machine is shared.
#   bench_all.sh BINARY FAMDIR OUTFILE [METHODS...]
#   METHODS default: Automatic
# Each Mathilda case is capped at TIMEOUT seconds (env, default 120) and 3 GB.
# DOMS (default "p q") and ORDS (default "drl lex") narrow the table;
# NO_MSOLVE=1 skips the msolve half.
BIN=$1; DIR=$2; OUT=$3; shift 3
METHODS=${*:-Automatic}
TO=${TIMEOUT:-120}
HERE=$(cd "$(dirname "$0")" && pwd)
CASES="cyclic4 cyclic5 cyclic6 cyclic7 katsura4 katsura5 katsura6 katsura7 katsura8 katsura9
       eco6 eco7 eco8 eco9 eco10 noon3 noon4 noon5 noon6 noon7 reimer3 reimer4 reimer5 reimer6"
: > "$OUT"
if [ -z "$NO_MSOLVE" ]; then
  for c in $CASES; do
    "$HERE/run_msolve.sh" "$DIR" "$c" p gb "$TO" >> "$OUT"
    "$HERE/run_msolve.sh" "$DIR" "$c" q solve "$TO" >> "$OUT"
  done
fi
JOBS=$(mktemp -t gbjobs)
for m in $METHODS; do
  for c in $CASES; do
    for d in ${DOMS:-p q}; do
      for o in ${ORDS:-drl lex}; do
        echo "$c $d $o $m" >> "$JOBS"
      done
    done
  done
done
xargs -P 1 -L 1 sh -c "\"$HERE/run_mathilda.sh\" \"$BIN\" \"$DIR\" \$0 \$1 \$2 \$3 $TO" < "$JOBS" >> "$OUT"
rm -f "$JOBS"

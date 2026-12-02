#!/bin/bash
# Time msolve on one benchmark case (single thread).
#   run_msolve.sh FAMDIR CASE DOMAIN MODE [TIMEOUT]
#   DOMAIN: p | q
#   MODE:   gb    -- the reduced DRL Groebner basis (-g 2; over Q msolve prints
#                    the basis for its first prime only, so use DOMAIN p)
#           solve -- msolve's full solver: DRL F4 + FGLM to a rational
#                    parametrization (lifted multimodularly over Q, -P 1),
#                    the counterpart of a Lex basis by FGLM
# Prints: CASE DOMAIN MODE seconds, msolve's own "overall time" (elapsed),
# plus its zero-reduction count, or FAIL/TIMEOUT.
DIR=$1; CASE=$2; DOM=$3; MODE=$4; TO=${5:-300}
case $MODE in
  gb)    FLAGS="-g 2" ;;
  solve) FLAGS="-P 1" ;;
esac
LOG=$( (ulimit -t "$TO"; msolve -t 1 -v 1 $FLAGS -f "$DIR/${CASE}_${DOM}.ms" -o /dev/null) 2>&1 )
RC=$?
T=$(echo "$LOG" | sed -n 's/.*msolve overall time *\([0-9.]*\) sec.*/\1/p' | tail -1)
Z=$(echo "$LOG" | sed -n 's/^#zero reductions *\([0-9]*\).*/\1/p' | head -1)
if [ $RC -ne 0 ] || [ -z "$T" ]; then echo "$CASE $DOM $MODE FAIL($RC)"
else echo "$CASE $DOM $MODE $T zero=$Z"; fi

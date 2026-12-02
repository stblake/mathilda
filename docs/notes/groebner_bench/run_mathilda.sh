#!/bin/bash
# Time Mathilda's GroebnerBasis on one benchmark case.
#   run_mathilda.sh BINARY FAMDIR CASE DOMAIN ORDER [METHOD] [TIMEOUT]
#   DOMAIN: p (GF(2147483629)) | q (the rationals)
#   ORDER:  drl | lex
#   METHOD: Automatic | F4 | F5 | Buchberger | GroebnerWalk   (default Automatic)
# Prints: CASE DOMAIN ORDER METHOD seconds basis-length  (or TIMEOUT)
# One process per case; the time is AbsoluteTiming of the GroebnerBasis call
# alone (startup and parsing excluded).  The engines are single-threaded except
# the multimodular image batches, capped at 4 workers (MATHILDA_MP_THREADS).
BIN=$1; DIR=$2; CASE=$3; DOM=$4; ORD=$5; METH=${6:-Automatic}; TO=${7:-300}
export MATHILDA_MP_THREADS=${MATHILDA_MP_THREADS:-4}
case $ORD in
  drl) MO="DegreeReverseLexicographic" ;;
  lex) MO="Lexicographic" ;;
esac
# a named method is a string in Mathilda (xargs strips any quotes given)
METH=$(printf '%s' "$METH" | tr -d '"')
case $METH in Automatic) MEXPR=Automatic ;; *) MEXPR="\"$METH\"" ;; esac
MOD=""
[ "$DOM" = p ] && MOD=", Modulus -> 2147483629"
SCRIPT=$(mktemp -t gbbench).m
cat > "$SCRIPT" <<EOF
Get["$DIR/$CASE.m"];
r = AbsoluteTiming[TimeConstrained[MemoryConstrained[
      GroebnerBasis[sys, vars, MonomialOrder -> $MO, Method -> $MEXPR$MOD],
      3*2^30, \$Aborted], $TO, \$Aborted]];
Print["$CASE $DOM $ORD $METH ", If[r[[2]] === \$Aborted, "TIMEOUT", ToString[NumberForm[r[[1]], {8, 3}]] <> " " <> ToString[Length[r[[2]]]]]];
EOF
"$BIN" -file "$SCRIPT"
rm -f "$SCRIPT"

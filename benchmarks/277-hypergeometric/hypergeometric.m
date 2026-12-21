(* ==========================================================================
   277-hypergeometric -- the hypergeometric family (issue #195), Mathilda and
   the Wolfram Language columns.  Twins: hypergeometric.py (SciPy, mpmath,
   sympy), hypergeometric.mac (Maxima), hypergeometric.input (FriCAS).

   Run by hand:   cd benchmarks/277-hypergeometric && ../../Mathilda -file hypergeometric.m
                  wolframscript -file hypergeometric.m

   Functions (label prefix):  0F1 1F1 U 2F1 3F2 (HypergeometricPFQ with p=3,
   q=2) and the regularized 0F1R 1F1R 2F1R.
   Input classes (label suffix):
     mreal      machine real parameters and z, a fixed set of ~20 points
                spanning the regimes (small/large |z|, z near 1, large and
                negative parameters, terminating series)
     mcplx      the same parameters, complex z
     mpfr30r    the real set at 30 digits     mpfr30c  the complex set at 30
     mpfr100r   the real set at 100 digits
     exact      the real set as exact rationals: N[F[exact...], 30], i.e. the
                exact evaluation (closed form or unevaluated) plus its 30-digit
                numericalisation
     vec.real / vec.cplx   one call on a packed array of 10^5 machine points
                (z on a fixed uniform grid, complex grid = grid + c I); one
                timed run, no warm-up (benchOnce): the slowest system needs up
                to ~45 s for one of these, so run the job with --timeout 900
   plus 2F1.issue195.{machine,mpfr30,exact}: Hypergeometric2F1[-700, 3/2, 5/2,
   2 + I], the issue's terminating series with catastrophic cancellation.

   CHECK of a point set: Round[10^6 Sum (Log|v| + (Re v + Im v)/|v|)], which
   sees both a wrong magnitude and a wrong phase of any single value; of a
   packed case: Round[10^6 Mean[Re v + Im v]].  The point tables are rendered
   into all four halves from one table, so the inputs are identical.
   ========================================================================== *)

Get["../harness.m"];
require[{"Hypergeometric0F1", "Hypergeometric1F1", "HypergeometricU",
         "Hypergeometric2F1", "HypergeometricPFQ", "Hypergeometric0F1Regularized",
         "Hypergeometric1F1Regularized", "Hypergeometric2F1Regularized"}];

pts["0F1"] = {{1/2, 5/2},
  {3/2, -1/2},
  {13/4, 41/4},
  {21/2, -121/4},
  {101/2, 301/2},
  {3/2, -2001/2},
  {-5/2, 7/2},
  {1/3, 1/10},
  {7/3, -1/100},
  {5, 50},
  {21/2, 2001/2},
  {1/2, -401/4},
  {2, 1/1000},
  {40, -400},
  {3/4, 250},
  {2/3, -7},
  {9, -81/2},
  {1/5, 3},
  {17/2, -1},
  {6, 20}};
ptsC["0F1"] = {{1/2, 5/2 + (1) I},
  {3/2, -1/2 + (2) I},
  {13/4, 41/4 + (-3) I},
  {21/2, -121/4 + (5) I},
  {101/2, 301/2 + (10) I},
  {3/2, -2001/2 + (1) I},
  {-5/2, 7/2 + (1/2) I},
  {1/3, 1/10 + (1/10) I},
  {7/3, -1/100 + (1/7) I},
  {5, 50 + (50) I},
  {21/2, 2001/2 + (-20) I},
  {1/2, -401/4 + (3) I},
  {2, 1/1000 + (1/3) I},
  {40, -400 + (40) I},
  {3/4, 250 + (-5) I},
  {2/3, -7 + (1) I},
  {9, -81/2 + (1) I},
  {1/5, 3 + (2) I},
  {17/2, -1 + (-1/2) I},
  {6, 20 + (4) I}};
vec["0F1"] = {{3/2}, -50, 50, 1/2};
pts["1F1"] = {{1/2, 3/2, 5/2},
  {1, 2, -40},
  {-5/2, 7/2, 10},
  {13/4, 1/4, -30},
  {1/3, 5/3, 100},
  {10, 20, -50},
  {-20, 3/2, 5},
  {2, 5/2, 1/100},
  {101/2, 51/2, -301/4},
  {3/4, -5/2, 7/2},
  {1/2, 3/2, -200},
  {7, 1/2, 25},
  {1/5, 9/5, 2/5},
  {-7/2, 1/3, -12},
  {40, 41/2, -3},
  {2/3, 4, -500},
  {1, 1/2, 1/2},
  {-30, 5, 20},
  {5/2, 3/2, 300},
  {1/4, 7, -7/10}};
ptsC["1F1"] = {{1/2, 3/2, 5/2 + (1) I},
  {1, 2, -40 + (3) I},
  {-5/2, 7/2, 10 + (2) I},
  {13/4, 1/4, -30 + (-5) I},
  {1/3, 5/3, 100 + (10) I},
  {10, 20, -50 + (1) I},
  {-20, 3/2, 5 + (1) I},
  {2, 5/2, 1/100 + (1/10) I},
  {101/2, 51/2, -301/4 + (4) I},
  {3/4, -5/2, 7/2 + (1/2) I},
  {1/2, 3/2, -200 + (7) I},
  {7, 1/2, 25 + (-3) I},
  {1/5, 9/5, 2/5 + (1) I},
  {-7/2, 1/3, -12 + (2) I},
  {40, 41/2, -3 + (1) I},
  {2/3, 4, -500 + (20) I},
  {1, 1/2, 1/2 + (1/2) I},
  {-30, 5, 20 + (3) I},
  {5/2, 3/2, 300 + (-10) I},
  {1/4, 7, -7/10 + (1/5) I}};
vec["1F1"] = {{1/2, 3/2}, -30, 30, 1/2};
pts["U"] = {{1/2, 3/2, 5/2},
  {1, 2, 1/10},
  {-5/2, 7/2, 10},
  {13/4, 1/4, 30},
  {1/3, 5/3, 100},
  {10, 20, 50},
  {2, 5/2, 1/100},
  {3/4, -5/2, 7/2},
  {1/2, 3/2, 200},
  {7, 1/2, 1/4},
  {-3, 1/2, 2},
  {3/2, 3, 5},
  {1/5, 9/5, 2/5},
  {5/2, 1/2, 1/2},
  {2/3, 4, 3},
  {1, 1, 1},
  {7/2, 5/2, 15},
  {1/4, -1/3, 8},
  {4, 2, 1/5},
  {3/2, 1/2, 40}};
ptsC["U"] = {{1/2, 3/2, 5/2 + (1) I},
  {1, 2, 1/10 + (1/10) I},
  {-5/2, 7/2, 10 + (2) I},
  {13/4, 1/4, 30 + (-5) I},
  {1/3, 5/3, 100 + (10) I},
  {10, 20, 50 + (3) I},
  {2, 5/2, 1/100 + (1/10) I},
  {3/4, -5/2, 7/2 + (1/2) I},
  {1/2, 3/2, 200 + (7) I},
  {7, 1/2, 1/4 + (1) I},
  {-3, 1/2, 2 + (1) I},
  {3/2, 3, 5 + (-2) I},
  {1/5, 9/5, 2/5 + (1) I},
  {5/2, 1/2, 1/2 + (1/2) I},
  {2/3, 4, 3 + (3) I},
  {1, 1, 1 + (1) I},
  {7/2, 5/2, 15 + (-4) I},
  {1/4, -1/3, 8 + (2) I},
  {4, 2, 1/5 + (1/5) I},
  {3/2, 1/2, 40 + (9) I}};
vec["U"] = {{1/2, 3/2}, 1/100, 50, 1};
pts["2F1"] = {{1/2, 1/4, 3/2, 1/2},
  {1/3, 2/3, 5/6, 27/32},
  {1, 1, 2, -1/2},
  {1/2, 1/2, 1, 99/100},
  {2, 3, 4, -5},
  {1/4, 3/4, 7/2, -50},
  {-10, 3/2, 5/2, 3},
  {1, 2, 3, 1/2},
  {10, 20, 15, 1/4},
  {3/2, 1/2, 2, -1},
  {1/2, 1/3, 1/4, 19/20},
  {1, 1, 1/2, -3/4},
  {-20, 1/2, 3/2, -2},
  {5/2, 7/2, 1, 9/10},
  {1/5, 2/5, 7/5, -9/10},
  {3, -5/2, 1/2, 1/3},
  {1/3, 1, 4/3, -100},
  {7/4, 1/4, 5/2, -1/9},
  {2/3, 5/3, 1/2, 3/5},
  {1, 3/2, 5/2, -20}};
ptsC["2F1"] = {{1/2, 1/4, 3/2, 1/2 + (1/2) I},
  {1/3, 2/3, 5/6, 27/32 + (1/4) I},
  {1, 1, 2, -1/2 + (1/3) I},
  {1/2, 1/2, 1, 99/100 + (1/10) I},
  {2, 3, 4, -5 + (3) I},
  {1/4, 3/4, 7/2, -50 + (10) I},
  {-10, 3/2, 5/2, 3 + (1) I},
  {1, 2, 3, 1/2 + (3) I},
  {10, 20, 15, 1/4 + (1/4) I},
  {3/2, 1/2, 2, -1 + (1) I},
  {1/2, 1/3, 1/4, 19/20 + (1/100) I},
  {1, 1, 1/2, -3/4 + (1/2) I},
  {-20, 1/2, 3/2, -2 + (1) I},
  {5/2, 7/2, 1, 9/10 + (1/10) I},
  {1/5, 2/5, 7/5, -9/10 + (1/5) I},
  {3, -5/2, 1/2, 1/3 + (1/3) I},
  {1/3, 1, 4/3, -100 + (5) I},
  {7/4, 1/4, 5/2, -1/9 + (1/9) I},
  {2/3, 5/3, 1/2, 3/5 + (1/5) I},
  {1, 3/2, 5/2, -20 + (2) I}};
vec["2F1"] = {{1/2, 1/3, 3/2}, -5, 19/20, 1/2};
pts["3F2"] = {{1/2, 1/4, 1, 3/2, 2, 1/2},
  {1, 1, 1, 2, 2, -1/2},
  {1/3, 2/3, 1, 3/2, 5/2, 9/10},
  {1, 2, 3, 4, 5, -3/4},
  {-5, 1/2, 3/2, 2, 5/2, 2},
  {1/2, 1/2, 1/2, 1, 1, 1/4},
  {2, 1/2, 1/3, 7/2, 5/2, -10},
  {1, 1, 1, 2, 2, 1},
  {3/4, 5/4, 1, 7/4, 9/4, -99/100},
  {1/5, 1, 2, 3, 5/2, 1/3},
  {1/2, 1, 1, 3/2, 2, -2},
  {1, 1, 1/2, 3, 5/2, 3/5},
  {-3, 2, 1/2, 5/2, 1, -4},
  {1/3, 1/3, 1/3, 4/3, 4/3, -1/3},
  {2, 2, 2, 3, 3, 1/10}};
ptsC["3F2"] = {{1/2, 1/4, 1, 3/2, 2, 1/2 + (1/2) I},
  {1, 1, 1, 2, 2, -1/2 + (1/4) I},
  {1/3, 2/3, 1, 3/2, 5/2, 9/10 + (1/100) I},
  {1, 2, 3, 4, 5, -3/4 + (1/4) I},
  {-5, 1/2, 3/2, 2, 5/2, 2 + (1) I},
  {1/2, 1/2, 1/2, 1, 1, 1/4 + (1/4) I},
  {2, 1/2, 1/3, 7/2, 5/2, -10 + (3) I},
  {1, 1, 1, 2, 2, 1 + (1/3) I},
  {3/4, 5/4, 1, 7/4, 9/4, -99/100 + (1/100) I},
  {1/5, 1, 2, 3, 5/2, 1/3 + (1/5) I},
  {1/2, 1, 1, 3/2, 2, -2 + (1) I},
  {1, 1, 1/2, 3, 5/2, 3/5 + (1/5) I},
  {-3, 2, 1/2, 5/2, 1, -4 + (2) I},
  {1/3, 1/3, 1/3, 4/3, 4/3, -1/3 + (1/3) I},
  {2, 2, 2, 3, 3, 1/10 + (1/10) I}};
vec["3F2"] = {{1/2, 1/3, 1, 3/2, 2}, -9/10, 9/10, 3/10};

(* The evaluators, one per function, on a parameter-and-z tuple. *)
ev["0F1"]  = Hypergeometric0F1[#1, #2] &;
ev["1F1"]  = Hypergeometric1F1[#1, #2, #3] &;
ev["U"]    = HypergeometricU[#1, #2, #3] &;
ev["2F1"]  = Hypergeometric2F1[#1, #2, #3, #4] &;
ev["3F2"]  = HypergeometricPFQ[{#1, #2, #3}, {#4, #5}, #6] &;
ev["0F1R"] = Hypergeometric0F1Regularized[#1, #2] &;
ev["1F1R"] = Hypergeometric1F1Regularized[#1, #2, #3] &;
ev["2F1R"] = Hypergeometric2F1Regularized[#1, #2, #3, #4] &;
headOf = {"0F1" -> "Hypergeometric0F1", "1F1" -> "Hypergeometric1F1",
          "U" -> "HypergeometricU", "2F1" -> "Hypergeometric2F1",
          "3F2" -> "HypergeometricPFQ", "0F1R" -> "Hypergeometric0F1Regularized",
          "1F1R" -> "Hypergeometric1F1Regularized",
          "2F1R" -> "Hypergeometric2F1Regularized"};
baseOf[f_String] := StringReplace[f, "R" -> ""];

chk[v_List] := Round[10^6 Total[Log[Abs[v]] + (Re[v] + Im[v])/Abs[v]]];
chkVec[v_] := Round[10^6 Total[Re[v] + Im[v]]/Length[v]];

$n = 10^5;

runFn[f_String] := Module[{h = f /. headOf, b = baseOf[f], e = ev[f],
                           pr, pc, p30r, p30c, p100r, zs, zc, prm, lo, hi, im, r},
  pr = N[pts[b]]; pc = N[ptsC[b]];
  p30r = N[pts[b], 30]; p30c = N[ptsC[b], 30]; p100r = N[pts[b], 100];
  If[!haveQ[h],
    Scan[Print["SKIP\t", f, ".", #, "\t", h] &,
         {"mreal", "mcplx", "mpfr30r", "mpfr30c", "mpfr100r", "exact", "vec.real", "vec.cplx"}];
    Return[Null]];
  bench[f <> ".mreal",    r = e @@@ pr];    check[f <> ".mreal", chk[r]];
  bench[f <> ".mcplx",    r = e @@@ pc];    check[f <> ".mcplx", chk[r]];
  bench[f <> ".mpfr30r",  r = e @@@ p30r];  check[f <> ".mpfr30r", chk[r]];
  bench[f <> ".mpfr30c",  r = e @@@ p30c];  check[f <> ".mpfr30c", chk[r]];
  bench[f <> ".mpfr100r", r = e @@@ p100r]; check[f <> ".mpfr100r", chk[r]];
  bench[f <> ".exact",    r = N[e @@@ pts[b], 30]]; check[f <> ".exact", chk[r]];
  {prm, lo, hi, im} = vec[b];
  zs = N[lo + (hi - lo) Range[0, $n - 1]/($n - 1)];
  zc = zs + N[im] I;
  (* e[Sequence @@ prm, zs], not e @@ Append[prm, zs]: Apply over a List that
     holds a packed array unpacks it in Mathilda (a substrate cost outside the
     hypergeometric functions, noted in the report), and the case is meant to
     time the functions on a packed buffer. Same call in every system. *)
  benchOnce[f <> ".vec.real", r = e[Sequence @@ prm, zs]]; check[f <> ".vec.real", chkVec[r]];
  benchOnce[f <> ".vec.cplx", r = e[Sequence @@ prm, zc]]; check[f <> ".vec.cplx", chkVec[r]];
];

Scan[runFn, {"0F1", "1F1", "U", "2F1", "3F2", "0F1R", "1F1R", "2F1R"}];

(* Issue #195: a degree-700 polynomial whose terms reach ~10^354 and cancel to
   ~10^102.  Machine, 30-digit and exact inputs. *)
chk1[v_] := Round[10^6 (Log[Abs[v]] + (Re[v] + Im[v])/Abs[v])];
bench["2F1.issue195.machine", r = Hypergeometric2F1[-700, 1.5, 2.5, 2.0 + I]];
check["2F1.issue195.machine", chk1[r]];
bench["2F1.issue195.mpfr30", r = Hypergeometric2F1[-700, N[3/2, 30], N[5/2, 30], N[2 + I, 30]]];
check["2F1.issue195.mpfr30", chk1[r]];
bench["2F1.issue195.exact", r = N[Hypergeometric2F1[-700, 3/2, 5/2, 2 + I], 30]];
check["2F1.issue195.exact", chk1[r]];

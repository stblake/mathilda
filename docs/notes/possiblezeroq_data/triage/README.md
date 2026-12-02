# Numerical triage of the disagreements (diagnostic only, never an acceptance path)

Paths in the scripts point at the author's scratch directory and the main checkout's
`benchmarks/267-simplify-residuals/cases.jsonl`; edit them to rerun.

## CZ: Simplify proved 0, PossibleZeroQ said False (20 cases)

`cz_disagreements.m` evaluates r = D[F, x] - f at 40 digits at
x = 37/100 + 19/10 I, -13/10 + 7/10 I, 21/10 - 26/10 I, 73/100, -173/100, 3/10 + 2 I
(then 4 I, 1/2 + 5 I, -2 + 7/2 I, 3 + I/10, -31/10 - 13/10 I, 9/2 + 9/2 I, -6/10 + 11/10 I
for the four that read zero there).

* 15 non-zero at complex points with |Im x| > pi/2 or > pi: antiderivatives through
  Sqrt[E^(k x)], which Simplify rewrites to E^(k x/2) (Simplify[Sqrt[E^(2 x)] - E^x] is 0;
  the difference is 1.12 - 2.45 I at x = 3/10 + 2 I). Keys: 07409d855e483d17,
  cc065485a4c11919, dbecb20eddc5f248, cf1f7abf3b1a3f14, 5f5654a7726eca38, 79d9a0d3d8a05143,
  ea181dbdecab457e, 267af56854e42dd2, 3f108690d0ca49de, 6de1d254ce69fd86, 1ddfdc75b7646a45,
  c357a27880a41f68, db633abf2c6e6559, eff5320a8819c716, b75f955a903b2681.
* 3 non-zero at real x = -1.73 as well (hypergeometric answers with Exp[I Pi] in the
  argument): 64438be8464ae3b2 (5.77), a8a4ec5d1affa6b5 (9.01), b21a6252d3a0df1b. Simplify
  still returns 0 on them at v0.6955.
* 2 zero at all 13 points, PossibleZeroQ[r] False but PossibleZeroQ[3 r], [7 r] True and
  the real-line test True: d1030d5e833d8570, 2f71a6ac5c066bdc (Trager answers, 80-digit
  coefficients, Root of degree 8). PossibleZeroQ false negatives.

## NZ: labelled nonzero, PossibleZeroQ True (1 case)

4aa0d9f6662d934a: on a 1/7 grid of [-6, 6] the residual is non-zero only on (-3, -2)
(purely imaginary, 1.27 I .. 4.56 I); zero at 2 +- 10^-9 I and on a 9/7 complex grid.
PossibleZeroQ[k r], k = 1..8: {True, True, True, True, False, True, False, False};
with Element[x, Reals]: {False, False, True, False, False, False, False, False}.

## UZ: labelled zero, False over C and over R (499 cases)

`mk_tri3.py UZFF` draws 40 of them (random.Random(7)); `uz_false_on_reals_40.txt` marks each
of 10 points (8 real, 2 complex) `.` zero, `X` non-zero. 33 are non-zero at one of the 8 real
points. The other 7 (`mk_tri4.py`, a 0.37 grid on [-6, 6] and a 9/7 complex grid) have
maximum |r| on the real grid of 1.36, 0.201, 2.32, 1.00, 4.54, 101, 3.83: all 40 are
non-zero on part of the real line. On two of the 7, one of eight streams of the real-line
test reads True.

## UZ: False over C, True over R (256 cases)

`uz_true_on_reals_20.txt`: 20 of them. All are zero at the 8 real points; 12 are non-zero
at one of the two complex points (3/10 + 2 I, -1 + 3 I); the other 8 read zero at all ten
points tried, and were not searched further (split radicals, Sqrt[E^(k x)], real-only
logarithms).

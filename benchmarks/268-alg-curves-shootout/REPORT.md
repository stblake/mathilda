# Benchmark 268: algebraic curves -- Mathilda against AXIOM, FriCAS and PARI/GP

180 cases (`corpus.py`); systems: Mathilda (`src/alg_curves`), FriCAS 1.3.6 (AlgebraicFunctionField), AXIOM (PAFF over PseudoAlgebraicClosureOfRationalNumber, AlgebraicFunctionField), PARI/GP 2.17.3 (referee and elliptic/genus-2 invariants).

## Checks

| check | ok | FAIL | n/a |
|---|---:|---:|---:|
| AbelMap vs PARI ellpointtoz | 21 | 0 | 0 |
| Riemann-Roch l(kP) vs AXIOM lBasis | 7 | 0 | 0 |
| WeierstrassForm j vs PARI | 24 | 1 | 0 |
| differentials: count = genus | 155 | 0 | 0 |
| ellj(RiemannMatrix) vs PARI j | 25 | 0 | 0 |
| genus-2 Igusa invariants (theta of Omega) vs PARI genus2igusa(HyperellipticForm) | 16 | 0 | 0 |
| genus: all systems + formula agree | 155 | 0 | 0 |
| hyperelliptic: HyperellipticForm answers | 29 | 0 | 0 |
| hyperelliptic: known answer | 49 | 0 | 36 |
| integral basis: same Q[x]-module as FriCAS (PARI) | 155 | 0 | 0 |
| intersect: AXIOM intersectionDivisor degree | 25 | 0 | 0 |
| intersect: Bezout | 25 | 0 | 0 |
| intersect: PARI resultant multiplicities | 24 | 0 | 1 |
| intersect: rational points vs AXIOM | 0 | 0 | 25 |
| j-invariant vs PARI ellfromeqn | 17 | 0 | 8 |
| local monodromy vs PARI root tracking | 122 | 0 | 5 |
| period lattice vs PARI E.omega | 12 | 0 | 0 |
| singularities: (d-1)(d-2)/2 - sum delta = consensus genus | 155 | 0 | 0 |
| singularities: geometric count vs AXIOM PAFF (degree-weighted) | 155 | 0 | 0 |

## Status per system (questions answered)

| system | OK | MSG | TIMEOUT | ERROR | FAIL | NA |
|---|---:|---:|---:|---:|---:|---:|
| Mathilda | 1560 | 4 | 0 | 0 | 0 | 0 |
| FriCAS | 465 | 0 | 0 | 0 | 0 | 0 |
| AXIOM | 832 | 0 | 0 | 0 | 0 | 0 |
| PARI | 563 | 0 | 5 | 0 | 0 | 1 |

## Failures

### WeierstrassForm j vs PARI

- `g1-q-5`: Mathilda MSG: WeierstrassForm[AlgebraicCurve[-2 + 6*x - 11*x^2 + 6*x^3 - x^4 + y^2, {x, y}], {u, v}]

## Fuzz (`fuzz.py`: one process per input, 20 s limit)

198 inputs: HANG 1, UNEVAL 117, VALUE 80 (CRASH 0 is the requirement; UNEVAL is an unevaluated call with a message).

- HANG: `RiemannRochBasis[y^2 - x^3 - x, {x, y}, <|{0, 1, 0} -> 10^6|>]` (20.58 s)

## Known limitations (not defects)

- `WeierstrassForm` needs a rational place. On `g1-q-5`, y² = x⁴ − 6x³ + 11x² − 6x + 2, the only rational places found are the two branches of the singular point at infinity (0:1:0), and divisors on single branches of multi-branch points are not supported yet (ALG_CURVES_PLAN.md §5). `JInvariant` does not need the place and agrees with PARI there.
- The fuzz input `RiemannRochBasis[..., <|P -> 10^6|>]` exceeds the 20 s limit: its answer has 10⁶ functions.
- Pari's own root tracking timed out on 5 Newton-polygon curves (n/a, not Mathilda).

## Mathilda timing per question (seconds)

| question | n | median | max | slowest case |
|---|---:|---:|---:|---|
| abel1 | 11 | 0.4342 | 0.825 | `g1-5077a1` |
| abel2 | 10 | 0.3095 | 0.484 | `g1-5077a1` |
| diff | 155 | 0.0005 | 0.388 | `hyper-n10-1` |
| gaps | 7 | 0.0208 | 0.152 | `gap-hyp5` |
| genus | 155 | 0.0047 | 0.178 | `wiman-6` |
| genusPl | 155 | 0.0003 | 0.088 | `wiman-6` |
| genusRH | 155 | 0.0003 | 0.089 | `wiman-6` |
| hform | 155 | 0.0003 | 1.009 | `super-m7-1` |
| hyp | 155 | 0.0000 | 1.084 | `super-m7-1` |
| ib | 155 | 0.0008 | 2.360 | `newton-17` |
| intersect | 25 | 0.0045 | 0.152 | `int-random-5` |
| j | 25 | 0.0005 | 0.005 | `g1-c-4` |
| mono | 130 | 0.0027 | 6.140 | `newton-19` |
| omega30 | 16 | 1.6688 | 3.254 | `hyperSing-3` |
| periods | 25 | 0.0054 | 0.014 | `g1-c-5` |
| periods30 | 25 | 0.7313 | 1.167 | `g1-c-4` |
| sing | 155 | 0.0004 | 0.078 | `wiman-6` |
| tau30 | 25 | 0.0000 | 0.000 | `g1-q-2` |
| weier | 25 | 0.0181 | 0.505 | `g1-bq-2` |

External systems, wall time per case process (includes start-up, ~0.1 s FriCAS, ~0.7 s AXIOM):

- FriCAS: median 0.24 s, max 1.7 s over 155 cases
- AXIOM: median 1.50 s, max 38.6 s over 180 cases


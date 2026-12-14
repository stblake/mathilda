# 275 — NIntegrate on piecewise and discontinuous integrands

79 integrals whose integrand jumps or kinks on a point, a line, a curve or a surface inside the region,
each with its exact value: `If`, `Boole`, `Piecewise`, `Which`, `UnitStep`, `HeavisideTheta`, `Sign`,
`Abs`, `Ramp`, `Max`, `Min`, `Clip` and `Floor`/`Round` of the variables, in 1 to 4 dimensions. Built for
issue #159 (`NIntegrate[If[z < x + y, 1, 0], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}]` was `0.8367` with
`NIntegrate::accgl` after 6 s; the value is 5/6).

```bash
PY=/usr/local/bin/python3.11
B=benchmarks/275-nintegrate-piecewise
$PY $B/gen_corpus.py                                   # cases.py -> corpus.jsonl (mpmath, 50 digits)
$PY $B/run.py --binary ./Mathilda --out results/new.jsonl            # ~1 min after the fix
$PY $B/run.py --binary ./Mathilda --cases F01,G06 --out results/probe.jsonl
$PY $B/run.py --report results/before_v0.7244.jsonl results/after.jsonl --md REPORT.md
```

Relative paths are taken from this folder. Run the binary from a copy if the tree is being rebuilt.

## Files

| file | |
|---|---|
| `cases.py` | the cases: id, group, the `NIntegrate[...]` text, the exact value as an mpmath expression, with the derivation of the less obvious ones in a comment |
| `gen_corpus.py` | writes `corpus.jsonl` (the exact value to 40 digits, the dimension, the WorkingPrecision) |
| `run.py` | runs each case in its own `./Mathilda -file` process (120 s timeout), scores it, and writes one JSON line per case; `--report` joins result files into a table |
| `reference.jsonl` | the reference kernel's answers to the same text, recorded once by hand (`EvaluationData` of each call under a 40 s `TimeConstrained`; best of 3 timed calls under 0.3 s). No script here starts the reference kernel |
| `results/before_v0.7244.jsonl`, `results/after.jsonl` | Mathilda before and after the fix |
| `REPORT.md` | the joined table |

## Groups

| group | n | what |
|---|---|---|
| A | 8 | 1-D: a jump of `If`/`Boole`/`UnitStep`/`Piecewise`/`Sign`, a kink of `Abs`/`Max`, `Floor[3 x]` |
| B | 20 | 2-D regions: the disk (in the square and the quarter), `x y < 1/2`, `x y > 1`, half-squares and triangles, an off-centre disk, an ellipse, an annulus, the diamond `Abs[x] + Abs[y] < 1`, nested `If`, `Which`, `&&` |
| C | 10 | 2-D kinks and lattice heads: `Abs[x - y]`, `Max`, `Min`, `Sign[x - y] x`, `Floor[x + y]`, `Floor[4 x y]`, `Clip`, `Ramp`, `Abs[x^2 + y^2 - 1]` |
| D | 10 | infinite ranges with indicators (`Exp[-x - y] Boole[x + y < 1]` on the quadrant, Gaussians cut by a disk or a half plane, the 3-D simplex under `Exp[-x - y - z]`), and smooth functions times indicators on boxes |
| E | 7 | non-polynomial conditions: `Sin[x] > y`, `y < Exp[-x]`, `Abs[Sin[x + y]]`, `Cos[x y] > 1/2`, `Log[1 + x] > y` |
| F | 14 | 3-D: the issue's input, the ball, the simplex, `Max`/`Min` of three, `Abs[x + y - 2 z]`, `x y z < 1/8`, ordered triples, `Floor[x + y + z]`, `Sign`, a cone, a three-branch `Piecewise` |
| G | 6 | 4-D: the simplex, the ball, `w < x + y + z`, `Max` of four, a product of `Abs`, `x y < z w` |
| H | 4 | dependent bounds with a jump or kink inside; `WorkingPrecision -> 30` |

## Scoring

`digits` is `-log10` of the relative error against the exact value (absolute when it is 0), capped at 16
(or at the WorkingPrecision). OK means at least 6 digits (WP/2 at WorkingPrecision), INACCURATE 2 up to
that, WRONG fewer than 2. `time_s` is the best of the timed calls after a warm-up call (batches of
repeated calls under 0.3 s), so start-up and the first call's compilation are not counted. The messages
are those of the warm-up call. Timings were taken on a shared, loaded machine: compare orders of
magnitude, not percentages.

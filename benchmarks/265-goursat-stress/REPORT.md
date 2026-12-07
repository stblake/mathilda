# 265-goursat-stress (2026-12-08)

1183 cases. Mathilda 0.7028; per-case timeout 30 s for Mathilda and sympy, 6 parallel processes; wall 37.1 min.
Machine load (1-min average, 16 CPUs): start 3.5, mean 6.7, max 8.2, end 6.5 -- other agents were building and testing on the same machine, so times are noisy upper bounds.

Every Mathilda and sympy answer is judged by PossibleZeroQ[D[F, x] - f] in Mathilda: zero is `verified`, nonzero is `wrong`, anything else is `unverified`. `cert`: certified non-elementary. goursat.py is read from tests/data/generalised_goursat/sympy_*.tsv (bench_sympy.py, 120 s limit, its own numerical verification; no answer text, so not PossibleZeroQ-judged).

Times: `median s` over decided runs (verified answer or certificate), `max s` over all runs (a timeout counts its full limit). `x goursat.py`: median per-case time ratio method / goursat.py over the cases both decided (in brackets: total-time ratio, and the number of such cases); below 1 means faster than goursat.py.

## All cases

| run | n | verified | wrong | unverified | cert | false cert | uneval | timeout | error | median s | max s | median leaves | x goursat.py |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Mathilda:GeneralisedGoursat | 1183 | 952 | 0 | 0 | 226 | 0 | 5 | 0 | 0 | 0.0384 | 24.2 | 124 | 0.0191 (0.024, 1124) |
| Mathilda:Trager | 1183 | 762 | 0 | 0 | 206 | 0 | 1 | 214 | 0 | 0.171 | 110 | 248 | 0.135 (0.418, 923) |
| goursat.py | 1183 | 913 | 1 | 0 | 211 | 0 | 5 | 35 | 18 | 2.35 | 120 | - | - |

goursat.py `verified` = its own numerical check passed (defect <= 1e-20).

## By family

Families pool the corpora they occur in (the stress families pool stress_2026, stress_7 and stress_11).

| family | expect | run | n | verified | wrong | unverified | cert | false cert | uneval | timeout | error | median s | max s | median leaves | x goursat.py |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| chebyshev | elem 56 nonelem 48 | Mathilda:GeneralisedGoursat | 104 | 56 | 0 | 0 | 48 | 0 | 0 | 0 | 0 | 0.00789 | 0.0497 | 30 | 0.037 (0.0214, 104) |
| chebyshev | elem 56 nonelem 48 | Mathilda:Trager | 104 | 56 | 0 | 0 | 48 | 0 | 0 | 0 | 0 | 0.00687 | 0.316 | 44 | 0.0558 (0.0681, 104) |
| chebyshev | elem 56 nonelem 48 | goursat.py | 104 | 56 | 0 | 0 | 48 | 0 | 0 | 0 | 0 | 0.204 | 4.15 | - | - |
| unit | elem 17 nonelem 4 unknown 2 | Mathilda:GeneralisedGoursat | 23 | 17 | 0 | 0 | 4 | 0 | 2 | 0 | 0 | 0.0122 | 0.0932 | 58 | 0.0262 (0.0228, 21) |
| unit | elem 17 nonelem 4 unknown 2 | Mathilda:Trager | 23 | 16 | 0 | 0 | 6 | 0 | 0 | 1 | 0 | 0.0405 | 31.4 | 47 | 0.137 (0.253, 20) |
| unit | elem 17 nonelem 4 unknown 2 | goursat.py | 23 | 17 | 0 | 0 | 4 | 0 | 2 | 0 | 0 | 0.57 | 7.58 | - | - |
| cubic-field | elem 1 | Mathilda:GeneralisedGoursat | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.634 | 0.634 | 224 | 1.04 (1.04, 1) |
| cubic-field | elem 1 | Mathilda:Trager | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.385 | 0.385 | 168 | 0.63 (0.63, 1) |
| cubic-field | elem 1 | goursat.py | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.61 | 0.61 | - | - |
| examples | unknown 29 | Mathilda:GeneralisedGoursat | 29 | 19 | 0 | 0 | 9 | 0 | 1 | 0 | 0 | 0.013 | 0.514 | 87 | 0.0234 (0.0353, 28) |
| examples | unknown 29 | Mathilda:Trager | 29 | 17 | 0 | 0 | 10 | 0 | 0 | 2 | 0 | 0.0175 | 31.4 | 188 | 0.108 (0.201, 26) |
| examples | unknown 29 | goursat.py | 29 | 19 | 0 | 0 | 9 | 0 | 1 | 0 | 0 | 0.578 | 4.99 | - | - |
| literature | elem 32 unknown 11 nonelem 8 | Mathilda:GeneralisedGoursat | 51 | 34 | 0 | 0 | 15 | 0 | 2 | 0 | 0 | 0.0141 | 0.308 | 100 | 0.0278 (0.0234, 49) |
| literature | elem 32 unknown 11 nonelem 8 | Mathilda:Trager | 51 | 34 | 0 | 0 | 17 | 0 | 0 | 0 | 0 | 0.0709 | 2.39 | 162 | 0.0888 (0.172, 49) |
| literature | elem 32 unknown 11 nonelem 8 | goursat.py | 51 | 34 | 0 | 0 | 15 | 0 | 2 | 0 | 0 | 0.464 | 11.4 | - | - |
| welz | elem 30 | Mathilda:GeneralisedGoursat | 30 | 30 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0168 | 0.0285 | 79 | 0.0176 (0.0192, 30) |
| welz | elem 30 | Mathilda:Trager | 30 | 5 | 0 | 0 | 0 | 0 | 1 | 24 | 0 | 21.8 | 30.3 | 1.04e+04 | 43.7 (40.9, 5) |
| welz | elem 30 | goursat.py | 30 | 30 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.02 | 1.44 | - | - |
| hermite-exact | elem 75 | Mathilda:GeneralisedGoursat | 75 | 75 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.00772 | 0.0142 | 23 | 0.0619 (0.0557, 60) |
| hermite-exact | elem 75 | Mathilda:Trager | 75 | 75 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0125 | 0.0302 | 26 | 0.103 (0.0884, 60) |
| hermite-exact | elem 75 | goursat.py | 75 | 60 | 0 | 0 | 0 | 0 | 0 | 0 | 15 | 0.135 | 0.388 | - | - |
| cbrt-symmetric | elem 75 | Mathilda:GeneralisedGoursat | 75 | 75 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0741 | 0.319 | 229 | 0.0086 (0.00574, 72) |
| cbrt-symmetric | elem 75 | Mathilda:Trager | 75 | 21 | 0 | 0 | 0 | 0 | 0 | 54 | 0 | 3.56 | 75.6 | 6.12e+03 | 0.762 (0.9, 21) |
| cbrt-symmetric | elem 75 | goursat.py | 75 | 72 | 1 | 0 | 0 | 0 | 0 | 2 | 0 | 9.45 | 120 | - | - |
| cbrt-mixed | elem 75 | Mathilda:GeneralisedGoursat | 75 | 75 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.104 | 0.355 | 259 | 0.00775 (0.00636, 72) |
| cbrt-mixed | elem 75 | Mathilda:Trager | 75 | 18 | 0 | 0 | 0 | 0 | 0 | 57 | 0 | 3.54 | 110 | 1.02e+04 | 1.16 (0.849, 18) |
| cbrt-mixed | elem 75 | goursat.py | 75 | 72 | 0 | 0 | 0 | 0 | 0 | 3 | 0 | 14.9 | 120 | - | - |
| cbrt-nonelementary | nonelem 75 | Mathilda:GeneralisedGoursat | 75 | 0 | 0 | 0 | 75 | 0 | 0 | 0 | 0 | 0.122 | 0.408 | - | 0.00729 (0.00574, 72) |
| cbrt-nonelementary | nonelem 75 | Mathilda:Trager | 75 | 0 | 0 | 0 | 52 | 0 | 0 | 23 | 0 | 0.0229 | 54.5 | - | 0.00114 (0.0255, 52) |
| cbrt-nonelementary | nonelem 75 | goursat.py | 75 | 0 | 0 | 0 | 72 | 0 | 0 | 3 | 0 | 17.9 | 120 | - | - |
| sqrt-klein | elem 75 | Mathilda:GeneralisedGoursat | 75 | 75 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.096 | 8.12 | 282 | 0.0207 (0.0388, 65) |
| sqrt-klein | elem 75 | Mathilda:Trager | 75 | 73 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0.403 | 30.3 | 273 | 0.0691 (0.0807, 65) |
| sqrt-klein | elem 75 | goursat.py | 75 | 65 | 0 | 0 | 0 | 0 | 0 | 8 | 2 | 5.33 | 120 | - | - |
| sqrt-mixed | elem 75 | Mathilda:GeneralisedGoursat | 75 | 75 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0694 | 9.65 | 231 | 0.0247 (0.0544, 67) |
| sqrt-mixed | elem 75 | Mathilda:Trager | 75 | 72 | 0 | 0 | 0 | 0 | 0 | 3 | 0 | 0.385 | 30.3 | 221 | 0.074 (0.115, 66) |
| sqrt-mixed | elem 75 | goursat.py | 75 | 67 | 0 | 0 | 0 | 0 | 0 | 8 | 0 | 2.08 | 120 | - | - |
| sqrt-nonelementary | nonelem 75 | Mathilda:GeneralisedGoursat | 75 | 0 | 0 | 0 | 75 | 0 | 0 | 0 | 0 | 0.0593 | 24.2 | - | 0.0199 (0.0483, 63) |
| sqrt-nonelementary | nonelem 75 | Mathilda:Trager | 75 | 0 | 0 | 0 | 73 | 0 | 0 | 2 | 0 | 0.348 | 30.2 | - | 0.0716 (0.156, 62) |
| sqrt-nonelementary | nonelem 75 | goursat.py | 75 | 0 | 0 | 0 | 63 | 0 | 0 | 11 | 1 | 3.75 | 120 | - | - |
| sqrt-order3 | elem 75 | Mathilda:GeneralisedGoursat | 75 | 75 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0202 | 4.79 | 56 | 0.021 (0.0595, 75) |
| sqrt-order3 | elem 75 | Mathilda:Trager | 75 | 75 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.12 | 18.4 | 140 | 0.144 (0.209, 75) |
| sqrt-order3 | elem 75 | goursat.py | 75 | 75 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.07 | 47.8 | - | - |
| cbrt-second-level | elem 75 | Mathilda:GeneralisedGoursat | 75 | 75 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.958 | 5.06 | 537 | 0.0247 (0.0336, 75) |
| cbrt-second-level | elem 75 | Mathilda:Trager | 75 | 75 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 18.2 | 29.8 | 7.36e+03 | 0.482 (0.469, 75) |
| cbrt-second-level | elem 75 | goursat.py | 75 | 75 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 41.6 | 50.9 | - | - |
| pseudoelliptic-sqrt | elem 152 | Mathilda:GeneralisedGoursat | 152 | 152 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0183 | 0.121 | 60.5 | 0.0193 (0.0179, 152) |
| pseudoelliptic-sqrt | elem 152 | Mathilda:Trager | 152 | 152 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.161 | 2.61 | 91 | 0.141 (0.173, 152) |
| pseudoelliptic-sqrt | elem 152 | goursat.py | 152 | 152 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.961 | 7.46 | - | - |
| pseudoelliptic-cbrt | elem 118 | Mathilda:GeneralisedGoursat | 118 | 118 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0603 | 1.05 | 150 | 0.0133 (0.0173, 118) |
| pseudoelliptic-cbrt | elem 118 | Mathilda:Trager | 118 | 72 | 0 | 0 | 0 | 0 | 0 | 46 | 0 | 16.8 | 30.1 | 2.07e+04 | 4.28 (3.56, 72) |
| pseudoelliptic-cbrt | elem 118 | goursat.py | 118 | 118 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 4.42 | 17.7 | - | - |

## By corpus (GeneralisedGoursat vs goursat.py)

| corpus | n | GG verified | GG cert | GG timeout | goursat.py elementary | goursat.py non-elementary | goursat.py timeout | GG median s | goursat.py median s | x goursat.py |
|---|---|---|---|---|---|---|---|---|---|---|
| unit | 128 | 74 | 52 | 0 | 74 | 52 | 0 | 0.00823 | 0.241 | 0.0359 (0.0291, 126) |
| examples | 29 | 19 | 9 | 0 | 19 | 9 | 0 | 0.013 | 0.578 | 0.0234 (0.0353, 28) |
| literature | 51 | 34 | 15 | 0 | 34 | 15 | 0 | 0.0141 | 0.464 | 0.0278 (0.0234, 49) |
| welz | 30 | 30 | 0 | 0 | 30 | 0 | 0 | 0.0168 | 1.02 | 0.0176 (0.0192, 30) |
| stress_2026 | 225 | 175 | 50 | 0 | 163 | 44 | 12 | 0.0674 | 5.33 | 0.0194 (0.0318, 207) |
| stress_7 | 225 | 175 | 50 | 0 | 159 | 46 | 14 | 0.085 | 7.51 | 0.0213 (0.0267, 205) |
| stress_11 | 225 | 175 | 50 | 0 | 164 | 45 | 9 | 0.0712 | 7.4 | 0.0146 (0.0175, 209) |
| pseudoelliptic_sqrt | 152 | 152 | 0 | 0 | 152 | 0 | 0 | 0.0183 | 0.961 | 0.0193 (0.0179, 152) |
| pseudoelliptic_cbrt | 118 | 118 | 0 | 0 | 118 | 0 | 0 | 0.0603 | 4.42 | 0.0133 (0.0173, 118) |

## Wrong answers from Mathilda (0)

An answer PossibleZeroQ[D[F, x] - f] rejects (or a garbage answer carrying $Failed or a package-private symbol). Each is a wrong answer.


## False certificates (0)

A non-elementary certificate on a case the corpus constructs as elementary.


## Unverified Mathilda answers (0)

PossibleZeroQ did not decide (timed out, or D[F, x] - f does not evaluate numerically).


## Verdicts against the corpus labels (0)

A certificate on an `elem` case, or a verified elementary answer on a `nonelem` case (a special-function answer to a `nonelem` case is consistent and not listed). For goursat.py `verified` is its own numerical check.


How each run ends on the `nonelem` cases (a certificate or a special-function answer is a decision; uneval/timeout is not):

| run | CERT | SPECIAL | ELEM | UNEVAL | TIMEOUT | UNVERIFIED | WRONG | ERROR |
|---|---|---|---|---|---|---|---|---|
| Mathilda:GeneralisedGoursat | 210 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Mathilda:Trager | 185 | 0 | 0 | 0 | 25 | 0 | 0 | 0 |
| goursat.py | 195 | 0 | 0 | 0 | 14 | 0 | 0 | 1 |

GeneralisedGoursat and goursat.py reach opposite verdicts on 0 cases.


## Worst offenders

### Mathilda:GeneralisedGoursat: slowest decided

| case | label | s | class | goursat.py s |
|---|---|---|---|---|
| `G-s7-sqrt-nonelementary-005` | sqrt-nonelementary #5 | 24.15 | CERT | 120.00 (TIMEOUT) |
| `G-s11-sqrt-mixed-020` | sqrt-mixed #20 | 9.65 | ELEM | 25.85 (ELEM) |
| `G-s2026-sqrt-klein-005` | sqrt-klein #5 | 8.12 | ELEM | 120.00 (TIMEOUT) |
| `G-s7-sqrt-mixed-006` | sqrt-mixed #6 | 7.50 | ELEM | 120.00 (TIMEOUT) |
| `G-s2026-sqrt-nonelementary-007` | sqrt-nonelementary #7 | 7.49 | CERT | 120.00 (TIMEOUT) |
| `G-s2026-sqrt-klein-017` | sqrt-klein #17 | 7.44 | ELEM | 120.00 (TIMEOUT) |
| `G-s2026-sqrt-nonelementary-019` | sqrt-nonelementary #19 | 7.17 | CERT | 120.00 (TIMEOUT) |
| `G-s7-sqrt-mixed-016` | sqrt-mixed #16 | 7.01 | ELEM | 120.00 (TIMEOUT) |
| `G-s7-sqrt-mixed-009` | sqrt-mixed #9 | 6.94 | ELEM | 120.00 (TIMEOUT) |
| `G-s11-sqrt-mixed-010` | sqrt-mixed #10 | 6.43 | ELEM | 120.00 (TIMEOUT) |

Mathilda:GeneralisedGoursat: 0 cases goursat.py decides and this run does not ().


### Mathilda:Trager: slowest decided

| case | label | s | class | goursat.py s |
|---|---|---|---|---|
| `G-s2026-cbrt-second-level-016` | cbrt-second-level #16 | 29.81 | ELEM | 41.81 (ELEM) |
| `G-pcbrt-pseudoelliptic-cbrt-082` | pseudoelliptic-cbrt #82: ((2*x - 1 + Sqrt[3]*I)/(2*x + 1 - S | 29.31 | ELEM | 4.30 (ELEM) |
| `G-pcbrt-pseudoelliptic-cbrt-093` | pseudoelliptic-cbrt #93: ((x^2 + 2 - 2*Sqrt[3]*I)/(x^2 - 2 + | 29.29 | ELEM | 5.35 (ELEM) |
| `G-pcbrt-pseudoelliptic-cbrt-092` | pseudoelliptic-cbrt #92: ((x^2 + 2 + 2*Sqrt[3]*I)/(x^2 - 2 - | 29.23 | ELEM | 5.34 (ELEM) |
| `G-s2026-cbrt-second-level-004` | cbrt-second-level #4 | 28.76 | ELEM | 42.61 (ELEM) |
| `G-s2026-cbrt-mixed-015` | cbrt-mixed #15 | 28.55 | ELEM | 3.83 (ELEM) |
| `G-s11-cbrt-second-level-011` | cbrt-second-level #11 | 28.49 | ELEM | 48.75 (ELEM) |
| `G-pcbrt-pseudoelliptic-cbrt-029` | pseudoelliptic-cbrt #29: (3/(3*x + Sqrt[3]*I))/(x^3 - x)^(1/ | 28.29 | ELEM | 5.73 (ELEM) |
| `G-pcbrt-pseudoelliptic-cbrt-028` | pseudoelliptic-cbrt #28: (3/(3*x - Sqrt[3]*I))/(x^3 - x)^(1/ | 28.07 | ELEM | 5.65 (ELEM) |
| `G-pcbrt-pseudoelliptic-cbrt-006` | pseudoelliptic-cbrt #6: (x/(x + I))/(x^3 - 3*x)^(1/3) | 28.05 | ELEM | 3.88 (ELEM) |

Mathilda:Trager: 201 cases goursat.py decides and this run does not (TIMEOUT 200, UNEVAL 1).

Mathilda:Trager: slower than goursat.py on 82 decided cases (over 1 s); the worst:

- `G-welz-welz-015`: 19.50 s vs 0.38 s (50.8x)
- `G-welz-welz-001`: 23.65 s vs 0.53 s (44.5x)
- `G-welz-welz-019`: 21.77 s vs 0.50 s (43.7x)
- `G-welz-welz-021`: 22.31 s vs 0.59 s (37.5x)
- `G-welz-welz-014`: 14.57 s vs 0.48 s (30.4x)
- `G-pcbrt-pseudoelliptic-cbrt-021`: 27.57 s vs 3.69 s (7.5x)
- `G-s2026-cbrt-mixed-015`: 28.55 s vs 3.83 s (7.5x)
- `G-pcbrt-pseudoelliptic-cbrt-020`: 27.21 s vs 3.70 s (7.4x)
- `G-pcbrt-pseudoelliptic-cbrt-025`: 27.53 s vs 3.79 s (7.3x)
- `G-pcbrt-pseudoelliptic-cbrt-024`: 27.11 s vs 3.74 s (7.3x)

GeneralisedGoursat decides 54 cases goursat.py does not (TIMEOUT 35, ERROR 18, WRONG 1).


# 265-goursat-stress (2026-12-29)

1183 cases. Mathilda 0.7532; per-case timeout 30 s for Mathilda and sympy, 6 parallel processes; wall 31.8 min.
Machine load (1-min average, 16 CPUs): start 2.5, mean 6.6, max 8.8, end 5.2 -- other agents were building and testing on the same machine, so times are noisy upper bounds.

Every Mathilda and sympy answer is judged by PossibleZeroQ[D[F, x] - f] in Mathilda: zero is `verified`, nonzero is `wrong`, anything else is `unverified`. `cert`: certified non-elementary. goursat.py is read from tests/data/generalised_goursat/sympy_*.tsv (bench_sympy.py, 120 s limit, its own numerical verification; no answer text, so not PossibleZeroQ-judged).

Times: `median s` over decided runs (verified answer or certificate), `max s` over all runs (a timeout counts its full limit). `x goursat.py`: median per-case time ratio method / goursat.py over the cases both decided (in brackets: total-time ratio, and the number of such cases); below 1 means faster than goursat.py.

## All cases

| run | n | verified | wrong | unverified | cert | false cert | uneval | timeout | error | median s | max s | median leaves | x goursat.py |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Mathilda:GeneralisedGoursat | 1183 | 952 | 0 | 0 | 226 | 0 | 5 | 0 | 0 | 0.204 | 23.6 | 111 | 0.0778 (0.13, 1124) |
| Mathilda:Trager | 1183 | 832 | 0 | 0 | 219 | 0 | 0 | 132 | 0 | 0.486 | 370 | 74 | 0.276 (0.419, 1000) |
| goursat.py | 1183 | 913 | 1 | 0 | 211 | 0 | 5 | 35 | 18 | 2.35 | 120 | - | - |

goursat.py `verified` = its own numerical check passed (defect <= 1e-20).

## By family

Families pool the corpora they occur in (the stress families pool stress_2026, stress_7 and stress_11).

| family | expect | run | n | verified | wrong | unverified | cert | false cert | uneval | timeout | error | median s | max s | median leaves | x goursat.py |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| chebyshev | elem 56 nonelem 48 | Mathilda:GeneralisedGoursat | 104 | 56 | 0 | 0 | 48 | 0 | 0 | 0 | 0 | 0.00962 | 1.52 | 30 | 0.0794 (0.221, 104) |
| chebyshev | elem 56 nonelem 48 | Mathilda:Trager | 104 | 56 | 0 | 0 | 48 | 0 | 0 | 0 | 0 | 0.0204 | 2.5 | 28 | 0.288 (0.57, 104) |
| chebyshev | elem 56 nonelem 48 | goursat.py | 104 | 56 | 0 | 0 | 48 | 0 | 0 | 0 | 0 | 0.204 | 4.15 | - | - |
| unit | elem 17 nonelem 4 unknown 2 | Mathilda:GeneralisedGoursat | 23 | 17 | 0 | 0 | 4 | 0 | 2 | 0 | 0 | 0.032 | 2.59 | 32 | 0.0797 (0.225, 21) |
| unit | elem 17 nonelem 4 unknown 2 | Mathilda:Trager | 23 | 17 | 0 | 0 | 6 | 0 | 0 | 0 | 0 | 0.0698 | 27.6 | 25 | 0.381 (1.49, 21) |
| unit | elem 17 nonelem 4 unknown 2 | goursat.py | 23 | 17 | 0 | 0 | 4 | 0 | 2 | 0 | 0 | 0.57 | 7.58 | - | - |
| cubic-field | elem 1 | Mathilda:GeneralisedGoursat | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.524 | 0.524 | 224 | 0.858 (0.858, 1) |
| cubic-field | elem 1 | Mathilda:Trager | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.85 | 0.85 | 74 | 1.39 (1.39, 1) |
| cubic-field | elem 1 | goursat.py | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.61 | 0.61 | - | - |
| examples | unknown 29 | Mathilda:GeneralisedGoursat | 29 | 19 | 0 | 0 | 9 | 0 | 1 | 0 | 0 | 0.114 | 6.86 | 75 | 0.152 (0.795, 28) |
| examples | unknown 29 | Mathilda:Trager | 29 | 19 | 0 | 0 | 10 | 0 | 0 | 0 | 0 | 0.103 | 27.7 | 108 | 0.37 (1.38, 28) |
| examples | unknown 29 | goursat.py | 29 | 19 | 0 | 0 | 9 | 0 | 1 | 0 | 0 | 0.578 | 4.99 | - | - |
| literature | elem 32 unknown 11 nonelem 8 | Mathilda:GeneralisedGoursat | 51 | 34 | 0 | 0 | 15 | 0 | 2 | 0 | 0 | 0.102 | 6.39 | 64.5 | 0.135 (0.433, 49) |
| literature | elem 32 unknown 11 nonelem 8 | Mathilda:Trager | 51 | 34 | 0 | 0 | 17 | 0 | 0 | 0 | 0 | 0.114 | 4.09 | 78.5 | 0.255 (0.478, 49) |
| literature | elem 32 unknown 11 nonelem 8 | goursat.py | 51 | 34 | 0 | 0 | 15 | 0 | 2 | 0 | 0 | 0.464 | 11.4 | - | - |
| welz | elem 30 | Mathilda:GeneralisedGoursat | 30 | 30 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2.54 | 7.16 | 155 | 2.08 (2.97, 30) |
| welz | elem 30 | Mathilda:Trager | 30 | 29 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 5.31 | 30.1 | 768 | 4.67 (7.34, 29) |
| welz | elem 30 | goursat.py | 30 | 30 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.02 | 1.44 | - | - |
| hermite-exact | elem 75 | Mathilda:GeneralisedGoursat | 75 | 75 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.00902 | 0.017 | 23 | 0.0741 (0.0651, 60) |
| hermite-exact | elem 75 | Mathilda:Trager | 75 | 75 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0289 | 0.0629 | 23 | 0.23 (0.203, 60) |
| hermite-exact | elem 75 | goursat.py | 75 | 60 | 0 | 0 | 0 | 0 | 0 | 0 | 15 | 0.135 | 0.388 | - | - |
| cbrt-symmetric | elem 75 | Mathilda:GeneralisedGoursat | 75 | 75 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2.66 | 10.2 | 304 | 0.249 (0.189, 72) |
| cbrt-symmetric | elem 75 | Mathilda:Trager | 75 | 45 | 0 | 0 | 0 | 0 | 0 | 30 | 0 | 11.9 | 370 | 957 | 1.55 (1.53, 44) |
| cbrt-symmetric | elem 75 | goursat.py | 75 | 72 | 1 | 0 | 0 | 0 | 0 | 2 | 0 | 9.45 | 120 | - | - |
| cbrt-mixed | elem 75 | Mathilda:GeneralisedGoursat | 75 | 75 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2.71 | 10.2 | 330 | 0.179 (0.162, 72) |
| cbrt-mixed | elem 75 | Mathilda:Trager | 75 | 37 | 0 | 0 | 0 | 0 | 0 | 38 | 0 | 11.8 | 30.1 | 576 | 1.26 (0.958, 37) |
| cbrt-mixed | elem 75 | goursat.py | 75 | 72 | 0 | 0 | 0 | 0 | 0 | 3 | 0 | 14.9 | 120 | - | - |
| cbrt-nonelementary | nonelem 75 | Mathilda:GeneralisedGoursat | 75 | 0 | 0 | 0 | 75 | 0 | 0 | 0 | 0 | 2.74 | 10.5 | - | 0.169 (0.151, 72) |
| cbrt-nonelementary | nonelem 75 | Mathilda:Trager | 75 | 0 | 0 | 0 | 63 | 0 | 0 | 12 | 0 | 0.113 | 30.1 | - | 0.0111 (0.0321, 63) |
| cbrt-nonelementary | nonelem 75 | goursat.py | 75 | 0 | 0 | 0 | 72 | 0 | 0 | 3 | 0 | 17.9 | 120 | - | - |
| sqrt-klein | elem 75 | Mathilda:GeneralisedGoursat | 75 | 75 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.681 | 17.9 | 179 | 0.0892 (0.134, 65) |
| sqrt-klein | elem 75 | Mathilda:Trager | 75 | 75 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.58 | 8.1 | 90 | 0.19 (0.131, 65) |
| sqrt-klein | elem 75 | goursat.py | 75 | 65 | 0 | 0 | 0 | 0 | 0 | 8 | 2 | 5.33 | 120 | - | - |
| sqrt-mixed | elem 75 | Mathilda:GeneralisedGoursat | 75 | 75 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.325 | 18.2 | 121 | 0.0663 (0.132, 67) |
| sqrt-mixed | elem 75 | Mathilda:Trager | 75 | 75 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.12 | 9.5 | 103 | 0.2 (0.145, 67) |
| sqrt-mixed | elem 75 | goursat.py | 75 | 67 | 0 | 0 | 0 | 0 | 0 | 8 | 0 | 2.08 | 120 | - | - |
| sqrt-nonelementary | nonelem 75 | Mathilda:GeneralisedGoursat | 75 | 0 | 0 | 0 | 75 | 0 | 0 | 0 | 0 | 0.39 | 23.6 | - | 0.0944 (0.169, 63) |
| sqrt-nonelementary | nonelem 75 | Mathilda:Trager | 75 | 0 | 0 | 0 | 75 | 0 | 0 | 0 | 0 | 0.539 | 2.9 | - | 0.0917 (0.073, 63) |
| sqrt-nonelementary | nonelem 75 | goursat.py | 75 | 0 | 0 | 0 | 63 | 0 | 0 | 11 | 1 | 3.75 | 120 | - | - |
| sqrt-order3 | elem 75 | Mathilda:GeneralisedGoursat | 75 | 75 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0713 | 9.69 | 60 | 0.0771 (0.169, 75) |
| sqrt-order3 | elem 75 | Mathilda:Trager | 75 | 75 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.29 | 4.08 | 72 | 0.184 (0.138, 75) |
| sqrt-order3 | elem 75 | goursat.py | 75 | 75 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.07 | 47.8 | - | - |
| cbrt-second-level | elem 75 | Mathilda:GeneralisedGoursat | 75 | 75 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.977 | 13.4 | 537 | 0.0255 (0.045, 75) |
| cbrt-second-level | elem 75 | Mathilda:Trager | 75 | 24 | 0 | 0 | 0 | 0 | 0 | 51 | 0 | 26.7 | 30 | 3.24e+03 | 0.622 (0.636, 24) |
| cbrt-second-level | elem 75 | goursat.py | 75 | 75 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 41.6 | 50.9 | - | - |
| pseudoelliptic-sqrt | elem 152 | Mathilda:GeneralisedGoursat | 152 | 152 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0524 | 4.21 | 51 | 0.0642 (0.116, 152) |
| pseudoelliptic-sqrt | elem 152 | Mathilda:Trager | 152 | 152 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.276 | 4.38 | 42 | 0.282 (0.308, 152) |
| pseudoelliptic-sqrt | elem 152 | goursat.py | 152 | 152 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.961 | 7.46 | - | - |
| pseudoelliptic-cbrt | elem 118 | Mathilda:GeneralisedGoursat | 118 | 118 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0708 | 5.95 | 150 | 0.0141 (0.0459, 118) |
| pseudoelliptic-cbrt | elem 118 | Mathilda:Trager | 118 | 118 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3.25 | 10.8 | 118 | 0.505 (0.59, 118) |
| pseudoelliptic-cbrt | elem 118 | goursat.py | 118 | 118 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 4.42 | 17.7 | - | - |

## By corpus (GeneralisedGoursat vs goursat.py)

| corpus | n | GG verified | GG cert | GG timeout | goursat.py elementary | goursat.py non-elementary | goursat.py timeout | GG median s | goursat.py median s | x goursat.py |
|---|---|---|---|---|---|---|---|---|---|---|
| unit | 128 | 74 | 52 | 0 | 74 | 52 | 0 | 0.0125 | 0.241 | 0.0801 (0.227, 126) |
| examples | 29 | 19 | 9 | 0 | 19 | 9 | 0 | 0.114 | 0.578 | 0.152 (0.795, 28) |
| literature | 51 | 34 | 15 | 0 | 34 | 15 | 0 | 0.102 | 0.464 | 0.135 (0.433, 49) |
| welz | 30 | 30 | 0 | 0 | 30 | 0 | 0 | 2.54 | 1.02 | 2.08 (2.97, 30) |
| stress_2026 | 225 | 175 | 50 | 0 | 163 | 44 | 12 | 1 | 5.33 | 0.11 (0.144, 207) |
| stress_7 | 225 | 175 | 50 | 0 | 159 | 46 | 14 | 0.967 | 7.51 | 0.103 (0.136, 205) |
| stress_11 | 225 | 175 | 50 | 0 | 164 | 45 | 9 | 0.96 | 7.4 | 0.0667 (0.096, 209) |
| pseudoelliptic_sqrt | 152 | 152 | 0 | 0 | 152 | 0 | 0 | 0.0524 | 0.961 | 0.0642 (0.116, 152) |
| pseudoelliptic_cbrt | 118 | 118 | 0 | 0 | 118 | 0 | 0 | 0.0708 | 4.42 | 0.0141 (0.0459, 118) |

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
| Mathilda:Trager | 198 | 0 | 0 | 0 | 12 | 0 | 0 | 0 |
| goursat.py | 195 | 0 | 0 | 0 | 14 | 0 | 0 | 1 |

GeneralisedGoursat and goursat.py reach opposite verdicts on 0 cases.


## Worst offenders

### Mathilda:GeneralisedGoursat: slowest decided

| case | label | s | class | goursat.py s |
|---|---|---|---|---|
| `G-s7-sqrt-nonelementary-005` | sqrt-nonelementary #5 | 23.64 | CERT | 120.00 (TIMEOUT) |
| `G-s7-sqrt-mixed-006` | sqrt-mixed #6 | 18.19 | ELEM | 120.00 (TIMEOUT) |
| `G-s7-sqrt-klein-012` | sqrt-klein #12 | 17.87 | ELEM | 120.00 (TIMEOUT) |
| `G-s7-sqrt-mixed-016` | sqrt-mixed #16 | 17.16 | ELEM | 120.00 (TIMEOUT) |
| `G-s7-sqrt-mixed-009` | sqrt-mixed #9 | 17.09 | ELEM | 120.00 (TIMEOUT) |
| `G-s7-sqrt-klein-000` | sqrt-klein #0 | 15.33 | ELEM | 8.05 (ERROR) |
| `G-s11-sqrt-mixed-020` | sqrt-mixed #20 | 14.59 | ELEM | 25.85 (ELEM) |
| `G-s2026-sqrt-nonelementary-007` | sqrt-nonelementary #7 | 14.08 | CERT | 120.00 (TIMEOUT) |
| `G-s11-sqrt-nonelementary-022` | sqrt-nonelementary #22 | 13.81 | CERT | 120.00 (TIMEOUT) |
| `G-s7-cbrt-second-level-019` | cbrt-second-level #19 | 13.41 | ELEM | 33.76 (ELEM) |

Mathilda:GeneralisedGoursat: 0 cases goursat.py decides and this run does not ().


Mathilda:GeneralisedGoursat: slower than goursat.py on 51 decided cases (over 1 s); the worst:

- `G-welz-welz-020`: 7.16 s vs 0.85 s (8.4x)
- `G-welz-welz-008`: 3.77 s vs 0.49 s (7.6x)
- `G-welz-welz-025`: 6.55 s vs 0.92 s (7.1x)
- `G-welz-welz-024`: 6.90 s vs 1.12 s (6.2x)
- `G-welz-welz-010`: 6.50 s vs 1.06 s (6.1x)
- `G-welz-welz-027`: 5.88 s vs 1.12 s (5.2x)
- `G-welz-welz-005`: 6.30 s vs 1.21 s (5.2x)
- `G-welz-welz-029`: 3.77 s vs 1.03 s (3.7x)
- `G-lit-literature-049`: 6.20 s vs 2.30 s (2.7x)
- `G-welz-welz-013`: 3.85 s vs 1.44 s (2.7x)

### Mathilda:Trager: slowest decided

| case | label | s | class | goursat.py s |
|---|---|---|---|---|
| `G-s11-cbrt-second-level-020` | cbrt-second-level #20 | 29.98 | ELEM | 49.86 (ELEM) |
| `G-s7-cbrt-second-level-022` | cbrt-second-level #22 | 29.79 | ELEM | 29.12 (ELEM) |
| `G-s7-cbrt-second-level-003` | cbrt-second-level #3 | 29.67 | ELEM | 35.89 (ELEM) |
| `G-s11-cbrt-second-level-008` | cbrt-second-level #8 | 29.63 | ELEM | 48.33 (ELEM) |
| `G-s11-cbrt-second-level-002` | cbrt-second-level #2 | 29.59 | ELEM | 49.19 (ELEM) |
| `G-s7-cbrt-second-level-006` | cbrt-second-level #6 | 29.42 | ELEM | 36.52 (ELEM) |
| `G-s7-cbrt-second-level-015` | cbrt-second-level #15 | 29.15 | ELEM | 36.07 (ELEM) |
| `G-s11-cbrt-second-level-012` | cbrt-second-level #12 | 29.04 | ELEM | 50.30 (ELEM) |
| `G-s2026-cbrt-second-level-011` | cbrt-second-level #11 | 28.82 | ELEM | 41.64 (ELEM) |
| `G-s11-cbrt-mixed-013` | cbrt-mixed #13 | 28.82 | ELEM | 42.35 (ELEM) |

Mathilda:Trager: 124 cases goursat.py decides and this run does not (TIMEOUT 124).

Mathilda:Trager: slower than goursat.py on 150 decided cases (over 1 s); the worst:

- `G-welz-welz-008`: 16.47 s vs 0.49 s (33.3x)
- `G-welz-welz-023`: 15.25 s vs 1.02 s (14.9x)
- `G-welz-welz-024`: 15.07 s vs 1.12 s (13.4x)
- `G-welz-welz-012`: 13.33 s vs 1.02 s (13.1x)
- `G-welz-welz-010`: 13.60 s vs 1.06 s (12.8x)
- `G-welz-welz-005`: 13.23 s vs 1.21 s (10.9x)
- `G-welz-welz-013`: 15.59 s vs 1.44 s (10.8x)
- `G-s7-cbrt-mixed-014`: 20.38 s vs 1.98 s (10.3x)
- `G-welz-welz-029`: 9.88 s vs 1.03 s (9.6x)
- `G-welz-welz-000`: 11.48 s vs 1.20 s (9.6x)

GeneralisedGoursat decides 54 cases goursat.py does not (TIMEOUT 35, ERROR 18, WRONG 1).


# Trager vs FriCAS stress report (general curves)

Generated 2026-12-09 07:43 by `tools/trager_fricas_stress.py --general` over `tests/data/trager_general_corpus.m` (282 cases, timeout 60 s per case and system, 6 jobs, 1477 s wall).

Classes: see the docstring of the tool.  WRONG and DISAGREE are hard failures; FRICAS-ONLY ratchets against `BASELINE`.

## Summary

| class | Trager |
|---|---:|
| AGREE-ELEM | 137 |
| AGREE-NONELEM | 19 |
| MATHILDA-ONLY | 81 |
| FRICAS-ONLY | 1 |
| DISAGREE | 0 |
| WRONG | 0 |
| NONELEM-UNCONFIRMED | 28 |
| NEITHER | 0 |
| TIMEOUT | 16 |
| ERROR | 0 |

FriCAS outcomes: ELEM 138, ERROR 11, NONELEM 20, TIMEOUT 113 (BAD = FriCAS antiderivative failed its own derivative check).

## Per family

| family | n | Trager |
|---|---:|---|
| compositum-classic | 5 | AGREE-ELEM 3, NONELEM-UNCONFIRMED 2 |
| compositum-deriv | 10 | AGREE-ELEM 10 |
| compositum-log | 8 | AGREE-ELEM 1, MATHILDA-ONLY 7 |
| compositum-random | 14 | AGREE-ELEM 3, AGREE-NONELEM 1, NONELEM-UNCONFIRMED 9, TIMEOUT 1 |
| curve-g0 | 24 | AGREE-ELEM 22, MATHILDA-ONLY 2 |
| curve-g1 | 18 | AGREE-ELEM 10, AGREE-NONELEM 4, NONELEM-UNCONFIRMED 4 |
| curve-g2 | 12 | AGREE-ELEM 2, AGREE-NONELEM 2, MATHILDA-ONLY 4, NONELEM-UNCONFIRMED 4 |
| curve-g3 | 18 | AGREE-ELEM 3, AGREE-NONELEM 5, MATHILDA-ONLY 6, NONELEM-UNCONFIRMED 2, TIMEOUT 2 |
| ddi-chebychev | 13 | AGREE-ELEM 2, MATHILDA-ONLY 8, NONELEM-UNCONFIRMED 1, TIMEOUT 2 |
| ddi-danger_zone | 1 | MATHILDA-ONLY 1 |
| ddi-euler | 4 | AGREE-ELEM 3, FRICAS-ONLY 1 |
| ddi-inverse_function | 7 | AGREE-ELEM 2, MATHILDA-ONLY 3, TIMEOUT 2 |
| ddi-mult_piecewise | 1 | MATHILDA-ONLY 1 |
| ddi-nested_radicals | 89 | AGREE-ELEM 47, AGREE-NONELEM 1, MATHILDA-ONLY 37, TIMEOUT 4 |
| ddi-potpourri | 10 | AGREE-ELEM 5, MATHILDA-ONLY 5 |
| nested-classic | 10 | AGREE-ELEM 5, AGREE-NONELEM 1, MATHILDA-ONLY 3, TIMEOUT 1 |
| nested-cube | 8 | AGREE-ELEM 3, AGREE-NONELEM 1, NONELEM-UNCONFIRMED 1, TIMEOUT 3 |
| nested-deriv | 12 | AGREE-ELEM 12 |
| nested-log | 8 | AGREE-ELEM 4, MATHILDA-ONLY 4 |
| nested-random | 10 | AGREE-NONELEM 4, NONELEM-UNCONFIRMED 5, TIMEOUT 1 |

### Engine reached (Trager`$LastEngine)

| family | Radical | General |
|---|---:|---:|
| compositum-classic | 2 | 3 |
| compositum-deriv | 8 | 2 |
| compositum-log | 1 | 7 |
| compositum-random | 3 | 11 |
| curve-g0 | 0 | 24 |
| curve-g1 | 0 | 18 |
| curve-g2 | 0 | 12 |
| curve-g3 | 0 | 18 |
| ddi-chebychev | 13 | 0 |
| ddi-danger_zone | 1 | 0 |
| ddi-euler | 3 | 1 |
| ddi-inverse_function | 6 | 1 |
| ddi-mult_piecewise | 1 | 0 |
| ddi-nested_radicals | 78 | 11 |
| ddi-potpourri | 10 | 0 |
| nested-classic | 7 | 3 |
| nested-cube | 3 | 5 |
| nested-deriv | 6 | 6 |
| nested-log | 5 | 3 |
| nested-random | 6 | 4 |

## Timing (seconds; Mathilda: AbsoluteTiming of the worker; FriCAS: its own `Time:` total for integrate)

| system | median | mean | max | n |
|---|---:|---:|---:|---:|
| Mathilda Trager | 0.150 | 4.370 | 61.130 | 282 |
| FriCAS | 0.870 | 26.370 | 60.078 | 271 |

### Mathilda > 10x slower than FriCAS (6)

| id | method | Mathilda s | FriCAS s |
|---|---|---:|---:|
| nested-cube-01 | Trager | 4.528 | 0.15 |
| compositum-deriv-05 | Trager | 0.607 | 0.06 |
| compositum-deriv-08 | Trager | 0.635 | 0.06 |
| compositum-log-07 | Trager | 3.051 | 0.06 |
| ddi-nested-nested_9-i-inst | Trager | 2.846 | 0.09 |
| ddi-nested-nested_9-v-inst | Trager | 3.570 | 0.12 |

## Hard failures and gaps

### WRONG (0)


### DISAGREE (0)


### FRICAS-ONLY (1)

- `ddi-euler-prob_euler_outrageous_6-iii-n3` [Trager] `1/((x^6+1)*Sqrt[(x^6+1)^(1/3)-x^2])` -- Mathilda: TIMEOUT `$Aborted`; FriCAS: ELEM `((-1)*atan(((6*x*((x^6+1)^(1/3))^2+(-32)*x^3*(x^6+1)^(1/3)+32*x^5)*((x^6+1)^(1/3)+(-1)*x^2)^(1/2))/(18*x^2*((x^6+1)^(1/3))^2+(-48)*x^4*(x^6+1)^(1/3)+(31*x^6+(-1)))))/6`

### PossibleZeroQ false negatives (1)

Verified antiderivatives (40-digit check at every point) for which `PossibleZeroQ[D[F, x] - f]` returned False -- a PossibleZeroQ bug, not an integrator bug.

- `curve04-rand1` [Trager] `(y^3 + y^2 - x^2)/(3*x^2 - 2*x + 1)`: `(15*x^2 - 15*x^3 - 52*x*y + 6*x^2*y + 30*x*y^2 + 52*y^3 + 12*x*y^3)/(45*x^2) + Log[(-2 + x)^(-4)]/72 + RootSum[1009/80621568 + (377*#1)/1679616 + (8209*#1^2)/5038848 + (1097*#1^3)/209952 - (917*#1^4)/...`

### FriCAS answers failing their derivative check (0)


## All cases

| id | family | integrand | expect | Trager | s | FriCAS | s | class Trager |
|---|---|---|---|---|---:|---|---:|---|
| classic-01 | nested-classic | `Sqrt[x + Sqrt[x^2 + 1]]` | elem | ELEM (Radical) | 0.085 | ELEM | 0.070 | AGREE-ELEM |
| classic-02 | nested-classic | `Sqrt[x + Sqrt[x^2 + 1]]/x` |  | ELEM (Radical) | 0.135 | ELEM | 0.080 | AGREE-ELEM |
| classic-03 | nested-classic | `1/Sqrt[1 + Sqrt[x]]` | elem | ELEM (Radical) | 0.067 | ELEM | 0.080 | AGREE-ELEM |
| classic-04 | nested-classic | `Sqrt[1 + Sqrt[x]]/x` | elem | ELEM (Radical) | 0.100 | ELEM | 0.080 | AGREE-ELEM |
| classic-05 | nested-classic | `Sqrt[x + Sqrt[x]]` | elem | ELEM (Radical) | 0.105 | ELEM | 0.450 | AGREE-ELEM |
| classic-06 | nested-classic | `1/Sqrt[1 + Sqrt[1 + x^3]]` |  | NONELEM (General) | 0.203 | NONELEM | 0.130 | AGREE-NONELEM |
| classic-07 | nested-classic | `Sqrt[x]*Sqrt[1 + Sqrt[1 + x^3]]/x` |  | TIMEOUT (General) | 60.149 | NONELEM | 6.030 | TIMEOUT |
| classic-08 | nested-classic | `x*Sqrt[2*x^2 - 3]/Sqrt[5*x*Sqrt[2*x^2 - 3] - 2*x^2 + 3]` |  | ELEM (General) | 2.975 | TIMEOUT | 60.032 | MATHILDA-ONLY |
| classic-09 | nested-classic | `Sqrt[1 + Sqrt[1 + x^2]]/x` |  | ELEM (Radical) | 0.081 | TIMEOUT | 60.027 | MATHILDA-ONLY |
| classic-10 | nested-classic | `1/(x*Sqrt[x^2 + Sqrt[x^4 + 1]])` |  | ELEM (Radical) | 0.107 | TIMEOUT | 60.034 | MATHILDA-ONLY |
| classic-11 | compositum-classic | `(1 + x)^(1/3)/(Sqrt[x] + 1)` |  | NONELEM (General) | 3.989 | TIMEOUT | 60.052 | NONELEM-UNCONFIRMED |
| classic-12 | compositum-classic | `1/(Sqrt[x] + x^(1/3))` | elem | ELEM (Radical) | 0.540 | ELEM | 0.060 | AGREE-ELEM |
| classic-13 | compositum-classic | `1/(Sqrt[x + 1] + Sqrt[x - 1])` | elem | ELEM (General) | 0.062 | ELEM | 0.050 | AGREE-ELEM |
| classic-14 | compositum-classic | `Sqrt[x]/(1 + (x + 1)^(1/3))` |  | NONELEM (General) | 0.331 | TIMEOUT | 60.053 | NONELEM-UNCONFIRMED |
| classic-15 | compositum-classic | `(Sqrt[x] + (x + 1)^(1/3))/(x + 2)` |  | ELEM (Radical) | 0.234 | ELEM | 0.080 | AGREE-ELEM |
| nested-deriv-01 | nested-deriv | `(-2*x + 1)*Sqrt[-3*x^2 + 2*x - 2 + (-3*x - 1)*Sqrt[x^3 + x^2 + x + 1]] + (-x^2 + x + 2)*(-6*x + 2 - 3*Sqrt[x^3...` | elem | ELEM (General) | 0.470 | ELEM | 0.120 | AGREE-ELEM |
| nested-deriv-02 | nested-deriv | `(6*x - 3)*Sqrt[2*x^2 + x + (-3*x - 1)*Sqrt[x]] + (3*x^2 - 3*x - 1)*(4*x + 1 - 3*Sqrt[x] + (-3*x - 1)/(2*Sqrt[x...` | elem | ELEM (Radical) | 0.070 | ELEM | 0.090 | AGREE-ELEM |
| nested-deriv-03 | nested-deriv | `0*Sqrt[3*x^2 - 3 + (2*x + 1)*Sqrt[x^3 - 2*x^2 - 3*x - 2]] + 2*(6*x + 2*Sqrt[x^3 - 2*x^2 - 3*x - 2] + (2*x + 1)...` | elem | ELEM (General) | 0.406 | ELEM | 0.110 | AGREE-ELEM |
| nested-deriv-04 | nested-deriv | `0*Sqrt[3 + (-3)*Sqrt[x - 1]] + (-1)*(0*Sqrt[x - 1] + (-3)/(2*Sqrt[x - 1]))/(2*Sqrt[3 + (-3)*Sqrt[x - 1]])` | elem | ELEM (Radical) | 0.040 | ELEM | 0.070 | AGREE-ELEM |
| nested-deriv-05 | nested-deriv | `0*Sqrt[-x^2 - 1 + (-2*x)*Sqrt[x^2 - 3*x + 2]] + 2*(-2*x - 2*Sqrt[x^2 - 3*x + 2] + (-2*x)*(2*x - 3)/(2*Sqrt[x^2...` | elem | ELEM (Radical) | 0.068 | ELEM | 0.090 | AGREE-ELEM |
| nested-deriv-06 | nested-deriv | `(-4*x + 2)*Sqrt[-2*x - 1 + 3*Sqrt[x^3 - 2*x^2 - x]] + (-2*x^2 + 2*x + 3)*(-2 + 0*Sqrt[x^3 - 2*x^2 - x] + 3*(3*...` | elem | ELEM (General) | 0.281 | ELEM | 0.090 | AGREE-ELEM |
| nested-deriv-07 | nested-deriv | `(4*x)*Sqrt[1 + (-x - 1)*Sqrt[x + 2]] + (2*x^2 + 2)*(0 - 1*Sqrt[x + 2] + (-x - 1)/(2*Sqrt[x + 2]))/(2*Sqrt[1 + ...` | elem | ELEM (Radical) | 0.061 | ELEM | 0.090 | AGREE-ELEM |
| nested-deriv-08 | nested-deriv | `(6*x - 2)*Sqrt[x + 1 + (-3*x + 3)*Sqrt[-2*x^3 + 3*x^2 + 2*x + 1]] + (3*x^2 - 2*x - 2)*(1 - 3*Sqrt[-2*x^3 + 3*x...` | elem | ELEM (General) | 0.427 | ELEM | 0.100 | AGREE-ELEM |
| nested-deriv-09 | nested-deriv | `3*Sqrt[-3 + 3*Sqrt[x - 3]] + (3*x - 3)*(0*Sqrt[x - 3] + 3/(2*Sqrt[x - 3]))/(2*Sqrt[-3 + 3*Sqrt[x - 3]])` | elem | ELEM (Radical) | 0.051 | ELEM | 0.050 | AGREE-ELEM |
| nested-deriv-10 | nested-deriv | `1*Sqrt[-3 + (-3*x - 1)*Sqrt[-2*x^2 - 2*x - 3]] + x*(0 - 3*Sqrt[-2*x^2 - 2*x - 3] + (-3*x - 1)*(-4*x - 2)/(2*Sq...` | elem | ELEM (General) | 0.218 | ELEM | 0.080 | AGREE-ELEM |
| nested-deriv-11 | nested-deriv | `0*Sqrt[-2 - Sqrt[x^3 - 2*x^2 + x + 3]] + 3*(0*Sqrt[x^3 - 2*x^2 + x + 3] + (-1)*(3*x^2 - 4*x + 1)/(2*Sqrt[x^3 -...` | elem | ELEM (General) | 0.218 | ELEM | 0.090 | AGREE-ELEM |
| nested-deriv-12 | nested-deriv | `(-6*x - 3)*Sqrt[x^2 - 2*x - 1 + (-3)*Sqrt[x - 3]] + (-3*x^2 - 3*x - 1)*(2*x - 2 + 0*Sqrt[x - 3] + (-3)/(2*Sqrt...` | elem | ELEM (Radical) | 0.062 | ELEM | 0.080 | AGREE-ELEM |
| nested-log-01 | nested-log | `(-3 + (0 - 3*Sqrt[x - 1] + (-3*x - 1)/(2*Sqrt[x - 1]))/(2*Sqrt[-3 + (-3*x - 1)*Sqrt[x - 1]]))/(-3*x + 1 + Sqrt...` | elem | ELEM (Radical) | 0.197 | ELEM | 0.940 | AGREE-ELEM |
| nested-log-02 | nested-log | `(-2 + (2*Sqrt[3*x^2 - x + 2] + (2*x + 1)*(6*x - 1)/(2*Sqrt[3*x^2 - x + 2]))/(2*Sqrt[2 + (2*x + 1)*Sqrt[3*x^2 -...` | elem | ELEM (Radical) | 0.299 | ELEM | 0.530 | AGREE-ELEM |
| nested-log-03 | nested-log | `(-2 + (3 + 1*Sqrt[x^3 - 2*x^2 - 2*x - 3] + x*(3*x^2 - 4*x - 2)/(2*Sqrt[x^3 - 2*x^2 - 2*x - 3]))/(2*Sqrt[3*x + ...` | elem | ELEM (General) | 0.854 | TIMEOUT | 60.034 | MATHILDA-ONLY |
| nested-log-04 | nested-log | `((-4*x + 2 - 3*Sqrt[-x^3 - 2*x^2 + 3*x - 2] + (-3*x + 1)*(-3*x^2 - 4*x + 3)/(2*Sqrt[-x^3 - 2*x^2 + 3*x - 2]))/...` | elem | ELEM (General) | 1.119 | TIMEOUT | 60.045 | MATHILDA-ONLY |
| nested-log-05 | nested-log | `((0 - 2*Sqrt[x - 2] + (-2*x - 2)/(2*Sqrt[x - 2]))/(2*Sqrt[-3 + (-2*x - 2)*Sqrt[x - 2]]))/(3 + Sqrt[-3 + (-2*x ...` | elem | ELEM (Radical) | 0.151 | TIMEOUT | 60.045 | MATHILDA-ONLY |
| nested-log-06 | nested-log | `((0 - 3*Sqrt[-x^3 - 2*x^2 + 2] + (-3*x - 1)*(-3*x^2 - 4*x)/(2*Sqrt[-x^3 - 2*x^2 + 2]))/(2*Sqrt[-1 + (-3*x - 1)...` | elem | ELEM (General) | 1.081 | TIMEOUT | 60.053 | MATHILDA-ONLY |
| nested-log-07 | nested-log | `(-3 + (-3 + 2*Sqrt[x + 1] + (2*x - 3)/(2*Sqrt[x + 1]))/(2*Sqrt[-3*x - 1 + (2*x - 3)*Sqrt[x + 1]]))/(-3*x + Sqr...` | elem | ELEM (Radical) | 0.193 | ELEM | 0.600 | AGREE-ELEM |
| nested-log-08 | nested-log | `(2 + (6*x + 1 + 0*Sqrt[x - 1] + 1/(2*Sqrt[x - 1]))/(2*Sqrt[3*x^2 + x + 3 + Sqrt[x - 1]]))/(2*x - 3 + Sqrt[3*x^...` | elem | ELEM (Radical) | 0.180 | ELEM | 0.980 | AGREE-ELEM |
| nested-random-01 | nested-random | `(x + 3)/(-3)*Sqrt[3*x^2 + 3*x + 1 + (-x - 2)*Sqrt[x^2 - x - 1]]` |  | NONELEM (Radical) | 0.053 | TIMEOUT | 60.053 | NONELEM-UNCONFIRMED |
| nested-random-02 | nested-random | `(3*x)/((-2*x^2 - 2*x - 3)*Sqrt[2*x^2 - 2*x + 3 + (3*x - 3)*Sqrt[x^3 - 3*x^2 - 3*x + 2]])` |  | TIMEOUT (General) | 60.029 | TIMEOUT | 60.041 | TIMEOUT |
| nested-random-03 | nested-random | `(-2*x^2 + 2*x - 2)/(2)*Sqrt[-3*x^2 + 2*x - 3 + (-2)*Sqrt[2*x - 3]]` |  | NONELEM (Radical) | 0.066 | NONELEM | 11.760 | AGREE-NONELEM |
| nested-random-04 | nested-random | `(-3*x)/((2*x - 1)*Sqrt[x - 1 + (3*x)*Sqrt[x + 2]])` |  | NONELEM (Radical) | 0.041 | TIMEOUT | 60.028 | NONELEM-UNCONFIRMED |
| nested-random-05 | nested-random | `(3*x^2 + x - 1)/(x^2 + 3*x + 2)*Sqrt[-3 + Sqrt[3*x^2 - 3*x - 3]]` |  | NONELEM (General) | 0.153 | TIMEOUT | 60.033 | NONELEM-UNCONFIRMED |
| nested-random-06 | nested-random | `(-3*x + 1)/((-2*x^2 + 3*x + 3)*Sqrt[x^2 + x + Sqrt[2*x - 1]])` |  | NONELEM (Radical) | 0.150 | TIMEOUT | 60.051 | NONELEM-UNCONFIRMED |
| nested-random-07 | nested-random | `(x^2 + 2*x + 2)/(-3)*Sqrt[2*x + 3 + (-3)*Sqrt[2*x^3 - 2*x^2 + 3*x - 2]]` |  | NONELEM (General) | 0.270 | NONELEM | 0.110 | AGREE-NONELEM |
| nested-random-08 | nested-random | `(x + 1)/((-x^2 - 2*x - 1)*Sqrt[-2 + 2*Sqrt[x^3 - 3*x^2 - x + 3]])` |  | NONELEM (General) | 2.029 | NONELEM | 5.020 | AGREE-NONELEM |
| nested-random-09 | nested-random | `(-3*x^2 + 3*x - 2)/(-3)*Sqrt[3*x + 3 + Sqrt[-3*x^2 + x]]` |  | NONELEM (Radical) | 0.047 | NONELEM | 0.120 | AGREE-NONELEM |
| nested-random-10 | nested-random | `(2*x^2 + 3*x + 3)/((3)*Sqrt[-x^2 - 3*x + 3 + (2*x - 3)*Sqrt[x^2 + 3*x - 3]])` |  | NONELEM (Radical) | 0.045 | TIMEOUT | 60.049 | NONELEM-UNCONFIRMED |
| nested-cube-01 | nested-cube | `(2*x - 1)/(-3)*(2*x^2 + 3*x + 1 + Sqrt[x^3 - 2*x^2 + 2*x + 3])^(1/3)` |  | NONELEM (General) | 4.528 | NONELEM | 0.150 | AGREE-NONELEM |
| nested-cube-02 | nested-cube | `(-3*x - 3)/(-3)*(2 + Sqrt[-3*x - 3])^(1/3)` |  | ELEM (Radical) | 0.056 | ELEM | 0.060 | AGREE-ELEM |
| nested-cube-03 | nested-cube | `2/(2*x + 3)*(3 + Sqrt[x^3 - 3*x^2 - x - 2])^(1/3)` |  | TIMEOUT (General) | 60.512 | ERROR | - | TIMEOUT |
| nested-cube-04 | nested-cube | `1/(x^2 - 2*x + 2)*(1 + Sqrt[2*x^3 - x^2 + 3*x])^(1/3)` |  | TIMEOUT (General) | 60.725 | ERROR | - | TIMEOUT |
| nested-cube-05 | nested-cube | `(-2*x + 2)/(-x^2 + 2*x + 1)*Sqrt[x - 1 + (3*x^3 + 3*x^2 + 2*x - 1)^(1/3)]` |  | TIMEOUT (General) | 60.247 | TIMEOUT | 60.055 | TIMEOUT |
| nested-cube-06 | nested-cube | `1/(2*x - 3)*Sqrt[-3 + (x - 2)^(1/3)]` |  | ELEM (Radical) | 0.103 | ELEM | 0.200 | AGREE-ELEM |
| nested-cube-07 | nested-cube | `(2*x)/(x - 3)*Sqrt[-3 + (x + 2)^(1/3)]` |  | ELEM (Radical) | 0.130 | ELEM | 0.170 | AGREE-ELEM |
| nested-cube-08 | nested-cube | `(-2*x)/(-3*x + 1)*Sqrt[-x^2 + x + (x^3 - x^2 + 2*x + 2)^(1/3)]` |  | NONELEM (General) | 3.634 | TIMEOUT | 60.045 | NONELEM-UNCONFIRMED |
| compositum-deriv-01 | compositum-deriv | `(2*x)*(Sqrt[x - 1] + (x + 2)^(1/3)) + (x^2)*(1/(2*Sqrt[x - 1]) + 1/(3*(x + 2)^(2/3)))` | elem | ELEM (Radical) | 0.088 | ELEM | 0.050 | AGREE-ELEM |
| compositum-deriv-02 | compositum-deriv | `(4*x + 1)*(Sqrt[x^2 - 3*x + 2] + x^(1/3)) + (2*x^2 + x)*((2*x - 3)/(2*Sqrt[x^2 - 3*x + 2]) + 1/(3*x^(2/3)))` | elem | ELEM (Radical) | 0.128 | ELEM | 0.050 | AGREE-ELEM |
| compositum-deriv-03 | compositum-deriv | `3*(Sqrt[x^2 + 2*x + 3] + (-2*x + 2)^(1/3)) + (3*x - 3)*((2*x + 2)/(2*Sqrt[x^2 + 2*x + 3]) + (-2)/(3*(-2*x + 2)...` | elem | ELEM (Radical) | 0.114 | ELEM | 0.060 | AGREE-ELEM |
| compositum-deriv-04 | compositum-deriv | `0*(Sqrt[-x - 3] + (3*x + 1)^(1/3)) + 3*((-1)/(2*Sqrt[-x - 3]) + 3/(3*(3*x + 1)^(2/3)))` | elem | ELEM (Radical) | 0.051 | ELEM | 0.060 | AGREE-ELEM |
| compositum-deriv-05 | compositum-deriv | `(-4*x)*(Sqrt[-x - 1] + (2*x^2 - 3*x + 2)^(1/3)) + (-2*x^2 - 3)*((-1)/(2*Sqrt[-x - 1]) + (4*x - 3)/(3*(2*x^2 - ...` | elem | ELEM (General) | 0.607 | ELEM | 0.060 | AGREE-ELEM |
| compositum-deriv-06 | compositum-deriv | `0*(Sqrt[x^2 - 2*x] + (x^2 + 2*x + 2)^(1/3)) + (-1)*((2*x - 2)/(2*Sqrt[x^2 - 2*x]) + (2*x + 2)/(3*(x^2 + 2*x + ...` | elem | ELEM (Radical) | 0.061 | ELEM | 0.060 | AGREE-ELEM |
| compositum-deriv-07 | compositum-deriv | `0*(Sqrt[x] + (-3*x - 2)^(1/3)) + (-3)*(1/(2*Sqrt[x]) + (-3)/(3*(-3*x - 2)^(2/3)))` | elem | ELEM (Radical) | 0.050 | ELEM | 0.060 | AGREE-ELEM |
| compositum-deriv-08 | compositum-deriv | `(-6*x + 1)*(Sqrt[-x + 3] + (-2*x^2 - 3*x + 1)^(1/3)) + (-3*x^2 + x - 1)*((-1)/(2*Sqrt[-x + 3]) + (-4*x - 3)/(3...` | elem | ELEM (General) | 0.635 | ELEM | 0.060 | AGREE-ELEM |
| compositum-deriv-09 | compositum-deriv | `0*(Sqrt[-x^2 - 3*x + 1] + (x^2 + 1)^(1/3)) + (-1)*((-2*x - 3)/(2*Sqrt[-x^2 - 3*x + 1]) + (2*x)/(3*(x^2 + 1)^(2...` | elem | ELEM (Radical) | 0.058 | ELEM | 0.070 | AGREE-ELEM |
| compositum-deriv-10 | compositum-deriv | `0*(Sqrt[-x^2 - x] + (-3*x - 1)^(1/3)) + 2*((-2*x - 1)/(2*Sqrt[-x^2 - x]) + (-3)/(3*(-3*x - 1)^(2/3)))` | elem | ELEM (Radical) | 0.061 | ELEM | 0.070 | AGREE-ELEM |
| compositum-log-01 | compositum-log | `(((-3)/(2*Sqrt[-3*x]) + 1/(3*(x - 2)^(2/3))))/(-3 + Sqrt[-3*x] + (x - 2)^(1/3))` | elem | ELEM (General) | 0.948 | TIMEOUT | 60.044 | MATHILDA-ONLY |
| compositum-log-02 | compositum-log | `(-3 + ((-6*x - 3)/(2*Sqrt[-3*x^2 - 3*x + 1]) + (4*x - 2)/(3*(2*x^2 - 2*x + 2)^(2/3))))/(-3*x - 1 + Sqrt[-3*x^2...` | elem | ELEM (General) | 3.464 | TIMEOUT | 60.046 | MATHILDA-ONLY |
| compositum-log-03 | compositum-log | `(((2*x + 1)/(2*Sqrt[x^2 + x - 2]) + (-4*x + 2)/(3*(-2*x^2 + 2*x + 3)^(2/3))))/(-3 + Sqrt[x^2 + x - 2] + (-2*x^...` | elem | ELEM (General) | 3.968 | TIMEOUT | 60.052 | MATHILDA-ONLY |
| compositum-log-04 | compositum-log | `(2 + ((2*x - 1)/(2*Sqrt[x^2 - x]) + 1/(3*(x + 3)^(2/3))))/(2*x + 2 + Sqrt[x^2 - x] + (x + 3)^(1/3))` | elem | ELEM (General) | 3.142 | TIMEOUT | 60.051 | MATHILDA-ONLY |
| compositum-log-05 | compositum-log | `(2 + ((6*x - 2)/(2*Sqrt[3*x^2 - 2*x + 3]) + 1/(3*(x - 2)^(2/3))))/(2*x - 2 + Sqrt[3*x^2 - 2*x + 3] + (x - 2)^(...` | elem | ELEM (General) | 3.540 | TIMEOUT | 60.036 | MATHILDA-ONLY |
| compositum-log-06 | compositum-log | `(((2*x + 3)/(2*Sqrt[x^2 + 3*x + 3]) + (-4*x - 1)/(3*(-2*x^2 - x + 3)^(2/3))))/(-2 + Sqrt[x^2 + 3*x + 3] + (-2*...` | elem | ELEM (General) | 3.191 | TIMEOUT | 60.044 | MATHILDA-ONLY |
| compositum-log-07 | compositum-log | `(3 + (1/(2*Sqrt[x - 2]) + 1/(3*(x - 2)^(2/3))))/(3*x + 1 + Sqrt[x - 2] + (x - 2)^(1/3))` | elem | ELEM (Radical) | 3.051 | ELEM | 0.060 | AGREE-ELEM |
| compositum-log-08 | compositum-log | `(-2 + ((2*x + 1)/(2*Sqrt[x^2 + x - 1]) + (2*x - 1)/(3*(x^2 - x + 3)^(2/3))))/(-2*x + Sqrt[x^2 + x - 1] + (x^2 ...` | elem | ELEM (General) | 3.043 | TIMEOUT | 60.046 | MATHILDA-ONLY |
| compositum-random-01 | compositum-random | `(-3)/((2)*(Sqrt[-3*x^2 - 3*x - 3] + (2*x^2 + x + 2)^(1/3)))` |  | TIMEOUT (General) | 60.267 | TIMEOUT | 60.071 | TIMEOUT |
| compositum-random-02 | compositum-random | `(3*x - 2)*Sqrt[x + 1]/(-3*x + 1 + (x^2 + 1)^(1/3))` |  | NONELEM (General) | 0.464 | TIMEOUT | 60.054 | NONELEM-UNCONFIRMED |
| compositum-random-03 | compositum-random | `(x^2 - x)/(-1)*(Sqrt[x + 2] + Sqrt[x + 1])` |  | ELEM (Radical) | 0.065 | ELEM | 0.050 | AGREE-ELEM |
| compositum-random-04 | compositum-random | `(x^2 + 1)/(Sqrt[x^2 + 1] + Sqrt[-3*x^2 - x - 1] + 2)` |  | NONELEM (General) | 0.111 | TIMEOUT | 60.055 | NONELEM-UNCONFIRMED |
| compositum-random-05 | compositum-random | `(-x + 1)/((2)*(Sqrt[x - 2] + (x - 3)^(1/3)))` |  | NONELEM (General) | 0.343 | TIMEOUT | 60.059 | NONELEM-UNCONFIRMED |
| compositum-random-06 | compositum-random | `(2*x^2 + 3*x + 3)*Sqrt[x + 2]/(-2*x - 1 + (-2*x^2 - x - 2)^(1/3))` |  | NONELEM (General) | 0.481 | TIMEOUT | 60.050 | NONELEM-UNCONFIRMED |
| compositum-random-07 | compositum-random | `(-3)/(-3)*(Sqrt[-x^2 + x - 1] + Sqrt[3*x])` |  | ELEM (Radical) | 0.090 | ELEM | 0.060 | AGREE-ELEM |
| compositum-random-08 | compositum-random | `(-x^2 + 3*x - 3)/(Sqrt[x^2 - 3*x - 3] + Sqrt[x^2 + 1] + 3*x + 3)` |  | NONELEM (General) | 0.091 | TIMEOUT | 60.040 | NONELEM-UNCONFIRMED |
| compositum-random-09 | compositum-random | `(2*x^2 - 2*x + 3)/((-1)*(Sqrt[x + 3] + (x^2 + 2)^(1/3)))` |  | NONELEM (General) | 0.513 | TIMEOUT | 60.055 | NONELEM-UNCONFIRMED |
| compositum-random-10 | compositum-random | `(-2*x + 2)*Sqrt[-x^2 + 1]/(-x + x^(1/3))` |  | NONELEM (General) | 0.752 | NONELEM | 0.100 | AGREE-NONELEM |
| compositum-random-11 | compositum-random | `(-2*x^2 + x + 1)/(-2)*(Sqrt[-x^2 + x - 3] + Sqrt[x + 2])` |  | ELEM (Radical) | 0.121 | ELEM | 0.060 | AGREE-ELEM |
| compositum-random-12 | compositum-random | `(3*x^2 + 3*x - 1)/(Sqrt[3*x^2 - 3*x + 1] + Sqrt[2*x^2 + x - 1] + 3)` |  | NONELEM (General) | 0.107 | TIMEOUT | 60.053 | NONELEM-UNCONFIRMED |
| compositum-random-13 | compositum-random | `(x^2 - 3*x - 1)/((-x - 2)*(Sqrt[3*x^2 - x - 2] + (x^2 - 2*x - 1)^(1/3)))` |  | NONELEM (General) | 0.809 | TIMEOUT | 60.039 | NONELEM-UNCONFIRMED |
| compositum-random-14 | compositum-random | `(3*x^2 + x + 2)*Sqrt[x + 3]/(-3*x + 2 + (x + 1)^(1/3))` |  | NONELEM (General) | 0.418 | TIMEOUT | 60.047 | NONELEM-UNCONFIRMED |
| curve01-alg | curve-g0 | `(12*x*y^2 - 6*y^2 - 4*x + 1)/(3*y^2 - 1)  on  y^3 - y - x = 0` | elem | ELEM (General) | 0.016 | ELEM | 0.050 | AGREE-ELEM |
| curve01-log | curve-g0 | `(18*x*y^2 + 6*y^2 - 6*x)/((3*y^2 - 1)*(2*y + 3*x^2 + 2*x - 2))  on  y^3 - y - x = 0` | elem | ELEM (General) | 0.065 | ELEM | 0.050 | AGREE-ELEM |
| curve01-mix | curve-g0 | `(24*x*y^3 - 12*y^3 + 36*x^3*y^2 + 6*x^2*y^2 - 18*x*y^2 + 18*y^2 - 8*x*y + 2*y - 12*x^3 - 5*x^2 + 4*x - 2)/((3*...` | elem | ELEM (General) | 0.079 | ELEM | 0.050 | AGREE-ELEM |
| curve01-rand1 | curve-g0 | `(x^2*y^2 - x*y^2 + x^2)/(-x)  on  y^3 - y - x = 0` | elem | ELEM (General) | 0.018 | ELEM | 0.050 | AGREE-ELEM |
| curve01-rand2 | curve-g0 | `(3*x - 1)/((2*x^2 + 2*x + 2)*y)  on  y^3 - y - x = 0` | elem | ELEM (General) | 1.689 | ELEM | 0.260 | AGREE-ELEM |
| curve01-holo | curve-g0 | `1/(3*y^2 - 1)  on  y^3 - y - x = 0` | elem | ELEM (General) | 0.015 | ELEM | 0.060 | AGREE-ELEM |
| curve02-alg | curve-g0 | `(3*y^3 - y - 3*x^3 - 3*x^2)/(3*y^2 + x)  on  y^3 + x*y + x^3 = 0` | elem | ELEM (General) | 0.037 | ELEM | 0.070 | AGREE-ELEM |
| curve02-log | curve-g0 | `(-3*y^3 + 12*x*y^2 - 3*y^2 + 3*x^3 + 4*x^2 - x)/((3*y^2 + x)*(-x*y + 2*x^2 - x - 3))  on  y^3 + x*y + x^3 = 0` | elem | ELEM (General) | 0.100 | ELEM | 3.050 | AGREE-ELEM |
| curve02-mix | curve-g0 | `(-6*x*y^4 + 12*x^2*y^3 - 6*x*y^3 - 21*y^3 + 14*x*y^2 - 3*y^2 + 6*x^4*y + 6*x^3*y - 4*x^2*y + 2*x*y + 6*y - 12*...` | elem | ELEM (General) | 0.127 | ELEM | 3.030 | AGREE-ELEM |
| curve02-rand1 | curve-g0 | `(-x*y^2)/(-2*x + 3)  on  y^3 + x*y + x^3 = 0` | elem | ELEM (General) | 0.171 | ERROR | - | MATHILDA-ONLY |
| curve02-rand2 | curve-g0 | `(-2*x)/((-2*x^2 - 3*x - 1)*y)  on  y^3 + x*y + x^3 = 0` | elem | ELEM (General) | 0.132 | ERROR | - | MATHILDA-ONLY |
| curve02-holo | curve-g0 | `y/(3*y^2 + x)  on  y^3 + x*y + x^3 = 0` | elem | ELEM (General) | 0.093 | ELEM | 0.660 | AGREE-ELEM |
| curve03-alg | curve-g0 | `(12*x*y^3 - 2*x^2*y)/(3*y^2 - x)  on  y^3 - x*y - 1 = 0` | elem | ELEM (General) | 0.015 | ELEM | 0.040 | AGREE-ELEM |
| curve03-log | curve-g0 | `(6*y^3 + 9*y^2 + 2*y - 3*x)/((3*y^2 - x)*(2*x*y + 2*y + 3*x + 3))  on  y^3 - x*y - 1 = 0` | elem | ELEM (General) | 0.053 | ELEM | 0.060 | AGREE-ELEM |
| curve03-mix | curve-g0 | `(-24*x^2*y^4 - 24*x*y^4 - 36*x^2*y^3 - 36*x*y^3 + 6*y^3 + 4*x^3*y^2 + 4*x^2*y^2 + 9*y^2 + 6*x^3*y + 6*x^2*y + ...` | elem | ELEM (General) | 0.059 | ELEM | 0.060 | AGREE-ELEM |
| curve03-rand1 | curve-g0 | `(y^2 - 2*x*y - 2*y)/(3*x + 2)  on  y^3 - x*y - 1 = 0` | elem | ELEM (General) | 0.134 | ELEM | 0.100 | AGREE-ELEM |
| curve03-rand2 | curve-g0 | `2/((2*x^2 + 2*x)*y)  on  y^3 - x*y - 1 = 0` | elem | ELEM (General) | 0.118 | ELEM | 0.080 | AGREE-ELEM |
| curve03-holo | curve-g0 | `1/(3*y^2 - x)  on  y^3 - x*y - 1 = 0` | elem | ELEM (General) | 0.026 | ELEM | 0.070 | AGREE-ELEM |
| curve04-alg | curve-g0 | `(16*x*y^6 - 2*x^2*y^4 + 6*y^4 + 18*x^4*y^2 + 18*x^2*y^2)/(4*y^3 - 2*x*y)  on  y^4 - x*y^2 - x^3 = 0` | elem | ELEM (General) | 0.050 | ELEM | 0.050 | AGREE-ELEM |
| curve04-log | curve-g0 | `(4*y^4 + 8*y^3 - x*y^2 - 2*y^2 - 4*x*y + 3*x^3 - 6*x^2)/((4*y^3 - 2*x*y)*(x*y - 2*y + 2*x))  on  y^4 - x*y^2 -...` | elem | ELEM (General) | 0.174 | ELEM | 0.050 | AGREE-ELEM |
| curve04-mix | curve-g0 | `(16*x^2*y^7 - 32*x*y^7 + 32*x^2*y^6 - 2*x^3*y^5 + 4*x^2*y^5 + 6*x*y^5 - 12*y^5 - 4*x^3*y^4 + 12*x*y^4 + 4*y^4 ...` | elem | ELEM (General) | 0.218 | ELEM | 0.050 | AGREE-ELEM |
| curve04-rand1 | curve-g0 | `(y^3 + y^2 - x^2)/(3*x^2 - 2*x + 1)  on  y^4 - x*y^2 - x^3 = 0` | elem | ELEM (General) | 1.071 | ELEM | 3.420 | AGREE-ELEM |
| curve04-rand2 | curve-g0 | `(-2*x + 2)/((2*x - 3)*y)  on  y^4 - x*y^2 - x^3 = 0` | elem | ELEM (General) | 0.320 | ELEM | 0.100 | AGREE-ELEM |
| curve04-holo | curve-g0 | `y/(4*y^3 - 2*x*y)  on  y^4 - x*y^2 - x^3 = 0` | elem | ELEM (General) | 0.056 | ELEM | 0.060 | AGREE-ELEM |
| curve05-alg | curve-g1 | `(6*y^3 + 4*x*y^2 + 3*y^2 + 2*x^2*y + 2*y - x^2 + 2*x)/(3*y^2 - x^2)  on  y^3 - x^2*y - x = 0` | elem | ELEM (General) | 0.035 | ELEM | 0.070 | AGREE-ELEM |
| curve05-log | curve-g1 | `(6*y^2 + 6*x*y - 2*x^2 + 3)/((3*y^2 - x^2)*(3*y + 2*x - 2))  on  y^3 - x^2*y - x = 0` | elem | ELEM (General) | 0.074 | ELEM | 0.310 | AGREE-ELEM |
| curve05-mix | curve-g1 | `(36*y^4 + 48*x*y^3 - 6*y^3 + 28*x^2*y^2 - 4*x*y^2 + 6*y^2 + 8*x^3*y - 14*x^2*y + 26*x*y - 8*y - 4*x^3 + 10*x^2...` | elem | ELEM (General) | 0.096 | ELEM | 0.330 | AGREE-ELEM |
| curve05-rand1 | curve-g1 | `(2*x^2)/(2*x - 2)  on  y^3 - x^2*y - x = 0` |  | ELEM (General) | 0.039 | ELEM | 0.050 | AGREE-ELEM |
| curve05-rand2 | curve-g1 | `2/((-3*x + 2)*y)  on  y^3 - x^2*y - x = 0` |  | NONELEM (General) | 0.031 | TIMEOUT | 60.024 | NONELEM-UNCONFIRMED |
| curve05-holo | curve-g1 | `1/(3*y^2 - x^2)  on  y^3 - x^2*y - x = 0` |  | NONELEM (General) | 0.027 | NONELEM | 0.110 | AGREE-NONELEM |
| curve06-alg | curve-g1 | `(-6*y^4 + 12*x*y^3 - 2*y^2 - 8*x^2*y + 4*x*y + 4*x^3)/(3*y^2 + 1)  on  y^3 + y - x^2 = 0` | elem | ELEM (General) | 0.017 | ELEM | 0.060 | AGREE-ELEM |
| curve06-log | curve-g1 | `(3*y^3 - 9*y^2 + y + 2*x^2 + 2*x - 3)/((3*y^2 + 1)*(x*y + y - 3*x + 3))  on  y^3 + y - x^2 = 0` | elem | ELEM (General) | 0.081 | ELEM | 45.650 | AGREE-ELEM |
| curve06-mix | curve-g1 | `(-6*x*y^5 - 6*y^5 + 12*x^2*y^4 + 30*x*y^4 - 18*y^4 - 36*x^2*y^3 + 34*x*y^3 + y^3 - 8*x^3*y^2 - 4*x^2*y^2 + 10*...` | elem | ELEM (General) | 0.092 | ELEM | 45.240 | AGREE-ELEM |
| curve06-rand1 | curve-g1 | `(x*y^2 + y^2)/(2*x^2 + 2*x + 1)  on  y^3 + y - x^2 = 0` |  | NONELEM (General) | 1.654 | TIMEOUT | 60.046 | NONELEM-UNCONFIRMED |
| curve06-rand2 | curve-g1 | `(3*x - 1)/((-2*x - 2)*y)  on  y^3 + y - x^2 = 0` |  | NONELEM (General) | 0.035 | TIMEOUT | 60.027 | NONELEM-UNCONFIRMED |
| curve06-holo | curve-g1 | `1/(3*y^2 + 1)  on  y^3 + y - x^2 = 0` |  | NONELEM (General) | 0.013 | NONELEM | 0.090 | AGREE-NONELEM |
| curve07-alg | curve-g1 | `(4*y^2 - 4*x*y)/(3*y^2 + 2*x)  on  y^3 + 2*x*y - x^2 - 1 = 0` | elem | ELEM (General) | 0.022 | ELEM | 0.070 | AGREE-ELEM |
| curve07-log | curve-g1 | `(9*y^3 + 3*y^2 - 6*y + 6*x^2 + 8*x)/((3*y^2 + 2*x)*(3*x*y + 3*y + x - 3))  on  y^3 + 2*x*y - x^2 - 1 = 0` | elem | ELEM (General) | 0.099 | ELEM | 52.060 | AGREE-ELEM |
| curve07-mix | curve-g1 | `(12*x*y^3 + 21*y^3 - 12*x^2*y^2 - 8*x*y^2 - 9*y^2 - 4*x^2*y + 12*x*y - 6*y + 6*x^2 + 8*x)/((3*y^2 + 2*x)*(3*x*...` | elem | ELEM (General) | 0.103 | ELEM | 52.110 | AGREE-ELEM |
| curve07-rand1 | curve-g1 | `(-2*x*y + x)/(-3*x)  on  y^3 + 2*x*y - x^2 - 1 = 0` |  | NONELEM (General) | 0.024 | NONELEM | 0.080 | AGREE-NONELEM |
| curve07-rand2 | curve-g1 | `3/((-x + 2)*y)  on  y^3 + 2*x*y - x^2 - 1 = 0` |  | NONELEM (General) | 0.191 | ERROR | - | NONELEM-UNCONFIRMED |
| curve07-holo | curve-g1 | `y/(3*y^2 + 2*x)  on  y^3 + 2*x*y - x^2 - 1 = 0` |  | NONELEM (General) | 0.021 | NONELEM | 0.080 | AGREE-NONELEM |
| curve08-alg | curve-g2 | `(11*y^3 - 9*x^2*y^2 + 2*x)/(4*y^3 + x)  on  y^4 + x*y - x^3 = 0` | elem | ELEM (General) | 0.097 | ELEM | 0.100 | AGREE-ELEM |
| curve08-log | curve-g2 | `(8*x*y^3 + 12*y^3 + y - x^2 + 3*x)/((4*y^3 + x)*(-y + x^2 + 3*x))  on  y^4 + x*y - x^3 = 0` | elem | ELEM (General) | 0.836 | TIMEOUT | 60.034 | MATHILDA-ONLY |
| curve08-mix | curve-g2 | `(-22*y^4 + 40*x^2*y^3 + 74*x*y^3 + 12*y^3 - 18*x^4*y^2 - 54*x^3*y^2 - 4*x*y + y + 4*x^3 + 11*x^2 + 3*x)/((4*y^...` | elem | ELEM (General) | 0.920 | TIMEOUT | 60.034 | MATHILDA-ONLY |
| curve08-rand1 | curve-g2 | `(x^2*y^3 - 1)/(-3*x - 1)  on  y^4 + x*y - x^3 = 0` |  | NONELEM (General) | 0.127 | TIMEOUT | 60.040 | NONELEM-UNCONFIRMED |
| curve08-rand2 | curve-g2 | `(2*x - 3)/((x^2 - 3*x + 2)*y)  on  y^4 + x*y - x^3 = 0` |  | NONELEM (General) | 0.093 | ERROR | - | NONELEM-UNCONFIRMED |
| curve08-holo | curve-g2 | `y/(4*y^3 + x)  on  y^4 + x*y - x^3 = 0` |  | NONELEM (General) | 0.078 | NONELEM | 0.120 | AGREE-NONELEM |
| curve09-alg | curve-g2 | `(-20*x*y^4 - 12*x*y^2 + 4*x)/(5*y^4 - 1)  on  y^5 - y - x^2 = 0` | elem | ELEM (General) | 0.030 | ELEM | 0.070 | AGREE-ELEM |
| curve09-log | curve-g2 | `(-5*y^5 - 10*x*y^4 - 5*y^4 + y - 2*x^2 + 8*x + 1)/((5*y^4 - 1)*(-x*y + 3*y - x^2 - x - 1))  on  y^5 - y - x^2 ...` | elem | ELEM (General) | 2.423 | TIMEOUT | 60.032 | MATHILDA-ONLY |
| curve09-mix | curve-g2 | `(20*x^2*y^5 - 60*x*y^5 - 5*y^5 + 20*x^3*y^4 + 20*x^2*y^4 + 10*x*y^4 - 5*y^4 + 12*x^2*y^3 - 36*x*y^3 + 12*x^3*y...` | elem | ELEM (General) | 2.441 | TIMEOUT | 60.033 | MATHILDA-ONLY |
| curve09-rand1 | curve-g2 | `(-x*y^3 - 2*y^3 + x*y^2)/(-3*x + 3)  on  y^5 - y - x^2 = 0` |  | NONELEM (General) | 0.048 | ERROR | - | NONELEM-UNCONFIRMED |
| curve09-rand2 | curve-g2 | `(3*x + 1)/((x + 1)*y)  on  y^5 - y - x^2 = 0` |  | NONELEM (General) | 0.170 | TIMEOUT | 60.037 | NONELEM-UNCONFIRMED |
| curve09-holo | curve-g2 | `y^3/(5*y^4 - 1)  on  y^5 - y - x^2 = 0` |  | NONELEM (General) | 0.030 | NONELEM | 0.100 | AGREE-NONELEM |
| curve10-alg | curve-g3 | `(12*x*y^4 - 6*y^4 - 4*x^3*y^2 + 6*x^2*y^2 + 16*x^5*y - 16*x^4*y)/(3*y^2 + x^2)  on  y^3 + x^2*y - x^4 - 1 = 0` | elem | ELEM (General) | 0.027 | ELEM | 0.060 | AGREE-ELEM |
| curve10-log | curve-g3 | `(3*y^2 + 4*x*y - 8*x^3 + x^2)/((3*y^2 + x^2)*(-2*y + x + 3))  on  y^3 + x^2*y - x^4 - 1 = 0` | elem | ELEM (General) | 0.149 | TIMEOUT | 60.042 | MATHILDA-ONLY |
| curve10-mix | curve-g3 | `(24*x*y^5 - 12*y^5 - 12*x^2*y^4 - 30*x*y^4 + 18*y^4 - 8*x^3*y^3 + 12*x^2*y^3 + 32*x^5*y^2 - 28*x^4*y^2 + 6*x^3...` | elem | ELEM (General) | 0.182 | TIMEOUT | 60.038 | MATHILDA-ONLY |
| curve10-rand1 | curve-g3 | `(x^2*y^2 - y^2 - x*y)/(x^2 - 2*x - 2)  on  y^3 + x^2*y - x^4 - 1 = 0` |  | NONELEM (General) | 0.058 | NONELEM | 0.090 | AGREE-NONELEM |
| curve10-rand2 | curve-g3 | `(3*x - 1)/((2*x^2 - x + 3)*y)  on  y^3 + x^2*y - x^4 - 1 = 0` |  | TIMEOUT (General) | 60.021 | ERROR | - | TIMEOUT |
| curve10-holo | curve-g3 | `y/(3*y^2 + x^2)  on  y^3 + x^2*y - x^4 - 1 = 0` |  | NONELEM (General) | 0.021 | NONELEM | 0.090 | AGREE-NONELEM |
| curve11-alg | curve-g3 | `(16*x*y^6 - 8*y^6 + 4*x*y^3 - 2*y^3 + 18*x^4*y^2 - 18*x^3*y^2)/(4*y^3 + 1)  on  y^4 + y - x^3 = 0` | elem | ELEM (General) | 0.025 | ELEM | 0.060 | AGREE-ELEM |
| curve11-log | curve-g3 | `(12*y^4 + 16*x*y^3 + 8*y^3 + 3*y + 9*x^3 + 4*x + 2)/((4*y^3 + 1)*(3*x*y + 2*x^2 + 2*x - 2))  on  y^4 + y - x^3...` | elem | ELEM (General) | 0.736 | TIMEOUT | 60.030 | MATHILDA-ONLY |
| curve11-mix | curve-g3 | `(-48*x^2*y^7 + 24*x*y^7 - 32*x^3*y^6 - 16*x^2*y^6 + 48*x*y^6 - 16*y^6 - 12*x^2*y^4 + 6*x*y^4 + 12*y^4 - 54*x^5...` | elem | ELEM (General) | 0.766 | TIMEOUT | 60.027 | MATHILDA-ONLY |
| curve11-rand1 | curve-g3 | `(2*x^2*y + x)/(x - 3)  on  y^4 + y - x^3 = 0` |  | NONELEM (General) | 0.032 | TIMEOUT | 60.029 | NONELEM-UNCONFIRMED |
| curve11-rand2 | curve-g3 | `(x + 3)/((-x + 1)*y)  on  y^4 + y - x^3 = 0` |  | NONELEM (General) | 0.147 | NONELEM | 0.120 | AGREE-NONELEM |
| curve11-holo | curve-g3 | `1/(4*y^3 + 1)  on  y^4 + y - x^3 = 0` |  | NONELEM (General) | 0.019 | NONELEM | 0.090 | AGREE-NONELEM |
| curve12-alg | curve-g3 | `(-12*x*y^4 + 6*x*y^2 - 16*x^5*y - 4*x^2*y)/(3*y^2)  on  y^3 - x^4 - x = 0` | elem | ELEM (General) | 0.029 | ELEM | 0.060 | AGREE-ELEM |
| curve12-log | curve-g3 | `(9*y^3 - 6*y^2 + 12*x^4 - 4*x^3 + 3*x - 1)/((3*y^2)*(3*x*y - y - 2*x + 1))  on  y^3 - x^4 - x = 0` | elem | ELEM (General) | 0.109 | TIMEOUT | 60.035 | MATHILDA-ONLY |
| curve12-mix | curve-g3 | `(-36*x^2*y^5 + 12*x*y^5 + 24*x^2*y^4 - 12*x*y^4 + 18*x^2*y^3 - 6*x*y^3 + 9*y^3 - 48*x^6*y^2 + 16*x^5*y^2 - 12*...` | elem | ELEM (General) | 0.158 | TIMEOUT | 60.035 | MATHILDA-ONLY |
| curve12-rand1 | curve-g3 | `(2*y^2 + x^2 - 2*x)/(-2*x^2 - x - 2)  on  y^3 - x^4 - x = 0` |  | NONELEM (General) | 0.024 | NONELEM | 0.080 | AGREE-NONELEM |
| curve12-rand2 | curve-g3 | `(x - 3)/((-x^2 + 2*x + 2)*y)  on  y^3 - x^4 - x = 0` |  | TIMEOUT (General) | 60.006 | ERROR | - | TIMEOUT |
| curve12-holo | curve-g3 | `1/(3*y^2)  on  y^3 - x^4 - x = 0` |  | NONELEM (General) | 0.017 | ERROR | - | NONELEM-UNCONFIRMED |
| ddi-chebychev-intro-1 | ddi-chebychev | `x^(-5/6)*Sqrt[x^(1/3)-1]` | elem | ELEM (Radical) | 0.074 | TIMEOUT | 60.038 | MATHILDA-ONLY |
| ddi-chebychev-chebychev_1-ii-inst | ddi-chebychev | `x^(3/2)*(2*x^(5/6)+3)^(1/3)` | elem | ELEM (Radical) | 0.059 | TIMEOUT | 60.055 | MATHILDA-ONLY |
| ddi-chebychev-chebychev_1-iii-inst | ddi-chebychev | `x^(4/3)/(2*Sqrt[x]+3)^(2/3)` | elem | ELEM (Radical) | 0.865 | TIMEOUT | 60.061 | MATHILDA-ONLY |
| ddi-chebychev-chebychev_1-iv-inst | ddi-chebychev | `(2*x^(3/4)+3)^(2/3)/x^3` | elem | ELEM (Radical) | 0.054 | TIMEOUT | 60.063 | MATHILDA-ONLY |
| ddi-chebychev-chebychev_3-i-inst | ddi-chebychev | `(2*x^(1/5)+3)^(3/4)` | elem | ELEM (Radical) | 0.059 | ELEM | 0.070 | AGREE-ELEM |
| ddi-chebychev-chebychev_3-viii-inst | ddi-chebychev | `x^(4/5)*(2/x^(4/5)+3)^(5/4)` | elem | ELEM (Radical) | 0.067 | TIMEOUT | 60.054 | MATHILDA-ONLY |
| ddi-chebychev-chebychev_3-ix-inst | ddi-chebychev | `x^(3/5)/(2*x^(3/5)+3)^(3/5)` | nonelem | NONELEM (Radical) | 0.044 | TIMEOUT | 60.077 | NONELEM-UNCONFIRMED |
| ddi-chebychev-chebychev_3-x-inst | ddi-chebychev | `x^(3/2)/Sqrt[2/Sqrt[x]+3]` | elem | ELEM (Radical) | 0.117 | ELEM | 0.070 | AGREE-ELEM |
| ddi-chebychev-chebychev_2-i | ddi-chebychev | `(x^2-2*x-1)*(2*Sqrt[x-1]/Sqrt[x^2+1]-1)^(2/3)/((x^2+1)^2*(Sqrt[x-1]/Sqrt[x^2+1])^(2/3))` | elem | TIMEOUT (Radical) | 60.557 | TIMEOUT | 60.057 | TIMEOUT |
| ddi-chebychev-chebychev_2-ii | ddi-chebychev | `(x^3-x^2-x-1)*((Sqrt[x-1]/(Sqrt[x+1]*Sqrt[x^2+1]))-1)^(2/3)/(Sqrt[x-1]*(x+1)^(3/2)*(x^2+1)^(3/2)*(Sqrt[x-1]/(S...` | elem | TIMEOUT (Radical) | 60.063 | TIMEOUT | 60.049 | TIMEOUT |
| ddi-chebychev-chebychev_5-v-inst | ddi-chebychev | `(2*Sqrt[x]+3)^(2/3)/(5*Sqrt[x]+7)^(2/3)` | elem | ELEM (Radical) | 0.448 | TIMEOUT | 60.059 | MATHILDA-ONLY |
| ddi-chebychev-chebychev_5-vi-inst | ddi-chebychev | `(2/x^(1/3)+3)^(1/4)/(5/x^(1/3)+7)^(1/4)` | elem | ELEM (Radical) | 0.684 | TIMEOUT | 60.064 | MATHILDA-ONLY |
| ddi-chebychev-chebychev_5-viii-inst | ddi-chebychev | `(2*x^(1/3)+3)^(5/3)/(5*x^(1/3)+7)^(2/3)` | elem | ELEM (Radical) | 0.477 | TIMEOUT | 60.078 | MATHILDA-ONLY |
| ddi-inverse_function-intro-1 | ddi-inverse_function | `Sqrt[1-3/x+Sqrt[9*x^2-6*x+9]/x]` | elem | ELEM (Radical) | 0.303 | ELEM | 0.170 | AGREE-ELEM |
| ddi-inverse_function-inverse_function_1-main-inst | ddi-inverse_function | `Sqrt[2-3-2/x-3/x+Sqrt[(2+3)^2*x^2-2*(2^2-3^2)*x+(2+3)^2]/x]` | elem | ELEM (Radical) | 0.287 | ELEM | 0.160 | AGREE-ELEM |
| ddi-inverse_function-inverse_function_2-i-inst | ddi-inverse_function | `Sqrt[(2-3)*x+Sqrt[2+3]*Sqrt[x]*Sqrt[(2+3)*x+4*2*3]]/Sqrt[x+2+3]` | elem | ELEM (Radical) | 0.784 | TIMEOUT | 60.075 | MATHILDA-ONLY |
| ddi-inverse_function-inverse_function_2-ii-inst | ddi-inverse_function | `((2-3)*x-Sqrt[x]*Sqrt[(2+3)^2*x+4*2*3])^(1/3)/(x+1)^(1/3)` | elem | ELEM (Radical) | 3.682 | TIMEOUT | 60.069 | MATHILDA-ONLY |
| ddi-inverse_function-inverse_function_2-iii | ddi-inverse_function | `((Sqrt[x^3+81*x^2]+9*x)^(2/3)-x)^(1/3)/(Sqrt[x^3+81*x^2]+9*x)^(1/9)` | elem | TIMEOUT (Radical) | 60.058 | TIMEOUT | 60.059 | TIMEOUT |
| ddi-inverse_function-inverse_function_2-iv | ddi-inverse_function | `(3^(1/3)*x+(Sqrt[3]*Sqrt[27-x^3]+9)^(2/3))/(Sqrt[3]*Sqrt[27-x^3]+9)^(1/3)` | elem | TIMEOUT (General) | 61.130 | TIMEOUT | 60.061 | TIMEOUT |
| ddi-inverse_function-inverse_function_2-v | ddi-inverse_function | `(2^(1/3)*(Sqrt[x^2+4]+x)^(2/3)-2)^(1/3)/(Sqrt[x^2+4]+x)^(1/9)` | elem | ELEM (Radical) | 0.613 | TIMEOUT | 60.051 | MATHILDA-ONLY |
| ddi-nested-intro-1-inst | ddi-nested_radicals | `Sqrt[2*x+3*Sqrt[x]]` | elem | ELEM (Radical) | 0.182 | ELEM | 2.750 | AGREE-ELEM |
| ddi-nested-intro-2-inst | ddi-nested_radicals | `Sqrt[2+3*x*Sqrt[x]]` | nonelem | NONELEM (Radical) | 0.081 | NONELEM | 0.240 | AGREE-NONELEM |
| ddi-nested-nested_1-i-inst | ddi-nested_radicals | `Sqrt[2/x^2+3*x^2*Sqrt[x]]` | elem | ELEM (Radical) | 0.444 | ELEM | 58.420 | AGREE-ELEM |
| ddi-nested-nested_1-ii-inst | ddi-nested_radicals | `Sqrt[2*x+3*x^2*Sqrt[x]]` | elem | ELEM (Radical) | 0.105 | ELEM | 0.210 | AGREE-ELEM |
| ddi-nested-nested_1-iii-inst | ddi-nested_radicals | `Sqrt[2*x^2+3*x^2*Sqrt[x]]` | elem | ELEM (Radical) | 0.124 | ELEM | 0.120 | AGREE-ELEM |
| ddi-nested-nested_1-iv-inst | ddi-nested_radicals | `Sqrt[2*x^3+3*x^2*Sqrt[x]]` | elem | ELEM (Radical) | 0.238 | ELEM | 3.510 | AGREE-ELEM |
| ddi-nested-nested_1-v-inst | ddi-nested_radicals | `Sqrt[2*x^4+3*x^2*Sqrt[x]]` | elem | ELEM (Radical) | 0.313 | ELEM | 2.340 | AGREE-ELEM |
| ddi-nested-nested_1-vi-inst | ddi-nested_radicals | `Sqrt[2*x^7+3*x^2*Sqrt[x]]` | elem | ELEM (Radical) | 0.481 | TIMEOUT | 60.063 | MATHILDA-ONLY |
| ddi-nested-nested_2-n1-inst | ddi-nested_radicals | `Sqrt[2*x+3*x^2/Sqrt[x]]` | elem | ELEM (Radical) | 0.109 | ELEM | 0.180 | AGREE-ELEM |
| ddi-nested-nested_2-n2-inst | ddi-nested_radicals | `Sqrt[2*x^2+3*x^3/Sqrt[x]]` | elem | ELEM (Radical) | 0.122 | ELEM | 0.120 | AGREE-ELEM |
| ddi-nested-nested_2-n3-inst | ddi-nested_radicals | `Sqrt[2*x^3+3*x^4/Sqrt[x]]` | elem | ELEM (Radical) | 0.134 | ELEM | 0.190 | AGREE-ELEM |
| ddi-nested-nested_3-i-inst | ddi-nested_radicals | `(2/x^3+3*x*Sqrt[x])^(1/3)` | elem | ELEM (Radical) | 3.165 | TIMEOUT | 60.063 | MATHILDA-ONLY |
| ddi-nested-nested_3-ii-inst | ddi-nested_radicals | `(2+3*x*Sqrt[x])^(1/3)` | elem | ELEM (Radical) | 1.365 | TIMEOUT | 60.022 | MATHILDA-ONLY |
| ddi-nested-nested_3-iii-inst | ddi-nested_radicals | `(2*x+3*x*Sqrt[x])^(1/3)` | elem | ELEM (Radical) | 0.192 | TIMEOUT | 60.008 | MATHILDA-ONLY |
| ddi-nested-nested_3-iv-inst | ddi-nested_radicals | `(2*x^2+3*x*Sqrt[x])^(1/3)` | elem | ELEM (Radical) | 0.122 | ELEM | 0.230 | AGREE-ELEM |
| ddi-nested-nested_3-v-inst | ddi-nested_radicals | `(2*x^3+3*x*Sqrt[x])^(1/3)` | elem | ELEM (Radical) | 0.101 | ELEM | 0.310 | AGREE-ELEM |
| ddi-nested-nested_4-ex1-inst | ddi-nested_radicals | `(2/x^4+3*x^(4/3))^(1/4)` | elem | ELEM (Radical) | 8.119 | TIMEOUT | 59.999 | MATHILDA-ONLY |
| ddi-nested-nested_4-ex2-inst | ddi-nested_radicals | `(2*x^3+3*x^(16/3))^(1/4)` | elem | ELEM (Radical) | 2.889 | TIMEOUT | 59.993 | MATHILDA-ONLY |
| ddi-nested-nested_5-i-inst | ddi-nested_radicals | `Sqrt[7*x+5*x^2*Sqrt[2/x+3]]/Sqrt[2/x+3]` | elem | ELEM (Radical) | 0.610 | TIMEOUT | 59.995 | MATHILDA-ONLY |
| ddi-nested-nested_5-ii-inst | ddi-nested_radicals | `Sqrt[2/x+3]/Sqrt[7*x+5*x^2*Sqrt[2/x+3]]` | elem | ELEM (Radical) | 0.867 | TIMEOUT | 59.994 | MATHILDA-ONLY |
| ddi-nested-nested_5-iii-inst | ddi-nested_radicals | `Sqrt[7*x+5*x^2*Sqrt[2/x+3]]/((5*x^2+7*x)*Sqrt[2/x+3])` | elem | ELEM (Radical) | 0.582 | TIMEOUT | 60.022 | MATHILDA-ONLY |
| ddi-nested-nested_5-iv-inst | ddi-nested_radicals | `Sqrt[2/x+3]/((5*x^2+7*x)*Sqrt[7*x+5*x^2*Sqrt[2/x+3]])` | elem | ELEM (Radical) | 0.570 | TIMEOUT | 60.027 | MATHILDA-ONLY |
| ddi-nested-nested_6-i-inst | ddi-nested_radicals | `Sqrt[7*x^2+5*x^2/Sqrt[2/x+3]]/Sqrt[2/x+3]` | elem | ELEM (Radical) | 0.294 | ELEM | 0.110 | AGREE-ELEM |
| ddi-nested-nested_6-ii-inst | ddi-nested_radicals | `Sqrt[2/x+3]/Sqrt[7*x^2+5*x^2/Sqrt[2/x+3]]` | elem | ELEM (Radical) | 0.403 | ELEM | 0.110 | AGREE-ELEM |
| ddi-nested-nested_6-iii-inst | ddi-nested_radicals | `Sqrt[2/x+3]*Sqrt[7*x^2+5*x^2/Sqrt[2/x+3]]` | elem | ELEM (Radical) | 0.283 | ELEM | 0.100 | AGREE-ELEM |
| ddi-nested-nested_6-iv-inst | ddi-nested_radicals | `1/(Sqrt[2/x+3]*Sqrt[7*x^2+5*x^2/Sqrt[2/x+3]])` | elem | ELEM (Radical) | 0.169 | ELEM | 0.090 | AGREE-ELEM |
| ddi-nested-nested_7-i-inst | ddi-nested_radicals | `Sqrt[2*x+Sqrt[2^2*x^2+3*x+5]]/((3*x+5)*Sqrt[2^2*x^2+3*x+5])` | elem | ELEM (Radical) | 0.100 | ELEM | 0.070 | AGREE-ELEM |
| ddi-nested-nested_7-ii-inst | ddi-nested_radicals | `(2^2*x^2+3*x+5)/Sqrt[2*x+Sqrt[2^2*x^2+3*x+5]]` | elem | ELEM (Radical) | 0.151 | ELEM | 0.070 | AGREE-ELEM |
| ddi-nested-nested_7-iii-inst | ddi-nested_radicals | `Sqrt[2^2*x^2+3*x+5]/Sqrt[2*x+Sqrt[2^2*x^2+3*x+5]]` | elem | ELEM (Radical) | 0.131 | ELEM | 0.080 | AGREE-ELEM |
| ddi-nested-nested_7-iv-inst | ddi-nested_radicals | `(2*x^2-3*x-5)/Sqrt[2*x+Sqrt[2^2*x^2+3*x+5]]` | elem | ELEM (Radical) | 0.158 | ELEM | 0.070 | AGREE-ELEM |
| ddi-nested-nested_7-v-inst | ddi-nested_radicals | `Sqrt[2^2*x^2+3*x+5]/(x^2*Sqrt[-2*x+Sqrt[2^2*x^2+3*x+5]])` | elem | ELEM (Radical) | 0.223 | ELEM | 0.120 | AGREE-ELEM |
| ddi-nested-nested_8-i-inst | ddi-nested_radicals | `Sqrt[7+3*Sqrt[x]+Sqrt[2*Sqrt[x]+3^2*x+5]]/x` | elem | ELEM (Radical) | 0.132 | ELEM | 0.100 | AGREE-ELEM |
| ddi-nested-nested_8-ii-inst | ddi-nested_radicals | `Sqrt[7+3*Sqrt[x]+Sqrt[2*Sqrt[x]+3^2*x+5]]` | elem | ELEM (Radical) | 0.128 | ELEM | 0.080 | AGREE-ELEM |
| ddi-nested-nested_9-i-inst | ddi-nested_radicals | `1/(-2*x+Sqrt[2^2*x^2+3*x+5])^(1/4)` | elem | ELEM (Radical) | 2.846 | ELEM | 0.090 | AGREE-ELEM |
| ddi-nested-nested_9-ii-inst | ddi-nested_radicals | `1/(-2*x+Sqrt[2^2*x^2+3*x+5])^(3/4)` | elem | ELEM (Radical) | 0.156 | ELEM | 0.090 | AGREE-ELEM |
| ddi-nested-nested_9-iii-inst | ddi-nested_radicals | `(-2*x+Sqrt[2^2*x^2+3*x+5])^(1/4)/(3*x+5)` | elem | ELEM (Radical) | 0.222 | ELEM | 0.110 | AGREE-ELEM |
| ddi-nested-nested_9-iv-inst | ddi-nested_radicals | `1/(-2*x+Sqrt[2^2*x^2+3*x+5])^(5/6)` | elem | ELEM (Radical) | 0.208 | ELEM | 0.100 | AGREE-ELEM |
| ddi-nested-nested_9-v-inst | ddi-nested_radicals | `x/(-2*x+Sqrt[2^2*x^2+3*x+5])^(1/8)` | elem | ELEM (Radical) | 3.570 | ELEM | 0.120 | AGREE-ELEM |
| ddi-nested-nested_10-i-inst | ddi-nested_radicals | `Sqrt[2^2*x^2+3]/Sqrt[2*x^2+x*Sqrt[2^2*x^2+3]]` | elem | ELEM (Radical) | 0.105 | TIMEOUT | 60.021 | MATHILDA-ONLY |
| ddi-nested-nested_10-ii-inst | ddi-nested_radicals | `Sqrt[2^2*x^2+3]*Sqrt[2*x^2+x*Sqrt[2^2*x^2+3]]/x` | elem | ELEM (Radical) | 0.069 | ELEM | 0.220 | AGREE-ELEM |
| ddi-nested-nested_10-iii-inst | ddi-nested_radicals | `x^2/(Sqrt[2^2*x^2+3]*Sqrt[-2*x^2+x*Sqrt[2^2*x^2+3]])` | elem | ELEM (Radical) | 0.123 | TIMEOUT | 60.025 | MATHILDA-ONLY |
| ddi-nested-nested_10-iv-inst | ddi-nested_radicals | `Sqrt[-2*x^2+x*Sqrt[2^2*x^2+3]]/(2^2*x^2+3*x)` | elem | ELEM (Radical) | 0.272 | TIMEOUT | 60.029 | MATHILDA-ONLY |
| ddi-nested-nested_10-v-inst | ddi-nested_radicals | `(2^2*x^2-3)^2/((2^2*x^2+3)^2*Sqrt[2*x^2+x*Sqrt[2^2*x^2+3]])` | elem | ELEM (Radical) | 0.125 | ELEM | 7.450 | AGREE-ELEM |
| ddi-nested-nested_11-i | ddi-nested_radicals | `Sqrt[x^2+Sqrt[x^4+1]]/((x+1)^2*Sqrt[x^4+1])` | elem | ELEM (General) | 6.952 | TIMEOUT | 60.041 | MATHILDA-ONLY |
| ddi-nested-nested_11-ii-inst | ddi-nested_radicals | `Sqrt[2*x^2+Sqrt[2^2*x^4+3]]/((5*x+7)^2*Sqrt[2^2*x^4+3])` | elem | ELEM (General) | 20.447 | TIMEOUT | 60.044 | MATHILDA-ONLY |
| ddi-nested-nested_11-iii-inst | ddi-nested_radicals | `Sqrt[2*x^2+Sqrt[2^2*x^4+3]]` | elem | ELEM (Radical) | 0.144 | ELEM | 0.640 | AGREE-ELEM |
| ddi-nested-nested_11-iv-inst | ddi-nested_radicals | `(2^2*x^4+3)^2/((2^2*x^4-3)^2*Sqrt[2*x^2+Sqrt[2^2*x^4+3]])` | elem | ELEM (Radical) | 0.945 | TIMEOUT | 60.041 | MATHILDA-ONLY |
| ddi-nested-nested_11-v-inst | ddi-nested_radicals | `(x^4-3)/((x^4+3)*Sqrt[2^2*x^4-3]*Sqrt[2*x^2+Sqrt[2^2*x^4-3]])` | elem | ELEM (Radical) | 0.450 | TIMEOUT | 60.042 | MATHILDA-ONLY |
| ddi-nested-nested_12-i-inst | ddi-nested_radicals | `Sqrt[2^2*x^2+3]/(2*x-Sqrt[2^2*x^2+3])^(1/3)` | elem | ELEM (Radical) | 0.068 | ELEM | 0.060 | AGREE-ELEM |
| ddi-nested-nested_12-ii-inst | ddi-nested_radicals | `(2*x-Sqrt[2^2*x^2+3])^(1/3)/(x*Sqrt[2^2*x^2+3])` | elem | ELEM (Radical) | 0.125 | ELEM | 0.070 | AGREE-ELEM |
| ddi-nested-nested_12-iii-inst | ddi-nested_radicals | `(2*x-Sqrt[2^2*x^2+3])^(1/3)/((2^2*x^2+3)^2*Sqrt[2^2*x^2+3])` | elem | ELEM (Radical) | 0.150 | ELEM | 0.110 | AGREE-ELEM |
| ddi-nested-nested_12-iv-inst | ddi-nested_radicals | `(2^2*x^2-3)/((2^2*x^2+3)*(2*x-Sqrt[2^2*x^2+3])^(1/3))` | elem | ELEM (Radical) | 0.128 | ELEM | 0.070 | AGREE-ELEM |
| ddi-nested-nested_13-i-inst | ddi-nested_radicals | `x*Sqrt[2*x^2-3]/Sqrt[(5*x*Sqrt[2*x^2-3]-2*x^2+3)]` | elem | ELEM (General) | 3.308 | TIMEOUT | 60.027 | MATHILDA-ONLY |
| ddi-nested-nested_13-ii-inst | ddi-nested_radicals | `(5*x*Sqrt[2*x^2-3]-2*x^2+3)^(3/2)/(x*Sqrt[2*x^2-3])` | elem | ELEM (General) | 16.753 | TIMEOUT | 60.023 | MATHILDA-ONLY |
| ddi-nested-nested_13-iii-inst | ddi-nested_radicals | `Sqrt[(5*x*Sqrt[2*x^2-3]-2*x^2+3)]/(5*x*Sqrt[2*x^2-3]-2*x^2)` | elem | ELEM (General) | 27.572 | TIMEOUT | 60.045 | MATHILDA-ONLY |
| ddi-nested-nested_13-iv-inst | ddi-nested_radicals | `(5*x*Sqrt[2*x^2-3]+3)/(5*x*Sqrt[2*x^2-3]-2*x^2+3)^(5/2)` | elem | ELEM (General) | 0.140 | ELEM | 0.090 | AGREE-ELEM |
| ddi-nested-nested_13-v-inst | ddi-nested_radicals | `(5*x*Sqrt[2*x^2-3]-2*x^2+3)^(3/2)` | elem | ELEM (General) | 3.244 | TIMEOUT | 60.023 | MATHILDA-ONLY |
| ddi-nested-nested_14-i-inst | ddi-nested_radicals | `Sqrt[Sqrt[2*x^2+3^2]+3]` | elem | ELEM (Radical) | 0.071 | ELEM | 0.100 | AGREE-ELEM |
| ddi-nested-nested_14-ii-inst | ddi-nested_radicals | `Sqrt[Sqrt[2*x^2+3^2]+3]/Sqrt[2*x^2+3^2]` | elem | ELEM (Radical) | 0.052 | ELEM | 0.100 | AGREE-ELEM |
| ddi-nested-nested_14-iii-inst | ddi-nested_radicals | `Sqrt[Sqrt[2*x^2+3^2]+3]/(x^2*Sqrt[2*x^2+3^2])` | elem | ELEM (Radical) | 0.101 | TIMEOUT | 60.029 | MATHILDA-ONLY |
| ddi-nested-nested_14-iv-inst | ddi-nested_radicals | `Sqrt[Sqrt[2*x^2+3^2]+3]/((2*x^2-3)*Sqrt[2*x^2+3^2])` | elem | ELEM (Radical) | 0.230 | TIMEOUT | 60.024 | MATHILDA-ONLY |
| ddi-nested-nested_14-v-inst | ddi-nested_radicals | `(2*x^2+3)^2*Sqrt[2*x^2+3^2]/((2*x^2-3)^2*Sqrt[Sqrt[2*x^2+3^2]+3])` | elem | ELEM (Radical) | 0.799 | TIMEOUT | 60.050 | MATHILDA-ONLY |
| ddi-nested-nested_15-i-inst | ddi-nested_radicals | `Sqrt[Sqrt[2^2*x^2+3]+2*x]` | elem | ELEM (Radical) | 0.053 | ELEM | 0.060 | AGREE-ELEM |
| ddi-nested-nested_15-ii-inst | ddi-nested_radicals | `x^2*Sqrt[Sqrt[2^2*x^2+3]+2*x]` | elem | ELEM (Radical) | 0.070 | ELEM | 0.060 | AGREE-ELEM |
| ddi-nested-nested_15-iii-inst | ddi-nested_radicals | `1/(x^2*Sqrt[Sqrt[2^2*x^2+3]+2*x])` | elem | ELEM (Radical) | 0.082 | ELEM | 0.090 | AGREE-ELEM |
| ddi-nested-nested_15-iv-inst | ddi-nested_radicals | `(2^2*x^2+3)^(3/2)/(x*(Sqrt[2^2*x^2+3]+2*x)^(3/2))` | elem | ELEM (Radical) | 0.095 | ELEM | 0.100 | AGREE-ELEM |
| ddi-nested-nested_15-v-inst | ddi-nested_radicals | `x^2/((2^2*x^2+3)^(3/2)*(Sqrt[2^2*x^2+3]+2*x)^(3/2))` | elem | ELEM (Radical) | 0.098 | ELEM | 0.100 | AGREE-ELEM |
| ddi-nested-nested_16-i-inst | ddi-nested_radicals | `Sqrt[Sqrt[Sqrt[2^2*x^2+3]+2*x]+5]` | elem | ELEM (Radical) | 0.147 | ELEM | 0.070 | AGREE-ELEM |
| ddi-nested-nested_16-ii-inst | ddi-nested_radicals | `Sqrt[Sqrt[Sqrt[2^2*x^2+3]+2*x]+5]/(Sqrt[2^2*x^2+3]*Sqrt[Sqrt[2^2*x^2+3]+2*x])` | elem | ELEM (Radical) | 0.103 | ELEM | 0.070 | AGREE-ELEM |
| ddi-nested-nested_16-iii-inst | ddi-nested_radicals | `Sqrt[Sqrt[Sqrt[2^2*x^2+3]+2*x]+5]/Sqrt[Sqrt[2^2*x^2+3]+2*x]` | elem | ELEM (Radical) | 0.141 | ELEM | 0.070 | AGREE-ELEM |
| ddi-nested-nested_17-i | ddi-nested_radicals | `((x^2+1)^(3/2)+x^3)^(1/3)/(x^2*(x^2+1))` | elem | ELEM (Radical) | 0.584 | TIMEOUT | 60.032 | MATHILDA-ONLY |
| ddi-nested-nested_17-ii-inst | ddi-nested_radicals | `(2*(5*x^2+7)^(3/2)+3*x^3)^(1/3)/(x^2*(5*x^2+7))` | elem | TIMEOUT (General) | 60.304 | TIMEOUT | 60.047 | TIMEOUT |
| ddi-nested-nested_17-iii | ddi-nested_radicals | `(2*x^2+1)*(x^3*(x^2+1)^(3/2)+1)^(1/3)/(x*(x^2+1))` | elem | ELEM (Radical) | 0.793 | ERROR | - | MATHILDA-ONLY |
| ddi-nested-nested_17-iv-inst | ddi-nested_radicals | `(2*5*x^2+7)*(2*x^3*(5*x^2+7)^(3/2)+3)^(1/3)/(x*(5*x^2+7))` | elem | TIMEOUT (General) | 60.270 | TIMEOUT | 60.037 | TIMEOUT |
| ddi-nested-nested_17-v | ddi-nested_radicals | `x^2*(5*x^3+2)*Sqrt[x^3+1]/(x^3*(x^3+1)^(3/2)+1)^(1/3)` | elem | ELEM (Radical) | 0.057 | ELEM | 0.870 | AGREE-ELEM |
| ddi-nested-nested_17-vi-inst | ddi-nested_radicals | `x^2*(5*5*x^3+2*7)*Sqrt[5*x^3+7]/(2*x^3*(5*x^3+7)^(3/2)+3)^(1/3)` | elem | ELEM (Radical) | 0.061 | ELEM | 1.910 | AGREE-ELEM |
| ddi-nested-nested_19-i | ddi-nested_radicals | `1/Sqrt[x^4+x^2*Sqrt[x^4+4]]` | elem | ELEM (Radical) | 0.261 | TIMEOUT | 60.024 | MATHILDA-ONLY |
| ddi-nested-nested_19-ii | ddi-nested_radicals | `Sqrt[1/x^4-Sqrt[4*x^4+1]/x^4]` | elem | ELEM (Radical) | 0.243 | TIMEOUT | 60.027 | MATHILDA-ONLY |
| ddi-nested-nested_19-iii | ddi-nested_radicals | `(Sqrt[2]*x^3-Sqrt[2*x^6-1])^(1/3)` | elem | ELEM (Radical) | 0.655 | TIMEOUT | 60.044 | MATHILDA-ONLY |
| ddi-nested-nested_19-iv | ddi-nested_radicals | `(Sqrt[2]/x^3-Sqrt[2-x^6]/x^3)^(1/3)` | elem | ELEM (Radical) | 0.874 | TIMEOUT | 60.038 | MATHILDA-ONLY |
| ddi-nested-nested_19-v | ddi-nested_radicals | `(x^3+Sqrt[x^6-1])^(1/3)` | elem | ELEM (Radical) | 0.152 | TIMEOUT | 60.036 | MATHILDA-ONLY |
| ddi-nested-nested_19-vi | ddi-nested_radicals | `(1/x^3+Sqrt[1/x^6-4])^(1/3)` | elem | TIMEOUT (General) | 60.146 | TIMEOUT | 60.039 | TIMEOUT |
| ddi-nested-nested_19-vii | ddi-nested_radicals | `(1+x^3+Sqrt[x^6+2*x^3])^(1/3)` | elem | ELEM (Radical) | 0.248 | TIMEOUT | 60.042 | MATHILDA-ONLY |
| ddi-nested-nested_19-viii | ddi-nested_radicals | `(1+1/x^3+Sqrt[2*x^3+1]/x^3)^(1/3)` | elem | TIMEOUT (General) | 60.279 | TIMEOUT | 60.041 | TIMEOUT |
| ddi-nested-nested_19-ix | ddi-nested_radicals | `(x^3-Sqrt[x^6+4])^(1/3)` | elem | ELEM (Radical) | 0.668 | TIMEOUT | 60.042 | MATHILDA-ONLY |
| ddi-nested-nested_19-x | ddi-nested_radicals | `(1/x^3-Sqrt[4*x^6+1]/x^3)^(1/3)` | elem | ELEM (Radical) | 0.846 | TIMEOUT | 60.049 | MATHILDA-ONLY |
| ddi-nested-nested_19-xi | ddi-nested_radicals | `(2+1/x^2-Sqrt[8*x^2+1]/x^2)^(1/4)` | elem | ELEM (Radical) | 1.017 | TIMEOUT | 60.045 | MATHILDA-ONLY |
| ddi-nested-nested_19-xii | ddi-nested_radicals | `(1-Sqrt[x^8+8*x^4]/x^4)^(1/4)` | elem | ELEM (Radical) | 0.766 | TIMEOUT | 60.041 | MATHILDA-ONLY |
| ddi-nested-nested_19-xiii | ddi-nested_radicals | `(1+Sqrt[x^8+1]/x^4)^(1/4)` | elem | ELEM (Radical) | 0.250 | TIMEOUT | 60.041 | MATHILDA-ONLY |
| ddi-euler-prob_euler_outrageous_6-i | ddi-euler | `1/((x^4+1)*Sqrt[Sqrt[x^4+1]-x^2])` | elem | ELEM (Radical) | 0.114 | ELEM | 0.920 | AGREE-ELEM |
| ddi-euler-prob_euler_outrageous_6-ii-inst | ddi-euler | `1/((2^2*x^4+3)*Sqrt[Sqrt[2^2*x^4+3]-2*x^2])` | elem | ELEM (Radical) | 0.129 | ELEM | 1.190 | AGREE-ELEM |
| ddi-euler-prob_euler_outrageous_6-iii-n2 | ddi-euler | `1/((x^4+1)*Sqrt[(x^4+1)^(1/2)-x^2])` | elem | ELEM (Radical) | 0.105 | ELEM | 0.910 | AGREE-ELEM |
| ddi-euler-prob_euler_outrageous_6-iii-n3 | ddi-euler | `1/((x^6+1)*Sqrt[(x^6+1)^(1/3)-x^2])` | elem | TIMEOUT (General) | 60.217 | ELEM | 36.690 | FRICAS-ONLY |
| ddi-potpourri-p8-i | ddi-potpourri | `Sqrt[1-x^2]/Sqrt[1-Sqrt[1-x^2]]` |  | ELEM (Radical) | 0.130 | TIMEOUT | 60.024 | MATHILDA-ONLY |
| ddi-potpourri-p8-ii | ddi-potpourri | `Sqrt[-x^2+Sqrt[1-x^4]]/x^2` |  | ELEM (Radical) | 1.378 | TIMEOUT | 60.039 | MATHILDA-ONLY |
| ddi-potpourri-p8-iii | ddi-potpourri | `Sqrt[Sqrt[x^2+1]+1]/(1-x^2)^2` |  | ELEM (Radical) | 0.270 | TIMEOUT | 60.028 | MATHILDA-ONLY |
| ddi-potpourri-p8-iv | ddi-potpourri | `x/((x^2-1)*Sqrt[-x+Sqrt[x^2+1]])` |  | ELEM (Radical) | 0.156 | ELEM | 0.120 | AGREE-ELEM |
| ddi-potpourri-p8-v | ddi-potpourri | `Sqrt[x^2+x*Sqrt[x^2-1]]/(x*Sqrt[x^2-1])` |  | ELEM (Radical) | 0.074 | TIMEOUT | 60.023 | MATHILDA-ONLY |
| ddi-potpourri-p8-vi | ddi-potpourri | `Sqrt[1+Sqrt[x+Sqrt[x^2+1]]]/Sqrt[x^2+1]` |  | ELEM (Radical) | 0.078 | ELEM | 0.070 | AGREE-ELEM |
| ddi-potpourri-p8-vii | ddi-potpourri | `Sqrt[x^4+x^3*Sqrt[x^2-1]]` |  | ELEM (Radical) | 0.137 | TIMEOUT | 60.018 | MATHILDA-ONLY |
| ddi-potpourri-p8-viii | ddi-potpourri | `(1+(x+Sqrt[x^2-1])^(1/4))^(1/6)/Sqrt[x^2-1]` |  | ELEM (Radical) | 0.369 | ELEM | 0.090 | AGREE-ELEM |
| ddi-potpourri-p9-i-inst | ddi-potpourri | `(2+Sqrt[x]+Sqrt[x+2*2*Sqrt[x]])^(1/3)` |  | ELEM (Radical) | 0.130 | ELEM | 0.070 | AGREE-ELEM |
| ddi-potpourri-p9-ii-inst | ddi-potpourri | `Sqrt[5*x^2-x*Sqrt[2*x^2-3*x]]/(x^4*Sqrt[2*x^2-3*x])` |  | ELEM (Radical) | 0.119 | ELEM | 0.060 | AGREE-ELEM |
| ddi-multpw-p1 | ddi-mult_piecewise | `Sqrt[4-(x-1)*(Sqrt[x^2+4]-x)]/Sqrt[x^2+3]` |  | ELEM (Radical) | 0.165 | TIMEOUT | 60.039 | MATHILDA-ONLY |
| ddi-danger-d5 | ddi-danger_zone | `Sqrt[x^2-2-Sqrt[x^4+4]]` |  | ELEM (Radical) | 0.137 | TIMEOUT | 60.029 | MATHILDA-ONLY |

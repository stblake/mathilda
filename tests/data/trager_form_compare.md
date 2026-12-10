# Answer form: Trager vs FriCAS vs Goursat (FriCAS stress corpora)

Generated 2026-12-11 03:59 by `tools/trager_form_compare.py`. Metrics: tools/trager_form_metrics.m (see the tool's docstring). Only verified answers are measured; FriCAS answers are those of the stored stress run.

## Coverage and medians

| system | answered | median leaf | median leafNamed | median fieldMax | mean fieldMax | median log terms | real | rootsum | complex | median time (s) |
|---|---|---|---|---|---|---|---|---|---|---|
| Trager | 313 | 41 | 41 | 1 | 1.58 | 1 | 273 | 37 | 3 | 0.05 |
| Trager0 | 313 | 53 | 53 | 1 | 1.59 | 1 | 273 | 36 | 4 | 0.03 |
| Goursat | 57 | 37 | 37 | 1 | 1.88 | 1 | 45 | 11 | 1 | 0.02 |
| FriCAS | 313 | 53 | 53 | 1 | 2.11 | 1 | 309 | 0 | 4 | - |

## fieldMax distribution

| system | 1 | 2 | 3-4 | 5-8 | 9-16 | 17-64 | >64 |
|---|---|---|---|---|---|---|---|
| Trager | 214 | 59 | 34 | 6 | 0 | 0 | 0 |
| Trager0 | 215 | 57 | 34 | 7 | 0 | 0 | 0 |
| Goursat | 32 | 13 | 11 | 1 | 0 | 0 | 0 |
| FriCAS | 215 | 61 | 13 | 11 | 6 | 5 | 0 |

## Pairwise (cases both answered)

| A vs B | cases | A smaller leaf | B smaller leaf | tie | A smaller fieldMax | B smaller fieldMax | median leaf ratio A/B |
|---|---|---|---|---|---|---|---|
| Trager vs Trager0 | 313 | 144 | 0 | 169 | 3 | 2 | 1 |
| Trager vs Goursat | 57 | 30 | 12 | 15 | 11 | 0 | 0.95 |
| Trager vs FriCAS | 313 | 168 | 67 | 78 | 31 | 15 | 0.96 |
| Trager0 vs Goursat | 57 | 24 | 25 | 8 | 11 | 1 | 1 |
| Trager0 vs FriCAS | 313 | 110 | 152 | 51 | 28 | 13 | 1 |

## Log-part routes

Which construction built the logarithmic part (a case may have several components). Orbit / SymmetrisedOrbit: one Galois orbit at a time over K(gamma); QBasis: Trager's Q-basis over the field of all residues; OrbitFailed: an orbit divisor not shown torsion, the former route followed.

| system | Orbit | SymmetrisedOrbit | QBasis | QuadraticOrbitBasis | OrbitFailed | none |
|---|---|---|---|---|---|---|
| Trager | 40 | 0 | 127 | 0 | 0 | 148 |
| Trager0 | 33 | 0 | 132 | 0 | 0 | 148 |

## Per case

leaf / fieldMax / log terms (Log+ArcTan, RootSum degrees) / presentation; `-` no verified answer.

| id | Trager | Trager0 | Goursat | FriCAS |
|---|---|---|---|---|
| binom-001 | 31 / 1 / 1 / r | 31 / 1 / 1 / r | - | 86 / 1 / 1 / r |
| binom-002 | 18 / 1 / 0 / r | 30 / 1 / 0 / r | 20 / 1 / 0 / r | 20 / 1 / 0 / r |
| binom-004 | 13 / 1 / 0 / r | 13 / 1 / 0 / r | 13 / 1 / 0 / r | 13 / 1 / 0 / r |
| binom-006 | 13 / 1 / 0 / r | 13 / 1 / 0 / r | - | 13 / 1 / 0 / r |
| binom-011 | 25 / 1 / 0 / r | 44 / 1 / 0 / r | - | 25 / 1 / 0 / r |
| binom-012 | 25 / 1 / 0 / r | 44 / 1 / 0 / r | - | 25 / 1 / 0 / r |
| binom-013 | 13 / 1 / 0 / r | 13 / 1 / 0 / r | 13 / 1 / 0 / r | 13 / 1 / 0 / r |
| binom-014 | 13 / 1 / 0 / r | 13 / 1 / 0 / r | - | 13 / 1 / 0 / r |
| binom-016 | 33 / 1 / 1 / r | 33 / 1 / 1 / r | - | 86 / 1 / 1 / r |
| binom-017 | 9 / 1 / 0 / r | 9 / 1 / 0 / r | - | 33 / 1 / 0 / r |
| binom-018 | 13 / 1 / 0 / r | 13 / 1 / 0 / r | 13 / 1 / 0 / r | 13 / 1 / 0 / r |
| binom-022 | 18 / 1 / 0 / r | 30 / 1 / 0 / r | 20 / 1 / 0 / r | 20 / 1 / 0 / r |
| binom-029 | 128 / 2 / 2 / r | 128 / 2 / 2 / r | 103 / 2 / 3 / r | 122 / 2 / 3 / r |
| binom-030 | 18 / 1 / 1 / r | 18 / 1 / 1 / r | - | 20 / 1 / 1 / r |
| binom-031 | 13 / 1 / 0 / r | 13 / 1 / 0 / r | - | 13 / 1 / 0 / r |
| binom-032 | 85 / 1 / 2 / r | 85 / 1 / 2 / r | 35 / 1 / 2 / r | 57 / 1 / 3 / r |
| binom-034 | 20 / 1 / 0 / r | 30 / 1 / 0 / r | - | 20 / 1 / 0 / r |
| binom-036 | 25 / 1 / 0 / r | 44 / 1 / 0 / r | 25 / 1 / 0 / r | 25 / 1 / 0 / r |
| binom-037 | 25 / 1 / 0 / r | 44 / 1 / 0 / r | 25 / 1 / 0 / r | 25 / 1 / 0 / r |
| binom-042 | 18 / 1 / 1 / r | 18 / 1 / 1 / r | - | 20 / 1 / 1 / r |
| binom-045 | 13 / 1 / 0 / r | 13 / 1 / 0 / r | - | 13 / 1 / 0 / r |
| third-001 | 25 / 1 / 1 / r | 25 / 1 / 1 / r | - | 33 / 1 / 2 / r |
| third-002 | 32 / 2 / 1 / r | 32 / 2 / 1 / r | - | 67 / 2 / 1 / r |
| third-003 | 33 / 2 / 1 / r | 33 / 2 / 1 / r | - | 71 / 2 / 1 / r |
| third-004 | 34 / 2 / 1 / r | 34 / 2 / 1 / r | - | 74 / 2 / 1 / r |
| third-005 | 34 / 2 / 1 / r | 34 / 2 / 1 / r | - | 87 / 4 / 1 / r |
| third-006 | 34 / 2 / 1 / r | 34 / 2 / 1 / r | - | 71 / 2 / 1 / r |
| third-007 | 34 / 2 / 1 / r | 34 / 2 / 1 / r | - | 78 / 2 / 1 / r |
| third-008 | 38 / 2 / 1 / r | 38 / 2 / 1 / r | - | 88 / 4 / 1 / r |
| third-009 | 35 / 2 / 1 / r | 35 / 2 / 1 / r | - | 81 / 2 / 1 / r |
| third-010 | 36 / 2 / 1 / r | 36 / 2 / 1 / r | - | 94 / 4 / 1 / r |
| third-011 | 25 / 1 / 1 / r | 25 / 1 / 1 / r | 14 / 1 / 1 / r | 31 / 1 / 2 / r |
| third-017 | 25 / 1 / 1 / r | 25 / 1 / 1 / r | 70 / 1 / 3 / r | 31 / 1 / 2 / r |
| third-022 | 14 / 1 / 1 / r | 25 / 1 / 1 / r | 20 / 1 / 1 / r | 14 / 1 / 1 / r |
| third-025 | 28 / 1 / 1 / r | 28 / 1 / 1 / r | 75 / 1 / 3 / r | 47 / 1 / 2 / r |
| ratrad-001 | 9 / 1 / 0 / r | 9 / 1 / 0 / r | 9 / 1 / 0 / r | 9 / 1 / 0 / r |
| ratrad-003 | 75 / 2 / 2 / r | 75 / 2 / 2 / r | - | 225 / 2 / 2 / r |
| ratrad-006 | 113 / 2 / 2 / r | 113 / 2 / 2 / r | 84 / 2 / 3 / r | 102 / 2 / 3 / r |
| ratrad-009 | 23 / 1 / 0 / r | 44 / 1 / 0 / r | - | 25 / 1 / 0 / r |
| ratrad-017 | 47 / 1 / 1 / r | 56 / 1 / 1 / r | 44 / 1 / 1 / r | 138 / 1 / 1 / r |
| ratrad-022 | 9 / 1 / 0 / r | 9 / 1 / 0 / r | - | 9 / 1 / 0 / r |
| ratrad-024 | 16 / 1 / 0 / r | 51 / 1 / 0 / r | - | 26 / 1 / 0 / r |
| ratrad-025 | 74 / 2 / 2 / r | 106 / 2 / 2 / r | - | 74 / 2 / 3 / r |
| ratrad-026 | 26 / 1 / 0 / r | 60 / 1 / 0 / r | - | 31 / 1 / 0 / r |
| ratrad-027 | 26 / 1 / 0 / r | 48 / 1 / 0 / r | - | 26 / 1 / 0 / r |
| ratrad-028 | 23 / 1 / 0 / r | 44 / 1 / 0 / r | - | 25 / 1 / 0 / r |
| ratrad-030 | 16 / 1 / 0 / r | 24 / 1 / 0 / r | - | 16 / 1 / 0 / r |
| ratrad-033 | 38 / 3 / 0 RS3 / r | 42 / 3 / 0 RS3 / r | - | 112 / 6 / 3 / r |
| ratrad-041 | 26 / 1 / 0 / r | 60 / 1 / 0 / r | - | 31 / 1 / 0 / r |
| ratrad-045 | 79 / 2 / 3 / r | 173 / 2 / 2 / r | - | 133 / 2 / 6 / r |
| ratrad-046 | 13 / 1 / 0 / r | 27 / 1 / 0 / r | 13 / 1 / 0 / r | 13 / 1 / 0 / r |
| ratrad-047 | 39 / 4 / 0 RS4 / r | 39 / 4 / 0 RS4 / r | - | 101 / 4 / 3 / r |
| cheb-001 | 13 / 1 / 0 / r | 30 / 1 / 0 / r | 20 / 1 / 0 / r | 20 / 1 / 0 / r |
| cheb-007 | 53 / 2 / 1 / r | 53 / 2 / 1 / r | 46 / 2 / 1 / r | 60 / 2 / 1 / r |
| cheb-009 | 15 / 1 / 0 / r | 15 / 1 / 0 / r | 15 / 1 / 0 / r | 15 / 1 / 0 / r |
| cheb-010 | 23 / 1 / 0 / r | 44 / 1 / 0 / r | - | 25 / 1 / 0 / r |
| cheb-011 | 14 / 1 / 0 / r | 14 / 1 / 0 / r | 14 / 1 / 0 / r | 14 / 1 / 0 / r |
| cheb-013 | 37 / 1 / 1 / r | 37 / 1 / 1 / r | 83 / 1 / 3 / r | 42 / 1 / 2 / r |
| cheb-014 | 63 / 3 / 0 RS3 / r | 330 / 6 / 2 / c | 62 / 3 / 0 RS3 / r | 172 / 6 / 3 / r |
| cheb-015 | 27 / 1 / 0 / r | 50 / 1 / 0 / r | 27 / 1 / 0 / r | 27 / 1 / 0 / r |
| cheb-016 | 25 / 1 / 0 / r | 58 / 1 / 0 / r | - | 30 / 1 / 0 / r |
| cheb-017 | 20 / 1 / 0 / r | 34 / 1 / 0 / r | - | 22 / 1 / 0 / r |
| cheb-020 | 92 / 2 / 2 / r | 128 / 2 / 2 / r | - | 92 / 2 / 3 / r |
| cheb-025 | 15 / 1 / 0 / r | 15 / 1 / 0 / r | - | 15 / 1 / 0 / r |
| cheb-027 | 41 / 3 / 0 RS3 / r | 49 / 3 / 0 RS3 / r | 162 / 6 / 0 RS3,6,6 / r | 108 / 6 / 3 / r |
| cheb-029 | 30 / 1 / 0 / r | 63 / 1 / 0 / r | - | 30 / 1 / 0 / r |
| cheb-031 | 53 / 2 / 1 / r | 53 / 2 / 1 / r | - | 54 / 2 / 1 / r |
| cheb-032 | 22 / 1 / 0 / r | 34 / 1 / 0 / r | - | 22 / 1 / 0 / r |
| cheb-034 | 27 / 1 / 0 / r | 82 / 1 / 0 / r | - | 37 / 1 / 0 / r |
| cheb-036 | 22 / 1 / 0 / r | 34 / 1 / 0 / r | 22 / 1 / 0 / r | 22 / 1 / 0 / r |
| cheb-037 | 22 / 1 / 0 / r | 34 / 1 / 0 / r | 22 / 1 / 0 / r | 22 / 1 / 0 / r |
| cheb-038 | 50 / 1 / 1 / r | 59 / 1 / 1 / r | 52 / 2 / 1 / r | 48 / 1 / 1 / r |
| goursat-001 | 24 / 2 / 1 / r | 24 / 2 / 1 / r | 32 / 2 / 1 / r | 24 / 2 / 1 / r |
| goursat-002 | 33 / 2 / 1 / r | 33 / 2 / 1 / r | 121 / 2 / 2 / r | 50 / 2 / 1 / r |
| goursat-003 | 76 / 1 / 1 / r | 76 / 1 / 1 / r | 1272 / 4 / 7 / c | 76 / 1 / 1 / r |
| goursat-005 | 15 / 1 / 1 / r | 15 / 1 / 1 / r | 26 / 1 / 1 / r | 15 / 1 / 1 / r |
| goursat-006 | 111 / 2 / 2 / r | 111 / 2 / 2 / r | 87 / 2 / 3 / r | 104 / 2 / 3 / r |
| goursat-010 | 85 / 1 / 2 / r | 85 / 1 / 2 / r | 35 / 1 / 2 / r | 57 / 1 / 3 / r |
| goursat-011 | 85 / 1 / 2 / r | 85 / 1 / 2 / r | 37 / 1 / 2 / r | 57 / 1 / 3 / r |
| goursat-012 | 29 / 1 / 2 / r | 77 / 1 / 2 / r | 29 / 1 / 2 / r | 43 / 1 / 3 / r |
| goursat-016 | 39 / 2 / 1 / r | 39 / 2 / 1 / r | 41 / 2 / 1 / r | 87 / 2 / 1 / r |
| goursat-017 | 41 / 1 / 1 / r | 41 / 1 / 1 / r | - | 60 / 1 / 1 / r |
| goursat-019 | 12 / 1 / 0 / r | 12 / 1 / 0 / r | - | 12 / 1 / 0 / r |
| goursat-022 | 17 / 1 / 1 / r | 24 / 1 / 1 / r | 19 / 1 / 1 / r | 22 / 1 / 1 / r |
| goursat-023 | 17 / 1 / 1 / r | 17 / 1 / 1 / r | 23 / 1 / 1 / r | 17 / 1 / 1 / r |
| recip-001 | 24 / 2 / 1 / r | 24 / 2 / 1 / r | 32 / 2 / 1 / r | 24 / 2 / 1 / r |
| recip-002 | 16 / 1 / 1 / r | 16 / 1 / 1 / r | 26 / 1 / 1 / r | 21 / 1 / 1 / r |
| recip-003 | 41 / 2 / 1 / r | 41 / 2 / 1 / r | 34 / 2 / 1 / r | 81 / 2 / 1 / r |
| recip-004 | 48 / 2 / 1 / r | 48 / 2 / 1 / r | 45 / 2 / 1 / r | 88 / 4 / 1 / r |
| recip-005 | 45 / 2 / 1 / r | 45 / 2 / 1 / r | 219 / 4 / 2 RS4 / r | 81 / 2 / 1 / r |
| recip-006 | 38 / 2 / 1 / r | 38 / 2 / 1 / r | 38 / 2 / 1 / r | 57 / 2 / 1 / r |
| recip-007 | 46 / 2 / 1 / r | 46 / 2 / 1 / r | 219 / 4 / 2 RS4 / r | 81 / 2 / 1 / r |
| recip-008 | 41 / 2 / 1 / r | 41 / 2 / 1 / r | 131 / 4 / 0 RS4,4 / r | 76 / 2 / 1 / r |
| recip-009 | 48 / 2 / 1 / r | 48 / 2 / 1 / r | 139 / 4 / 0 RS4,4 / r | 81 / 2 / 1 / r |
| recip-010 | 50 / 2 / 1 / r | 50 / 2 / 1 / r | 141 / 4 / 0 RS4,4 / r | 88 / 4 / 1 / r |
| recip-011 | 45 / 2 / 1 / r | 45 / 2 / 1 / r | 141 / 4 / 0 RS4,4 / r | 81 / 2 / 1 / r |
| evensub-001 | 44 / 2 / 1 / r | 44 / 2 / 1 / r | 201 / 4 / 2 RS4 / r | 98 / 2 / 1 / r |
| evensub-002 | 57 / 2 / 2 / r | 57 / 2 / 2 / r | 232 / 4 / 4 RS5 / r | 113 / 2 / 2 / r |
| evensub-003 | 28 / 1 / 1 / r | 28 / 1 / 1 / r | 57 / 1 / 2 / r | 28 / 1 / 1 / r |
| evensub-004 | 37 / 1 / 2 / r | 37 / 1 / 2 / r | 63 / 1 / 3 / r | 46 / 1 / 2 / r |
| evensub-005 | 75 / 4 / 0 RS4 / r | 81 / 4 / 0 RS4 / r | 130 / 4 / 2 RS4 / r | 320 / 2 / 4 / r |
| evensub-006 | 70 / 2 / 2 / r | 70 / 2 / 2 / r | 75 / 2 / 2 / r | 148 / 4 / 2 / r |
| hyper-001 | 9 / 1 / 0 / r | 9 / 1 / 0 / r | - | 9 / 1 / 0 / r |
| hyper-002 | 14 / 1 / 0 / r | 24 / 1 / 0 / r | - | 16 / 1 / 0 / r |
| hyper-003 | 18 / 1 / 1 / r | 18 / 1 / 1 / r | - | 20 / 1 / 1 / r |
| hyper-004 | 33 / 1 / 1 / r | 33 / 1 / 1 / r | - | 82 / 1 / 1 / r |
| super-010 | 13 / 1 / 0 / r | 13 / 1 / 0 / r | 13 / 1 / 0 / r | 13 / 1 / 0 / r |
| ratradicand-001 | 38 / 1 / 1 / r | 38 / 1 / 1 / r | - | 52 / 1 / 2 / r |
| ratradicand-002 | 133 / 2 / 2 / r | 146 / 2 / 2 / r | - | 125 / 2 / 3 / r |
| ratradicand-003 | 23 / 1 / 1 / r | 23 / 1 / 1 / r | - | 31 / 1 / 2 / r |
| ratradicand-004 | 77 / 4 / 0 RS4 / r | 97 / 4 / 0 RS4 / r | - | 279 / 2 / 4 / r |
| ratradicand-005 | 55 / 1 / 1 / r | 72 / 1 / 1 / r | - | 65 / 1 / 2 / r |
| ratradicand-007 | 109 / 3 / 2 RS3 / r | 124 / 3 / 3 RS3 / r | - | 246 / 9 / 6 / r |
| ratradicand-008 | 99 / 4 / 1 RS4 / r | 133 / 4 / 1 RS4 / r | - | 3334 / 24+ / 5 / c |
| ratradicand-009 | 79 / 6 / 0 RS6 / r | 127 / 6 / 0 RS6 / r | - | 364 / 12 / 6 / r |
| ratradicand-013 | 57 / 1 / 2 / r | 83 / 1 / 2 / r | - | 76 / 1 / 3 / r |
| ratradicand-014 | 128 / 4 / 2 RS4 / r | 143 / 4 / 3 RS4 / r | - | 361 / 8 / 7 / r |
| ratradicand-016 | 62 / 2 / 2 / r | 62 / 2 / 2 / r | - | 75 / 2 / 3 / r |
| ratradicand-018 | 68 / 2 / 2 / r | 172 / 4 / 2 / c | - | 87 / 4 / 2 / r |
| deriv-alg-01 | 23 / 1 / 0 / r | 40 / 1 / 0 / r | - | 24 / 1 / 0 / r |
| deriv-alg-02 | 47 / 1 / 0 / r | 92 / 1 / 0 / r | - | 47 / 1 / 0 / r |
| deriv-alg-03 | 29 / 1 / 0 / r | 29 / 1 / 0 / r | - | 29 / 1 / 0 / r |
| deriv-alg-04 | 19 / 1 / 0 / r | 19 / 1 / 0 / r | - | 19 / 1 / 0 / r |
| deriv-alg-05 | 34 / 1 / 0 / r | 80 / 1 / 0 / r | - | 34 / 1 / 0 / r |
| deriv-alg-06 | 30 / 1 / 0 / r | 73 / 1 / 0 / r | - | 30 / 1 / 0 / r |
| deriv-alg-07 | 18 / 1 / 0 / r | 21 / 1 / 0 / r | - | 21 / 1 / 0 / r |
| deriv-alg-08 | 25 / 1 / 0 / r | 44 / 1 / 0 / r | - | 25 / 1 / 0 / r |
| deriv-alg-09 | 42 / 1 / 0 / r | 62 / 1 / 0 / r | - | 42 / 1 / 0 / r |
| deriv-alg-10 | 23 / 1 / 0 / r | 23 / 1 / 0 / r | - | 23 / 1 / 0 / r |
| deriv-alg-11 | 28 / 1 / 0 / r | 28 / 1 / 0 / r | - | 28 / 1 / 0 / r |
| deriv-alg-12 | 35 / 1 / 0 / r | 83 / 1 / 0 / r | - | 35 / 1 / 0 / r |
| deriv-alg-13 | 19 / 1 / 0 / r | 44 / 1 / 0 / r | - | 22 / 1 / 0 / r |
| deriv-alg-14 | 25 / 1 / 0 / r | 25 / 1 / 0 / r | - | 25 / 1 / 0 / r |
| deriv-alg-15 | 31 / 1 / 0 / r | 76 / 1 / 0 / r | - | 31 / 1 / 0 / r |
| deriv-alg-16 | 23 / 1 / 0 / r | 45 / 1 / 0 / r | - | 109 / 1 / 0 / r |
| deriv-alg-17 | 24 / 1 / 0 / r | 38 / 1 / 0 / r | - | 24 / 1 / 0 / r |
| deriv-alg-18 | 57 / 1 / 0 / r | 104 / 1 / 0 / r | - | 57 / 1 / 0 / r |
| deriv-alg-19 | 22 / 1 / 0 / r | 22 / 1 / 0 / r | - | 22 / 1 / 0 / r |
| deriv-alg-20 | 16 / 1 / 0 / r | 16 / 1 / 0 / r | - | 16 / 1 / 0 / r |
| deriv-log-01 | 99 / 1 / 1 / r | 99 / 1 / 1 / r | - | 99 / 1 / 1 / r |
| deriv-log-02 | 100 / 1 / 1 / r | 100 / 1 / 1 / r | - | 100 / 1 / 1 / r |
| deriv-log-03 | 84 / 1 / 1 / r | 84 / 1 / 1 / r | - | 89 / 1 / 1 / r |
| deriv-log-04 | 97 / 1 / 1 / r | 97 / 1 / 1 / r | - | 97 / 1 / 1 / r |
| deriv-log-05 | 133 / 1 / 1 / r | 133 / 1 / 1 / r | - | 139 / 1 / 1 / r |
| deriv-log-06 | 26 / 1 / 1 / r | 52 / 1 / 1 / r | - | 83 / 1 / 1 / r |
| deriv-log-07 | 108 / 1 / 1 / r | 108 / 1 / 1 / r | - | 110 / 1 / 1 / r |
| deriv-log-08 | 118 / 1 / 1 / r | 118 / 1 / 1 / r | - | 126 / 1 / 1 / r |
| deriv-log-09 | 63 / 1 / 1 / r | 63 / 1 / 1 / r | - | 63 / 1 / 1 / r |
| deriv-log-10 | 60 / 1 / 1 / r | 60 / 1 / 1 / r | - | 60 / 1 / 1 / r |
| deriv-log-11 | 72 / 1 / 1 / r | 72 / 1 / 1 / r | - | 74 / 1 / 1 / r |
| deriv-log-12 | 47 / 1 / 1 / r | 47 / 1 / 1 / r | - | 53 / 1 / 1 / r |
| deriv-log-13 | 134 / 1 / 1 / r | 134 / 1 / 1 / r | - | 136 / 1 / 1 / r |
| deriv-log-14 | 88 / 1 / 1 / r | 88 / 1 / 1 / r | - | 88 / 1 / 1 / r |
| deriv-log-15 | 102 / 1 / 1 / r | 102 / 1 / 1 / r | - | 106 / 1 / 1 / r |
| deriv-log-16 | 101 / 1 / 1 / r | 101 / 1 / 1 / r | - | 101 / 1 / 1 / r |
| deriv-log-17 | 60 / 1 / 1 / r | 60 / 1 / 1 / r | - | 60 / 1 / 1 / r |
| deriv-log-18 | 78 / 1 / 1 / r | 78 / 1 / 1 / r | - | 78 / 1 / 1 / r |
| deriv-log-19 | 116 / 1 / 1 / r | 116 / 1 / 1 / r | - | 122 / 1 / 1 / r |
| deriv-log-20 | 92 / 1 / 1 / r | 92 / 1 / 1 / r | - | 98 / 1 / 1 / r |
| deriv-log-21 | 93 / 1 / 1 / r | 93 / 1 / 1 / r | - | 96 / 1 / 1 / r |
| deriv-log-22 | 55 / 1 / 1 / r | 74 / 1 / 1 / r | - | 102 / 1 / 1 / r |
| deriv-log-23 | 117 / 1 / 1 / r | 117 / 1 / 1 / r | - | 117 / 1 / 1 / r |
| deriv-log-24 | 110 / 1 / 1 / r | 110 / 1 / 1 / r | - | 110 / 1 / 1 / r |
| deriv-log-25 | 132 / 1 / 1 / r | 132 / 1 / 1 / r | - | 134 / 1 / 1 / r |
| random-001 | 56 / 2 / 2 / r | 280 / 4 / 2 / r | - | 98 / 4 / 2 / r |
| random-008 | 28 / 1 / 1 / r | 28 / 1 / 1 / r | - | 25 / 1 / 1 / r |
| random-009 | 33 / 4 / 0 RS4 / r | 41 / 4 / 0 RS4 / r | - | 164 / 2 / 4 / r |
| random-016 | 9 / 1 / 0 / r | 9 / 1 / 0 / r | - | 9 / 1 / 0 / r |
| random-017 | 11 / 1 / 0 / r | 24 / 1 / 0 / r | - | 16 / 1 / 0 / r |
| random-018 | 12 / 1 / 0 / r | 12 / 1 / 0 / r | - | 12 / 1 / 0 / r |
| random-021 | 9 / 1 / 0 / r | 9 / 1 / 0 / r | - | 9 / 1 / 0 / r |
| random-024 | 26 / 1 / 0 / r | 48 / 1 / 0 / r | - | 26 / 1 / 0 / r |
| random-027 | 56 / 6 / 0 RS6 / r | 64 / 6 / 0 RS6 / r | - | 1895 / 12 / 6 / r |
| random-030 | 89 / 4 / 2 RS4 / r | 124 / 4 / 3 RS4 / r | - | 201 / 16 / 5 / r |
| random-031 | 25 / 3 / 0 RS3 / r | 29 / 3 / 0 RS3 / r | - | 82 / 6 / 3 / r |
| random-034 | 16 / 1 / 0 / r | 36 / 1 / 0 / r | - | 21 / 1 / 0 / r |
| random-036 | 103 / 3 / 3 RS3 / r | 115 / 3 / 3 RS3 / r | - | 206 / 12 / 6 / r |
| random-039 | 12 / 1 / 0 / r | 12 / 1 / 0 / r | - | 46 / 1 / 0 / r |
| random-047 | 12 / 1 / 0 / r | 19 / 1 / 0 / r | - | 14 / 1 / 0 / r |
| random-053 | 40 / 5 / 0 RS5 / r | 44 / 5 / 0 RS5 / r | - | 6401 / 20 / 5 / c |
| classic-01 | 34 / 1 / 0 / r | 50 / 1 / 0 / r | - | 38 / 1 / 0 / r |
| classic-02 | 74 / 1 / 2 / r | 97 / 1 / 2 / r | - | 74 / 1 / 3 / r |
| classic-03 | 22 / 1 / 0 / r | 36 / 1 / 0 / r | - | 24 / 1 / 0 / r |
| classic-04 | 43 / 1 / 1 / r | 43 / 1 / 1 / r | - | 46 / 1 / 2 / r |
| classic-05 | 55 / 1 / 1 / r | 78 / 1 / 1 / r | - | 65 / 1 / 1 / r |
| classic-12 | 285 / 2 / 8 / r | 447 / 2 / 9 / r | - | 32 / 1 / 1 / r |
| classic-13 | 38 / 1 / 0 / r | 38 / 1 / 0 / r | - | 25 / 1 / 0 / r |
| classic-15 | 94 / 2 / 3 / r | 126 / 2 / 3 / r | - | 96 / 2 / 4 / r |
| nested-deriv-01 | 151 / 1 / 0 / r | 151 / 1 / 0 / r | - | 42 / 1 / 0 / r |
| nested-deriv-02 | 36 / 1 / 0 / r | 86 / 1 / 0 / r | - | 33 / 1 / 0 / r |
| nested-deriv-03 | 56 / 1 / 0 / r | 56 / 1 / 0 / r | - | 36 / 1 / 0 / r |
| nested-deriv-04 | 17 / 1 / 0 / r | 17 / 1 / 0 / r | - | 17 / 1 / 0 / r |
| nested-deriv-05 | 114 / 1 / 0 / r | 114 / 1 / 0 / r | - | 28 / 1 / 0 / r |
| nested-deriv-06 | 97 / 1 / 0 / r | 97 / 1 / 0 / r | - | 38 / 1 / 0 / r |
| nested-deriv-07 | 36 / 1 / 0 / r | 52 / 1 / 0 / r | - | 27 / 1 / 0 / r |
| nested-deriv-08 | 166 / 1 / 0 / r | 166 / 1 / 0 / r | - | 43 / 1 / 0 / r |
| nested-deriv-09 | 20 / 1 / 0 / r | 36 / 1 / 0 / r | - | 21 / 1 / 0 / r |
| nested-deriv-10 | 41 / 1 / 0 / r | 41 / 1 / 0 / r | - | 28 / 1 / 0 / r |
| nested-deriv-11 | 31 / 1 / 0 / r | 31 / 1 / 0 / r | - | 25 / 1 / 0 / r |
| nested-deriv-12 | 40 / 1 / 0 / r | 74 / 1 / 0 / r | - | 32 / 1 / 0 / r |
| nested-log-01 | 69 / 1 / 1 / r | 142 / 1 / 2 / r | - | 25 / 1 / 1 / r |
| nested-log-02 | 535 / 1 / 3 / r | 579 / 1 / 3 / r | - | 32 / 1 / 1 / r |
| nested-log-07 | 53 / 1 / 1 / r | 147 / 1 / 2 / r | - | 29 / 1 / 1 / r |
| nested-log-08 | 59 / 1 / 1 / r | 110 / 1 / 2 / r | - | 25 / 1 / 1 / r |
| nested-cube-02 | 50 / 1 / 0 / r | 112 / 1 / 0 / r | - | 44 / 1 / 0 / r |
| compositum-deriv-01 | 23 / 1 / 0 / r | 23 / 1 / 0 / r | - | 23 / 1 / 0 / r |
| compositum-deriv-02 | 59 / 1 / 1 / r | 92 / 1 / 2 / r | - | 164 / 1 / 0 / r |
| compositum-deriv-03 | 55 / 2 / 0 / c | 106 / 1 / 2 / r | - | 118 / 1 / 0 / r |
| compositum-deriv-04 | 26 / 1 / 0 / r | 26 / 1 / 0 / r | - | 23 / 1 / 0 / r |
| compositum-deriv-05 | 56 / 1 / 0 / r | 56 / 1 / 0 / r | - | 40 / 1 / 0 / r |
| compositum-deriv-06 | 28 / 1 / 0 / r | 28 / 1 / 0 / r | - | 79 / 1 / 0 / r |
| compositum-deriv-07 | 19 / 1 / 0 / r | 19 / 1 / 0 / r | - | 19 / 1 / 0 / r |
| compositum-deriv-08 | 83 / 1 / 0 / r | 83 / 1 / 0 / r | - | 42 / 1 / 0 / r |
| compositum-deriv-09 | 35 / 1 / 0 / r | 35 / 1 / 0 / r | - | 81 / 1 / 0 / r |
| compositum-deriv-10 | 49 / 1 / 0 / r | 49 / 1 / 0 / r | - | 27 / 1 / 0 / r |
| compositum-log-07 | 3693 / 4 / 7 RS2,2 / c | 3929 / 4 / 10 / c | - | 20 / 1 / 1 / r |
| compositum-random-03 | 46 / 1 / 0 / r | 91 / 1 / 0 / r | - | 51 / 1 / 0 / r |
| compositum-random-07 | 60 / 1 / 1 / r | 71 / 1 / 1 / r | - | 93 / 2 / 2 / c |
| compositum-random-11 | 79 / 1 / 1 / r | 138 / 1 / 1 / r | - | 116 / 2 / 2 / c |
| curve01-alg | 12 / 1 / 0 / r | 12 / 1 / 0 / r | - | 12 / 1 / 0 / r |
| curve01-log | 18 / 1 / 1 / r | 18 / 1 / 1 / r | - | 14 / 1 / 1 / r |
| curve01-mix | 30 / 1 / 1 / r | 30 / 1 / 1 / r | - | 26 / 1 / 1 / r |
| curve01-rand1 | 39 / 1 / 0 / r | 39 / 1 / 0 / r | - | 34 / 1 / 0 / r |
| curve01-holo | 1 / 1 / 0 / r | 1 / 1 / 0 / r | - | 1 / 1 / 0 / r |
| curve02-alg | 5 / 1 / 0 / r | 5 / 1 / 0 / r | - | 5 / 1 / 0 / r |
| curve02-log | 19 / 1 / 1 / r | 19 / 1 / 1 / r | - | 79 / 1 / 1 / r |
| curve02-mix | 26 / 1 / 1 / r | 26 / 1 / 1 / r | - | 87 / 1 / 1 / r |
| curve02-holo | 140 / 4 / 2 / c | 140 / 4 / 2 / c | - | 73 / 2 / 2 / r |
| curve03-alg | 6 / 1 / 0 / r | 6 / 1 / 0 / r | - | 6 / 1 / 0 / r |
| curve03-log | 51 / 1 / 1 / r | 51 / 1 / 1 / r | - | 23 / 1 / 1 / r |
| curve03-mix | 58 / 1 / 1 / r | 58 / 1 / 1 / r | - | 29 / 1 / 1 / r |
| curve03-rand1 | 148 / 3 / 2 RS3 / r | 148 / 3 / 2 RS3 / r | - | 495 / 24+ / 0 / r |
| curve03-rand2 | 124 / 3 / 1 RS2,3 / r | 124 / 3 / 1 RS2,3 / r | - | 302 / 6+ / 0 / r |
| curve03-holo | 8 / 1 / 0 / r | 8 / 1 / 0 / r | - | 2 / 1 / 0 / r |
| curve04-alg | 13 / 1 / 0 / r | 13 / 1 / 0 / r | - | 118 / 1 / 0 / r |
| curve04-log | 108 / 1 / 1 / r | 108 / 1 / 1 / r | - | 57 / 1 / 2 / r |
| curve04-mix | 122 / 1 / 1 / r | 122 / 1 / 1 / r | - | 256 / 1 / 2 / r |
| curve04-rand2 | 194 / 4 / 0 RS2,4 / r | 194 / 4 / 0 RS2,4 / r | - | 197 / 2 / 4 / r |
| curve04-holo | 19 / 1 / 1 / r | 19 / 1 / 1 / r | - | 16 / 1 / 1 / r |
| curve05-alg | 10 / 1 / 0 / r | 10 / 1 / 0 / r | - | 9 / 1 / 0 / r |
| curve05-log | 13 / 1 / 1 / r | 13 / 1 / 1 / r | - | 9 / 1 / 1 / r |
| curve05-mix | 26 / 1 / 1 / r | 26 / 1 / 1 / r | - | 22 / 1 / 1 / r |
| curve05-rand1 | 20 / 1 / 1 / r | 20 / 1 / 1 / r | - | 17 / 1 / 1 / r |
| curve06-alg | 14 / 1 / 0 / r | 14 / 1 / 0 / r | - | 13 / 1 / 0 / r |
| curve06-log | 74 / 1 / 1 / r | 74 / 1 / 1 / r | - | 215 / 1 / 1 / r |
| curve06-mix | 89 / 1 / 1 / r | 89 / 1 / 1 / r | - | 230 / 1 / 1 / r |
| curve07-alg | 5 / 1 / 0 / r | 5 / 1 / 0 / r | - | 5 / 1 / 0 / r |
| curve07-log | 85 / 1 / 1 / r | 85 / 1 / 1 / r | - | 215 / 1 / 1 / r |
| curve07-mix | 91 / 1 / 1 / r | 91 / 1 / 1 / r | - | 223 / 1 / 1 / r |
| curve08-alg | 10 / 1 / 0 / r | 10 / 1 / 0 / r | - | 9 / 1 / 0 / r |
| curve09-alg | 9 / 1 / 0 / r | 9 / 1 / 0 / r | - | 11 / 1 / 0 / r |
| curve10-alg | 9 / 1 / 0 / r | 9 / 1 / 0 / r | - | 13 / 1 / 0 / r |
| curve11-alg | 9 / 1 / 0 / r | 9 / 1 / 0 / r | - | 13 / 1 / 0 / r |
| curve12-alg | 13 / 1 / 0 / r | 13 / 1 / 0 / r | - | 12 / 1 / 0 / r |
| ddi-chebychev-chebychev_3-i-inst | 50 / 1 / 0 / r | 116 / 1 / 0 / r | - | 50 / 1 / 0 / r |
| ddi-chebychev-chebychev_3-x-inst | 96 / 2 / 1 / r | 173 / 2 / 1 / r | - | 114 / 2 / 1 / r |
| ddi-inverse_function-intro-1 | 144 / 2 / 2 / r | 174 / 2 / 2 / r | - | 124 / 2 / 3 / r |
| ddi-inverse_function-inverse_function_1-main-inst | 146 / 2 / 2 / r | 176 / 2 / 2 / r | - | 132 / 2 / 3 / r |
| ddi-nested-intro-1-inst | 77 / 2 / 1 / r | 108 / 2 / 1 / r | - | 118 / 2 / 1 / r |
| ddi-nested-nested_1-i-inst | 73 / 2 / 1 / r | 73 / 2 / 1 / r | - | 121 / 2 / 1 / r |
| ddi-nested-nested_1-ii-inst | 33 / 1 / 0 / r | 49 / 1 / 0 / r | - | 35 / 1 / 0 / r |
| ddi-nested-nested_1-iii-inst | 48 / 1 / 0 / r | 117 / 1 / 0 / r | - | 45 / 1 / 0 / r |
| ddi-nested-nested_1-iv-inst | 98 / 2 / 1 / r | 168 / 2 / 1 / r | - | 135 / 2 / 1 / r |
| ddi-nested-nested_1-v-inst | 89 / 2 / 1 / r | 107 / 2 / 1 / r | - | 137 / 2 / 1 / r |
| ddi-nested-nested_2-n1-inst | 43 / 1 / 0 / r | 89 / 1 / 0 / r | - | 48 / 1 / 0 / r |
| ddi-nested-nested_2-n2-inst | 48 / 1 / 0 / r | 117 / 1 / 0 / r | - | 51 / 1 / 0 / r |
| ddi-nested-nested_2-n3-inst | 57 / 1 / 0 / r | 143 / 1 / 0 / r | - | 60 / 1 / 0 / r |
| ddi-nested-nested_3-iv-inst | 45 / 1 / 0 / r | 97 / 1 / 0 / r | - | 44 / 1 / 0 / r |
| ddi-nested-nested_3-v-inst | 35 / 1 / 0 / r | 53 / 1 / 0 / r | - | 37 / 1 / 0 / r |
| ddi-nested-nested_6-i-inst | 441 / 4 / 0 RS4 / r | 1161 / 4 / 0 RS4 / r | - | 539 / 2 / 4 / r |
| ddi-nested-nested_6-ii-inst | 555 / 4 / 1 RS4 / r | 729 / 4 / 2 RS4 / r | - | 573 / 8 / 5 / r |
| ddi-nested-nested_6-iii-inst | 441 / 4 / 0 RS4 / r | 1161 / 4 / 0 RS4 / r | - | 539 / 2 / 4 / r |
| ddi-nested-nested_6-iv-inst | 306 / 4 / 0 RS4 / r | 306 / 4 / 0 RS4 / r | - | 459 / 2 / 4 / r |
| ddi-nested-nested_7-i-inst | 60 / 2 / 1 / r | 61 / 2 / 1 / r | - | 41 / 2 / 1 / r |
| ddi-nested-nested_7-ii-inst | 192 / 2 / 1 / r | 295 / 2 / 1 / r | - | 222 / 2 / 1 / r |
| ddi-nested-nested_7-iii-inst | 156 / 2 / 1 / r | 207 / 2 / 1 / r | - | 182 / 2 / 1 / r |
| ddi-nested-nested_7-iv-inst | 192 / 2 / 1 / r | 295 / 2 / 1 / r | - | 222 / 2 / 1 / r |
| ddi-nested-nested_7-v-inst | 304 / 4 / 1 RS4 / r | 535 / 4 / 2 RS4 / r | - | 433 / 4 / 4 / r |
| ddi-nested-nested_8-i-inst | 168 / 4 / 1 RS4 / r | 232 / 4 / 2 RS4 / r | - | 429 / 4 / 5 / r |
| ddi-nested-nested_8-ii-inst | 279 / 2 / 1 / r | 423 / 2 / 1 / r | - | 317 / 2 / 1 / r |
| ddi-nested-nested_9-i-inst | 150 / 4 / 0 RS4 / r | 460 / 4 / 0 RS4 / r | - | 328 / 8 / 3 / r |
| ddi-nested-nested_9-ii-inst | 152 / 4 / 0 RS4 / r | 411 / 4 / 0 RS4 / r | - | 325 / 8 / 3 / r |
| ddi-nested-nested_9-iii-inst | 202 / 4 / 0 RS4,4 / r | 385 / 4 / 0 RS4,4 / r | - | 408 / 32 / 6 / r |
| ddi-nested-nested_9-iv-inst | 152 / 6 / 0 RS6 / r | 411 / 6 / 0 RS6 / r | - | 703 / 18 / 6 / r |
| ddi-nested-nested_9-v-inst | 218 / 8 / 0 RS8 / r | 2879 / 8 / 0 RS8 / r | - | 924 / 0 / 7 / r |
| ddi-nested-nested_10-ii-inst | 107 / 1 / 1 / r | 132 / 1 / 1 / r | - | 89 / 1 / 1 / r |
| ddi-nested-nested_10-v-inst | 214 / 2 / 2 / r | 311 / 2 / 2 / r | - | 255 / 2 / 2 / r |
| ddi-nested-nested_11-iii-inst | 88 / 2 / 1 / r | 138 / 2 / 1 / r | - | 70 / 2 / 1 / r |
| ddi-nested-nested_12-i-inst | 84 / 1 / 0 / r | 148 / 1 / 0 / r | - | 78 / 1 / 0 / r |
| ddi-nested-nested_12-ii-inst | 43 / 3 / 0 RS3 / r | 94 / 3 / 0 RS3 / r | - | 208 / 12 / 3 / r |
| ddi-nested-nested_12-iii-inst | 153 / 6 / 0 RS6 / r | 408 / 6 / 0 RS6 / r | - | 1290 / 6 / 9 / r |
| ddi-nested-nested_12-iv-inst | 105 / 3 / 0 RS3 / r | 132 / 3 / 0 RS3 / r | - | 346 / 0 / 3 / r |
| ddi-nested-nested_13-iv-inst | 229 / 1 / 0 / r | 229 / 1 / 0 / r | - | 83 / 1 / 0 / r |
| ddi-nested-nested_14-i-inst | 91 / 1 / 0 / r | 182 / 1 / 0 / r | - | 44 / 1 / 0 / r |
| ddi-nested-nested_14-ii-inst | 46 / 1 / 0 / r | 46 / 1 / 0 / r | - | 34 / 1 / 0 / r |
| ddi-nested-nested_15-i-inst | 42 / 1 / 0 / r | 61 / 1 / 0 / r | - | 44 / 1 / 0 / r |
| ddi-nested-nested_15-ii-inst | 82 / 1 / 0 / r | 106 / 1 / 0 / r | - | 86 / 1 / 0 / r |
| ddi-nested-nested_15-iii-inst | 96 / 4 / 0 RS4 / r | 115 / 4 / 0 RS4 / r | - | 220 / 4 / 3 / r |
| ddi-nested-nested_15-iv-inst | 119 / 4 / 0 RS4 / r | 129 / 4 / 0 RS4 / r | - | 413 / 4 / 3 / r |
| ddi-nested-nested_15-v-inst | 121 / 4 / 0 RS4 / r | 175 / 4 / 0 RS4 / r | - | 662 / 8 / 4 / r |
| ddi-nested-nested_16-i-inst | 804 / 2 / 1 / r | 1169 / 2 / 1 / r | - | 245 / 2 / 1 / r |
| ddi-nested-nested_16-ii-inst | 460 / 2 / 1 / r | 460 / 2 / 1 / r | - | 162 / 2 / 1 / r |
| ddi-nested-nested_16-iii-inst | 806 / 2 / 1 / r | 1171 / 2 / 1 / r | - | 283 / 2 / 1 / r |
| ddi-nested-nested_17-v | 26 / 1 / 0 / r | 26 / 1 / 0 / r | - | 23 / 1 / 0 / r |
| ddi-nested-nested_17-vi-inst | 40 / 1 / 0 / r | 40 / 1 / 0 / r | - | 33 / 1 / 0 / r |
| ddi-euler-prob_euler_outrageous_6-i | 26 / 1 / 1 / r | 141 / 1 / 1 / r | - | 66 / 1 / 1 / r |
| ddi-euler-prob_euler_outrageous_6-ii-inst | 44 / 4 / 1 / r | 211 / 2 / 1 / r | - | 87 / 2 / 1 / r |
| ddi-euler-prob_euler_outrageous_6-iii-n2 | 26 / 1 / 1 / r | 141 / 1 / 1 / r | - | 66 / 1 / 1 / r |
| ddi-potpourri-p8-iv | 213 / 4 / 0 RS4,4 / r | 213 / 4 / 0 RS4,4 / r | - | 635 / 2 / 6 / r |
| ddi-potpourri-p8-vi | 267 / 1 / 1 / r | 267 / 1 / 1 / r | - | 76 / 1 / 2 / r |
| ddi-potpourri-p8-viii | 529 / 2 / 2 / r | 1464 / 2 / 2 / r | - | 250 / 2 / 6 / r |
| ddi-potpourri-p9-i-inst | 159 / 1 / 0 / r | 507 / 1 / 0 / r | - | 102 / 1 / 0 / r |
| ddi-potpourri-p9-ii-inst | 164 / 1 / 0 / r | 230 / 1 / 0 / r | - | 71 / 1 / 0 / r |

# Answer form: Trager vs Goursat (benchmark 265)

Generated 2026-12-11 04:35 by `tools/trager_form_compare.py`. Metrics: tools/trager_form_metrics.m (see the tool's docstring). Only verified answers are measured; FriCAS answers are those of the stored stress run.

## Coverage and medians

| system | answered | median leaf | median leafNamed | median fieldMax | mean fieldMax | median log terms | real | rootsum | complex | median time (s) |
|---|---|---|---|---|---|---|---|---|---|---|
| Trager | 839 | 95 | 92 | 2 | 3.43 | 1 | 471 | 240 | 128 | 0.31 |
| Trager0 | 774 | 113 | 109.50 | 2 | 4.54 | 1 | 444 | 8 | 322 | 0.27 |
| Goursat | 952 | 120 | 120 | 3 | 4.35 | 2 | 406 | 427 | 119 | 0.04 |

## fieldMax distribution

| system | 1 | 2 | 3-4 | 5-8 | 9-16 | 17-64 | >64 |
|---|---|---|---|---|---|---|---|
| Trager | 234 | 242 | 177 | 124 | 62 | 0 | 0 |
| Trager0 | 234 | 207 | 122 | 66 | 133 | 12 | 0 |
| Goursat | 221 | 172 | 282 | 195 | 71 | 9 | 2 |

## Pairwise (cases both answered)

| A vs B | cases | A smaller leaf | B smaller leaf | tie | A smaller fieldMax | B smaller fieldMax | median leaf ratio A/B |
|---|---|---|---|---|---|---|---|
| Trager vs Trager0 | 774 | 405 | 20 | 349 | 184 | 0 | 0.92 |
| Trager vs Goursat | 839 | 389 | 335 | 115 | 192 | 78 | 1 |
| Trager0 vs Goursat | 774 | 152 | 540 | 82 | 98 | 159 | 1.55 |

## Log-part routes

Which construction built the logarithmic part (a case may have several components). Orbit / SymmetrisedOrbit: one Galois orbit at a time over K(gamma); QBasis: Trager's Q-basis over the field of all residues; OrbitFailed: an orbit divisor not shown torsion, the former route followed.

| system | Orbit | SymmetrisedOrbit | QBasis | QuadraticOrbitBasis | OrbitFailed | none |
|---|---|---|---|---|---|---|
| Trager | 355 | 0 | 348 | 0 | 0 | 136 |
| Trager0 | 7 | 0 | 631 | 0 | 0 | 136 |

## Per case

leaf / fieldMax / log terms (Log+ArcTan, RootSum degrees) / presentation; `-` no verified answer.

| id | Trager | Trager0 | Goursat |
|---|---|---|---|
| G-unit-chebyshev-001 | 122 / 2 / 2 / r | 122 / 2 / 2 / r | 94 / 2 / 3 / r |
| G-unit-chebyshev-002 | 16 / 1 / 0 / r | 16 / 1 / 0 / r | 16 / 1 / 0 / r |
| G-unit-chebyshev-004 | 109 / 2 / 2 / r | 109 / 2 / 2 / r | 75 / 2 / 3 / r |
| G-unit-chebyshev-005 | 111 / 2 / 2 / r | 111 / 2 / 2 / r | 87 / 2 / 3 / r |
| G-unit-chebyshev-007 | 13 / 1 / 0 / r | 13 / 1 / 0 / r | 13 / 1 / 0 / r |
| G-unit-chebyshev-008 | 125 / 2 / 2 / r | 125 / 2 / 2 / r | 103 / 2 / 3 / r |
| G-unit-chebyshev-010 | 20 / 1 / 0 / r | 30 / 1 / 0 / r | 20 / 1 / 0 / r |
| G-unit-chebyshev-011 | 133 / 2 / 2 / r | 141 / 2 / 2 / r | 110 / 2 / 3 / r |
| G-unit-chebyshev-013 | 23 / 1 / 0 / r | 31 / 1 / 0 / r | 23 / 1 / 0 / r |
| G-unit-chebyshev-014 | 119 / 2 / 2 / r | 119 / 2 / 2 / r | 94 / 2 / 3 / r |
| G-unit-chebyshev-016 | 13 / 1 / 0 / r | 13 / 1 / 0 / r | 13 / 1 / 0 / r |
| G-unit-chebyshev-017 | 109 / 2 / 2 / r | 109 / 2 / 2 / r | 75 / 2 / 3 / r |
| G-unit-chebyshev-019 | 111 / 2 / 2 / r | 111 / 2 / 2 / r | 86 / 2 / 3 / r |
| G-unit-chebyshev-020 | 9 / 1 / 0 / r | 9 / 1 / 0 / r | 9 / 1 / 0 / r |
| G-unit-chebyshev-022 | 127 / 2 / 2 / r | 127 / 2 / 2 / r | 105 / 2 / 3 / r |
| G-unit-chebyshev-023 | 18 / 1 / 0 / r | 29 / 1 / 0 / r | 18 / 1 / 0 / r |
| G-unit-chebyshev-025 | 135 / 2 / 2 / r | 143 / 2 / 2 / r | 112 / 2 / 3 / r |
| G-unit-chebyshev-026 | 132 / 2 / 2 / r | 141 / 2 / 2 / r | 273 / 3 / 3 RS3,3 / r |
| G-unit-chebyshev-028 | 122 / 2 / 2 / r | 122 / 2 / 2 / r | 262 / 3 / 3 RS3,3 / r |
| G-unit-chebyshev-030 | 109 / 2 / 2 / r | 109 / 2 / 2 / r | 246 / 3 / 3 RS3,3 / r |
| G-unit-chebyshev-032 | 13 / 1 / 0 / r | 13 / 1 / 0 / r | 13 / 1 / 0 / r |
| G-unit-chebyshev-034 | 20 / 1 / 0 / r | 30 / 1 / 0 / r | 20 / 1 / 0 / r |
| G-unit-chebyshev-036 | 25 / 1 / 0 / r | 44 / 1 / 0 / r | 25 / 1 / 0 / r |
| G-unit-chebyshev-038 | 30 / 1 / 0 / r | 58 / 1 / 0 / r | 30 / 1 / 0 / r |
| G-unit-chebyshev-039 | 132 / 2 / 2 / r | 141 / 2 / 2 / r | 259 / 3 / 3 RS3,3 / r |
| G-unit-chebyshev-041 | 119 / 2 / 2 / r | 119 / 2 / 2 / r | 248 / 3 / 3 RS3,3 / r |
| G-unit-chebyshev-043 | 109 / 2 / 2 / r | 109 / 2 / 2 / r | 232 / 3 / 3 RS3,3 / r |
| G-unit-chebyshev-045 | 13 / 1 / 0 / r | 13 / 1 / 0 / r | 13 / 1 / 0 / r |
| G-unit-chebyshev-047 | 18 / 1 / 0 / r | 30 / 1 / 0 / r | 20 / 1 / 0 / r |
| G-unit-chebyshev-049 | 25 / 1 / 0 / r | 44 / 1 / 0 / r | 25 / 1 / 0 / r |
| G-unit-chebyshev-051 | 30 / 1 / 0 / r | 58 / 1 / 0 / r | 30 / 1 / 0 / r |
| G-unit-chebyshev-053 | 28 / 1 / 1 / r | 43 / 1 / 1 / r | 31 / 1 / 1 / r |
| G-unit-chebyshev-056 | 14 / 1 / 1 / r | 25 / 1 / 1 / r | 14 / 1 / 1 / r |
| G-unit-chebyshev-059 | 13 / 1 / 0 / r | 13 / 1 / 0 / r | 13 / 1 / 0 / r |
| G-unit-chebyshev-062 | 18 / 1 / 0 / r | 30 / 1 / 0 / r | 20 / 1 / 0 / r |
| G-unit-chebyshev-065 | 28 / 1 / 1 / r | 43 / 1 / 1 / r | 39 / 1 / 1 / r |
| G-unit-chebyshev-067 | 16 / 1 / 0 / r | 16 / 1 / 0 / r | 16 / 1 / 0 / r |
| G-unit-chebyshev-069 | 14 / 1 / 1 / r | 25 / 1 / 1 / r | 20 / 1 / 1 / r |
| G-unit-chebyshev-071 | 18 / 1 / 1 / r | 18 / 1 / 1 / r | 16 / 1 / 1 / r |
| G-unit-chebyshev-073 | 13 / 1 / 0 / r | 13 / 1 / 0 / r | 13 / 1 / 0 / r |
| G-unit-chebyshev-075 | 39 / 1 / 1 / r | 39 / 1 / 1 / r | 37 / 1 / 1 / r |
| G-unit-chebyshev-077 | 18 / 1 / 0 / r | 29 / 1 / 0 / r | 18 / 1 / 0 / r |
| G-unit-chebyshev-078 | 53 / 4 / 0 RS4 / r | 61 / 4 / 0 RS4 / r | 49 / 4 / 0 RS4 / r |
| G-unit-chebyshev-079 | 16 / 1 / 0 / r | 16 / 1 / 0 / r | 16 / 1 / 0 / r |
| G-unit-chebyshev-082 | 36 / 4 / 0 RS4 / r | 44 / 4 / 0 RS4 / r | 32 / 4 / 0 RS4 / r |
| G-unit-chebyshev-083 | 85 / 1 / 2 / r | 85 / 1 / 2 / r | 37 / 1 / 2 / r |
| G-unit-chebyshev-086 | 13 / 1 / 0 / r | 13 / 1 / 0 / r | 13 / 1 / 0 / r |
| G-unit-chebyshev-087 | 99 / 1 / 2 / r | 99 / 1 / 2 / r | 51 / 1 / 2 / r |
| G-unit-chebyshev-090 | 20 / 1 / 0 / r | 30 / 1 / 0 / r | 20 / 1 / 0 / r |
| G-unit-chebyshev-091 | 53 / 4 / 0 RS4 / r | 63 / 4 / 0 RS4 / r | 47 / 4 / 0 RS4 / r |
| G-unit-chebyshev-094 | 13 / 1 / 0 / r | 13 / 1 / 0 / r | 13 / 1 / 0 / r |
| G-unit-chebyshev-095 | 34 / 4 / 0 RS4 / r | 42 / 4 / 0 RS4 / r | 30 / 4 / 0 RS4 / r |
| G-unit-chebyshev-098 | 85 / 1 / 2 / r | 85 / 1 / 2 / r | 37 / 1 / 2 / r |
| G-unit-chebyshev-099 | 9 / 1 / 0 / r | 9 / 1 / 0 / r | 9 / 1 / 0 / r |
| G-unit-chebyshev-102 | 101 / 1 / 2 / r | 101 / 1 / 2 / r | 53 / 1 / 2 / r |
| G-unit-chebyshev-103 | 18 / 1 / 0 / r | 29 / 1 / 0 / r | 18 / 1 / 0 / r |
| G-unit-unit-000 | 28 / 1 / 1 / r | 28 / 1 / 1 / r | 51 / 1 / 2 / r |
| G-unit-unit-001 | 16 / 1 / 0 / r | 16 / 1 / 0 / r | 16 / 1 / 0 / r |
| G-unit-unit-002 | 104 / 4 / 1 RS4 / r | 228 / 4 / 2 / c | 189 / 4 / 4 / c |
| G-unit-unit-003 | 122 / 4 / 1 RS4 / r | 293 / 4 / 2 / c | 187 / 4 / 4 / c |
| G-unit-unit-004 | 16 / 1 / 1 / r | 25 / 1 / 1 / r | 18 / 1 / 1 / r |
| G-unit-unit-005 | 14 / 1 / 1 / r | 25 / 1 / 1 / r | 14 / 1 / 1 / r |
| G-unit-unit-006 | 24 / 1 / 1 / r | 41 / 1 / 1 / r | 26 / 1 / 1 / r |
| G-unit-unit-007 | 25 / 2 / 1 / r | 35 / 2 / 1 / r | 25 / 2 / 1 / r |
| G-unit-unit-008 | 44 / 2 / 1 / r | 44 / 2 / 1 / r | 39 / 2 / 1 / r |
| G-unit-unit-010 | 23 / 1 / 1 / r | 36 / 1 / 1 / r | 179 / 4 / 4 / c |
| G-unit-unit-011 | 98 / 1 / 1 / r | 189 / 1 / 1 / r | 193 / 4 / 5 / c |
| G-unit-unit-013 | - | - | - |
| G-unit-unit-015 | 24 / 2 / 1 / r | 24 / 2 / 1 / r | 32 / 2 / 1 / r |
| G-unit-unit-016 | 106 / 3 / 2 RS3 / r | 8760 / 6 / 4 / c | 144 / 3 / 3 RS3 / r |
| G-unit-unit-017 | 16 / 1 / 0 / r | 16 / 1 / 0 / r | 16 / 1 / 0 / r |
| G-unit-unit-018 | 104 / 2 / 2 / r | 104 / 2 / 2 / r | 352 / 2 / 9 / r |
| G-unit-unit-019 | 11 / 1 / 0 / r | 11 / 1 / 0 / r | 11 / 1 / 0 / r |
| G-unit-unit-020 | - | - | 139 / 3 / 0 RS3,3 / r |
| G-unit-unit-021 | - | - | - |
| G-unit-cubic-field-000 | 54 / 2 / 1 / r | 95 / 2 / 1 / r | 224 / 18 / 0 RS6,3 / r |
| G-ex-examples-000 | 28 / 1 / 1 / r | 28 / 1 / 1 / r | 51 / 1 / 2 / r |
| G-ex-examples-001 | 68 / 2 / 1 / r | 106 / 2 / 1 / r | 125 / 2 / 3 / r |
| G-ex-examples-002 | 16 / 1 / 0 / r | 16 / 1 / 0 / r | 16 / 1 / 0 / r |
| G-ex-examples-003 | - | - | - |
| G-ex-examples-004 | 104 / 4 / 1 RS4 / r | 228 / 4 / 2 / c | 189 / 4 / 4 / c |
| G-ex-examples-005 | - | - | - |
| G-ex-examples-006 | 24 / 2 / 1 / r | 24 / 2 / 1 / r | 32 / 2 / 1 / r |
| G-ex-examples-007 | 111 / 2 / 2 / r | 111 / 2 / 2 / r | 87 / 2 / 3 / r |
| G-ex-examples-008 | 13 / 1 / 0 / r | 13 / 1 / 0 / r | 13 / 1 / 0 / r |
| G-ex-examples-009 | - | - | - |
| G-ex-examples-010 | 16 / 1 / 0 / r | 16 / 1 / 0 / r | 16 / 1 / 0 / r |
| G-ex-examples-011 | 104 / 2 / 2 / r | 104 / 2 / 2 / r | 352 / 2 / 9 / r |
| G-ex-examples-012 | 34 / 3 / 0 RS3 / r | 282 / 6 / 2 / c | 44 / 3 / 0 RS3 / r |
| G-ex-examples-013 | 106 / 3 / 2 RS3 / r | 8760 / 6 / 4 / c | 144 / 3 / 3 RS3 / r |
| G-ex-examples-014 | - | - | - |
| G-ex-examples-015 | - | - | 139 / 3 / 0 RS3,3 / r |
| G-ex-examples-016 | 176 / 2 / 2 / r | 176 / 2 / 2 / r | 520 / 4 / 9 / c |
| G-ex-examples-017 | 166 / 2 / 2 / r | 166 / 2 / 2 / r | 377 / 4 / 6 / c |
| G-ex-examples-018 | - | - | - |
| G-ex-examples-019 | 111 / 2 / 2 / r | 111 / 2 / 2 / r | 86 / 2 / 3 / r |
| G-ex-examples-020 | 11 / 1 / 0 / r | 11 / 1 / 0 / r | 11 / 1 / 0 / r |
| G-ex-examples-021 | 12 / 1 / 0 / r | 12 / 1 / 0 / r | 12 / 1 / 0 / r |
| G-ex-examples-022 | - | - | - |
| G-ex-examples-023 | 69 / 6 / 0 RS6 / r | - | 185 / 6 / 0 RS6,6 / r |
| G-ex-examples-024 | 54 / 2 / 1 / r | 95 / 2 / 1 / r | 224 / 18 / 0 RS6,3 / r |
| G-ex-examples-025 | - | - | - |
| G-ex-examples-026 | - | - | - |
| G-ex-examples-027 | - | - | - |
| G-ex-examples-028 | - | - | - |
| G-lit-literature-000 | 24 / 2 / 1 / r | 24 / 2 / 1 / r | 32 / 2 / 1 / r |
| G-lit-literature-001 | 33 / 2 / 1 / r | 33 / 2 / 1 / r | 121 / 2 / 2 / r |
| G-lit-literature-002 | 18 / 1 / 1 / r | 18 / 1 / 1 / r | 70 / 1 / 3 / r |
| G-lit-literature-005 | 37 / 1 / 1 / r | 37 / 1 / 1 / r | 83 / 1 / 3 / r |
| G-lit-literature-006 | 33 / 1 / 1 / r | 33 / 1 / 1 / r | 86 / 1 / 3 / r |
| G-lit-literature-008 | 17 / 1 / 1 / r | 24 / 1 / 1 / r | 19 / 1 / 1 / r |
| G-lit-literature-009 | 41 / 1 / 1 / r | 41 / 1 / 1 / r | 49 / 1 / 2 / r |
| G-lit-literature-010 | 45 / 1 / 1 / r | 45 / 1 / 1 / r | 53 / 1 / 2 / r |
| G-lit-literature-012 | 104 / 4 / 1 RS4 / r | 228 / 4 / 2 / c | 189 / 4 / 4 / c |
| G-lit-literature-013 | 122 / 4 / 1 RS4 / r | 293 / 4 / 2 / c | 187 / 4 / 4 / c |
| G-lit-literature-014 | 16 / 1 / 1 / r | 25 / 1 / 1 / r | 18 / 1 / 1 / r |
| G-lit-literature-015 | 23 / 1 / 1 / r | 36 / 1 / 1 / r | 179 / 4 / 4 / c |
| G-lit-literature-016 | 154 / 2 / 3 / r | 91 / 2 / 2 / r | 183 / 4 / 4 / c |
| G-lit-literature-017 | - | - | - |
| G-lit-literature-018 | 37 / 1 / 1 / r | 37 / 1 / 1 / r | 28 / 1 / 1 / r |
| G-lit-literature-019 | 29 / 1 / 1 / r | 44 / 1 / 1 / r | 31 / 1 / 1 / r |
| G-lit-literature-020 | 14 / 1 / 1 / r | 25 / 1 / 1 / r | 20 / 1 / 1 / r |
| G-lit-literature-021 | 76 / 1 / 1 / r | 76 / 1 / 1 / r | 1272 / 4 / 7 / c |
| G-lit-literature-022 | - | - | - |
| G-lit-literature-023 | - | - | - |
| G-lit-literature-024 | 36 / 1 / 1 / r | 36 / 1 / 1 / r | 101 / 1 / 2 / r |
| G-lit-literature-025 | 111 / 2 / 2 / r | 111 / 2 / 2 / r | 87 / 2 / 3 / r |
| G-lit-literature-026 | 119 / 2 / 2 / r | 119 / 2 / 2 / r | 98 / 2 / 3 / r |
| G-lit-literature-028 | 111 / 2 / 2 / r | 111 / 2 / 2 / r | 81 / 2 / 3 / r |
| G-lit-literature-029 | 125 / 2 / 2 / r | 125 / 2 / 2 / r | 100 / 2 / 3 / r |
| G-lit-literature-030 | 127 / 2 / 2 / r | 127 / 2 / 2 / r | 103 / 2 / 3 / r |
| G-lit-literature-031 | 125 / 2 / 2 / r | 125 / 2 / 2 / r | 103 / 2 / 3 / r |
| G-lit-literature-033 | 199 / 2 / 2 / r | 202 / 2 / 2 / r | 127 / 2 / 3 / r |
| G-lit-literature-035 | 109 / 2 / 2 / r | 109 / 2 / 2 / r | 246 / 3 / 3 RS3,3 / r |
| G-lit-literature-036 | 13 / 1 / 0 / r | 13 / 1 / 0 / r | 13 / 1 / 0 / r |
| G-lit-literature-037 | 104 / 2 / 2 / r | 104 / 2 / 2 / r | 352 / 2 / 9 / r |
| G-lit-literature-038 | 113 / 2 / 2 / r | 113 / 2 / 2 / r | 400 / 4 / 9 / c |
| G-lit-literature-039 | - | - | - |
| G-lit-literature-040 | 16 / 1 / 0 / r | 16 / 1 / 0 / r | 16 / 1 / 0 / r |
| G-lit-literature-041 | 106 / 3 / 2 RS3 / r | 8760 / 6 / 4 / c | 144 / 3 / 3 RS3 / r |
| G-lit-literature-042 | 180 / 2 / 2 / r | 169 / 2 / 2 / r | 460 / 4 / 4 / c |
| G-lit-literature-043 | - | - | - |
| G-lit-literature-044 | - | - | - |
| G-lit-literature-045 | - | - | - |
| G-lit-literature-046 | - | - | - |
| G-lit-literature-047 | 96 / 3 / 2 RS3 / r | 7185 / 6 / 4 / c | 218 / 6 / 0 RS6,9,9 / r |
| G-lit-literature-048 | 401 / 2 / 2 / r | 403 / 2 / 3 / r | 520 / 4 / 9 / c |
| G-lit-literature-050 | - | - | - |
| G-welz-welz-000 | 134 / 6 / 0 RS6 / r | - | 75 / 6 / 0 RS6 / r |
| G-welz-welz-001 | 108 / 4 / 0 RS4,4 / r | 10420 / 32 / 4 / c | 99 / 4 / 0 RS4,4 / r |
| G-welz-welz-002 | 149 / 4 / 0 RS4,4 / r | 10510 / 32 / 4 / c | 78 / 4 / 0 RS8 / r |
| G-welz-welz-003 | 115 / 6 / 0 RS6 / r | - | 69 / 6 / 0 RS6 / r |
| G-welz-welz-004 | 99 / 6 / 0 RS3,6 / r | - | 62 / 6 / 0 RS9 / r |
| G-welz-welz-005 | 143 / 6 / 0 RS6 / r | - | 80 / 6 / 0 RS6 / r |
| G-welz-welz-006 | 178 / 6 / 2 RS6 / r | - | 86 / 6 / 0 RS9 / r |
| G-welz-welz-007 | 184 / 6 / 2 RS6 / r | - | 86 / 6 / 0 RS9 / r |
| G-welz-welz-008 | 799 / 4 / 0 RS4 / r | 33844 / 8 / 2 / c | 102 / 4 / 0 RS4,4 / r |
| G-welz-welz-009 | 143 / 6 / 0 RS6 / r | - | 80 / 6 / 0 RS6 / r |
| G-welz-welz-010 | 109 / 6 / 0 RS6 / r | - | 52 / 6 / 0 RS6 / r |
| G-welz-welz-011 | 89 / 4 / 0 RS4,4 / r | - | 87 / 4 / 0 RS4,4 / r |
| G-welz-welz-012 | 126 / 6 / 0 RS6 / r | - | 69 / 6 / 0 RS6 / r |
| G-welz-welz-013 | 92 / 6 / 0 RS6 / r | - | 78 / 6 / 0 RS6 / r |
| G-welz-welz-014 | 137 / 4 / 0 RS4,4 / r | 10489 / 32 / 4 / c | 73 / 4 / 0 RS8 / r |
| G-welz-welz-015 | 123 / 4 / 0 RS4,4 / r | 10473 / 32 / 4 / c | 54 / 4 / 0 RS8 / r |
| G-welz-welz-016 | 91 / 4 / 0 RS4,4 / r | - | 88 / 4 / 0 RS4,4 / r |
| G-welz-welz-017 | 76 / 6 / 0 RS3,6 / r | - | 68 / 6 / 0 RS9 / r |
| G-welz-welz-018 | 125 / 6 / 2 RS6 / r | - | 85 / 6 / 0 RS9 / r |
| G-welz-welz-019 | 107 / 4 / 0 RS4,4 / r | 10164 / 32 / 4 / c | 102 / 4 / 0 RS4,4 / r |
| G-welz-welz-020 | - | - | 206 / 2 / 6 / r |
| G-welz-welz-021 | 109 / 4 / 0 RS4,4 / r | 10420 / 32 / 4 / c | 102 / 4 / 0 RS4,4 / r |
| G-welz-welz-022 | 152 / 6 / 0 RS3,6 / r | - | 64 / 6 / 0 RS9 / r |
| G-welz-welz-023 | 68 / 6 / 0 RS6 / r | - | 54 / 6 / 0 RS6 / r |
| G-welz-welz-024 | 156 / 6 / 2 RS6 / r | - | 64 / 6 / 0 RS9 / r |
| G-welz-welz-025 | 117 / 6 / 0 RS6 / r | - | 52 / 6 / 0 RS6 / r |
| G-welz-welz-026 | 89 / 4 / 0 RS4,4 / r | - | 87 / 4 / 0 RS4,4 / r |
| G-welz-welz-027 | 86 / 6 / 0 RS6 / r | - | 82 / 6 / 0 RS6 / r |
| G-welz-welz-028 | 95 / 3 / 0 RS3,3 / r | 95 / 3 / 0 RS3,3 / r | 75 / 3 / 0 RS6 / r |
| G-welz-welz-029 | 146 / 6 / 0 RS6 / r | - | 81 / 6 / 0 RS6 / r |
| G-s2026-hermite-exact-000 | 33 / 1 / 0 / r | 56 / 1 / 0 / r | 34 / 1 / 0 / r |
| G-s2026-hermite-exact-001 | 23 / 1 / 0 / r | 23 / 1 / 0 / r | 23 / 1 / 0 / r |
| G-s2026-hermite-exact-002 | 30 / 1 / 0 / r | 50 / 1 / 0 / r | 31 / 1 / 0 / r |
| G-s2026-hermite-exact-003 | 19 / 1 / 0 / r | 19 / 1 / 0 / r | 19 / 1 / 0 / r |
| G-s2026-hermite-exact-004 | 31 / 1 / 0 / r | 56 / 1 / 0 / r | 32 / 1 / 0 / r |
| G-s2026-hermite-exact-005 | 26 / 1 / 0 / r | 42 / 1 / 0 / r | 27 / 1 / 0 / r |
| G-s2026-hermite-exact-006 | 25 / 1 / 0 / r | 40 / 1 / 0 / r | 26 / 1 / 0 / r |
| G-s2026-hermite-exact-007 | 22 / 1 / 0 / r | 22 / 1 / 0 / r | 22 / 1 / 0 / r |
| G-s2026-hermite-exact-008 | 21 / 1 / 0 / r | 21 / 1 / 0 / r | 21 / 1 / 0 / r |
| G-s2026-hermite-exact-009 | 18 / 1 / 0 / r | 31 / 1 / 0 / r | 18 / 1 / 0 / r |
| G-s2026-hermite-exact-010 | 26 / 1 / 0 / r | 26 / 1 / 0 / r | 26 / 1 / 0 / r |
| G-s2026-hermite-exact-011 | 19 / 1 / 0 / r | 19 / 1 / 0 / r | 19 / 1 / 0 / r |
| G-s2026-hermite-exact-012 | 17 / 1 / 0 / r | 17 / 1 / 0 / r | 17 / 1 / 0 / r |
| G-s2026-hermite-exact-013 | 26 / 1 / 0 / r | 42 / 1 / 0 / r | 27 / 1 / 0 / r |
| G-s2026-hermite-exact-014 | 22 / 1 / 0 / r | 22 / 1 / 0 / r | 22 / 1 / 0 / r |
| G-s2026-hermite-exact-015 | 22 / 1 / 0 / r | 22 / 1 / 0 / r | 22 / 1 / 0 / r |
| G-s2026-hermite-exact-016 | 21 / 1 / 0 / r | 32 / 1 / 0 / r | 22 / 1 / 0 / r |
| G-s2026-hermite-exact-017 | 21 / 1 / 0 / r | 21 / 1 / 0 / r | 21 / 1 / 0 / r |
| G-s2026-hermite-exact-018 | 19 / 1 / 0 / r | 32 / 1 / 0 / r | 20 / 1 / 0 / r |
| G-s2026-hermite-exact-019 | 19 / 1 / 0 / r | 19 / 1 / 0 / r | 19 / 1 / 0 / r |
| G-s2026-hermite-exact-020 | 26 / 1 / 0 / r | 42 / 1 / 0 / r | 27 / 1 / 0 / r |
| G-s2026-hermite-exact-021 | 19 / 1 / 0 / r | 19 / 1 / 0 / r | 19 / 1 / 0 / r |
| G-s2026-hermite-exact-022 | 20 / 1 / 0 / r | 20 / 1 / 0 / r | 20 / 1 / 0 / r |
| G-s2026-hermite-exact-023 | 16 / 1 / 0 / r | 16 / 1 / 0 / r | 16 / 1 / 0 / r |
| G-s2026-hermite-exact-024 | 24 / 1 / 0 / r | 24 / 1 / 0 / r | 24 / 1 / 0 / r |
| G-s2026-cbrt-symmetric-000 | - | - | 338 / 6 / 0 RS12,12 / r |
| G-s2026-cbrt-symmetric-001 | - | - | 391 / 6 / 0 RS3,12,12 / r |
| G-s2026-cbrt-symmetric-002 | 134 / 6 / 0 RS6 / r | - | 235 / 6 / 0 RS6,6 / r |
| G-s2026-cbrt-symmetric-003 | - | - | 251 / 6 / 0 RS9,9 / r |
| G-s2026-cbrt-symmetric-004 | - | - | 340 / 6 / 0 RS12,12 / r |
| G-s2026-cbrt-symmetric-005 | 106 / 3 / 0 RS3 / r | 633 / 6 / 2 / c | 107 / 3 / 0 RS3 / r |
| G-s2026-cbrt-symmetric-006 | - | - | 338 / 6 / 0 RS12,12 / r |
| G-s2026-cbrt-symmetric-007 | - | - | 315 / 6 / 0 RS12,12 / r |
| G-s2026-cbrt-symmetric-008 | 77 / 6 / 0 RS6 / r | - | 185 / 6 / 0 RS6,6 / r |
| G-s2026-cbrt-symmetric-009 | - | - | 312 / 6 / 0 RS3,15,15 / r |
| G-s2026-cbrt-symmetric-010 | 532 / 3 / 0 RS3 / r | 7876 / 6 / 2 / c | 173 / 3 / 0 RS3,3 / r |
| G-s2026-cbrt-symmetric-011 | 79 / 3 / 0 RS3,3 / r | 8345 / 18 / 4 / c | 59 / 3 / 0 RS6 / r |
| G-s2026-cbrt-symmetric-012 | 102 / 6 / 0 RS6 / r | 6224 / 12 / 4 / c | 160 / 6 / 0 RS6,6 / r |
| G-s2026-cbrt-symmetric-013 | 146 / 3 / 2 RS3 / r | 13687 / 6 / 4 / c | 185 / 3 / 3 RS3 / r |
| G-s2026-cbrt-symmetric-014 | 133 / 2 / 2 / r | 170 / 2 / 2 / r | 111 / 2 / 3 / r |
| G-s2026-cbrt-symmetric-015 | - | - | 377 / 6 / 0 RS12,12 / r |
| G-s2026-cbrt-symmetric-016 | 160 / 3 / 2 RS3 / r | 18969 / 6 / 4 / c | 184 / 3 / 3 RS3 / r |
| G-s2026-cbrt-symmetric-017 | - | - | 391 / 6 / 0 RS3,12,12 / r |
| G-s2026-cbrt-symmetric-018 | - | - | 199 / 3 / 0 RS6,6 / r |
| G-s2026-cbrt-symmetric-019 | - | - | 169 / 6 / 0 RS6,6 / r |
| G-s2026-cbrt-symmetric-020 | 79 / 6 / 0 RS6 / r | - | 189 / 6 / 0 RS6,6 / r |
| G-s2026-cbrt-symmetric-021 | 136 / 6 / 0 RS6 / r | - | 245 / 6 / 0 RS6,6 / r |
| G-s2026-cbrt-symmetric-022 | 134 / 6 / 0 RS6 / r | - | 241 / 6 / 0 RS6,6 / r |
| G-s2026-cbrt-symmetric-023 | - | - | 311 / 6 / 0 RS12,12 / r |
| G-s2026-cbrt-symmetric-024 | 72 / 6 / 0 RS6 / r | - | 165 / 6 / 0 RS6,6 / r |
| G-s2026-cbrt-mixed-000 | - | - | 199 / 6 / 0 RS6,6 / r |
| G-s2026-cbrt-mixed-001 | 311 / 3 / 0 RS3,3 / r | 13210 / 18 / 4 / c | 132 / 3 / 0 RS3,3 / r |
| G-s2026-cbrt-mixed-002 | - | - | 334 / 6 / 0 RS12,12 / r |
| G-s2026-cbrt-mixed-003 | 123 / 6 / 0 RS6 / r | - | 242 / 6 / 0 RS6,6 / r |
| G-s2026-cbrt-mixed-004 | - | - | 205 / 3 / 0 RS6,6 / r |
| G-s2026-cbrt-mixed-005 | - | - | 183 / 3 / 0 RS3,6,6 / r |
| G-s2026-cbrt-mixed-006 | - | - | 329 / 6 / 0 RS12,12 / r |
| G-s2026-cbrt-mixed-007 | 108 / 3 / 2 RS3 / r | 9301 / 6 / 4 / c | 149 / 3 / 3 RS3 / r |
| G-s2026-cbrt-mixed-008 | - | - | 317 / 6 / 0 RS12,12 / r |
| G-s2026-cbrt-mixed-009 | - | - | 369 / 6 / 0 RS12,12 / r |
| G-s2026-cbrt-mixed-010 | - | - | 289 / 6 / 0 RS3,12,12 / r |
| G-s2026-cbrt-mixed-011 | 163 / 3 / 2 RS3 / r | 14108 / 6 / 4 / c | 204 / 3 / 3 RS3 / r |
| G-s2026-cbrt-mixed-012 | - | - | 434 / 6 / 0 RS18,18 / r |
| G-s2026-cbrt-mixed-013 | - | - | 337 / 6 / 0 RS12,12 / r |
| G-s2026-cbrt-mixed-014 | 276 / 3 / 2 RS3 / r | 17313 / 6 / 4 / c | 106 / 3 / 0 RS6 / r |
| G-s2026-cbrt-mixed-015 | 300 / 3 / 0 RS3,3 / r | 15545 / 18 / 4 / c | 124 / 3 / 0 RS3,3 / r |
| G-s2026-cbrt-mixed-016 | 245 / 3 / 2 RS3 / r | 11603 / 6 / 4 / c | 165 / 3 / 0 RS6 / r |
| G-s2026-cbrt-mixed-017 | - | - | 232 / 3 / 0 RS6,6 / r |
| G-s2026-cbrt-mixed-018 | - | - | 382 / 6 / 0 RS12,12 / r |
| G-s2026-cbrt-mixed-019 | 84 / 6 / 0 RS6 / r | - | 213 / 6 / 0 RS6,6 / r |
| G-s2026-cbrt-mixed-020 | - | - | 327 / 6 / 0 RS12,12 / r |
| G-s2026-cbrt-mixed-021 | - | - | 334 / 6 / 0 RS12,12 / r |
| G-s2026-cbrt-mixed-022 | 135 / 6 / 0 RS6 / r | 7795 / 12 / 4 / c | 249 / 6 / 0 RS6,6 / r |
| G-s2026-cbrt-mixed-023 | - | - | 310 / 6 / 0 RS12,12 / r |
| G-s2026-cbrt-mixed-024 | - | - | 336 / 6 / 0 RS12,12 / r |
| G-s2026-sqrt-klein-000 | 46 / 2 / 1 / r | 46 / 2 / 1 / r | 32 / 2 / 1 / r |
| G-s2026-sqrt-klein-001 | 195 / 4 / 1 RS4 / r | 8779 / 8 / 3 / c | 197 / 4 / 0 RS6,10 / r |
| G-s2026-sqrt-klein-002 | 67 / 2 / 2 / r | 109 / 2 / 2 / r | 186 / 4 / 4 / c |
| G-s2026-sqrt-klein-003 | 91 / 1 / 1 / r | 91 / 1 / 1 / r | 98 / 1 / 3 / r |
| G-s2026-sqrt-klein-004 | 90 / 2 / 1 / r | 94 / 2 / 1 / r | 996 / 4 / 3 / r |
| G-s2026-sqrt-klein-005 | 237 / 4 / 1 RS4 / r | - | 1423 / 8 / 0 RS18,24,72 / r |
| G-s2026-sqrt-klein-006 | 52 / 2 / 1 / r | 99 / 2 / 1 / r | 230 / 8 / 3 / c |
| G-s2026-sqrt-klein-007 | 57 / 2 / 1 / r | 57 / 2 / 1 / r | 50 / 2 / 1 / r |
| G-s2026-sqrt-klein-008 | 74 / 2 / 1 / r | 105 / 2 / 1 / r | 190 / 8 / 1 RS8 / r |
| G-s2026-sqrt-klein-009 | 51 / 2 / 1 / r | 71 / 2 / 1 / r | 419 / 8 / 3 / c |
| G-s2026-sqrt-klein-010 | 80 / 2 / 1 / r | 87 / 2 / 1 / r | 1578 / 4 / 3 / r |
| G-s2026-sqrt-klein-011 | 820 / 1 / 2 / r | 1466 / 1 / 3 / r | 640 / 8 / 4 RS8 / r |
| G-s2026-sqrt-klein-012 | 111 / 2 / 2 / r | 88 / 2 / 1 / r | 179 / 8 / 3 / c |
| G-s2026-sqrt-klein-013 | 62 / 2 / 2 / r | 67 / 2 / 2 / r | 57 / 2 / 2 / r |
| G-s2026-sqrt-klein-014 | 28 / 1 / 1 / r | 28 / 1 / 1 / r | 63 / 1 / 2 / r |
| G-s2026-sqrt-klein-015 | 23 / 1 / 1 / r | 23 / 1 / 1 / r | 23 / 1 / 1 / r |
| G-s2026-sqrt-klein-016 | 212 / 2 / 2 / r | 1894 / 4 / 2 / c | 327 / 4 / 6 / c |
| G-s2026-sqrt-klein-017 | 191 / 2 / 2 / r | 116 / 2 / 1 / r | 549 / 8 / 1 RS16 / r |
| G-s2026-sqrt-klein-018 | 29 / 1 / 1 / r | 29 / 1 / 1 / r | 21 / 1 / 1 / r |
| G-s2026-sqrt-klein-019 | 56 / 2 / 1 / r | 82 / 2 / 1 / r | 328 / 36 / 0 RS18,3,8 / r |
| G-s2026-sqrt-klein-020 | 108 / 2 / 1 / r | 204 / 2 / 1 / r | 196 / 2 / 3 / r |
| G-s2026-sqrt-klein-021 | 77 / 2 / 2 / r | 127 / 2 / 2 / r | 206 / 2 / 4 / r |
| G-s2026-sqrt-klein-022 | 39 / 2 / 1 / r | 88 / 2 / 1 / r | 166 / 4 / 3 / c |
| G-s2026-sqrt-klein-023 | 51 / 2 / 1 / r | 86 / 2 / 1 / r | 412 / 8 / 3 / c |
| G-s2026-sqrt-klein-024 | 82 / 2 / 2 / r | 126 / 2 / 2 / r | 233 / 4 / 4 / r |
| G-s2026-sqrt-mixed-000 | 141 / 2 / 2 / r | 115 / 2 / 1 / r | 182 / 2 / 3 / r |
| G-s2026-sqrt-mixed-001 | 11 / 1 / 0 / r | 11 / 1 / 0 / r | 11 / 1 / 0 / r |
| G-s2026-sqrt-mixed-002 | 35 / 1 / 0 / r | 61 / 1 / 0 / r | 34 / 1 / 0 / r |
| G-s2026-sqrt-mixed-003 | 83 / 2 / 1 / r | 128 / 2 / 1 / r | 263 / 4 / 3 / r |
| G-s2026-sqrt-mixed-004 | 272 / 2 / 4 / r | 1944 / 4 / 2 / c | 562 / 4 / 6 / r |
| G-s2026-sqrt-mixed-005 | 160 / 4 / 0 RS4 / r | 2325 / 4 / 2 / c | 328 / 8 / 0 RS4,16 / r |
| G-s2026-sqrt-mixed-006 | 199 / 2 / 2 / r | 155 / 2 / 1 / r | 414 / 8 / 3 / r |
| G-s2026-sqrt-mixed-007 | 68 / 1 / 0 / r | 153 / 1 / 0 / r | 68 / 1 / 0 / r |
| G-s2026-sqrt-mixed-008 | 369 / 4 / 0 RS4 / r | 7984 / 8 / 2 / c | 607 / 72 / 0 RS36,3,16 / r |
| G-s2026-sqrt-mixed-009 | 68 / 2 / 1 / r | 127 / 2 / 1 / r | 234 / 8 / 3 / c |
| G-s2026-sqrt-mixed-010 | 55 / 1 / 1 / r | 95 / 1 / 1 / r | 69 / 1 / 1 / r |
| G-s2026-sqrt-mixed-011 | 110 / 2 / 1 / r | 151 / 2 / 1 / r | 184 / 2 / 3 / r |
| G-s2026-sqrt-mixed-012 | 193 / 4 / 0 RS4 / r | 8139 / 8 / 2 / c | 458 / 8 / 0 RS4,16 / r |
| G-s2026-sqrt-mixed-013 | 11 / 1 / 0 / r | 11 / 1 / 0 / r | 11 / 1 / 0 / r |
| G-s2026-sqrt-mixed-014 | 415 / 2 / 1 / r | 1015 / 2 / 1 / r | 337 / 2 / 6 / r |
| G-s2026-sqrt-mixed-015 | 58 / 1 / 0 / r | 118 / 1 / 0 / r | 61 / 1 / 0 / r |
| G-s2026-sqrt-mixed-016 | 27 / 1 / 0 / r | 27 / 1 / 0 / r | 27 / 1 / 0 / r |
| G-s2026-sqrt-mixed-017 | 205 / 4 / 0 RS4 / r | 8475 / 8 / 2 / c | 374 / 8 / 0 RS4,16 / r |
| G-s2026-sqrt-mixed-018 | 44 / 1 / 1 / r | 56 / 1 / 1 / r | 42 / 1 / 1 / r |
| G-s2026-sqrt-mixed-019 | 91 / 2 / 1 / r | 119 / 2 / 1 / r | 275 / 4 / 3 / r |
| G-s2026-sqrt-mixed-020 | 171 / 2 / 2 / r | 163 / 2 / 2 / r | 223 / 2 / 5 / r |
| G-s2026-sqrt-mixed-021 | 54 / 1 / 1 / r | 84 / 1 / 1 / r | 213 / 4 / 3 / c |
| G-s2026-sqrt-mixed-022 | 67 / 2 / 1 / r | 115 / 2 / 1 / r | 220 / 4 / 3 / r |
| G-s2026-sqrt-mixed-023 | 26 / 1 / 0 / r | 26 / 1 / 0 / r | 26 / 1 / 0 / r |
| G-s2026-sqrt-mixed-024 | 17 / 1 / 0 / r | 17 / 1 / 0 / r | 17 / 1 / 0 / r |
| G-s2026-sqrt-order3-000 | 51 / 4 / 0 RS4 / r | 61 / 4 / 0 RS4 / r | 40 / 4 / 0 RS4 / r |
| G-s2026-sqrt-order3-001 | 32 / 2 / 1 / r | 47 / 2 / 1 / r | 49 / 2 / 1 / r |
| G-s2026-sqrt-order3-002 | 111 / 4 / 0 RS4 / r | 2703 / 8 / 2 / c | 56 / 4 / 0 RS4 / r |
| G-s2026-sqrt-order3-003 | 115 / 4 / 0 RS4 / r | 2719 / 8 / 2 / c | 77 / 4 / 0 RS4 / r |
| G-s2026-sqrt-order3-004 | 100 / 4 / 0 RS4 / r | 2711 / 8 / 2 / c | 75 / 4 / 0 RS4 / r |
| G-s2026-sqrt-order3-005 | 105 / 2 / 1 / r | 215 / 2 / 1 / r | 85 / 2 / 1 / r |
| G-s2026-sqrt-order3-006 | 55 / 2 / 2 / r | 277 / 4 / 2 / r | 55 / 2 / 2 / r |
| G-s2026-sqrt-order3-007 | 111 / 4 / 0 RS4 / r | 2703 / 8 / 2 / c | 56 / 4 / 0 RS4 / r |
| G-s2026-sqrt-order3-008 | 63 / 2 / 2 / r | 325 / 4 / 2 / c | 103 / 2 / 2 / r |
| G-s2026-sqrt-order3-009 | 41 / 2 / 1 / r | 41 / 2 / 1 / r | 32 / 2 / 1 / r |
| G-s2026-sqrt-order3-010 | 115 / 4 / 0 RS4 / r | 2719 / 8 / 2 / c | 56 / 4 / 0 RS4 / r |
| G-s2026-sqrt-order3-011 | 45 / 2 / 1 / r | 45 / 2 / 1 / r | 37 / 2 / 1 / r |
| G-s2026-sqrt-order3-012 | 78 / 2 / 1 / r | 82 / 2 / 1 / r | 58 / 2 / 1 / r |
| G-s2026-sqrt-order3-013 | 43 / 1 / 1 / r | 43 / 1 / 1 / r | 22 / 1 / 1 / r |
| G-s2026-sqrt-order3-014 | 45 / 1 / 1 / r | 45 / 1 / 1 / r | 40 / 1 / 1 / r |
| G-s2026-sqrt-order3-015 | 186 / 4 / 1 RS4 / r | 18653 / 16 / 3 / c | 588 / 4 / 0 RS6,12,24 / r |
| G-s2026-sqrt-order3-016 | 52 / 2 / 2 / r | 277 / 4 / 2 / r | 52 / 2 / 2 / r |
| G-s2026-sqrt-order3-017 | 69 / 2 / 1 / r | 69 / 2 / 1 / r | 37 / 2 / 1 / r |
| G-s2026-sqrt-order3-018 | 54 / 2 / 1 / r | 54 / 2 / 1 / r | 35 / 2 / 1 / r |
| G-s2026-sqrt-order3-019 | 32 / 2 / 1 / r | 49 / 2 / 1 / r | 48 / 2 / 1 / r |
| G-s2026-sqrt-order3-020 | 111 / 4 / 0 RS4 / r | 2703 / 8 / 2 / c | 56 / 4 / 0 RS4 / r |
| G-s2026-sqrt-order3-021 | 284 / 2 / 4 / r | 1126 / 4 / 3 / r | 375 / 36 / 0 RS18,3,12 / r |
| G-s2026-sqrt-order3-022 | 66 / 2 / 1 / r | 66 / 2 / 1 / r | 51 / 2 / 1 / r |
| G-s2026-sqrt-order3-023 | 52 / 2 / 1 / r | 52 / 2 / 1 / r | 37 / 2 / 1 / r |
| G-s2026-sqrt-order3-024 | 115 / 4 / 0 RS4 / r | 2719 / 8 / 2 / c | 77 / 4 / 0 RS4 / r |
| G-s2026-cbrt-second-level-000 | 1121 / 4 / 1 RS4 / r | 6238 / 4 / 2 / c | 537 / 4 / 0 RS6,24 / r |
| G-s2026-cbrt-second-level-001 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s2026-cbrt-second-level-002 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s2026-cbrt-second-level-003 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s2026-cbrt-second-level-004 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s2026-cbrt-second-level-005 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s2026-cbrt-second-level-006 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s2026-cbrt-second-level-007 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s2026-cbrt-second-level-008 | 1121 / 4 / 1 RS4 / r | 6238 / 4 / 2 / c | 537 / 4 / 0 RS6,24 / r |
| G-s2026-cbrt-second-level-009 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s2026-cbrt-second-level-010 | 1125 / 4 / 1 RS4 / r | 7633 / 4 / 2 / c | 537 / 4 / 0 RS6,24 / r |
| G-s2026-cbrt-second-level-011 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s2026-cbrt-second-level-012 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s2026-cbrt-second-level-013 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s2026-cbrt-second-level-014 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s2026-cbrt-second-level-015 | 1121 / 4 / 1 RS4 / r | 6238 / 4 / 2 / c | 537 / 4 / 0 RS6,24 / r |
| G-s2026-cbrt-second-level-016 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s2026-cbrt-second-level-017 | 1121 / 4 / 1 RS4 / r | 6238 / 4 / 2 / c | 537 / 4 / 0 RS6,24 / r |
| G-s2026-cbrt-second-level-018 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s2026-cbrt-second-level-019 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s2026-cbrt-second-level-020 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s2026-cbrt-second-level-021 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s2026-cbrt-second-level-022 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s2026-cbrt-second-level-023 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s2026-cbrt-second-level-024 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s7-hermite-exact-000 | 31 / 1 / 0 / r | 52 / 1 / 0 / r | 32 / 1 / 0 / r |
| G-s7-hermite-exact-001 | 16 / 1 / 0 / r | 16 / 1 / 0 / r | 16 / 1 / 0 / r |
| G-s7-hermite-exact-002 | 16 / 1 / 0 / r | 16 / 1 / 0 / r | 16 / 1 / 0 / r |
| G-s7-hermite-exact-003 | 31 / 1 / 0 / r | 52 / 1 / 0 / r | 32 / 1 / 0 / r |
| G-s7-hermite-exact-004 | 30 / 1 / 0 / r | 55 / 1 / 0 / r | 30 / 1 / 0 / r |
| G-s7-hermite-exact-005 | 31 / 1 / 0 / r | 52 / 1 / 0 / r | 32 / 1 / 0 / r |
| G-s7-hermite-exact-006 | 31 / 1 / 0 / r | 52 / 1 / 0 / r | 32 / 1 / 0 / r |
| G-s7-hermite-exact-007 | 23 / 1 / 0 / r | 40 / 1 / 0 / r | 24 / 1 / 0 / r |
| G-s7-hermite-exact-008 | 26 / 1 / 0 / r | 26 / 1 / 0 / r | 26 / 1 / 0 / r |
| G-s7-hermite-exact-009 | 26 / 1 / 0 / r | 46 / 1 / 0 / r | 27 / 1 / 0 / r |
| G-s7-hermite-exact-010 | 17 / 1 / 0 / r | 29 / 1 / 0 / r | 17 / 1 / 0 / r |
| G-s7-hermite-exact-011 | 26 / 1 / 0 / r | 26 / 1 / 0 / r | 26 / 1 / 0 / r |
| G-s7-hermite-exact-012 | 27 / 1 / 0 / r | 27 / 1 / 0 / r | 27 / 1 / 0 / r |
| G-s7-hermite-exact-013 | 47 / 1 / 0 / r | 49 / 1 / 0 / r | 49 / 1 / 0 / r |
| G-s7-hermite-exact-014 | 19 / 1 / 0 / r | 19 / 1 / 0 / r | 19 / 1 / 0 / r |
| G-s7-hermite-exact-015 | 15 / 1 / 0 / r | 15 / 1 / 0 / r | 15 / 1 / 0 / r |
| G-s7-hermite-exact-016 | 20 / 1 / 0 / r | 20 / 1 / 0 / r | 20 / 1 / 0 / r |
| G-s7-hermite-exact-017 | 22 / 1 / 0 / r | 22 / 1 / 0 / r | 22 / 1 / 0 / r |
| G-s7-hermite-exact-018 | 19 / 1 / 0 / r | 19 / 1 / 0 / r | 19 / 1 / 0 / r |
| G-s7-hermite-exact-019 | 25 / 1 / 0 / r | 39 / 1 / 0 / r | 25 / 1 / 0 / r |
| G-s7-hermite-exact-020 | 20 / 1 / 0 / r | 20 / 1 / 0 / r | 20 / 1 / 0 / r |
| G-s7-hermite-exact-021 | 17 / 1 / 0 / r | 17 / 1 / 0 / r | 17 / 1 / 0 / r |
| G-s7-hermite-exact-022 | 17 / 1 / 0 / r | 17 / 1 / 0 / r | 17 / 1 / 0 / r |
| G-s7-hermite-exact-023 | 25 / 1 / 0 / r | 39 / 1 / 0 / r | 25 / 1 / 0 / r |
| G-s7-hermite-exact-024 | 23 / 1 / 0 / r | 23 / 1 / 0 / r | 23 / 1 / 0 / r |
| G-s7-cbrt-symmetric-000 | - | - | 338 / 6 / 0 RS12,12 / r |
| G-s7-cbrt-symmetric-001 | - | - | 153 / 3 / 0 RS6,6 / r |
| G-s7-cbrt-symmetric-002 | 81 / 6 / 0 RS6 / r | - | 183 / 6 / 0 RS6,6 / r |
| G-s7-cbrt-symmetric-003 | 108 / 6 / 0 RS6 / r | 6246 / 12 / 4 / c | 212 / 6 / 0 RS6,6 / r |
| G-s7-cbrt-symmetric-004 | 83 / 6 / 0 RS6 / r | - | 195 / 6 / 0 RS6,6 / r |
| G-s7-cbrt-symmetric-005 | 384 / 3 / 2 RS3,3 / r | - | 247 / 3 / 3 RS3,3 / r |
| G-s7-cbrt-symmetric-006 | - | - | 198 / 6 / 0 RS6,6 / r |
| G-s7-cbrt-symmetric-007 | 128 / 6 / 0 RS6 / r | - | 229 / 6 / 0 RS6,6 / r |
| G-s7-cbrt-symmetric-008 | - | - | 289 / 6 / 0 RS12,12 / r |
| G-s7-cbrt-symmetric-009 | - | - | 297 / 6 / 0 RS3,12,12 / r |
| G-s7-cbrt-symmetric-010 | - | - | 319 / 6 / 0 RS12,12 / r |
| G-s7-cbrt-symmetric-011 | 356 / 3 / 2 RS3,3,3 / r | - | 123 / 3 / 0 RS6,6 / r |
| G-s7-cbrt-symmetric-012 | 90 / 6 / 0 RS6 / r | 1156 / 6 / 2 / c | 185 / 6 / 0 RS6,6 / r |
| G-s7-cbrt-symmetric-013 | 141 / 6 / 0 RS6 / r | 6121 / 12 / 4 / c | 249 / 6 / 0 RS6,6 / r |
| G-s7-cbrt-symmetric-014 | 82 / 3 / 0 RS3 / r | 375 / 6 / 2 / c | 189 / 6 / 0 RS6,6 / r |
| G-s7-cbrt-symmetric-015 | - | - | 381 / 6 / 0 RS3,12,12 / r |
| G-s7-cbrt-symmetric-016 | 103 / 3 / 0 RS3,3 / r | 5742 / 18 / 4 / c | 94 / 3 / 0 RS3,3 / r |
| G-s7-cbrt-symmetric-017 | - | - | 299 / 6 / 0 RS3,6,6 / r |
| G-s7-cbrt-symmetric-018 | - | - | 369 / 6 / 0 RS3,12,12 / r |
| G-s7-cbrt-symmetric-019 | - | - | 245 / 6 / 0 RS6,6 / r |
| G-s7-cbrt-symmetric-020 | 104 / 6 / 0 RS6 / r | - | 211 / 6 / 0 RS6,6 / r |
| G-s7-cbrt-symmetric-021 | 87 / 6 / 0 RS6 / r | - | 199 / 6 / 0 RS6,6 / r |
| G-s7-cbrt-symmetric-022 | - | - | 455 / 6 / 0 RS18,18 / r |
| G-s7-cbrt-symmetric-023 | 401 / 6 / 0 RS3,6 / r | - | 253 / 6 / 0 RS3,6,6 / r |
| G-s7-cbrt-symmetric-024 | - | - | 307 / 6 / 0 RS12,12 / r |
| G-s7-cbrt-mixed-000 | - | - | 390 / 6 / 0 RS12,12 / r |
| G-s7-cbrt-mixed-001 | 827 / 2 / 2 / r | 1681 / 4 / 2 / c | 340 / 2 / 6 / r |
| G-s7-cbrt-mixed-002 | - | - | 514 / 8 / 6 / c |
| G-s7-cbrt-mixed-003 | 65 / 6 / 0 RS6 / r | 7223 / 12 / 2 / c | 159 / 6 / 0 RS6,6 / r |
| G-s7-cbrt-mixed-004 | - | - | 216 / 6 / 0 RS6,6 / r |
| G-s7-cbrt-mixed-005 | - | - | 390 / 6 / 0 RS12,12 / r |
| G-s7-cbrt-mixed-006 | 146 / 6 / 0 RS6 / r | - | 277 / 6 / 0 RS6,6 / r |
| G-s7-cbrt-mixed-007 | 117 / 6 / 0 RS6 / r | - | 251 / 6 / 0 RS6,6 / r |
| G-s7-cbrt-mixed-008 | - | - | 355 / 6 / 0 RS12,12 / r |
| G-s7-cbrt-mixed-009 | 304 / 3 / 0 RS3,3 / r | 13188 / 18 / 4 / c | 127 / 3 / 0 RS3,3 / r |
| G-s7-cbrt-mixed-010 | - | - | 259 / 6 / 0 RS6,6 / r |
| G-s7-cbrt-mixed-011 | - | - | 383 / 6 / 0 RS3,12,12 / r |
| G-s7-cbrt-mixed-012 | - | - | 259 / 6 / 0 RS6,6 / r |
| G-s7-cbrt-mixed-013 | - | - | 444 / 6 / 0 RS3,12,12 / r |
| G-s7-cbrt-mixed-014 | 2485 / 2 / 2 / r | 6529 / 4 / 2 / c | 254 / 2 / 6 / r |
| G-s7-cbrt-mixed-015 | - | - | 231 / 6 / 0 RS12,12 / r |
| G-s7-cbrt-mixed-016 | - | - | 269 / 6 / 0 RS3,9,9 / r |
| G-s7-cbrt-mixed-017 | - | - | 323 / 6 / 0 RS12,12 / r |
| G-s7-cbrt-mixed-018 | 169 / 3 / 2 RS3 / r | 13798 / 6 / 4 / c | 208 / 3 / 3 RS3 / r |
| G-s7-cbrt-mixed-019 | - | - | 397 / 6 / 0 RS3,12,12 / r |
| G-s7-cbrt-mixed-020 | - | - | 330 / 6 / 0 RS12,12 / r |
| G-s7-cbrt-mixed-021 | 77 / 3 / 0 RS3 / r | 422 / 6 / 2 / c | 192 / 6 / 0 RS6,6 / r |
| G-s7-cbrt-mixed-022 | - | - | 250 / 6 / 0 RS6,6 / r |
| G-s7-cbrt-mixed-023 | - | - | 221 / 6 / 0 RS6,6 / r |
| G-s7-cbrt-mixed-024 | - | - | 319 / 6 / 0 RS12,12 / r |
| G-s7-sqrt-klein-000 | 145 / 2 / 2 / r | 2669 / 4 / 2 / c | 691 / 4 / 0 RS8,12,32 / r |
| G-s7-sqrt-klein-001 | 108 / 2 / 2 / r | 1008 / 4 / 2 / r | 268 / 8 / 4 / c |
| G-s7-sqrt-klein-002 | 138 / 2 / 2 / r | 1042 / 4 / 2 / c | 147 / 2 / 4 / r |
| G-s7-sqrt-klein-003 | 25 / 1 / 1 / r | 25 / 1 / 1 / r | 23 / 1 / 1 / r |
| G-s7-sqrt-klein-004 | 59 / 2 / 1 / r | 111 / 2 / 1 / r | 214 / 4 / 3 / r |
| G-s7-sqrt-klein-005 | 50 / 1 / 1 / r | 64 / 1 / 1 / r | 528 / 4 / 5 RS6,8 / c |
| G-s7-sqrt-klein-006 | 369 / 4 / 0 RS4 / r | 8093 / 8 / 2 / c | 1297 / 16 / 0 RS4,32 / r |
| G-s7-sqrt-klein-007 | 55 / 2 / 1 / r | 101 / 2 / 1 / r | 212 / 4 / 3 / r |
| G-s7-sqrt-klein-008 | 57 / 2 / 1 / r | 103 / 2 / 1 / r | 220 / 4 / 3 / r |
| G-s7-sqrt-klein-009 | 24 / 1 / 0 / r | 28 / 1 / 0 / r | 28 / 1 / 0 / r |
| G-s7-sqrt-klein-010 | 173 / 2 / 2 / r | 1706 / 4 / 2 / c | 569 / 4 / 5 RS6,12 / c |
| G-s7-sqrt-klein-011 | 285 / 2 / 3 / r | 1914 / 4 / 2 / c | 1121 / 8 / 2 RS26 / r |
| G-s7-sqrt-klein-012 | 506 / 4 / 1 RS4 / r | - | 1884 / 16 / 0 RS6,48 / r |
| G-s7-sqrt-klein-013 | 46 / 2 / 1 / r | 75 / 2 / 1 / r | 328 / 36 / 0 RS18,3,8 / r |
| G-s7-sqrt-klein-014 | 170 / 2 / 1 / r | 170 / 2 / 1 / r | 822 / 8 / 4 RS6,8 / c |
| G-s7-sqrt-klein-015 | 70 / 2 / 1 / r | 108 / 2 / 1 / r | 133 / 2 / 3 / r |
| G-s7-sqrt-klein-016 | 173 / 4 / 0 RS4 / r | 8221 / 8 / 2 / c | 178 / 4 / 0 RS4,8 / r |
| G-s7-sqrt-klein-017 | 181 / 4 / 0 RS4 / r | 8081 / 8 / 2 / c | 614 / 72 / 0 RS36,3,16 / r |
| G-s7-sqrt-klein-018 | 50 / 2 / 1 / r | 93 / 2 / 1 / r | 134 / 4 / 3 / c |
| G-s7-sqrt-klein-019 | 95 / 2 / 2 / r | 76 / 2 / 1 / r | 71 / 2 / 2 / r |
| G-s7-sqrt-klein-020 | 58 / 2 / 1 / r | 102 / 2 / 1 / r | 282 / 4 / 3 / r |
| G-s7-sqrt-klein-021 | 171 / 2 / 2 / r | 1869 / 4 / 2 / c | 282 / 2 / 6 / r |
| G-s7-sqrt-klein-022 | 268 / 4 / 1 RS4 / r | 8852 / 8 / 3 / c | 226 / 4 / 0 RS6,12 / r |
| G-s7-sqrt-klein-023 | 60 / 2 / 1 / r | 84 / 2 / 1 / r | 337 / 4 / 3 / r |
| G-s7-sqrt-klein-024 | 72 / 2 / 1 / r | 83 / 2 / 1 / r | 717 / 8 / 4 RS6,8 / c |
| G-s7-sqrt-mixed-000 | 17 / 1 / 0 / r | 17 / 1 / 0 / r | 17 / 1 / 0 / r |
| G-s7-sqrt-mixed-001 | 214 / 2 / 2 / r | 133 / 2 / 1 / r | 317 / 8 / 3 / c |
| G-s7-sqrt-mixed-002 | 115 / 2 / 1 / r | 116 / 2 / 1 / r | 465 / 16 / 3 / c |
| G-s7-sqrt-mixed-003 | 66 / 1 / 1 / r | 89 / 1 / 1 / r | 96 / 1 / 2 / r |
| G-s7-sqrt-mixed-004 | 62 / 2 / 1 / r | 62 / 2 / 1 / r | 52 / 2 / 1 / r |
| G-s7-sqrt-mixed-005 | 123 / 2 / 1 / r | 154 / 2 / 1 / r | 473 / 8 / 3 / c |
| G-s7-sqrt-mixed-006 | 672 / 4 / 2 RS4 / r | - | 1266 / 16 / 0 RS6,48 / r |
| G-s7-sqrt-mixed-007 | 45 / 1 / 1 / r | 45 / 1 / 1 / r | 71 / 1 / 2 / r |
| G-s7-sqrt-mixed-008 | 106 / 2 / 1 / r | 159 / 2 / 1 / r | 287 / 8 / 3 / c |
| G-s7-sqrt-mixed-009 | 113 / 4 / 0 RS4 / r | 7551 / 8 / 2 / c | 995 / 4 / 0 RS12,16,48 / r |
| G-s7-sqrt-mixed-010 | 48 / 1 / 1 / r | 62 / 1 / 1 / r | 46 / 1 / 1 / r |
| G-s7-sqrt-mixed-011 | 121 / 1 / 1 / r | 121 / 1 / 1 / r | 244 / 2 / 3 / r |
| G-s7-sqrt-mixed-012 | 131 / 2 / 1 / r | 198 / 2 / 1 / r | 281 / 8 / 3 / c |
| G-s7-sqrt-mixed-013 | 79 / 1 / 1 / r | 106 / 1 / 1 / r | 566 / 4 / 5 RS6,8 / c |
| G-s7-sqrt-mixed-014 | 274 / 4 / 1 RS4 / r | - | 758 / 8 / 0 RS6,22 / r |
| G-s7-sqrt-mixed-015 | 33 / 1 / 0 / r | 42 / 1 / 0 / r | 30 / 1 / 0 / r |
| G-s7-sqrt-mixed-016 | 122 / 2 / 2 / r | 1661 / 4 / 2 / c | 976 / 4 / 0 RS12,16,48 / r |
| G-s7-sqrt-mixed-017 | 298 / 4 / 1 RS4 / r | 8472 / 8 / 3 / c | 258 / 4 / 0 RS6,12 / r |
| G-s7-sqrt-mixed-018 | 46 / 1 / 1 / r | 46 / 1 / 1 / r | 41 / 1 / 1 / r |
| G-s7-sqrt-mixed-019 | 267 / 4 / 1 RS4 / r | 17235 / 8 / 3 / c | 412 / 8 / 0 RS6,16 / r |
| G-s7-sqrt-mixed-020 | 31 / 1 / 0 / r | 56 / 1 / 0 / r | 32 / 1 / 0 / r |
| G-s7-sqrt-mixed-021 | 68 / 2 / 1 / r | 131 / 2 / 1 / r | 217 / 8 / 3 / c |
| G-s7-sqrt-mixed-022 | 48 / 1 / 0 / r | 49 / 1 / 0 / r | 49 / 1 / 0 / r |
| G-s7-sqrt-mixed-023 | 315 / 4 / 1 RS4 / r | - | 252 / 4 / 0 RS6,12 / r |
| G-s7-sqrt-mixed-024 | 176 / 2 / 2 / r | 231 / 2 / 2 / r | 275 / 2 / 6 / r |
| G-s7-sqrt-order3-000 | 45 / 1 / 1 / r | 45 / 1 / 1 / r | 40 / 1 / 1 / r |
| G-s7-sqrt-order3-001 | 27 / 2 / 1 / r | 51 / 2 / 1 / r | 35 / 2 / 1 / r |
| G-s7-sqrt-order3-002 | 219 / 2 / 2 / r | 124 / 2 / 1 / r | 66 / 2 / 2 / r |
| G-s7-sqrt-order3-003 | 132 / 2 / 2 / r | 190 / 2 / 2 / r | 88 / 2 / 2 / r |
| G-s7-sqrt-order3-004 | 116 / 2 / 3 / r | 5302 / 8 / 3 / c | 564 / 4 / 5 RS6,12 / c |
| G-s7-sqrt-order3-005 | 64 / 2 / 1 / r | 64 / 2 / 1 / r | 32 / 2 / 1 / r |
| G-s7-sqrt-order3-006 | 110 / 2 / 2 / r | 409 / 4 / 2 / r | 114 / 2 / 2 / r |
| G-s7-sqrt-order3-007 | 113 / 4 / 0 RS4 / r | 2719 / 8 / 2 / c | 56 / 4 / 0 RS4 / r |
| G-s7-sqrt-order3-008 | 66 / 4 / 1 / r | 66 / 4 / 1 / r | 38 / 2 / 1 / r |
| G-s7-sqrt-order3-009 | 39 / 1 / 1 / r | 39 / 1 / 1 / r | 20 / 1 / 1 / r |
| G-s7-sqrt-order3-010 | 55 / 2 / 1 / r | 55 / 2 / 1 / r | 48 / 2 / 1 / r |
| G-s7-sqrt-order3-011 | 83 / 2 / 1 / r | 92 / 2 / 1 / r | 64 / 2 / 1 / r |
| G-s7-sqrt-order3-012 | 71 / 2 / 2 / r | 319 / 4 / 2 / r | 71 / 2 / 2 / r |
| G-s7-sqrt-order3-013 | 106 / 2 / 2 / r | 106 / 2 / 2 / r | 58 / 2 / 2 / r |
| G-s7-sqrt-order3-014 | 62 / 2 / 1 / r | 81 / 2 / 1 / r | 62 / 2 / 1 / r |
| G-s7-sqrt-order3-015 | 39 / 2 / 1 / r | 39 / 2 / 1 / r | 29 / 2 / 1 / r |
| G-s7-sqrt-order3-016 | 198 / 2 / 3 / r | 1006 / 4 / 2 / c | 346 / 36 / 0 RS18,3,10 / r |
| G-s7-sqrt-order3-017 | 124 / 2 / 1 / r | 229 / 2 / 1 / r | 119 / 2 / 1 / r |
| G-s7-sqrt-order3-018 | 170 / 2 / 2 / r | 1108 / 4 / 2 / c | 714 / 8 / 5 RS6,10 / c |
| G-s7-sqrt-order3-019 | 34 / 2 / 1 / r | 51 / 2 / 1 / r | 51 / 2 / 1 / r |
| G-s7-sqrt-order3-020 | 68 / 1 / 2 / r | 74 / 1 / 2 / r | 49 / 1 / 2 / r |
| G-s7-sqrt-order3-021 | 94 / 2 / 2 / r | 1047 / 4 / 2 / c | 547 / 4 / 0 RS6,10,24 / r |
| G-s7-sqrt-order3-022 | 25 / 2 / 1 / r | 49 / 2 / 1 / r | 33 / 2 / 1 / r |
| G-s7-sqrt-order3-023 | 173 / 2 / 3 / r | 1119 / 4 / 3 / c | 391 / 36 / 0 RS18,3,12 / r |
| G-s7-sqrt-order3-024 | 136 / 2 / 2 / r | 140 / 2 / 2 / r | 86 / 2 / 2 / r |
| G-s7-cbrt-second-level-000 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s7-cbrt-second-level-001 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s7-cbrt-second-level-002 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s7-cbrt-second-level-003 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s7-cbrt-second-level-004 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s7-cbrt-second-level-005 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s7-cbrt-second-level-006 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s7-cbrt-second-level-007 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s7-cbrt-second-level-008 | 1125 / 4 / 1 RS4 / r | 7633 / 4 / 2 / c | 537 / 4 / 0 RS6,24 / r |
| G-s7-cbrt-second-level-009 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s7-cbrt-second-level-010 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s7-cbrt-second-level-011 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s7-cbrt-second-level-012 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s7-cbrt-second-level-013 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s7-cbrt-second-level-014 | 487 / 6 / 0 RS6 / r | 7365 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s7-cbrt-second-level-015 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s7-cbrt-second-level-016 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s7-cbrt-second-level-017 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s7-cbrt-second-level-018 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s7-cbrt-second-level-019 | 1125 / 4 / 1 RS4 / r | 7633 / 4 / 2 / c | 537 / 4 / 0 RS6,24 / r |
| G-s7-cbrt-second-level-020 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s7-cbrt-second-level-021 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s7-cbrt-second-level-022 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s7-cbrt-second-level-023 | 487 / 6 / 0 RS6 / r | 7365 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s7-cbrt-second-level-024 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s11-hermite-exact-000 | 24 / 1 / 0 / r | 24 / 1 / 0 / r | 24 / 1 / 0 / r |
| G-s11-hermite-exact-001 | 24 / 1 / 0 / r | 24 / 1 / 0 / r | 24 / 1 / 0 / r |
| G-s11-hermite-exact-002 | 36 / 1 / 0 / r | 62 / 1 / 0 / r | 37 / 1 / 0 / r |
| G-s11-hermite-exact-003 | 26 / 1 / 0 / r | 26 / 1 / 0 / r | 26 / 1 / 0 / r |
| G-s11-hermite-exact-004 | 24 / 1 / 0 / r | 24 / 1 / 0 / r | 24 / 1 / 0 / r |
| G-s11-hermite-exact-005 | 22 / 1 / 0 / r | 38 / 1 / 0 / r | 23 / 1 / 0 / r |
| G-s11-hermite-exact-006 | 31 / 1 / 0 / r | 52 / 1 / 0 / r | 32 / 1 / 0 / r |
| G-s11-hermite-exact-007 | 31 / 1 / 0 / r | 52 / 1 / 0 / r | 32 / 1 / 0 / r |
| G-s11-hermite-exact-008 | 16 / 1 / 0 / r | 26 / 1 / 0 / r | 17 / 1 / 0 / r |
| G-s11-hermite-exact-009 | 23 / 1 / 0 / r | 41 / 1 / 0 / r | 23 / 1 / 0 / r |
| G-s11-hermite-exact-010 | 19 / 1 / 0 / r | 19 / 1 / 0 / r | 19 / 1 / 0 / r |
| G-s11-hermite-exact-011 | 22 / 1 / 0 / r | 22 / 1 / 0 / r | 22 / 1 / 0 / r |
| G-s11-hermite-exact-012 | 24 / 1 / 0 / r | 24 / 1 / 0 / r | 24 / 1 / 0 / r |
| G-s11-hermite-exact-013 | 21 / 1 / 0 / r | 21 / 1 / 0 / r | 21 / 1 / 0 / r |
| G-s11-hermite-exact-014 | 24 / 1 / 0 / r | 42 / 1 / 0 / r | 25 / 1 / 0 / r |
| G-s11-hermite-exact-015 | 19 / 1 / 0 / r | 19 / 1 / 0 / r | 19 / 1 / 0 / r |
| G-s11-hermite-exact-016 | 22 / 1 / 0 / r | 22 / 1 / 0 / r | 22 / 1 / 0 / r |
| G-s11-hermite-exact-017 | 31 / 1 / 0 / r | 31 / 1 / 0 / r | 31 / 1 / 0 / r |
| G-s11-hermite-exact-018 | 17 / 1 / 0 / r | 17 / 1 / 0 / r | 17 / 1 / 0 / r |
| G-s11-hermite-exact-019 | 21 / 1 / 0 / r | 21 / 1 / 0 / r | 21 / 1 / 0 / r |
| G-s11-hermite-exact-020 | 20 / 1 / 0 / r | 20 / 1 / 0 / r | 20 / 1 / 0 / r |
| G-s11-hermite-exact-021 | 38 / 1 / 0 / r | 38 / 1 / 0 / r | 38 / 1 / 0 / r |
| G-s11-hermite-exact-022 | 28 / 1 / 0 / r | 45 / 1 / 0 / r | 28 / 1 / 0 / r |
| G-s11-hermite-exact-023 | 36 / 1 / 0 / r | 36 / 1 / 0 / r | 36 / 1 / 0 / r |
| G-s11-hermite-exact-024 | 26 / 1 / 0 / r | 46 / 1 / 0 / r | 27 / 1 / 0 / r |
| G-s11-cbrt-symmetric-000 | - | - | 347 / 6 / 0 RS12,12 / r |
| G-s11-cbrt-symmetric-001 | 235 / 2 / 2 / r | 416 / 2 / 2 / r | 180 / 2 / 3 / r |
| G-s11-cbrt-symmetric-002 | - | - | 309 / 6 / 0 RS12,12 / r |
| G-s11-cbrt-symmetric-003 | 35 / 3 / 0 RS3 / r | 257 / 6 / 2 / c | 165 / 6 / 0 RS6,6 / r |
| G-s11-cbrt-symmetric-004 | 101 / 6 / 0 RS6 / r | 9561 / 6 / 2 / c | 222 / 6 / 0 RS6,6 / r |
| G-s11-cbrt-symmetric-005 | 75 / 6 / 0 RS6 / r | 6658 / 12 / 4 / c | 181 / 6 / 0 RS6,6 / r |
| G-s11-cbrt-symmetric-006 | 142 / 6 / 0 RS6 / r | - | 249 / 6 / 0 RS6,6 / r |
| G-s11-cbrt-symmetric-007 | 313 / 6 / 0 RS3,6 / r | - | 217 / 6 / 0 RS3,6,6 / r |
| G-s11-cbrt-symmetric-008 | - | - | 365 / 6 / 0 RS12,12 / r |
| G-s11-cbrt-symmetric-009 | - | - | 459 / 6 / 0 RS3,18,18 / r |
| G-s11-cbrt-symmetric-010 | 92 / 3 / 0 RS3 / r | 363 / 6 / 2 / c | 113 / 3 / 0 RS3,3 / r |
| G-s11-cbrt-symmetric-011 | 59 / 3 / 0 RS3 / r | 294 / 6 / 2 / c | 101 / 3 / 0 RS3,3 / r |
| G-s11-cbrt-symmetric-012 | 140 / 3 / 2 RS3 / r | 7382 / 6 / 4 / c | 77 / 3 / 0 RS6 / r |
| G-s11-cbrt-symmetric-013 | - | - | 340 / 6 / 0 RS12,12 / r |
| G-s11-cbrt-symmetric-014 | 1134 / 2 / 4 / r | 611 / 2 / 2 / r | 137 / 3 / 0 RS3,3 / r |
| G-s11-cbrt-symmetric-015 | 77 / 6 / 0 RS6 / r | - | 185 / 6 / 0 RS6,6 / r |
| G-s11-cbrt-symmetric-016 | 111 / 3 / 0 RS3,3,3 / r | - | 103 / 3 / 0 RS3,6 / r |
| G-s11-cbrt-symmetric-017 | 73 / 6 / 0 RS6 / r | - | 189 / 6 / 0 RS6,6 / r |
| G-s11-cbrt-symmetric-018 | 1481 / 3 / 3 RS3 / r | 59004 / 6 / 4 / c | 193 / 3 / 3 RS6 / r |
| G-s11-cbrt-symmetric-019 | 475 / 6 / 0 RS3,6 / r | - | 315 / 6 / 0 RS3,6,6 / r |
| G-s11-cbrt-symmetric-020 | - | - | 379 / 6 / 0 RS3,12,12 / r |
| G-s11-cbrt-symmetric-021 | 83 / 6 / 0 RS6 / r | - | 199 / 6 / 0 RS6,6 / r |
| G-s11-cbrt-symmetric-022 | 122 / 6 / 0 RS6 / r | - | 229 / 6 / 0 RS6,6 / r |
| G-s11-cbrt-symmetric-023 | - | - | 272 / 6 / 0 RS6,6 / r |
| G-s11-cbrt-symmetric-024 | - | - | 433 / 6 / 0 RS18,18 / r |
| G-s11-cbrt-mixed-000 | 115 / 3 / 0 RS3 / r | 575 / 6 / 2 / c | 231 / 6 / 0 RS6,6 / r |
| G-s11-cbrt-mixed-001 | - | - | 192 / 3 / 0 RS6,6 / r |
| G-s11-cbrt-mixed-002 | 108 / 6 / 0 RS3,6 / r | - | 228 / 6 / 0 RS3,6,6 / r |
| G-s11-cbrt-mixed-003 | 153 / 6 / 0 RS6 / r | - | 254 / 6 / 0 RS6,6 / r |
| G-s11-cbrt-mixed-004 | - | - | 345 / 6 / 0 RS12,12 / r |
| G-s11-cbrt-mixed-005 | - | - | 333 / 6 / 0 RS12,12 / r |
| G-s11-cbrt-mixed-006 | 394 / 3 / 2 RS3,3 / r | - | 251 / 3 / 3 RS3,3 / r |
| G-s11-cbrt-mixed-007 | - | - | 223 / 6 / 0 RS6,6 / r |
| G-s11-cbrt-mixed-008 | 163 / 3 / 2 RS3 / r | 11186 / 6 / 4 / c | 80 / 3 / 0 RS6 / r |
| G-s11-cbrt-mixed-009 | 109 / 6 / 0 RS6 / r | - | 211 / 6 / 0 RS6,6 / r |
| G-s11-cbrt-mixed-010 | - | - | 366 / 6 / 0 RS12,12 / r |
| G-s11-cbrt-mixed-011 | - | - | 330 / 6 / 0 RS12,12 / r |
| G-s11-cbrt-mixed-012 | - | - | 321 / 6 / 0 RS12,12 / r |
| G-s11-cbrt-mixed-013 | - | - | 309 / 6 / 0 RS3,6,6 / r |
| G-s11-cbrt-mixed-014 | 446 / 6 / 0 RS3,6 / r | - | 317 / 6 / 0 RS3,6,6 / r |
| G-s11-cbrt-mixed-015 | - | - | 237 / 6 / 0 RS6,6 / r |
| G-s11-cbrt-mixed-016 | 114 / 3 / 0 RS3 / r | 549 / 6 / 2 / c | 229 / 6 / 0 RS6,6 / r |
| G-s11-cbrt-mixed-017 | 390 / 6 / 0 RS3,6 / r | - | 255 / 6 / 0 RS3,6,6 / r |
| G-s11-cbrt-mixed-018 | - | - | 362 / 6 / 0 RS12,12 / r |
| G-s11-cbrt-mixed-019 | 87 / 3 / 0 RS3 / r | 363 / 6 / 2 / c | 152 / 3 / 0 RS3,3 / r |
| G-s11-cbrt-mixed-020 | 148 / 4 / 1 RS3,4 / r | - | 416 / 8 / 6 RS3 / c |
| G-s11-cbrt-mixed-021 | - | - | 385 / 6 / 0 RS3,12,12 / r |
| G-s11-cbrt-mixed-022 | - | - | 322 / 6 / 0 RS12,12 / r |
| G-s11-cbrt-mixed-023 | - | - | 401 / 6 / 0 RS3,12,12 / r |
| G-s11-cbrt-mixed-024 | 314 / 3 / 0 RS3,3 / r | 13249 / 18 / 4 / c | 135 / 3 / 0 RS3,3 / r |
| G-s11-sqrt-klein-000 | 121 / 2 / 2 / r | 90 / 2 / 1 / r | 310 / 4 / 3 / r |
| G-s11-sqrt-klein-001 | 42 / 2 / 1 / r | 99 / 2 / 1 / r | 603 / 8 / 5 RS6,8 / c |
| G-s11-sqrt-klein-002 | 90 / 1 / 1 / r | 90 / 1 / 1 / r | 112 / 1 / 3 / r |
| G-s11-sqrt-klein-003 | 55 / 2 / 1 / r | 106 / 2 / 1 / r | 295 / 8 / 3 / c |
| G-s11-sqrt-klein-004 | 116 / 2 / 2 / r | 88 / 2 / 1 / r | 384 / 4 / 3 / r |
| G-s11-sqrt-klein-005 | 125 / 4 / 2 / r | 1026 / 4 / 2 / c | 219 / 4 / 5 / r |
| G-s11-sqrt-klein-006 | 68 / 2 / 1 / r | 68 / 2 / 1 / r | 65 / 2 / 1 / r |
| G-s11-sqrt-klein-007 | 165 / 4 / 0 RS4 / r | 8093 / 8 / 2 / c | 315 / 8 / 0 RS4,16 / r |
| G-s11-sqrt-klein-008 | 191 / 2 / 2 / r | 114 / 2 / 1 / r | 396 / 8 / 3 / r |
| G-s11-sqrt-klein-009 | 173 / 4 / 0 RS4 / r | 8221 / 8 / 2 / c | 173 / 4 / 0 RS4,8 / r |
| G-s11-sqrt-klein-010 | 29 / 1 / 1 / r | 29 / 1 / 1 / r | 23 / 1 / 1 / r |
| G-s11-sqrt-klein-011 | 81 / 2 / 1 / r | 161 / 2 / 1 / r | 354 / 36 / 0 RS18,3,8 / r |
| G-s11-sqrt-klein-012 | 181 / 4 / 0 RS4 / r | 8349 / 8 / 2 / c | 1036 / 8 / 0 RS12,16,48 / r |
| G-s11-sqrt-klein-013 | 179 / 2 / 2 / r | 89 / 2 / 1 / r | 346 / 8 / 1 RS8 / r |
| G-s11-sqrt-klein-014 | 189 / 4 / 0 RS4 / r | 8011 / 8 / 2 / c | 344 / 8 / 0 RS4,8 / r |
| G-s11-sqrt-klein-015 | 46 / 1 / 0 / r | 84 / 1 / 0 / r | 45 / 1 / 0 / r |
| G-s11-sqrt-klein-016 | 114 / 1 / 1 / r | 146 / 1 / 1 / r | 290 / 4 / 5 / c |
| G-s11-sqrt-klein-017 | 81 / 2 / 1 / r | 105 / 2 / 1 / r | 301 / 8 / 3 / c |
| G-s11-sqrt-klein-018 | 41 / 1 / 0 / r | 79 / 1 / 0 / r | 43 / 1 / 0 / r |
| G-s11-sqrt-klein-019 | 97 / 1 / 1 / r | 97 / 1 / 1 / r | 239 / 4 / 3 / c |
| G-s11-sqrt-klein-020 | 117 / 4 / 2 / r | 87 / 4 / 1 / r | 359 / 8 / 3 / c |
| G-s11-sqrt-klein-021 | 55 / 2 / 1 / r | 110 / 2 / 1 / r | 219 / 2 / 3 / r |
| G-s11-sqrt-klein-022 | 1547 / 2 / 1 RS2 / r | 2407 / 2 / 3 / r | 9097 / 4 / 10 / c |
| G-s11-sqrt-klein-023 | 39 / 2 / 1 / r | 87 / 2 / 1 / r | 167 / 4 / 3 / c |
| G-s11-sqrt-klein-024 | 161 / 4 / 0 RS4 / r | 8093 / 8 / 2 / c | 329 / 8 / 0 RS4,16 / r |
| G-s11-sqrt-mixed-000 | 71 / 1 / 0 / r | 181 / 1 / 0 / r | 70 / 1 / 0 / r |
| G-s11-sqrt-mixed-001 | 33 / 1 / 0 / r | 56 / 1 / 0 / r | 34 / 1 / 0 / r |
| G-s11-sqrt-mixed-002 | 102 / 2 / 2 / r | 146 / 2 / 2 / r | 263 / 4 / 4 / r |
| G-s11-sqrt-mixed-003 | 36 / 1 / 0 / r | 62 / 1 / 0 / r | 37 / 1 / 0 / r |
| G-s11-sqrt-mixed-004 | 43 / 1 / 0 / r | 43 / 1 / 0 / r | 43 / 1 / 0 / r |
| G-s11-sqrt-mixed-005 | 55 / 1 / 0 / r | 113 / 1 / 0 / r | 55 / 1 / 0 / r |
| G-s11-sqrt-mixed-006 | 34 / 1 / 0 / r | 57 / 1 / 0 / r | 34 / 1 / 0 / r |
| G-s11-sqrt-mixed-007 | 75 / 2 / 1 / r | 121 / 2 / 1 / r | 235 / 4 / 3 / r |
| G-s11-sqrt-mixed-008 | 95 / 2 / 2 / r | 1055 / 4 / 2 / c | 231 / 4 / 4 / r |
| G-s11-sqrt-mixed-009 | 88 / 2 / 1 / r | 122 / 2 / 1 / r | 146 / 2 / 3 / r |
| G-s11-sqrt-mixed-010 | 229 / 4 / 1 RS4 / r | 32724 / 16 / 3 / c | 1388 / 8 / 0 RS18,24,68 / r |
| G-s11-sqrt-mixed-011 | 238 / 2 / 2 / r | 147 / 2 / 1 / r | 473 / 8 / 3 / c |
| G-s11-sqrt-mixed-012 | 104 / 2 / 1 / r | 153 / 2 / 1 / r | 342 / 8 / 3 / c |
| G-s11-sqrt-mixed-013 | 88 / 2 / 1 / r | 128 / 2 / 1 / r | 737 / 8 / 4 RS6,8 / c |
| G-s11-sqrt-mixed-014 | 293 / 4 / 4 / r | 1969 / 4 / 2 / c | 602 / 4 / 6 / r |
| G-s11-sqrt-mixed-015 | 183 / 2 / 1 / r | 155 / 2 / 1 / r | 374 / 8 / 3 / c |
| G-s11-sqrt-mixed-016 | 85 / 2 / 1 / r | 115 / 2 / 1 / r | 1204 / 8 / 3 / c |
| G-s11-sqrt-mixed-017 | 19 / 1 / 0 / r | 19 / 1 / 0 / r | 19 / 1 / 0 / r |
| G-s11-sqrt-mixed-018 | 43 / 1 / 1 / r | 43 / 1 / 1 / r | 40 / 1 / 1 / r |
| G-s11-sqrt-mixed-019 | 91 / 2 / 1 / r | 107 / 2 / 1 / r | 547 / 4 / 0 RS6,8,24 / r |
| G-s11-sqrt-mixed-020 | 389 / 2 / 4 / r | 1953 / 4 / 2 / r | 1000 / 8 / 2 RS32 / r |
| G-s11-sqrt-mixed-021 | 50 / 1 / 1 / r | 62 / 1 / 1 / r | 45 / 1 / 1 / r |
| G-s11-sqrt-mixed-022 | 35 / 1 / 0 / r | 35 / 1 / 0 / r | 35 / 1 / 0 / r |
| G-s11-sqrt-mixed-023 | 34 / 1 / 0 / r | 58 / 1 / 0 / r | 35 / 1 / 0 / r |
| G-s11-sqrt-mixed-024 | 29 / 1 / 0 / r | 48 / 1 / 0 / r | 30 / 1 / 0 / r |
| G-s11-sqrt-order3-000 | 77 / 2 / 1 / r | 81 / 2 / 1 / r | 64 / 2 / 1 / r |
| G-s11-sqrt-order3-001 | 87 / 1 / 1 / r | 130 / 1 / 1 / r | 82 / 1 / 1 / r |
| G-s11-sqrt-order3-002 | 111 / 4 / 0 RS4 / r | 2703 / 8 / 2 / c | 56 / 4 / 0 RS4 / r |
| G-s11-sqrt-order3-003 | 80 / 2 / 1 / r | 90 / 2 / 1 / r | 60 / 2 / 1 / r |
| G-s11-sqrt-order3-004 | 62 / 2 / 1 / r | 62 / 2 / 1 / r | 34 / 2 / 1 / r |
| G-s11-sqrt-order3-005 | 54 / 2 / 1 / r | 54 / 2 / 1 / r | 35 / 2 / 1 / r |
| G-s11-sqrt-order3-006 | 125 / 4 / 1 RS4 / r | 10795 / 16 / 3 / c | 314 / 36 / 0 RS18,3,12 / r |
| G-s11-sqrt-order3-007 | 28 / 1 / 1 / r | 28 / 1 / 1 / r | 16 / 1 / 1 / r |
| G-s11-sqrt-order3-008 | 30 / 2 / 1 / r | 49 / 2 / 1 / r | 48 / 2 / 1 / r |
| G-s11-sqrt-order3-009 | 74 / 1 / 1 / r | 84 / 1 / 1 / r | 53 / 1 / 1 / r |
| G-s11-sqrt-order3-010 | 53 / 2 / 1 / r | 53 / 2 / 1 / r | 33 / 2 / 1 / r |
| G-s11-sqrt-order3-011 | 45 / 1 / 1 / r | 45 / 1 / 1 / r | 40 / 1 / 1 / r |
| G-s11-sqrt-order3-012 | 83 / 2 / 1 / r | 92 / 2 / 1 / r | 64 / 2 / 1 / r |
| G-s11-sqrt-order3-013 | 70 / 1 / 1 / r | 80 / 1 / 1 / r | 53 / 1 / 1 / r |
| G-s11-sqrt-order3-014 | 56 / 2 / 2 / r | 325 / 4 / 2 / c | 92 / 2 / 2 / r |
| G-s11-sqrt-order3-015 | 39 / 1 / 1 / r | 39 / 1 / 1 / r | 22 / 1 / 1 / r |
| G-s11-sqrt-order3-016 | 53 / 2 / 1 / r | 53 / 2 / 1 / r | 46 / 2 / 1 / r |
| G-s11-sqrt-order3-017 | 86 / 2 / 2 / r | 351 / 4 / 2 / c | 86 / 2 / 2 / r |
| G-s11-sqrt-order3-018 | 115 / 4 / 0 RS4 / r | 2719 / 8 / 2 / c | 77 / 4 / 0 RS4 / r |
| G-s11-sqrt-order3-019 | 84 / 2 / 1 / r | 94 / 2 / 1 / r | 79 / 2 / 1 / r |
| G-s11-sqrt-order3-020 | 100 / 4 / 0 RS4 / r | 2711 / 8 / 2 / c | 55 / 4 / 0 RS4 / r |
| G-s11-sqrt-order3-021 | 24 / 1 / 1 / r | 36 / 1 / 1 / r | 24 / 1 / 1 / r |
| G-s11-sqrt-order3-022 | 52 / 2 / 2 / r | 277 / 4 / 2 / r | 52 / 2 / 2 / r |
| G-s11-sqrt-order3-023 | 78 / 1 / 1 / r | 210 / 1 / 1 / r | 78 / 1 / 1 / r |
| G-s11-sqrt-order3-024 | 75 / 2 / 2 / r | 323 / 4 / 2 / r | 75 / 2 / 2 / r |
| G-s11-cbrt-second-level-000 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s11-cbrt-second-level-001 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s11-cbrt-second-level-002 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s11-cbrt-second-level-003 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s11-cbrt-second-level-004 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s11-cbrt-second-level-005 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s11-cbrt-second-level-006 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s11-cbrt-second-level-007 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s11-cbrt-second-level-008 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s11-cbrt-second-level-009 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s11-cbrt-second-level-010 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s11-cbrt-second-level-011 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s11-cbrt-second-level-012 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s11-cbrt-second-level-013 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s11-cbrt-second-level-014 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s11-cbrt-second-level-015 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s11-cbrt-second-level-016 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s11-cbrt-second-level-017 | 485 / 6 / 0 RS6 / r | 7357 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s11-cbrt-second-level-018 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s11-cbrt-second-level-019 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s11-cbrt-second-level-020 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s11-cbrt-second-level-021 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s11-cbrt-second-level-022 | 485 / 6 / 0 RS6 / r | 7361 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s11-cbrt-second-level-023 | 487 / 6 / 0 RS6 / r | 7369 / 12 / 2 / c | 537 / 12 / 0 RS6,24 / r |
| G-s11-cbrt-second-level-024 | 1121 / 4 / 1 RS4 / r | 6238 / 4 / 2 / c | 537 / 4 / 0 RS6,24 / r |
| G-psqrt-pseudoelliptic-sqrt-000 | 1912 / 4 / 2 / c | 1912 / 4 / 2 / c | 334 / 4 / 7 / c |
| G-psqrt-pseudoelliptic-sqrt-001 | 1912 / 4 / 2 / c | 1912 / 4 / 2 / c | 332 / 4 / 7 / c |
| G-psqrt-pseudoelliptic-sqrt-002 | 42 / 2 / 1 / c | 42 / 2 / 1 / c | 73 / 2 / 3 / c |
| G-psqrt-pseudoelliptic-sqrt-003 | 42 / 2 / 1 / c | 42 / 2 / 1 / c | 73 / 2 / 3 / c |
| G-psqrt-pseudoelliptic-sqrt-004 | 170 / 4 / 1 / c | 170 / 4 / 1 / c | 76 / 4 / 2 / c |
| G-psqrt-pseudoelliptic-sqrt-005 | 168 / 4 / 1 / c | 168 / 4 / 1 / c | 76 / 4 / 2 / c |
| G-psqrt-pseudoelliptic-sqrt-006 | 40 / 2 / 1 / c | 40 / 2 / 1 / c | 51 / 2 / 2 / c |
| G-psqrt-pseudoelliptic-sqrt-007 | 42 / 2 / 1 / c | 42 / 2 / 1 / c | 51 / 2 / 2 / c |
| G-psqrt-pseudoelliptic-sqrt-008 | 36 / 2 / 1 / c | 36 / 2 / 1 / c | 34 / 2 / 1 / c |
| G-psqrt-pseudoelliptic-sqrt-009 | 36 / 2 / 1 / c | 36 / 2 / 1 / c | 125 / 2 / 2 / c |
| G-psqrt-pseudoelliptic-sqrt-010 | 702 / 4 / 1 / c | 702 / 4 / 1 / c | 82 / 4 / 2 / c |
| G-psqrt-pseudoelliptic-sqrt-011 | 704 / 4 / 1 / c | 704 / 4 / 1 / c | 184 / 4 / 3 / c |
| G-psqrt-pseudoelliptic-sqrt-012 | 702 / 4 / 1 / c | 702 / 4 / 1 / c | 184 / 4 / 3 / c |
| G-psqrt-pseudoelliptic-sqrt-013 | 704 / 4 / 1 / c | 704 / 4 / 1 / c | 82 / 4 / 2 / c |
| G-psqrt-pseudoelliptic-sqrt-014 | 179 / 4 / 1 / c | 179 / 4 / 1 / c | 87 / 4 / 2 / c |
| G-psqrt-pseudoelliptic-sqrt-015 | 179 / 4 / 1 / c | 179 / 4 / 1 / c | 87 / 4 / 2 / c |
| G-psqrt-pseudoelliptic-sqrt-016 | 717 / 4 / 1 / c | 717 / 4 / 1 / c | 85 / 4 / 1 RS4 / c |
| G-psqrt-pseudoelliptic-sqrt-017 | 717 / 4 / 1 / c | 717 / 4 / 1 / c | 85 / 4 / 1 RS4 / c |
| G-psqrt-pseudoelliptic-sqrt-018 | 42 / 2 / 1 / c | 42 / 2 / 1 / c | 55 / 2 / 2 / c |
| G-psqrt-pseudoelliptic-sqrt-019 | 42 / 2 / 1 / c | 42 / 2 / 1 / c | 55 / 2 / 2 / c |
| G-psqrt-pseudoelliptic-sqrt-020 | 44 / 2 / 1 / c | 44 / 2 / 1 / c | 66 / 2 / 2 / c |
| G-psqrt-pseudoelliptic-sqrt-021 | 44 / 2 / 1 / c | 44 / 2 / 1 / c | 66 / 2 / 2 / c |
| G-psqrt-pseudoelliptic-sqrt-022 | 124 / 4 / 1 / c | 124 / 4 / 1 / c | 107 / 4 / 1 RS4 / r |
| G-psqrt-pseudoelliptic-sqrt-023 | 124 / 4 / 1 / c | 124 / 4 / 1 / c | 107 / 4 / 1 RS4 / r |
| G-psqrt-pseudoelliptic-sqrt-024 | 120 / 4 / 1 / c | 120 / 4 / 1 / c | 101 / 4 / 1 RS4 / r |
| G-psqrt-pseudoelliptic-sqrt-025 | 118 / 4 / 1 / c | 118 / 4 / 1 / c | 101 / 4 / 1 RS4 / r |
| G-psqrt-pseudoelliptic-sqrt-026 | 1569 / 4 / 2 / c | 1569 / 4 / 2 / c | 98 / 2 / 3 / r |
| G-psqrt-pseudoelliptic-sqrt-027 | 1568 / 4 / 2 / c | 1568 / 4 / 2 / c | 100 / 2 / 3 / r |
| G-psqrt-pseudoelliptic-sqrt-028 | 50 / 2 / 1 / r | 50 / 2 / 1 / r | 28 / 2 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-029 | 52 / 2 / 1 / r | 52 / 2 / 1 / r | 30 / 2 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-030 | 294 / 4 / 2 / c | 314 / 4 / 2 / c | 211 / 4 / 3 RS4 / c |
| G-psqrt-pseudoelliptic-sqrt-031 | 331 / 4 / 2 / c | 365 / 4 / 2 / c | 210 / 4 / 3 RS4 / c |
| G-psqrt-pseudoelliptic-sqrt-032 | 116 / 4 / 1 / c | 116 / 4 / 1 / c | 44 / 4 / 1 / c |
| G-psqrt-pseudoelliptic-sqrt-033 | 115 / 4 / 1 / c | 115 / 4 / 1 / c | 147 / 4 / 2 / c |
| G-psqrt-pseudoelliptic-sqrt-034 | 717 / 4 / 1 / c | 717 / 4 / 1 / c | 27 / 4 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-035 | 717 / 4 / 1 / r | 717 / 4 / 1 / r | 26 / 4 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-036 | 6105 / 8 / 2 / c | 6105 / 8 / 2 / c | 220 / 4 / 3 RS4 / r |
| G-psqrt-pseudoelliptic-sqrt-037 | 6105 / 8 / 2 / c | 6105 / 8 / 2 / c | 220 / 4 / 3 RS4 / r |
| G-psqrt-pseudoelliptic-sqrt-038 | 1839 / 4 / 2 / c | 1839 / 4 / 2 / c | 110 / 2 / 3 / r |
| G-psqrt-pseudoelliptic-sqrt-039 | 1838 / 4 / 2 / c | 1838 / 4 / 2 / c | 104 / 2 / 3 / r |
| G-psqrt-pseudoelliptic-sqrt-040 | 1569 / 4 / 2 / c | 1569 / 4 / 2 / c | 102 / 2 / 3 / r |
| G-psqrt-pseudoelliptic-sqrt-041 | 1568 / 4 / 2 / c | 1568 / 4 / 2 / c | 100 / 2 / 3 / r |
| G-psqrt-pseudoelliptic-sqrt-042 | 1193 / 4 / 2 / c | 1193 / 4 / 2 / c | 208 / 4 / 3 RS4 / c |
| G-psqrt-pseudoelliptic-sqrt-043 | 1193 / 4 / 2 / c | 1193 / 4 / 2 / c | 209 / 4 / 3 RS4 / c |
| G-psqrt-pseudoelliptic-sqrt-044 | 105 / 4 / 1 / c | 105 / 4 / 1 / c | 67 / 4 / 2 / c |
| G-psqrt-pseudoelliptic-sqrt-045 | 105 / 4 / 1 / c | 105 / 4 / 1 / c | 67 / 4 / 2 / c |
| G-psqrt-pseudoelliptic-sqrt-046 | 58 / 2 / 1 / r | 58 / 2 / 1 / r | 153 / 2 / 3 / r |
| G-psqrt-pseudoelliptic-sqrt-047 | 56 / 2 / 1 / r | 56 / 2 / 1 / r | 153 / 2 / 3 / r |
| G-psqrt-pseudoelliptic-sqrt-048 | 91 / 4 / 1 / c | 110 / 4 / 1 / c | 35 / 2 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-049 | 113 / 4 / 1 / c | 113 / 4 / 1 / c | 37 / 2 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-050 | 178 / 4 / 1 / c | 178 / 4 / 1 / c | 37 / 2 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-051 | 178 / 4 / 1 / c | 178 / 4 / 1 / c | 37 / 2 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-052 | 560 / 4 / 1 / c | 560 / 4 / 1 / c | 39 / 4 / 1 / c |
| G-psqrt-pseudoelliptic-sqrt-053 | 560 / 4 / 1 / c | 560 / 4 / 1 / c | 115 / 4 / 2 / c |
| G-psqrt-pseudoelliptic-sqrt-054 | 130 / 4 / 1 / r | 142 / 4 / 1 / r | 58 / 2 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-055 | 142 / 4 / 1 / c | 241 / 4 / 1 / c | 134 / 8 / 0 RS8 / r |
| G-psqrt-pseudoelliptic-sqrt-056 | 63 / 4 / 1 / c | 63 / 4 / 1 / c | 61 / 4 / 2 / c |
| G-psqrt-pseudoelliptic-sqrt-057 | 63 / 4 / 1 / c | 63 / 4 / 1 / c | 61 / 4 / 2 / c |
| G-psqrt-pseudoelliptic-sqrt-058 | 110 / 4 / 1 / c | 155 / 4 / 1 / c | 107 / 4 / 1 RS4 / r |
| G-psqrt-pseudoelliptic-sqrt-059 | 110 / 4 / 1 / c | 154 / 4 / 1 / c | 107 / 4 / 1 RS4 / r |
| G-psqrt-pseudoelliptic-sqrt-060 | 109 / 4 / 1 / c | 155 / 4 / 1 / c | 109 / 4 / 1 RS4 / r |
| G-psqrt-pseudoelliptic-sqrt-061 | 109 / 4 / 1 / c | 154 / 4 / 1 / c | 109 / 4 / 1 RS4 / r |
| G-psqrt-pseudoelliptic-sqrt-062 | 154 / 2 / 3 / r | 91 / 2 / 2 / r | 183 / 4 / 4 / c |
| G-psqrt-pseudoelliptic-sqrt-063 | 117 / 4 / 1 RS4 / r | 247 / 4 / 2 / c | 203 / 8 / 4 / c |
| G-psqrt-pseudoelliptic-sqrt-064 | 53 / 2 / 2 / r | 133 / 4 / 2 / c | 55 / 2 / 2 / r |
| G-psqrt-pseudoelliptic-sqrt-065 | 24 / 2 / 1 / r | 29 / 2 / 1 / r | 25 / 2 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-066 | 36 / 2 / 1 / r | 36 / 2 / 1 / r | 24 / 2 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-067 | 104 / 4 / 1 RS4 / r | 228 / 4 / 2 / c | 189 / 4 / 4 / c |
| G-psqrt-pseudoelliptic-sqrt-068 | 114 / 4 / 1 RS4 / r | 250 / 4 / 2 / c | 209 / 8 / 4 / c |
| G-psqrt-pseudoelliptic-sqrt-069 | 76 / 1 / 2 / r | 112 / 1 / 3 / r | 65 / 1 / 3 / r |
| G-psqrt-pseudoelliptic-sqrt-070 | 39 / 2 / 1 / r | 39 / 2 / 1 / r | 38 / 2 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-071 | 39 / 2 / 1 / r | 39 / 2 / 1 / r | 38 / 2 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-072 | 46 / 4 / 0 RS4 / r | 523 / 8 / 2 / c | 36 / 4 / 0 RS4 / r |
| G-psqrt-pseudoelliptic-sqrt-073 | 46 / 4 / 0 RS4 / r | 523 / 8 / 2 / c | 36 / 4 / 0 RS4 / r |
| G-psqrt-pseudoelliptic-sqrt-074 | 50 / 1 / 2 / r | 54 / 1 / 2 / r | 47 / 1 / 2 / r |
| G-psqrt-pseudoelliptic-sqrt-075 | 17 / 1 / 1 / r | 23 / 1 / 1 / r | 19 / 1 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-076 | 30 / 1 / 1 / r | 30 / 1 / 1 / r | 21 / 1 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-077 | 48 / 4 / 0 RS4 / r | 523 / 8 / 2 / c | 36 / 4 / 0 RS4 / r |
| G-psqrt-pseudoelliptic-sqrt-078 | 48 / 4 / 0 RS4 / r | 111 / 4 / 2 / c | 77 / 4 / 1 RS4 / r |
| G-psqrt-pseudoelliptic-sqrt-079 | 154 / 2 / 3 / r | 93 / 2 / 2 / r | 180 / 4 / 4 / c |
| G-psqrt-pseudoelliptic-sqrt-080 | 49 / 2 / 2 / r | 209 / 4 / 2 / c | 50 / 2 / 2 / r |
| G-psqrt-pseudoelliptic-sqrt-081 | 49 / 2 / 2 / r | 227 / 4 / 2 / c | 51 / 2 / 2 / r |
| G-psqrt-pseudoelliptic-sqrt-082 | 17 / 1 / 1 / r | 24 / 1 / 1 / r | 19 / 1 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-083 | 41 / 2 / 1 / r | 41 / 2 / 1 / r | 27 / 2 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-084 | 122 / 4 / 1 RS4 / r | 293 / 4 / 2 / c | 187 / 4 / 4 / c |
| G-psqrt-pseudoelliptic-sqrt-085 | 72 / 1 / 2 / r | 112 / 1 / 3 / r | 63 / 1 / 3 / r |
| G-psqrt-pseudoelliptic-sqrt-086 | 64 / 2 / 2 / r | 74 / 2 / 2 / r | 55 / 2 / 2 / r |
| G-psqrt-pseudoelliptic-sqrt-087 | 28 / 1 / 1 / r | 28 / 1 / 1 / r | 19 / 1 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-088 | 29 / 2 / 1 / r | 41 / 2 / 1 / r | 31 / 2 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-089 | 24 / 2 / 1 / r | 24 / 2 / 1 / r | 32 / 2 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-090 | 33 / 2 / 1 / r | 33 / 2 / 1 / r | 121 / 2 / 2 / r |
| G-psqrt-pseudoelliptic-sqrt-091 | 17 / 1 / 1 / r | 17 / 1 / 1 / r | 23 / 1 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-092 | 28 / 1 / 1 / r | 28 / 1 / 1 / r | 89 / 1 / 2 / r |
| G-psqrt-pseudoelliptic-sqrt-093 | 41 / 2 / 1 / r | 41 / 2 / 1 / r | 34 / 2 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-094 | 42 / 2 / 1 / r | 42 / 2 / 1 / r | 36 / 2 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-095 | 31 / 1 / 1 / r | 31 / 1 / 1 / r | 32 / 1 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-096 | 33 / 1 / 1 / r | 33 / 1 / 1 / r | 32 / 1 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-097 | 48 / 4 / 0 RS4 / r | 496 / 8 / 2 / c | 38 / 4 / 0 RS4 / r |
| G-psqrt-pseudoelliptic-sqrt-098 | 48 / 4 / 0 RS4 / r | 496 / 8 / 2 / c | 38 / 4 / 0 RS4 / r |
| G-psqrt-pseudoelliptic-sqrt-099 | 31 / 1 / 1 / r | 31 / 1 / 1 / r | 19 / 1 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-100 | 81 / 2 / 2 / r | 81 / 2 / 2 / r | 53 / 2 / 2 / r |
| G-psqrt-pseudoelliptic-sqrt-101 | 43 / 2 / 1 / r | 43 / 2 / 1 / r | 29 / 2 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-102 | 50 / 1 / 2 / r | 54 / 1 / 2 / r | 47 / 1 / 2 / r |
| G-psqrt-pseudoelliptic-sqrt-103 | 48 / 2 / 2 / r | 286 / 4 / 2 / c | 52 / 2 / 2 / r |
| G-psqrt-pseudoelliptic-sqrt-104 | 59 / 2 / 2 / r | 69 / 2 / 2 / r | 54 / 2 / 2 / r |
| G-psqrt-pseudoelliptic-sqrt-105 | 81 / 2 / 2 / r | 81 / 2 / 2 / r | 55 / 2 / 2 / r |
| G-psqrt-pseudoelliptic-sqrt-106 | 35 / 1 / 1 / r | 35 / 1 / 1 / r | 20 / 1 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-107 | 45 / 2 / 1 / r | 45 / 2 / 1 / r | 30 / 2 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-108 | 50 / 4 / 0 RS4 / r | 511 / 8 / 2 / c | 38 / 4 / 0 RS4 / r |
| G-psqrt-pseudoelliptic-sqrt-109 | 29 / 2 / 1 / r | 41 / 2 / 1 / r | 31 / 2 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-110 | 19 / 1 / 1 / r | 31 / 1 / 1 / r | 21 / 1 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-111 | 53 / 2 / 2 / r | 291 / 4 / 2 / c | 57 / 2 / 2 / r |
| G-psqrt-pseudoelliptic-sqrt-112 | 50 / 4 / 0 RS4 / r | 110 / 4 / 2 / c | 75 / 4 / 1 RS4 / r |
| G-psqrt-pseudoelliptic-sqrt-113 | 45 / 2 / 1 / r | 45 / 2 / 1 / r | 185 / 2 / 3 / r |
| G-psqrt-pseudoelliptic-sqrt-114 | 42 / 2 / 1 / r | 42 / 2 / 1 / r | 185 / 2 / 3 / r |
| G-psqrt-pseudoelliptic-sqrt-115 | 43 / 2 / 1 / r | 43 / 2 / 1 / r | 193 / 2 / 3 / r |
| G-psqrt-pseudoelliptic-sqrt-116 | 42 / 2 / 1 / r | 42 / 2 / 1 / r | 194 / 2 / 3 / r |
| G-psqrt-pseudoelliptic-sqrt-117 | 26 / 1 / 1 / r | 26 / 1 / 1 / r | 31 / 1 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-118 | 28 / 1 / 1 / r | 28 / 1 / 1 / r | 31 / 1 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-119 | 28 / 1 / 1 / r | 28 / 1 / 1 / r | 36 / 1 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-120 | 30 / 1 / 1 / r | 30 / 1 / 1 / r | 36 / 1 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-121 | 84 / 4 / 0 RS4 / r | 2216 / 8 / 2 / c | 57 / 4 / 0 RS4 / r |
| G-psqrt-pseudoelliptic-sqrt-122 | 29 / 1 / 1 / r | 29 / 1 / 1 / r | 17 / 1 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-123 | 45 / 2 / 2 / r | 227 / 4 / 2 / c | 45 / 2 / 2 / r |
| G-psqrt-pseudoelliptic-sqrt-124 | 19 / 1 / 1 / r | 24 / 1 / 1 / r | 21 / 1 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-125 | 62 / 2 / 2 / r | 76 / 2 / 2 / r | 50 / 2 / 2 / r |
| G-psqrt-pseudoelliptic-sqrt-126 | 36 / 2 / 1 / r | 36 / 2 / 1 / r | 70 / 2 / 2 / r |
| G-psqrt-pseudoelliptic-sqrt-127 | 17 / 1 / 1 / r | 17 / 1 / 1 / r | 26 / 1 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-128 | 29 / 2 / 1 / r | 29 / 2 / 1 / r | 38 / 2 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-129 | 27 / 1 / 1 / r | 27 / 1 / 1 / r | 65 / 1 / 2 / r |
| G-psqrt-pseudoelliptic-sqrt-130 | 45 / 2 / 1 / r | 45 / 2 / 1 / r | 29 / 2 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-131 | 81 / 2 / 2 / r | 81 / 2 / 2 / r | 49 / 2 / 2 / r |
| G-psqrt-pseudoelliptic-sqrt-132 | 45 / 2 / 1 / r | 45 / 2 / 1 / r | 31 / 2 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-133 | 81 / 2 / 2 / r | 81 / 2 / 2 / r | 55 / 2 / 2 / r |
| G-psqrt-pseudoelliptic-sqrt-134 | 29 / 2 / 1 / r | 41 / 2 / 1 / r | 31 / 2 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-135 | 49 / 2 / 2 / r | 291 / 4 / 2 / c | 50 / 2 / 2 / r |
| G-psqrt-pseudoelliptic-sqrt-136 | 38 / 2 / 1 / r | 38 / 2 / 1 / r | 141 / 2 / 2 / r |
| G-psqrt-pseudoelliptic-sqrt-137 | 27 / 1 / 1 / r | 27 / 1 / 1 / r | 28 / 1 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-138 | 27 / 1 / 1 / r | 27 / 1 / 1 / r | 28 / 1 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-139 | 33 / 1 / 1 / r | 33 / 1 / 1 / r | 121 / 1 / 2 / r |
| G-psqrt-pseudoelliptic-sqrt-140 | 41 / 2 / 1 / r | 41 / 2 / 1 / r | 141 / 2 / 2 / r |
| G-psqrt-pseudoelliptic-sqrt-141 | 33 / 1 / 1 / r | 33 / 1 / 1 / r | 31 / 1 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-142 | 22 / 1 / 1 / r | 22 / 1 / 1 / r | 62 / 4 / 0 RS4 / r |
| G-psqrt-pseudoelliptic-sqrt-143 | 22 / 1 / 1 / r | 22 / 1 / 1 / r | 30 / 1 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-144 | 29 / 2 / 1 / r | 29 / 2 / 1 / r | 38 / 2 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-145 | 19 / 1 / 1 / r | 19 / 1 / 1 / r | 59 / 1 / 2 / r |
| G-psqrt-pseudoelliptic-sqrt-146 | 22 / 1 / 1 / r | 22 / 1 / 1 / r | 30 / 1 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-147 | 19 / 1 / 1 / r | 19 / 1 / 1 / r | 62 / 4 / 0 RS4 / r |
| G-psqrt-pseudoelliptic-sqrt-148 | 32 / 2 / 1 / r | 32 / 2 / 1 / r | 40 / 2 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-149 | 22 / 1 / 1 / r | 22 / 1 / 1 / r | 81 / 1 / 2 / r |
| G-psqrt-pseudoelliptic-sqrt-150 | 47 / 2 / 1 / r | 47 / 2 / 1 / r | 31 / 2 / 1 / r |
| G-psqrt-pseudoelliptic-sqrt-151 | 80 / 4 / 0 RS4 / r | 2216 / 8 / 2 / c | 57 / 4 / 0 RS4 / r |
| G-pcbrt-pseudoelliptic-cbrt-000 | 3430 / 4 / 2 / c | 3430 / 4 / 2 / c | 434 / 4 / 9 / c |
| G-pcbrt-pseudoelliptic-cbrt-001 | 3430 / 4 / 2 / c | 3430 / 4 / 2 / c | 434 / 4 / 9 / c |
| G-pcbrt-pseudoelliptic-cbrt-002 | 18997 / 12 / 2 / c | 18997 / 12 / 2 / c | 52 / 6 / 0 RS6 / r |
| G-pcbrt-pseudoelliptic-cbrt-003 | 18997 / 12 / 2 / c | 18997 / 12 / 2 / c | 52 / 6 / 0 RS6 / r |
| G-pcbrt-pseudoelliptic-cbrt-004 | 10487 / 12 / 2 / c | 10487 / 12 / 2 / c | 46 / 3 / 0 RS3 / r |
| G-pcbrt-pseudoelliptic-cbrt-005 | 10487 / 12 / 2 / c | 10487 / 12 / 2 / c | 46 / 3 / 0 RS3 / r |
| G-pcbrt-pseudoelliptic-cbrt-006 | 53989 / 12 / 4 / c | 53989 / 12 / 4 / c | 298 / 4 / 6 RS6 / c |
| G-pcbrt-pseudoelliptic-cbrt-007 | 53989 / 12 / 4 / c | 53989 / 12 / 4 / c | 298 / 4 / 6 RS6 / c |
| G-pcbrt-pseudoelliptic-cbrt-008 | 53989 / 12 / 4 / c | 53989 / 12 / 4 / c | 300 / 4 / 6 RS6 / c |
| G-pcbrt-pseudoelliptic-cbrt-009 | 53989 / 12 / 4 / c | 53989 / 12 / 4 / c | 300 / 4 / 6 RS6 / c |
| G-pcbrt-pseudoelliptic-cbrt-010 | 11047 / 12 / 2 / c | 11047 / 12 / 2 / c | 44 / 3 / 0 RS3 / r |
| G-pcbrt-pseudoelliptic-cbrt-011 | 11047 / 12 / 2 / c | 11047 / 12 / 2 / c | 44 / 3 / 0 RS3 / r |
| G-pcbrt-pseudoelliptic-cbrt-012 | 29477 / 12 / 2 / c | 29477 / 12 / 2 / c | 63 / 6 / 0 RS6 / r |
| G-pcbrt-pseudoelliptic-cbrt-013 | 29477 / 12 / 2 / c | 29477 / 12 / 2 / c | 63 / 6 / 0 RS6 / r |
| G-pcbrt-pseudoelliptic-cbrt-014 | 16713 / 12 / 2 / c | 16713 / 12 / 2 / c | 198 / 6 / 0 RS3,6,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-015 | 16713 / 12 / 2 / c | 16713 / 12 / 2 / c | 198 / 6 / 0 RS3,6,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-016 | 10851 / 12 / 2 / c | 10851 / 12 / 2 / c | 50 / 6 / 0 RS6 / r |
| G-pcbrt-pseudoelliptic-cbrt-017 | 10851 / 12 / 2 / c | 10851 / 12 / 2 / c | 50 / 6 / 0 RS6 / r |
| G-pcbrt-pseudoelliptic-cbrt-018 | 26157 / 12 / 2 / c | 26157 / 12 / 2 / c | 150 / 3 / 0 RS3,3,3 / r |
| G-pcbrt-pseudoelliptic-cbrt-019 | 26157 / 12 / 2 / c | 26157 / 12 / 2 / c | 150 / 3 / 0 RS3,3,3 / r |
| G-pcbrt-pseudoelliptic-cbrt-020 | 29275 / 12 / 2 / c | 29275 / 12 / 2 / c | 135 / 3 / 0 RS3,3,3 / r |
| G-pcbrt-pseudoelliptic-cbrt-021 | 29275 / 12 / 2 / c | 29275 / 12 / 2 / c | 135 / 3 / 0 RS3,3,3 / r |
| G-pcbrt-pseudoelliptic-cbrt-022 | - | - | 151 / 3 / 0 RS3,3,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-023 | - | - | 151 / 3 / 0 RS3,3,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-024 | 29275 / 12 / 2 / c | 29275 / 12 / 2 / c | 135 / 3 / 0 RS3,3,3 / r |
| G-pcbrt-pseudoelliptic-cbrt-025 | 29275 / 12 / 2 / c | 29275 / 12 / 2 / c | 135 / 3 / 0 RS3,3,3 / r |
| G-pcbrt-pseudoelliptic-cbrt-026 | - | - | 151 / 3 / 0 RS3,3,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-027 | - | - | 151 / 3 / 0 RS3,3,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-028 | 29849 / 12 / 2 / c | 29849 / 12 / 2 / c | 55 / 3 / 0 RS3 / r |
| G-pcbrt-pseudoelliptic-cbrt-029 | 29849 / 12 / 2 / c | 29849 / 12 / 2 / c | 55 / 3 / 0 RS3 / r |
| G-pcbrt-pseudoelliptic-cbrt-030 | 3154 / 4 / 2 / c | 3154 / 4 / 2 / c | 72 / 3 / 0 RS3 / r |
| G-pcbrt-pseudoelliptic-cbrt-031 | 3154 / 4 / 2 / c | 3154 / 4 / 2 / c | 72 / 3 / 0 RS3 / r |
| G-pcbrt-pseudoelliptic-cbrt-032 | 29275 / 12 / 2 / c | 29275 / 12 / 2 / c | 137 / 3 / 0 RS3,3,3 / r |
| G-pcbrt-pseudoelliptic-cbrt-033 | 29275 / 12 / 2 / c | 29275 / 12 / 2 / c | 137 / 3 / 0 RS3,3,3 / r |
| G-pcbrt-pseudoelliptic-cbrt-034 | 3556 / 4 / 2 / c | 3556 / 4 / 2 / c | 430 / 4 / 9 / c |
| G-pcbrt-pseudoelliptic-cbrt-035 | 3557 / 4 / 2 / c | 3557 / 4 / 2 / c | 430 / 4 / 9 / c |
| G-pcbrt-pseudoelliptic-cbrt-036 | 29275 / 12 / 2 / c | 29275 / 12 / 2 / c | 137 / 3 / 0 RS3,3,3 / r |
| G-pcbrt-pseudoelliptic-cbrt-037 | 29275 / 12 / 2 / c | 29275 / 12 / 2 / c | 137 / 3 / 0 RS3,3,3 / r |
| G-pcbrt-pseudoelliptic-cbrt-038 | - | - | 330 / 4 / 6 RS6 / c |
| G-pcbrt-pseudoelliptic-cbrt-039 | - | - | 330 / 4 / 6 RS6 / c |
| G-pcbrt-pseudoelliptic-cbrt-040 | - | - | 153 / 3 / 0 RS3,3,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-041 | - | - | 153 / 3 / 0 RS3,3,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-042 | 8918 / 4 / 2 / c | 8918 / 4 / 2 / c | 408 / 4 / 9 / c |
| G-pcbrt-pseudoelliptic-cbrt-043 | 8495 / 4 / 2 / c | 8495 / 4 / 2 / c | 408 / 4 / 9 / c |
| G-pcbrt-pseudoelliptic-cbrt-044 | - | - | 153 / 3 / 0 RS3,3,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-045 | - | - | 153 / 3 / 0 RS3,3,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-046 | 29439 / 12 / 2 / c | 29439 / 12 / 2 / c | 157 / 3 / 0 RS3,3,3 / r |
| G-pcbrt-pseudoelliptic-cbrt-047 | 29439 / 12 / 2 / c | 29439 / 12 / 2 / c | 157 / 3 / 0 RS3,3,3 / r |
| G-pcbrt-pseudoelliptic-cbrt-048 | 31149 / 12 / 2 / c | 31149 / 12 / 2 / c | 61 / 6 / 0 RS6 / r |
| G-pcbrt-pseudoelliptic-cbrt-049 | 31149 / 12 / 2 / c | 31149 / 12 / 2 / c | 61 / 6 / 0 RS6 / r |
| G-pcbrt-pseudoelliptic-cbrt-050 | - | - | 96 / 6 / 0 RS6 / r |
| G-pcbrt-pseudoelliptic-cbrt-051 | - | - | 96 / 6 / 0 RS6 / r |
| G-pcbrt-pseudoelliptic-cbrt-052 | 32275 / 12 / 2 / c | - | 181 / 3 / 0 RS3,3,3 / r |
| G-pcbrt-pseudoelliptic-cbrt-053 | 32275 / 12 / 2 / c | - | 181 / 3 / 0 RS3,3,3 / r |
| G-pcbrt-pseudoelliptic-cbrt-054 | 32603 / 12 / 2 / c | - | 191 / 3 / 0 RS3,3,3 / r |
| G-pcbrt-pseudoelliptic-cbrt-055 | 32603 / 12 / 2 / c | - | 191 / 3 / 0 RS3,3,3 / r |
| G-pcbrt-pseudoelliptic-cbrt-056 | 47987 / 12 / 4 / c | 47987 / 12 / 4 / c | 149 / 3 / 0 RS3,3,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-057 | 47987 / 12 / 4 / c | 47987 / 12 / 4 / c | 149 / 3 / 0 RS3,3,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-058 | 21387 / 12 / 2 / c | 21387 / 12 / 2 / c | 129 / 3 / 0 RS3,3,3 / r |
| G-pcbrt-pseudoelliptic-cbrt-059 | 21387 / 12 / 2 / c | 21387 / 12 / 2 / c | 129 / 3 / 0 RS3,3,3 / r |
| G-pcbrt-pseudoelliptic-cbrt-060 | 34009 / 12 / 2 / c | 34009 / 12 / 2 / c | 61 / 3 / 0 RS3 / r |
| G-pcbrt-pseudoelliptic-cbrt-061 | 34009 / 12 / 2 / c | 34009 / 12 / 2 / c | 61 / 3 / 0 RS3 / r |
| G-pcbrt-pseudoelliptic-cbrt-062 | 30423 / 12 / 2 / c | 30423 / 12 / 2 / c | 170 / 3 / 0 RS3,3,3 / r |
| G-pcbrt-pseudoelliptic-cbrt-063 | 30423 / 12 / 2 / c | 30423 / 12 / 2 / c | 170 / 3 / 0 RS3,3,3 / r |
| G-pcbrt-pseudoelliptic-cbrt-064 | 47987 / 12 / 4 / c | 47987 / 12 / 4 / c | 149 / 3 / 0 RS3,3,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-065 | 47987 / 12 / 4 / c | 47987 / 12 / 4 / c | 149 / 3 / 0 RS3,3,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-066 | 21387 / 12 / 2 / c | 21387 / 12 / 2 / c | 129 / 3 / 0 RS3,3,3 / r |
| G-pcbrt-pseudoelliptic-cbrt-067 | 21387 / 12 / 2 / c | 21387 / 12 / 2 / c | 129 / 3 / 0 RS3,3,3 / r |
| G-pcbrt-pseudoelliptic-cbrt-068 | - | - | 332 / 4 / 6 RS6 / c |
| G-pcbrt-pseudoelliptic-cbrt-069 | - | - | 332 / 4 / 6 RS6 / c |
| G-pcbrt-pseudoelliptic-cbrt-070 | 31565 / 12 / 2 / c | 31565 / 12 / 2 / c | 53 / 3 / 0 RS3 / r |
| G-pcbrt-pseudoelliptic-cbrt-071 | 31565 / 12 / 2 / c | 31565 / 12 / 2 / c | 53 / 3 / 0 RS3 / r |
| G-pcbrt-pseudoelliptic-cbrt-072 | 1918 / 4 / 2 / c | 1918 / 4 / 2 / c | 465 / 4 / 11 / c |
| G-pcbrt-pseudoelliptic-cbrt-073 | 3630 / 4 / 2 / c | 3630 / 4 / 2 / c | 465 / 4 / 11 / c |
| G-pcbrt-pseudoelliptic-cbrt-074 | 30587 / 12 / 2 / c | 30587 / 12 / 2 / c | 174 / 3 / 0 RS3,3,3 / r |
| G-pcbrt-pseudoelliptic-cbrt-075 | 30587 / 12 / 2 / c | 30587 / 12 / 2 / c | 174 / 3 / 0 RS3,3,3 / r |
| G-pcbrt-pseudoelliptic-cbrt-076 | - | - | 440 / 4 / 6 RS6 / c |
| G-pcbrt-pseudoelliptic-cbrt-077 | - | - | 440 / 4 / 6 RS6 / c |
| G-pcbrt-pseudoelliptic-cbrt-078 | - | - | 198 / 3 / 0 RS3,3,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-079 | - | - | 198 / 3 / 0 RS3,3,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-080 | - | - | 62 / 3 / 0 RS3 / r |
| G-pcbrt-pseudoelliptic-cbrt-081 | - | - | 62 / 3 / 0 RS3 / r |
| G-pcbrt-pseudoelliptic-cbrt-082 | 47987 / 12 / 4 / c | 47987 / 12 / 4 / c | 151 / 3 / 0 RS3,3,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-083 | 47987 / 12 / 4 / c | 47987 / 12 / 4 / c | 151 / 3 / 0 RS3,3,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-084 | 21387 / 12 / 2 / c | 21387 / 12 / 2 / c | 131 / 3 / 0 RS3,3,3 / r |
| G-pcbrt-pseudoelliptic-cbrt-085 | 21387 / 12 / 2 / c | 21387 / 12 / 2 / c | 131 / 3 / 0 RS3,3,3 / r |
| G-pcbrt-pseudoelliptic-cbrt-086 | - | - | 209 / 3 / 0 RS3,3,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-087 | - | - | 209 / 3 / 0 RS3,3,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-088 | 47987 / 12 / 4 / c | 47987 / 12 / 4 / c | 151 / 3 / 0 RS3,3,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-089 | 47987 / 12 / 4 / c | 47987 / 12 / 4 / c | 151 / 3 / 0 RS3,3,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-090 | - | - | 451 / 4 / 6 RS6 / c |
| G-pcbrt-pseudoelliptic-cbrt-091 | - | - | 451 / 4 / 6 RS6 / c |
| G-pcbrt-pseudoelliptic-cbrt-092 | 19933 / 12 / 2 / c | 19933 / 12 / 2 / c | 145 / 6 / 0 RS3,6,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-093 | 19933 / 12 / 2 / c | 19933 / 12 / 2 / c | 145 / 6 / 0 RS3,6,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-094 | 19933 / 12 / 2 / c | 19933 / 12 / 2 / c | 145 / 6 / 0 RS3,6,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-095 | 19933 / 12 / 2 / c | - | 145 / 6 / 0 RS3,6,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-096 | - | - | 440 / 4 / 6 RS6 / c |
| G-pcbrt-pseudoelliptic-cbrt-097 | - | - | 440 / 4 / 6 RS6 / c |
| G-pcbrt-pseudoelliptic-cbrt-098 | - | - | 198 / 3 / 0 RS3,3,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-099 | - | - | 198 / 3 / 0 RS3,3,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-100 | - | - | 209 / 3 / 0 RS3,3,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-101 | - | - | 209 / 3 / 0 RS3,3,6 / r |
| G-pcbrt-pseudoelliptic-cbrt-102 | - | - | 451 / 4 / 6 RS6 / c |
| G-pcbrt-pseudoelliptic-cbrt-103 | - | - | 451 / 4 / 6 RS6 / c |
| G-pcbrt-pseudoelliptic-cbrt-104 | 111 / 2 / 2 / r | 111 / 2 / 2 / r | 87 / 2 / 3 / r |
| G-pcbrt-pseudoelliptic-cbrt-105 | 114 / 2 / 2 / r | 114 / 2 / 2 / r | 87 / 2 / 3 / r |
| G-pcbrt-pseudoelliptic-cbrt-106 | 114 / 2 / 2 / r | 114 / 2 / 2 / r | 87 / 2 / 3 / r |
| G-pcbrt-pseudoelliptic-cbrt-107 | 113 / 2 / 2 / r | 113 / 2 / 2 / r | 87 / 2 / 3 / r |
| G-pcbrt-pseudoelliptic-cbrt-108 | 104 / 2 / 2 / r | 104 / 2 / 2 / r | 352 / 2 / 9 / r |
| G-pcbrt-pseudoelliptic-cbrt-109 | 111 / 2 / 2 / r | 111 / 2 / 2 / r | 87 / 2 / 3 / r |
| G-pcbrt-pseudoelliptic-cbrt-110 | 113 / 2 / 2 / r | 113 / 2 / 2 / r | 87 / 2 / 3 / r |
| G-pcbrt-pseudoelliptic-cbrt-111 | 113 / 2 / 2 / r | 113 / 2 / 2 / r | 400 / 4 / 9 / c |
| G-pcbrt-pseudoelliptic-cbrt-112 | 109 / 2 / 2 / r | 109 / 2 / 2 / r | 71 / 2 / 3 / r |
| G-pcbrt-pseudoelliptic-cbrt-113 | 110 / 2 / 2 / r | 110 / 2 / 2 / r | 72 / 2 / 3 / r |
| G-pcbrt-pseudoelliptic-cbrt-114 | 109 / 2 / 2 / r | 109 / 2 / 2 / r | 75 / 2 / 3 / r |
| G-pcbrt-pseudoelliptic-cbrt-115 | 109 / 2 / 2 / r | 109 / 2 / 2 / r | 75 / 2 / 3 / r |
| G-pcbrt-pseudoelliptic-cbrt-116 | 39 / 3 / 0 RS3 / r | 47 / 3 / 0 RS3 / r | 32 / 3 / 0 RS3 / r |
| G-pcbrt-pseudoelliptic-cbrt-117 | 37 / 3 / 0 RS3 / r | 45 / 3 / 0 RS3 / r | 30 / 3 / 0 RS3 / r |

## Summary (grevlex; ratio to grobx's default mode, below 1 is faster)

Each cell: geometric mean over the instances both finished (n) / PAR-2 mean (n).

| field | instances | Mathilda / grobx | grobx checker=0 / grobx | Macaulay2 / grobx | Macaulay2 (pub.) / grobx | Macaulay2 F4 (pub.) / grobx | grobx local/published |
|---|---|---|---|---|---|---|---|
| Q | 81 | 19 (65) / 29.4 (81) | 15.1 (70) / 20.4 (81) | 20.4 (64) / 31.8 (81) | 105 (5) | — | 2.24 (81) |
| GF(2) | 36 | 1.78 (31) / 3.37 (36) | — | 8.96 (9) / 154 (36) | 11461 (4) | 116 (9) | 2.42 (36) |
| GF(65521) | 85 | 3.39 (85) / 3.39 (85) | — | 29.4 (47) / 76.2 (85) | 180 (10) | 23.6 (10) | 2.36 (85) |

## Outcomes

| field | system | finished | agree | WRONG | >limit | oom | fail |
|---|---|---|---|---|---|---|---|
| Q | grobx | 81 | 81 | 0 | 0 | 0 | 0 |
| Q | Mathilda | 65 | 65 | 0 | 16 | 0 | 0 |
| Q | grobx checker=0 | 70 | 70 | 0 | 11 | 0 | 0 |
| Q | Macaulay2 | 64 | 64 | 0 | 17 | 0 | 0 |
| GF(2) | grobx | 36 | 36 | 0 | 0 | 0 | 0 |
| GF(2) | Mathilda | 31 | 31 | 0 | 5 | 0 | 0 |
| GF(2) | Macaulay2 | 9 | 9 | 0 | 27 | 0 | 0 |
| GF(65521) | grobx | 85 | 85 | 0 | 0 | 0 | 0 |
| GF(65521) | Mathilda | 85 | 85 | 0 | 0 | 0 | 0 |
| GF(65521) | Macaulay2 | 47 | 47 | 0 | 38 | 0 | 0 |

## Disagreements

None: every finished basis equals the reference.

## Failures other than timeouts

None.

## By family (finished geometric mean (n) / PAR-2 (n))

| field | family | instances | Mathilda / grobx | grobx checker=0 / grobx | Macaulay2 / grobx |
|---|---|---|---|---|---|
| Q | biomd | 3 | 51.5 (2) / 71.4 (3) | 5.9 (3) / 5.9 (3) | 6.25 (3) / 6.25 (3) |
| Q | biomdcl | 1 | — (0) / 178 (1) | — (0) / 178 (1) | — (0) / 178 (1) |
| Q | brent | 2 | 79.6 (1) / 148 (2) | 1.02 (2) / 1.02 (2) | 17.8 (2) / 17.8 (2) |
| Q | chandra | 5 | 13.1 (4) / 19.7 (5) | 14.8 (5) / 14.8 (5) | 22.7 (4) / 30.6 (5) |
| Q | chou | 18 | 13.7 (18) / 13.7 (18) | 17.1 (18) / 17.1 (18) | 26.7 (17) / 30.6 (18) |
| Q | colour | 2 | — (0) / 281 (2) | 7.79 (2) / 7.79 (2) | — (0) / 281 (2) |
| Q | cyclic | 2 | 3.51 (2) / 3.51 (2) | 6.54 (2) / 6.54 (2) | 8.64 (2) / 8.64 (2) |
| Q | eco | 4 | 35.6 (3) / 47.9 (4) | 32.7 (3) / 44.9 (4) | 59.5 (3) / 70.4 (4) |
| Q | henrion | 3 | 4.53 (3) / 4.53 (3) | 12.5 (3) / 12.5 (3) | 4.7 (2) / 14.6 (3) |
| Q | katsura | 4 | 35.5 (4) / 35.5 (4) | 45.6 (3) / 65 (4) | 38.5 (3) / 57.2 (4) |
| Q | mq | 2 | 14.6 (2) / 14.6 (2) | 43.3 (2) / 43.3 (2) | 12.1 (2) / 12.1 (2) |
| Q | mqpd | 3 | 16 (3) / 16 (3) | 18.3 (2) / 31.3 (3) | 17.9 (2) / 30.9 (3) |
| Q | noon | 4 | 9.04 (4) / 9.04 (4) | 7.41 (4) / 7.41 (4) | 6.96 (3) / 14.4 (4) |
| Q | reimer | 3 | 29.5 (2) / 59.5 (3) | 20 (3) / 20 (3) | 67 (2) / 103 (3) |
| Q | sat | 1 | 397 (1) / 397 (1) | 1.2 (1) / 1.2 (1) | 76.2 (1) / 76.2 (1) |
| Q | sdata | 19 | 36.8 (13) / 59.3 (19) | 29.2 (12) / 51.4 (19) | 19.1 (14) / 33.2 (19) |
| Q | sparse | 3 | 12.7 (3) / 12.7 (3) | 29.9 (3) / 29.9 (3) | 37 (2) / 65.8 (3) |
| Q | toric | 1 | — (0) / 116 (1) | 4.16 (1) / 4.16 (1) | 10.3 (1) / 10.3 (1) |
| Q | toricsat | 1 | — (0) / 148 (1) | 1.32 (1) / 1.32 (1) | 15 (1) / 15 (1) |
| GF(2) | bivium | 1 | 125 (1) / 125 (1) | — | — (0) / 565 (1) |
| GF(2) | hfe | 2 | 3.02 (2) / 3.02 (2) | — | — (0) / 145 (2) |
| GF(2) | mqbool | 5 | 2.4 (5) / 2.4 (5) | — | — (0) / 481 (5) |
| GF(2) | mqc1 | 8 | 1.91 (8) / 1.91 (8) | — | 463 (1) / 414 (8) |
| GF(2) | mqc4 | 9 | 1.03 (9) / 1.03 (9) | — | 4.66 (5) / 43.5 (9) |
| GF(2) | mqftoy1 | 3 | 2.21 (3) / 2.21 (3) | — | 17.9 (1) / 282 (3) |
| GF(2) | mqftoy4 | 3 | 0.662 (3) / 0.662 (3) | — | 4.54 (2) / 22.9 (3) |
| GF(2) | sr | 5 | — (0) / 173 (5) | — | — (0) / 173 (5) |
| GF(65521) | biomd | 4 | 5.11 (4) / 5.11 (4) | — | 4.23 (3) / 11.3 (4) |
| GF(65521) | brent | 3 | 8.78 (3) / 8.78 (3) | — | 21.7 (3) / 21.7 (3) |
| GF(65521) | ccode | 2 | 3.07 (2) / 3.07 (2) | — | — (0) / 215 (2) |
| GF(65521) | chandra | 5 | 5.73 (5) / 5.73 (5) | — | 50.5 (3) / 130 (5) |
| GF(65521) | chou | 12 | 3.03 (12) / 3.03 (12) | — | 39.2 (10) / 47.2 (12) |
| GF(65521) | colour | 2 | 15.6 (2) / 15.6 (2) | — | 4.85 (1) / 23 (2) |
| GF(65521) | curves | 11 | 3.39 (11) / 3.39 (11) | — | 38.9 (4) / 99.9 (11) |
| GF(65521) | cyclic | 3 | 0.71 (3) / 0.71 (3) | — | 2.33 (2) / 12.6 (3) |
| GF(65521) | eco | 5 | 1.92 (5) / 1.92 (5) | — | 60.5 (3) / 115 (5) |
| GF(65521) | henrion | 3 | 1.17 (3) / 1.17 (3) | — | 7.41 (3) / 7.41 (3) |
| GF(65521) | katsura | 4 | 3.02 (4) / 3.02 (4) | — | 63.8 (2) / 261 (4) |
| GF(65521) | mq | 4 | 7.69 (4) / 7.69 (4) | — | 407 (2) / 310 (4) |
| GF(65521) | mqbool | 2 | 2.25 (2) / 2.25 (2) | — | — (0) / 259 (2) |
| GF(65521) | mqpd | 4 | 7.34 (4) / 7.34 (4) | — | 329 (2) / 282 (4) |
| GF(65521) | noon | 4 | 3.46 (4) / 3.46 (4) | — | 41.4 (3) / 54.8 (4) |
| GF(65521) | rabl | 1 | 11.2 (1) / 11.2 (1) | — | — (0) / 125 (1) |
| GF(65521) | reimer | 3 | 0.484 (3) / 0.484 (3) | — | 2.44 (2) / 13.1 (3) |
| GF(65521) | sat | 1 | 29.5 (1) / 29.5 (1) | — | 33.6 (1) / 33.6 (1) |
| GF(65521) | sdata | 6 | 2.85 (6) / 2.85 (6) | — | — (0) / 254 (6) |
| GF(65521) | sian | 1 | 5.64 (1) / 5.64 (1) | — | — (0) / 262 (1) |
| GF(65521) | sparse | 4 | 2.66 (4) / 2.66 (4) | — | 85.2 (2) / 178 (4) |
| GF(65521) | toric | 1 | 8.04 (1) / 8.04 (1) | — | 28.1 (1) / 28.1 (1) |

### Q, grevlex, tuning set

| instance | vars | basis | Mathilda / grobx | grobx checker=0 / grobx | Macaulay2 / grobx | Macaulay2 (pub.) / grobx | Macaulay2 F4 (pub.) / grobx |
|---|---|---|---|---|---|---|---|
| biomdcl-123-p0 | 14 | 48 | >limit | >limit | >limit | 117 | — |
| colour-g18m76s1-k4-p0 | 18 | 1 | >limit | 2.55 | >limit | 425 | — |
| colour-paley17-k4-p0 | 17 | 1 | >limit | 23.8 | >limit | 416 | — |
| toricsat-veronese3d6-p0 | 29 | 349 | >limit | 1.32 | 15 | 24.8 | — |

### Q, grevlex, holdout set

| instance | vars | basis | Mathilda / grobx | grobx checker=0 / grobx | Macaulay2 / grobx | Macaulay2 (pub.) / grobx | Macaulay2 F4 (pub.) / grobx |
|---|---|---|---|---|---|---|---|
| brent-232-r11-fix9s1-p0 | 32 | 65 | >limit | 0.903 | 19.1 | 25.3 | — |

### Q, grevlex, extra set

| instance | vars | basis | Mathilda / grobx | grobx checker=0 / grobx | Macaulay2 / grobx | Macaulay2 (pub.) / grobx | Macaulay2 F4 (pub.) / grobx |
|---|---|---|---|---|---|---|---|
| biomd-365-p0 | 30 | 301 | 60.9 | 6.78 | 5.84 | — | — |
| biomd-431-p0 | 27 | 203 | 43.6 | 5.1 | 5.74 | — | — |
| biomd-951-p0 | 34 | 614 | >limit | 5.94 | 7.29 | — | — |
| brent-223-r10-fix8s1-p0 | 32 | 1 | 79.6 | 1.16 | 16.6 | — | — |
| chandra-5-p0 | 5 | 16 | 1.06 | 5.11 | 5.56 | — | — |
| chandra-6-p0 | 6 | 32 | 16 | 10.9 | 16.2 | — | — |
| chandra-7-p0 | 7 | 64 | 33.1 | 14.3 | 51.6 | — | — |
| chandra-8-p0 | 8 | 128 | 52.1 | 23.6 | 56.9 | — | — |
| chandra-9-p0 | 9 | 256 | >limit | 38.2 | >limit | — | — |
| Geometry.Butterfly_1-p0 | 11 | 81 | 29.7 | 26.1 | 48 | — | — |
| Geometry.Chou-84a_2-p0 | 11 | 105 | 11.4 | 18.7 | 22.8 | — | — |
| Geometry.Chou.106_1-p0 | 10 | 46 | 30.7 | 11 | 21.7 | — | — |
| Geometry.Chou.115_2-p0 | 11 | 91 | 32.4 | 57.5 | 44.1 | — | — |
| Geometry.Chou.160_1-p0 | 9 | 133 | 9.24 | 17.2 | 20.7 | — | — |
| Geometry.Chou.303_1-p0 | 13 | 64 | 2.43 | 3.71 | 6.18 | — | — |
| Geometry.Chou.317_1-p0 | 13 | 141 | 10.1 | 12.4 | 37.5 | — | — |
| Geometry.Chou.322_1-p0 | 10 | 140 | 10.9 | 24.7 | 22.6 | — | — |
| Geometry.Chou.383_1-p0 | 12 | 208 | 22.1 | 26.7 | 65.1 | — | — |
| Geometry.Chou.389_1-p0 | 11 | 243 | 11.5 | 17 | 30 | — | — |
| Geometry.Chou.393_1-p0 | 11 | 156 | 38.8 | 66.9 | >limit | — | — |
| Geometry.Chou.393_2-p0 | 8 | 67 | 33.7 | 10.7 | 19.1 | — | — |
| Geometry.Chou.401_1-p0 | 13 | 32 | 11.2 | 15.1 | 41.3 | — | — |
| Geometry.Chou.420_2-p0 | 11 | 57 | 8.02 | 14.4 | 22 | — | — |
| Geometry.Chou.428_1-p0 | 11 | 205 | 9.11 | 12.3 | 17.9 | — | — |
| Geometry.Chou.475_1-p0 | 13 | 90 | 12.1 | 16 | 32.5 | — | — |
| Geometry.Chou.64_1-p0 | 12 | 161 | 8.3 | 11.9 | 18 | — | — |
| Geometry.Simson_3-p0 | 13 | 216 | 13 | 15.8 | 43.1 | — | — |
| cyclic-5-p0 | 5 | 20 | 1.1 | 3.43 | 2.64 | — | — |
| cyclic-6-p0 | 6 | 45 | 11.2 | 12.5 | 28.3 | — | — |
| eco-10-p0 | 10 | 203 | >limit | >limit | >limit | — | — |
| eco-7-p0 | 7 | 32 | 14.8 | 10.7 | 23.3 | — | — |
| eco-8-p0 | 8 | 59 | 37.8 | 40.9 | 78.1 | — | — |
| eco-9-p0 | 9 | 106 | 80.6 | 79.8 | 116 | — | — |
| henrion-4-p0 | 4 | 9 | 0.399 | 2.29 | 1.49 | — | — |
| henrion-5-p0 | 5 | 25 | 9.71 | 14.5 | 14.8 | — | — |
| henrion-6-p0 | 6 | 90 | 23.9 | 58.9 | >limit | — | — |
| katsura-6-p0 | 6 | 22 | 9.63 | 11.7 | 13.7 | — | — |
| katsura-7-p0 | 7 | 41 | 22.2 | 39.1 | 62.6 | — | — |
| katsura-8-p0 | 8 | 74 | 80.6 | 207 | 66.2 | — | — |
| katsura-9-p0 | 9 | 143 | 92.2 | >limit | >limit | — | — |
| mq-5-p0 | 5 | 21 | 8.15 | 23.2 | 7.98 | — | — |
| mq-6-p0 | 6 | 39 | 26.2 | 81 | 18.3 | — | — |
| mqpd-5-p0 | 5 | 12 | 6.44 | 9.97 | 6.45 | — | — |
| mqpd-6-p0 | 6 | 21 | 18.7 | 33.4 | 49.8 | — | — |
| mqpd-7-p0 | 7 | 39 | 34.1 | >limit | >limit | — | — |
| noon-4-p0 | 4 | 28 | 0.738 | 2.13 | 1.59 | — | — |
| noon-5-p0 | 5 | 72 | 12.9 | 6.36 | 7.9 | — | — |
| noon-6-p0 | 6 | 187 | 25 | 13.6 | 26.8 | — | — |
| noon-7-p0 | 7 | 495 | 28.2 | 16.4 | >limit | — | — |
| reimer-4-p0 | 4 | 17 | 13.5 | 4.69 | 20.3 | — | — |
| reimer-5-p0 | 5 | 38 | 64.6 | 18.6 | 221 | — | — |
| reimer-6-p0 | 6 | 95 | >limit | 92.4 | >limit | — | — |
| sat-pret60-25-p0 | 60 | 1 | 397 | 1.2 | 76.2 | — | — |
| FourBodyProblem-p0 | 6 | 57 | 104 | 47.4 | 54.8 | — | — |
| Gerdt-90-p0 | 10 | 424 | 9.31 | 12.6 | 12.2 | — | — |
| Hairer_2-p0 | 13 | 72 | >limit | 27.2 | 91.3 | — | — |
| Hairer_2_1-p0 | 13 | 72 | 69 | 34.6 | 42.8 | — | — |
| Paris.berth-p0 | 3 | 15 | >limit | >limit | 1.07 | — | — |
| Pfister_2-p0 | 13 | 153 | >limit | >limit | >limit | — | — |
| Robot-Fabrice24-p0 | 9 | 54 | >limit | >limit | 44.3 | — | — |
| Robot-jcf26-p0 | 34 | 79 | >limit | >limit | >limit | — | — |
| SignalTheory.f855-p0 | 14 | 148 | >limit | >limit | >limit | — | — |
| Singular.alex_1-p0 | 4 | 43 | 27.1 | 3.52 | 18.9 | — | — |
| Singular.alex_2-p0 | 4 | 97 | 33.2 | 21.9 | 24.7 | — | — |
| Singular.alex_3-p0 | 4 | 119 | 13.3 | 5.29 | 5.99 | — | — |
| Singular.gerhard_2-p0 | 4 | 103 | 14.9 | 41 | 25.9 | — | — |
| Singular.schwarz_10-p0 | 10 | 396 | 31.8 | 38.7 | 65.1 | — | — |
| Singular.schwarz_11-p0 | 11 | 716 | 60.1 | >limit | >limit | — | — |
| Verschelde.chemkin-p0 | 13 | 56 | 56.8 | 69.8 | 11.5 | — | — |
| Verschelde.gametwo5-p0 | 5 | 44 | 62.3 | >limit | 10.4 | — | — |
| Verschelde.virasoro-p0 | 8 | 128 | 75.7 | 175 | >limit | — | — |
| ZeroDim.example_28-p0 | 10 | 45 | 37.2 | 85.8 | 12.4 | — | — |
| sparse-10-p0 | 10 | 19 | 9.14 | 30.4 | 55.6 | — | — |
| sparse-12-p0 | 12 | 23 | 18.4 | 46.1 | >limit | — | — |
| sparse-8-p0 | 8 | 15 | 12.3 | 19.1 | 24.7 | — | — |
| toric-hypersimplex3n7-p0 | 35 | 1640 | >limit | 4.16 | 10.3 | — | — |

### GF(2), grevlex, tuning set

| instance | vars | basis | Mathilda / grobx | grobx checker=0 / grobx | Macaulay2 / grobx | Macaulay2 (pub.) / grobx | Macaulay2 F4 (pub.) / grobx |
|---|---|---|---|---|---|---|---|
| bivium-112-p2 | 414 | 414 | 125 | — | >limit | 595 | 18 |
| hfe-18-p2 | 18 | 18 | 2.39 | — | >limit | 27994 | 17.1 |
| mqbool-18-p2 | 18 | 24 | 4.06 | — | >limit | 27989 | 94.5 |
| sr-12-p2 | 100 | 100 | >limit | — | >limit | — | 258 |
| sr-14-p2 | 116 | 116 | >limit | — | >limit | — | 425 |
| sr-15-p2 | 124 | 124 | >limit | — | >limit | — | 460 |

### GF(2), grevlex, holdout set

| instance | vars | basis | Mathilda / grobx | grobx checker=0 / grobx | Macaulay2 / grobx | Macaulay2 (pub.) / grobx | Macaulay2 F4 (pub.) / grobx |
|---|---|---|---|---|---|---|---|
| hfe-19-p2 | 19 | 19 | 3.81 | — | >limit | 36995 | 17.7 |
| sr-13-p2 | 108 | 109 | >limit | — | >limit | — | 346 |
| sr-16-p2 | 132 | 132 | >limit | — | >limit | — | 411 |

### GF(2), grevlex, extra set

| instance | vars | basis | Mathilda / grobx | grobx checker=0 / grobx | Macaulay2 / grobx | Macaulay2 (pub.) / grobx | Macaulay2 F4 (pub.) / grobx |
|---|---|---|---|---|---|---|---|
| mqbool-14-p2 | 14 | 14 | 1.62 | — | >limit | — | — |
| mqbool-15-p2 | 15 | 15 | 1.18 | — | >limit | — | — |
| mqbool-16-p2 | 16 | 16 | 3.72 | — | >limit | — | — |
| mqbool-17-p2 | 17 | 17 | 2.75 | — | >limit | — | — |
| mqc1-15-p2 | 15 | 15 | 1.46 | — | 463 | — | — |
| mqc1-16-p2 | 16 | 16 | 1.69 | — | >limit | — | — |
| mqc1-17-p2 | 17 | 17 | 3.29 | — | >limit | — | — |
| mqc1-18-p2 | 18 | 18 | 2.05 | — | >limit | — | — |
| mqc1-19-p2 | 19 | 19 | 2.23 | — | >limit | — | — |
| mqc1-20-p2 | 20 | 20 | 1.6 | — | >limit | — | — |
| mqc1-21-p2 | 21 | 21 | 1.54 | — | >limit | — | — |
| mqc1-22-p2 | 22 | 22 | 1.92 | — | >limit | — | — |
| mqc4-10-p2 | 15 | 110 | 2.05 | — | >limit | — | — |
| mqc4-11-p2 | 16 | 123 | 3.7 | — | >limit | — | — |
| mqc4-3-p2 | 4 | 5 | 0.228 | — | 0.0782 | — | — |
| mqc4-4-p2 | 6 | 16 | 0.69 | — | 1.66 | — | — |
| mqc4-5-p2 | 7 | 21 | 0.698 | — | 6.61 | — | — |
| mqc4-6-p2 | 9 | 37 | 0.643 | — | 28.7 | — | — |
| mqc4-7-p2 | 10 | 54 | 0.945 | — | 88.7 | — | — |
| mqc4-8-p2 | 12 | 73 | 1.19 | — | >limit | — | — |
| mqc4-9-p2 | 13 | 79 | 2.08 | — | >limit | — | — |
| mqftoy1-10-p2 | 10 | 10 | 1.88 | — | 17.9 | — | — |
| mqftoy1-15-p2 | 15 | 15 | 2.29 | — | >limit | — | — |
| mqftoy1-20-p2 | 20 | 20 | 2.5 | — | >limit | — | — |
| mqftoy4-10-p2 | 15 | 107 | 2.11 | — | >limit | — | — |
| mqftoy4-3-p2 | 5 | 6 | 0.165 | — | 0.377 | — | — |
| mqftoy4-7-p2 | 10 | 31 | 0.835 | — | 54.7 | — | — |

### GF(65521), grevlex, tuning set

| instance | vars | basis | Mathilda / grobx | grobx checker=0 / grobx | Macaulay2 / grobx | Macaulay2 (pub.) / grobx | Macaulay2 F4 (pub.) / grobx |
|---|---|---|---|---|---|---|---|
| brent-222-r7-fixB-p65521 | 56 | 285 | 5.58 | — | 33.9 | 45.7 | 7.1 |
| brent-223-r11-fix9s1-p65521 | 32 | 65 | 10.8 | — | 17.1 | 24.7 | 14 |
| ccode-newton40t6-p65521 | 6 | 6 | 3.7 | — | >limit | 1681 | 248 |
| Geometry.Chou.64_1-p65521 | 12 | 161 | 1.83 | — | 26.2 | 35.9 | 11.9 |
| rabl-biomd-123-p65521 | 15 | 103 | 11.2 | — | >limit | 1905 | 98.8 |
| sat-pret60-25-p65521 | 60 | 1 | 29.5 | — | 33.6 | 72.5 | 10.9 |
| sian-daisymamil4-p65521 | 53 | 58 | 5.64 | — | >limit | 1253 | 3.4 |
| toric-veronese3d7-p65521 | 36 | 1965 | 8.04 | — | 28.1 | 30.6 | 18.9 |

### GF(65521), grevlex, holdout set

| instance | vars | basis | Mathilda / grobx | grobx checker=0 / grobx | Macaulay2 / grobx | Macaulay2 (pub.) / grobx | Macaulay2 F4 (pub.) / grobx |
|---|---|---|---|---|---|---|---|
| ccode-newton48t5-p65521 | 5 | 5 | 2.55 | — | >limit | 1456 | 102 |
| colour-myciel5-k3-p65521 | 47 | 1 | 12.1 | — | >limit | 69.2 | 25.9 |

### GF(65521), grevlex, extra set

| instance | vars | basis | Mathilda / grobx | grobx checker=0 / grobx | Macaulay2 / grobx | Macaulay2 (pub.) / grobx | Macaulay2 F4 (pub.) / grobx |
|---|---|---|---|---|---|---|---|
| biomd-123-p65521 | 14 | 58 | 9.18 | — | >limit | — | — |
| biomd-365-p65521 | 30 | 301 | 4.16 | — | 3.4 | — | — |
| biomd-431-p65521 | 27 | 203 | 5.49 | — | 3.02 | — | — |
| biomd-951-p65521 | 34 | 614 | 3.25 | — | 7.38 | — | — |
| brent-232-r11-fix9s1-p65521 | 32 | 65 | 11.2 | — | 17.7 | — | — |
| chandra-10-p65521 | 10 | 512 | 5.67 | — | >limit | — | — |
| chandra-6-p65521 | 6 | 32 | 12.9 | — | 15.8 | — | — |
| chandra-7-p65521 | 7 | 64 | 1.53 | — | 54.6 | — | — |
| chandra-8-p65521 | 8 | 128 | 2.12 | — | 150 | — | — |
| chandra-9-p65521 | 9 | 256 | 26.1 | — | >limit | — | — |
| Geometry.Butterfly_1-p65521 | 11 | 81 | 11 | — | 177 | — | — |
| Geometry.Chou.160_1-p65521 | 9 | 133 | 2.39 | — | 41 | — | — |
| Geometry.Chou.274_2-p65521 | 11 | 146 | 2.51 | — | >limit | — | — |
| Geometry.Chou.317_1-p65521 | 13 | 141 | 2.04 | — | 28.7 | — | — |
| Geometry.Chou.389_1-p65521 | 11 | 243 | 2.03 | — | 41.4 | — | — |
| Geometry.Chou.393_1-p65521 | 11 | 156 | 4.36 | — | 68 | — | — |
| Geometry.Chou.393_2-p65521 | 8 | 67 | 5.97 | — | 37.3 | — | — |
| Geometry.Chou.420_2-p65521 | 11 | 57 | 1.83 | — | 26.9 | — | — |
| Geometry.Chou.428_1-p65521 | 11 | 205 | 4.86 | — | 26.4 | — | — |
| Geometry.Chou.451_1-p65521 | 17 | 304 | 2.59 | — | >limit | — | — |
| Geometry.Chou.475_1-p65521 | 13 | 90 | 2.01 | — | 20.8 | — | — |
| colour-g40m94s1-k3-p65521 | 40 | 1 | 20.1 | — | 4.85 | — | — |
| Curves.curve15_20-p65521 | 18 | 185 | 3 | — | >limit | — | — |
| Curves.curve3_20-p65521 | 6 | 438 | 2.71 | — | >limit | — | — |
| Curves.curve4_20-p65521 | 7 | 281 | 2.68 | — | >limit | — | — |
| Curves.curve5_20-p65521 | 8 | 230 | 2.49 | — | >limit | — | — |
| Curves.curve6_20-p65521 | 9 | 197 | 1.46 | — | >limit | — | — |
| Curves.curve7_20-p65521 | 10 | 180 | 24.7 | — | 87.9 | — | — |
| Curves.curve8_20-p65521 | 11 | 177 | 3.04 | — | >limit | — | — |
| Curves.curve9_20-p65521 | 12 | 170 | 6.14 | — | 56.8 | — | — |
| Curves.scurve7_20-p65521 | 10 | 124 | 4.55 | — | 22.8 | — | — |
| Curves.scurve7_22-p65521 | 10 | 140 | 1.48 | — | 20.1 | — | — |
| Curves.scurve7_24-p65521 | 10 | 161 | 2.77 | — | >limit | — | — |
| cyclic-5-p65521 | 5 | 20 | 0.234 | — | 0.982 | — | — |
| cyclic-6-p65521 | 6 | 45 | 0.476 | — | 5.52 | — | — |
| cyclic-7-p65521 | 7 | 209 | 3.22 | — | >limit | — | — |
| eco-10-p65521 | 10 | 203 | 2.2 | — | >limit | — | — |
| eco-11-p65521 | 11 | 389 | 3.58 | — | >limit | — | — |
| eco-7-p65521 | 7 | 32 | 0.89 | — | 11 | — | — |
| eco-8-p65521 | 8 | 59 | 1.95 | — | 85.5 | — | — |
| eco-9-p65521 | 9 | 106 | 1.94 | — | 236 | — | — |
| henrion-4-p65521 | 4 | 9 | 0.498 | — | 1.09 | — | — |
| henrion-5-p65521 | 5 | 25 | 1.48 | — | 6.06 | — | — |
| henrion-6-p65521 | 6 | 90 | 2.15 | — | 61.5 | — | — |
| katsura-10-p65521 | 10 | 272 | 4.44 | — | >limit | — | — |
| katsura-7-p65521 | 7 | 41 | 2.16 | — | 48.6 | — | — |
| katsura-8-p65521 | 8 | 74 | 1.97 | — | 83.8 | — | — |
| katsura-9-p65521 | 9 | 143 | 4.42 | — | >limit | — | — |
| mq-10-p65521 | 10 | 426 | 12.7 | — | >limit | — | — |
| mq-7-p65521 | 7 | 67 | 5.32 | — | 299 | — | — |
| mq-8-p65521 | 8 | 128 | 5.97 | — | 555 | — | — |
| mq-9-p65521 | 9 | 223 | 8.65 | — | >limit | — | — |
| mqbool-14-p65521 | 14 | 14 | 2.23 | — | >limit | — | — |
| mqbool-15-p65521 | 15 | 15 | 2.28 | — | >limit | — | — |
| mqpd-10-p65521 | 10 | 223 | 17.9 | — | >limit | — | — |
| mqpd-7-p65521 | 7 | 39 | 4.19 | — | 321 | — | — |
| mqpd-8-p65521 | 8 | 67 | 6.15 | — | 337 | — | — |
| mqpd-9-p65521 | 9 | 128 | 6.31 | — | >limit | — | — |
| noon-5-p65521 | 5 | 72 | 2.49 | — | 13.9 | — | — |
| noon-6-p65521 | 6 | 187 | 2.61 | — | 43.6 | — | — |
| noon-7-p65521 | 7 | 495 | 3.72 | — | 118 | — | — |
| noon-8-p65521 | 8 | 1338 | 5.9 | — | >limit | — | — |
| reimer-4-p65521 | 4 | 17 | 0.363 | — | 1.51 | — | — |
| reimer-5-p65521 | 5 | 38 | 0.121 | — | 3.95 | — | — |
| reimer-6-p65521 | 6 | 95 | 2.58 | — | >limit | — | — |
| Behnke-p65521 | 5 | 746 | 3 | — | >limit | — | — |
| Paris.ahml-p65521 | 5 | 95 | 2.32 | — | >limit | — | — |
| Paris.ilias13-p65521 | 7 | 246 | 2.75 | — | >limit | — | — |
| Random1-p65521 | 3 | 4 | 1.7 | — | >limit | — | — |
| Random2-p65521 | 3 | 4 | 1.56 | — | >limit | — | — |
| Singular.schwarz_11-p65521 | 11 | 716 | 10.6 | — | >limit | — | — |
| sparse-10-p65521 | 10 | 19 | 4.53 | — | 204 | — | — |
| sparse-12-p65521 | 12 | 23 | 3.05 | — | >limit | — | — |
| sparse-14-p65521 | 14 | 27 | 1.78 | — | >limit | — | — |
| sparse-8-p65521 | 8 | 15 | 2.05 | — | 35.6 | — | — |

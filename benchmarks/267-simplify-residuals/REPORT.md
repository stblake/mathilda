# 267 — Simplify on the integration benchmarks' residuals

`Simplify[D[F, x] - f]` for every answer F (any system) in benchmarks 256–266 with a PossibleZeroQ verdict. Run 2026-11-30, Mathilda 0.6923, 37690 cases, tiers [10] s, load 6.6, wall 4903 s.

## Outcomes

| outcome | cases |
|---|---:|
| ZERO | 31388 |
| RESIDUE | 3503 |
| TIMEOUT | 2398 |
| OK-NONZERO | 378 |
| MEMKILL | 20 |
| CRASH | 3 |

ZERO by CPU band: <0.1 s: 29279, <1 s: 1658, <10 s: 451

CPU over all zero cases: p50 0.0032 s, p95 10.005 s, p99 10.093 s; total 29036 s.

## Classes

Ranked by count. *oracle*: of the class's smallest cases, which cheaper mechanism reaches 0 (`none`: no oracle does).

| class | cases | CPU s | oracle (sample) | time sink (TIMEOUT/SLOW) | smallest example (leaves) |
|---|---:|---:|---|---|---|
| RESIDUE:RootSum | 1222 | 210 | none 19, SimplifyTogether 6 |  | `b85116cf566cd770` (46) |
| RESIDUE:SF | 921 | 389 | none 25 |  | `4cd8b03266211128` (49) |
| TIMEOUT:Root | 537 | 5347 | CRASH 9, none 7, ConstantFieldReduce 5, SimplifyTogether 3, TogetherExtension 1 | TrigRationalTop/PipelineGeneral 95, BottomUpTop 84, TrigRationalTop 67, BottomUpTop/DispatchRadicalRational 54 | `5eaeb74616909a47` (240) |
| TIMEOUT:Trig | 405 | 4064 | none 17, TogetherTrigToExp 6, SimplifyTogether 2 | TogetherExtension 130, TrigRationalTop 75, BottomUpTop/PipelineTrig 64, BottomUpTop 44 | `27b3f4c55ac9ee82` (111) |
| TIMEOUT:Log+R2+cnest | 265 | 2657 | none 24, ConstantFieldReduce 1 | TogetherExtension 125, ConstantFieldPre 75, BottomUpTop/PipelineLogExp 20, BottomUpTop/DispatchSplit 14 | `766fbc1f30b99853` (342) |
| TIMEOUT:Log+R4++cflat | 207 | 2082 | none 21, SimplifyTogether 3, TogetherTrigToExp 1 | TogetherExtension/DispatchRadicalRational 59, TogetherExtension 51, AlgebraicFieldTop 39, BottomUpTop/DispatchRadicalRational 12 | `8da2703e34cfb943` (247) |
| RESIDUE:Exp+R3+cflat | 205 | 290 | none 25 |  | `d00623c9896161e3` (172) |
| RESIDUE:Trig | 180 | 235 | none 19, TogetherTrigToExp 6 |  | `fc65c25f32d7741c` (10) |
| RESIDUE:Root | 116 | 306 | none 21, ConstantFieldReduce 3, SimplifyTogether 1 |  | `30b36318370c2d39` (176) |
| TIMEOUT:Exp+R2+cnest | 107 | 1074 | none 25 | BottomUpTop/PipelineGeneral 35, ConstantFieldPre 26, ConstantFieldPre/PipelineGeneral 10, ConstantFieldPre/DispatchRadicalRational 9 | `80219118336ec39c` (452) |
| TIMEOUT:Log+rat+cnest | 99 | 998 | CRASH 16, Together 3, SimplifyTogether 3, ConstantFieldReduce 2, none 1 | ConstantFieldPre 39, TogetherExtension 22, ? 20, TrigRationalTop 7 | `d24f040ccc0be43e` (490) |
| SLOW:Log+R4++cflat | 97 | 330 | SimplifyTogether 17, LogFactorSimplify 6, none 2 | BottomUpTop/DispatchAlgebraicField 21, BottomUpTop/DispatchRadicalRational 19, TogetherExtension/DispatchRadicalRational 18, TogetherExtension 14 | `2a359cd546bd3b58` (210) |
| TIMEOUT:Log+Exp+R2+cnest | 96 | 963 | none 25 | ConstantFieldPre 46, TogetherExtension 16, BottomUpTop 10, AlgebraicFieldTop 9 | `ddf606fa1eca1ce3` (561) |
| SLOW:Root | 92 | 226 | LogFactorSimplify 17, SimplifyTogether 4, none 2, ConstantFieldReduce 2 | TrigRationalTop 63, BottomUpTop/DispatchSplit 7, BottomUpTop/DispatchRadicalRational 6, AlgebraicFieldTop 6 | `dc55dfb3e40ab385` (246) |
| RESIDUE:Log+rat+cflat | 78 | 4 | none 21, LogFactorSimplify 4 |  | `23facf53af237663` (330) |
| TIMEOUT:Exp+R4++cflat | 76 | 765 | none 25 | TrigExpVanish/PipelineGeneral 39, TrigExpVanish 19, BottomUpTop/PipelineGeneral 14, ? 2 | `4eaf3b95f98d7e7d` (328) |
| RESIDUE:Exp+R4++cflat | 74 | 201 | none 22, SimplifyTogether 3 |  | `dbc683bf8cad0620` (117) |
| TIMEOUT:Log+R2+cflat | 65 | 651 | none 22, SimplifyTogether 3 | TogetherExtension 39, AlgebraicFieldTop 9, BottomUpTop 6, BottomUpTop/PipelineLogExp 3 | `898b9e9ac1f1c4ae` (368) |
| RESIDUE:Log+R2 | 63 | 4 | none 17, LogFactorSimplify 7, PowerExpandSimplify 1 |  | `fb0d72ee2837147d` (29) |
| RESIDUE:Log+R2+cflat | 60 | 21 | none 16, SimplifyTogether 8, LogFactorSimplify 1 |  | `dcba06beee324ca2` (71) |
| RESIDUE:Exp+R2 | 59 | 84 | none 19, PowerExpandSimplify 5, CRASH 1 |  | `d2d43837126fcee3` (73) |
| TIMEOUT:R4++cflat | 58 | 584 | Together 17, none 8 | ?/DispatchAlgebraicField 40, ? 6, AlgebraicFieldTop/DispatchRadicalRational 2, TrigRationalTop 2 | `b80bb1e02e58d9d2` (299) |
| RESIDUE:Exp+R2+cflat | 50 | 42 | PowerExpandSimplify 15, none 7, SimplifyTogether 3 |  | `6904ca33d4de231d` (78) |
| SLOW:Log+R3+cflat | 50 | 130 | SimplifyTogether 21, TogetherTrigToExp 4 | BottomUpTop/DispatchSplit 14, BottomUpTop/DispatchAlgebraicField 12, TogetherExtension/DispatchRadicalRational 8, BottomUpTop/DispatchRadicalRational 8 | `74e2a1d613d73ec1` (246) |
| TIMEOUT:Exp+R3+cflat | 46 | 463 | none 23, CRASH 2 | AlgebraicFieldTop 15, TrigExpVanish/PipelineGeneral 11, BottomUpTop/PipelineGeneral 7, TrigExpVanish 5 | `369886a826de985e` (215) |
| TIMEOUT:R2+cnest | 46 | 462 | none 25 | ConstantFieldPre 36, ? 7, AlgebraicFieldTop 1, AlgebraicFieldTop/DispatchSplit 1 | `622631769b500de8` (245) |
| TIMEOUT:SF | 46 | 462 | none 24, SimplifyTogether 1 | BottomUpTop 19, AlgebraicFieldTop 9, BottomUpTop/PipelineTrig 5, TrigRationalTop/DispatchSpecialFunctions 2 | `7a9bbc4deb7e1af4` (371) |
| RESIDUE:Log+R3+cflat | 44 | 120 | none 12, SimplifyTogether 8, CRASH 3, TogetherTrigToExp 2 |  | `95c63f897f111822` (68) |
| TIMEOUT:R3+cflat | 44 | 445 | none 14, Together 8, SimplifyTogether 2, LogFactorSimplify 1 | ?/DispatchAlgebraicField 13, ? 12, TrigRationalTop/DispatchAlgebraicField 4, AlgebraicFieldTop 3 | `b986105fe8e4cf8d` (434) |
| RESIDUE:Exp+R2+cnest | 42 | 97 | none 25 |  | `1217e43912e0eb46` (169) |
| RESIDUE:Log+R2+cnest | 42 | 85 | none 21, ConstantFieldReduce 3, PowerExpandSimplify 1 |  | `9015ecfaf1db14d5` (204) |
| TIMEOUT:Log+R3+cflat | 42 | 423 | none 17, SimplifyTogether 7, TogetherTrigToExp 1 | AlgebraicFieldTop 12, TogetherExtension 11, TogetherExtension/DispatchRadicalRational 7, TrigRationalTop 4 | `1d1c79c13929515c` (289) |
| RESIDUE:Log+Exp+R4++cflat | 39 | 46 | none 21, LogFactorSimplify 4 |  | `79a09808c7b6ee95` (139) |
| RESIDUE:Log+Exp+rat | 37 | 6 | LogFactorSimplify 25 |  | `78d9c7f32656c21f` (32) |
| SLOW:Log+R2+cnest | 36 | 89 | CRASH 12, Together 9, SimplifyTogether 4 | TogetherExtension 33, BottomUpTop 1, BottomUpTop/PipelineLogExp 1, BottomUpTop/DispatchSplit 1 | `ebb3d9611deed035` (451) |
| RESIDUE:Log+rat | 35 | 1 | LogFactorSimplify 22, none 3 |  | `45f1609c718b8c92` (45) |
| TIMEOUT:Exp+R2+cflat | 32 | 321 | none 20, SimplifyTogether 5 | BottomUpTop/PipelineGeneral 22, TrigExpVanish/PipelineGeneral 6, AlgebraicFieldTop/PipelineGeneral 1, BottomUpTop/PipelineTrig 1 | `3dd7e3dd29d8b9d6` (408) |
| TIMEOUT:R3+cnest | 31 | 313 | CRASH 15, none 8, Together 2 | ? 23, ConstantFieldPre 8 | `61d45aefc0d1c1e8` (1317) |
| RESIDUE:Exp+rat+cnest | 30 | 97 | none 23, SimplifyTogether 1, ConstantFieldReduce 1 |  | `769ebe0d93e5e676` (174) |
| RESIDUE:Log+R3 | 30 | 5 | none 21, LogFactorSimplify 4 |  | `37ab6c11a2884478` (63) |
| TIMEOUT:Exp+rat+cnest | 27 | 272 | none 23, Together 1, ConstantFieldReduce 1 | TogetherExtension/PipelineGeneral 4, ConstantFieldPre 4, ConstantFieldPre/PipelineGeneral 3, TrigExpVanish/PipelineGeneral 3 | `7ee24b7515348fef` (247) |
| RESIDUE:Log+R4++cflat | 25 | 58 | none 18, SimplifyTogether 4, TogetherTrigToExp 2, LogFactorSimplify 1 |  | `e5c3653b8bf937ae` (114) |
| SLOW:Trig | 24 | 62 | TogetherTrigToExp 11, Together 5, SimplifyTogether 5, FunctionExpandSimplify 3 | BottomUpTop/PipelineTrig 17, BottomUpTop 4, BottomUpTop/PipelineGeneral 2, AlgebraicFieldTop/PipelineTrig 1 | `4d1bd68d1fed3c7f` (165) |
| RESIDUE:Exp+R3 | 23 | 24 | none 23 |  | `dafd7bc1c02baa25` (133) |
| RESIDUE:Log+rat+cnest | 23 | 19 | ConstantFieldReduce 15, Together 4, SimplifyTogether 3, none 1 |  | `0047780389bd7341` (170) |
| RESIDUE:Log+Exp+R3+cflat | 21 | 21 | none 21 |  | `208eb7c13ec8128d` (83) |
| TIMEOUT:Log+Exp+R2+cflat | 20 | 201 | none 20 | BottomUpTop 9, TogetherExtension 8, PostPasses 1, TrigRationalTop 1 | `c38a1f6ef6a48f40` (987) |
| TIMEOUT:Log+Exp+R4++cflat | 19 | 190 | none 10, CRASH 9 | BottomUpTop/PipelineLogExp 8, TogetherExtension 5, BottomUpTop/PipelineTrig 2, PostPasses 2 | `153b5fc2e7805de5` (562) |
| TIMEOUT:RootSum | 18 | 60 | none 16, SimplifyTogether 1, CRASH 1 | ? 12, BottomUpTop/PipelineLogExp 2, TrigRationalTop/DispatchSplit 2, TrigExpVanish/PipelineGeneral 1 | `a2d8712e09c43f2f` (304) |
| RESIDUE:Log+Exp+R2 | 17 | 8 | none 13, TogetherTrigToExp 4 |  | `4d98eeb1a9352285` (101) |
| SLOW:Log+rat | 17 | 74 | Together 11, CRASH 6 | BottomUpTop/PipelineLogExp 17 | `72d4b794a7017805` (218) |
| SLOW:Log+rat+cflat | 17 | 45 | Together 16, SimplifyTogether 1 | TogetherExtension 9, TrigRationalTop 8 | `816cc2e09aa45989` (472) |
| TIMEOUT:R2+cflat+abs | 17 | 170 | none 17 | BottomUpTop/PipelineGeneral 9, TogetherExtension/PipelineGeneral 5, AlgebraicFieldTop/PipelineGeneral 2, TogetherExtension/DispatchSplit 1 | `edc7d3cda78c5933` (128) |
| RESIDUE:Log+Exp+R2+cflat | 14 | 16 | none 9, SimplifyTogether 5 |  | `6457395b93bd67f7` (173) |
| SLOW:Log+R2+cflat | 14 | 47 | SimplifyTogether 10, LogFactorSimplify 4 | TogetherExtension 4, BottomUpTop 3, BottomUpTop/DispatchRadicalRational 3, BottomUpTop/DispatchSplit 2 | `3d256f9e3e1d5bc6` (534) |
| RESIDUE:R2+cnest | 13 | 3 | none 7, PowerExpandSimplify 6 |  | `0d192804bdac9916` (107) |
| SLOW:R4++cflat | 13 | 33 | Together 10, SimplifyTogether 2, LogFactorSimplify 1 | RationalTop/DispatchAlgebraicField 6, RationalTop/DispatchRadicalRational 2, RationalTop/PipelineRational 2, BottomUpTop/DispatchSplit 1 | `eb9c195f6af0ffed` (285) |
| TIMEOUT:Log+Exp+rat+cnest | 13 | 131 | ConstantFieldReduce 11, Together 1, none 1 | TogetherExtension 6, ConstantFieldPre 5, ? 1, TrigRationalTop/DispatchRadicalRational 1 | `9e8f19d8483abecf` (723) |
| SLOW:Exp+R4++cflat | 12 | 20 | CRASH 10, LogFactorSimplify 2 | TrigExpVanish/PipelineGeneral 8, TrigRationalTop 3, PostPasses/PipelineGeneral 1 | `f6a04686f44940fa` (315) |
| SLOW:R3+cflat | 12 | 42 | SimplifyTogether 8, Together 3, none 1 | AlgebraicFieldTop 7, RationalTop/PipelineRational 2, BottomUpTop/DispatchAlgebraicField 1, AlgebraicFieldTop/DispatchRadicalRational 1 | `c81efd6cf0441110` (690) |
| TIMEOUT:Exp+R3 | 12 | 121 | none 12 | PostPasses 11, BottomUpTop/DispatchRadicalRational 1 | `7051d1eec855a92e` (106) |
| RESIDUE:R2 | 11 | 1 | none 9, PowerExpandSimplify 2 |  | `a7f4dac77d13c1a8` (28) |
| TIMEOUT:Log+Exp+R3+cflat | 11 | 111 | none 6, CRASH 5 | AlgebraicFieldTop 3, TogetherExtension 2, BottomUpTop/PipelineLogExp 2, BottomUpTop/PipelineGeneral 1 | `67a3b91260ea9fb0` (493) |
| SLOW:rat+cnest | 9 | 40 | ConstantFieldReduce 6, SimplifyTogether 2, LogFactorSimplify 1 | ConstantFieldPre 9 | `4be00c15e90abab3` (5627) |
| TIMEOUT:Log+Exp+R4++cnest | 9 | 91 | CRASH 6, none 3 | ? 6, ConstantFieldPre 3 | `60c12d0004158fc3` (1975) |
| SLOW:Exp+R4+ | 8 | 14 | SimplifyTogether 5, LogFactorSimplify 3 | AlgebraicFieldTop 5, TrigExpVanish 3 | `e0aa8ec5943149ce` (5551) |
| SLOW:R2+cflat | 8 | 20 | SimplifyTogether 6, LogFactorSimplify 1, none 1 | AlgebraicFieldTop 4, BottomUpTop/DispatchAlgebraicField 1, BottomUpTop/DispatchSplit 1, BottomUpTop/DispatchRadicalRational 1 | `9721dc5297baa65c` (454) |
| TIMEOUT:Exp+R4++cnest | 8 | 81 | none 6, CRASH 2 | ? 5, BottomUpTop/PipelineGeneral 2, ConstantFieldPre 1 | `b15658d4ca86a6c8` (1105) |
| TIMEOUT:rat+cnest | 8 | 81 | none 7, SimplifyTogether 1 | ConstantFieldPre 3, ConstantFieldPre/PipelineGeneral 2, ? 1, NestedConstantField/DispatchRadicalRational 1 | `9dbdd6f3e02c2f31` (279) |
| SLOW:Log+Exp+rat | 7 | 12 | Together 3, SimplifyTogether 3, FunctionExpandSimplify 1 | BottomUpTop/PipelineGeneral 4, BottomUpTop/PipelineTrig 2, BottomUpTop 1 | `14f1cd2553474276` (399) |
| SLOW:SF | 7 | 18 | CRASH 7 | BottomUpTop 3, BottomUpTop/DispatchSplit 3, BottomUpTop/DispatchRadicalRational 1 | `dc4c901e02764924` (157) |
| TIMEOUT:Log+rat | 7 | 60 | Together 7 | BottomUpTop/PipelineLogExp 5, ? 1, TrigRationalTop/DispatchSplit 1 | `71408d413120a60c` (493) |
| TIMEOUT:R4++cnest | 7 | 70 | none 6, PowerExpandSimplify 1 | ConstantFieldPre 5, BottomUpTop 2 | `3eb5badc2d498a82` (648) |
| RESIDUE:R4++cflat | 6 | 17 | none 5, PowerExpandSimplify 1 |  | `0b81f16928232db6` (383) |
| SLOW:rat+cflat | 6 | 22 | CRASH 6 | BottomUpTop/DispatchRadicalRational 2, RationalTop/DispatchRadicalRational 2, RationalTop/PipelineRational 1, RationalTop 1 | `c20bd9ab49004d79` (81) |
| TIMEOUT:Exp+rat | 6 | 60 | none 3, SimplifyTogether 3 | TrigExpVanish/PipelineGeneral 5, BottomUpTop 1 | `6ec6d9866253671c` (298) |
| SLOW:Exp+R3+cflat | 5 | 10 | CRASH 5 | AlgebraicFieldTop 4, TrigExpVanish 1 | `d5298dfdae9d9fac` (2160) |
| TIMEOUT:Log+R4++cnest | 5 | 50 | none 3, CRASH 2 | ? 3, BottomUpTop/PipelineLogExp 2 | `0b391f2d5ec19d1b` (774) |
| TIMEOUT:rat+cflat | 5 | 50 | CRASH 5 | ?/DispatchRadicalRational 3, ?/DispatchAlgebraicField 2 | `5f3060f8a0ae2e54` (199) |
| RESIDUE:Exp+rat | 4 | 2 | none 3, SimplifyTogether 1 |  | `80d69fec0b93ca50` (69) |
| RESIDUE:Log+Exp+R2+cnest | 4 | 12 | none 4 |  | `aeb61b301db3eacf` (231) |
| RESIDUE:Log+R4+ | 4 | 0 | LogFactorSimplify 4 |  | `4e7ff3cdf2a1ff69` (229) |
| RESIDUE:R2+cflat | 4 | 0 | none 4 |  | `eaf61dc96165fe2a` (115) |
| TIMEOUT:Log+R2+cnest+abs | 4 | 40 | CRASH 4 | TogetherExtension 2, BottomUpTop/PipelineGeneral 1, TogetherExtension/PipelineGeneral 1 | `fecdca4344742bc6` (1462) |
| SLOW:Exp+R2+cflat | 3 | 8 | LogFactorSimplify 3 | TrigRationalTop 2, BottomUpTop/PipelineGeneral 1 | `ae0f232f8ed802ef` (462) |
| SLOW:Log+Exp+R2+cflat | 3 | 8 | CRASH 3 | TrigRationalTop 2, TogetherExtension 1 | `bef932233d632c74` (1669) |
| SLOW:Log+Exp+R4++cflat | 3 | 9 | LogFactorSimplify 3 | TrigRationalTop 3 | `3191ab6a963f886f` (905) |
| RESIDUE:Log+Exp+rat+cflat | 2 | 1 | none 2 |  | `f6a1c477e43be3b0` (452) |
| RESIDUE:Log+R4++cnest | 2 | 1 | CRASH 2 |  | `245b1bb8437ff637` (323) |
| SLOW:Exp+rat | 2 | 5 | SimplifyTogether 2 | BottomUpTop/PipelineGeneral 2 | `513bdee6727aa9ee` (948) |
| SLOW:R2+cnest | 2 | 9 | ConstantFieldReduce 1, LogFactorSimplify 1 | ConstantFieldPre 2 | `011d9ef995220700` (167) |
| TIMEOUT:Exp+R2 | 2 | 20 | none 2 | BottomUpTop/PipelineGeneral 2 | `0a638172abc427c6` (184) |
| TIMEOUT:Exp+R2+cnest+abs | 2 | 20 | CRASH 2 | BottomUpTop/PipelineGeneral 2 | `b43cc2954c72b8ae` (1211) |
| TIMEOUT:Exp+R3+cnest | 2 | 20 | CRASH 2 | ConstantFieldPre 2 | `f502f36fe642b0d3` (909) |
| TIMEOUT:Exp+R4+ | 2 | 20 | CRASH 2 | TrigExpVanish/PipelineGeneral 1, TrigRationalTop 1 | `b1b67192409a9c8d` (38075) |
| TIMEOUT:Log+Exp+R3 | 2 | 20 | none 2 | TogetherExtension/DispatchSplit 1, TogetherExtension 1 | `5d9481f82eb32e64` (1088) |
| TIMEOUT:Log+Exp+R3+cnest | 2 | 20 | CRASH 2 | ConstantFieldPre 1, AlgebraicFieldTop 1 | `486478d8d4a5e20d` (1092) |
| TIMEOUT:Log+R2+cflat+abs | 2 | 20 | none 2 | BottomUpTop/PipelineGeneral 1, AlgebraicFieldTop/PipelineGeneral 1 | `06d08db2f8d722b1` (238) |
| TIMEOUT:R2+cflat | 2 | 20 | TogetherExtension 1, none 1 | AlgebraicFieldTop 1, ? 1 | `f97ddef228594934` (1474) |
| CRASH:Root | 1 | 0 |  |  | `f1980c576f4d4232` (3361) |
| CRASH:RootSum | 1 | 0 |  |  | `8dc177466707c334` (6764) |
| CRASH:Trig | 1 | 0 |  |  | `6285dd3a89e89e2a` (2870) |
| RESIDUE:Exp+rat+cflat | 1 | 1 | ConstantFieldReduce 1 |  | `3530359a231380fb` (184) |
| RESIDUE:Log+Exp+R4+ | 1 | 0 | CRASH 1 |  | `3be574980ddffaf0` (397) |
| RESIDUE:Log+Exp+rat+cnest | 1 | 0 | CRASH 1 |  | `f4557211dd83ea27` (273) |
| SLOW:Log+R4+ | 1 | 2 | CRASH 1 | BottomUpTop/DispatchSplit 1 | `6bd420dc19a1909b` (1176) |
| SLOW:R3+cnest | 1 | 1 | CRASH 1 | ConstantFieldPre 1 | `22c4544fff5ad1b9` (3282) |
| SLOW:R4++cnest | 1 | 4 | Together 1 | RationalTop/PipelineRational 1 | `b10b0973a7c3b00f` (646) |
| SLOW:RootSum | 1 | 7 | SimplifyTogether 1 | BottomUpTop 1 | `bdacb59e66fe0a02` (3774) |
| TIMEOUT:Exp+rat+cflat | 1 | 10 | SimplifyTogether 1 | TrigExpVanish/PipelineGeneral 1 | `7db364eaaa2c810f` (209) |
| TIMEOUT:Log+Exp+R2+cnest+abs | 1 | 10 | CRASH 1 | BottomUpTop/PipelineGeneral 1 | `fdb45e3d08a15096` (2279) |
| TIMEOUT:Log+R3 | 1 | 10 | none 1 | PostPasses 1 | `dcec771ef84f26b7` (107) |
| TIMEOUT:Log+R3+cnest | 1 | 10 | CRASH 1 | TogetherExtension 1 | `821bdb589d4fc949` (1912) |

## Smallest example per class (top 30)

### RESIDUE:RootSum — `b85116cf566cd770` (sympy, 261)

```
f = (2*Log[x])/(x*(-2 + Log[x]^3))
F = RootSum[(((27)*((#1)^(3)))-(4)) &, ((#1)*(Log[((((-(9)))*((#1)^(2)))/(2))+(Log[x])])) &]
Simplify -> (-2*Log[x])/(x*(-2 + Log[x]^3)) + RootSum[27*#1^3 - 4 &, #1/(x*(Log[x] - (9*#1^2)/2)) &]
```

### RESIDUE:SF — `4cd8b03266211128` (Wolfram, 256)

```
f = 1/Sqrt[1 + x^3]
F = x*Hypergeometric2F1[1/3, 1/2, 4/3, -x^3]
Simplify -> -(1/Sqrt[1 + x^3]) + Hypergeometric2F1[1/3, 1/2, 4/3, -x^3] - (3*x^3*Hypergeometric2F1[4/3, 3/2, 7/3, -x^3])/8
```

### TIMEOUT:Root — `5eaeb74616909a47` (Mathilda, 261)

```
f = (x*Log[-1 + 3*x])/(1 + x)^(1/4)
F = (16*Sqrt[2]*ArcTan[(3^(1/4)*(1 + x)^(1/4))/Sqrt[2]])/(7*3^(3/4)) - (16*Sqrt[2]*Log[Sqrt[2]/3^(1/4) + (1 + x)^(1/4)])/(7*3^(3/4)) - (8*Sqrt[2]*Log[(2 + Sqrt[3]*Sqrt[1 + x])/Sqrt[3]])/(7*3^(3/4)) + (112*(1 + x)^(3/4) - 48*(1 + x)^(7/4) - 196*(1 + x)^(3/4)*Log[-1 + 3*x] + 84*(1 + x)^(7/4)*Log[-1 + 3*x] + 84*Log[-1 + 3*x]*Root[-4 + 3*#1^4 &, 2]^3)/147
```

### TIMEOUT:Trig — `27b3f4c55ac9ee82` (FriCAS, 259)

```
f = (-6*E^x*x*Sec[x^2]^2*Tan[x^2]^2)/(1 + Tan[x^2]^2)^2 + (3*E^x*x*Sec[x^2]^2)/(1 + Tan[x^2]^2) + (3*E^x*Tan[x^2])/(2*(1 + Tan[x^2]^2))
F = (((((3)*(Cos[(x)^(2)]))*(Exp[x]))*(Sin[(x)^(2)])))/(2)
```

### TIMEOUT:Log+R2+cnest — `766fbc1f30b99853` (FriCAS, 261)

```
f = 1/(x*(-1 - 2*Log[x] - Log[x]^2 + 2*Log[x]^3 + Log[x]^4))
F = (((((((-(4))))*(((((4)*((2)^(((1)/(2)))))+(5)))^(((1)/(2)))))*(ArcTan[((((((5)*((2)^(((1)/(2)))))+(((-(8))))))*(((((4)*((2)^(((1)/(2)))))+(5)))^(((1)/(2))))))/((((((((56)*((Log[x])^(2)))+((56)*(Log[x])))+((((56)*((2)^(((1)/(2)))))+(((-(56))))))))^(((1)/(2))))+(((((2)*((14)^(((1)/(2)))))*(Log[x]))+((14)^(((1)/(2))))))))]))+(((((((-(1))))*(((((4)*((2)^(((1)/(2)))))+(((-(5))))))^(((1)/(2)))))*(Log[(((((5)*((2)^(((1)/(2)))))+(8)))*(((((4)*((2)^(((1)/(2)))))+(((-(5))))))^(((1)/(2)))))+(((((2)*((14)^(((1)/(2)))))*(Log[x]))+((14)^(((1)/(2))))))]))+((((((4)*((2)^(((1)/(2)))))+(((-(5))))))^(((1)/(2))))
```

### TIMEOUT:Log+R4++cflat — `8da2703e34cfb943` (FriCAS, 257)

```
f = 1/(x*Log[x]*(3 + Log[x])^(1/4))
F = ((((((-(4))))*(ArcTan[(3)/((((((((3)*((((3)^(((1)/(4)))))^(2)))*((((((Log[x])+(3)))^(((1)/(4)))))^(2)))+(9)))^(((1)/(2))))+(((((3)^(((1)/(4)))))^(3))*((((Log[x])+(3)))^(((1)/(4)))))))]))+((((((-(1))))*(Log[(((((3)^(((1)/(4)))))^(3))*((((Log[x])+(3)))^(((1)/(4)))))+(3)]))+(Log[(((((3)^(((1)/(4)))))^(3))*((((Log[x])+(3)))^(((1)/(4)))))+(((-(3))))])))))/(((3)^(((1)/(4)))))
```

### RESIDUE:Exp+R3+cflat — `d00623c9896161e3` (Mathilda, 261)

```
f = 1/(3 + E^x)^(2/3)
F = -(ArcTan[1/Sqrt[3] + (2*(3 + E^x)^(1/3))/3^(5/6)]/3^(1/6)) + Log[-3^(1/3) + (3 + E^x)^(1/3)]/3^(2/3) - Log[3^(2/3) + 3^(1/3)*(3 + E^x)^(1/3) + (3 + E^x)^(2/3)]/(2*3^(2/3))
Simplify -> -(1/(3 + E^x)^(2/3)) + E^x/(9*3^(2/3) + 3*3^(2/3)*E^x - 9*(3 + E^x)^(2/3)) - (E^x*(1/(3^(2/3)*(3 + E^x)^(2/3)) + 2/(3*(3 + E^x)^(1/3))))/(2*3^(2/3)*(3^(2/3) + 3^(1/3)*(3 + E^x)^(1/3) + (3 + E^x)^(2/3))) - (2*E^x)/(12*(3 + E^x)^(2/3) + 4*3^(2/3)*(3 + E^x) + 4*3^(1/3)*(3 + E^x)^(4/3))
```

### RESIDUE:Trig — `fc65c25f32d7741c` (FriCAS, Mathilda, Wolfram, sympy, 256)

```
f = Sin[x]/x
F = SinIntegral[x]
Simplify -> -(Sin[x]/x) + Sinc[x]
```

### RESIDUE:Root — `30b36318370c2d39` (Mathilda, 257)

```
f = -(1/(2 + E^(-2*x))^(2/3))
F = (Log[36*(2 + E^(-2*x))^(1/3) - 18*Root[108 + #1^6 &, 2] + Root[108 + #1^6 &, 2]^4]*Root[108 + #1^6 &, 2])/4 + (Log[E^(-2*x)]*(-18*Root[108 + #1^6 &, 2] - Root[108 + #1^6 &, 2]^4))/144 + (Log[18*(2 + E^(-2*x))^(1/3) - Root[108 + #1^6 &, 2]^4]*(6*Root[108 + #1^6 &, 2] + Root[108 + #1^6 &, 2]^4))/48
Simplify -> (-8*(-2)^(1/3) + (6*I)*(-2)^(1/3)*Sqrt[3] + 2*(-1)^(5/6)*2^(1/3)*Sqrt[3] - (4*(-2)^(1/3))/E^(2*x) + (4*(-1)^(5/6)*2^(1/3)*Sqrt[3])/E^(2*x) + 32/(2 + E^(-2*x))^(2/3) + 16/(E^(2*x)*(2 + E^(-2*x))^(2/3)) - 16*(2 + E^(-2*x))^(1/3) + 4*(-2)^(1/3)*(2 + E^(-2*x)) - 4*(-1)^(5/6)*2^(1/3)*Sqrt[3]*(2 + E^(-2*x)))/(32 - 16*(2 + E^(-2*x)))
```

### TIMEOUT:Exp+R2+cnest — `80219118336ec39c` (Mathilda, 261)

```
f = (E^x*(-1 + E^x)*Sqrt[1 + E^x + E^(2*x)])/(2*(-1 + E^x + E^(2*x)))
F = (-E^x + Sqrt[1 + E^x + E^(2*x)])/4 + 3/(-8 + 16*(-E^x + Sqrt[1 + E^x + E^(2*x)])) + Sqrt[-7/5 + 3/Sqrt[5]]*ArcTan[-Sqrt[-3/4 + Sqrt[5]/4] + (I*E^x)/Sqrt[2] - (I*Sqrt[1 + E^x + E^(2*x)])/Sqrt[2]] + (-(1/Sqrt[2]) - 3/Sqrt[10])*ArcTanh[-1/2*1/Sqrt[2] - Sqrt[5/2]/2 - E^x/Sqrt[2] + Sqrt[1 + E^x + E^(2*x)]/Sqrt[2]] + (3*Log[-1 + 2*(-E^x + Sqrt[1 + E^x + E^(2*x)])])/4
```

### TIMEOUT:Log+rat+cnest — `d24f040ccc0be43e` (Mathilda, 261)

```
f = (-1 + 2*Log[x])/(x*(2 - Log[x] - Log[x]^2 - Log[x]^3 + 2*Log[x]^4))
F = Sqrt[17/205 + 2/(5*Sqrt[41])]*ArcTan[Sqrt[11/32 - Sqrt[41]/32]/((-1 - Sqrt[41])/8 + Log[x])] + Sqrt[17/205 - 2/(5*Sqrt[41])]*ArcTan[Sqrt[(11 + Sqrt[41])/32]/((-1 + Sqrt[41])/8 + Log[x])] + Sqrt[88/205 - 8/(5*Sqrt[41])]*ArcTan[-Sqrt[17/5 - (2*Sqrt[41])/5] - Sqrt[22/5 - (2*Sqrt[41])/5]*Log[x]] + Sqrt[88/205 + 8/(5*Sqrt[41])]*ArcTan[-Sqrt[17/5 + (2*Sqrt[41])/5] + Sqrt[22/5 + (2*Sqrt[41])/5]*Log[x]] + Log[1 + ((-1 - Sqrt[41])*Log[x])/4 + Log[x]^2]/(2*Sqrt[41]) - Log[1 + ((-1 + Sqrt[41])*Log[x])/4 + Log[x]^2]/(2*Sqrt[41])
```

### SLOW:Log+R4++cflat — `2a359cd546bd3b58` (Axiom, 261)

```
f = (x*Log[-3 + 2*x])/(1 + 3*x)^(1/4)
F = (((((399)*((2662)^(((1)/(4)))))*(Log[((242)*(((((3)*(x))+(1)))^(((1)/(4)))))+((((2662)^(((1)/(4)))))^(3))]))+((((((-(399)))*((2662)^(((1)/(4)))))*(Log[((242)*(((((3)*(x))+(1)))^(((1)/(4)))))+(((-(1)))*((((2662)^(((1)/(4)))))^(3)))]))+(((((798)*((2662)^(((1)/(4)))))*(ArcTan[(((((2662)^(((1)/(4)))))^(3)))/(((242)*(((((3)*(x))+(1)))^(((1)/(4))))))]))+((((((((756)*(x))+((-(336)))))*(Log[((2)*(x))+((-(3)))]))+(((((-(432)))*(x))+((-(1208)))))))*(((((((3)*(x))+(1)))^(((1)/(4)))))^(3)))))))))/(3969)
```

### TIMEOUT:Log+Exp+R2+cnest — `ddf606fa1eca1ce3` (FriCAS, 261)

```
f = E^x/((1 + E^x)*(-1 - Log[1 + E^x] + 2*Log[1 + E^x]^2 - 2*Log[1 + E^x]^3 + Log[1 + E^x]^4))
F = (((((4)*(((((((((-(4))))*((5)^(((1)/(2)))))+(40)))/(((95)*((5)^(((1)/(2))))))))^(((1)/(2)))))*(ArcTan[((((((10)*((5)^(((1)/(2)))))+(5)))*(((((((((-(4))))*((5)^(((1)/(2)))))+(40)))/(((95)*((5)^(((1)/(2))))))))^(((1)/(2))))))/(((((((((((80)*((5)^(((1)/(2)))))*((Log[(Exp[x])+(1)])^(2)))+(((((-(80))))*((5)^(((1)/(2)))))*(Log[(Exp[x])+(1)])))+((((40)*((5)^(((1)/(2)))))+(200)))))/(((5)^(((1)/(2)))))))^(((1)/(2))))+(((((4)*((5)^(((1)/(2)))))*(Log[(Exp[x])+(1)]))+((((-(2))))*((5)^(((1)/(2)))))))))]))+(((((((-(1))))*(((((((4)*((5)^(((1)/(2)))))+(40)))/(((95)*((5)^(((1)/(2))))))))^(((1)/(2)))))*(Log[(((
```

### SLOW:Root — `dc55dfb3e40ab385` (Mathilda, 261)

```
f = (x*Log[-2 + 3*x])/(2 + x)^(1/4)
F = (64*2^(1/4)*ArcTan[(3^(1/4)*(2 + x)^(1/4))/2^(3/4)])/(7*3^(3/4)) - (64*2^(1/4)*Log[2^(3/4)/3^(1/4) + (2 + x)^(1/4)])/(7*3^(3/4)) - (32*2^(1/4)*Log[2*Sqrt[2/3] + Sqrt[2 + x]])/(7*3^(3/4)) + (224*(2 + x)^(3/4) - 48*(2 + x)^(7/4) - 392*(2 + x)^(3/4)*Log[-2 + 3*x] + 84*(2 + x)^(7/4)*Log[-2 + 3*x] + 168*Log[-2 + 3*x]*Root[-8 + 3*#1^4 &, 2]^3)/147
```

### RESIDUE:Log+rat+cflat — `23facf53af237663` (Mathilda, 262)

```
f = -((x*(2 + x)*Log[x])/(1 + x + x^2)^2) - (2*Log[2 + x^2])/(2 + x)^3
F = -2/(6 + 3*x) - (2*Sqrt[2]*ArcTan[x/Sqrt[2]])/9 - (2*(-1)^(1/3)*(2*(-1)^(2/3)*ArcTanh[1 - 2*(-1)^(2/3)*x] - Log[x]/((-1)^(1/3) + x)))/3 + ((-1)^(2/3)*(2*(-1)^(2/3)*ArcTanh[1 - 2*(-1)^(2/3)*x] - Log[x]/((-1)^(1/3) + x)))/3 - ((-1)^(1/3)*(-2*(-1)^(1/3)*ArcTanh[1 + 2*(-1)^(1/3)*x] - Log[x]/(-(-1)^(2/3) + x)))/3 + (2*(-1)^(2/3)*(-2*(-1)^(1/3)*ArcTanh[1 + 2*(-1)^(1/3)*x] - Log[x]/(-(-1)^(2/3) + x)))/3 + Log[2 + x]/9 + Log[2 + x^2]/(2 + x)^2 - Log[8 + 4*x^2]/18
Simplify -> (54/(6 + 3*x)^2 + 9/(18 + 9*x) - 4/(2 + x^2) - x/(2 + x^2) + (18*x)/((2 + x)^2*(2 + x^2)) - (3*(-1)^(1/3)*Log[x])/(-(-1)^(2/3) + x)^2 + (6*(-1)^(2/3)*Log[x])/(-(-1)^(2/3) + x)^2 + (9*x*(2 + x)*Log[x])/(1 + x + x^2)^2 - (6*(-1)^(1/3)*Log[x])/((-1)^(2/3) + 2*(-1)^(1/3)*x + x^2) + (3*(-1)^(2/3)*Log[x])/((-1)^(2/3) + 2*(-1)^(1/3)*x + x^2))/9
```

### TIMEOUT:Exp+R4++cflat — `4eaf3b95f98d7e7d` (Mathilda, 261)

```
f = (E^x*(3 + E^x)^(1/6))/(-1 + E^x)
F = 6*(3 + E^x)^(1/6) - 2^(1/3)*Sqrt[3]*ArcTan[-(1/Sqrt[3]) + (2^(2/3)*(3 + E^x)^(1/6))/Sqrt[3]] - 2^(1/3)*Sqrt[3]*ArcTan[1/Sqrt[3] + (2^(2/3)*(3 + E^x)^(1/6))/Sqrt[3]] - 2*2^(1/3)*ArcTanh[2^(1/3)/(3 + E^x)^(1/6)] + Log[2^(2/3) - 2^(1/3)*(3 + E^x)^(1/6) + (3 + E^x)^(1/3)]/2^(2/3) - Log[2^(2/3) + 2^(1/3)*(3 + E^x)^(1/6) + (3 + E^x)^(1/3)]/2^(2/3)
```

### RESIDUE:Exp+R4++cflat — `dbc683bf8cad0620` (Wolfram, 257)

```
f = 1/(2 + E^(3*x))^(1/4)
F = (2^(3/4)*(ArcTan[(2 + E^(3*x))^(1/4)/2^(1/4)] - ArcTanh[(2 + E^(3*x))^(1/4)/2^(1/4)]))/3
Simplify -> -((-4 - 2*E^(3*x) + 2*(2 + E^(3*x)))/((2 + E^(3*x))^(1/4)*(-2 + Sqrt[2]*Sqrt[2 + E^(3*x)])*(2 + Sqrt[2]*Sqrt[2 + E^(3*x)])))
```

### TIMEOUT:Log+R2+cflat — `898b9e9ac1f1c4ae` (Wolfram, 257)

```
f = ((2 + Log[x])*(1 + Log[x] + Log[x]^2)^(3/2))/(x*(-1 + Log[x] + Log[x]^2))
F = (57*ArcSinh[(1 + 2*Log[x])/Sqrt[3]])/16 + (Sqrt[1 + Log[x] + Log[x]^2]*(65 + 26*Log[x] + 8*Log[x]^2))/24 + Sqrt[2/5]*(3 + Sqrt[5])*Log[1 - Sqrt[5] + 2*Log[x]] + Sqrt[2/5]*(-3 + Sqrt[5])*Log[1 + Sqrt[5] + 2*Log[x]] - Sqrt[2/5]*(-3 + Sqrt[5])*Log[5 - 3*Sqrt[5] + 10*Log[x] - 4*Sqrt[10]*Sqrt[1 + Log[x] + Log[x]^2]] - Sqrt[2/5]*(3 + Sqrt[5])*Log[5 + 3*Sqrt[5] + 10*Log[x] + 4*Sqrt[10]*Sqrt[1 + Log[x] + Log[x]^2]]
```

### RESIDUE:Log+R2 — `fb0d72ee2837147d` (Mathilda, 260)

```
f = (-3*E^(2*x^2)*x^3)/(2*Sqrt[1 + x^3]) - E^(2*x^2)*Sqrt[1 + x^3] - 4*E^(2*x^2)*x^2*Sqrt[1 + x^3] + Sqrt[x]/Log[x]
F = -(E^(2*x^2)*x*Sqrt[1 + x^3]) + ExpIntegralEi[3*Log[Sqrt[x]]]
Simplify -> (Sqrt[x]*(Log[Sqrt[x]]^(-1) - 2/Log[x]))/2
```

### RESIDUE:Log+R2+cflat — `dcba06beee324ca2` (Wolfram, 257)

```
f = Log[3 + x]/Sqrt[-3 + 3*x]
F = (8*ArcTan[Sqrt[-1 + x]/2] + 2*Sqrt[-1 + x]*(-2 + Log[3 + x]))/Sqrt[3]
Simplify -> ((Sqrt[3]*Sqrt[-1 + x] - Sqrt[-3 + 3*x])*Log[3 + x])/(-3 + 3*x)
```

### RESIDUE:Exp+R2 — `d2d43837126fcee3` (Mathilda, 257)

```
f = (E^x*(1 + E^x))/(-1 - 2*E^(2*x) + E^(3*x))
F = RootSum[-1 - 2*#1^2 + #1^3 &, Log[E^x - #1]/(-4*#1 + 3*#1^2) &] + RootSum[-1 - 2*#1^2 + #1^3 &, (Log[Sqrt[E^(2*x)] - #1]*#1)/(-4*#1 + 3*#1^2) &]
Simplify -> (-E^(5*x) + E^(4*x)*Sqrt[E^(2*x)])/(-1 - 4*E^(2*x) - 4*E^(4*x) + E^(6*x))
```

### TIMEOUT:R4++cflat — `b80bb1e02e58d9d2` (Mathilda, 261)

```
f = (2*(2 + x)^(1/6))/(1 + 2*x)
F = 6*(2 + x)^(1/6) + (3^(2/3)*ArcTan[1/Sqrt[3] - (2*2^(1/6)*(2 + x)^(1/6))/3^(2/3)])/2^(1/6) - (3^(2/3)*ArcTan[1/Sqrt[3] + (2*2^(1/6)*(2 + x)^(1/6))/3^(2/3)])/2^(1/6) - 2^(5/6)*3^(1/6)*ArcTanh[(3/2)^(1/6)/(2 + x)^(1/6)] + ((3/2)^(1/6)*Log[(3/2)^(1/3) - (3/2)^(1/6)*(2 + x)^(1/6) + (2 + x)^(1/3)])/2 - ((3/2)^(1/6)*Log[(3/2)^(1/3) + (3/2)^(1/6)*(2 + x)^(1/6) + (2 + x)^(1/3)])/2
```

### RESIDUE:Exp+R2+cflat — `6904ca33d4de231d` (Wolfram, 256)

```
f = (6 + 9*E^x + 9*E^(2*x) + 3*E^x*x)/(2*Sqrt[3 + 3*E^x])
F = Sqrt[3]*Sqrt[1 + E^x]*(-1 + E^x + x)
Simplify -> (2*Sqrt[3]*(1 + E^x)^(3/2) + (Sqrt[3]*E^x*(-1 + E^x + x))/Sqrt[1 + E^x] - (6 + 9*E^(2*x) + E^x*(9 + 3*x))/Sqrt[3 + 3*E^x])/2
```

### SLOW:Log+R3+cflat — `74e2a1d613d73ec1` (FriCAS, 261)

```
f = (3^(2/3)*Log[-2 + x])/(1 + x)^(1/3)
F = ((((((((-(9))))*((((-(3))))^(((1)/(3)))))*((3)^(((1)/(3)))))*(Log[(((3)*((((((x)+(1)))^(((1)/(3)))))^(2)))+((((((((-(3))))^(((1)/(3)))))^(2))*((((3)^(((1)/(3)))))^(2)))*((((x)+(1)))^(((1)/(3))))))+(((((-(3))))*((((-(3))))^(((1)/(3)))))*((3)^(((1)/(3)))))]))+((((((18)*((((-(3))))^(((1)/(3)))))*((3)^(((1)/(3)))))*(Log[((3)*((((x)+(1)))^(((1)/(3)))))+(((((-(1))))*((((((-(3))))^(((1)/(3)))))^(2)))*((((3)^(((1)/(3)))))^(2)))]))+(((((((18)*((((-(3))))^(((1)/(3)))))*((3)^(((1)/(2)))))*((3)^(((1)/(3)))))*(ArcTan[((((6)*((((x)+(1)))^(((1)/(3)))))+(((((((-(3))))^(((1)/(3)))))^(2))*((((3)^(((1)/(3)))))^(
```

### TIMEOUT:Exp+R3+cflat — `369886a826de985e` (Wolfram, 257)

```
f = 2/(3 + E^(4*x))^(1/3)
F = (6*ArcTan[1/Sqrt[3] + (2*(3 + E^(4*x))^(1/3))/3^(5/6)] + Sqrt[3]*(2*Log[-3 + 3^(2/3)*(3 + E^(4*x))^(1/3)] - Log[3 + 3^(2/3)*(3 + E^(4*x))^(1/3) + 3^(1/3)*(3 + E^(4*x))^(2/3)]))/(4*3^(5/6))
```

### TIMEOUT:R2+cnest — `622631769b500de8` (Mathilda, 256)

```
f = (3 - x^3)^(3/2)/x^3
F = (-3*Sqrt[3 - x^3])/(2*x^2) - (2*x*Sqrt[3 - x^3])/5 + (((-81*I)/10)*EllipticF[ArcSin[Sqrt[(-3^(1/3) + (-1)^(2/3)*3^(1/3))/(-3^(1/3) + x)]], (1 + I*Sqrt[3])/2])/Sqrt[-3^(1/3) + (-1)^(2/3)*3^(1/3)]
```

### TIMEOUT:SF — `7a9bbc4deb7e1af4` (sympy, 263)

```
f = ((1 + x)*(2 + 2*x^3)^(4/3))/x^5
F = ((((((((((-(2)))*((2)^(((1)/(3)))))*(x))*(Gamma[((-(1)))/(3)]))*(HypergeometricPFQ[{((-(1)))/(3), ((-(1)))/(3)}, {(2)/(3)}, (Exp[(I)*(Pi)])/((x)^(3))]))/(((3)*(Gamma[(2)/(3)]))))+(((((2)*((2)^(((1)/(3)))))*(((((x)^(3))+(1)))^(((1)/(3)))))*(Gamma[((-(4)))/(3)]))/((((3)*(x))*(Gamma[((-(1)))/(3)])))))+(((((2)*((2)^(((1)/(3)))))*(Gamma[((-(1)))/(3)]))*(HypergeometricPFQ[{((-(1)))/(3), ((-(1)))/(3)}, {(2)/(3)}, ((x)^(3))*(Exp[(I)*(Pi)])]))/((((3)*(x))*(Gamma[(2)/(3)])))))-(((((2)*((2)^(((1)/(3)))))*(Gamma[(2)/(3)]))*(HypergeometricPFQ[{((-(1)))/(3), (2)/(3)}, {(5)/(3)}, (Exp[(I)*(Pi)])/((x)^(3))]))
```

### RESIDUE:Log+R3+cflat — `95c63f897f111822` (Wolfram, 256)

```
f = (-2 + 6*x + 3*x*(3 + 3*Log[x]))/(x*(3 + 3*Log[x])^(1/3))
F = 3^(2/3)*(-1 + 3*x)*(1 + Log[x])^(2/3)
Simplify -> (-2 + 6*x)/(3^(1/3)*x*(1 + Log[x])^(1/3)) + 3*3^(2/3)*(1 + Log[x])^(2/3) + (2 - 15*x - 9*x*Log[x])/(x*(3 + 3*Log[x])^(1/3))
```

### TIMEOUT:R3+cflat — `b986105fe8e4cf8d` (Mathilda, 265)

```
f = 1/((3*I + x)*(-3 + x^2)^(1/3))
F = -(ArcTan[1/Sqrt[3] + ((2*I)*2^(1/3)*3^(1/6)*(-3 + x^2)^(1/3))/(-3*I + x)]/(2^(2/3)*3^(5/6))) - Log[1 - (I*2^(1/3)*3^(2/3)*(-3 + x^2)^(1/3))/(-3*I + x)]/(3*2^(2/3)*3^(1/3)) + Log[1 + (I*2^(1/3)*3^(2/3)*(-3 + x^2)^(1/3))/(-3*I + x) - (3*2^(2/3)*3^(1/3)*(-3 + x^2)^(2/3))/(-3*I + x)^2]/(6*2^(2/3)*3^(1/3))
```

### RESIDUE:Exp+R2+cnest — `1217e43912e0eb46` (Wolfram, 257)

```
f = E^x/(Sqrt[1 + E^x]*(3 + E^(2*x)))
F = (Sqrt[3 + (3*I)*Sqrt[3]]*ArcTan[(Sqrt[-1 - I*Sqrt[3]]*Sqrt[1 + E^x])/2] + Sqrt[3 - (3*I)*Sqrt[3]]*ArcTan[(Sqrt[-1 + I*Sqrt[3]]*Sqrt[1 + E^x])/2])/6
Simplify -> (E^x*(-24/(3 + E^(2*x)) + (Sqrt[3 + (3*I)*Sqrt[3]]*(-3*I + Sqrt[3]))/(Sqrt[6]*(1 + ((-1 - I*Sqrt[3])*(1 + E^x))/4)) + (Sqrt[3 - (3*I)*Sqrt[3]]*(3*I + Sqrt[3]))/(Sqrt[6]*(1 + ((-1 + I*Sqrt[3])*(1 + E^x))/4))))/(24*Sqrt[1 + E^x])
```

Regenerate: `python3 tools/simplify_testbed/run.py && python3 tools/simplify_testbed/triage.py`.

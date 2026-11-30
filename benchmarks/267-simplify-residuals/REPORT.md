# 267 — Simplify on the integration benchmarks' residuals

`Simplify[D[F, x] - f]` for every answer F (any system) in benchmarks 256–266 with a PossibleZeroQ verdict. Run 2026-11-30, Mathilda 0.6925, 37690 cases, tiers [10] s, load 13.0, wall 9132 s.

## Outcomes

| outcome | cases |
|---|---:|
| ZERO | 32928 |
| TIMEOUT | 2390 |
| RESIDUE | 1974 |
| OK-NONZERO | 376 |
| MEMKILL | 18 |
| CRASH | 4 |

ZERO by CPU band: <0.1 s: 30905, <1 s: 1556, <10 s: 467

CPU over all zero cases: p50 0.0028 s, p95 9.946 s, p99 10.090 s; total 28362 s.

## Classes

Ranked by count. *oracle*: of the class's smallest cases, which cheaper mechanism reaches 0 (`none`: no oracle does).

| class | cases | CPU s | oracle (sample) | time sink (TIMEOUT/SLOW) | smallest example (leaves) |
|---|---:|---:|---|---|---|
| RESIDUE:SF | 632 | 310 | none 25 |  | `1bd30f0f6f1a139e` (49) |
| TIMEOUT:Root | 545 | 5301 | none 15, ConstantFieldReduce 5, SimplifyTogether 3, LogFactorSimplify 2 | open:DispatchRadicalRational 112, BottomUpTop 78, BottomUpTop/DispatchRadicalRational 55, open:TrigRationalTop 48 | `5eaeb74616909a47` (240) |
| TIMEOUT:Trig | 406 | 4038 | none 15, TogetherTrigToExp 5, Together 3, SimplifyTogether 2 | TogetherExtension 102, BottomUpTop/PipelineTrig 76, BottomUpTop 54, TrigRationalTop 49 | `27b3f4c55ac9ee82` (111) |
| TIMEOUT:Log+R2+cnest | 267 | 2656 | CRASH 21, none 4 | TogetherExtension 136, open:TogetherExtension 64, BottomUpTop/PipelineLogExp 21, BottomUpTop/DispatchSplit 9 | `766fbc1f30b99853` (342) |
| TIMEOUT:Log+R4++cflat | 206 | 2060 | SimplifyTogether 12, none 6, CRASH 6, TogetherTrigToExp 1 | open:DispatchRadicalRational 88, TogetherExtension 28, open:TogetherExtension 23, open:TrigRationalTop 10 | `8da2703e34cfb943` (247) |
| RESIDUE:Exp+R3+cflat | 205 | 283 | none 25 |  | `d00623c9896161e3` (172) |
| RESIDUE:Trig | 118 | 240 | none 16, TogetherTrigToExp 5, SimplifyTogether 4 |  | `b509256349f77553` (65) |
| RESIDUE:Root | 107 | 315 | none 18, SimplifyTogether 4, ConstantFieldReduce 3 |  | `30b36318370c2d39` (176) |
| TIMEOUT:Exp+R2+cnest | 105 | 1042 | none 25 | BottomUpTop/PipelineGeneral 29, open:PipelineGeneral 20, open:Core 13, ConstantFieldPre 12 | `80219118336ec39c` (452) |
| RESIDUE:RootSum | 97 | 44 | none 23, SimplifyTogether 2 |  | `fd274a375ca50d84` (150) |
| SLOW:Log+R4++cflat | 93 | 310 | CRASH 13, SimplifyTogether 10, LogFactorSimplify 2 | BottomUpTop/DispatchRadicalRational 21, BottomUpTop/DispatchAlgebraicField 19, TogetherExtension/DispatchRadicalRational 18, TogetherExtension 15 | `6709c8c4629c36c4` (230) |
| TIMEOUT:Log+Exp+R2+cnest | 92 | 914 | none 25 | open:TogetherExtension 54, TogetherExtension 11, BottomUpTop/PipelineLogExp 9, BottomUpTop 7 | `ddf606fa1eca1ce3` (561) |
| TIMEOUT:Log+rat+cnest | 90 | 907 | ConstantFieldReduce 16, none 3, Together 3, SimplifyTogether 3 | open:Core 24, open:ConstantFieldPre 17, open:DispatchRadicalRational 16, open:TrigRationalTop 12 | `d24f040ccc0be43e` (490) |
| SLOW:Root | 81 | 207 | LogFactorSimplify 7, SimplifyTogether 6, ConstantFieldReduce 6, none 6 | TrigRationalTop 48, BottomUpTop/DispatchSplit 8, BottomUpTop/DispatchRadicalRational 8, AlgebraicFieldTop 6 | `6e326a766be93a4f` (219) |
| RESIDUE:Log+rat+cflat | 78 | 3 | none 21, LogFactorSimplify 4 |  | `23facf53af237663` (330) |
| RESIDUE:Exp+R4++cflat | 77 | 205 | none 22, SimplifyTogether 3 |  | `dbc683bf8cad0620` (117) |
| TIMEOUT:Exp+R4++cflat | 74 | 724 | none 25 | TrigExpVanish/PipelineGeneral 21, open:TrigRationalTop 17, BottomUpTop/PipelineGeneral 16, open:PipelineGeneral 10 | `6229240c55880714` (244) |
| TIMEOUT:Log+R2+cflat | 63 | 625 | none 22, LogFactorSimplify 2, SimplifyTogether 1 | TogetherExtension 39, BottomUpTop 6, open:TogetherExtension 6, open:PostPasses 3 | `898b9e9ac1f1c4ae` (368) |
| RESIDUE:Exp+R2 | 59 | 90 | none 16, PowerExpandSimplify 6, SimplifyTogether 3 |  | `d2d43837126fcee3` (73) |
| TIMEOUT:R4++cflat | 57 | 574 | CRASH 12, Together 9, none 4 | open:DispatchRadicalRational 41, open:Core 6, open:PipelineRational 3, open:TrigRationalTop 2 | `b80bb1e02e58d9d2` (299) |
| RESIDUE:Log+R2 | 56 | 4 | none 14, SimplifyTogether 5, LogFactorSimplify 5, PowerExpandSimplify 1 |  | `de42a250d9fd349c` (83) |
| RESIDUE:Log+R2+cflat | 52 | 19 | SimplifyTogether 22, none 2, LogFactorSimplify 1 |  | `dcba06beee324ca2` (71) |
| RESIDUE:Exp+R2+cflat | 49 | 46 | PowerExpandSimplify 15, none 7, SimplifyTogether 3 |  | `6904ca33d4de231d` (78) |
| SLOW:Log+R3+cflat | 49 | 128 | SimplifyTogether 22, TogetherTrigToExp 3 | BottomUpTop/DispatchSplit 14, BottomUpTop/DispatchAlgebraicField 12, BottomUpTop/DispatchRadicalRational 8, TogetherExtension/DispatchRadicalRational 7 | `f922cc3485b41fcc` (184) |
| TIMEOUT:Exp+R3+cflat | 48 | 449 | none 25 | open:TrigRationalTop 11, TrigRationalTop 10, BottomUpTop/PipelineGeneral 7, TrigExpVanish/PipelineGeneral 7 | `369886a826de985e` (215) |
| TIMEOUT:SF | 47 | 430 | none 12, SimplifyTogether 8, CRASH 3, LogFactorSimplify 2 | BottomUpTop 23, PostPasses 5, open:BottomUpTop 4, open:Core 4 | `be545cfb211f30ed` (260) |
| TIMEOUT:R2+cnest | 46 | 450 | none 25 | ConstantFieldPre 18, open:Core 14, open:ConstantFieldPre 6, open:AlgebraicFieldTop 3 | `622631769b500de8` (245) |
| TIMEOUT:Log+R3+cflat | 44 | 440 | none 18, SimplifyTogether 6, LogFactorSimplify 1 | open:DispatchRadicalRational 9, open:TogetherExtension 9, open:TrigRationalTop 7, TogetherExtension 5 | `c57f90684662abe9` (257) |
| RESIDUE:Exp+R2+cnest | 43 | 91 | none 25 |  | `1217e43912e0eb46` (169) |
| RESIDUE:Log+R3+cflat | 41 | 97 | SimplifyTogether 21, none 2, TogetherTrigToExp 2 |  | `95c63f897f111822` (68) |
| TIMEOUT:R3+cflat | 41 | 413 | none 16, Together 7, SimplifyTogether 2 | open:Core 11, open:PipelineRational 8, open:DispatchRadicalRational 7, open:TrigRationalTop 3 | `b986105fe8e4cf8d` (434) |
| RESIDUE:Log+R2+cnest | 40 | 74 | none 21, ConstantFieldReduce 3, PowerExpandSimplify 1 |  | `9015ecfaf1db14d5` (204) |
| RESIDUE:Log+Exp+R4++cflat | 39 | 42 | none 21, LogFactorSimplify 4 |  | `79a09808c7b6ee95` (139) |
| SLOW:Log+R2+cnest | 39 | 88 | Together 15, SimplifyTogether 7, TogetherTrigToExp 3 | TogetherExtension 35, BottomUpTop 3, BottomUpTop/DispatchSplit 1 | `ebb3d9611deed035` (451) |
| RESIDUE:Log+Exp+rat | 37 | 7 | LogFactorSimplify 25 |  | `78d9c7f32656c21f` (32) |
| TIMEOUT:Exp+R2+cflat | 32 | 302 | none 19, SimplifyTogether 4, CRASH 2 | BottomUpTop/PipelineGeneral 25, open:PipelineGeneral 5, open:TrigRationalTop 1, BottomUpTop/PipelineTrig 1 | `6dc654ceccc5e880` (468) |
| TIMEOUT:R3+cnest | 31 | 311 | CRASH 19, none 3, Together 2, TogetherTrigToExp 1 | open:ConstantFieldPre 23, open:Core 6, ConstantFieldPre 2 | `61d45aefc0d1c1e8` (1317) |
| TIMEOUT:Exp+rat+cnest | 30 | 302 | none 24, Together 1 | open:PipelineGeneral 12, open:DispatchRadicalRational 6, open:Core 3, BottomUpTop/DispatchSplit 2 | `c73a7f0bfaf12344` (244) |
| SLOW:Trig | 28 | 62 | TogetherTrigToExp 13, SimplifyTogether 8, Together 3, FunctionExpandSimplify 1 | BottomUpTop/PipelineTrig 23, BottomUpTop 3, AlgebraicFieldTop/PipelineTrig 1, TrigRationalTop 1 | `43515d06113667eb` (159) |
| RESIDUE:Exp+rat+cnest | 27 | 102 | none 23, ConstantFieldReduce 1, Together 1 |  | `769ebe0d93e5e676` (174) |
| RESIDUE:Log+R4++cflat | 25 | 65 | SimplifyTogether 15, none 8, TogetherTrigToExp 2 |  | `e5c3653b8bf937ae` (114) |
| RESIDUE:Log+rat+cnest | 25 | 36 | ConstantFieldReduce 17, Together 4, SimplifyTogether 3, none 1 |  | `0047780389bd7341` (170) |
| RESIDUE:Log+R3 | 24 | 12 | none 22, SimplifyTogether 2 |  | `dcec771ef84f26b7` (107) |
| RESIDUE:Exp+R3 | 23 | 22 | none 23 |  | `dafd7bc1c02baa25` (133) |
| RESIDUE:Log+Exp+R3+cflat | 21 | 25 | CRASH 14, none 7 |  | `208eb7c13ec8128d` (83) |
| TIMEOUT:Log+Exp+R2+cflat | 20 | 196 | none 19, SimplifyTogether 1 | BottomUpTop 8, open:BottomUpTop 8, BottomUpTop/PipelineTrig 1, PostPasses 1 | `c3ab90902149ecfa` (630) |
| TIMEOUT:R2+cflat+abs | 20 | 192 | none 20 | BottomUpTop/PipelineGeneral 9, TogetherExtension/PipelineGeneral 7, AlgebraicFieldTop/PipelineGeneral 3, open:PipelineGeneral 1 | `edc7d3cda78c5933` (128) |
| TIMEOUT:Log+Exp+R4++cflat | 19 | 182 | none 15, CRASH 4 | open:PostPasses 7, open:TrigRationalTop 3, PostPasses 2, TogetherExtension 2 | `e9ec143b5451c95f` (144) |
| RESIDUE:Log+Exp+R2 | 17 | 12 | none 13, TogetherTrigToExp 4 |  | `4d98eeb1a9352285` (101) |
| SLOW:Log+R2+cflat | 16 | 54 | SimplifyTogether 13, LogFactorSimplify 3 | BottomUpTop/DispatchSplit 5, TogetherExtension 4, BottomUpTop 3, BottomUpTop/DispatchRadicalRational 2 | `3d256f9e3e1d5bc6` (534) |
| SLOW:SF | 15 | 29 | SimplifyTogether 14, TogetherTrigToExp 1 | BottomUpTop/DispatchSplit 6, BottomUpTop/DispatchRadicalRational 3, BottomUpTop 3, TogetherExtension/DispatchSplit 1 | `388c4672fc14dc68` (145) |
| RESIDUE:Log+Exp+R2+cflat | 14 | 22 | CRASH 14 |  | `6457395b93bd67f7` (173) |
| RESIDUE:Log+rat | 14 | 1 | none 9, LogFactorSimplify 5 |  | `313bb1e6e159cfec` (180) |
| SLOW:Log+rat | 14 | 46 | Together 14 | BottomUpTop/PipelineLogExp 14 | `72d4b794a7017805` (218) |
| SLOW:Log+rat+cflat | 14 | 28 | Together 13, SimplifyTogether 1 | TogetherExtension 7, TrigRationalTop 7 | `027c5fb6a8723127` (738) |
| RESIDUE:R2+cnest | 13 | 6 | none 7, PowerExpandSimplify 6 |  | `0d192804bdac9916` (107) |
| SLOW:Exp+R4++cflat | 13 | 21 | SimplifyTogether 9, LogFactorSimplify 3, none 1 | TrigExpVanish/PipelineGeneral 7, TrigRationalTop 3, BottomUpTop/PipelineGeneral 2, PostPasses/PipelineGeneral 1 | `9458a023432b7f67` (258) |
| SLOW:R4++cflat | 13 | 30 | Together 10, none 2, SimplifyTogether 1 | RationalTop/DispatchAlgebraicField 7, RationalTop/DispatchRadicalRational 2, BottomUpTop/DispatchSplit 1, AlgebraicFieldTop 1 | `eb9c195f6af0ffed` (285) |
| TIMEOUT:Log+Exp+rat+cnest | 13 | 131 | ConstantFieldReduce 11, Together 1, none 1 | open:DispatchRadicalRational 4, open:TrigRationalTop 3, open:Core 2, open:TogetherExtension 1 | `9e8f19d8483abecf` (723) |
| TIMEOUT:RootSum | 13 | 30 | CRASH 12, none 1 | ? 10, open:DispatchRadicalRational 1, open:PipelineLogExp 1, open:PipelinePolynomial 1 | `1f769d28c4dace3e` (569) |
| TIMEOUT:Exp+R3 | 12 | 120 | none 12 | PostPasses 10, open:Core 1, open:PostPasses 1 | `7051d1eec855a92e` (106) |
| RESIDUE:R2 | 11 | 2 | none 9, PowerExpandSimplify 2 |  | `a7f4dac77d13c1a8` (28) |
| TIMEOUT:Log+Exp+R3+cflat | 11 | 104 | none 11 | open:PostPasses 5, TrigRationalTop 2, TogetherExtension 1, open:TrigRationalTop 1 | `67a3b91260ea9fb0` (493) |
| SLOW:Log+Exp+rat | 9 | 16 | Together 5, SimplifyTogether 3, FunctionExpandSimplify 1 | BottomUpTop/PipelineGeneral 6, BottomUpTop/PipelineTrig 2, BottomUpTop 1 | `14f1cd2553474276` (399) |
| SLOW:R3+cflat | 9 | 55 | CRASH 5, Together 3, LogFactorSimplify 1 | RationalTop/PipelineRational 3, AlgebraicFieldTop/DispatchRadicalRational 2, BottomUpTop/DispatchAlgebraicField 1, AlgebraicFieldTop/DispatchSplit 1 | `c81efd6cf0441110` (690) |
| SLOW:rat+cnest | 9 | 32 | SimplifyTogether 6, LogFactorSimplify 2, ConstantFieldReduce 1 | ConstantFieldPre 9 | `4be00c15e90abab3` (5627) |
| TIMEOUT:Log+Exp+R4++cnest | 9 | 91 | CRASH 7, none 2 | open:ConstantFieldPre 5, open:AlgebraicFieldTop 4 | `60c12d0004158fc3` (1975) |
| RESIDUE:Log+Exp+R2+cnest | 8 | 50 | none 8 |  | `aeb61b301db3eacf` (231) |
| SLOW:Exp+R4+ | 8 | 21 | LogFactorSimplify 6, SimplifyTogether 2 | AlgebraicFieldTop 6, TrigExpVanish 2 | `e0aa8ec5943149ce` (5551) |
| TIMEOUT:Exp+R4++cnest | 8 | 80 | none 5, CRASH 3 | open:ConstantFieldPre 4, ConstantFieldPre 1, open:Core 1, BottomUpTop/PipelineGeneral 1 | `b15658d4ca86a6c8` (1105) |
| TIMEOUT:rat+cnest | 8 | 81 | none 7, SimplifyTogether 1 | open:Core 3, open:Dispatch 3, open:ConstantFieldPre 1, open:PipelineGeneral 1 | `9dbdd6f3e02c2f31` (279) |
| RESIDUE:R4++cflat | 7 | 22 | none 6, PowerExpandSimplify 1 |  | `0b81f16928232db6` (383) |
| SLOW:Exp+R3+cflat | 7 | 10 | LogFactorSimplify 4, SimplifyTogether 2, TogetherExtension 1 | AlgebraicFieldTop 4, BottomUpTop/PipelineGeneral 2, TrigExpVanish/PipelineGeneral 1 | `b0c2a8b83522e87b` (211) |
| SLOW:Log+rat+cnest | 7 | 62 | ConstantFieldReduce 5, none 2 | TogetherExtension/DispatchRadicalRational 5, ConstantFieldPre 2 | `268ed2421648356b` (5589) |
| SLOW:R2+cflat | 7 | 21 | SimplifyTogether 3, LogFactorSimplify 2, ConstantFieldReduce 1, none 1 | BottomUpTop/DispatchSplit 3, BottomUpTop/DispatchAlgebraicField 1, BottomUpTop/DispatchRadicalRational 1, AlgebraicFieldTop 1 | `657871aab08dccea` (105) |
| TIMEOUT:Log+rat | 7 | 61 | Together 7 | open:PipelineLogExp 3, ? 1, BottomUpTop/PipelineLogExp 1, open:PipelinePolynomial 1 | `71408d413120a60c` (493) |
| TIMEOUT:R4++cnest | 7 | 67 | none 6, PowerExpandSimplify 1 | ConstantFieldPre 5, BottomUpTop 1, open:Core 1 | `3eb5badc2d498a82` (648) |
| SLOW:RootSum | 6 | 10 | CRASH 6 | BottomUpTop/PipelineGeneral 5, BottomUpTop 1 | `a0e1e9660c128cf8` (342) |
| SLOW:rat+cflat | 6 | 15 | Together 4, SimplifyTogether 2 | BottomUpTop/DispatchRadicalRational 2, RationalTop/DispatchRadicalRational 2, RationalTop/PipelineRational 1, RationalTop 1 | `c20bd9ab49004d79` (81) |
| TIMEOUT:Exp+rat | 6 | 60 | none 3, SimplifyTogether 3 | BottomUpTop 2, open:PipelineGeneral 2, open:Dispatch 1, BottomUpTop/PipelineGeneral 1 | `6ec6d9866253671c` (298) |
| SLOW:Exp+R2+cflat | 5 | 10 | LogFactorSimplify 3, SimplifyTogether 2 | TrigRationalTop 2, PostPasses 1, TrigExpVanish 1, BottomUpTop/PipelineGeneral 1 | `e4bf8916008bd0c6` (158) |
| TIMEOUT:Log+R4++cnest | 5 | 50 | none 3, CRASH 2 | open:ConstantFieldPre 3, TogetherExtension/PipelineLogExp 1, BottomUpTop/DispatchRadicalRational 1 | `0b391f2d5ec19d1b` (774) |
| TIMEOUT:rat+cflat | 5 | 50 | Together 5 | open:PipelineRational 5 | `5f3060f8a0ae2e54` (199) |
| RESIDUE:Exp+rat | 4 | 4 | none 3, SimplifyTogether 1 |  | `80d69fec0b93ca50` (69) |
| RESIDUE:R2+cflat | 4 | 1 | none 4 |  | `eaf61dc96165fe2a` (115) |
| SLOW:Log+Exp+R2+cflat | 4 | 9 | SimplifyTogether 3, none 1 | BottomUpTop 2, TogetherExtension 1, TrigRationalTop 1 | `13989435167ad080` (531) |
| SLOW:Exp+rat | 3 | 8 | SimplifyTogether 2, LogFactorSimplify 1 | BottomUpTop/PipelineGeneral 3 | `b8d8af12beed5d35` (359) |
| SLOW:Log+Exp+R4++cflat | 3 | 7 | LogFactorSimplify 3 | TrigRationalTop 3 | `3191ab6a963f886f` (905) |
| TIMEOUT:Log+R2+cflat+abs | 3 | 24 | CRASH 3 | BottomUpTop/PipelineGeneral 2, AlgebraicFieldTop/PipelineGeneral 1 | `24d9091e0a314281` (198) |
| RESIDUE:Log+Exp+rat+cflat | 2 | 0 | none 2 |  | `f6a1c477e43be3b0` (452) |
| RESIDUE:Log+R4++cnest | 2 | 3 | CRASH 2 |  | `245b1bb8437ff637` (323) |
| SLOW:R2+cnest | 2 | 7 | ConstantFieldReduce 1, none 1 | ConstantFieldPre 2 | `011d9ef995220700` (167) |
| SLOW:R4++cnest | 2 | 4 | ConstantFieldReduce 1, Together 1 | ConstantFieldPre 1, RationalTop/PipelineRational 1 | `7eaf2a0f43f4fbbf` (534) |
| TIMEOUT:Exp+R2 | 2 | 20 | none 2 | BottomUpTop/PipelineGeneral 2 | `0a638172abc427c6` (184) |
| TIMEOUT:Exp+R2+cnest+abs | 2 | 17 | none 2 | BottomUpTop/PipelineGeneral 2 | `8bafacf11b8d2ea5` (1771) |
| TIMEOUT:Exp+R3+cnest | 2 | 20 | none 2 | ConstantFieldPre 1, open:Core 1 | `f502f36fe642b0d3` (909) |
| TIMEOUT:Exp+R4+ | 2 | 20 | none 2 | TrigExpVanish/PipelineGeneral 1, TrigRationalTop 1 | `b1b67192409a9c8d` (38075) |
| TIMEOUT:Log+Exp+R3 | 2 | 20 | none 2 | open:DispatchRadicalRational 1, open:PostPasses 1 | `5d9481f82eb32e64` (1088) |
| TIMEOUT:Log+Exp+R3+cnest | 2 | 20 | none 2 | open:TogetherExtension 1, TogetherExtension 1 | `486478d8d4a5e20d` (1092) |
| TIMEOUT:R2+cflat | 2 | 20 | TogetherExtension 1, none 1 | BottomUpTop/DispatchSplit 1, open:Core 1 | `f97ddef228594934` (1474) |
| CRASH:Exp+R2+cnest | 1 | 0 |  |  | `63b378df4a95e885` (3229) |
| CRASH:Root | 1 | 0 |  |  | `f1980c576f4d4232` (3361) |
| CRASH:RootSum | 1 | 0 |  |  | `8dc177466707c334` (6764) |
| CRASH:Trig | 1 | 0 |  |  | `6285dd3a89e89e2a` (2870) |
| RESIDUE:Exp+rat+cflat | 1 | 1 | ConstantFieldReduce 1 |  | `3530359a231380fb` (184) |
| RESIDUE:Log+Exp+R4+ | 1 | 0 | CRASH 1 |  | `3be574980ddffaf0` (397) |
| RESIDUE:Log+Exp+rat+cnest | 1 | 0 | none 1 |  | `f4557211dd83ea27` (273) |
| SLOW:Exp+R2+cnest | 1 | 1 | LogFactorSimplify 1 | BottomUpTop/PipelineGeneral 1 | `95cfd0c7729bfaf5` (508) |
| SLOW:Exp+rat+cnest | 1 | 1 | Together 1 | BottomUpTop/DispatchSplit 1 | `3e587d9f2615f968` (322) |
| SLOW:Log+R2 | 1 | 1 | SimplifyTogether 1 | BottomUpTop/DispatchSplit 1 | `41b5f69adc2eb805` (392) |
| SLOW:Log+R4+ | 1 | 2 | Together 1 | BottomUpTop/DispatchSplit 1 | `6bd420dc19a1909b` (1176) |
| SLOW:Log+R4++cnest | 1 | 3 | SimplifyTogether 1 | TogetherExtension/DispatchRadicalRational 1 | `db4bf7801c9322c4` (541) |
| TIMEOUT:Exp+rat+cflat | 1 | 10 | SimplifyTogether 1 | open:PipelineGeneral 1 | `7db364eaaa2c810f` (209) |
| TIMEOUT:Log+R2+cnest+abs | 1 | 10 | none 1 | TogetherExtension 1 | `3b703cb7f599ccc8` (2304) |
| TIMEOUT:Log+R3 | 1 | 10 | none 1 | PostPasses 1 | `46c46f2b8a6b3082` (253) |
| TIMEOUT:Log+R3+cnest | 1 | 10 | none 1 | TogetherExtension 1 | `821bdb589d4fc949` (1912) |

## Smallest example per class (top 30)

### RESIDUE:SF — `1bd30f0f6f1a139e` (Wolfram, 256)

```
f = 1/(1 + x^6)^(1/4)
F = x*Hypergeometric2F1[1/6, 1/4, 7/6, -x^6]
Simplify -> -(1/(1 + x^6)^(1/4)) + Hypergeometric2F1[1/6, 1/4, 7/6, -x^6] - (3*x^6*Hypergeometric2F1[7/6, 5/4, 13/6, -x^6])/14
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

### RESIDUE:Trig — `b509256349f77553` (Mathilda, 259)

```
f = E^(1 + (2*I)*x)*Tan[x]
F = -1/2*E^(-1 + 2*(1 + I*x)) + E*Log[E^2 + E^(2*(1 + I*x))]
Simplify -> Sec[x]*((-I)*E^(1 + (2*I)*x)*(Cos[x] - I*Sin[x]) + I*(E*Cos[x] + I*E*Sin[x]))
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

### RESIDUE:RootSum — `fd274a375ca50d84` (Mathilda, 261)

```
f = 1/(x*Log[x]*(3 + Log[x]^4)^(1/6))
F = RootSum[-1/3 + #1^6 &, Log[(3 + Log[x]^4 - 3*(3 + Log[x]^4)^(5/6)*#1^5)/(3 + Log[x]^4)]*#1 &]/4
Simplify -> (-4/(x*Log[x]*(3 + Log[x]^4)^(1/6)) + RootSum[-1/3 + #1^6 &, ((3 + Log[x]^4)*#1*(((4*Log[x]^3)/x - (10*Log[x]^3*#1^5)/(x*(3 + Log[x]^4)^(1/6)))/(3 + Log[x]^4) - (4*Log[x]^3*(3 + Log[x]^4 - 3*(3 + Log[x]^4)^(5/6)*#1^5))/(x*(3 + Log[x]^4)^2)))/(3 + Log[x]^4 - 3*(3 + Log[x]^4)^(5/6)*#1^5) &])/4
```

### SLOW:Log+R4++cflat — `6709c8c4629c36c4` (Mathilda, 257)

```
f = Log[-1 + 3*x]/(-1 + x)^(1/4)
F = (4*(2/3)^(3/4)*Sqrt[2]*ArcTan[-1 + (Sqrt[2]*(-1 + x)^(1/4))/(2/3)^(1/4)])/3 + (4*(2/3)^(3/4)*Sqrt[2]*ArcTan[1 + (Sqrt[2]*(-1 + x)^(1/4))/(2/3)^(1/4)])/3 - (4*(2/3)^(3/4)*Sqrt[2]*Log[Sqrt[2/3] + (2/3)^(1/4)*Sqrt[2]*(-1 + x)^(1/4) + Sqrt[-1 + x]])/3 + (-16*(-1 + x)^(3/4) + 6*(2/3)^(3/4)*Sqrt[2]*Log[-1 + 3*x] + 12*(-1 + x)^(3/4)*Log[-1 + 3*x])/9
```

### TIMEOUT:Log+Exp+R2+cnest — `ddf606fa1eca1ce3` (FriCAS, 261)

```
f = E^x/((1 + E^x)*(-1 - Log[1 + E^x] + 2*Log[1 + E^x]^2 - 2*Log[1 + E^x]^3 + Log[1 + E^x]^4))
F = (((((4)*(((((((((-(4))))*((5)^(((1)/(2)))))+(40)))/(((95)*((5)^(((1)/(2))))))))^(((1)/(2)))))*(ArcTan[((((((10)*((5)^(((1)/(2)))))+(5)))*(((((((((-(4))))*((5)^(((1)/(2)))))+(40)))/(((95)*((5)^(((1)/(2))))))))^(((1)/(2))))))/(((((((((((80)*((5)^(((1)/(2)))))*((Log[(Exp[x])+(1)])^(2)))+(((((-(80))))*((5)^(((1)/(2)))))*(Log[(Exp[x])+(1)])))+((((40)*((5)^(((1)/(2)))))+(200)))))/(((5)^(((1)/(2)))))))^(((1)/(2))))+(((((4)*((5)^(((1)/(2)))))*(Log[(Exp[x])+(1)]))+((((-(2))))*((5)^(((1)/(2)))))))))]))+(((((((-(1))))*(((((((4)*((5)^(((1)/(2)))))+(40)))/(((95)*((5)^(((1)/(2))))))))^(((1)/(2)))))*(Log[(((
```

### TIMEOUT:Log+rat+cnest — `d24f040ccc0be43e` (Mathilda, 261)

```
f = (-1 + 2*Log[x])/(x*(2 - Log[x] - Log[x]^2 - Log[x]^3 + 2*Log[x]^4))
F = Sqrt[17/205 + 2/(5*Sqrt[41])]*ArcTan[Sqrt[11/32 - Sqrt[41]/32]/((-1 - Sqrt[41])/8 + Log[x])] + Sqrt[17/205 - 2/(5*Sqrt[41])]*ArcTan[Sqrt[(11 + Sqrt[41])/32]/((-1 + Sqrt[41])/8 + Log[x])] + Sqrt[88/205 - 8/(5*Sqrt[41])]*ArcTan[-Sqrt[17/5 - (2*Sqrt[41])/5] - Sqrt[22/5 - (2*Sqrt[41])/5]*Log[x]] + Sqrt[88/205 + 8/(5*Sqrt[41])]*ArcTan[-Sqrt[17/5 + (2*Sqrt[41])/5] + Sqrt[22/5 + (2*Sqrt[41])/5]*Log[x]] + Log[1 + ((-1 - Sqrt[41])*Log[x])/4 + Log[x]^2]/(2*Sqrt[41]) - Log[1 + ((-1 + Sqrt[41])*Log[x])/4 + Log[x]^2]/(2*Sqrt[41])
```

### SLOW:Root — `6e326a766be93a4f` (Mathilda, 257)

```
f = (-1 + x)^(2/3)*Log[-1 + 3*x]
F = (-2*(2/3)^(2/3)*Sqrt[3]*ArcTan[-(1/Sqrt[3]) + (2*(-1 + x)^(1/3))/((2/3)^(1/3)*Sqrt[3])])/5 - (3*(2/3)^(2/3)*Log[(2/3)^(2/3) - (2/3)^(1/3)*(-1 + x)^(1/3) + (-1 + x)^(2/3)])/5 + (15*(-1 + x)^(2/3) - 9*(-1 + x)^(5/3) + 15*(-1 + x)^(5/3)*Log[-1 + 3*x] + 10*Log[-1 + 3*x]*Root[2 + 3*#1^3 &, 1]^2)/25
```

### RESIDUE:Log+rat+cflat — `23facf53af237663` (Mathilda, 262)

```
f = -((x*(2 + x)*Log[x])/(1 + x + x^2)^2) - (2*Log[2 + x^2])/(2 + x)^3
F = -2/(6 + 3*x) - (2*Sqrt[2]*ArcTan[x/Sqrt[2]])/9 - (2*(-1)^(1/3)*(2*(-1)^(2/3)*ArcTanh[1 - 2*(-1)^(2/3)*x] - Log[x]/((-1)^(1/3) + x)))/3 + ((-1)^(2/3)*(2*(-1)^(2/3)*ArcTanh[1 - 2*(-1)^(2/3)*x] - Log[x]/((-1)^(1/3) + x)))/3 - ((-1)^(1/3)*(-2*(-1)^(1/3)*ArcTanh[1 + 2*(-1)^(1/3)*x] - Log[x]/(-(-1)^(2/3) + x)))/3 + (2*(-1)^(2/3)*(-2*(-1)^(1/3)*ArcTanh[1 + 2*(-1)^(1/3)*x] - Log[x]/(-(-1)^(2/3) + x)))/3 + Log[2 + x]/9 + Log[2 + x^2]/(2 + x)^2 - Log[8 + 4*x^2]/18
Simplify -> (54/(6 + 3*x)^2 + 9/(18 + 9*x) - 4/(2 + x^2) - x/(2 + x^2) + (18*x)/((2 + x)^2*(2 + x^2)) - (3*(-1)^(1/3)*Log[x])/(-(-1)^(2/3) + x)^2 + (6*(-1)^(2/3)*Log[x])/(-(-1)^(2/3) + x)^2 + (9*x*(2 + x)*Log[x])/(1 + x + x^2)^2 - (6*(-1)^(1/3)*Log[x])/((-1)^(2/3) + 2*(-1)^(1/3)*x + x^2) + (3*(-1)^(2/3)*Log[x])/((-1)^(2/3) + 2*(-1)^(1/3)*x + x^2))/9
```

### RESIDUE:Exp+R4++cflat — `dbc683bf8cad0620` (Wolfram, 257)

```
f = 1/(2 + E^(3*x))^(1/4)
F = (2^(3/4)*(ArcTan[(2 + E^(3*x))^(1/4)/2^(1/4)] - ArcTanh[(2 + E^(3*x))^(1/4)/2^(1/4)]))/3
Simplify -> -((-4 - 2*E^(3*x) + 2*(2 + E^(3*x)))/((2 + E^(3*x))^(1/4)*(-2 + Sqrt[2]*Sqrt[2 + E^(3*x)])*(2 + Sqrt[2]*Sqrt[2 + E^(3*x)])))
```

### TIMEOUT:Exp+R4++cflat — `6229240c55880714` (FriCAS, 257)

```
f = (E^x*(1 + E^x)^(1/4))/(-2 + E^x)
F = (((4)*((3)^(((1)/(4)))))*(ArcTan[(((3)^(((1)/(4)))))/(((((((((((Exp[x])+(1)))^(((1)/(4)))))^(2))+((((3)^(((1)/(4)))))^(2))))^(((1)/(2))))+((((Exp[x])+(1)))^(((1)/(4))))))]))+(((((((-(1))))*((3)^(((1)/(4)))))*(Log[((((Exp[x])+(1)))^(((1)/(4))))+((3)^(((1)/(4))))]))+(((((3)^(((1)/(4))))*(Log[((((Exp[x])+(1)))^(((1)/(4))))+((((-(1))))*((3)^(((1)/(4)))))]))+((4)*((((Exp[x])+(1)))^(((1)/(4)))))))))
```

### TIMEOUT:Log+R2+cflat — `898b9e9ac1f1c4ae` (Wolfram, 257)

```
f = ((2 + Log[x])*(1 + Log[x] + Log[x]^2)^(3/2))/(x*(-1 + Log[x] + Log[x]^2))
F = (57*ArcSinh[(1 + 2*Log[x])/Sqrt[3]])/16 + (Sqrt[1 + Log[x] + Log[x]^2]*(65 + 26*Log[x] + 8*Log[x]^2))/24 + Sqrt[2/5]*(3 + Sqrt[5])*Log[1 - Sqrt[5] + 2*Log[x]] + Sqrt[2/5]*(-3 + Sqrt[5])*Log[1 + Sqrt[5] + 2*Log[x]] - Sqrt[2/5]*(-3 + Sqrt[5])*Log[5 - 3*Sqrt[5] + 10*Log[x] - 4*Sqrt[10]*Sqrt[1 + Log[x] + Log[x]^2]] - Sqrt[2/5]*(3 + Sqrt[5])*Log[5 + 3*Sqrt[5] + 10*Log[x] + 4*Sqrt[10]*Sqrt[1 + Log[x] + Log[x]^2]]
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

### RESIDUE:Log+R2 — `de42a250d9fd349c` (Mathilda, 263)

```
f = (x*(4 + 2*x^2 + 6*Log[x] + 5*x^2*Log[x]))/Sqrt[x*(2 + x^2)]
F = 2*x*Sqrt[2*x + x^3]*Log[x]
Simplify -> 2*Sqrt[2*x + x^3] + (x*(2 + 3*x^2)*Log[x])/Sqrt[2*x + x^3] + 2*Sqrt[2*x + x^3]*Log[x] - (x*(4 + 2*x^2 + 6*Log[x] + 5*x^2*Log[x]))/Sqrt[x*(2 + x^2)]
```

### RESIDUE:Log+R2+cflat — `dcba06beee324ca2` (Wolfram, 257)

```
f = Log[3 + x]/Sqrt[-3 + 3*x]
F = (8*ArcTan[Sqrt[-1 + x]/2] + 2*Sqrt[-1 + x]*(-2 + Log[3 + x]))/Sqrt[3]
Simplify -> ((Sqrt[3]*Sqrt[-1 + x] - Sqrt[-3 + 3*x])*Log[3 + x])/(-3 + 3*x)
```

### RESIDUE:Exp+R2+cflat — `6904ca33d4de231d` (Wolfram, 256)

```
f = (6 + 9*E^x + 9*E^(2*x) + 3*E^x*x)/(2*Sqrt[3 + 3*E^x])
F = Sqrt[3]*Sqrt[1 + E^x]*(-1 + E^x + x)
Simplify -> (2*Sqrt[3]*(1 + E^x)^(3/2) + (Sqrt[3]*E^x*(-1 + E^x + x))/Sqrt[1 + E^x] - (6 + 9*E^(2*x) + E^x*(9 + 3*x))/Sqrt[3 + 3*E^x])/2
```

### SLOW:Log+R3+cflat — `f922cc3485b41fcc` (Mathilda, 261)

```
f = (1 + Log[x])^(2/3)/(x*(-2 + Log[x]))
F = 3*3^(1/6)*ArcTan[1/Sqrt[3] + (2*(1 + Log[x])^(1/3))/3^(5/6)] + (3*(1 + Log[x])^(2/3))/2 + 3^(2/3)*Log[-3^(1/3) + (1 + Log[x])^(1/3)] - (3^(2/3)*Log[3^(2/3) + 3^(1/3)*(1 + Log[x])^(1/3) + (1 + Log[x])^(2/3)])/2
```

### TIMEOUT:Exp+R3+cflat — `369886a826de985e` (Wolfram, 257)

```
f = 2/(3 + E^(4*x))^(1/3)
F = (6*ArcTan[1/Sqrt[3] + (2*(3 + E^(4*x))^(1/3))/3^(5/6)] + Sqrt[3]*(2*Log[-3 + 3^(2/3)*(3 + E^(4*x))^(1/3)] - Log[3 + 3^(2/3)*(3 + E^(4*x))^(1/3) + 3^(1/3)*(3 + E^(4*x))^(2/3)]))/(4*3^(5/6))
```

### TIMEOUT:SF — `be545cfb211f30ed` (Wolfram, 256)

```
f = ((-1 + 2*x)*(-2*x + x^3)^(1/6))/x
F = (6*(x*(-2 + x^2))^(1/6)*(-7*Hypergeometric2F1[-1/6, 1/12, 13/12, x^2/2] + 2*x*Hypergeometric2F1[-1/6, 7/12, 19/12, x^2/2]))/(7*(1 - x^2/2)^(1/6))
```

### TIMEOUT:R2+cnest — `622631769b500de8` (Mathilda, 256)

```
f = (3 - x^3)^(3/2)/x^3
F = (-3*Sqrt[3 - x^3])/(2*x^2) - (2*x*Sqrt[3 - x^3])/5 + (((-81*I)/10)*EllipticF[ArcSin[Sqrt[(-3^(1/3) + (-1)^(2/3)*3^(1/3))/(-3^(1/3) + x)]], (1 + I*Sqrt[3])/2])/Sqrt[-3^(1/3) + (-1)^(2/3)*3^(1/3)]
```

### TIMEOUT:Log+R3+cflat — `c57f90684662abe9` (Wolfram, 257)

```
f = Log[1 + x^2]/(1 + x)^(1/3)
F = (3*(-6*(1 + x)^(2/3) - 2*(1 - I)^(2/3)*Sqrt[3]*ArcTan[(1 + (2*(1 + x)^(1/3))/(1 - I)^(1/3))/Sqrt[3]] - 2*(1 + I)^(2/3)*Sqrt[3]*ArcTan[(1 + (2*(1 + x)^(1/3))/(1 + I)^(1/3))/Sqrt[3]] + (1 + I)^(2/3)*Log[I - x] + (1 - I)^(2/3)*Log[I + x] + 2*(1 + x)^(2/3)*Log[1 + x^2] - 3*(1 - I)^(2/3)*Log[(1 - I)^(1/3) - (1 + x)^(1/3)] - 3*(1 + I)^(2/3)*Log[(1 + I)^(1/3) - (1 + x)^(1/3)]))/4
```

### RESIDUE:Exp+R2+cnest — `1217e43912e0eb46` (Wolfram, 257)

```
f = E^x/(Sqrt[1 + E^x]*(3 + E^(2*x)))
F = (Sqrt[3 + (3*I)*Sqrt[3]]*ArcTan[(Sqrt[-1 - I*Sqrt[3]]*Sqrt[1 + E^x])/2] + Sqrt[3 - (3*I)*Sqrt[3]]*ArcTan[(Sqrt[-1 + I*Sqrt[3]]*Sqrt[1 + E^x])/2])/6
Simplify -> (E^x*(-24/(3 + E^(2*x)) + (Sqrt[3 + (3*I)*Sqrt[3]]*(-3*I + Sqrt[3]))/(Sqrt[6]*(1 + ((-1 - I*Sqrt[3])*(1 + E^x))/4)) + (Sqrt[3 - (3*I)*Sqrt[3]]*(3*I + Sqrt[3]))/(Sqrt[6]*(1 + ((-1 + I*Sqrt[3])*(1 + E^x))/4))))/(24*Sqrt[1 + E^x])
```

### RESIDUE:Log+R3+cflat — `95c63f897f111822` (Wolfram, 256)

```
f = (-2 + 6*x + 3*x*(3 + 3*Log[x]))/(x*(3 + 3*Log[x])^(1/3))
F = 3^(2/3)*(-1 + 3*x)*(1 + Log[x])^(2/3)
Simplify -> (-2 + 6*x)/(3^(1/3)*x*(1 + Log[x])^(1/3)) + 3*3^(2/3)*(1 + Log[x])^(2/3) + (2 - 15*x - 9*x*Log[x])/(x*(3 + 3*Log[x])^(1/3))
```

Regenerate: `python3 tools/simplify_testbed/run.py && python3 tools/simplify_testbed/triage.py`.

# 267 — Simplify on the integration benchmarks' residuals

`Simplify[D[F, x] - f]` for every answer F (any system) in benchmarks 256–266 with a PossibleZeroQ verdict. Run 2026-12-01, Mathilda 0.6936, 37690 cases, tiers [10] s, load 3.4, wall 4520 s.

## Outcomes

| outcome | cases |
|---|---:|
| ZERO | 33420 |
| TIMEOUT | 2112 |
| RESIDUE | 1733 |
| OK-NONZERO | 398 |
| MEMKILL | 25 |
| CRASH | 2 |

ZERO by CPU band: <0.1 s: 31734, <1 s: 1347, <10 s: 339

CPU over all zero cases: p50 0.0019 s, p95 9.997 s, p99 10.095 s; total 25196 s.

## Classes

Ranked by count. *oracle*: of the class's smallest cases, which cheaper mechanism reaches 0 (`none`: no oracle does).

| class | cases | CPU s | oracle (sample) | time sink (TIMEOUT/SLOW) | smallest example (leaves) |
|---|---:|---:|---|---|---|
| RESIDUE:SF | 591 | 193 | none 24, FunctionExpandSimplify 1 |  | `1bd30f0f6f1a139e` (49) |
| TIMEOUT:Root | 449 | 4428 | CRASH 16, none 5, ConstantFieldReduce 2, SimplifyTogether 2 | open:DispatchRadicalRational 78, open:Core 69, BottomUpTop 56, open:PipelineGeneral 46 | `e604405dde01ad7f` (366) |
| TIMEOUT:Trig | 388 | 3901 | none 20, TogetherTrigToExp 2, SimplifyTogether 2, Together 1 | TogetherExtension 76, BottomUpTop/PipelineTrig 69, BottomUpTop 41, TrigRationalTop 37 | `850da24c6a7cc739` (218) |
| TIMEOUT:Log+R2+cnest | 251 | 2522 | CRASH 17, none 8 | TogetherExtension 114, open:TogetherExtension 75, BottomUpTop/PipelineLogExp 19, open:ConstantFieldPre 8 | `766fbc1f30b99853` (342) |
| RESIDUE:Exp+R3+cflat | 203 | 214 | none 25 |  | `d00623c9896161e3` (172) |
| TIMEOUT:Log+R4++cflat | 150 | 1511 | none 24, SimplifyTogether 1 | open:DispatchRadicalRational 68, TogetherExtension 22, open:TogetherExtension 20, open:TrigRationalTop 8 | `8da2703e34cfb943` (247) |
| RESIDUE:Trig | 111 | 189 | none 15, TogetherTrigToExp 5, SimplifyTogether 5 |  | `7290f1951304daf0` (72) |
| RESIDUE:Root | 109 | 296 | none 24, SimplifyTogether 1 |  | `30b36318370c2d39` (176) |
| TIMEOUT:Exp+R2+cnest | 104 | 1044 | none 25 | BottomUpTop/PipelineGeneral 31, open:PipelineGeneral 26, open:Core 16, ConstantFieldPre 7 | `80219118336ec39c` (452) |
| RESIDUE:RootSum | 97 | 56 | none 22, SimplifyTogether 3 |  | `fd274a375ca50d84` (150) |
| TIMEOUT:Log+Exp+R2+cnest | 89 | 896 | none 25 | open:TogetherExtension 56, BottomUpTop/PipelineLogExp 10, TogetherExtension 8, open:PipelineGeneral 4 | `ddf606fa1eca1ce3` (561) |
| TIMEOUT:Log+rat+cnest | 86 | 848 | CRASH 15, Together 3, SimplifyTogether 3, none 2, ConstantFieldReduce 2 | open:Core 23, open:DispatchRadicalRational 18, open:ConstantFieldPre 15, open:TrigRationalTop 9 | `d24f040ccc0be43e` (490) |
| RESIDUE:Log+rat+cflat | 78 | 4 | none 17, LogFactorSimplify 4, SimplifyTogether 3, CRASH 1 |  | `23facf53af237663` (330) |
| TIMEOUT:Exp+R4++cflat | 76 | 766 | none 25 | TrigExpVanish/PipelineGeneral 21, open:TrigRationalTop 20, open:PipelineGeneral 14, BottomUpTop/PipelineGeneral 14 | `4eaf3b95f98d7e7d` (328) |
| SLOW:Root | 67 | 173 | SimplifyTogether 8, LogFactorSimplify 8, CRASH 3, ConstantFieldReduce 3, none 2, PowerExpandSimplify 1 | TrigRationalTop 48, AlgebraicFieldTop 6, BottomUpTop/DispatchRadicalRational 5, BottomUpTop/DispatchAlgebraicField 3 | `9f21d122038ee9d3` (194) |
| SLOW:Log+R4++cflat | 57 | 212 | SimplifyTogether 11, LogFactorSimplify 7, none 6, TogetherTrigToExp 1 | TogetherExtension 29, BottomUpTop/DispatchRadicalRational 9, BottomUpTop/DispatchAlgebraicField 9, TrigRationalTop 5 | `04ed8dc7e608c2f8` (265) |
| TIMEOUT:R4++cflat | 57 | 574 | CRASH 11, none 7, Together 7 | open:DispatchRadicalRational 42, open:Core 6, open:PipelineRational 3, open:AlgebraicAtomsZero 2 | `b80bb1e02e58d9d2` (299) |
| RESIDUE:Exp+R2 | 56 | 56 | none 15, CRASH 5, PowerExpandSimplify 5 |  | `d2d43837126fcee3` (73) |
| TIMEOUT:Log+R2+cflat | 55 | 553 | none 24, SimplifyTogether 1 | TogetherExtension 33, open:TogetherExtension 6, open:PostPasses 5, BottomUpTop 3 | `898b9e9ac1f1c4ae` (368) |
| RESIDUE:Exp+R2+cflat | 50 | 32 | PowerExpandSimplify 15, none 7, SimplifyTogether 3 |  | `6904ca33d4de231d` (78) |
| TIMEOUT:Exp+R3+cflat | 46 | 464 | none 25 | open:TrigRationalTop 12, TrigRationalTop 8, open:PipelineGeneral 6, BottomUpTop/PipelineGeneral 6 | `369886a826de985e` (215) |
| TIMEOUT:R2+cnest | 46 | 462 | none 19, CRASH 6 | ConstantFieldPre 18, open:Core 17, open:ConstantFieldPre 5, open:AlgebraicFieldTop 2 | `622631769b500de8` (245) |
| RESIDUE:Exp+R2+cnest | 45 | 107 | none 23, PowerExpandSimplify 2 |  | `1217e43912e0eb46` (169) |
| SLOW:Log+R2+cnest | 45 | 105 | LogFactorSimplify 10, Together 10, SimplifyTogether 4, none 1 | TogetherExtension 43, BottomUpTop/PipelineLogExp 2 | `ebb3d9611deed035` (451) |
| RESIDUE:Exp+R4++cflat | 42 | 130 | none 24, SimplifyTogether 1 |  | `7b192b0ab289d070` (156) |
| TIMEOUT:Log+R3+cflat | 39 | 394 | none 14, CRASH 7, SimplifyTogether 2, TogetherTrigToExp 1, PowerExpandSimplify 1 | open:DispatchRadicalRational 11, open:TogetherExtension 8, open:TrigRationalTop 7, open:AlgebraicAtomsZero 3 | `c57f90684662abe9` (257) |
| RESIDUE:Log+R2+cnest | 38 | 76 | none 13, SimplifyTogether 8, ConstantFieldReduce 3, PowerExpandSimplify 1 |  | `9015ecfaf1db14d5` (204) |
| TIMEOUT:R3+cflat | 38 | 383 | none 14, Together 8, SimplifyTogether 2, CRASH 1 | open:Core 10, open:PipelineRational 7, open:DispatchRadicalRational 7, open:TrigRationalTop 3 | `b986105fe8e4cf8d` (434) |
| RESIDUE:Log+Exp+rat | 37 | 5 | LogFactorSimplify 25 |  | `78d9c7f32656c21f` (32) |
| TIMEOUT:Exp+R2+cflat | 31 | 310 | CRASH 14, none 9, SimplifyTogether 2 | BottomUpTop/PipelineGeneral 21, open:PipelineGeneral 5, open:PostPasses 3, open:TrigRationalTop 1 | `6dc654ceccc5e880` (468) |
| TIMEOUT:R3+cnest | 31 | 313 | CRASH 16, none 6, Together 2, TogetherTrigToExp 1 | open:ConstantFieldPre 23, open:Core 8 | `61d45aefc0d1c1e8` (1317) |
| TIMEOUT:Exp+rat+cnest | 27 | 272 | none 23, Together 1, ConstantFieldReduce 1 | open:PipelineGeneral 9, open:DispatchRadicalRational 6, open:Core 3, BottomUpTop/PipelineGeneral 2 | `7ee24b7515348fef` (247) |
| RESIDUE:Exp+R3 | 26 | 39 | none 25 |  | `483e214de211d52b` (122) |
| RESIDUE:Log+Exp+R4++cflat | 25 | 23 | none 19, LogFactorSimplify 4, SimplifyTogether 2 |  | `79a09808c7b6ee95` (139) |
| RESIDUE:Exp+rat+cnest | 24 | 91 | none 23, ConstantFieldReduce 1 |  | `769ebe0d93e5e676` (174) |
| RESIDUE:Log+R3 | 23 | 4 | none 21, SimplifyTogether 2 |  | `8f708aed46b62319` (130) |
| RESIDUE:Log+R2 | 22 | 1 | none 19, PowerExpandSimplify 3 |  | `2d3b77ad9750ed4e` (85) |
| TIMEOUT:Log+Exp+R4++cflat | 20 | 203 | none 10, CRASH 10 | open:PostPasses 8, open:TrigRationalTop 3, PostPasses 3, BottomUpTop/PipelineTrig 2 | `153b5fc2e7805de5` (562) |
| SLOW:Trig | 19 | 71 | TogetherTrigToExp 11, Together 5, none 2, SimplifyTogether 1 | BottomUpTop/PipelineTrig 15, TrigRationalTop 2, BottomUpTop/PipelineGeneral 1, TogetherExtension/DispatchRadicalRational 1 | `6edc01d198574bf0` (186) |
| TIMEOUT:Log+Exp+R2+cflat | 19 | 192 | none 19 | open:BottomUpTop 10, BottomUpTop 6, PostPasses 1, open:TrigRationalTop 1 | `c38a1f6ef6a48f40` (987) |
| RESIDUE:Log+rat+cnest | 18 | 30 | ConstantFieldReduce 14, SimplifyTogether 3, none 1 |  | `0047780389bd7341` (170) |
| SLOW:Exp+R4++cflat | 17 | 50 | SimplifyTogether 8, CRASH 5, LogFactorSimplify 2, none 2 | PostPasses/PipelineGeneral 12, TrigExpVanish/PipelineGeneral 3, BottomUpTop/PipelineGeneral 2 | `955f8e5151115ab7` (345) |
| SLOW:Log+R2+cflat | 16 | 49 | SimplifyTogether 8, LogFactorSimplify 8 | TogetherExtension 11, BottomUpTop/DispatchSplit 2, TrigRationalTop 1, TogetherExtension/DispatchRadicalRational 1 | `3d256f9e3e1d5bc6` (534) |
| TIMEOUT:SF | 16 | 161 | none 14, SimplifyTogether 2 | BottomUpTop 3, open:Core 2, open:DispatchSpecialFunctions 2, open:BottomUpTop 2 | `0020b7fc30bc6479` (617) |
| RESIDUE:Log+rat | 14 | 1 | none 9, LogFactorSimplify 5 |  | `313bb1e6e159cfec` (180) |
| SLOW:Log+rat | 14 | 48 | Together 14 | BottomUpTop/PipelineLogExp 14 | `72d4b794a7017805` (218) |
| RESIDUE:Log+Exp+R2+cflat | 13 | 18 | none 10, SimplifyTogether 3 |  | `6457395b93bd67f7` (173) |
| RESIDUE:Log+R2+cflat | 13 | 14 | none 6, SimplifyTogether 6, PowerExpandSimplify 1 |  | `a2cef9cf8090d6d6` (118) |
| RESIDUE:R2+cnest | 13 | 4 | none 7, PowerExpandSimplify 6 |  | `0d192804bdac9916` (107) |
| RESIDUE:Log+Exp+R2 | 12 | 8 | none 12 |  | `1a1fdae58fb56646` (221) |
| RESIDUE:Log+Exp+R3+cflat | 12 | 11 | none 12 |  | `208eb7c13ec8128d` (83) |
| RESIDUE:Log+R4++cflat | 12 | 38 | none 9, SimplifyTogether 2, TogetherTrigToExp 1 |  | `e5c3653b8bf937ae` (114) |
| SLOW:Log+rat+cflat | 12 | 22 | Together 12 | TrigRationalTop 7, TogetherExtension 5 | `027c5fb6a8723127` (738) |
| TIMEOUT:RootSum | 12 | 20 | none 8, CRASH 3, PowerExpandSimplify 1 | ? 10, BottomUpTop/PipelineLogExp 1, open:PipelinePolynomial 1 | `1f769d28c4dace3e` (569) |
| RESIDUE:Log+Exp+R2+cnest | 11 | 72 | none 11 |  | `aeb61b301db3eacf` (231) |
| RESIDUE:R2 | 11 | 1 | none 9, PowerExpandSimplify 2 |  | `a7f4dac77d13c1a8` (28) |
| SLOW:Log+rat+cnest | 11 | 90 | ConstantFieldReduce 9, none 2 | TogetherExtension/DispatchRadicalRational 9, ConstantFieldPre 2 | `268ed2421648356b` (5589) |
| SLOW:R3+cflat | 11 | 71 | CRASH 8, none 1, SimplifyTogether 1, Together 1 | AlgebraicFieldTop/DispatchRadicalRational 3, RationalTop/PipelineRational 2, BottomUpTop/DispatchAlgebraicField 1, AlgebraicFieldTop/DispatchSplit 1 | `e62649bcaec212fd` (443) |
| TIMEOUT:Log+Exp+R3+cflat | 11 | 111 | none 6, CRASH 5 | open:PostPasses 5, open:TrigRationalTop 4, open:Dispatch 1, BottomUpTop/PipelineLogExp 1 | `67a3b91260ea9fb0` (493) |
| TIMEOUT:Log+Exp+rat+cnest | 11 | 81 | ConstantFieldReduce 9, Together 1, none 1 | ? 3, open:DispatchRadicalRational 2, open:Core 2, open:TrigRationalTop 1 | `9e8f19d8483abecf` (723) |
| SLOW:rat+cnest | 9 | 26 | ConstantFieldReduce 8, SimplifyTogether 1 | ConstantFieldPre 9 | `4be00c15e90abab3` (5627) |
| TIMEOUT:Exp+R3 | 9 | 91 | none 9 | PostPasses 9 | `7051d1eec855a92e` (106) |
| TIMEOUT:Log+Exp+R4++cnest | 9 | 91 | CRASH 7, none 2 | open:ConstantFieldPre 5, open:AlgebraicFieldTop 2, open:TogetherExtension 2 | `60c12d0004158fc3` (1975) |
| TIMEOUT:Exp+R4++cnest | 8 | 81 | none 4, CRASH 4 | open:ConstantFieldPre 5, open:Core 1, BottomUpTop/PipelineGeneral 1, open:PipelineTrig 1 | `b15658d4ca86a6c8` (1105) |
| TIMEOUT:rat+cnest | 8 | 81 | none 7, SimplifyTogether 1 | open:PipelineGeneral 3, open:Core 2, open:ConstantFieldPre 1, open:NestedConstantField 1 | `9dbdd6f3e02c2f31` (279) |
| RESIDUE:Log+R3+cflat | 7 | 18 | none 7 |  | `95c63f897f111822` (68) |
| RESIDUE:R4++cflat | 7 | 18 | none 3, SimplifyTogether 3, PowerExpandSimplify 1 |  | `0b81f16928232db6` (383) |
| SLOW:Exp+R4+ | 7 | 17 | LogFactorSimplify 4, SimplifyTogether 2, none 1 | AlgebraicFieldTop 4, TrigExpVanish 2, TrigRationalTop 1 | `4e4d7edb5b67ad5a` (6122) |
| SLOW:R4++cflat | 7 | 16 | Together 4, SimplifyTogether 2, LogFactorSimplify 1 | RationalTop/DispatchRadicalRational 2, RationalTop/DispatchAlgebraicField 2, BottomUpTop/DispatchSplit 1, AlgebraicFieldTop 1 | `eb9c195f6af0ffed` (285) |
| TIMEOUT:R4++cnest | 7 | 70 | none 6, PowerExpandSimplify 1 | open:Core 3, BottomUpTop 2, ConstantFieldPre 2 | `3eb5badc2d498a82` (648) |
| SLOW:Log+R3+cflat | 6 | 11 | SimplifyTogether 6 | BottomUpTop/DispatchRadicalRational 3, TogetherExtension 3 | `fa4dfcee9ad883cf` (252) |
| SLOW:rat+cflat | 6 | 14 | Together 4, SimplifyTogether 2 | BottomUpTop/DispatchRadicalRational 2, RationalTop/DispatchRadicalRational 2, RationalTop/PipelineRational 1, RationalTop 1 | `c20bd9ab49004d79` (81) |
| TIMEOUT:Exp+rat | 6 | 60 | none 3, SimplifyTogether 3 | open:PipelineGeneral 3, open:Dispatch 2, open:Core 1 | `6ec6d9866253671c` (298) |
| TIMEOUT:Log+rat | 6 | 50 | Together 6 | open:PipelineLogExp 3, open:PipelinePolynomial 2, ? 1 | `71408d413120a60c` (493) |
| TIMEOUT:Log+R4++cnest | 5 | 50 | none 3, CRASH 2 | open:ConstantFieldPre 3, open:PostPasses 1, BottomUpTop/PipelineLogExp 1 | `0b391f2d5ec19d1b` (774) |
| TIMEOUT:R2+cflat+abs | 5 | 50 | none 5 | TogetherExtension/PipelineGeneral 3, open:Dispatch 1, PostPasses/PipelineGeneral 1 | `daef1c683e22aaf4` (178) |
| TIMEOUT:rat+cflat | 5 | 50 | CRASH 5 | open:PipelineRational 5 | `5f3060f8a0ae2e54` (199) |
| RESIDUE:R2+cflat | 4 | 0 | none 4 |  | `eaf61dc96165fe2a` (115) |
| SLOW:Log+Exp+R3+cflat | 4 | 9 | LogFactorSimplify 2, SimplifyTogether 2 | BottomUpTop/DispatchSplit 2, BottomUpTop/PipelineTrig 2 | `3d57b89060c3cf0f` (699) |
| SLOW:Log+Exp+rat | 4 | 6 | SimplifyTogether 3, FunctionExpandSimplify 1 | BottomUpTop/PipelineTrig 2, BottomUpTop/PipelineGeneral 2 | `203174c0d979b75a` (427) |
| SLOW:R2+cflat | 4 | 12 | SimplifyTogether 2, LogFactorSimplify 1, none 1 | BottomUpTop/DispatchAlgebraicField 1, BottomUpTop/DispatchSplit 1, BottomUpTop/DispatchRadicalRational 1, TrigExpVanish/PipelineGeneral 1 | `9721dc5297baa65c` (454) |
| SLOW:SF | 4 | 15 | SimplifyTogether 2, none 1, TogetherTrigToExp 1 | TogetherExtension 2, BottomUpTop/PipelineTrig 1, BottomUpTop/DispatchSpecialFunctions 1 | `7a9bbc4deb7e1af4` (371) |
| RESIDUE:Exp+rat | 3 | 2 | none 3 |  | `cad9ef06ecfb5aba` (154) |
| SLOW:Exp+R2+cflat | 3 | 6 | LogFactorSimplify 3 | TrigRationalTop 2, BottomUpTop/PipelineGeneral 1 | `ae0f232f8ed802ef` (462) |
| SLOW:Exp+rat+cnest | 3 | 4 | CRASH 3 | BottomUpTop/DispatchSplit 2, BottomUpTop/PipelineGeneral 1 | `f70642d8ecddcd9f` (238) |
| SLOW:Log+Exp+R4++cflat | 3 | 6 | LogFactorSimplify 3 | TrigRationalTop 3 | `3191ab6a963f886f` (905) |
| RESIDUE:Log+Exp+rat+cflat | 2 | 1 | none 1, SimplifyTogether 1 |  | `f6a1c477e43be3b0` (452) |
| RESIDUE:Log+R4++cnest | 2 | 2 | CRASH 2 |  | `245b1bb8437ff637` (323) |
| SLOW:Exp+R3+cflat | 2 | 5 | CRASH 2 | AlgebraicFieldTop 2 | `6420fe6b7f6a7ec6` (6719) |
| SLOW:Exp+rat | 2 | 5 | SimplifyTogether 2 | BottomUpTop/PipelineGeneral 2 | `513bdee6727aa9ee` (948) |
| SLOW:Log+Exp+rat+cnest | 2 | 19 | ConstantFieldReduce 2 | TogetherExtension/DispatchRadicalRational 2 | `3fadcf96f9d1374b` (5688) |
| TIMEOUT:Exp+R2+cnest+abs | 2 | 20 | CRASH 2 | BottomUpTop/PipelineGeneral 2 | `b43cc2954c72b8ae` (1211) |
| TIMEOUT:Exp+R3+cnest | 2 | 20 | CRASH 2 | ConstantFieldPre 2 | `f502f36fe642b0d3` (909) |
| TIMEOUT:Log+Exp+R3 | 2 | 20 | none 2 | open:DispatchRadicalRational 1, open:PostPasses 1 | `5d9481f82eb32e64` (1088) |
| TIMEOUT:Log+Exp+R3+cnest | 2 | 20 | CRASH 2 | open:TogetherExtension 1, TogetherExtension 1 | `486478d8d4a5e20d` (1092) |
| TIMEOUT:R2+cflat | 2 | 20 | TogetherExtension 1, none 1 | BottomUpTop/DispatchSplit 1, open:Core 1 | `f97ddef228594934` (1474) |
| CRASH:Root | 1 | 0 |  |  | `f1980c576f4d4232` (3361) |
| CRASH:RootSum | 1 | 0 |  |  | `8dc177466707c334` (6764) |
| RESIDUE:Exp+rat+cflat | 1 | 1 | ConstantFieldReduce 1 |  | `3530359a231380fb` (184) |
| RESIDUE:Log+Exp+rat+cnest | 1 | 0 | CRASH 1 |  | `f4557211dd83ea27` (273) |
| SLOW:Log+Exp+R2+cflat | 1 | 4 | CRASH 1 | TrigRationalTop 1 | `518a4b0589db63c8` (3544) |
| SLOW:R2+cnest | 1 | 5 | LogFactorSimplify 1 | ConstantFieldPre 1 | `52c79202f91380e8` (2216) |
| SLOW:R4++cnest | 1 | 2 | Together 1 | RationalTop/PipelineRational 1 | `b10b0973a7c3b00f` (646) |
| SLOW:RootSum | 1 | 1 | CRASH 1 | BottomUpTop/PipelineGeneral 1 | `b09a0d9e6e399d31` (648) |
| TIMEOUT:Exp+R2 | 1 | 10 | none 1 | BottomUpTop/PipelineGeneral 1 | `974c6031e14b10b2` (255) |
| TIMEOUT:Exp+R4+ | 1 | 10 | CRASH 1 | TrigExpVanish/PipelineGeneral 1 | `c94b415e3e742aa6` (59668) |
| TIMEOUT:Exp+rat+cflat | 1 | 10 | CRASH 1 | open:PipelineGeneral 1 | `7db364eaaa2c810f` (209) |
| TIMEOUT:Log+R2+cflat+abs | 1 | 10 | CRASH 1 | BottomUpTop/PipelineGeneral 1 | `06d08db2f8d722b1` (238) |
| TIMEOUT:Log+R2+cnest+abs | 1 | 10 | CRASH 1 | TogetherExtension 1 | `3b703cb7f599ccc8` (2304) |
| TIMEOUT:Log+R3 | 1 | 10 | none 1 | PostPasses 1 | `dcec771ef84f26b7` (107) |
| TIMEOUT:Log+R3+cnest | 1 | 10 | CRASH 1 | open:TogetherExtension 1 | `821bdb589d4fc949` (1912) |

## Smallest example per class (top 30)

### RESIDUE:SF — `1bd30f0f6f1a139e` (Wolfram, 256)

```
f = 1/(1 + x^6)^(1/4)
F = x*Hypergeometric2F1[1/6, 1/4, 7/6, -x^6]
Simplify -> -(1/(1 + x^6)^(1/4)) + Hypergeometric2F1[1/6, 1/4, 7/6, -x^6] - (3*x^6*Hypergeometric2F1[7/6, 5/4, 13/6, -x^6])/14
```

### TIMEOUT:Root — `e604405dde01ad7f` (Mathilda, 261)

```
f = (1 + x)^(1/3)*Log[1 + x^2]
F = (-36*2^(1/3)*(1 + x)^(1/3) - 9*2^(1/3)*(1 + x)^(4/3) + 12*Log[1 + x^2] + 6*2^(1/3)*(1 + x)^(4/3)*Log[1 + x^2])/(8*2^(1/3)) + (-9/(4*2^(1/3)) + (((3*I)/4)*Sqrt[3])/2^(1/3))*Log[(1 + x)^(1/3) - Root[2 - 2*#1^3 + #1^6 &, 3]] + (-9/(4*2^(1/3)) + (((-3*I)/4)*Sqrt[3])/2^(1/3))*Log[(1 + x)^(1/3) - Root[2 - 2*#1^3 + #1^6 &, 4]] + (-9/(4*2^(1/3)) + (((3*I)/4)*Sqrt[3])/2^(1/3))*Log[(1 + x)^(1/3) - Root[2 - 2*#1^3 + #1^6 &, 5]] + (-9/(4*2^(1/3)) + (((-3*I)/4)*Sqrt[3])/2^(1/3))*Log[(1 + x)^(1/3) - Root[2 - 2*#1^3 + #1^6 &, 6]]
```

### TIMEOUT:Trig — `850da24c6a7cc739` (Wolfram, 266)

```
f = (x^7 - 1)^(-1)
F = (-2*ArcTan[Sec[Pi/14]*(x + Sin[Pi/14])]*Cos[Pi/14])/7 - (2*ArcTan[Sec[(3*Pi)/14]*(x - Sin[(3*Pi)/14])]*Cos[(3*Pi)/14])/7 + Log[1 - x]/7 - (Cos[Pi/7]*Log[1 + x^2 + 2*x*Cos[Pi/7]])/7 - (Log[1 + x^2 + 2*x*Sin[Pi/14]]*Sin[Pi/14])/7 - (2*ArcTan[(x + Cos[Pi/7])*Csc[Pi/7]]*Sin[Pi/7])/7 + (Log[1 + x^2 - 2*x*Sin[(3*Pi)/14]]*Sin[(3*Pi)/14])/7
```

### TIMEOUT:Log+R2+cnest — `766fbc1f30b99853` (FriCAS, 261)

```
f = 1/(x*(-1 - 2*Log[x] - Log[x]^2 + 2*Log[x]^3 + Log[x]^4))
F = (((((((-(4))))*(((((4)*((2)^(((1)/(2)))))+(5)))^(((1)/(2)))))*(ArcTan[((((((5)*((2)^(((1)/(2)))))+(((-(8))))))*(((((4)*((2)^(((1)/(2)))))+(5)))^(((1)/(2))))))/((((((((56)*((Log[x])^(2)))+((56)*(Log[x])))+((((56)*((2)^(((1)/(2)))))+(((-(56))))))))^(((1)/(2))))+(((((2)*((14)^(((1)/(2)))))*(Log[x]))+((14)^(((1)/(2))))))))]))+(((((((-(1))))*(((((4)*((2)^(((1)/(2)))))+(((-(5))))))^(((1)/(2)))))*(Log[(((((5)*((2)^(((1)/(2)))))+(8)))*(((((4)*((2)^(((1)/(2)))))+(((-(5))))))^(((1)/(2)))))+(((((2)*((14)^(((1)/(2)))))*(Log[x]))+((14)^(((1)/(2))))))]))+((((((4)*((2)^(((1)/(2)))))+(((-(5))))))^(((1)/(2))))
```

### RESIDUE:Exp+R3+cflat — `d00623c9896161e3` (Mathilda, 261)

```
f = 1/(3 + E^x)^(2/3)
F = -(ArcTan[1/Sqrt[3] + (2*(3 + E^x)^(1/3))/3^(5/6)]/3^(1/6)) + Log[-3^(1/3) + (3 + E^x)^(1/3)]/3^(2/3) - Log[3^(2/3) + 3^(1/3)*(3 + E^x)^(1/3) + (3 + E^x)^(2/3)]/(2*3^(2/3))
Simplify -> -(1/(3 + E^x)^(2/3)) + E^x/(9*3^(2/3) + 3*3^(2/3)*E^x - 9*(3 + E^x)^(2/3)) - (E^x*(1/(3^(2/3)*(3 + E^x)^(2/3)) + 2/(3*(3 + E^x)^(1/3))))/(2*3^(2/3)*(3^(2/3) + 3^(1/3)*(3 + E^x)^(1/3) + (3 + E^x)^(2/3))) - (2*E^x)/(12*(3 + E^x)^(2/3) + 4*3^(2/3)*(3 + E^x) + 4*3^(1/3)*(3 + E^x)^(4/3))
```

### TIMEOUT:Log+R4++cflat — `8da2703e34cfb943` (FriCAS, 257)

```
f = 1/(x*Log[x]*(3 + Log[x])^(1/4))
F = ((((((-(4))))*(ArcTan[(3)/((((((((3)*((((3)^(((1)/(4)))))^(2)))*((((((Log[x])+(3)))^(((1)/(4)))))^(2)))+(9)))^(((1)/(2))))+(((((3)^(((1)/(4)))))^(3))*((((Log[x])+(3)))^(((1)/(4)))))))]))+((((((-(1))))*(Log[(((((3)^(((1)/(4)))))^(3))*((((Log[x])+(3)))^(((1)/(4)))))+(3)]))+(Log[(((((3)^(((1)/(4)))))^(3))*((((Log[x])+(3)))^(((1)/(4)))))+(((-(3))))])))))/(((3)^(((1)/(4)))))
```

### RESIDUE:Trig — `7290f1951304daf0` (FriCAS, 259)

```
f = 2*x*Log[I + Tan[x]] + (x^2*Sec[x]^2)/(I + Tan[x])
F = ((((((1) + I*(0)))*((x)^(2)))*(Log[(((0) + I*(2)))/((((((1) + I*(0)))*((Exp[(((((0) + I*(1)))*(x)))/(((1) + I*(0)))])^(2)))+(((1) + I*(0)))))])))/(((1) + I*(0)))
Simplify -> 2*x*(Log[(2*I)/(1 + E^((2*I)*x))] - Log[I + Tan[x]])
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

### SLOW:Root — `9f21d122038ee9d3` (Mathilda, 261)

```
f = Log[-3 + x]/(-3 + 3*x)^(1/4)
F = (-8*2^(3/4)*ArcTan[(-3 + 3*x)^(1/4)/6^(1/4)])/(3*3^(1/4)) + (8*2^(3/4)*Log[6^(1/4) + (-3 + 3*x)^(1/4)])/(3*3^(1/4)) + (4*2^(3/4)*Log[Sqrt[6] + Sqrt[-3 + 3*x]])/(3*3^(1/4)) + (-16*(-3 + 3*x)^(3/4) + 12*(-3 + 3*x)^(3/4)*Log[-3 + x] - 12*Log[-3 + x]*Root[-6 + #1^4 &, 2]^3)/27
```

### SLOW:Log+R4++cflat — `04ed8dc7e608c2f8` (FriCAS, 257)

```
f = Log[1 + 2*x]/(3 + x)^(1/4)
F = (((((24)*((250)^(((1)/(4)))))*(ArcTan[(((((250)^(((1)/(4)))))^(3)))/(((((((2500)*((((((x)+(3)))^(((1)/(4)))))^(2)))+((250)*((((250)^(((1)/(4)))))^(2)))))^(((1)/(2))))+((50)*((((x)+(3)))^(((1)/(4)))))))]))+(((((6)*((250)^(((1)/(4)))))*(Log[((50)*((((x)+(3)))^(((1)/(4)))))+((((250)^(((1)/(4)))))^(3))]))+(((((((-(6))))*((250)^(((1)/(4)))))*(Log[((50)*((((x)+(3)))^(((1)/(4)))))+((((-(1))))*((((250)^(((1)/(4)))))^(3)))]))+(((((12)*(Log[((2)*(x))+(1)]))+(((-(16))))))*((((((x)+(3)))^(((1)/(4)))))^(3)))))))))/(9)
```

### TIMEOUT:R4++cflat — `b80bb1e02e58d9d2` (Mathilda, 261)

```
f = (2*(2 + x)^(1/6))/(1 + 2*x)
F = 6*(2 + x)^(1/6) + (3^(2/3)*ArcTan[1/Sqrt[3] - (2*2^(1/6)*(2 + x)^(1/6))/3^(2/3)])/2^(1/6) - (3^(2/3)*ArcTan[1/Sqrt[3] + (2*2^(1/6)*(2 + x)^(1/6))/3^(2/3)])/2^(1/6) - 2^(5/6)*3^(1/6)*ArcTanh[(3/2)^(1/6)/(2 + x)^(1/6)] + ((3/2)^(1/6)*Log[(3/2)^(1/3) - (3/2)^(1/6)*(2 + x)^(1/6) + (2 + x)^(1/3)])/2 - ((3/2)^(1/6)*Log[(3/2)^(1/3) + (3/2)^(1/6)*(2 + x)^(1/6) + (2 + x)^(1/3)])/2
```

### RESIDUE:Exp+R2 — `d2d43837126fcee3` (Mathilda, 257)

```
f = (E^x*(1 + E^x))/(-1 - 2*E^(2*x) + E^(3*x))
F = RootSum[-1 - 2*#1^2 + #1^3 &, Log[E^x - #1]/(-4*#1 + 3*#1^2) &] + RootSum[-1 - 2*#1^2 + #1^3 &, (Log[Sqrt[E^(2*x)] - #1]*#1)/(-4*#1 + 3*#1^2) &]
Simplify -> (-E^(5*x) + E^(4*x)*Sqrt[E^(2*x)])/(-1 - 4*E^(2*x) - 4*E^(4*x) + E^(6*x))
```

### TIMEOUT:Log+R2+cflat — `898b9e9ac1f1c4ae` (Wolfram, 257)

```
f = ((2 + Log[x])*(1 + Log[x] + Log[x]^2)^(3/2))/(x*(-1 + Log[x] + Log[x]^2))
F = (57*ArcSinh[(1 + 2*Log[x])/Sqrt[3]])/16 + (Sqrt[1 + Log[x] + Log[x]^2]*(65 + 26*Log[x] + 8*Log[x]^2))/24 + Sqrt[2/5]*(3 + Sqrt[5])*Log[1 - Sqrt[5] + 2*Log[x]] + Sqrt[2/5]*(-3 + Sqrt[5])*Log[1 + Sqrt[5] + 2*Log[x]] - Sqrt[2/5]*(-3 + Sqrt[5])*Log[5 - 3*Sqrt[5] + 10*Log[x] - 4*Sqrt[10]*Sqrt[1 + Log[x] + Log[x]^2]] - Sqrt[2/5]*(3 + Sqrt[5])*Log[5 + 3*Sqrt[5] + 10*Log[x] + 4*Sqrt[10]*Sqrt[1 + Log[x] + Log[x]^2]]
```

### RESIDUE:Exp+R2+cflat — `6904ca33d4de231d` (Wolfram, 256)

```
f = (6 + 9*E^x + 9*E^(2*x) + 3*E^x*x)/(2*Sqrt[3 + 3*E^x])
F = Sqrt[3]*Sqrt[1 + E^x]*(-1 + E^x + x)
Simplify -> (2*Sqrt[3]*(1 + E^x)^(3/2) + (Sqrt[3]*E^x*(-1 + E^x + x))/Sqrt[1 + E^x] - (6 + 9*E^(2*x) + E^x*(9 + 3*x))/Sqrt[3 + 3*E^x])/2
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

### RESIDUE:Exp+R2+cnest — `1217e43912e0eb46` (Wolfram, 257)

```
f = E^x/(Sqrt[1 + E^x]*(3 + E^(2*x)))
F = (Sqrt[3 + (3*I)*Sqrt[3]]*ArcTan[(Sqrt[-1 - I*Sqrt[3]]*Sqrt[1 + E^x])/2] + Sqrt[3 - (3*I)*Sqrt[3]]*ArcTan[(Sqrt[-1 + I*Sqrt[3]]*Sqrt[1 + E^x])/2])/6
Simplify -> (E^x*(-24/(3 + E^(2*x)) + (Sqrt[3 + (3*I)*Sqrt[3]]*(-3*I + Sqrt[3]))/(Sqrt[6]*(1 + ((-1 - I*Sqrt[3])*(1 + E^x))/4)) + (Sqrt[3 - (3*I)*Sqrt[3]]*(3*I + Sqrt[3]))/(Sqrt[6]*(1 + ((-1 + I*Sqrt[3])*(1 + E^x))/4))))/(24*Sqrt[1 + E^x])
```

### SLOW:Log+R2+cnest — `ebb3d9611deed035` (FriCAS, 261)

```
f = 2/(x*(-1 + Log[x] - 2*Log[x]^3 + Log[x]^4))
F = (((((4)*(((((((48)*((5)^(((1)/(2)))))+(160)))/(((55)*((5)^(((1)/(2))))))))^(((1)/(2)))))*(ArcTan[((((((10)*((5)^(((1)/(2)))))+(((-(15))))))*(((((((48)*((5)^(((1)/(2)))))+(160)))/(((55)*((5)^(((1)/(2))))))))^(((1)/(2))))))/(((((((((((320)*((5)^(((1)/(2)))))*((Log[x])^(2)))+(((((-(320))))*((5)^(((1)/(2)))))*(Log[x])))+((((((-(160))))*((5)^(((1)/(2)))))+(800)))))/(((5)^(((1)/(2)))))))^(((1)/(2))))+(((((8)*((5)^(((1)/(2)))))*(Log[x]))+((((-(4))))*((5)^(((1)/(2)))))))))]))+(((((((-(1))))*(((((((((-(48))))*((5)^(((1)/(2)))))+(160)))/(((55)*((5)^(((1)/(2))))))))^(((1)/(2)))))*(Log[(((((10)*((5)^(((1)
```

### RESIDUE:Exp+R4++cflat — `7b192b0ab289d070` (Axiom, 261)

```
f = 2/(3 + E^(8*x))^(1/4)
F = (((((-(1)))*(Log[(((((3)^(((1)/(4)))))^(3))*((((Exp[(8)*(x)])+(3)))^(((1)/(4)))))+(3)]))+(((Log[(((((3)^(((1)/(4)))))^(3))*((((Exp[(8)*(x)])+(3)))^(((1)/(4)))))+((-(3)))])+(((-(2)))*(ArcTan[(3)/((((((3)^(((1)/(4)))))^(3))*((((Exp[(8)*(x)])+(3)))^(((1)/(4))))))]))))))/(((4)*((3)^(((1)/(4))))))
Simplify -> -2/(3 + E^(8*x))^(1/4) + E^(8*x)*(Sqrt[3]/(2*(-3*(3 + E^(8*x))^(3/4) + 3^(3/4)*(3 + E^(8*x)))) - Sqrt[3]/(2*(3*(3 + E^(8*x))^(3/4) + 3^(3/4)*(3 + E^(8*x)))) + (Sqrt[3]*(3 + E^(8*x))^(3/4) + (3 + E^(8*x))^(5/4))^(-1))
```

### TIMEOUT:Log+R3+cflat — `c57f90684662abe9` (Wolfram, 257)

```
f = Log[1 + x^2]/(1 + x)^(1/3)
F = (3*(-6*(1 + x)^(2/3) - 2*(1 - I)^(2/3)*Sqrt[3]*ArcTan[(1 + (2*(1 + x)^(1/3))/(1 - I)^(1/3))/Sqrt[3]] - 2*(1 + I)^(2/3)*Sqrt[3]*ArcTan[(1 + (2*(1 + x)^(1/3))/(1 + I)^(1/3))/Sqrt[3]] + (1 + I)^(2/3)*Log[I - x] + (1 - I)^(2/3)*Log[I + x] + 2*(1 + x)^(2/3)*Log[1 + x^2] - 3*(1 - I)^(2/3)*Log[(1 - I)^(1/3) - (1 + x)^(1/3)] - 3*(1 + I)^(2/3)*Log[(1 + I)^(1/3) - (1 + x)^(1/3)]))/4
```

### RESIDUE:Log+R2+cnest — `9015ecfaf1db14d5` (Wolfram, 257)

```
f = (2*x*Sqrt[3 + Log[1 + x^2]])/((1 + x^2)*(2 + Log[1 + x^2]^2))
F = (Sqrt[6 - (2*I)*Sqrt[2]]*ArcTan[Sqrt[(-3 - I*Sqrt[2])/11]*Sqrt[3 + Log[1 + x^2]]] + Sqrt[6 + (2*I)*Sqrt[2]]*ArcTan[Sqrt[(I/11)*(3*I + Sqrt[2])]*Sqrt[3 + Log[1 + x^2]]])/2
Simplify -> ((-4*x*Sqrt[3 + Log[1 + x^2]])/((1 + x^2)*(2 + Log[1 + x^2]^2)) + (Sqrt[(-3 - I*Sqrt[2])/11]*Sqrt[6 - (2*I)*Sqrt[2]]*x)/((1 + x^2)*Sqrt[3 + Log[1 + x^2]]*(1 + ((-3 - I*Sqrt[2])*(3 + Log[1 + x^2]))/11)) + (Sqrt[6 + (2*I)*Sqrt[2]]*Sqrt[(I/11)*(3*I + Sqrt[2])]*x)/((1 + x^2)*Sqrt[3 + Log[1 + x^2]]*(1 + (I/11)*(3*I + Sqrt[2])*(3 + Log[1 + x^2]))))/2
```

### TIMEOUT:R3+cflat — `b986105fe8e4cf8d` (Mathilda, 265)

```
f = 1/((3*I + x)*(-3 + x^2)^(1/3))
F = -(ArcTan[1/Sqrt[3] + ((2*I)*2^(1/3)*3^(1/6)*(-3 + x^2)^(1/3))/(-3*I + x)]/(2^(2/3)*3^(5/6))) - Log[1 - (I*2^(1/3)*3^(2/3)*(-3 + x^2)^(1/3))/(-3*I + x)]/(3*2^(2/3)*3^(1/3)) + Log[1 + (I*2^(1/3)*3^(2/3)*(-3 + x^2)^(1/3))/(-3*I + x) - (3*2^(2/3)*3^(1/3)*(-3 + x^2)^(2/3))/(-3*I + x)^2]/(6*2^(2/3)*3^(1/3))
```

### RESIDUE:Log+Exp+rat — `78d9c7f32656c21f` (Mathilda, 259)

```
f = (Log[x]*Log[E^x*x])/x
F = (-3*x + 3*x*Log[x] + Log[x]^3)/3
Simplify -> (Log[x]*(x + Log[x] - Log[E^x*x]))/x
```

### TIMEOUT:Exp+R2+cflat — `6dc654ceccc5e880` (FriCAS, 261)

```
f = E^(3*x)/(-2 + E^(2*x) - 2*E^(4*x))
F = ((((((4)*((3)^(((1)/(2)))))*((15)^(((1)/(2)))))*(ArcTan[(((15)*((3)^(((1)/(2))))))/(((((2)*((15)^(((1)/(2)))))*((((((30)*((Exp[x])^(2)))+(((((((-(5))))*((2)^(((1)/(2)))))*((3)^(((1)/(2)))))*((15)^(((1)/(2)))))*(Exp[x])))+(30)))^(((1)/(2)))))+(((((30)*((2)^(((1)/(2)))))*(Exp[x]))+(((((-(5))))*((3)^(((1)/(2)))))*((15)^(((1)/(2)))))))))]))+((((((4)*((3)^(((1)/(2)))))*((15)^(((1)/(2)))))*(ArcTan[(((15)*((3)^(((1)/(2))))))/(((((2)*((15)^(((1)/(2)))))*((((((30)*((Exp[x])^(2)))+(((((5)*((2)^(((1)/(2)))))*((3)^(((1)/(2)))))*((15)^(((1)/(2)))))*(Exp[x])))+(30)))^(((1)/(2)))))+(((((30)*((2)^(((1)/(2))))
```

Regenerate: `python3 tools/simplify_testbed/run.py && python3 tools/simplify_testbed/triage.py`.

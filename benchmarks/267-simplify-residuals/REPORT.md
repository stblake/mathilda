# 267 — Simplify on the integration benchmarks' residuals

`Simplify[D[F, x] - f]` for every answer F (any system) in benchmarks 256–266 with a PossibleZeroQ verdict. Run 2026-12-01, Mathilda 0.6944, 37690 cases, tiers [10] s, load 1.9, wall 3776 s.

## Outcomes

| outcome | cases |
|---|---:|
| ZERO | 34186 |
| TIMEOUT | 1766 |
| RESIDUE | 1331 |
| OK-NONZERO | 392 |
| MEMKILL | 14 |
| CRASH | 1 |

ZERO by CPU band: <0.1 s: 32655, <1 s: 1257, <10 s: 273, <60 s: 1

CPU over all zero cases: p50 0.0021 s, p95 2.697 s, p99 10.082 s; total 20846 s.

## Classes

Ranked by count. *oracle*: of the class's smallest cases, which cheaper mechanism reaches 0 (`none`: no oracle does).

| class | cases | CPU s | oracle (sample) | time sink (TIMEOUT/SLOW) | smallest example (leaves) |
|---|---:|---:|---|---|---|
| RESIDUE:SF | 589 | 205 | none 25 |  | `1bd30f0f6f1a139e` (49) |
| TIMEOUT:Root | 415 | 4144 | none 19, SimplifyTogether 6 | open:DispatchRadicalRational 66, open:PipelineGeneral 50, open:Core 45, open:TrigRationalTop 38 | `3b7e1cd070887056` (522) |
| TIMEOUT:Trig | 340 | 3423 | none 24, TogetherTrigToExp 1 | TogetherExtension 67, BottomUpTop/PipelineTrig 37, BottomUpTop 32, open:AlgebraicAtomsZero 32 | `731250d5157f4203` (362) |
| TIMEOUT:Log+R2+cnest | 144 | 1448 | none 20, CRASH 5 | open:TogetherExtension 65, TogetherExtension 63, open:ConstantFieldPre 8, open:BottomUpTop 4 | `130dea5b13dee6fa` (760) |
| TIMEOUT:Log+R4++cflat | 126 | 1270 | CRASH 21, none 4 | open:DispatchRadicalRational 39, open:TogetherExtension 27, TogetherExtension 17, open:TrigRationalTop 7 | `8da2703e34cfb943` (247) |
| TIMEOUT:Exp+R2+cnest | 104 | 1044 | none 25 | open:PipelineGeneral 33, BottomUpTop/PipelineGeneral 22, open:Core 16, open:PipelineTrig 8 | `80219118336ec39c` (452) |
| RESIDUE:RootSum | 96 | 51 | none 22, SimplifyTogether 3 |  | `fd274a375ca50d84` (150) |
| TIMEOUT:Log+Exp+R2+cnest | 84 | 845 | none 25 | open:TogetherExtension 49, BottomUpTop/PipelineLogExp 9, TogetherExtension 7, open:PipelineGeneral 5 | `ceffc63401e385ee` (1533) |
| RESIDUE:Trig | 83 | 113 | none 19, TogetherTrigToExp 3, SimplifyTogether 3 |  | `7290f1951304daf0` (72) |
| RESIDUE:Log+rat+cflat | 78 | 4 | none 17, SimplifyTogether 4, LogFactorSimplify 4 |  | `23facf53af237663` (330) |
| RESIDUE:Root | 70 | 219 | none 22, SimplifyTogether 3 |  | `4d2523773acbc884` (360) |
| TIMEOUT:R4++cflat | 57 | 574 | CRASH 22, Together 3 | open:DispatchRadicalRational 41, open:Core 6, open:PipelineRational 2, open:AlgebraicAtomsZero 2 | `b80bb1e02e58d9d2` (299) |
| RESIDUE:Exp+R2 | 56 | 59 | none 18, PowerExpandSimplify 7 |  | `d2d43837126fcee3` (73) |
| SLOW:Root | 55 | 133 | LogFactorSimplify 17, SimplifyTogether 5, none 2, ConstantFieldReduce 1 | TrigRationalTop 42, ConstantFieldPre 8, BottomUpTop/PipelineGeneral 2, BottomUpTop/DispatchSplit 1 | `d04bd6f84de597be` (439) |
| RESIDUE:Exp+R2+cflat | 50 | 34 | PowerExpandSimplify 15, none 7, SimplifyTogether 3 |  | `6904ca33d4de231d` (78) |
| TIMEOUT:Log+R2+cflat | 50 | 502 | none 25 | TogetherExtension 26, open:TogetherExtension 15, open:PostPasses 4, BottomUpTop/DispatchRadicalRational 2 | `ddbe3a034d7149b4` (446) |
| SLOW:Log+R4++cflat | 48 | 172 | SimplifyTogether 9, none 8, LogFactorSimplify 7, TogetherTrigToExp 1 | TogetherExtension 29, BottomUpTop/DispatchAlgebraicField 10, TrigRationalTop 8, TogetherExtension/DispatchRadicalRational 1 | `04ed8dc7e608c2f8` (265) |
| TIMEOUT:Exp+R4++cflat | 47 | 475 | none 24, PowerExpandSimplify 1 | open:TrigRationalTop 20, open:PipelineGeneral 9, BottomUpTop/PipelineGeneral 7, TrigExpVanish/PipelineGeneral 6 | `0d5ec80619688fcb` (417) |
| TIMEOUT:R2+cnest | 46 | 462 | none 25 | open:Core 20, ConstantFieldPre 14, open:ConstantFieldPre 6, open:DispatchAlgebraicField 2 | `622631769b500de8` (245) |
| RESIDUE:Exp+R2+cnest | 45 | 114 | none 23, PowerExpandSimplify 2 |  | `1217e43912e0eb46` (169) |
| TIMEOUT:R3+cflat | 40 | 403 | CRASH 22, SimplifyTogether 1, none 1, Together 1 | open:Core 10, open:PipelineRational 7, open:DispatchRadicalRational 6, open:TrigRationalTop 3 | `b986105fe8e4cf8d` (434) |
| RESIDUE:Log+Exp+rat | 37 | 5 | LogFactorSimplify 25 |  | `78d9c7f32656c21f` (32) |
| TIMEOUT:Exp+R3+cflat | 35 | 353 | none 25 | open:TrigRationalTop 12, open:PipelineGeneral 6, open:Core 5, TrigRationalTop 4 | `f6c74c4501b5b7bf` (434) |
| TIMEOUT:Exp+R2+cflat | 31 | 311 | CRASH 18, none 6, SimplifyTogether 1 | BottomUpTop/PipelineGeneral 19, open:PipelineGeneral 6, open:PostPasses 3, open:BottomUpTop 1 | `6dc654ceccc5e880` (468) |
| TIMEOUT:R3+cnest | 31 | 313 | CRASH 23, none 2 | open:ConstantFieldPre 23, open:Core 7, ConstantFieldPre 1 | `61d45aefc0d1c1e8` (1317) |
| TIMEOUT:Log+R3+cflat | 27 | 272 | none 17, SimplifyTogether 5, TogetherTrigToExp 1, PowerExpandSimplify 1, Together 1 | open:TogetherExtension 8, open:TrigRationalTop 7, open:AlgebraicAtomsZero 3, open:PipelineLogExp 3 | `c57f90684662abe9` (257) |
| RESIDUE:Exp+R3 | 25 | 31 | none 25 |  | `dafd7bc1c02baa25` (133) |
| SLOW:Log+rat+cnest | 24 | 109 | CRASH 17, ConstantFieldReduce 4, none 2, LogFactorSimplify 1 | ConstantFieldPre 24 | `6141e741470b9694` (5572) |
| TIMEOUT:Exp+rat+cnest | 24 | 242 | none 24 | open:PipelineGeneral 10, open:DispatchRadicalRational 6, BottomUpTop/PipelineGeneral 2, BottomUpTop 2 | `7ee24b7515348fef` (247) |
| RESIDUE:Exp+rat+cnest | 22 | 76 | none 21, ConstantFieldReduce 1 |  | `769ebe0d93e5e676` (174) |
| RESIDUE:Log+R2 | 22 | 2 | none 19, PowerExpandSimplify 3 |  | `2d3b77ad9750ed4e` (85) |
| RESIDUE:Log+R3 | 21 | 4 | none 21 |  | `8f708aed46b62319` (130) |
| TIMEOUT:Log+Exp+R2+cflat | 18 | 181 | none 18 | open:BottomUpTop 12, BottomUpTop 4, open:TrigRationalTop 1, BottomUpTop/PipelineLogExp 1 | `bf95c9e801773f79` (1773) |
| TIMEOUT:Log+Exp+R4++cflat | 18 | 181 | none 14, CRASH 4 | open:PostPasses 8, open:TrigRationalTop 3, BottomUpTop/PipelineTrig 2, TogetherExtension/PipelineLogExp 1 | `153b5fc2e7805de5` (562) |
| TIMEOUT:Log+rat+cnest | 16 | 162 | CRASH 12, none 4 | open:ConstantFieldPre 13, open:TogetherExtension 1, BottomUpTop 1, BottomUpTop/PipelineLogExp 1 | `c75eaafc9c7a0dce` (1852) |
| RESIDUE:Exp+R3+cflat | 15 | 41 | none 8, CRASH 7 |  | `a17b0125c08a5adc` (222) |
| SLOW:Log+rat | 15 | 54 | CRASH 12, Together 3 | BottomUpTop/PipelineLogExp 15 | `72d4b794a7017805` (218) |
| TIMEOUT:SF | 15 | 151 | none 14, SimplifyTogether 1 | BottomUpTop 3, open:Core 3, open:DispatchSpecialFunctions 2, PostPasses 1 | `7a9bbc4deb7e1af4` (371) |
| RESIDUE:Log+rat | 14 | 1 | none 9, LogFactorSimplify 5 |  | `313bb1e6e159cfec` (180) |
| RESIDUE:Log+Exp+R2+cflat | 13 | 20 | none 10, SimplifyTogether 3 |  | `6457395b93bd67f7` (173) |
| RESIDUE:R2+cnest | 13 | 4 | none 7, PowerExpandSimplify 6 |  | `0d192804bdac9916` (107) |
| SLOW:Trig | 13 | 62 | TogetherTrigToExp 5, none 4, Together 2, SimplifyTogether 1, LogFactorSimplify 1 | BottomUpTop/PipelineTrig 7, PostPasses 3, BottomUpTop/PipelineGeneral 1, TrigRationalTop 1 | `c3dc800bd66ba9c9` (305) |
| TIMEOUT:RootSum | 13 | 30 | CRASH 12, none 1 | ? 10, open:DispatchRadicalRational 1, open:PipelineLogExp 1, open:PipelinePolynomial 1 | `1f769d28c4dace3e` (569) |
| RESIDUE:Log+Exp+R2 | 12 | 8 | none 12 |  | `1a1fdae58fb56646` (221) |
| SLOW:Log+R2+cflat | 12 | 31 | SimplifyTogether 6, LogFactorSimplify 6 | TogetherExtension 11, TrigRationalTop 1 | `3d256f9e3e1d5bc6` (534) |
| SLOW:Log+rat+cflat | 12 | 24 | Together 12 | TrigRationalTop 7, TogetherExtension 5 | `027c5fb6a8723127` (738) |
| RESIDUE:R2 | 11 | 1 | none 9, PowerExpandSimplify 2 |  | `a7f4dac77d13c1a8` (28) |
| RESIDUE:Log+R2+cflat | 10 | 8 | CRASH 10 |  | `a2cef9cf8090d6d6` (118) |
| SLOW:R3+cflat | 10 | 55 | Together 3, none 2, SimplifyTogether 2, CRASH 2, LogFactorSimplify 1 | RationalTop/PipelineRational 3, AlgebraicFieldTop/DispatchRadicalRational 2, BottomUpTop/DispatchAlgebraicField 1, AlgebraicFieldTop/DispatchSplit 1 | `c81efd6cf0441110` (690) |
| TIMEOUT:Exp+R3 | 10 | 101 | none 10 | PostPasses 9, open:PostPasses 1 | `7051d1eec855a92e` (106) |
| RESIDUE:Log+Exp+R4++cflat | 9 | 4 | none 5, LogFactorSimplify 4 |  | `d140f23c31286cbb` (334) |
| SLOW:rat+cnest | 9 | 28 | ConstantFieldReduce 6, SimplifyTogether 2, LogFactorSimplify 1 | ConstantFieldPre 9 | `4be00c15e90abab3` (5627) |
| TIMEOUT:Log+Exp+R4++cnest | 9 | 91 | CRASH 7, none 2 | open:ConstantFieldPre 5, open:AlgebraicFieldTop 2, open:TogetherExtension 2 | `60c12d0004158fc3` (1975) |
| RESIDUE:Exp+R4++cflat | 8 | 16 | none 7, SimplifyTogether 1 |  | `6229240c55880714` (244) |
| SLOW:Log+R3+cflat | 8 | 30 | SimplifyTogether 4, none 4 | TrigRationalTop 4, TogetherExtension 4 | `fa4dfcee9ad883cf` (252) |
| TIMEOUT:Exp+R4++cnest | 8 | 81 | none 5, CRASH 3 | open:ConstantFieldPre 5, open:Core 1, BottomUpTop/PipelineGeneral 1, open:PipelineTrig 1 | `b15658d4ca86a6c8` (1105) |
| TIMEOUT:rat+cnest | 8 | 81 | none 7, SimplifyTogether 1 | open:PipelineGeneral 2, open:Core 2, open:ConstantFieldPre 1, open:NestedConstantField 1 | `9dbdd6f3e02c2f31` (279) |
| RESIDUE:R4++cflat | 7 | 18 | CRASH 7 |  | `0b81f16928232db6` (383) |
| SLOW:Exp+R4+ | 7 | 18 | LogFactorSimplify 5, SimplifyTogether 1, none 1 | AlgebraicFieldTop 4, TrigExpVanish 2, TrigRationalTop 1 | `4e4d7edb5b67ad5a` (6122) |
| SLOW:Log+Exp+rat | 7 | 10 | Together 3, SimplifyTogether 3, FunctionExpandSimplify 1 | BottomUpTop/PipelineGeneral 4, BottomUpTop/PipelineTrig 2, BottomUpTop 1 | `14f1cd2553474276` (399) |
| SLOW:R4++cflat | 7 | 16 | Together 4, SimplifyTogether 2, LogFactorSimplify 1 | RationalTop/DispatchRadicalRational 2, RationalTop/DispatchAlgebraicField 2, BottomUpTop/DispatchSplit 1, AlgebraicFieldTop 1 | `eb9c195f6af0ffed` (285) |
| TIMEOUT:R4++cnest | 7 | 70 | CRASH 7 | BottomUpTop 2, open:Core 2, ConstantFieldPre 2, open:AlgebraicFieldTop 1 | `3eb5badc2d498a82` (648) |
| RESIDUE:Log+R4++cflat | 6 | 20 | none 3, SimplifyTogether 2, TogetherTrigToExp 1 |  | `1fc3f5840ed59241` (311) |
| SLOW:rat+cflat | 6 | 15 | Together 4, SimplifyTogether 2 | BottomUpTop/DispatchRadicalRational 2, RationalTop/DispatchRadicalRational 2, RationalTop/PipelineRational 1, RationalTop 1 | `c20bd9ab49004d79` (81) |
| TIMEOUT:Exp+rat | 6 | 61 | none 3, SimplifyTogether 3 | open:PipelineGeneral 3, open:Dispatch 2, BottomUpTop 1 | `6ec6d9866253671c` (298) |
| TIMEOUT:Log+Exp+R3+cflat | 6 | 61 | none 6 | open:TrigRationalTop 4, BottomUpTop/PipelineGeneral 1, open:PostPasses 1 | `56bdf7413fef1ee3` (935) |
| TIMEOUT:Log+rat | 6 | 50 | Together 6 | open:PipelineLogExp 3, ? 1, open:PipelinePolynomial 1, BottomUpTop/PipelineLogExp 1 | `71408d413120a60c` (493) |
| TIMEOUT:R2+cflat+abs | 6 | 60 | none 6 | TogetherExtension/PipelineGeneral 4, BottomUpTop/PipelineGeneral 1, PostPasses/PipelineGeneral 1 | `daef1c683e22aaf4` (178) |
| SLOW:Exp+R4++cflat | 5 | 25 | CRASH 5 | PostPasses/PipelineGeneral 3, TrigRationalTop 2 | `26364a3823416891` (502) |
| SLOW:Exp+rat+cnest | 5 | 14 | LogFactorSimplify 3, SimplifyTogether 1, CRASH 1 | BottomUpTop/PipelineGeneral 2, BottomUpTop/DispatchSplit 2, ConstantFieldPre 1 | `f70642d8ecddcd9f` (238) |
| TIMEOUT:Log+R4++cnest | 5 | 50 | none 3, CRASH 2 | open:ConstantFieldPre 3, open:PostPasses 1, open:PipelineLogExp 1 | `0b391f2d5ec19d1b` (774) |
| TIMEOUT:rat+cflat | 5 | 50 | Together 5 | open:PipelineRational 5 | `5f3060f8a0ae2e54` (199) |
| RESIDUE:Log+Exp+R2+cnest | 4 | 33 | none 3, CRASH 1 |  | `915241092a0e1831` (1574) |
| RESIDUE:Log+R3+cflat | 4 | 13 | none 4 |  | `f40f13acdc1289fb` (323) |
| RESIDUE:R2+cflat | 4 | 0 | none 4 |  | `eaf61dc96165fe2a` (115) |
| SLOW:Log+Exp+R4++cflat | 4 | 10 | LogFactorSimplify 4 | TrigRationalTop 4 | `eb5c734033543ac9` (579) |
| SLOW:R2+cflat | 4 | 12 | SimplifyTogether 2, LogFactorSimplify 1, none 1 | BottomUpTop/DispatchAlgebraicField 1, BottomUpTop/DispatchSplit 1, BottomUpTop/DispatchRadicalRational 1, TrigExpVanish/PipelineGeneral 1 | `9721dc5297baa65c` (454) |
| SLOW:SF | 4 | 14 | SimplifyTogether 3, TogetherTrigToExp 1 | TogetherExtension 2, BottomUpTop 1, TrigRationalTop 1 | `529fc7c5495d71ca` (508) |
| TIMEOUT:Log+R3 | 4 | 40 | none 2, LogFactorSimplify 2 | open:AlgebraicAtomsZero 2, PostPasses 2 | `dcec771ef84f26b7` (107) |
| SLOW:Exp+R2+cflat | 3 | 6 | LogFactorSimplify 3 | TrigRationalTop 2, BottomUpTop/PipelineGeneral 1 | `ae0f232f8ed802ef` (462) |
| SLOW:Exp+R3+cflat | 3 | 13 | LogFactorSimplify 2, none 1 | AlgebraicFieldTop 2, TrigRationalTop 1 | `44377343d6c8cb8f` (5090) |
| SLOW:Log+Exp+R3+cflat | 3 | 8 | SimplifyTogether 3 | BottomUpTop/DispatchSplit 2, TrigRationalTop 1 | `37c1484d134ec566` (711) |
| SLOW:RootSum | 3 | 3 | SimplifyTogether 3 | BottomUpTop/PipelineGeneral 3 | `a4f3459093652379` (632) |
| RESIDUE:Exp+rat | 2 | 1 | none 2 |  | `cad9ef06ecfb5aba` (154) |
| RESIDUE:Log+Exp+rat+cflat | 2 | 1 | none 1, SimplifyTogether 1 |  | `f6a1c477e43be3b0` (452) |
| SLOW:Exp+rat | 2 | 5 | SimplifyTogether 2 | BottomUpTop/PipelineGeneral 2 | `513bdee6727aa9ee` (948) |
| TIMEOUT:Exp+R2 | 2 | 20 | none 2 | BottomUpTop/PipelineGeneral 2 | `0a638172abc427c6` (184) |
| TIMEOUT:Exp+R2+cnest+abs | 2 | 20 | CRASH 2 | BottomUpTop/PipelineGeneral 2 | `b43cc2954c72b8ae` (1211) |
| TIMEOUT:Exp+R3+cnest | 2 | 20 | CRASH 2 | ConstantFieldPre 1, open:Core 1 | `f502f36fe642b0d3` (909) |
| TIMEOUT:Log+Exp+R2+cnest+abs | 2 | 20 | none 2 | open:AlgebraicAtomsZero 1, BottomUpTop/PipelineGeneral 1 | `67540457071157b8` (1486) |
| TIMEOUT:Log+Exp+R3 | 2 | 20 | none 2 | open:DispatchRadicalRational 1, open:PostPasses 1 | `5d9481f82eb32e64` (1088) |
| TIMEOUT:R2+cflat | 2 | 20 | TogetherExtension 1, none 1 | BottomUpTop/DispatchSplit 1, open:Core 1 | `f97ddef228594934` (1474) |
| CRASH:RootSum | 1 | 0 |  |  | `8dc177466707c334` (6764) |
| RESIDUE:Exp+rat+cflat | 1 | 1 | ConstantFieldReduce 1 |  | `3530359a231380fb` (184) |
| RESIDUE:Log+Exp+R3+cflat | 1 | 8 | CRASH 1 |  | `4f60cfb5e01348af` (884) |
| RESIDUE:Log+R2+cnest | 1 | 0 | PowerExpandSimplify 1 |  | `ffb0df2275d1a421` (208) |
| SLOW:Log+Exp+R2+cflat | 1 | 4 | SimplifyTogether 1 | TrigRationalTop 1 | `518a4b0589db63c8` (3544) |
| SLOW:Log+Exp+rat+cnest | 1 | 1 | ConstantFieldReduce 1 | ConstantFieldPre 1 | `535b4866efeebae0` (5619) |
| SLOW:Log+R2+cnest | 1 | 2 | SimplifyTogether 1 | ConstantFieldPre 1 | `70c1dd14c523c99a` (251) |
| SLOW:R2+cnest | 1 | 6 | LogFactorSimplify 1 | ConstantFieldPre 1 | `52c79202f91380e8` (2216) |
| SLOW:R4++cnest | 1 | 2 | Together 1 | RationalTop/PipelineRational 1 | `b10b0973a7c3b00f` (646) |
| TIMEOUT:Exp+R4+ | 1 | 10 | none 1 | TrigExpVanish/PipelineGeneral 1 | `c94b415e3e742aa6` (59668) |
| TIMEOUT:Exp+rat+cflat | 1 | 10 | CRASH 1 | open:PipelineGeneral 1 | `7db364eaaa2c810f` (209) |
| TIMEOUT:Log+Exp+R3+cnest | 1 | 10 | none 1 | open:TogetherExtension 1 | `138f5bd42feb582b` (1926) |
| TIMEOUT:Log+Exp+rat+cnest | 1 | 10 | none 1 | open:ConstantFieldPre 1 | `6e9ffc5e0caece9d` (5773) |
| TIMEOUT:Log+R2+cflat+abs | 1 | 10 | CRASH 1 | BottomUpTop/PipelineGeneral 1 | `06d08db2f8d722b1` (238) |
| TIMEOUT:Log+R2+cnest+abs | 1 | 10 | none 1 | TogetherExtension 1 | `3b703cb7f599ccc8` (2304) |
| TIMEOUT:Log+R3+cnest | 1 | 10 | none 1 | TogetherExtension 1 | `821bdb589d4fc949` (1912) |

## Smallest example per class (top 30)

### RESIDUE:SF — `1bd30f0f6f1a139e` (Wolfram, 256)

```
f = 1/(1 + x^6)^(1/4)
F = x*Hypergeometric2F1[1/6, 1/4, 7/6, -x^6]
Simplify -> -(1/(1 + x^6)^(1/4)) + Hypergeometric2F1[1/6, 1/4, 7/6, -x^6] - (3*x^6*Hypergeometric2F1[7/6, 5/4, 13/6, -x^6])/14
```

### TIMEOUT:Root — `3b7e1cd070887056` (FriCAS, 257)

```
f = (-2 + Log[x])/(x*(2 + 2*Log[x] - Log[x]^2 + 2*Log[x]^3))
F = ((((((((((((-(471))))*((Root[((((((314)*((#1)^(3)))+((((-(55))))*(#1)))+(9)))/(314)) &, 1])^(2)))+(110)))^(((1)/(2))))+(((((-(1))))*((157)^(((1)/(2)))))*(Root[((((((314)*((#1)^(3)))+((((-(55))))*(#1)))+(9)))/(314)) &, 1]))))*(Log[((((((41)*((157)^(((1)/(2)))))*(Root[((((((314)*((#1)^(3)))+((((-(55))))*(#1)))+(9)))/(314)) &, 1]))+((((-(11))))*((157)^(((1)/(2)))))))*(((((((-(471))))*((Root[((((((314)*((#1)^(3)))+((((-(55))))*(#1)))+(9)))/(314)) &, 1])^(2)))+(110)))^(((1)/(2)))))+(((((6437)*((Root[((((((314)*((#1)^(3)))+((((-(55))))*(#1)))+(9)))/(314)) &, 1])^(2)))+((1727)*(Root[((((((314)*((#1)^
```

### TIMEOUT:Trig — `731250d5157f4203` (Axiom, 261)

```
f = (-2*E^(3*x))/(2 + 2*E^(2*x) + E^(4*x))
F = ((((((2)^(((1)/(4))))*(Cos[(Pi)/(8)]))*(Log[((((((2)^(((1)/(4)))))^(2))*((Sin[(Pi)/(8)])^(2)))+((((2)*((2)^(((1)/(4)))))*(Exp[x]))*(Sin[(Pi)/(8)])))+((((Exp[x])^(2))+(((((2)^(((1)/(4)))))^(2))*((Cos[(Pi)/(8)])^(2)))))]))+(((((((-(1)))*((2)^(((1)/(4)))))*(Cos[(Pi)/(8)]))*(Log[((((((2)^(((1)/(4)))))^(2))*((Sin[(Pi)/(8)])^(2)))+(((((-(2)))*((2)^(((1)/(4)))))*(Exp[x]))*(Sin[(Pi)/(8)])))+((((Exp[x])^(2))+(((((2)^(((1)/(4)))))^(2))*((Cos[(Pi)/(8)])^(2)))))]))+(((((((-(2)))*((2)^(((1)/(4)))))*(Sin[(Pi)/(8)]))*(ArcTan[((((2)^(((1)/(4))))*(Cos[(Pi)/(8)])))/(((((2)^(((1)/(4))))*(Sin[(Pi)/(8)]))+(((-(1))
```

### TIMEOUT:Log+R2+cnest — `130dea5b13dee6fa` (FriCAS, 262)

```
f = Log[x + Sqrt[-1 + x^4]]
F = (((((4)*(((((5)^(((1)/(2))))+(((-(1))))))^(((1)/(2)))))*(ArcTan[((((2)^(((1)/(2))))*(((((5)^(((1)/(2))))+(((-(1))))))^(((1)/(2))))))/((((((((((((-(4))))*((5)^(((1)/(2)))))+((((((-(8))))*((x)^(2)))+(4)))))*(((((x)^(4))+(((-(1))))))^(((1)/(2)))))+(((((4)*((x)^(2)))*((5)^(((1)/(2)))))+((((8)*((x)^(4)))+((((-(4))))*((x)^(2)))))))))^(((1)/(2))))+((((2)*(((((x)^(4))+(((-(1))))))^(((1)/(2)))))+((((((-(1))))*((5)^(((1)/(2)))))+((((((-(2))))*((x)^(2)))+(1)))))))))]))+(((((((-(1))))*(((((5)^(((1)/(2))))+(1)))^(((1)/(2)))))*(Log[(((2)^(((1)/(2))))*(((((5)^(((1)/(2))))+(1)))^(((1)/(2)))))+((((2)*(((((x)^(
```

### TIMEOUT:Log+R4++cflat — `8da2703e34cfb943` (FriCAS, 257)

```
f = 1/(x*Log[x]*(3 + Log[x])^(1/4))
F = ((((((-(4))))*(ArcTan[(3)/((((((((3)*((((3)^(((1)/(4)))))^(2)))*((((((Log[x])+(3)))^(((1)/(4)))))^(2)))+(9)))^(((1)/(2))))+(((((3)^(((1)/(4)))))^(3))*((((Log[x])+(3)))^(((1)/(4)))))))]))+((((((-(1))))*(Log[(((((3)^(((1)/(4)))))^(3))*((((Log[x])+(3)))^(((1)/(4)))))+(3)]))+(Log[(((((3)^(((1)/(4)))))^(3))*((((Log[x])+(3)))^(((1)/(4)))))+(((-(3))))])))))/(((3)^(((1)/(4)))))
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

### TIMEOUT:Log+Exp+R2+cnest — `ceffc63401e385ee` (FriCAS, 261)

```
f = (2*Sqrt[2 + E^(4*x)]*(E^(2*x) + E^(4*x)))/(-2 + 2*E^(2*x) + E^(4*x))
F = ((((((((((-(1))))*(((((2)*((3)^(((1)/(2)))))+(6)))^(((1)/(2)))))*(((((Exp[(2)*(x)])^(2))+(2)))^(((1)/(2)))))+((Exp[(2)*(x)])*(((((2)*((3)^(((1)/(2)))))+(6)))^(((1)/(2)))))))*(Log[(((((Exp[(2)*(x)])^(2))+(2)))^(((1)/(2))))+(((((((2)*((3)^(((1)/(2)))))+(6)))^(((1)/(2))))+((((((-(1))))*(Exp[(2)*(x)]))+((((((-(1))))*((3)^(((1)/(2)))))+(((-(1))))))))))]))+((((((((((-(1))))*(((((((-(2))))*((3)^(((1)/(2)))))+(6)))^(((1)/(2)))))*(((((Exp[(2)*(x)])^(2))+(2)))^(((1)/(2)))))+((Exp[(2)*(x)])*(((((((-(2))))*((3)^(((1)/(2)))))+(6)))^(((1)/(2)))))))*(Log[(((((Exp[(2)*(x)])^(2))+(2)))^(((1)/(2))))+(((((((((-(
```

### RESIDUE:Trig — `7290f1951304daf0` (FriCAS, 259)

```
f = 2*x*Log[I + Tan[x]] + (x^2*Sec[x]^2)/(I + Tan[x])
F = ((((((1) + I*(0)))*((x)^(2)))*(Log[(((0) + I*(2)))/((((((1) + I*(0)))*((Exp[(((((0) + I*(1)))*(x)))/(((1) + I*(0)))])^(2)))+(((1) + I*(0)))))])))/(((1) + I*(0)))
Simplify -> 2*x*(Log[(2*I)/(1 + E^((2*I)*x))] - Log[I + Tan[x]])
```

### RESIDUE:Log+rat+cflat — `23facf53af237663` (Mathilda, 262)

```
f = -((x*(2 + x)*Log[x])/(1 + x + x^2)^2) - (2*Log[2 + x^2])/(2 + x)^3
F = -2/(6 + 3*x) - (2*Sqrt[2]*ArcTan[x/Sqrt[2]])/9 - (2*(-1)^(1/3)*(2*(-1)^(2/3)*ArcTanh[1 - 2*(-1)^(2/3)*x] - Log[x]/((-1)^(1/3) + x)))/3 + ((-1)^(2/3)*(2*(-1)^(2/3)*ArcTanh[1 - 2*(-1)^(2/3)*x] - Log[x]/((-1)^(1/3) + x)))/3 - ((-1)^(1/3)*(-2*(-1)^(1/3)*ArcTanh[1 + 2*(-1)^(1/3)*x] - Log[x]/(-(-1)^(2/3) + x)))/3 + (2*(-1)^(2/3)*(-2*(-1)^(1/3)*ArcTanh[1 + 2*(-1)^(1/3)*x] - Log[x]/(-(-1)^(2/3) + x)))/3 + Log[2 + x]/9 + Log[2 + x^2]/(2 + x)^2 - Log[8 + 4*x^2]/18
Simplify -> (54/(6 + 3*x)^2 + 9/(18 + 9*x) - 4/(2 + x^2) - x/(2 + x^2) + (18*x)/((2 + x)^2*(2 + x^2)) - (3*(-1)^(1/3)*Log[x])/(-(-1)^(2/3) + x)^2 + (6*(-1)^(2/3)*Log[x])/(-(-1)^(2/3) + x)^2 + (9*x*(2 + x)*Log[x])/(1 + x + x^2)^2 - (6*(-1)^(1/3)*Log[x])/((-1)^(2/3) + 2*(-1)^(1/3)*x + x^2) + (3*(-1)^(2/3)*Log[x])/((-1)^(2/3) + 2*(-1)^(1/3)*x + x^2))/9
```

### RESIDUE:Root — `4d2523773acbc884` (Mathilda, 263)

```
f = ((2 + x)*(1 + 2*E^x + 2*E^x*x))/Sqrt[2 - E^(-2*x) + 4*x + 2*x^2]
F = E^x*Sqrt[2 - E^(-2*x) + 4*x + 2*x^2] + (Log[E^(-x)]*(5*Root[9 - 2*#1^2 + #1^4 &, 4] - Root[9 - 2*#1^2 + #1^4 &, 4]^3))/12 + (Log[6*Sqrt[2 - E^(-2*x) + 4*x + 2*x^2] - 5*Root[9 - 2*#1^2 + #1^4 &, 4] - 5*x*Root[9 - 2*#1^2 + #1^4 &, 4] + Root[9 - 2*#1^2 + #1^4 &, 4]^3 + x*Root[9 - 2*#1^2 + #1^4 &, 4]^3]*(-5*Root[9 - 2*#1^2 + #1^4 &, 4] + Root[9 - 2*#1^2 + #1^4 &, 4]^3))/12
Simplify -> (-Sqrt[2] + (E^x*(4 + 2/E^(2*x) + 4*x))/Sqrt[2 - E^(-2*x) + 4*x + 2*x^2] + 2*E^x*Sqrt[2 - E^(-2*x) + 4*x + 2*x^2] - (2*(2 + x)*(1 + E^x*(2 + 2*x)))/Sqrt[2 - E^(-2*x) + 4*x + 2*x^2] - (Sqrt[2]*((3*(4 + 2/E^(2*x) + 4*x))/Sqrt[2 - E^(-2*x) + 4*x + 2*x^2] - 5*Root[9 - 2*#1^2 + #1^4 &, 4] + Root[729 + 46*#1^2 + #1^4 &, 2]))/(6*Sqrt[2 - E^(-2*x) + 4*x + 2*x^2] - 5*Root[9 - 2*#1^2 + #1^4 &, 4] - 5*x*Root[9 - 2*#1^2 + #1^4 &, 4] + Root[729 + 46*#1^2 + #1^4 &, 2] + x*Root[729 + 46*#1^2 + #1^4 &, 2]))/2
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

### SLOW:Root — `d04bd6f84de597be` (Mathilda, 257)

```
f = (1 + x)^(2/3)*Log[1 + x^2]
F = ((-6*I)/5)*2^(1/3)*Log[(1 + x)^(1/3) - Root[2 - 2*#1^3 + #1^6 &, 1]] + (9/(5*2^(2/3)) + (3*Sqrt[6])/(10*2^(1/6)) + I*(-9/(5*2^(2/3)) + (3*Sqrt[6])/(10*2^(1/6))))*Log[(1 + x)^(1/3) - Root[2 - 2*#1^3 + #1^6 &, 3]] + (9/(5*2^(2/3)) - (3*Sqrt[6])/(10*2^(1/6)) + I*(-9/(5*2^(2/3)) - (3*Sqrt[6])/(10*2^(1/6))))*Log[(1 + x)^(1/3) - Root[2 - 2*#1^3 + #1^6 &, 6]] + (-45*(1 + x)^(2/3) - 18*(1 + x)^(5/3) + 15*(1 + x)^(5/3)*Log[1 + x^2] + 25*Log[1 + x^2]*Root[23328 - 27000*#1^3 + 15625*#1^6 &, 2])/25 + Log[(1 + x)^(1/3) - Root[2 - 2*#1^3 + #1^6 &, 5]]*Root[544195584 + 18954000000*#1^6 + 244140625*#1^12 &, 1
```

### RESIDUE:Exp+R2+cflat — `6904ca33d4de231d` (Wolfram, 256)

```
f = (6 + 9*E^x + 9*E^(2*x) + 3*E^x*x)/(2*Sqrt[3 + 3*E^x])
F = Sqrt[3]*Sqrt[1 + E^x]*(-1 + E^x + x)
Simplify -> (2*Sqrt[3]*(1 + E^x)^(3/2) + (Sqrt[3]*E^x*(-1 + E^x + x))/Sqrt[1 + E^x] - (6 + 9*E^(2*x) + E^x*(9 + 3*x))/Sqrt[3 + 3*E^x])/2
```

### TIMEOUT:Log+R2+cflat — `ddbe3a034d7149b4` (FriCAS, 261)

```
f = 2/(x*(2 - Log[x]^2 + 2*Log[x]^4))
F = ((((((((-(4))))*((3)^(((1)/(2)))))*((15)^(((1)/(2)))))*(ArcTan[(((60)*((3)^(((1)/(2))))))/((((((2)^(((1)/(2))))*((15)^(((1)/(2)))))*((((((960)*((Log[x])^(2)))+(((((((-(160))))*((2)^(((1)/(2)))))*((3)^(((1)/(2)))))*((15)^(((1)/(2)))))*(Log[x])))+(960)))^(((1)/(2)))))+(((((120)*((2)^(((1)/(2)))))*(Log[x]))+(((((-(20))))*((3)^(((1)/(2)))))*((15)^(((1)/(2)))))))))]))+((((((((-(4))))*((3)^(((1)/(2)))))*((15)^(((1)/(2)))))*(ArcTan[(((60)*((3)^(((1)/(2))))))/((((((2)^(((1)/(2))))*((15)^(((1)/(2)))))*((((((960)*((Log[x])^(2)))+(((((160)*((2)^(((1)/(2)))))*((3)^(((1)/(2)))))*((15)^(((1)/(2)))))*(Log[x]
```

### SLOW:Log+R4++cflat — `04ed8dc7e608c2f8` (FriCAS, 257)

```
f = Log[1 + 2*x]/(3 + x)^(1/4)
F = (((((24)*((250)^(((1)/(4)))))*(ArcTan[(((((250)^(((1)/(4)))))^(3)))/(((((((2500)*((((((x)+(3)))^(((1)/(4)))))^(2)))+((250)*((((250)^(((1)/(4)))))^(2)))))^(((1)/(2))))+((50)*((((x)+(3)))^(((1)/(4)))))))]))+(((((6)*((250)^(((1)/(4)))))*(Log[((50)*((((x)+(3)))^(((1)/(4)))))+((((250)^(((1)/(4)))))^(3))]))+(((((((-(6))))*((250)^(((1)/(4)))))*(Log[((50)*((((x)+(3)))^(((1)/(4)))))+((((-(1))))*((((250)^(((1)/(4)))))^(3)))]))+(((((12)*(Log[((2)*(x))+(1)]))+(((-(16))))))*((((((x)+(3)))^(((1)/(4)))))^(3)))))))))/(9)
```

### TIMEOUT:Exp+R4++cflat — `0d5ec80619688fcb` (Maxima, 261)

```
f = (3 + E^(-x))^(1/6)/(-1 + E^x)
F = (((((((-(((Log[((((((E)^((-(x))))+(3)))^(((1)/(3))))+(((2)^(((1)/(3))))*(((((E)^((-(x))))+(3)))^(((1)/(6))))))+((2)^(((2)/(3))))])/((2)^(((2)/(3))))))))+((Log[((((((E)^((-(x))))+(3)))^(((1)/(3))))-(((2)^(((1)/(3))))*(((((E)^((-(x))))+(3)))^(((1)/(6))))))+((2)^(((2)/(3))))])/((2)^(((2)/(3))))))-((((2)^(((1)/(3))))*(Sqrt[3]))*(ArcTan[((((2)*(((((E)^((-(x))))+(3)))^(((1)/(6)))))+((2)^(((1)/(3))))))/((((2)^(((1)/(3))))*(Sqrt[3])))])))-((((2)^(((1)/(3))))*(Sqrt[3]))*(ArcTan[((((2)*(((((E)^((-(x))))+(3)))^(((1)/(6)))))-((2)^(((1)/(3))))))/((((2)^(((1)/(3))))*(Sqrt[3])))])))-(((2)^(((1)/(3))))*(Log[(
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

### TIMEOUT:Exp+R3+cflat — `f6c74c4501b5b7bf` (Mathilda, 261)

```
f = ((2 + E^(-x))^(2/3)*(1 + E^x))/(-1 + 2*E^x)
F = (3*(2 + E^(-x))^(2/3))/2 + 3*2^(1/3)*Sqrt[3]*ArcTan[1/Sqrt[3] + (2^(1/3)*(2 + E^(-x))^(1/3))/Sqrt[3]] - (Sqrt[3]*ArcTan[1/Sqrt[3] + (2^(2/3)*(2 + E^(-x))^(1/3))/Sqrt[3]])/2^(1/3) - Log[-2^(1/3) + (2 + E^(-x))^(1/3)]/2^(1/3) + 3*2^(1/3)*Log[-2^(2/3) + (2 + E^(-x))^(1/3)] + Log[2^(2/3) + 2^(1/3)*(2 + E^(-x))^(1/3) + (2 + E^(-x))^(2/3)]/(2*2^(1/3)) - (3*Log[2*2^(1/3) + 2^(2/3)*(2 + E^(-x))^(1/3) + (2 + E^(-x))^(2/3)])/2^(2/3)
```

### TIMEOUT:Exp+R2+cflat — `6dc654ceccc5e880` (FriCAS, 261)

```
f = E^(3*x)/(-2 + E^(2*x) - 2*E^(4*x))
F = ((((((4)*((3)^(((1)/(2)))))*((15)^(((1)/(2)))))*(ArcTan[(((15)*((3)^(((1)/(2))))))/(((((2)*((15)^(((1)/(2)))))*((((((30)*((Exp[x])^(2)))+(((((((-(5))))*((2)^(((1)/(2)))))*((3)^(((1)/(2)))))*((15)^(((1)/(2)))))*(Exp[x])))+(30)))^(((1)/(2)))))+(((((30)*((2)^(((1)/(2)))))*(Exp[x]))+(((((-(5))))*((3)^(((1)/(2)))))*((15)^(((1)/(2)))))))))]))+((((((4)*((3)^(((1)/(2)))))*((15)^(((1)/(2)))))*(ArcTan[(((15)*((3)^(((1)/(2))))))/(((((2)*((15)^(((1)/(2)))))*((((((30)*((Exp[x])^(2)))+(((((5)*((2)^(((1)/(2)))))*((3)^(((1)/(2)))))*((15)^(((1)/(2)))))*(Exp[x])))+(30)))^(((1)/(2)))))+(((((30)*((2)^(((1)/(2))))
```

### TIMEOUT:R3+cnest — `61d45aefc0d1c1e8` (FriCAS, 257)

```
f = x^3/((3 + x)^(1/3)*(-2 + x^2))
F = ((((((20)*((3)^(((1)/(2)))))*(((((2)^(((1)/(2))))+(3)))^(((1)/(3)))))*(ArcTan[(((((((2)^(((1)/(2))))+(((-(3))))))*((3)^(((1)/(2)))))*(((((((2)^(((1)/(2))))+(3)))^(((1)/(3)))))^(2))))/(((((((((((((((-(4))))*((2)^(((1)/(2)))))+(12)))*((((7)^(((1)/(3)))))^(2)))*((((x)+(3)))^(((1)/(3)))))*(((((((2)^(((1)/(2))))+(3)))^(((1)/(3)))))^(2)))+(((((((-(28))))*((2)^(((1)/(2)))))+(84)))*(((((2)^(((1)/(2))))+(3)))^(((1)/(3))))))+(((28)*((7)^(((1)/(3)))))*((((((x)+(3)))^(((1)/(3)))))^(2)))))^(((1)/(2))))+(((((((((-(1))))*((2)^(((1)/(2)))))+(3)))*(((((((2)^(((1)/(2))))+(3)))^(((1)/(3)))))^(2)))+(((2)*((((7)^(
```

### TIMEOUT:Log+R3+cflat — `c57f90684662abe9` (Wolfram, 257)

```
f = Log[1 + x^2]/(1 + x)^(1/3)
F = (3*(-6*(1 + x)^(2/3) - 2*(1 - I)^(2/3)*Sqrt[3]*ArcTan[(1 + (2*(1 + x)^(1/3))/(1 - I)^(1/3))/Sqrt[3]] - 2*(1 + I)^(2/3)*Sqrt[3]*ArcTan[(1 + (2*(1 + x)^(1/3))/(1 + I)^(1/3))/Sqrt[3]] + (1 + I)^(2/3)*Log[I - x] + (1 - I)^(2/3)*Log[I + x] + 2*(1 + x)^(2/3)*Log[1 + x^2] - 3*(1 - I)^(2/3)*Log[(1 - I)^(1/3) - (1 + x)^(1/3)] - 3*(1 + I)^(2/3)*Log[(1 + I)^(1/3) - (1 + x)^(1/3)]))/4
```

### RESIDUE:Exp+R3 — `dafd7bc1c02baa25` (Maxima, 263)

```
f = (E^(-1 + x^3)^(1/3)*(2*x^2 + x^3 + (-1 + x^3)^(2/3)))/(-1 + x^3)^(2/3)
F = ((E)^((((((x)-(1)))^(((1)/(3))))*((((((x)^(2))+(x))+(1)))^(((1)/(3)))))))*(((x)+(2)))
Simplify -> E^((-1 + x)^(1/3)*(1 + x + x^2)^(1/3))*(1 + (x^2*(2 + x))/((-1 + x)^(2/3)*(1 + x + x^2)^(2/3))) - (E^(-1 + x^3)^(1/3)*(2*x^2 + x^3 + (-1 + x^3)^(2/3)))/(-1 + x^3)^(2/3)
```

### SLOW:Log+rat+cnest — `6141e741470b9694` (sympy, 263)

```
f = -((x*(-6 + x^3)*Log[(-3 + x)/(3 + x)])/(3 + x^3)^2)
F = ((((((((x)^(2))*(Log[(((x)-(3)))/(((x)+(3)))]))/((((x)^(3))+(3))))-(((3)*(Log[(x)-(3)]))/(10)))-(((3)*(Log[(x)+(3)]))/(8)))-(((6)*((((((-(3)))/(80))-(((3)^(((2)/(3))))/(240)))-(((3)^(((1)/(3))))/(720)))))*(Log[((((((x)-(((133220460564)*(((((((-(3)))/(80))-(((3)^(((2)/(3))))/(240)))-(((3)^(((1)/(3))))/(720))))^(2)))/(12828383)))-(((295087763)*((3)^(((2)/(3)))))/(1026270640)))-(((295087763)*((3)^(((1)/(3)))))/(3078811920)))+((5482457253)/(1026270640)))-(((640437580800)*(((((((-(3)))/(80))-(((3)^(((2)/(3))))/(240)))-(((3)^(((1)/(3))))/(720))))^(3)))/(12828383)))+(((36580711449600)*(((((((-(3)))/(
```

### TIMEOUT:Exp+rat+cnest — `7ee24b7515348fef` (Mathilda, 261)

```
f = (E^(2*x)*(1 - 2*E^x))/(-1 - 2*E^x + E^(2*x) + 2*E^(3*x) + 2*E^(4*x))
F = -(Sqrt[20/69 - 16/(23*Sqrt[3])]*ArcTan[-Sqrt[5/23 - (4*Sqrt[3])/23] + Sqrt[-16/23 - (24*Sqrt[3])/23]*E^x]) - Sqrt[20/69 + 16/(23*Sqrt[3])]*ArcTan[Sqrt[5/23 + (4*Sqrt[3])/23] + Sqrt[-16/23 + (24*Sqrt[3])/23]*E^x] + RootSum[-1 - 2*#1 + #1^2 + 2*#1^3 + 2*#1^4 &, (Log[E^x - #1]*#1)/(-2 + 2*#1 + 6*#1^2 + 8*#1^3) &]
```

### RESIDUE:Exp+rat+cnest — `769ebe0d93e5e676` (Mathilda, 261)

```
f = (E^x*(2 + E^x))/(-1 - E^(2*x) + E^(4*x))
F = Sqrt[2/5 - 2/Sqrt[5]]*ArcTan[Sqrt[1/2 - Sqrt[5]/2]*E^x] - Sqrt[2/5 + 2/Sqrt[5]]*ArcTan[Sqrt[1/2 + Sqrt[5]/2]*E^x] - ArcTanh[(-1 + 2*E^(2*x))/Sqrt[5]]/Sqrt[5]
Simplify -> (2*Sqrt[2/5 - 2/Sqrt[5]]*Sqrt[(1 - Sqrt[5])/2]*E^x)/(2 + (1 - Sqrt[5])*E^(2*x)) - (2*(1 + Sqrt[5])*E^x)/(Sqrt[5]*(2 + (1 + Sqrt[5])*E^(2*x))) + (E^x*(2 + E^x))/(1 + E^(2*x) - E^(4*x)) + E^(2*x)/(-1 - E^(2*x) + E^(4*x))
```

Regenerate: `python3 tools/simplify_testbed/run.py && python3 tools/simplify_testbed/triage.py`.

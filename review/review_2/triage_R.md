# Triage R: open decisions settled with the reference kernel

Reference: the local kernel, 14.0.0 for Mac OS X x86 (December 13, 2023), run with
`wolframscript -file`. Every value below is its output for the input shown. Mathilda values
are from this branch. "Matches" means the outputs are identical (up to the printer's `1.` vs
`1.0`).

| Item | Verdict | Reference evidence | Commit |
|---|---|---|---|
| W14 `BitShiftRight[-5,1]`, `BitShiftRight[-1,3]`, `BitShiftLeft[-5,-1]` | MATCHES | `-2`, `0`, `-2`; `BitShiftRight[-5,-1]` = `-10`; bignums `BitShiftRight[-2^100-1,1]` = `-633825300114114700748351602688`, `BitShiftRight[-2^100,99]` = `-2`, `BitShiftRight[-3 2^70,72]` = `0`; `BitShiftRight[-1,1000]` = `0`, `BitShiftRight[-2^63,63]` = `-1`; packed `BitShiftRight[Range[-5,5],1]` = `{-2,-2,-1,-1,0,0,0,1,1,2,2}` (stays packed); `Compile[{{x,_Integer,1}}, BitShiftRight[x,1]][{-5,-1,5}]` = `{-2,0,2}`; reals `BitShiftRight[-5.,1]` = `-2.5`. Truncation toward zero on every surface, as Mathilda. | - |
| W19 `0*1.5` and kin | MATCHES | `0*1.5` = `0.`, `Times[0,1.5]` = `0.`, `0*N[Pi,20]` = `0`, `0.*x` = `0.`, `0*x*1.5` = `0.`, `N[0]` = `0.`, `0+0.` = `0.`, `0*10.^400` = `0`, `{0,0}*{1.5,2.}` = `{0.,0.}`; `2.5 SparseArray[{1->1},3]` has background `0.` and `Normal` = `{2.5, 0., 0.}`. `tests/test_numeric.c`'s pins are right; agent E's reverted 59da91dd2 would have been wrong. Minor differences left: `0*(1.5+2 I)` is `0. + 0.*I` there (Mathilda `0.`), `0*Interval[{1.5,2.}]` is `Interval[{-2.2*^-308, 2.2*^-308}]` there (Mathilda `0`). | - |
| F3b Mathieu in instability bands | NOT CHANGED (reference ambiguous in phase) | At 23 band points the reference's `MathieuC`/`MathieuS` = Mathilda's times a `z`-independent `k` with `|k|^2 Sum |c_j|^2 = 1` (30 digits); the phase of `k` follows no convention tried. `MathieuS[1,0.3,0.5]` = `0.13114640063491573 - 0.4731858902110139 I` (Mathilda `-1.4743102643093273 I`), `MathieuC[-1.,2.,3.]` = `-0.7802394387506566 + 1.5843395314466313 I` (Mathilda `2.4741227315243313 I`); `MathieuC[0,0,0.5]` = `0.7071067811865475` matches. Out of bands, values agree to 1e-14; `MathieuCharacteristicA`/`B` agree to the last bit. `MathieuCharacteristicB[0,0]` = `0` fixed. | 7d04c1cbc |
| F12 overflow ceiling | NOT CHANGED (decision below) | `Exp[1.*^9]` = `8.002981770660972533``6.95*^434294481`, `N[Exp[10^10],20]` = `1.0777506079585649102``20.*^4342944819`, `Gamma[1.*^10]` = `2.3257867223425869``4.61*^95657055176`, `Factorial[1.*^8]` = `1.6172036933085666594``6.71*^756570556`, `BesselI[0,1.*^10]` = `4.29960285248394886``15.95*^4342944813`, `$MaxNumber` = `1.605216761933662*^1355718576299609` (2^(2^52)), `$MinNumber` = `6.229688249675322*^-1355718576299610`, `Exp[1.*^20]` = `Overflow[]`, `Exp[1.*^16]` = `Overflow[]`, `Exp[1.*^15]` = `6.72*^434294481903251`. Mathilda: `Overflow[]` for all but `Exp[1.*^20]`, `$MaxNumber` = `2.0985787164673875*^323228496` (2^(2^30)). | - |
| `ArcCosh[I]` etc. | MATCHES except `ArcSech` (fixed) | `ArcCosh[+-I]`, `ArcSech[+-I]`, `ArcCosh[2 I]` unevaluated; `ArcSinh[I]` = `I Pi/2`, `ArcTanh[I]` = `I Pi/4`, `ArcCoth[I]` = `-I Pi/4`, `ArcCsch[I]` = `-I Pi/2`, `ArcSinh[I/2]` = `I Pi/6`, `ArcCsch[2 I]` = `-I Pi/6`. Fixed: `ArcSech[Sqrt[2]]` = `I Pi/4`, `ArcSech[2/Sqrt[3]]` = `I Pi/6`, `ArcSech[-Sqrt[2]]` = `3 I Pi/4`. Left: `ArcSech[Sqrt[5]-1]` = `I Pi/5` there (needs `ArcCos[1/(Sqrt[5]-1)]`); `ArcCos[I]` unevaluated there, `Pi/2 - I ArcSinh[1]` here (correct, more evaluated). | 2f477995b |
| E `Infinity^Infinity` | MATCHES | `ComplexInfinity`; `Infinity^I` = `Indeterminate` (with `Infinity::indet`), `(-Infinity)^Infinity` = `ComplexInfinity`, `(-Infinity)^-Infinity` = `0`. | - |
| E `Rationalize[1.23456789]`, `[1.0000001]`, `[1.000000001, 0]`, `[0.1, 0]` | WAS WRONG, FIXED | `1.23456789`, `1.0000001`, `999999918/999999917`, `1/10` (Mathilda had `100/81`, `1`, `999999808/999999807`, `1/10`). | 545a03388 |
| E `IdentityMatrix[0]` | MATCHES | `IdentityMatrix::dims` and unevaluated. | - |
| E `Transpose[{1,2}]` | MATCHES | `{1, 2}`. | - |
| E `Subtract` attributes | WAS WRONG, FIXED | `{Listable, NumericFunction, Protected}`. | 982b65209 |
| E `Log[10, 1000.]`, `Floor[...]`, `Log[3, 243.]` | MATCHES | `2.9999999999999996`, `2`, `4.999999999999999`. | - |
| E `Attributes[List]` | DIFFERS BY DESIGN | `{Locked, Protected}`; Mathilda has no `Locked` (`src/attr.h`). | - |
| F `LegendreQ[1, 2]`, `N[LegendreQ[1, 2.]]` | MATCHES | `-1 + 2 ((-I/2) Pi + Log[3]/2)`; `0.09861228866810946 - 3.141592653589793 I` (Mathilda's real part `...810978` is the correctly rounded `-1 + Log[3]`). | - |
| F `Zeta[3, -1/2]`, `N[...]` | MATCHES | `8 + 7 Zeta[3]`, `16.414398322117158`; `Zeta[1/2,-3/2]` unevaluated, `N` = `1.6258114998791913`. | - |
| F `Sin[Pi/8]`, `Cos[3 Pi/8]`, `Cos[Pi/15]` | PARTLY WRONG, FIXED | `Sin[Pi/8]` unevaluated, `Cos[3 Pi/8]` = `Sin[Pi/8]` (Mathilda left it), `Cos[Pi/15]` unevaluated, `Tan[Pi/8]` unevaluated (Mathilda `-1 + Sqrt[2]`; the triage's claim that the reference evaluates it was wrong). | e5d7bf98a |
| F `PolyGamma[0, 1/2]` | MATCHES | unevaluated. | - |
| F `HypergeometricU[1, 1, 0.]` | WAS WRONG, FIXED | `Infinity` (and `Gamma[0, 0]` = `Infinity`, which the triage cited as the convention for `ComplexInfinity`). | 674e10523 |
| triage_D INVALID items (not changed, D's area) | MATCH | `zz=5; Block[{zz}, zz]` = `5`; `Table[Hold[i],{i,2}]` = `{Hold[i], Hold[i]}`; `Table[Function[y,y+i],{i,2}]` = two unevaluated `Function[y, y + i]`; `y=7; Block[{y,z},{y,z}]` = `{7, z}`; `Block[{zz}, Hold[zz]]` = `Hold[zz]`; `Message[foo::bar]` prints `foo::bar: -- Message text not found --`. All as Mathilda. `Attributes[List]`: see above. | - |

## F12 decision: MPFR's exponent range stays at the default

The reference's numbers past `2^(2^30)` carry the precision its significance arithmetic leaves
(`Exp[1.*^9]` has 7 digits). Widening MPFR to `2^(2^62)` with `mpfr_set_emax` at startup and in
every worker thread would make Mathilda print 16 digits for those values, of which the same 7 are
meaningful (there is no significance arithmetic). Against that:

- **Cost proportional to the exponent.** Already at today's range, `Sin[2.^(10^8)]` did not finish
  in 120 s (MPFR's argument reduction needs exponent-many bits of `Pi`); the reference answers
  `0``0` at once. Widening extends that to exponents of `2^62`, where the allocation fails and GMP
  aborts the kernel. Every MPFR consumer whose cost grows with the exponent (trig, Bessel, Gamma
  reflection, `IntegerPart`/`Floor`/`Round`/`Rationalize`/`IntegerDigits` of a huge real) would need
  a size guard first; agent B's `mth_exact_result_bits_ok` covers the integer conversions but not the
  argument reductions.
- **Portability.** `mpfr_exp_t` is a `long`, 32 bits on native Windows, where the maximum is
  `2^30 - 1`; the platforms would disagree on `$MaxNumber` and on every result in between.

So `Overflow[]` stays the answer past `2^(2^30)`. Doing it properly needs the guards above first.

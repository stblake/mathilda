# DirectedInfinity

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DirectedInfinity[z]`**

represents an infinite quantity in the direction of the complex number z; it evaluates to the canonical Infinity, -Infinity or c Infinity with c = z/Abs\[z\], and DirectedInfinity\[\] (or \[0\]) to ComplexInfinity.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

The canonical infinities

```mathematica
In[1]:= {DirectedInfinity[1], DirectedInfinity[-1], DirectedInfinity[2 I], DirectedInfinity[], DirectedInfinity[0]}
Out[1]= {Infinity, -Infinity, I Infinity, ComplexInfinity, ComplexInfinity}
```

A complex direction is normalised to a unit number

```mathematica
In[2]:= DirectedInfinity[1 + I]
Out[2]= ((1 + I) Infinity)/Sqrt[2]
```

The infinities are DirectedInfinity internally

```mathematica
In[3]:= {FullForm[Infinity], FullForm[-I Infinity]}
Out[3]= {DirectedInfinity[1], DirectedInfinity[Complex[0, -1]]}
```

The sign of a numeric constant is certified

```mathematica
In[4]:= DirectedInfinity[Sqrt[2] - Pi]
Out[4]= -Infinity
```

Heads that read the direction

```mathematica
In[5]:= {Abs[DirectedInfinity[1 + I]], Sign[DirectedInfinity[1 + I]], Arg[DirectedInfinity[-1 + I]]}
Out[5]= {Infinity, (1 + I)/Sqrt[2], 3/4 Pi}
```

Directions multiply

```mathematica
In[6]:= DirectedInfinity[3 + 4 I] DirectedInfinity[I]
Out[6]= (-4/5 + 3/5*I) Infinity
```

The reciprocal of any infinity is 0

```mathematica
In[7]:= 1/DirectedInfinity[3 + 4 I]
Out[7]= 0
```

## Algorithm

infinity_rules.c -- numeric special values for NumericFunction heads.

One mechanism instead of a hand patch per head (audit Wave 3, shared fix S11). The evaluator classifies the arguments of every Listable call anyway (eval.c, listable_arg_kinds); that pass also notes an Indeterminate argument and an infinite one (Infinity, ComplexInfinity, c Infinity), and only then calls numeric_special_value_rule. So Sin[1.2] pays nothing new, and the rule runs before UpValues, DownValues and the builtin, for C and .m heads alike.

1. Indeterminate. A NumericFunction is a function of the numeric value of

```text
   its arguments; an argument whose value is undetermined leaves the value
   undetermined, so f[..., Indeterminate, ...] is Indeterminate. That holds
   for every non-Flat NumericFunction head (the Flat ones -- Plus, Times,
   Max, Min -- carry their own rules and are not routed here). The two
   list-valued heads, ReIm and QuotientRemainder, give a pair of them.
```

2. Infinities. Where the limit along a direction is systematic, a row of

```text
   INF_ROWS gives it for each direction class (Infinity, -Infinity,
   I Infinity, -I Infinity, ComplexInfinity, any other direction). Every
   entry is the limit of the function along the ray (an essential
   singularity -- ComplexInfinity into Sin, Exp, Erf -- or an oscillation
   without a limit is Indeterminate; a bounded oscillation of a real
   function along the real axis is Interval[{-1, 1}]). The branch of each
   inverse function follows Mathilda's own numerics (ArcSin[10.^8] =
   1.5708 - 19.11 I, so ArcSin[Infinity] = -I Infinity); the table was
   checked against them at |z| = 10^8.
   Heads that READ the direction (Abs, Re, Im, ReIm, Sign, Arg, Conjugate),
   Power with an infinite base or exponent, and the classical orthogonal /
   Bernoulli polynomials of explicit degree (whose value at infinity is the
   leading term) are rules rather than rows. 
```

## Implementation notes

**Algorithm.** `builtin_directedinfinity` (`src/infinity_rules.c`, registered in `complex_init`, `src/complex.c`) normalises the direction:

- `DirectedInfinity[]` gives `ComplexInfinity`.
- An `Indeterminate` direction gives `Indeterminate`.
- A finite numeric direction `z` (`finite_numeric`: a numeric quantity that is not itself infinite) is replaced by `Sign[z]`, which is evaluated:
  - an integer sign of `0`, `1` or `-1` gives `ComplexInfinity`, `Infinity` or `-Infinity`;
  - any other unit number `u` gives `u Infinity`.
- A `Sign` that stays unevaluated, or a symbolic direction, leaves the call alone.

So `DirectedInfinity[1 + I]` becomes `((1 + I)/Sqrt[2]) Infinity`, and `DirectedInfinity[Sqrt[2] - Pi]` becomes `-Infinity`, because `Sign` certifies the sign of the constant.

**Data structures.** There is no separate infinity type. `Infinity` is `DirectedInfinity[1]` (`FullForm` shows it), and `c Infinity` is a `Times` that the arithmetic folds back into `DirectedInfinity[c]`. The same file holds `INF_ROWS`, the per-head table of limits along each direction that every `NumericFunction` consults (for example `ArcSinh[I Infinity] = Infinity`). It also holds the pole rule, which answers an inexact argument that lands on a pole (`Cot[0.]`) with the exact call's infinity.

**Complexity / limits.** One `Sign` evaluation per call. A direction whose sign cannot be certified (a symbol, an undecidable constant) stays as `DirectedInfinity[z]`. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [Infinity](../../mathematical-constants/Infinity/), [SameQ](../../comparisons/SameQ/), [Protected](../../expression-information/Protected/)

- Source: [`src/infinity_rules.c`](https://github.com/stblake/mathilda/blob/main/src/infinity_rules.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_audit_arithmetic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_arithmetic.c)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_audit_comparisons.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_comparisons.c)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)

## Notes & additional examples

### Notes

- `DirectedInfinity[z]` is the infinite quantity in the direction of `z`. A numeric direction is replaced by its unit `Sign[z]`, so the canonical forms are `Infinity`, `-Infinity`, `ComplexInfinity` and `u Infinity` for a unit complex `u`.
- `DirectedInfinity[]` and `DirectedInfinity[0]` are `ComplexInfinity`, and `DirectedInfinity[Indeterminate]` is `Indeterminate`. A symbolic direction is kept.
- `Abs`, `Sign`, `Arg`, `Re`, `Im` and `Conjugate` act on the direction. Products multiply directions, and a reciprocal infinity is `0`.
- Attributes: `Protected`.

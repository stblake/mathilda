# Equal

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

lhs == rhs or Equal\[lhs, rhs\] tests mathematical equality. Numeric arguments decide directly (Integer / Rational exact comparison; approximate numbers agree when they differ by at most the uncertainty of the less accurate one, its last 7 bits ignored); structurally identical symbolic forms decide True; otherwise the call stays unevaluated as a symbolic equation. Equal threads over Lists pairwise; chained Equal becomes Inequality. Following IEEE 754 / ISO 60559, Indeterminate is unordered with every value including itself, so any Indeterminate argument gives False.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= {0.1 + 0.2} == {0.3}
Out[1]= True

In[2]:= {1, 2} == {1, 2, 3}
Out[2]= False

In[3]:= {x, 1} == {y, 2}
Out[3]= False
```

### Applications (3)

```mathematica
In[4]:= 2 == 2
Out[4]= True

In[5]:= 1 == 1.
Out[5]= True

In[6]:= a == b
Out[6]= a == b
```

## Options & behaviour

- An `Indeterminate` argument gives `False`, per IEEE 754 — see
  [Indeterminate and IEEE unordered comparison](#indeterminate-and-ieee-unordered-comparison).

**v0.6034.** A visible `NDArray[...]` operand compares through its nested List, as a packed list does: `NDArray[{3., 2.}] == {3., 2.}` is `True`, and arrays that differ in an element are `False`. `Unequal` likewise.

**Exact quantities (v0.6584).** Two exact numeric quantities (`22/7`, `Pi`,
`Zeta[3] - 1`, `Pi + 10^-400`) are never compared through a tolerance. Their
order comes from one of three sources:
1. **The exact difference.** `a - b` is evaluated first. A rational, or an
   exact constant with no `Plus` in it (so it cannot cancel), decides at once:
   `Pi + 10^-400 == Pi` and `Pi + Exp[-Exp[10]] == Pi` are `False`.
2. **Doubles.** Used only when neither side is a sum, because a sum's machine
   value carries no relative accuracy.
3. **MPFR, at 128 and then 1024 bits.** A difference counts as resolved only
   against the operands' *structural* magnitude, the sum of the absolute values
   of a sum's terms.

A pair still closer than that has no numeric order, and the exact zero test
decides it. An order read off doubles is confirmed by that test before
"unequal" is final, which keeps `Sqrt[5 + 2 Sqrt[6]] == Sqrt[2] + Sqrt[3]`
`True`.

Before v0.6584, `22/7 == Pi` was `True`, and so was `22/7 != Pi`. About half
the rational approximations of common constants compared equal to them.
`make check-equality` (`tools/check_equality_soundness.m`, 814 probes) now
guards all of this.

**Equal and Unequal share one pair verdict** (`equal_pair_decide` in
`src/comparisons.c`), so a pair one of them decides is decided identically by
the other.

**The tolerance is ``Internal`$EqualTolerance``** (v0.6584). It is the number of
trailing decimal digits ignored, default `Log10[2^7]` = 2.10721 (7 bits).
- It can be set or `Block`ed: ``Block[{Internal`$EqualTolerance = 0}, 1. == 1. + 2^-50]`` is `False`, and a value of 16 digits or more ignores every bit, so
  `1. == 2.` becomes `True`.
- The same rule, read at call time, governs the ordering heads, compiled
  `Equal`/`Unequal`/`Less`/… on reals (`Compile[{x, y}, x == y][1., 1. +
  2^-50]` is `True`), the numloop predicate fast path and sparse `Equal`. It is
  written in one place, `src/equal_tol.h`.

## Implementation notes

**Algorithm.** `builtin_equal` walks adjacent argument pairs. For each pair it first tests structural identity (`expr_eq`); if that fails it calls `compare_numeric`. `compare_numeric` does exact GMP comparison (`mpz_cmp`) when both sides are integer-like (so `10^30 == 10^30 + 1` is correctly False even past 2^53), exact `long double` cross-multiplied comparison when both are rational/integer, and otherwise a tolerance comparison on the doubles (relative tolerance `2^-46`) so machine reals that agree to ~14 digits compare equal. A pair compares equal → continue; a decidable non-equal pair (or two distinct "raw data" leaves, via `is_raw_data`) → return `False` immediately. If some pair is undecidable (symbolic), the whole call returns NULL (unevaluated). All-equal returns `True`. `Equal[]`/`Equal[x]` return `True`.

**Data structures.** Operates directly on the `Expr` argument array; numeric extraction goes through `get_numeric_value` (double + exact rational num/den + exactness flag) and GMP `mpz_t` for big integers.

- Numeric arguments are compared by value, so `2 == 2.0` is `True`.
- Approximate numbers are equal when they agree to within the uncertainty of
  the **less accurate** one, ignoring its last 7 bits (about 2.1 decimal
  digits). With precision `p` bits (53 for a machine real; an approximate zero
  has none) and accuracy `a = p - log2|x|` bits (a zero: its own bit
  precision), the operand of least accuracy governs and `x == y` holds iff
  `|x - y| <= 2^(k - a)`, `k = K min(p, 53)/53`, ``K = Internal`$EqualTolerance log2 10`` (7 by default). An exact operand (`1`, `Pi`,
  `Sqrt[2]`) has unlimited accuracy, so it compares at the approximate side's
  precision. Two machine reals keep the relative `2^-46` rule. Complex numbers
  compare part by part: `(-0.9999999999999998 + 2. I) == -1 + 2 I` is `True` and
  `(4.*^-16 + 2. I) == 2 I` is `False`. Machine complex numbers do so since
  v0.7416; before, a machine complex pair was compared exactly, so an FFT's
  last-bit roundoff made `==` `False`.
  `N[1 - 10^-20, 30] == 1` is `False` and `N[1 - 10^-29, 30] == 1` is `True`.
  Before this, an arbitrary-precision operand was read as a double and compared
  at the machine tolerance, so `N[1 - 1192/10^30, 30] == 1` was `True` and
  `N[1 - 1192/10^30, 30] < 1` was `False`.
  `N[x, d]` has a precision of `ceil(d log2 10)` bits (`Precision[N[1, 30]]`
  is 30.; the mantissa's 16 guard bits do not count), so the window at 1 is
  `2^(7 - 100) ~ 1.0 10^-28` at 30 digits.
- The ordering heads agree with it: inside the window `x < y` is `False` and
  `x <= y` is `True`; outside it the sign of `x - y` decides. The window holds
  beyond the double range too (`N[10^3000, 30] == N[10^3000 (1 + 10^-29), 30]`).
- The tolerance is not transitive, so a chain `a == b == c` needs **every**
  pair equal, not just neighbours: with `a = N[1, 30]`, `b = N[1 - 90/10^30, 30]`,
  `c = N[1 - 180/10^30, 30]`, `a == b` and `b == c` are `True`, `a == b == c`
  is `False`. Machine reals follow the same rule
  (`1. == 1. + 10.^-14 == 1. + 2 10.^-14` is `False`).
- An exact cancellation leaves an approximate zero as accurate as its
  operands: `N[1/34, 30] - N[1/34, 30]` has accuracy above 31 digits, not 30,
  so it is `< 10^-31`. The zero keeps that accuracy through `N[z, p]`
  (an approximate zero has no precision to lower: `N[0``80, 20]` is `0``80`),
  and a product or quotient scales it: `0``80 * 10^50` is `0``30` (known to
  within `10^-30`, so not `< 10^-40`), `0``80 / 10^35` is `0``115`.
- Two exact rationals compare exactly, whatever the size of their parts
  (v0.477): `1 == 1 + 10^-20` is `False`. It used to reach the tolerant
  machine comparison and test `True`.
- Two other exact numeric quantities (`Pi + 10^-20`, `Exp[1 + 10^-20]`,
  `Pi/3^700`) are ordered by their doubles only when those are in the normal
  double range and more than `2^-40` apart; otherwise they are read at 128 and
  then 1024 bits, and a difference above `2^(16 - p)` of the larger side
  decides. `Pi + 10^-20 == Pi` and `Exp[1 + 10^-20] == E` are `False` (they
  were `True`: both sides are the same double), `Pi/3^700 > 0` is `True` (it
  stayed unevaluated: `Pi/3^700` has no double), `Pi/3^700 == 0` is `False`.
- Closed-form numeric constants that carry no real ordering are decided by the
  exact zero-test: `I == 0` is `False`, `(1 + I) == (1 - I)` is `False`, and a
  complex radical such as `(-1 + (1/8)(-1 - I Sqrt[3])^3)/(-1 + (1/2)(-1 - I Sqrt[3]))
  == 0` is `True`. The test only fires when **both** sides are numeric
  (`NumericQ`), so a free symbol still stays symbolic (`x == 0`).
- For symbolic arguments that cannot be decided, the expression is returned
  unevaluated (`x == y`).
- A side is numericalised for the value comparison only when it is a numeric
  quantity (`NumericQ`), as in the reference (v0.6129). `N` maps into the
  arguments of an inert call, so `ff[5] == x` used to evaluate `ff[5.]` and
  fire a definition on real arguments; FeynCalc's `GA[5.]` guard printed
  `GA::noint` inside every `... == x` test. `Unequal`, `Less` and the other
  comparisons share the same fallback.
- Two associations are equal when their entries agree in order, with identical
  keys and `Equal` values: `<|a -> 1|> == <|a -> 1.|>` is `True`,
  `<|a -> 1, b -> 2|> == <|b -> 2, a -> 1|>` is `False`. `Unequal` uses the
  same test (see
  [Association atomicity](../data-structures/index.md)).
- Two Lists are compared element by element with `Equal` itself, recursively
  through nested lists, so the approximate-number tolerance applies inside them:
  `{0.1 + 0.2, 1.} == {0.3, 1.}` is `True`. Lists of different lengths are
  `False`, one decidably unequal position makes the whole comparison `False`
  (`{x, 1} == {y, 2}`), and otherwise it stays symbolic (`{x} == {y}`).
  `Unequal` uses the same test.
- `Equal` is `Orderless` for the equality test but preserves the reference's
  printed form.

**Attributes:** `Protected`.

## References

**See also:** [Pi](../../mathematical-constants/Pi/), [NumericQ](../../expression-information/NumericQ/), [N](../../arithmetic/N/), [Unequal](../../comparisons/Unequal/), [Less](../../comparisons/Less/), [Orderless](../../expression-information/Orderless/), [Plus](../../arithmetic/Plus/), [Block](../../scoping-constructs/Block/)

- Source: [`src/comparisons.c`](https://github.com/stblake/mathilda/blob/main/src/comparisons.c)
- Specification: [`docs/spec/builtins/comparisons.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/comparisons.md)
- Tests: [`tests/test_assoc_atomicity.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_atomicity.c)
- Tests: [`tests/test_audit_data_structures.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_data_structures.c)
- Tests: [`tests/test_audit_solutions_of_equations.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_solutions_of_equations.c)
- Tests: [`tests/test_comparisons.c`](https://github.com/stblake/mathilda/blob/main/tests/test_comparisons.c)

## Notes & additional examples

### Notes

Unlike `SameQ`, `Equal` (`==`) tests mathematical equality, so `1 == 1.` is `True`. When equality cannot be decided, the call stays unevaluated as a symbolic equation.

# Root

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Root[Function[t, p[t]], k]`**

Represents the k-th root of the univariate polynomial p in the variable t. k is canonical: real roots first ascending, then complex roots ordered by Re ascending, |Im| ascending, with the negative-Im member of each conjugate pair first. N\[Root\[..\]\] and N\[Root\[..\], prec\] return a numerical approximation via a companion-matrix + Sturm + Newton pipeline.

**`Root[{f, x0}]`**

Represents the real root of the (transcendental) function f, a pure function of #1, lying at the approximation x0, e.g. Root\[{-2 Sin\[#1\] + #1 &, 1.89549}\].  The root is certified simple and unique near x0 by interval Newton; N refines it to any precision. Reduce returns such objects for exp-trig-polynomial breakpoints.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= N[Root[Function[#^3 - 2 # - 5], 1], 30]
Out[1]= 2.09455148154232659148238654058
```

Real root first

```mathematica
In[2]:= N[Root[Function[#^3 + # + 1], 1], 20]
Out[2]= -0.68232780382801932737
```

Conj pair: -Im first

```mathematica
In[3]:= N[Root[Function[#^3 + # + 1], 2], 20]
Out[3]= 0.34116390191400966368 - 1.1615413999972519361*I
```

```mathematica
In[4]:= N[Root[Function[#^3 + # + 1], 3], 20]
Out[4]= 0.34116390191400966368 + 1.1615413999972519361*I
```

### Scope (1)

```mathematica
In[5]:= N[Root[{-Sin[#1] + #1/2 &, 1.8954942670339809}], 30]
Out[5]= 1.89549426703398094714403573809
```

### Applications (5)

```mathematica
In[6]:= Root[#^2 - 2 &, 1]
Out[6]= -Sqrt[2]

In[7]:= N[Root[#^2 - 2 &, 2], 40]
Out[7]= 1.414213562373095048801688724209698078570

In[8]:= N[Root[#^5 - # - 1 &, 1], 40]
Out[8]= 1.167303978261418684256045899854842180721

In[9]:= {N[Root[#^3 - 2 &, 1], 30], N[Root[#^3 - 2 &, 2], 30], N[Root[#^3 - 2 &, 3], 30]}
Out[9]= {1.25992104989487316476721060728, -0.629960524947436582383605303639 - 1.09112363597172140356007261419*I, -0.629960524947436582383605303639 + 1.09112363597172140356007261419*I}

In[10]:= {N[Root[#^4 + # + 1 &, 1], 20], N[Root[#^4 + # + 1 &, 2], 20], N[Root[#^4 + # + 1 &, 3], 20], N[Root[#^4 + # + 1 &, 4], 20]}
Out[10]= {-0.72713608449119683998 - 0.43001428832971577642*I, -0.72713608449119683998 + 0.43001428832971577642*I, 0.72713608449119683998 - 0.93409928946052943964*I, 0.72713608449119683998 + 0.93409928946052943964*I}
```

## Algorithm

root.c

```text
Mathematica-style symbolic Root and RootSum.  See root.h for the
representation contract.  Both heads are held forms — the C
```

builtins below intentionally return NULL for every input so the

```text
evaluator leaves the call exactly as the caller wrote it.  The
```

useful work happens elsewhere:

```text
  - src/deriv.c   — D[RootSum[f1, f2], x] threads through the body.
  - src/intrat.c  — NaiveLogPart constructs RootSum nodes when the
                    LRT log part has no closed-form real expression.
```

Splitting this module out of intrat.c keeps the held-symbolic machinery available to any future caller (e.g. Solve, Reduce, factorisation over algebraic extensions) that needs to name the roots of a polynomial without committing to a radical form.

## Implementation notes

**Algorithm.** `Root` is a held symbolic form. `builtin_root` unconditionally returns `NULL` — the symbol carries `ATTR_HOLDALL | ATTR_PROTECTED`, so by the time the builtin is reached the evaluator has already left the call verbatim, and there is nothing to compute. `Root[Function[t, p[t]], k]` denotes the k-th root of the univariate polynomial p in canonical ordering (real roots first ascending, then complex roots by ascending `Re`, ascending `|Im|`, negative-`Im` member of each conjugate pair first). The useful work happens in callers: `N[Root[..]]` / `N[Root[..], prec]` numericalise via a companion-matrix + Sturm + Newton pipeline (`src/root_numeric.c`); `ToRadicals` (`src/radicals.c`) converts a held `Root` of degree ≤ 4 (or a binomial of higher degree) into closed-form radicals, selecting the k-th root by matching against the numeric value; `D[RootSum[...], x]` threads through the body (`src/deriv.c`); and the rational integrator's `NaiveLogPart` fallback (`src/intrat.c`) constructs `RootSum` nodes when the logarithmic part has no closed-form real expression.

This file also implements the companion head `RootSum`. `builtin_rootsum` is *not* purely held: `rootsum_try_lagrange` recognises the post-differentiation shape `Function[a(#)/(d'(#)(x-#))]` and collapses it via the Hermite/Lagrange interpolation identity `Σ_i a(α_i)/(d'(α_i)(x-α_i)) = a(x)/d(x)` to the closed rational function `a(x)/d(x)`, using `find_x_minus_slot1`, `subst_slot1`, `D`, and `internal_together`/`internal_cancel`. `root_make_rootsum` builds the canonical `Slot[1]` form, rewriting a bound variable to `Slot[1]` throughout.

**Data structures.** `Expr*` trees only. The held form is `Root[Function[poly_in_t], k]`; `RootSum` is `RootSum[Function[poly], Function[body]]` in either `Slot[1]` or 2-arg bound-variable form.

**Attributes:** `NHoldAll`, `Protected`.

## References

**See also:** [N](../../arithmetic/N/), [PossibleZeroQ](../../expression-information/PossibleZeroQ/), [Re](../../arithmetic/Re/), [Im](../../arithmetic/Im/), [Solve](../../solutions-of-equations/Solve/), [NRoots](../../numerical-calculus/NRoots/), [RootSum](../../solutions-of-equations/RootSum/), [Integrate](../../calculus/Integrate/)

- Source: [`src/root.c`](https://github.com/stblake/mathilda/blob/main/src/root.c)
- Specification: [`docs/spec/builtins/solutions-of-equations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/solutions-of-equations.md)
- Tests: [`tests/test_adversarial_regressions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_adversarial_regressions.c)
- Tests: [`tests/test_alg_curves_riemann.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_riemann.c)
- Tests: [`tests/test_algebraicnumber.c`](https://github.com/stblake/mathilda/blob/main/tests/test_algebraicnumber.c)
- Tests: [`tests/test_algebraicnumberdenominator.c`](https://github.com/stblake/mathilda/blob/main/tests/test_algebraicnumberdenominator.c)

## Notes & additional examples

### Notes

`Root[f, k]` is the exact, held representation of the `k`-th root of a
univariate polynomial — including roots like that of `#^5 - # - 1 &`, the
classic example of a quintic with **no radical solution** (Abel–Ruffini), which
`Root` nonetheless names and evaluates to arbitrary precision. The index `k` is
canonical: real roots come first in ascending order, then complex roots ordered
by real part, magnitude of imaginary part, and finally the negative-imaginary
member of each conjugate pair. `N[Root[..], prec]` drives a companion-matrix +
Sturm + Newton pipeline to the requested precision; the `#^3 - 2 &` and
`#^4 + # + 1 &` examples recover the full set of real and complex roots in the
canonical order.

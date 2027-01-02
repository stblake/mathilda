# RootSum

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RootSum[Function[t, p[t]], Function[t, body[t]]]`**

The formal sum of body\[\\[Alpha\]\] over the roots \\[Alpha\] of p\[\\[Alpha\]\] == 0.  Held symbolic form, used by the rational integrator's NaiveLogPart fallback when the logarithmic part cannot be expressed in closed-form real elementary functions. Differentiation threads through the body Function: D\[RootSum\[f1, Function\[t, body\]\], x\] == RootSum\[f1, Function\[t, D\[body, x\]\]\].

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

The sum of the squares of the roots, found without the roots

```mathematica
In[1]:= RootSum[#^3 + # + 1 &, #^2 &]
Out[1]= -2
```

Any rational function of the root gives an exact result

```mathematica
In[2]:= RootSum[#^3 - # - 1 &, 1/(z - #) &]
Out[2]= (-1 + 3 z^2)/(-1 - z + z^3)
```

Other functions are kept as a sum over the roots

```mathematica
In[3]:= RootSum[#^3 + # + 1 &, Exp[#] &]
Out[3]= RootSum[#1^3 + #1 + 1 &, Exp[#1] &]
```

And can be evaluated numerically

```mathematica
In[4]:= N[RootSum[#^3 + # + 1 &, Exp[#] &]]
Out[4]= 1.62487
```

Integrals of rational functions are written with RootSum when the roots have no simple form

```mathematica
In[5]:= int = Integrate[1/(x^3 - x + 1), x]
Out[5]= RootSum[1 - #1 + #1^3 &, Log[x - #1]/(-1 + 3 #1^2) &]
```

Differentiating gives the integrand back

```mathematica
In[6]:= Together[D[int, x]]
Out[6]= 1/(1 - x + x^3)
```

Differentiation acts on the function inside

```mathematica
In[7]:= D[RootSum[Function[t, t^3 + t + 1], Function[t, Log[x - t]/t]], x]
Out[7]= (-1 + 3 x - x^2)/(1 + x + x^3)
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

**Algorithm.** `builtin_rootsum` brings both functions into slot form and tries three evaluations in turn; if none applies the call stays symbolic.

- `rootsum_try_lagrange` recognises `a(r)/(d'(r) (x - r))` summed over the roots of a squarefree `d`, which is `a(x)/d(x)` by Lagrange interpolation. This is the form that appears when the logarithmic part of an integral is differentiated.
- `rootsum_try_rational` handles any rational function of the root, for a squarefree polynomial of degree at most 12. It inverts the denominator modulo the polynomial, which leaves a polynomial in the root, and sums that with Newton's identities for the power sums of the roots.
- `rootsum_try_numeric` applies when the polynomial or the function contains an inexact number: the roots come from `NRoots` at the precision of the input, and the values are added.

**Data structures.** Two pure functions. `root_make_rootsum`, called by the rational integrator (`src/intrat.c`), builds them in the form with `#1`. A small table remembers pairs for which the rational method does not apply, so that repeated evaluation is cheap.

**Complexity / limits.** The roots are never computed in the exact methods. Derivatives are handled by `src/deriv.c`, which differentiates the body. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

- Manuel Bronstein, *Symbolic Integration I: Transcendental Functions*, 2nd ed. (Springer, 2005).
- Source: [`src/root.c`](https://github.com/stblake/mathilda/blob/main/src/root.c)
- Specification: [`docs/spec/builtins/solutions-of-equations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/solutions-of-equations.md)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_bertrand_integrate.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bertrand_integrate.c)
- Tests: [`tests/test_bronstein_completeness.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bronstein_completeness.c)
- Tests: [`tests/test_bronstein_params.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bronstein_params.c)

## Notes & additional examples

### Notes

`RootSum[f, form]` is the sum of `form[r]` over all roots `r` of the polynomial equation
`f[r] == 0`, real and complex. Both arguments are pure functions, or symbols with such
values.

- A rational `form` is summed exactly, for a squarefree polynomial of degree up to 12.
- Otherwise the sum stays symbolic. `N`, or any machine number in `f` or `form`, evaluates it numerically.
- `D` differentiates the function inside.
- For a polynomial of low degree the roots can be written out instead: `Total[form /@ (x /. Solve[f[x] == 0, x])]`.

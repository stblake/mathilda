# JacobiP

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`JacobiP[n, a, b, x]`**

**`JacobiP[n, a, b, 1] = Binomial[n+a, n]. Fast paths over packed arrays`**

<details>
<summary>Notes</summary>

The Jacobi polynomial P\_n^(a,b)(x), orthogonal on \[-1, 1\] with weight (1-x)^a (1+x)^b: Sum\_l (n+a+b+1)\_l (a+l+1)\_(n-l)/(l! (n-l)!) ((x-1)/2)^l = Binomial\[n+a, n\] Hypergeometric2F1\[-n, n+a+b+1, a+1, (1-x)/2\]. An integer n \>= 0 with exact a, b gives the explicit polynomial; numeric arguments evaluate by the stable three-term recurrence at machine or arbitrary precision (real or complex), a non-integer n through 2F1. and in Compile\[\]. D\[JacobiP\[n,a,b,x\],x\] = (n+a+b+1)/2 JacobiP\[n-1,a+1,b+1,x\].

</details>

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

An exact rational-coefficient polynomial

```mathematica
In[1]:= JacobiP[3, 1, 2, x]
Out[1]= 1/2 - 7/2 x - 7/2 x^2 + 21/2 x^3
```

The value at x = 1 for every degree

```mathematica
In[2]:= JacobiP[n, a, b, 1]
Out[2]= Binomial[a + n, n]
```

The case a = b = 0 is LegendreP

```mathematica
In[3]:= JacobiP[2, 0, 0, x] == LegendreP[2, x]
Out[3]= True
```

A non-integer degree, through Hypergeometric2F1

```mathematica
In[4]:= N[JacobiP[5/2, 1/3, 1/4, 1/5], 30]
Out[4]= -0.542003490572410300446179944598
```

Degree 50 over a machine-real list, by the stable recurrence

```mathematica
In[5]:= JacobiP[50, 0.5, 1.5, {-0.9, 0., 0.99}]
Out[5]= {0.461102, -0.157618, 0.936721}
```

A complex argument

```mathematica
In[6]:= JacobiP[4, 1, 2, 0.3 + 0.4 I]
Out[6]= 1.95306 - 2.723*I
```

The x-derivative shifts every parameter by one

```mathematica
In[7]:= D[JacobiP[n, a, b, x], x]
Out[7]= 1/2 (1 + a + b + n) JacobiP[-1 + n, 1 + a, 1 + b, x]
```

## Algorithm

Mathilda -- JacobiP, the Jacobi polynomial P_n^(a,b)(x).

```text
  JacobiP[n, a, b, x]
```

The polynomials are orthogonal on [-1, 1] with weight (1-x)^a (1+x)^b and satisfy (1 - x^2) y'' + (b - a - (a + b + 2) x) y' + n (n + a + b + 1) y = 0. Closed forms (DLMF 18.5.7, 15.9.1):

```text
  P_n^(a,b)(x) = Sum_{l=0}^n (n+a+b+1)_l (a+l+1)_{n-l} / (l! (n-l)!) ((x-1)/2)^l
               = Binomial[n+a, n] 2F1(-n, n+a+b+1; a+1; (1-x)/2).
```

The first is a polynomial in a and b as well as x (no division by a parameter), so it defines the polynomial for every a, b.

Evaluation is layered (mirroring LaguerreL / ChebyshevU):

```text
  exact non-negative integer degree n
    some inexact argument  ->  the forward three-term recurrence (DLMF 18.9.2)
                               at machine precision (sf_machine_jacobi_p, the
                               helper the NDArray kernel and Compile[] share)
                               or in MPFR (real, or complex via ncpx), NOT the
                               explicit polynomial: its coefficients grow like
                               4^n and cancel catastrophically near x = 1.
    exact a, b, x          ->  the explicit polynomial with exact rational
                               coefficients (an exact rational x evaluates it
                               directly by Horner's rule in (x-1)/2).
    symbolic a or b        ->  the sum form, expanded (degree <= JP_SYM_CAP).
  non-integer / complex degree, some inexact argument, or a degenerate
  recurrence (a + b a negative integer <= -2)
                           ->  Binomial[n+a, n] Hypergeometric2F1[...], built as
                               an expression so it inherits 2F1's numerics.
  special values           ->  P_0 = 1,  P_n^(a,b)(1) = Binomial[n+a, n].
  everything else          ->  stays symbolic (return NULL).
```

a = b = 0 is LegendreP; a = b = -1/2 gives ChebyshevT up to the factor Binomial[n - 1/2, n]; GegenbauerC is the a = b = lambda - 1/2 case.

Attributes: Listable, NumericFunction, Protected. The machine helper is registered as a four-argument N-ary kernel (ndkernels.c), which gives the packed / NDArray element-wise path and the Compile[] lowering. D[JacobiP[n, a, b, x], x] = (n + a + b + 1)/2 JacobiP[n-1, a+1, b+1, x] lives in calculus/deriv.c.

## Implementation notes

**Algorithm.** `builtin_jacobi_p` hands the call to `jacobi_p_eval`, which works in layers. For an exact non-negative integer degree with an inexact argument, it runs the forward three-term recurrence (DLMF 18.9.2). The recurrence runs at machine precision through `sf_machine_jacobi_p` (the helper the NDArray kernel and `Compile[]` share), or in MPFR through `jp_numeric_recurrence`. The explicit polynomial is avoided there because its coefficients grow like `4^n` and cancel near `x = 1`. For exact `a, b, x`, `jp_poly_exact` builds the polynomial with exact rational coefficients (`jp_u_coeffs` over `mpq_t`), and a rational `x` is evaluated by Horner's rule in `(x-1)/2`. A symbolic `a` or `b` takes the sum form, expanded by `jp_poly_symbolic`. A non-integer or complex degree, or a degenerate recurrence (`a + b` a negative integer `<= -2`), becomes `Binomial[n+a, n] Hypergeometric2F1[-n, n+a+b+1; a+1; (1-x)/2]` (`jp_numeric_hyp`). The special values `P_0 = 1` and `P_n(1) = Binomial[n+a, n]` are always applied.

**Data structures.** `mpq_t` coefficient arrays (`jp_mpq_array_new`), MPFR real/imaginary pairs for the arbitrary-precision recurrence, and `Expr` trees for the symbolic forms.

**Complexity / limits.** The recurrence is `O(n)`, up to a degree of 2,000,000. The exact rational polynomial is built up to degree 2000 (`JP_POLY_CAP`), and expansion with symbolic parameters is limited to degree 40 (`JP_SYM_CAP`).

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [LegendreP](../../special-functions/LegendreP/), [NDArray](../../linear-algebra/NDArray/), [List](../../lists-and-iteration/List/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/)

- NIST Digital Library of Mathematical Functions, §18.5.7, §18.9.2, §15.9.1 (Jacobi polynomials).
- Source: [`src/special_functions/jacobi_p.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/jacobi_p.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_special_roots.c`](https://github.com/stblake/mathilda/blob/main/tests/test_special_roots.c)

## Notes & additional examples

### Notes

- `JacobiP[n, a, b, x]` is Pₙ^(a,b)(x), orthogonal on [−1, 1] with weight (1 − x)^a (1 + x)^b.
- Inexact arguments with an integer degree use the three-term recurrence, not the expanded polynomial, whose coefficients cancel badly near x = 1.
- Symbolic a or b expand only up to degree 40, and exact numeric parameters up to degree 2000. Beyond those limits the call stays unevaluated.
- Attributes: `Listable`, `NumericFunction`, `Protected`. `GegenbauerC` is the special case a = b = λ − 1/2.

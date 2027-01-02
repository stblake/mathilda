# Complex

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Complex[re, im]`**

represents the complex number re + im I.

<details>
<summary>Notes</summary>

Complex is the canonical head produced by arithmetic when an Integer, Real, or Rational acquires an imaginary part. Pure-real inputs collapse to the underlying number; im == 0 unwraps to re.

</details>

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

```mathematica
In[1]:= Complex[3, 4]
Out[1]= 3 + 4*I

In[2]:= Complex[5, 0]
Out[2]= 5

In[3]:= (1 + I)^8
Out[3]= 16

In[4]:= (2 + 3 I)/(1 - I)
Out[4]= -1/2 + 5/2*I

In[5]:= N[(3 + 4 I)^(1/3), 40]
Out[5]= 1.628937145922175875214609371717504971534 + 0.5201745023045458395456941701594474678880*I
```

## Implementation notes

`builtin_complex` (`src/arithmetic.c`) is the `Complex[re, im]` constructor's auto-simplifier. It only collapses zero-imaginary cases: `Complex[r, 0]` (integer 0) returns `re` unchanged; `Complex[r, 0.0]` (real 0) returns `re`, promoting an integer real part to a `Real` so the result stays inexact. Any genuinely complex value returns `NULL`, leaving the literal `Complex[re, im]` in place as the canonical representation. Re/Im decomposition, arithmetic on complex values, and printing as `a + b I` live elsewhere (`src/complex.c`, `src/print.c`); this handler is purely the constructor normalisation step.

- An exact zero imaginary part gives `re` (`Complex[3, 0]` is `3`).
- **One number, one kind** (v0.6594). A machine Real or an exact number
  meeting a part of another kind takes the contagion `Plus`/`Times` use:
  `Complex[1.0, 2]` is `Complex[1.0, 2.0]` (it was not `SameQ` to it),
  `Complex[1.5`30, 2.]` is machine precision (it printed 30 digits while
  reporting `MachinePrecision`), and `Complex[1/2, 1.5`30]` is 30 digits.
  With a machine `0.` imaginary part, an exact real part becomes its machine
  value: `Complex[2^70, 0.]` is `1.1805916207174113*^21` (it was the exact
  BigInt), `Complex[1/3, 0.]` is `0.333333`.
- Left as they are: an exact-zero part (`Complex[0, 1.5]`; `N[I, 30]` is
  `Complex[0, 1.`30.]`), an MPFR zero part (it carries accuracy, not
  precision), two MPFR parts of different widths, and `Complex[x_MPFR, 0.]`
  (special-function kernels build these with deliberate guard widths).

**Attributes:** `Protected`.

## References

**See also:** [Plus](../../arithmetic/Plus/), [Times](../../arithmetic/Times/), [SameQ](../../comparisons/SameQ/), [MachinePrecision](../../mathematical-constants/MachinePrecision/)

- Source: [`src/arithmetic.c`](https://github.com/stblake/mathilda/blob/main/src/arithmetic.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_airyai.c`](https://github.com/stblake/mathilda/blob/main/tests/test_airyai.c)
- Tests: [`tests/test_audit_algebra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_algebra.c)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)

## Notes & additional examples

### Notes

`Complex[re, im]` is the canonical head for `re + im I`; a zero imaginary part collapses back to the underlying real number.

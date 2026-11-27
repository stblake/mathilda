# Precision

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Precision[x]`**

Returns the number of decimal digits of precision in x. Exact numbers return Infinity; machine-precision reals return the symbol MachinePrecision; MPFR values return their declared precision in decimal digits. For a list, matrix or any compound expression, the minimum precision of its numbers (one scalar).

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

```mathematica
In[1]:= Precision[N[Pi, 30]]
Out[1]= 30.0

In[2]:= Precision[1]
Out[2]= Infinity

In[3]:= Precision[1.5]
Out[3]= MachinePrecision

In[4]:= Precision[N[Pi, 50] + N[E, 30]]
Out[4]= 30.0

In[5]:= Precision[N[Sqrt[2], 100]^2]
Out[5]= 100.0
```

## Implementation notes

`builtin_precision` (1-arg) delegates to the recursive `precision_of`. Exact quantities — `EXPR_INTEGER`, `EXPR_BIGINT`, exact `Rational`, exact numeric symbols — return `Infinity`. `EXPR_REAL` returns the symbol `MachinePrecision`. `EXPR_MPFR` returns its decimal precision computed from the stored bit precision (`mpfr_get_prec / log2(10)`) as an `EXPR_REAL`. For composite expressions, `Complex[re, im]` and general function heads take the minimum precision across parts via `precision_min` (which treats `MachinePrecision` as the constant `NUMERIC_MACHINE_PRECISION_DIGITS ≈ 15.95` when comparing against explicit MPFR digit counts). This follows the rule that an expression is only as precise as its least-precise inexact part; the precision-tracking unit conversion (`LOG2_10`) is shared with `numeric.c`.

**Attributes:** `Protected`.

## References

- Source: [`src/precision.c`](https://github.com/stblake/mathilda/blob/main/src/precision.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_appell.c`](https://github.com/stblake/mathilda/blob/main/tests/test_appell.c)
- Tests: [`tests/test_audit_arithmetic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_arithmetic.c)
- Tests: [`tests/test_audit_linear_algebra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_linear_algebra.c)
- Tests: [`tests/test_audit_machine_learning.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_machine_learning.c)

## Notes & additional examples

### Notes

`Precision` gives the number of significant decimal digits in a number. Exact quantities (integers, rationals, symbols) have `Infinity` precision, machine-precision reals report `MachinePrecision`, and arbitrary-precision reals report their actual digit count.

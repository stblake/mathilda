# Cot

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Cot[z]`**

gives the cotangent of z. Equivalent to Cos\[z\] / Sin\[z\].

<details>
<summary>Notes</summary>

Cot is Listable. Singularities at z = k Pi yield ComplexInfinity.

</details>

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

```mathematica
In[1]:= Cot[Pi/4]
Out[1]= 1

In[2]:= Cot[Pi/12]
Out[2]= 2 + Sqrt[3]

In[3]:= N[Cot[1], 40]
Out[3]= 0.6420926159343307030064199865942656202303

In[4]:= Series[Cot[x], {x, 0, 5}]
Out[4]= 1/x - 1/3 x - 1/45 x^3 - 2/945 x^5 + O[x]^6

In[5]:= Cot[I]
Out[5]= -I Coth[1]
```

## Implementation notes

**Algorithm.** `builtin_cot` (`src/trig.c`) runs the same cascade as the other trig heads. (1) `strip_inverse_call` folds `Cot[ArcCot[x]] -> x`. (2) `try_simp_forward_of_inverse` handles `Cot[ArcTan[x]] -> 1/x`. (3) `odd_fold` uses oddness `Cot[-x] -> -Cot[x]`. (4) `trig_i_fold` rewrites `Cot[I y] -> -I Coth[y]`. (5) `Cot[0] -> ComplexInfinity`. (6) For a rational multiple of Pi (via `extract_pi_multiplier`), `exact_cot` reduces n/d mod π into `[0, π/2]` with sign tracking and returns the table value (denominators 1,2,3,4,5,6,10,12; `ComplexInfinity` at multiples of π). (7) Numeric fallback: MPFR via `mpfr_cot`/`mpfr_complex_cot`, else `get_approx` + `1/ctan(c)`. Otherwise `NULL`.

**Data structures.** `Expr*` trees built with the `make_*` helpers; Pi multiples carried as `int64_t n, d`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- Source: [`src/trig.c`](https://github.com/stblake/mathilda/blob/main/src/trig.c)
- Specification: [`docs/spec/builtins/elementary-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/elementary-functions.md)
- Tests: [`tests/test_adversarial_regressions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_adversarial_regressions.c)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_audit_elementary_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_elementary_functions.c)
- Tests: [`tests/test_bronstein_hypertangent.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bronstein_hypertangent.c)

## Notes & additional examples

### Notes

`Cot[z]` is equivalent to `Cos[z]/Sin[z]`. Singularities at `z = k Pi` yield `ComplexInfinity`. `Cot` is Listable. The Laurent series at the origin exposes the Bernoulli-number coefficients, and imaginary arguments fold onto the hyperbolic cotangent.

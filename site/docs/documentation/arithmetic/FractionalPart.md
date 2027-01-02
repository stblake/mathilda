# FractionalPart

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FractionalPart[x]`**

gives the fractional part x - IntegerPart\[x\], carrying the sign of x, so that FractionalPart\[2.7\] is 0.7 and FractionalPart\[-2.7\] is -0.7.

<details>
<summary>Notes</summary>

FractionalPart is Listable and preserves the precision of x. Exact inputs stay exact; symbolic inputs stay unevaluated.

</details>

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

```mathematica
In[1]:= FractionalPart[2.7]
Out[1]= 0.7

In[2]:= FractionalPart[-2.7]
Out[2]= -0.7

In[3]:= FractionalPart[7/2]
Out[3]= 1/2

In[4]:= IntegerPart[-2.7] + FractionalPart[-2.7]
Out[4]= -2.7
```

An exact constant gives an exact answer

```mathematica
In[5]:= FractionalPart[Pi]
Out[5]= -3 + Pi
```

Digits of Sqrt[2] from the 21st decimal on, with no loss of accuracy

```mathematica
In[6]:= N[FractionalPart[10^20 Sqrt[2]], 10]
Out[6]= 0.1688724210
```

Threads over lists; an integer gives 0

```mathematica
In[7]:= FractionalPart[{1.5, -1/4, 3}]
Out[7]= {0.5, -1/4, 0}
```

A complex number is treated part by part

```mathematica
In[8]:= FractionalPart[3.5 - 2.25 I]
Out[8]= 0.5 - 0.25*I
```

Mod[x, 1] is never negative, unlike FractionalPart

```mathematica
In[9]:= {FractionalPart[-27/10], Mod[-27/10, 1]}
Out[9]= {-7/10, 3/10}
```

## Implementation notes

`builtin_fractionalpart` computes `x - IntegerPart[x]` through the shared `do_piecewise(res, OP_FRACPART, ...)` kernel, keeping the sign of `x` and the precision of the input: `EXPR_REAL` returns `v - trunc(v)`, `EXPR_MPFR` subtracts `mpfr_trunc` at full precision, and exact rationals return an exact `Rational`. Registered `PROTECTED | NUMERICFUNCTION | LISTABLE`; a quantity with no monotone reduction (e.g. `FractionalPart[10^7 3^(2/3)]`) is left symbolic.

**Complexity / limits.** Constant work for machine numbers and time linear in the digits for big integers, rationals and arbitrary-precision numbers.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- Source: [`src/piecewise.c`](https://github.com/stblake/mathilda/blob/main/src/piecewise.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_compile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile.c)
- Tests: [`tests/test_compile_coverage.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_coverage.c)
- Tests: [`tests/test_compiledfunction.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compiledfunction.c)

## Notes & additional examples

### Notes

`FractionalPart[x]` is `x - IntegerPart[x]`, so it carries the **sign of `x`**:
`FractionalPart[-2.7] = -0.7`, not `0.3`. It preserves the input's precision and
keeps exact inputs exact (`FractionalPart[7/2] = 1/2`). `FractionalPart` is
`Listable`, and reconstructs the number with `IntegerPart`.

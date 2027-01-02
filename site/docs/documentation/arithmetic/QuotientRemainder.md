# QuotientRemainder

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`QuotientRemainder[m, n]`**

gives the pair {Quotient\[m, n\], Mod\[m, n\]}, so the quotient is floored and the remainder carries the sign of n.

<details>
<summary>Notes</summary>

QuotientRemainder is Listable; non-numeric arguments are left unevaluated.

</details>

## Examples (13)

Every input below was run against the current Mathilda build and its output recorded.

### Worked examples (4)

```mathematica
In[1]:= Mod[3 + 4 I, 2]
Out[1]= -1

In[2]:= Mod[7, 3 + I, 1/2]
Out[2]= I

In[3]:= Mod[Pi, 1]
Out[3]= -3 + Pi

In[4]:= Mod[-3, Infinity]
Out[4]= -3
```

### Applications (9)

```mathematica
In[5]:= QuotientRemainder[17, 5]
Out[5]= {3, 2}

In[6]:= QuotientRemainder[-17, 5]
Out[6]= {-4, 3}

In[7]:= QuotientRemainder[17, -5]
Out[7]= {-4, -3}
```

Rational numbers: an integer quotient and an exact remainder

```mathematica
In[8]:= QuotientRemainder[7/2, 2/3]
Out[8]= {5, 1/6}
```

Exact constants

```mathematica
In[9]:= QuotientRemainder[10, Pi]
Out[9]= {3, 10 - 3 Pi}
```

Machine numbers

```mathematica
In[10]:= QuotientRemainder[7.5, 2]
Out[10]= {3, 1.5}
```

Threads over lists, one pair for each element

```mathematica
In[11]:= QuotientRemainder[{10, 11, 12}, 4]
Out[11]= {{2, 2}, {2, 3}, {3, 0}}
```

Gaussian integers: the quotient is rounded to the nearest one

```mathematica
In[12]:= QuotientRemainder[7 + 3 I, 2]
Out[12]= {4 + 2*I, -1 - I}
```

The remainders are the binary digits of 13, last digit first

```mathematica
In[13]:= NestWhileList[QuotientRemainder[#[[1]], 2] &, QuotientRemainder[13, 2], #[[1]] > 0 &][[All, 2]]
Out[13]= {1, 0, 1, 1}
```

## Implementation notes

**Algorithm.** `builtin_quotientremainder` builds `Quotient[m, n]` and `Mod[m, n]` and calls their C functions `builtin_quotient` and `builtin_mod` directly, returning `{quotient, remainder}`. Both use the same rounding, so `n q + r` is always `m`: for real arguments the quotient is the floor of `m/n` and the remainder has the sign of `n`; for Gaussian integers the quotient is rounded to the nearest Gaussian integer. Integers of any size, rationals, machine numbers and exact constants such as `Pi` are accepted.

**Complexity / limits.** One division for each of the two parts. A zero divisor gives `QuotientRemainder::divz` and the call stays unevaluated. It also stays unevaluated when either part does, as with a symbolic argument. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Mod](../../arithmetic/Mod/), [Quotient](../../arithmetic/Quotient/), [Floor](../../arithmetic/Floor/), [I](../../mathematical-constants/I/), [Compile](../../control-flow/Compile/), [Plus](../../arithmetic/Plus/), [Times](../../arithmetic/Times/), [Power](../../arithmetic/Power/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_audit_arithmetic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_arithmetic.c)
- Tests: [`tests/test_core.c`](https://github.com/stblake/mathilda/blob/main/tests/test_core.c)
- Tests: [`tests/test_eval.c`](https://github.com/stblake/mathilda/blob/main/tests/test_eval.c)
- Tests: [`tests/test_expr_sharing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_expr_sharing.c)

## Notes & additional examples

### Notes

`QuotientRemainder[m, n]` returns the quotient and remainder together as
`{Quotient[m, n], Mod[m, n]}`. Because the quotient is floored and the remainder
takes the sign of the divisor `n`, the two always reconstruct the dividend:
`n q + r == m`. So `QuotientRemainder[-17, 5] = {-4, 3}` (a non-negative
remainder) while `QuotientRemainder[17, -5] = {-4, -3}` (a non-positive one).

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

## Examples (7)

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

### Applications (3)

```mathematica
In[5]:= QuotientRemainder[17, 5]
Out[5]= {3, 2}

In[6]:= QuotientRemainder[-17, 5]
Out[6]= {-4, 3}

In[7]:= QuotientRemainder[17, -5]
Out[7]= {-4, -3}
```

## Implementation notes

`builtin_quotientremainder` returns the pair `{Quotient[m, n], Mod[m, n]}`, sharing the floored-division and Gaussian-integer conventions of its two components, so the remainder always carries the sign of the divisor. Registered `PROTECTED | NUMERICFUNCTION | LISTABLE`; non-numeric arguments are left unevaluated.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Mod](../../arithmetic/Mod/), [Quotient](../../arithmetic/Quotient/), [Floor](../../arithmetic/Floor/), [I](../../mathematical-constants/I/), [Compile](../../control-flow/Compile/), [Union](../../structural-manipulation/Union/), [Tally](../../data-structures/Tally/), [DeleteDuplicates](../../data-structures/DeleteDuplicates/)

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

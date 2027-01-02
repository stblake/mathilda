# OddQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`OddQ[n]`**

gives True if n is an odd integer (Integer or BigInt), False otherwise.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

An odd integer

```mathematica
In[1]:= OddQ[7]
Out[1]= True
```

An even one

```mathematica
In[2]:= OddQ[4]
Out[2]= False
```

The sign does not matter

```mathematica
In[3]:= OddQ[-3]
Out[3]= True
```

Integers of any size

```mathematica
In[4]:= OddQ[3^50]
Out[4]= True
```

An approximate number is not an integer

```mathematica
In[5]:= OddQ[7.]
Out[5]= False
```

A symbol is neither

```mathematica
In[6]:= {OddQ[k], EvenQ[k]}
Out[6]= {False, False}
```

Odd entries in a row of Pascal's triangle

```mathematica
In[7]:= Count[Table[Binomial[12, k], {k, 0, 12}], _?OddQ]
Out[7]= 4
```

Only squares have an odd number of divisors

```mathematica
In[8]:= Select[Range[60], OddQ[DivisorSigma[0, #]] &]
Out[8]= {1, 4, 9, 16, 25, 36, 49}
```

Binary powering

```mathematica
In[9]:= power[b_, 0] := 1; power[b_, e_?OddQ] := b power[b, e - 1]; power[b_, e_] := power[b^2, e/2]; power[3, 13]
Out[9]= 1594323
```

## Implementation notes

**Algorithm.** `builtin_oddq` is the counterpart of `builtin_evenq`. A 64-bit integer is odd
if its remainder modulo 2 is not zero; the comparison is with zero and not with 1, because in
C the remainder of a negative odd number is -1. A big integer is tested with GMP's
`mpz_odd_p`, which reads the lowest bit. Every other argument gives `False`.

**Complexity / limits.** Constant time. A call without exactly one argument stays unevaluated.
Gaussian integers are not accepted, and assumptions are not consulted: the test reads the
stored value only, so `2 n + 1` with a symbolic `n` gives `False`.

**Attributes:** `Protected`.

## References

**See also:** [EvenQ](../../expression-information/EvenQ/), [True](../../control-flow/True/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_autocompile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_autocompile.c)

## Notes & additional examples

### Notes

`OddQ[expr]` gives `True` if `expr` is an explicit odd integer and `False` for everything else,
including symbols and approximate numbers. It is not the negation of `EvenQ`: both give
`False` for anything that is not an integer.

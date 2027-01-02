# CompositeQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`CompositeQ[n]`**

gives True if n is a composite integer (|n| \> 1 and not prime), and False otherwise. Listable.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

91 is 7*13

```mathematica
In[1]:= CompositeQ[91]
Out[1]= True
```

A prime

```mathematica
In[2]:= CompositeQ[97]
Out[2]= False
```

Neither prime nor composite

```mathematica
In[3]:= {CompositeQ[0], CompositeQ[1]}
Out[3]= {False, False}
```

```mathematica
In[4]:= Select[Range[30], CompositeQ]
Out[4]= {4, 6, 8, 9, 10, 12, 14, 15, 16, 18, 20, 21, 22, 24, 25, 26, 27, 28, 30}
```

Threads over lists

```mathematica
In[5]:= CompositeQ[{4, 5, 6, 7}]
Out[5]= {True, False, True, False}
```

Decided without finding the factors

```mathematica
In[6]:= CompositeQ[2^67 - 1]
Out[6]= True
```

The sign does not matter

```mathematica
In[7]:= CompositeQ[-4]
Out[7]= True
```

False for anything that is not an exact integer

```mathematica
In[8]:= {CompositeQ[4.], CompositeQ[x]}
Out[8]= {False, False}
```

```mathematica
In[9]:= Count[Range[1000], _?CompositeQ] == 1000 - PrimePi[1000] - 1
Out[9]= True
```

Fermat numbers are prime up to n = 4

```mathematica
In[10]:= Table[CompositeQ[2^2^n + 1], {n, 0, 6}]
Out[10]= {False, False, False, False, False, True, True}
```

First failure of a famous prime formula

```mathematica
In[11]:= SelectFirst[Range[100], CompositeQ[#^2 + # + 41] &]
Out[11]= 40
```

## Implementation notes

**Algorithm.** `builtin_compositeq` first checks that the argument is an integer, of either the 64-bit or the GMP kind; anything else returns `False`. It returns `False` for -1, 0 and 1 as well. For the rest it evaluates `PrimeQ[n]` and returns the opposite answer. The primality test, and so the reliability and the speed, are those of `PrimeQ`; no factor of `n` is looked for. `PrimeQ` treats `-p` as prime, so the sign of `n` has no effect here either.

**Data structures.** None beyond the argument: the size check uses one temporary GMP integer.

**Complexity / limits.** One primality test. The cost grows with the number of digits of `n`, not with the size of its factors, so large composite numbers are recognised much faster than they can be factored. The result is always `True` or `False`, except in the case where `PrimeQ` itself gives neither, when the call stays unevaluated. Attributes: `Listable`, `Protected`, so a list gives a list of answers.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [True](../../control-flow/True/), [PrimeQ](../../number-theory/PrimeQ/), [False](../../control-flow/False/), [Listable](../../expression-information/Listable/), [Protected](../../expression-information/Protected/)

- Source: [`src/numbertheory/combinatorial.c`](https://github.com/stblake/mathilda/blob/main/src/numbertheory/combinatorial.c)
- Specification: [`docs/spec/builtins/number-theory.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/number-theory.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

- `CompositeQ[n]` is `True` when `n` is an integer with `|n| > 1` that is not prime. Every other expression gives `False`, so a symbol gives `False` rather than staying symbolic.
- `CompositeQ` is not the negation of `PrimeQ`: both are `False` at 0, 1 and -1.
- Only ordinary integers are tested; a Gaussian integer with a nonzero imaginary part gives `False`.
- See also `PrimeQ`, `PrimeOmega`, `FactorInteger`.

# EvenQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`EvenQ[n]`**

gives True if n is an even integer (Integer or BigInt), False otherwise.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

An even integer

```mathematica
In[1]:= EvenQ[4]
Out[1]= True
```

An odd one

```mathematica
In[2]:= EvenQ[7]
Out[2]= False
```

Test each element of a list

```mathematica
In[3]:= Map[EvenQ, {0, -2, 3}]
Out[3]= {True, True, False}
```

Integers of any size

```mathematica
In[4]:= EvenQ[2^100]
Out[4]= True
```

An approximate number is not an integer

```mathematica
In[5]:= EvenQ[4.]
Out[5]= False
```

A symbolic expression is not an explicit integer, so False

```mathematica
In[6]:= EvenQ[2 n]
Out[6]= False
```

The even Fibonacci numbers

```mathematica
In[7]:= Select[Table[Fibonacci[k], {k, 1, 15}], EvenQ]
Out[7]= {2, 8, 34, 144, 610}
```

A rule that depends on parity

```mathematica
In[8]:= collatz[n_] := If[EvenQ[n], n/2, 3 n + 1]; NestWhileList[collatz, 6, # > 1 &]
Out[8]= {6, 3, 10, 5, 16, 8, 4, 2, 1}
```

Split a list by parity

```mathematica
In[9]:= GroupBy[Range[6], EvenQ]
Out[9]= <|False -> {1, 3, 5}, True -> {2, 4, 6}|>
```

## Implementation notes

**Algorithm.** `builtin_evenq` tests the type of its evaluated argument. For a 64-bit integer
it checks the remainder modulo 2. For a big integer it calls GMP's `mpz_even_p`, which reads
the lowest bit. Any other argument, such as a real number, a fraction or a symbol, gives
`False`, so the function always decides for one argument.

**Complexity / limits.** Constant time, whatever the size of the integer. Another number of
arguments leaves the call unevaluated. Gaussian integers give `False`. There is no `Modulus`
or similar option. Assumptions are not consulted: the test reads the stored value only, so a
product such as `2 n` is not recognised as even.

**Attributes:** `Protected`.

## References

**See also:** [OddQ](../../expression-information/OddQ/), [True](../../control-flow/True/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_autocompile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_autocompile.c)
- Tests: [`tests/test_backtrack.c`](https://github.com/stblake/mathilda/blob/main/tests/test_backtrack.c)

## Notes & additional examples

### Notes

`EvenQ[expr]` gives `True` if `expr` is an explicit even integer and `False` for everything
else. `EvenQ[x]` being `False` therefore does not mean that `OddQ[x]` is `True`: for a symbol
both are `False`.

# KroneckerSymbol

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`KroneckerSymbol[n, m]`**

gives the Kronecker symbol (n/m): the Jacobi symbol extended to every integer m (even, negative or 0) and every integer n. Returns -1, 0 or 1. Listable; packed and NDArray arguments run on an int64 kernel, and it compiles. Same values as JacobiSymbol.

## Examples (14)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= KroneckerSymbol[3, 8]
Out[1]= -1

In[2]:= KroneckerSymbol[-5, -12]
Out[2]= -1
```

### Applications (12)

2 is a square mod 7, since 3^2 = 9

```mathematica
In[3]:= KroneckerSymbol[2, 7]
Out[3]= 1
```

0 for a multiple, 1 for a square, -1 otherwise

```mathematica
In[4]:= Table[KroneckerSymbol[a, 7], {a, 0, 6}]
Out[4]= {0, 1, 1, -1, 1, -1, -1}
```

The squares mod 7

```mathematica
In[5]:= Union[Mod[Range[6]^2, 7]]
Out[5]= {1, 2, 4}
```

The second argument may be even

```mathematica
In[6]:= KroneckerSymbol[5, {2, 3, 4, 6}]
Out[6]= {-1, -1, 1, 1}
```

Or negative

```mathematica
In[7]:= KroneckerSymbol[-3, -5]
Out[7]= 1
```

At 2 it depends on a mod 8

```mathematica
In[8]:= Table[KroneckerSymbol[a, 2], {a, 1, 8}]
Out[8]= {1, 0, -1, 0, -1, 0, 1, 0}
```

At 0 it is 1 only for 1 and -1

```mathematica
In[9]:= {KroneckerSymbol[1, 0], KroneckerSymbol[2, 0]}
Out[9]= {1, 0}
```

Quadratic reciprocity, as 101 is 1 mod 4

```mathematica
In[10]:= With[{p = 101, q = 103}, KroneckerSymbol[p, q] == KroneckerSymbol[q, p]]
Out[10]= True
```

Zero by the criterion of Euler

```mathematica
In[11]:= Mod[3^((101 - 1)/2) - KroneckerSymbol[3, 101], 101]
Out[11]= 0
```

Odd primes that are a sum of two squares

```mathematica
In[12]:= Select[Prime[Range[12]], KroneckerSymbol[-4, #] == 1 &]
Out[12]= {5, 13, 17, 29, 37}
```

```mathematica
In[13]:= KroneckerSymbol[10^40 + 1, 10^30 + 57]
Out[13]= -1
```

A symbolic argument stays as it is

```mathematica
In[14]:= KroneckerSymbol[a, 7]
Out[14]= KroneckerSymbol[a, 7]
```

## Implementation notes

**Algorithm.** `builtin_kroneckersymbol` and `builtin_jacobisymbol` both call `kronecker_impl`, so the two functions agree for every pair of integers. Two 64-bit integers go to `ndint_kronecker_i64` in `src/ndinteger.c`. It removes the factors of 2 from the second argument, with a sign that depends on the first argument modulo 8, and accounts for two negative arguments. Then it reduces as the Euclidean algorithm does: strip factors of 2, swap the arguments with the sign of quadratic reciprocity, and take the remainder. If the final gcd is 1 the accumulated sign is the answer, otherwise the answer is 0. When either argument is larger, GMP's `mpz_kronecker` is used.

Neither argument is factored.

**Data structures.** A few machine words, or two GMP integers. The 64-bit routine is also the element kernel for packed arrays and the instruction used by `Compile[]`.

**Complexity / limits.** As many steps as the Euclidean algorithm, so numbers of thousands of digits are practical. Arguments that are not integers leave the call unevaluated; the wrong number of arguments gives `KroneckerSymbol::argr` or `KroneckerSymbol::argrx`. Attributes: `Listable`, `Protected`.

- `Protected`, `Listable`.
- It is the same function as `JacobiSymbol`, which already computes the full
  Kronecker symbol, and shares its code:
  - the int64 helper;
  - the packed and `NDArray` kernel (`AWARE`, `INT64_OK`);
  - `Compile`'s `OP_JACOBI_I`;
  - GMP `mpz_kronecker` for BigInts.
- Non-integer and symbolic arguments stay unevaluated without a message.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Listable](../../expression-information/Listable/), [JacobiSymbol](../../number-theory/JacobiSymbol/), [NDArray](../../linear-algebra/NDArray/), [Compile](../../control-flow/Compile/)

- H. Cohen, *A Course in Computational Algebraic Number Theory* (Springer, 1993), algorithm 1.4.10.
- Source: [`src/numbertheory/jacobisymbol.c`](https://github.com/stblake/mathilda/blob/main/src/numbertheory/jacobisymbol.c)
- Specification: [`docs/spec/builtins/number-theory.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/number-theory.md)
- Tests: [`tests/test_crypto_heads.c`](https://github.com/stblake/mathilda/blob/main/tests/test_crypto_heads.c)

## Notes & additional examples

### Notes

- For an odd prime `p`, `KroneckerSymbol[a, p]` is 1 when `a` is a nonzero square modulo `p`, -1 when it is not a square, and 0 when `p` divides `a`. It extends to all integers by multiplicativity.
- For a composite second argument the value 1 does not mean that `a` is a square.
- `JacobiSymbol` is computed by the same code and gives the same values on all integers.
- See also `JacobiSymbol`, `PowerMod`, `MoebiusMu`.

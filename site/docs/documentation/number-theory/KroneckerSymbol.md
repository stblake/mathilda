# KroneckerSymbol

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`KroneckerSymbol[n, m]`**

gives the Kronecker symbol (n/m): the Jacobi symbol extended to every integer m (even, negative or 0) and every integer n. Returns -1, 0 or 1. Listable; packed and NDArray arguments run on an int64 kernel, and it compiles. Same values as JacobiSymbol.

## Examples (2)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= KroneckerSymbol[3, 8]
Out[1]= -1

In[2]:= KroneckerSymbol[-5, -12]
Out[2]= -1
```

## Implementation notes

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

**See also:** [JacobiSymbol](../../number-theory/JacobiSymbol/), [NDArray](../../linear-algebra/NDArray/), [Compile](../../control-flow/Compile/)

- Source: [`src/info.c`](https://github.com/stblake/mathilda/blob/main/src/info.c)
- Specification: [`docs/spec/builtins/number-theory.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/number-theory.md)
- Tests: [`tests/test_crypto_heads.c`](https://github.com/stblake/mathilda/blob/main/tests/test_crypto_heads.c)

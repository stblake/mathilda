# Mod

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Mod[m, n]`**

the remainder of m on division by n, carrying the sign of n (a floored modulus: Mod\[-17, 5\] is 3).

**`Mod[m, n, d]`**

the representative congruent to m modulo n with d \<= r \< d + n. Exact for integers and rationals of any size; Real / MPFR at the input precision; other exact numerics too (Mod\[Pi, 1\] is Pi - 3). Complex and Gaussian arguments use the nearest quotient, m - n Round\[(m - d)/n\] (Mod\[3 + 4 I, 2\] is -1). Mod\[m, 0\] is Indeterminate (Mod::indet); an infinite m is Indeterminate. Listable, NumericFunction; packed and Compile fast paths.

## Examples (8)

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

### Applications (4)

```mathematica
In[5]:= Mod[-17, 5]
Out[5]= 3

In[6]:= Mod[17, -5]
Out[6]= -3

In[7]:= Mod[2^100, 7]
Out[7]= 2

In[8]:= Mod[10, 3, 1]
Out[8]= 1
```

## Implementation notes

`builtin_mod` handles the two- and three-argument forms. For Integer and BigInt operands it reduces with GMP's `mpz_fdiv_r` — a *floored* remainder, so the result carries the sign of the divisor `n`; a rational path computes `m - n*Floor[m/n]` exactly in `mpq`; MPFR operands compute `m - n*floor(m/n)` at the larger of the two input precisions; and a machine-`double` fallback covers mixed Integer/Real arguments. The three-argument `Mod[m, n, d]` reduces `m - d` and adds `d` back, landing the representative in the half-open range `[d, d+n)`. `Mod` is registered `PROTECTED | NUMERICFUNCTION | LISTABLE` and runs element-wise on a packed machine buffer. Non-numeric arguments return NULL (left symbolic).

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Quotient](../../arithmetic/Quotient/), [QuotientRemainder](../../arithmetic/QuotientRemainder/), [Floor](../../arithmetic/Floor/), [I](../../mathematical-constants/I/), [Compile](../../control-flow/Compile/), [Union](../../structural-manipulation/Union/), [Tally](../../data-structures/Tally/), [DeleteDuplicates](../../data-structures/DeleteDuplicates/)

- Knuth, "The Art of Computer Programming, Vol. 2: Seminumerical Algorithms", on the division algorithm and modular reduction.
- von zur Gathen & Gerhard, "Modern Computer Algebra", on residues and modular arithmetic.
- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_assoc_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_forms.c)
- Tests: [`tests/test_assoc_ops.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_ops.c)
- Tests: [`tests/test_assoc_read.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_read.c)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)

## Notes & additional examples

### Notes

`Mod[m, n]` returns a residue that takes the sign of the divisor `n`, so
`Mod[-17, 5] = 3` (non-negative) while `Mod[17, -5] = -3` (non-positive). This is
the mathematician's floored modulus, not C's truncated `%`. Reduction is exact on
bigints, so `Mod[2^100, 7] = 2` without overflow. The three-argument form
`Mod[m, n, d]` returns the representative in the offset range `[d, d+n)`, e.g.
`Mod[10, 3, 1] = 1`.

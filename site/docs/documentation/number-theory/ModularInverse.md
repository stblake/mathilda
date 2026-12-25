# ModularInverse

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ModularInverse[k, n]`**

gives the modular inverse of k modulo n: the r with k r == 1 (mod n), in \[0, n) for n \> 0 and in (n, 0\] for n \< 0. Ordinary or Gaussian integers of any size. ModularInverse::ninv when gcd(k, n) != 1, ::intnz for n == 0, ::minv for any other argument (it is not Listable).

## Examples (2)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= ModularInverse[3, 7]
Out[1]= 5

In[2]:= ModularInverse[2^100 + 1, 2^127 - 1]
Out[2]= 97318107564865470132229292132058043245
```

## Implementation notes

- `Protected`. Not `Listable`, as in the reference.
- **Range of the result.**
  - It lies in `[0, n)` for `n > 0` and in `(n, 0]` for `n < 0`, so
    `ModularInverse[3, -7]` is `-2`.
  - `|n| = 1` gives `0`.
- **Gaussian integers** are inverted over Z[i], giving the same residue as
  `PowerMod[k, -1, n]`. `ModularInverse[3, 2 + 5 I]` is `-2 - I`.
- **How it computes.** A machine pair uses an int64 extended Euclid
  (`ndint_modinv_i64`), and BigInts use `mpz_invert`.
- **Compile.** `Compile` lowers it (`OP_MODINV_I`). A pair with no inverse
  bails to the interpreter, which issues the message.
- **Messages.** Each leaves the call unevaluated:
  - `ModularInverse::ninv` when `gcd(k, n) ≠ 1`;
  - `::intnz` for `n = 0`;
  - `::minv` for any argument that is not an ordinary or Gaussian integer,
    including a list.

**Attributes:** `Protected`.

## References

**See also:** [Compile](../../control-flow/Compile/)

- Source: [`src/info.c`](https://github.com/stblake/mathilda/blob/main/src/info.c)
- Specification: [`docs/spec/builtins/number-theory.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/number-theory.md)
- Tests: [`tests/test_crypto_heads.c`](https://github.com/stblake/mathilda/blob/main/tests/test_crypto_heads.c)

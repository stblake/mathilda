# ModularInverse

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ModularInverse[k, n]`**

gives the modular inverse of k modulo n: the r with k r == 1 (mod n), in \[0, n) for n \> 0 and in (n, 0\] for n \< 0. Ordinary or Gaussian integers of any size. ModularInverse::ninv when gcd(k, n) != 1, ::intnz for n == 0, ::minv for any other argument (it is not Listable).

## Examples (14)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= ModularInverse[3, 7]
Out[1]= 5

In[2]:= ModularInverse[2^100 + 1, 2^127 - 1]
Out[2]= 97318107564865470132229292132058043245
```

### Applications (12)

3*4 = 12, which is 1 mod 11

```mathematica
In[3]:= ModularInverse[3, 11]
Out[3]= 4
```

```mathematica
In[4]:= Mod[3 ModularInverse[3, 11], 11]
Out[4]= 1

In[5]:= ModularInverse[3, 11] == PowerMod[3, -1, 11]
Out[5]= True

In[6]:= Table[ModularInverse[a, 7], {a, 1, 6}]
Out[6]= {1, 4, 5, 2, 3, 6}
```

A negative number

```mathematica
In[7]:= ModularInverse[-3, 11]
Out[7]= 7
```

A negative modulus gives a residue of that sign

```mathematica
In[8]:= ModularInverse[3, -11]
Out[8]= -7
```

4 and 6 have a common factor, so there is no inverse and the call stays as it is

```mathematica
In[9]:= Quiet[ModularInverse[4, 6]]
Out[9]= ModularInverse[4, 6]
```

Gaussian integers

```mathematica
In[10]:= ModularInverse[2 + I, 5 + 2 I]
Out[10]= -2
```

```mathematica
In[11]:= Mod[(2 + I) ModularInverse[2 + I, 5 + 2 I], 5 + 2 I]
Out[11]= 1

In[12]:= ModularInverse[10^20 + 39, 2^89 - 1]
Out[12]= 483016341471340669063201894
```

RSA: encrypt 65, then decrypt it

```mathematica
In[13]:= With[{d = ModularInverse[17, 60 52]}, PowerMod[PowerMod[65, 17, 61 53], d, 61 53]]
Out[13]= 65
```

The solution of 7 x = 5 mod 31

```mathematica
In[14]:= Mod[5 ModularInverse[7, 31], 31]
Out[14]= 14
```

## Implementation notes

**Algorithm.** `builtin_modularinverse` checks that both arguments are ordinary or Gaussian integers and that the modulus is not 0. Two 64-bit integers go to `ndint_modinv_i64` in `src/ndinteger.c`, which runs the extended Euclidean algorithm on the modulus and the reduced argument and keeps only the cofactor of the argument. If the last nonzero remainder is not 1 there is no inverse. Larger integers use GMP's `mpz_invert`.

When either argument has an imaginary part, the inverse is computed as `PowerMod[a, -1, m]` over the Gaussian integers, by `gi_powmod`. The residue then follows the nearest-quotient convention of Gaussian integers.

The result lies in `[0, m)` for a positive modulus and in `(m, 0]` for a negative one. For a modulus of 1 or -1 it is 0.

**Data structures.** Machine words, or GMP integers. The 64-bit routine is the one that `Compile[]` uses.

**Complexity / limits.** The cost of one extended gcd. The messages are `ninv` (no inverse), `intnz` (modulus 0) and `minv` (an argument that is not an integer); after each the call stays unevaluated. Attribute: `Protected`. A list as argument is an error, not threaded over.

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

**See also:** [Protected](../../expression-information/Protected/), [Listable](../../expression-information/Listable/), [Compile](../../control-flow/Compile/)

- Source: [`src/numbertheory/powermod.c`](https://github.com/stblake/mathilda/blob/main/src/numbertheory/powermod.c)
- Specification: [`docs/spec/builtins/number-theory.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/number-theory.md)
- Tests: [`tests/test_crypto_heads.c`](https://github.com/stblake/mathilda/blob/main/tests/test_crypto_heads.c)

## Notes & additional examples

### Notes

- `ModularInverse[a, m]` is the integer `r` with `a r` congruent to 1 modulo `m`, in the range from 0 to `m - 1` for a positive `m`. It exists when `a` and `m` have no common factor.
- Without an inverse the message `ModularInverse::ninv` is given and the call stays unevaluated. A modulus of 0 gives `ModularInverse::intnz`.
- It is not `Listable`. Use `Table` or `Map` for several values.
- See also `PowerMod`, `ExtendedGCD`, `Mod`, `ChineseRemainder`.

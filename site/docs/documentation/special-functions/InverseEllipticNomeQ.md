# InverseEllipticNomeQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`InverseEllipticNomeQ[q]`**

gives the parameter m of the nome q, |q| \< 1: (EllipticTheta\[2, 0, q\]/EllipticTheta\[3, 0, q\])^4.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

```mathematica
In[1]:= InverseEllipticNomeQ[0.05]
Out[1]= 0.55187
```

The theta quotient that defines it

```mathematica
In[2]:= (EllipticTheta[2, 0, 0.05]/EllipticTheta[3, 0, 0.05])^4
Out[2]= 0.55187
```

```mathematica
In[3]:= EllipticNomeQ[InverseEllipticNomeQ[0.05]]
Out[3]= 0.05

In[4]:= InverseEllipticNomeQ[0]
Out[4]= 0

In[5]:= N[InverseEllipticNomeQ[1/20], 30]
Out[5]= 0.551870345466968911737279318117

In[6]:= InverseEllipticNomeQ[{0., 0.01, 0.05, 0.2}]
Out[6]= {0.0, 0.147874, 0.55187, 0.965852}
```

The lemniscatic case, m = 1/2

```mathematica
In[7]:= InverseEllipticNomeQ[N[Exp[-Pi]]]
Out[7]= 0.5
```

Close to 16 q for small q

```mathematica
In[8]:= InverseEllipticNomeQ[0.001]/0.001
Out[8]= 15.8727
```

A negative nome gives a negative parameter

```mathematica
In[9]:= InverseEllipticNomeQ[-0.05]
Out[9]= -1.2315
```

```mathematica
In[10]:= InverseEllipticNomeQ[0.05 I]
Out[10]= 0.301387 + 0.7155*I
```

The singular value for a period ratio of Sqrt[2]

```mathematica
In[11]:= N[InverseEllipticNomeQ[Exp[-Pi Sqrt[2]]], 20] - N[(Sqrt[2] - 1)^2, 20] // Chop[#, 10^-15] &
Out[11]= 0
```

## Implementation notes

**Algorithm.** `builtin_inverseellipticnomeq` returns 0 at the exact argument 0, then uses the evaluation scheme `sx_unary`.

Machine numbers, real or complex, go to `sfx_inverse_nome_c`. It sums two theta series together, `1 + q^2 + q^6 + ...` with exponents `n(n+1)`, and `1 + 2 q + 2 q^4 + ...` with exponents `n^2`. Each power comes from the one before by a multiplication. The result is `16 q (s2/s3)^4`. The factor `16 q` is taken out of the first series, so small `q` keeps full relative accuracy.

Any other number is given to the template `(EllipticTheta[2, 0, q]/EllipticTheta[3, 0, q])^4`. For exact input the result is kept only when no `EllipticTheta` is left in it.

**Data structures.** The machine helper works on plain doubles, with complex numbers held as (re, im) pairs. The same helper is the element kernel for packed lists and `NDArray`s and the `Compile[]` lowering, so the scalar, array and compiled values are bit for bit the same. The other arguments go through `sx_template`, which evaluates a pure function written with existing heads.

**Complexity / limits.** The exponents grow quadratically, so a few terms are enough unless `|q|` is close to 1. The helper declines for `|q| >= 1` and where 20000 terms would not be enough. An inexact `q` outside the disc falls through to the template, which cannot evaluate there. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [EllipticNomeQ](../../special-functions/EllipticNomeQ/), [EllipticK](../../special-functions/EllipticK/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/)

- NIST DLMF, §22.2 (the theta quotients for k).
- Source: [`src/special_functions/sf_extra.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/sf_extra.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

`InverseEllipticNomeQ[q]` is the **parameter** `m = k^2` whose nome is `q`. It is defined for `|q| < 1` and equals the modular lambda function at `tau`, where `q = Exp[I Pi tau]`.

- For real `0 <= q < 1` the value lies in `0 <= m < 1`.
- Use arguments inside the unit disc only. The defining series diverge outside it.
- An exact nonzero `q` stays symbolic, even `Exp[-Pi]`, whose value is `1/2`. Use `N` for the number.
- See also: `EllipticNomeQ`, `EllipticTheta`, `KleinInvariantJ`.

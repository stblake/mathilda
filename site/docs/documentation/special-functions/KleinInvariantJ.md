# KleinInvariantJ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`KleinInvariantJ[tau]`**

gives Klein's absolute invariant J(tau), Im tau \> 0, normalised so KleinInvariantJ\[I\] = 1 and J vanishes at Exp\[2 Pi I/3\].

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

The normalisation: 1 at the square lattice

```mathematica
In[1]:= KleinInvariantJ[I]
Out[1]= 1
```

A zero at the hexagonal lattice

```mathematica
In[2]:= Chop[KleinInvariantJ[Exp[2. Pi I/3]]]
Out[2]= 0
```

The classical j invariant is 1728 times larger

```mathematica
In[3]:= 1728 KleinInvariantJ[2. I]
Out[3]= 287496.0
```

```mathematica
In[4]:= 66^3
Out[4]= 287496

In[5]:= z = 0.3 + 0.8 I; KleinInvariantJ[z]
Out[5]= -0.142208 + 0.249785*I
```

Invariant under tau -> tau + 1

```mathematica
In[6]:= KleinInvariantJ[z + 1]
Out[6]= -0.142208 + 0.249785*I
```

And under tau -> -1/tau

```mathematica
In[7]:= KleinInvariantJ[-1/z]
Out[7]= -0.142208 + 0.249785*I
```

An integer, since the field has class number 1

```mathematica
In[8]:= Round[Re[N[1728 KleinInvariantJ[(1 + Sqrt[-163])/2], 40]]]
Out[8]= -262537412640768000
```

```mathematica
In[9]:= -640320^3
Out[9]= -262537412640768000

In[10]:= KleinInvariantJ[{1. I, 1.5 I, 2. I}]
Out[10]= {1.0, 7.61092, 166.375}
```

Exact points other than I stay symbolic

```mathematica
In[11]:= KleinInvariantJ[2 I]
Out[11]= KleinInvariantJ[2*I]
```

## Implementation notes

**Algorithm.** `builtin_kleininvariantj` returns 1 at the exact point `I` and leaves every other exact argument unevaluated. Inexact arguments use the evaluation scheme `sx_unary`:

1. Machine numbers with `Im tau > 0` go to `sfx_klein_j_c`. It forms `q = exp(i Pi tau)`, calls `sfx_inverse_nome_c` for the modular lambda function, and evaluates `4/27 (1 - l + l^2)^3/(l^2 (1 - l)^2)` in real (re, im) arithmetic.
2. Arbitrary-precision numbers are given to a template with the same formula written through `InverseEllipticNomeQ`.

No reduction to the fundamental domain is made. Convergence is fast when `Im tau` is not small, and slows as `tau` nears the real axis.

**Data structures.** The machine helper works on plain doubles, with complex numbers held as (re, im) pairs. The same helper is the element kernel for packed lists and `NDArray`s and the `Compile[]` lowering, so the scalar, array and compiled values are bit for bit the same. The other arguments go through `sx_template`, which evaluates a pure function written with existing heads.

**Complexity / limits.** The cost is that of the theta series in `q`. The helper declines for `Im tau <= 0`, where the function does not exist; the template then returns an expression in `EllipticTheta` with no value. A machine result is always built as a complex number. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [DedekindEta](../../special-functions/DedekindEta/), [QPochhammer](../../special-functions/QPochhammer/), [I](../../mathematical-constants/I/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/)

- NIST DLMF, §23.15 (modular functions: lambda, J and eta).
- Source: [`src/special_functions/sf_extra.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/sf_extra.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

`KleinInvariantJ[tau]` is Klein's absolute invariant `J(tau)` for `Im[tau] > 0`, normalised so that `J(I) = 1`. The number-theoretic `j` is `1728 J`. The argument is the period ratio `tau`, not the nome.

- The value depends only on the lattice: `J` is unchanged by every integer Moebius map of `tau` with determinant 1.
- In terms of the modular lambda function, `J = 4/27 (1 - l + l^2)^3/(l^2 (1 - l)^2)` with `l = InverseEllipticNomeQ[Exp[I Pi tau]]`.
- Use points in the upper half plane only. The function has no values on or below the real axis.
- See also: `DedekindEta`, `InverseEllipticNomeQ`.

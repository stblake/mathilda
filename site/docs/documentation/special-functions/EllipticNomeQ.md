# EllipticNomeQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`EllipticNomeQ[m]`**

gives the nome q = Exp\[-Pi EllipticK\[1 - m\]/EllipticK\[m\]\] of parameter m.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

Exact where the two quarter periods agree

```mathematica
In[1]:= EllipticNomeQ[1/2]
Out[1]= E^(-Pi)
```

```mathematica
In[2]:= {EllipticNomeQ[0], EllipticNomeQ[1]}
Out[2]= {0, 1}

In[3]:= EllipticNomeQ[0.3]
Out[3]= 0.0222774
```

The definition

```mathematica
In[4]:= Exp[-Pi EllipticK[0.7]/EllipticK[0.3]]
Out[4]= 0.0222774
```

```mathematica
In[5]:= N[EllipticNomeQ[1/3], 30]
Out[5]= 0.0253199133662851868666269711107

In[6]:= EllipticNomeQ[{0.1, 0.5, 0.9}]
Out[6]= {0.00658465, 0.0432139, 0.140173}

In[7]:= InverseEllipticNomeQ[EllipticNomeQ[0.3]]
Out[7]= 0.3
```

A theta constant gives the quarter period

```mathematica
In[8]:= EllipticTheta[3, 0, EllipticNomeQ[0.3]]^2
Out[8]= 1.0911
```

```mathematica
In[9]:= 2 EllipticK[0.3]/Pi
Out[9]= 1.0911

In[10]:= EllipticNomeQ[0.3 + 0.2 I]
Out[10]= 0.0198535 + 0.0173733*I
```

Symbolic arguments stay

```mathematica
In[11]:= EllipticNomeQ[m]
Out[11]= EllipticNomeQ[m]
```

## Implementation notes

**Algorithm.** `builtin_ellipticnomeq` returns 0 and 1 at the exact arguments 0 and 1, then uses the evaluation scheme `sx_unary`:

1. A machine real with `0 <= m < 1` goes to `sfx_nome_r`. It evaluates `elliptic_machine_k` at `m` and at `1 - m`, the same kernel as `EllipticK`, and returns `exp(-Pi K(1-m)/K(m))`. A machine complex number goes to `sfx_nome_c`, which does the same with the complex kernel `sf_machine_ellk_k_c`.
2. Any other inexact number, including a real outside that interval, is given to the template `Exp[-Pi EllipticK[1 - m]/EllipticK[m]]`.
3. An exact number is given to the same template. The result is kept only when no `EllipticK` is left in it. At `1/2` the two integrals cancel and the value is `E^(-Pi)`.

**Data structures.** The machine helper works on plain doubles, with complex numbers held as (re, im) pairs. The same helper is the element kernel for packed lists and `NDArray`s and the `Compile[]` lowering, so the scalar, array and compiled values are bit for bit the same. The other arguments go through `sx_template`, which evaluates a pure function written with existing heads.

**Complexity / limits.** Two complete elliptic integrals per value. The argument is the parameter `m`. There is no derivative rule, so `D` leaves an inert `Derivative`. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [InverseEllipticNomeQ](../../special-functions/InverseEllipticNomeQ/), [EllipticK](../../special-functions/EllipticK/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/)

- NIST DLMF, §22.2 (the nome and the theta quotients).
- Source: [`src/special_functions/sf_extra.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/sf_extra.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

`EllipticNomeQ[m]` is the nome `q = Exp[-Pi EllipticK[1 - m]/EllipticK[m]]`. The argument is the **parameter** `m = k^2`, not the modulus `k`, as for `EllipticK` and the Jacobi functions.

- For `0 < m < 1` the nome is real and lies between 0 and 1. For small `m` it is close to `m/16`.
- Other real and complex `m` give a complex nome on the branches of `EllipticK`. For negative `m` the exact value is a negative real number; a tiny imaginary rounding part can remain.
- The nome is the `q` of `EllipticTheta`, whose series in `q` converge very fast because `q` is small: `m = 1/2` gives only `Exp[-Pi]`, about 0.043.
- The derivative is not evaluated.
- See also: `InverseEllipticNomeQ`, `EllipticK`, `EllipticTheta`.

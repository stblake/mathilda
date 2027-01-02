# Sqrt

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Sqrt[z]`**

represents the principal square root of z.

<details>
<summary>Notes</summary>

Sqrt is Listable. Sqrt\[z\] is canonicalised to Power\[z, 1/2\]; perfect integer / rational squares reduce to exact form, negative real inputs yield I \* Sqrt\[-x\], and numeric inputs (Real / MPFR / Complex) are evaluated directly. Branch cut along the negative real axis.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Worked examples (1)

```mathematica
In[1]:= Sqrt[72]
Out[1]= 6 Sqrt[2]
```

### Applications (10)

```mathematica
In[2]:= Sqrt[50]
Out[2]= 5 Sqrt[2]

In[3]:= Sqrt[-9]
Out[3]= 3*I

In[4]:= Sqrt[2] + Sqrt[8]
Out[4]= 3 Sqrt[2]

In[5]:= Sqrt[12]*Sqrt[27]
Out[5]= 18

In[6]:= Sqrt[3 + 2 Sqrt[2]] // FullSimplify
Out[6]= 1 + Sqrt[2]

In[7]:= Sqrt[I]
Out[7]= (1 + I)/Sqrt[2]

In[8]:= N[Sqrt[I], 40]
Out[8]= 0.7071067811865475244008443621048490392848 + 0.7071067811865475244008443621048490392848*I

In[9]:= Series[Sqrt[1 + x], {x, 0, 5}]
Out[9]= 1 + 1/2 x - 1/8 x^2 + 1/16 x^3 - 5/128 x^4 + 7/256 x^5 + O[x]^6
```

Exact, machine and list arguments

```mathematica
In[10]:= {Sqrt[1/4], Sqrt[2.], Sqrt[{1, 4, 9}]}
Out[10]= {1/2, 1.41421, {1, 2, 3}}
```

X^2 is not cancelled unless the sign of x is known

```mathematica
In[11]:= {Sqrt[x^2], Simplify[Sqrt[x^2], x > 0]}
Out[11]= {Sqrt[x^2], x}
```

## Implementation notes

`builtin_sqrt` is a thin wrapper: it rewrites `Sqrt[x]` to `Power[x, Rational[1, 2]]` (via `make_rational(1, 2)`) and returns that, letting the full `Power` machinery handle all simplification (exact perfect squares, `Sqrt[8] -> 2 Sqrt[2]` radical extraction, numeric/MPFR evaluation, infinity algebra). `Sqrt` carries `LISTABLE | NUMERICFUNCTION | PROTECTED`.

**How the power is evaluated.** `builtin_power` takes over: exact square roots are found for integers and rationals, square factors are moved out of the radical, a negative number gives a multiple of `I`, a machine number gives a machine number (complex when negative), and an arbitrary-precision number is evaluated with MPFR at its own precision. The parser already writes `Sqrt[x]` as `x^(1/2)`, so no `Sqrt` head appears in results; the printer turns the power `1/2` back into `Sqrt[x]`. A wrong number of arguments gives `Sqrt::argx`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Compile](../../control-flow/Compile/), [FactorInteger](../../number-theory/FactorInteger/)

- Geddes, Czapor & Labahn, "Algorithms for Computer Algebra" (1992), on square-free factorization and radical simplification.
- Knuth, "The Art of Computer Programming, Vol. 2: Seminumerical Algorithms", on integer square roots.
- Source: [`src/power.c`](https://github.com/stblake/mathilda/blob/main/src/power.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_adversarial_regressions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_adversarial_regressions.c)
- Tests: [`tests/test_airyai.c`](https://github.com/stblake/mathilda/blob/main/tests/test_airyai.c)
- Tests: [`tests/test_airybi.c`](https://github.com/stblake/mathilda/blob/main/tests/test_airybi.c)
- Tests: [`tests/test_alg_curves_ff.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_ff.c)

## Notes & additional examples

### Notes

`Sqrt[n]` is `Power[n, 1/2]`, so it inherits the perfect-square extraction logic:
the largest square factor is pulled out of the radical, reducing `Sqrt[50]` to
`5 Sqrt[2]` and `Sqrt[18]` to `3 Sqrt[2]`. Perfect squares collapse fully, and a
perfect-square rational like `1/4` yields the exact rational `1/2`. Negative
arguments produce a pure imaginary result, with `Sqrt[-9]` giving `3*I`. The
surd is kept in symbolic form when no square factor remains, e.g. `Sqrt[2]`.
Denesting of compound radicals like `Sqrt[3 + 2 Sqrt[2]]` is not automatic but is
recovered by `FullSimplify`. The branch cut runs along the negative real axis,
so `N[Sqrt[I], 40]` returns the upper-half-plane principal value.

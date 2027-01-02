# Reals

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Reals`**

is the domain of real numbers, as in Element\[x, Reals\] or Solve\[eqn, vars, Reals\].

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

Test membership

```mathematica
In[1]:= {Element[Pi, Reals], Element[I, Reals]}
Out[1]= {True, False}
```

Real solutions only

```mathematica
In[2]:= Solve[x^3 == 1, x, Reals]
Out[2]= {{x -> 1}}
```

A range of real numbers

```mathematica
In[3]:= Reduce[x^2 < 4, x, Reals]
Out[3]= -2 < x < 2
```

Not x, because x may be negative

```mathematica
In[4]:= Simplify[Sqrt[x^2], Element[x, Reals]]
Out[4]= Abs[x]
```

Several variables at once

```mathematica
In[5]:= Refine[Re[x + I y], Element[{x, y}, Reals]]
Out[5]= x
```

No real number has the square -1

```mathematica
In[6]:= Resolve[Exists[x, x^2 == -1], Reals]
Out[6]= False
```

## Implementation notes

**What it is.** A plain symbol with the attribute `Protected` that names a domain. It has no value; functions compare their arguments with the
interned name `SYM_Reals`.

**Element.** `element_decide` in `src/simp/simp_builtins.c` accepts explicit real numbers, and symbolic expressions that the assumptions prove to
be real (`prov_re`). An exact number whose numerical value has a clearly nonzero imaginary part is rejected. Anything
else stays undecided.

**Solvers.** `Solve` and `Reduce` select real algorithms: sign analysis for one variable, Fourier-Motzkin elimination for linear
inequalities (`src/solve/reduce_fm.c`) and cylindrical algebraic decomposition for polynomial systems (`src/solve/reduce_cad.c`).
`Simplify` and `Integrate` read the domain from assumptions.

**Attributes:** `Protected`.

## References

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

`Reals` is the domain of real numbers. Mathilda treats a symbol as a complex number unless told otherwise, so `Sqrt[x^2]` does not simplify by
itself. `Element[x, Reals]` states that `x` is real; an inequality such as `x > 0` implies it. As the last argument of `Solve`, `Reduce` and
`Resolve`, `Reals` restricts all variables to real values, and results then contain no complex numbers.

The head of an approximate real number is `Real`.

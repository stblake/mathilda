# Complexes

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Complexes`**

is the domain of complex numbers, as in Element\[z, Complexes\] or Solve\[eqn, vars, Complexes\].

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

Test membership

```mathematica
In[1]:= Element[2 + 3 I, Complexes]
Out[1]= True
```

Real numbers belong to the domain

```mathematica
In[2]:= Element[7, Complexes]
Out[2]= True
```

All three cube roots of unity; this is also the default domain

```mathematica
In[3]:= Solve[x^3 == 1, x, Complexes]
Out[3]= {{x -> 1}, {x -> -(-1)^(1/3)}, {x -> (-1)^(2/3)}}
```

The solutions that are missing over the real numbers

```mathematica
In[4]:= Reduce[x^2 == -1, x, Complexes]
Out[4]= x == -I || x == I
```

The two domains compared

```mathematica
In[5]:= {Solve[x^2 == -1, x, Complexes], Solve[x^2 == -1, x, Reals]}
Out[5]= {{{x -> -I}, {x -> I}}, {}}
```

## Implementation notes

**What it is.** A plain symbol with the attribute `Protected` that names a domain. It has no value; functions compare their arguments with the
interned name `SYM_Complexes`.

**Who reads it.** `builtin_element` in `src/simp/simp_builtins.c` answers membership questions. In the solvers it means "no restriction": `src/solve/solve.c` and
`src/solve/solveinv.c` handle it like a call without a domain and return all complex branches. `src/solve/reduce.c` distinguishes an explicit
`Complexes` from a missing domain where that changes which variables are taken as real. `NSolve` accepts it in the same position.
In boxes the symbol is a template that is displayed as a double-struck C.

**Attributes:** `Protected`.

## References

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

`Complexes` is the domain of complex numbers, the largest of the numerical domains. It is the default for `Solve` and for symbols without
assumptions, so it is rarely written. An inequality in the input of `Solve` or `Reduce` makes the variables in it real.

The head of a complex number is `Complex`.

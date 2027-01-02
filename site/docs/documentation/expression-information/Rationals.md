# Rationals

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Rationals`**

is the domain of rational numbers, as in Element\[x, Rationals\].

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

Test membership

```mathematica
In[1]:= Element[3/4, Rationals]
Out[1]= True
```

Integers are rational numbers

```mathematica
In[2]:= Element[7, Rationals]
Out[2]= True
```

Irrational numbers

```mathematica
In[3]:= {Element[Sqrt[2], Rationals], Element[Pi, Rationals]}
Out[3]= {False, False}
```

Both alternatives belong to the domain

```mathematica
In[4]:= Element[1/2 | 3, Rationals]
Out[4]= True
```

A rational solution

```mathematica
In[5]:= Solve[2 x == 3, x, Rationals]
Out[5]= {{x -> 3/2}}
```

There is none

```mathematica
In[6]:= Solve[x^2 == 2, x, Rationals]
Out[6]= {}
```

## Implementation notes

**What it is.** A plain symbol with the attribute `Protected` that names a domain. It has no value; functions compare their arguments with
the interned name `SYM_Rationals`.

**Element.** In `src/simp/simp_builtins.c`, `element_decide` accepts integers and fractions at once. For other exact constants it calls
`exact_constant_in`: an algebraic number is converted to a canonical form, which shows whether it is rational, and a number such as
`Pi`, `E` or `Log[2]`, alone or in a simple combination with algebraic numbers, is known to be transcendental. Cases that are open or
not covered stay unevaluated. For symbols the assumptions in force are searched.

**Solvers.** `src/solve/solve.c` and `src/solve/reduce.c` accept the domain.

**Attributes:** `Protected`.

## References

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

`Rationals` is the domain of rational numbers. Use it in `Element[x, Rationals]` and as the domain of `Solve`. An approximate number is not
regarded as rational by `Element`; convert it with `Rationalize` first. The function `RationalQ` tests whether an
expression is an explicit integer or fraction, and the head of a fraction is `Rational`.

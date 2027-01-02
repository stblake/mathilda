# Integers

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Integers`**

is the domain of integers, as in Element\[n, Integers\] or Solve\[eqn, vars, Integers\].

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

Test membership

```mathematica
In[1]:= Element[7, Integers]
Out[1]= True
```

An exact irrational number

```mathematica
In[2]:= Element[Sqrt[2], Integers]
Out[2]= False
```

Integer solutions only

```mathematica
In[3]:= Solve[x^2 + y^2 == 25 && 0 < x < y, {x, y}, Integers]
Out[3]= {{x -> 3, y -> 4}}
```

There is none

```mathematica
In[4]:= Solve[2 x == 3, x, Integers]
Out[4]= {}
```

A finite set of solutions

```mathematica
In[5]:= Reduce[x^2 < 4, x, Integers]
Out[5]= x == -1 || x == 0 || x == 1
```

As an assumption

```mathematica
In[6]:= Simplify[Sin[n Pi], Element[n, Integers]]
Out[6]= 0
```

Optimise over integers

```mathematica
In[7]:= Minimize[{x^2 + y^2, x + y == 3}, {x, y}, Integers]
Out[7]= {5, {x -> 1, y -> 2}}
```

## Implementation notes

**What it is.** A plain symbol with the attribute `Protected` that names a domain. It has no value; functions compare their arguments
with the interned name `SYM_Integers`.

**Element.** `element_decide` in `src/simp/simp_builtins.c` decides membership. Explicit numbers are decided by their type. For a symbolic
expression it looks at the assumptions in force and applies closure rules, for example that sums and products of integers are integers. An exact constant is
decided by its algebraic normal form, or by a numerical value that is clearly not an integer.

**Solvers.** `Solve` with this domain goes to `src/solve/solveint.c`, which chooses among methods for Diophantine equations. `Reduce` uses
`src/solve/reduce_int.c`, and the numerical optimisers round and branch on the variables.

**Attributes:** `Protected`.

## References

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

`Integers` is the domain of all integers, positive, negative and zero. It is used in `Element[x, Integers]`, as an assumption or a statement to
test, and as the last argument of `Solve`, `Reduce`, `FindInstance`, `Minimize` and related functions, where it restricts all
the variables. In boxes it is displayed as a double-struck Z.

It is a symbol and not a list of numbers. The head of an integer is `Integer`.

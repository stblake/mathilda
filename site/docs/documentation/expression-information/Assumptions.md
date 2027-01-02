# Assumptions

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Assumptions`**

is an option of functions such as Integrate, Limit and Simplify that gives conditions on the symbols in an expression, as in Assumptions -\> a \> 0. Its default, $Assumptions, is set by Assuming.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

Without the assumption this stays Sqrt[x^2]

```mathematica
In[1]:= Simplify[Sqrt[x^2], Assumptions -> x > 0]
Out[1]= x
```

The condition for convergence is known

```mathematica
In[2]:= Integrate[Exp[-a x], {x, 0, Infinity}, Assumptions -> a > 0]
Out[2]= 1/a
```

Without it the condition is part of the result

```mathematica
In[3]:= Integrate[Exp[-a x], {x, 0, Infinity}]
Out[3]= ConditionalExpression[1/a, Re[a] > 0]
```

The limit depends on the sign of n

```mathematica
In[4]:= Limit[x^n, x -> Infinity, Assumptions -> n < 0]
Out[4]= 0
```

Membership in a domain

```mathematica
In[5]:= Simplify[Sin[n Pi], Assumptions -> Element[n, Integers]]
Out[5]= 0
```

The option replaces the assumptions set by Assuming

```mathematica
In[6]:= Assuming[a > 0, Simplify[Abs[a] + Abs[b], Assumptions -> b > 0]]
Out[6]= b + Abs[a]
```

A second argument is added to them

```mathematica
In[7]:= Assuming[a > 0, Simplify[Abs[a] + Abs[b], b > 0]]
Out[7]= a + b
```

## Implementation notes

**What it is.** An option name: a plain symbol with the attribute `Protected`. The defaults are in
`src/options_builtin.c`.

**Who reads it.** `builtin_simplify` in `src/simp/simp_builtins.c` takes the option value instead of
`$Assumptions`, whose current value `read_dollar_assumptions` reads from the symbol table; an
assumption given as the second argument is joined to `$Assumptions` with `And`. The facts are stored
in an `AssumeCtx` and used by the rules for roots, logarithms, absolute values and trigonometric
functions. `src/refine.c` reads the same option for `Refine`. `src/calculus/integrate.c`,
`src/calculus/series.c` and `src/sum/sum.c` read it for integrals, series and sums.
`comparison_chains_assumptions_call` in `src/common.c` splits chained inequalities in the option
first.

**Attributes:** `Protected`.

## References

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

`Assumptions -> cond` states facts about the symbols in an expression. It is an option of `Simplify`,
`FullSimplify`, `Refine`, `Integrate`, `Limit`, `Series`, `Sum`, `DSolve`, `Solve` and others.

| value | meaning |
|---|---|
| an equation or inequality, `Element[x, dom]` | one fact |
| `c1 && c2` or `{c1, c2}` | several facts |
| `$Assumptions` | the assumptions in force, which `Assuming` sets; they are also used when the option is not given |
| `True` | no assumptions |

The function does not check that the conditions make sense for your problem, and it does not
report every assumption it used.

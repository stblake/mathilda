# TimeConstraint

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`TimeConstraint`**

is an option that limits the time, in seconds, a function such as Simplify or FullSimplify spends on its search for a better result. Infinity means no limit.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

No limit unless one is set

```mathematica
In[1]:= Options[Simplify, TimeConstraint]
Out[1]= {TimeConstraint -> Infinity}
```

Other functions have a finite default, in seconds

```mathematica
In[2]:= Options[Minimize, TimeConstraint]
Out[2]= {TimeConstraint -> 30}
```

A simplification that needs far less time than it is given

```mathematica
In[3]:= Simplify[Sin[x]^2 + Cos[x]^2, TimeConstraint -> 5]
Out[3]= 1
```

One second for each subexpression and ten in all

```mathematica
In[4]:= FullSimplify[Gamma[x + 1]/Gamma[x], TimeConstraint -> {1, 10}]
Out[4]= x
```

Let the search for an antiderivative run as long as it needs

```mathematica
In[5]:= Integrate[x Sin[x], x, TimeConstraint -> Infinity]
Out[5]= -x Cos[x] + Sin[x]
```

A limit for each condition that is checked

```mathematica
In[6]:= Refine[x > 0, x > 1, TimeConstraint -> 5]
Out[6]= True
```

## Implementation notes

**What it is.** An option name: a plain symbol with the attribute `Protected`.

**Who reads it.** In `src/simp/simp_builtins.c`, `simp_parse_time_budget` and
`simp_parse_total_budget` turn the value into the limit for one subexpression and for the whole
call; anything that is not a positive number means no limit. The search in
`src/simp/simp_search.c` compares process CPU time with these deadlines and returns its best form.
`src/refine.c` has its own `parse_time_budget`. `src/calculus/integrate.c` arms one deadline per integral and
checks it between the stages of the search; the substitution search in `integrate_derivdivides.c` polls it too. `src/calculus/minimize.c` keeps one
deadline per call and passes the remaining time to the solvers that it uses.

**Attributes:** `Protected`.

## References

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

`TimeConstraint` limits the time that a function spends on a search. When the limit is reached, the
function returns the best result it has, or the unevaluated input; it does not return
`$Aborted`.

| function | default | what the limit covers |
|---|---|---|
| `Simplify`, `FullSimplify` | `Infinity` | `t`: the whole call; `{tloc, ttot}`: each subexpression and the whole call |
| `Integrate` | 3 | the stages of the search for an antiderivative |
| `Refine` | 30 | each condition that has to be decided |
| `Minimize`, `Maximize` | 30 | the whole call |

Values are seconds, or `Infinity` for no limit. The time is processor time, and the limit is checked
at certain points, so a call can run somewhat longer. To stop any evaluation after a fixed time,
use `TimeConstrained`.

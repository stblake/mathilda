### Worked examples

```mathematica
In[1]:= Options[Simplify, TimeConstraint]  (* No limit unless one is set *)
In[2]:= Options[Minimize, TimeConstraint]  (* Other functions have a finite default, in seconds *)
In[3]:= Simplify[Sin[x]^2 + Cos[x]^2, TimeConstraint -> 5]  (* A simplification that needs far less time than it is given *)
In[4]:= FullSimplify[Gamma[x + 1]/Gamma[x], TimeConstraint -> {1, 10}]  (* One second for each subexpression and ten in all *)
In[5]:= Integrate[x Sin[x], x, TimeConstraint -> Infinity]  (* Let the search for an antiderivative run as long as it needs *)
In[6]:= Refine[x > 0, x > 1, TimeConstraint -> 5]  (* A limit for each condition that is checked *)
```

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

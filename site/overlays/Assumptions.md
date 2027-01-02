### Worked examples

```mathematica
In[1]:= Simplify[Sqrt[x^2], Assumptions -> x > 0]  (* Without the assumption this stays Sqrt[x^2] *)
In[2]:= Integrate[Exp[-a x], {x, 0, Infinity}, Assumptions -> a > 0]  (* The condition for convergence is known *)
In[3]:= Integrate[Exp[-a x], {x, 0, Infinity}]  (* Without it the condition is part of the result *)
In[4]:= Limit[x^n, x -> Infinity, Assumptions -> n < 0]  (* The limit depends on the sign of n *)
In[5]:= Simplify[Sin[n Pi], Assumptions -> Element[n, Integers]]  (* Membership in a domain *)
In[6]:= Assuming[a > 0, Simplify[Abs[a] + Abs[b], Assumptions -> b > 0]]  (* The option replaces the assumptions set by Assuming *)
In[7]:= Assuming[a > 0, Simplify[Abs[a] + Abs[b], b > 0]]  (* A second argument is added to them *)
```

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

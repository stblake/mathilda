### Worked examples

```mathematica
In[1]:= Last[{a, b, c}]
In[2]:= Last[x^2]  (* The exponent, since this is Power[x, 2] *)
In[3]:= Last[{{1, 2}, {3, 4}}]  (* The last row of a matrix *)
In[4]:= Last[<|"x" -> 10, "y" -> 20|>]  (* The last value of an association *)
In[5]:= Last[a -> b]  (* The right-hand side of a rule *)
In[6]:= Last[{}, 0]  (* A default for an empty list *)
In[7]:= Quiet[Last[{}]]  (* Without a default the call stays as it is, with a message *)
In[8]:= Last[Divisors[360], 1]
In[9]:= Last[NestList[(# + 2/#)/2 &, 1, 4]]  (* The final step of an iteration *)
In[10]:= Last[FactorInteger[13195]]  (* The largest prime factor and its exponent *)
In[11]:= Last[NDArray[{{1., 2.}, {3., 4.}}]]
```

### Notes

- `Last[expr]` is the final element of any expression that has arguments, the same as `expr[[-1]]`. For an association it is the last value, not the rule.
- `Last[expr, default]` gives `default` when there is no last element. Without a default an empty expression gives the message `Last::nolast` and an atom gives `Last::normal`.
- See also `First`, `Most`, `Rest`, `Part`, `Take`.

### Worked examples

```mathematica
In[1]:= {x /. {x -> y, y -> z}, x //. {x -> y, y -> z}}  (* One pass against passes until nothing changes *)
In[2]:= Log[a b c] //. Log[u_ v_] :> Log[u] + Log[v]  (* Each pass exposes the next product *)
In[3]:= (1 + 0) + (a*1) //. {x_ + 0 -> x, x_*1 -> x}
In[4]:= {10, 5, 3, 8} //. {a___, x_, y_, b___} /; x > y :> {a, y, x, b}  (* Sorting by exchanging neighbours *)
In[5]:= 6 //. {n_?EvenQ :> n/2, n_?OddQ /; n > 1 :> 3 n + 1}  (* The Collatz iteration; no rule fits 1, so it stops there *)
In[6]:= ReplaceRepeated[{u -> v, v -> w}][{u, v}]  (* The operator form takes the rules first *)
In[7]:= x //. {{x -> y, y -> z}, {x -> 0}}  (* A list of rule lists gives one result for each *)
In[8]:= Quiet[ReplaceRepeated[a, a -> f[a], MaxIterations -> 3]]  (* This rule can always be used again; the option ends it, with ReplaceRepeated::rrlim *)
In[9]:= Quiet[Check[ReplaceRepeated[a, a -> f[a], MaxIterations -> 3], "no fixed point"]]  (* Detecting that the limit was reached *)
In[10]:= Quiet[ReplaceRepeated[x, x -> y, MaxIterations -> 1]]  (* One pass only *)
In[11]:= Options[ReplaceRepeated]
```

### Options

| option | default | meaning |
|---|---|---|
| `MaxIterations` | `65536` | the largest number of passes: a non-negative integer, or `Infinity` for no limit. When it is used up before a pass leaves the expression unchanged, `ReplaceRepeated::rrlim` is issued and the last expression is returned. Another value gives `ReplaceRepeated::iopnf`. |

The option needs the long form `ReplaceRepeated[expr, rules, MaxIterations -> n]`. `SetOptions[ReplaceRepeated, MaxIterations -> n]` changes the default, also for `//.`.

### Notes

- `expr //. rules` applies `ReplaceAll` (`/.`) again and again, evaluating after each pass, until a pass changes nothing.
- The pass that finds no change counts too: `x //. x -> y` needs two passes, so the example with `MaxIterations -> 1` also issues the message although `y` is the final form.
- Within a pass the rules are tried in the order given, and the first that fits a subexpression is used.
- Attributes: `Protected`.

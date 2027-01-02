### Worked examples

```mathematica
In[1]:= {f[1], f[2]} /. f[x_] :> x + 10  (* The name x stands for what the blank matched *)
In[2]:= {FullForm[x_], FullForm[x_Integer], FullForm[x : {_, _}]}  (* All three are the object Pattern[name, pattern] *)
In[3]:= {{1, 2}, 3, 4} /. p : {_, _} :> total[p]  (* The colon gives a name to any pattern *)
In[4]:= {f[1, 2], f[3, 3]} /. f[x_, x_] :> x^2  (* The same name twice: both parts must be the same *)
In[5]:= same[x_, x_] := True; same[_, _] := False; {same[a, a], same[a, b], same[1, 1.]}
In[6]:= Cases[{{1, {1, 2}}, {1, {3, 2}}}, {x_, {x_, _}}]  (* Also in different levels *)
In[7]:= y = 3; {MatchQ[4, y_], y}  (* A value of y does not matter in the pattern, and matching does not change it *)
In[8]:= Cases[{{1, 2}, {3, 4}}, u : {v_, _} :> {v, u}]  (* A whole and one of its parts *)
In[9]:= fib[n : 0 | 1] := n; fib[n_] := fib[n - 1] + fib[n - 2]; Array[fib, 8]
In[10]:= (a + b)^2 /. (p_ + q_)^2 :> p^2 + 2 p q + q^2
In[11]:= Attributes[Pattern]  (* The name is held, the pattern is not *)
```

### Notes

- `x_` is short for `Pattern[x, Blank[]]`. `name : patt` is the general form.
- In a rule or definition the name is replaced in the right-hand side by the matched expression. For `x__` and `x___` that is a sequence.
- A name that occurs several times must match exactly the same expression each time: `1` and `1.` are different.
- The name must be a symbol. With `:=` and `:>` it is local to the rule; with `=` and `->` the right-hand side is evaluated first, with a value the symbol may have.
- `a : b : c` in a definition gives the default value `c`, see `Optional`.
- Attributes: `HoldFirst`, `Protected`.

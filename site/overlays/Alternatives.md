### Worked examples

```mathematica
In[1]:= Cases[{1, a, b, 2, c}, a | b]  (* Either of the two *)
In[2]:= Cases[{1, 2.5, x, 3, "s"}, _Integer | _Real]  (* The alternatives can be patterns *)
In[3]:= {a, b, c} /. a | b -> 0
In[4]:= Cases[{f[1], g[2], h[3]}, (f | g)[x_] :> x]  (* Alternatives for the head *)
In[5]:= fib[n : 0 | 1] := n; fib[n_] := fib[n - 1] + fib[n - 2]; fib[10]  (* One definition for two starting values; the name n stands for the one that matched *)
In[6]:= MatchQ[{1, 2, 2, 1}, {(1 | 2) ..}]  (* Repeated: each element may be a different alternative *)
In[7]:= Replace[{1, 2}, {{x_, 3} | {_, x_} :> x}]  (* The alternatives are tried from left to right; here the first does not match *)
In[8]:= DeleteCases[{1, Null, 2, None}, Null | None]
In[9]:= StringReplace["banana", "a" | "n" -> "x"]  (* In string patterns too *)
In[10]:= MatchQ[c, Except[a | b]]  (* The opposite: neither of them *)
In[11]:= FullForm[a | b | c]
In[12]:= Attributes[Alternatives]
```

### Notes

- `p1 | p2 | ...` matches an expression that matches any of the patterns.
- `|` binds more tightly than `->`, `:>` and `/;`, and less tightly than `..`. So `(1 | 2) ..` needs the parentheses.
- If the same name occurs in every alternative, as `x` above, it has a value whichever one matched. A name that occurs only in an alternative that was not used has no value and is replaced by nothing: avoid that.
- `||` is the logical `Or` of conditions and not a pattern.
- Attributes: `Protected`.

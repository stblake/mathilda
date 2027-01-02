### Worked examples

```mathematica
In[1]:= MatchQ[x_, Verbatim[x_]]  (* The pattern x_ itself, taken as an expression *)
In[2]:= {MatchQ[5, x_], MatchQ[5, Verbatim[x_]]}  (* The blank has lost its meaning *)
In[3]:= {x_, x, 7} /. Verbatim[x_] -> "found"
In[4]:= Cases[{f[_], f[1], f[a]}, f[Verbatim[_]]]  (* Without Verbatim all three would match *)
In[5]:= Cases[{x_, y_Integer, 3}, Verbatim[Pattern][s_, _] :> s]  (* Only the head is taken literally: this finds the names of patterns *)
In[6]:= DeleteCases[{a | b, a, b}, Verbatim[a | b]]  (* Removing the expression with the bar, not a and b *)
In[7]:= Cases[{a .., a, {a}}, Verbatim[Repeated][e_] :> e]
In[8]:= Hold[_ + 1] /. Verbatim[_] -> z
In[9]:= MatchQ[HoldPattern[x_], Verbatim[HoldPattern[x_]]]
In[10]:= Attributes[Verbatim]
```

### Notes

- `Verbatim[expr]` matches only an expression that is the same as `expr`. Blanks, names, `|`, `..` and the other pattern constructs inside have no special meaning.
- It is used to work with rules and definitions as data. To match any expression with a pattern head, put `Verbatim` around the head only, as in `Verbatim[Pattern][s_, _]`.
- The argument is evaluated. `HoldPattern` prevents evaluation but keeps the meaning of the blanks.
- Attributes: `Protected`.

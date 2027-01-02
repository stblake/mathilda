### Worked examples

```mathematica
In[1]:= Head[f[x]]  (* the symbol applied as the head *)
```

```mathematica
In[2]:= Head[{1, 2, 3}]  (* a list is List[...] internally *)
```

```mathematica
In[3]:= Head[3/4]  (* an atom reports its type name *)
```

```mathematica
In[4]:= Head[a + b, f]  (* the two-argument form wraps the result in f *)
```

```mathematica
In[5]:= Head[f[x][y]]  (* a head can itself be an expression *)
In[6]:= Map[Head, {1, 2.5, 3/4, 1 + I, "text", x, a -> b}]  (* heads of the basic kinds of object *)
In[7]:= {Head[a/b], Head[a - b]}  (* quotients are products and differences are sums internally *)
In[8]:= Cases[{1, 2.5, x, "text", 3}, _Integer]  (* the pattern _h matches expressions with head h *)
```

### Notes

`Head[expr]` returns the top-level wrapper via `expr_head`: the applied symbol or
expression for a function (`f` for `f[x]`, `Plus` for `a + b`, `List` for a
list), and the type symbol for an atom — `Integer`, `Real`, `Rational`,
`Complex`, `Symbol`, or `String`. The two-argument form `Head[expr, h]` returns
`h[Head[expr]]`, leaving the outer application for the evaluator to reduce. Head
extraction is also what `expr[[0]]` and `Extract[expr, {0}]` perform.

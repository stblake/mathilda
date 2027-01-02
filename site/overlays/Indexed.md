### Worked examples

```mathematica
In[1]:= Indexed[{a, b, c}, 2]  (* A list gives its part *)
In[2]:= Indexed[{{a, b}, {c, d}}, {2, 1}]
In[3]:= Indexed[x, 1]  (* Anything else stays symbolic; a single index becomes a list *)
In[4]:= Table[Indexed[v, i], {i, 3}] /. v -> {10, 20, 30}  (* Components turn into numbers when v gets a value *)
In[5]:= Sum[Indexed[x, i]^2, {i, 3}]
In[6]:= D[Sum[Indexed[x, i]^2, {i, 3}], Indexed[x, 2]]  (* A component can be a variable of differentiation *)
In[7]:= Solve[Indexed[x, 1] + 2 == 5, Indexed[x, 1]]  (* Or an unknown *)
In[8]:= Indexed[{a, b, c}, -1]  (* Counting from the end *)
In[9]:= Indexed[{{a, b}, {c, d}}, {2, j}]  (* Goes as far as the indices are integers *)
In[10]:= Indexed[x, {i, j}] /. {x -> {{1, 2}, {3, 4}}, i -> 1, j -> 2}
In[11]:= TeXForm[Indexed[x, {1, 2}]]  (* Typeset as a subscript *)
In[12]:= N[Indexed[x, 2]]  (* The index stays an integer *)
```

### Notes

- `Indexed[x, i]` stands for the component `i` of `x` while `x` is still a symbol. `Part` is not suited to that: `x[[1]]` of a symbol is an error.
- An index past the end gives `Indexed::partw`, and 0 or a non-integer number gives `Indexed::ind`. The call then stays unevaluated.
- An association is not indexed.
- See also `Part`, `Subscript`, `Array`.

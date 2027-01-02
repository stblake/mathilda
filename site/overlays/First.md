### Worked examples

```mathematica
In[1]:= First[{a, b, c}]
In[2]:= First[a + b + c]  (* Works on any expression with arguments *)
In[3]:= First[{{1, 2}, {3, 4}}]  (* The first row of a matrix *)
In[4]:= First[<|"x" -> 10, "y" -> 20|>]  (* The first value of an association *)
In[5]:= First[{}, "none"]  (* A default for an empty list *)
In[6]:= Quiet[First[{}]]  (* Without a default the call stays as it is, with a message *)
In[7]:= First[Solve[x^2 == 4, x]]  (* The first solution *)
In[8]:= x /. First[Solve[x^2 == 4, x]]
In[9]:= Map[First, {{1, a}, {2, b}, {3, c}}]  (* The first column *)
In[10]:= First[NDArray[{2.5, 3.5}]]  (* Numeric arrays too *)
In[11]:= First[Sort[{5, 2, 9}]] == Min[{5, 2, 9}]
```

### Notes

- `First[expr]` is the first element of any expression that has arguments, the same as `expr[[1]]`. For an association it is the first value, not the rule.
- `First[expr, default]` gives `default` when there is no first element. Without a default an empty expression gives the message `First::nofirst` and an atom gives `First::normal`.
- See also `Last`, `Rest`, `Most`, `Part`, `Take`.

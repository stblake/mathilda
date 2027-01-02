### Worked examples

```mathematica
In[1]:= Composition[f, g, h][x]  (* The last function is applied first *)
In[2]:= (f @* g)[x, y]  (* Infix form; the innermost function gets all the arguments *)
In[3]:= Composition[Sqrt, Abs][-16]  (* Abs, then Sqrt *)
In[4]:= Map[StringReverse @* ToString, {123, 456}]  (* A function built from two others, without naming a variable *)
In[5]:= Composition[f, Identity, g]  (* Identity is dropped *)
In[6]:= Composition[f, InverseFunction[f], g]  (* A function and its inverse cancel *)
In[7]:= Composition[Composition[f, g], h]  (* Nested compositions are flattened *)
In[8]:= InverseFunction[Composition[Sin, Exp]]  (* The inverses in reverse order *)
In[9]:= D[Composition[Sin, Exp][x], x]  (* The chain rule *)
In[10]:= steps = {# + 1 &, 2 # &, #^2 &}; (Composition @@ steps)[3]  (* From a list of functions: square, double, add 1 *)
```

### Notes

`Composition[f1, ..., fn]`, or `f1 @* ... @* fn`, is the function that applies `fn` first and `f1` last. It
is useful as an argument of `Map`, `Select` and similar functions. `RightComposition` applies the
functions in the order in which they are written. `Composition[]` is `Identity` and `Composition[f]` is `f`.

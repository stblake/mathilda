### Worked examples

```mathematica
In[1]:= Length[Unevaluated[1 + 2 + 3]]  (* The sum has three terms; without the wrapper Length would see 6 *)
In[2]:= Head[Unevaluated[2^3]]  (* The structure of an expression that would evaluate *)
In[3]:= Length[2^3]  (* For comparison, the argument is evaluated to the number 8 *)
In[4]:= x = 5; f[Unevaluated[x]]  (* With no rule for f to apply, the wrapper is kept *)
In[5]:= SymbolName[Unevaluated[x]]  (* The name of a symbol that has a value *)
In[6]:= depth[e_] := Length[Unevaluated[e]]; SetAttributes[depth, HoldAll]; depth[a b c + 1 + 1]  (* Passing on a held argument without evaluating it *)
In[7]:= Length[Unevaluated[Sequence[a, b]]]  (* The function receives two arguments as one expression *)
In[8]:= Hold[Unevaluated[1 + 2]]  (* In a held position the wrapper stays *)
In[9]:= Attributes[Unevaluated]  (* It holds its own argument completely *)
```

### Notes

`f[Unevaluated[expr]]` calls `f` with `expr` unevaluated, as if `f` had a hold attribute for this one
call. The wrapper is removed before the builtin or the rules of `f` see the argument. What `f`
does with the argument afterwards may still evaluate it.

Use `Unevaluated` for a single call, a hold attribute to protect every call of a function, and
`Hold` to keep an expression unevaluated in a stored result.

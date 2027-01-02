### Worked examples

```mathematica
In[1]:= SetAttributes[f, Listable]; f[{a, b, c}]  (* The function is applied to each element *)
In[2]:= f[{a, b}, x]  (* Other arguments are repeated *)
In[3]:= f[{a, b}, {x, y}]  (* Lists of equal length are paired *)
In[4]:= f[{{a, b}, {c}}]  (* Nested lists are followed to the bottom *)
In[5]:= Sqrt[{1, 4, 9}] + {10, 20, 30}  (* Arithmetic and elementary functions have the attribute *)
In[6]:= step[x_] := If[x > 0, 1, 0]; SetAttributes[step, Listable]; step[{-1, 2, 3}]  (* A test written for one number *)
```

### Notes

`Listable` is an attribute. When a function that has it is called with one or more lists, the
evaluator replaces the call by a list of calls, before any definition of the function is used.
Lists of different lengths give the message `Thread::tdlen` and the call stays as it is. The
values of an association are threaded over in the same way.

Without the attribute, `Map`, `MapThread` and `Thread` do the same for a single call.

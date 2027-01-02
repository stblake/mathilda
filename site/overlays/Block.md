### Worked examples

```mathematica
In[1]:= x = 10; {Block[{x = 3}, x^2], x}  (* The value is changed for the time of the evaluation only *)
In[2]:= g := k^2; {Block[{k = 3}, g], Module[{k = 3}, g]}  (* Block acts on functions that are called inside; Module makes a new variable, which g does not know *)
In[3]:= {ValueQ[x], Block[{x}, ValueQ[x]], Block[{x}, Head[x]]}  (* Without an initial value the symbol has no value inside *)
In[4]:= Block[{a = 1, b = a + 1}, {a, b}]  (* The initial values are computed in order *)
In[5]:= f[n_] := n!; {Block[{f = Sqrt}, f[16]], f[4]}  (* The definitions of a function are saved too *)
In[6]:= Block[{Plus = Times}, 2 + 3]  (* Even a built-in function can be replaced for a moment *)
In[7]:= y = 1; {Catch[Block[{y = 2}, Throw[y]]], y}  (* The old value comes back also after Throw *)
In[8]:= Block[{$RecursionLimit = 50}, $RecursionLimit]  (* The usual way to change a setting for one computation *)
In[9]:= fib[n_] := Block[{u = 0, v = 1}, Do[{u, v} = {v, u + v}, n]; u]; fib[50]
In[10]:= Table[Block[{z = k}, z^2], {k, 4}]
In[11]:= Attributes[Block]
```

### Notes

- `Block[{x, y = v, ...}, body]` evaluates `body` while the listed symbols have no value or the given one. Afterwards their former values, definitions and attributes are back.
- The symbols themselves are not renamed. That is dynamic scoping: code called from the body sees the changed values. `Module` creates new symbols instead, and `With` inserts constants.
- If the result still contains a symbol without a value in the block, it is evaluated again outside and takes the outer value.
- `Return[v, Block]` leaves the block with the value `v`.
- Attributes: `HoldAll`, `Protected`.

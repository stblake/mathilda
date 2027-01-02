### Worked examples

```mathematica
In[1]:= k = 5; old = k--; {old, k}  (* The value is the old one; the variable changes afterwards *)
In[2]:= k = 5; {k--, k--, k}  (* Each use sees the effect of the one before *)
In[3]:= list = {10, 20, 30}; list[[2]]--; list  (* One part of a list *)
In[4]:= list--; list  (* A whole list: the subtraction threads *)
In[5]:= n["a"] = 3; n["a"]--; n["a"]  (* An indexed value *)
In[6]:= stock = <|"nut" -> 4, "bolt" -> 9|>; stock["nut"]--; stock  (* One entry of an association *)
In[7]:= i = 1; v = {7, 7, 7}; v[[i++]]--; {i, v}  (* The index is evaluated once, so i advances once *)
In[8]:= p = 2 q; p--; p  (* Symbolic values work the same way *)
In[9]:= Quiet[Check[nothing--, "no value to change"]]  (* A symbol without a value gives Decrement::rvalue *)
In[10]:= c = 3; steps = {}; While[c-- > 0, AppendTo[steps, c]]; steps  (* The test sees the old value and the body the new one *)
In[11]:= Attributes[Decrement]
```

### Notes

- `x--` subtracts 1 from `x` and gives the value `x` had before. `--x` (`PreDecrement`) gives the new value. Use `x -= d` (`SubtractFrom`) for a step other than 1.
- The argument must be something with a value that can be assigned: a symbol, a part `x[[i]]`, an indexed value `f[i]`, an entry of an association, or a list of these. Otherwise `Decrement::rvalue` is issued and the expression stays as it is.
- Attributes: `HoldFirst`, `Protected`.

### Worked examples

```mathematica
In[1]:= i = 5; old = i++; {old, i}  (* The value is the old one; the variable changes afterwards *)
In[2]:= i = 1; {i++, i++, i}  (* Each use sees the effect of the one before *)
In[3]:= list = {10, 20, 30}; list[[3]]++; list  (* One part of a list *)
In[4]:= list++; list  (* A whole list: the addition threads *)
In[5]:= i = 1; v = {7, 7, 7}; v[[i++]]++; {i, v}  (* The index is evaluated once, so i advances once *)
In[6]:= count = <||>; Do[count[c] = Lookup[count, c, 0]; count[c]++, {c, Characters["banana"]}]; count  (* Counting letters *)
In[7]:= {a, b} = {1, 2}; {a, b}++; {a, b}  (* Several variables at once *)
In[8]:= r = 1/2; r++; r  (* Exact values stay exact *)
In[9]:= Quiet[Check[nothing++, "no value to change"]]  (* A symbol without a value gives Increment::rvalue *)
In[10]:= For[j = 0; s = 0, j < 5, j++, s += j^2]; {s, j}  (* The usual step of a For loop *)
In[11]:= Attributes[Increment]
```

### Notes

- `x++` adds 1 to `x` and gives the value `x` had before. `++x` (`PreIncrement`) gives the new value. Use `x += d` (`AddTo`) for a step other than 1.
- The argument must be something with a value that can be assigned: a symbol, a part `x[[i]]`, an indexed value `f[i]`, an entry of an association, or a list of these. Otherwise `Increment::rvalue` is issued and the expression stays as it is.
- Attributes: `HoldFirst`, `Protected`.

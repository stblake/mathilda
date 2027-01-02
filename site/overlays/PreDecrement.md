### Worked examples

```mathematica
In[1]:= m = 5; new = --m; {new, m}  (* The value is the new one *)
In[2]:= m = 5; {--m, m--, m}  (* Compare the postfix form, which gives the value before the change *)
In[3]:= list = {10, 20, 30}; {--list[[1]], list}  (* One part of a list *)
In[4]:= --list  (* A whole list: the subtraction threads *)
In[5]:= n[1] = 8; --n[1]; n[1]  (* An indexed value *)
In[6]:= t = 1.5; --t
In[7]:= p = q^2; --p  (* Symbolic values work the same way *)
In[8]:= c = 4; steps = {}; While[--c > 0, AppendTo[steps, c]]; steps  (* The test already sees the new value *)
In[9]:= Quiet[Check[--nothing, "no value to change"]]  (* A symbol without a value gives PreDecrement::rvalue *)
In[10]:= FullForm[Hold[--x]]
In[11]:= Attributes[PreDecrement]
```

### Notes

- `--x` subtracts 1 from `x` and gives the new value; it does the same as `x = x - 1`. `x--` (`Decrement`) gives the old value.
- The argument must be something with a value that can be assigned: a symbol, a part `x[[i]]`, an indexed value `f[i]`, an entry of an association, or a list of these. Otherwise `PreDecrement::rvalue` is issued and the expression stays as it is.
- Attributes: `HoldFirst`, `Protected`.

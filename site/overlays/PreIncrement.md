### Worked examples

```mathematica
In[1]:= j = 5; new = ++j; {new, j}  (* The value is the new one *)
In[2]:= j = 0; {++j, ++j, j++, j}  (* The postfix form j++ gives the value before the change *)
In[3]:= list = {1, 2}; {++list[[1]], list}  (* One part of a list *)
In[4]:= ++list  (* A whole list: the addition threads *)
In[5]:= n["x"] = 41; ++n["x"]  (* An indexed value *)
In[6]:= p = 2 a; ++p  (* Symbolic values work the same way *)
In[7]:= c = 0; While[++c < 5]; c  (* The test sees the new value, so the loop stops at 5 *)
In[8]:= c = 0; While[c++ < 5]; c  (* With the postfix form it goes one further *)
In[9]:= counter = Module[{k = 0}, (++k) &]; {counter[], counter[], counter[]}  (* A counter with private state *)
In[10]:= Quiet[Check[++nothing, "no value to change"]]  (* A symbol without a value gives PreIncrement::rvalue *)
In[11]:= Attributes[PreIncrement]
```

### Notes

- `++x` adds 1 to `x` and gives the new value; it does the same as `x = x + 1`. `x++` (`Increment`) gives the old value.
- The argument must be something with a value that can be assigned: a symbol, a part `x[[i]]`, an indexed value `f[i]`, an entry of an association, or a list of these. Otherwise `PreIncrement::rvalue` is issued and the expression stays as it is.
- Attributes: `HoldFirst`, `Protected`.

### Worked examples

```mathematica
In[1]:= stock = <|"apples" -> 3, "pears" -> 0, "plums" -> 7|>;
In[2]:= KeyDropFrom[stock, "pears"]  (* Gives the new association *)
In[3]:= stock  (* The variable itself has changed *)
In[4]:= KeyDropFrom[stock, {"apples", "plums"}]  (* Several keys at once *)
In[5]:= a = <|1 -> x, 2 -> y|>; KeyDropFrom[a, 3]  (* A key that is not there is ignored *)
In[6]:= b = a; KeyDropFrom[a, 1]; {a, b}  (* Another variable with the same value is not affected *)
In[7]:= KeyDrop[b, 1]; b  (* KeyDrop only returns a result and leaves b alone *)
In[8]:= b[2] =.; b  (* Another way to remove one key *)
In[9]:= cache = <||>; Do[cache[n] = n^2; If[Length[cache] > 3, KeyDropFrom[cache, First[Keys[cache]]]], {n, 6}]; cache  (* Keep the three newest entries *)
In[10]:= Attributes[KeyDropFrom]
```

### Notes

- The first argument must be a symbol whose value is an association. It is held, so that the variable and not its value is changed.
- A variable without a value gives the message `KeyDropFrom::rvalue`. If the value is not an association the call stays unevaluated.
- A list as second argument is a list of keys. To remove a key that is itself a list, put it in another list.
- See also `KeyDrop`, `AssociateTo`, `KeyTake`, `Unset`.

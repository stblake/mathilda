### Worked examples

```mathematica
In[1]:= ToBoxes[Interpretation["about 3", Pi]]  (* The boxes of the display, together with the value *)
In[2]:= ToExpression[ToBoxes[Interpretation["about 3", Pi]]]  (* Used as input, the displayed text stands for the value *)
In[3]:= Interpretation[a, 1 + 1]  (* Both arguments are held *)
In[4]:= ToBoxes[Interpretation[1 + 1, 2 + 2]]  (* ToBoxes evaluates the display but not the value *)
In[5]:= MakeBoxes[Interpretation[1 + 1, 2 + 2]]  (* MakeBoxes evaluates neither *)
In[6]:= ToBoxes[Interpretation[Subscript[k, B], boltzmann]]  (* Show a subscript for a variable with a plain name *)
In[7]:= With[{v = 2.718281828}, ToExpression[ToBoxes[Interpretation[2.7, v]]]] - 2.7  (* Show a rounded number without losing digits *)
In[8]:= Interpretation[a, 5] + 1  (* During evaluation it is not replaced by the value *)
```

### Notes

`Interpretation[e, expr]` is displayed like `e` in a notebook. When that output is copied into new input, it means `expr`. It is used to give a short or
readable form to a long object. Options can follow the two arguments.

The wrapper has an effect only on display and on reading displayed output. In a text session it is printed as it is, and calculations treat it as an unknown
function. Insert computed values with `With`, because the arguments are held.

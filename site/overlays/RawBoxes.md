### Worked examples

```mathematica
In[1]:= ToBoxes[RawBoxes[SubscriptBox["x", "1"]]]  (* The boxes appear unchanged in the layout *)
In[2]:= ToBoxes[y + RawBoxes[SubscriptBox["x", "1"]]]  (* Inside a larger expression *)
In[3]:= ToBoxes[RawBoxes[RowBox[{"a", "+", "b"}]]^2]  (* Parentheses are added where they are needed *)
In[4]:= Format[arrow[x_]] := RawBoxes[OverscriptBox[ToBoxes[x], "→"]]; ToBoxes[arrow[p]]  (* The usual place: a Format definition *)
In[5]:= ToBoxes[arrow[p] + arrow[q]]  (* The format is used everywhere *)
In[6]:= ToExpression[ToBoxes[RawBoxes[FractionBox["a", "b"]]]]  (* Read back, the boxes are ordinary input *)
In[7]:= RawBoxes["x"] + 1  (* It is not an operator: during evaluation it stays as it is *)
In[8]:= RawBoxes[SqrtBox["x"]][[1, 1]]  (* Parts can be taken *)
```

### Notes

`RawBoxes[boxes]` stands for boxes that are to be inserted into the display of an expression without conversion. Without it, `ToBoxes` would lay out an expression such as
`SubscriptBox["x", "1"]` as a function call. Use it on the right-hand side of a `Format` definition. To define boxes directly, give a
definition for `MakeBoxes`.

In a text session `RawBoxes` has no special display.

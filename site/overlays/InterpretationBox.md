### Worked examples

```mathematica
In[1]:= ToExpression[InterpretationBox["three", 3]]  (* The boxes show a word, the meaning is a number *)
In[2]:= MakeExpression[RowBox[{InterpretationBox["three", 3], "+", "x"}]]  (* As a part of a row *)
In[3]:= ToBoxes[Interpretation["three", 3]]  (* The form that Interpretation produces *)
In[4]:= InterpretationBox["a", 1 + 1]  (* The arguments are held *)
In[5]:= MakeExpression[InterpretationBox["a", 1 + 1]]  (* The stored expression is not evaluated when it is read *)
In[6]:= InterpretationBox["three", 3][[1]]  (* The visible boxes are the first part *)
In[7]:= Cases[ToBoxes[PaddedForm[2.5, {5, 2}]], InterpretationBox[_, v_, ___] :> v, Infinity]  (* Formatted numbers keep their full value in this way *)
In[8]:= MakeBoxes[big[v_], StandardForm] := InterpretationBox["BIG", big[v]]; ToExpression[ToBoxes[big[10^6]]]  (* In a layout of your own *)
```

### Notes

`InterpretationBox[boxes, expr]` is displayed as `boxes` and read as `expr`. It is the box form of `Interpretation`. Option rules may follow, such as `Editable -> False`.
Use it in a `MakeBoxes` definition when the display does not contain enough information to recover the expression.

The box is data for the display and for the functions that read boxes, `MakeExpression` and `ToExpression`. Evaluating it does nothing.

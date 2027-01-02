### Worked examples

```mathematica
In[1]:= DisplayForm[SuperscriptBox["x", "2"]]  (* A notebook shows a superscript; text output shows the expression *)
In[2]:= ToBoxes[DisplayForm[SuperscriptBox["x", "2"]]]  (* The boxes are used as they are, inside a tag *)
In[3]:= ToBoxes[SuperscriptBox["x", "2"]] === ToBoxes[DisplayForm[SuperscriptBox["x", "2"]]]  (* The wrapper makes a difference *)
In[4]:= ToBoxes[DisplayForm[x^2]]  (* An argument that is not a box is laid out in the usual way *)
In[5]:= ToBoxes[f[DisplayForm[SqrtBox["x"]]]]  (* As a part of an expression *)
In[6]:= MakeExpression[ToBoxes[DisplayForm[FractionBox["a", "b"]]]]  (* Reading the display gives what the boxes mean *)
In[7]:= ToExpression[FractionBox["6", "3"]]  (* To compute with boxes, convert them *)
In[8]:= DisplayForm[RowBox[{"a", "b"}]][[1]]  (* The boxes are the first part *)
```

### Notes

`DisplayForm[boxes]` tells a notebook to display boxes as the formula that they describe and not as an expression with heads such as `SuperscriptBox`. Use it to
check boxes that you build by hand. It has no effect on evaluation, and in a text session it is printed as it is.

`RawBoxes` is meant for use in `Format` definitions and adds no tag.

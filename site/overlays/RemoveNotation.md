### Worked examples

```mathematica
In[1]:= Notation[RowBox[{"<", a__, ">"}] ⟺ vec[a__]]; vec[1, 2]  (* A notation for input and output *)
In[2]:= RemoveNotation[RowBox[{"<", a__, ">"}] ⟸ vec[a__]]; vec[1, 2]  (* Remove the output direction *)
In[3]:= FullForm[<1, 2>]  (* Input still works *)
In[4]:= RemoveNotation[RowBox[{"<", a__, ">"}] ⟹ vec[a__]]; ToString[vec[1, 2]]  (* Remove the rest *)
In[5]:= Notation[SuperscriptBox[a_, "T"] ⟺ Transpose[a_]]; Transpose[q]  (* Another notation *)
In[6]:= FullForm[Hold[m^T]]  (* It is active in input *)
In[7]:= RemoveNotation[SuperscriptBox[a_, "T"] ⟺ Transpose[a_]]; Transpose[q]  (* Remove both directions *)
In[8]:= FullForm[Hold[m^T]]  (* The input is a power again *)
In[9]:= RemoveNotation[SuperscriptBox[a_, "T"] ⟺ Transpose[a_]]  (* Nothing is left to remove: a message and $Failed *)
In[10]:= Notation[RowBox[{a_, ".", b_}] ⟹ join[a_, b_]]; RemoveNotation[RowBox[{a_, ".", b_}] ⟹ join[a_, b_]]; {1, 2} . {3, 4}  (* The builtin meaning of the dot returns *)
```

### Notes

`RemoveNotation[boxes ⟺ expr]` removes a declaration made with `Notation`. Write the same boxes and the same expression; the names of the pattern variables
do not matter. The arrow selects what is removed: `⟺` both directions, `⟹` input, `⟸` output. Functions and their
definitions are not affected.

If no declaration matches, the message `RemoveNotation::notdef` is given and the result is `$Failed`. Declarations made inside `Block` need no
removal. For operators declared with `InfixNotation`, use `RemoveInfixNotation`.

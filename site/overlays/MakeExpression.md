### Worked examples

```mathematica
In[1]:= MakeExpression[SuperscriptBox["x", "2"]]  (* Read boxes; the result is held *)
In[2]:= MakeExpression["1 + 1"]  (* A string is one piece of input *)
In[3]:= ReleaseHold[MakeExpression["1 + 1"]]  (* Evaluate it *)
In[4]:= MakeExpression[FractionBox[RowBox[{"a", "+", "b"}], "c"]]  (* Nested boxes *)
In[5]:= MakeExpression[RowBox[{"f", "(", "x", ")"}], StandardForm]  (* Parentheses mean multiplication in StandardForm *)
In[6]:= MakeExpression[RowBox[{"f", "(", "x", ")"}], TraditionalForm]  (* In TraditionalForm they can mean a function call *)
In[7]:= MakeExpression[{"a b", SqrtBox["x"]}]  (* A list is read element by element *)
In[8]:= MakeExpression[ToBoxes[Sin[x]/x]]  (* The opposite of ToBoxes *)
In[9]:= MakeExpression[RowBox[{"1", "+"}]]  (* Incomplete input gives an ErrorBox around the wrong part *)
```

### Notes

`MakeExpression[boxes]` reads boxes as input and returns `HoldComplete[expr]`, so that nothing is evaluated. The second argument is `StandardForm`, the
default, or `TraditionalForm`; with any other form the call stays unevaluated. Input that cannot be read gives an `ErrorBox`.

`ToExpression[boxes]` reads and evaluates in one step. Notation declared with `Notation` and `InfixNotation` is understood.

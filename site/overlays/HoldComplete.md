### Worked examples

```mathematica
In[1]:= HoldComplete[1 + 1]  (* The argument is kept unevaluated *)
In[2]:= {Hold[Evaluate[1 + 1]], HoldComplete[Evaluate[1 + 1]]}  (* Evaluate has no effect inside HoldComplete *)
In[3]:= {Hold[Sequence[a, b]], HoldComplete[Sequence[a, b]]}  (* Nor is Sequence spliced *)
In[4]:= s /: Hold[s] = "upvalue"; s /: HoldComplete[s] = "upvalue"; {Hold[s], HoldComplete[s]}  (* An upvalue of an argument is used by Hold only *)
In[5]:= ReleaseHold[HoldComplete[1 + 1]]  (* Remove the wrapper and evaluate *)
In[6]:= ToExpression["1 + 1", InputForm, HoldComplete]  (* Read input without evaluating any of it *)
In[7]:= MakeExpression[RowBox[{"1", "+", "1"}]]  (* Boxes are read into HoldComplete *)
In[8]:= HoldComplete[a + a, b][[1]]  (* A part that is taken out evaluates *)
```

### Notes

`HoldComplete[expr]` keeps `expr` exactly as it is. `Hold` still splices `Sequence`, obeys
`Evaluate` and uses upvalues of its arguments; `HoldComplete` does none of these. Use it when
code must handle arbitrary input as data. `ReleaseHold` removes the wrapper.

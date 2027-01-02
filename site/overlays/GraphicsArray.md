### Worked examples

```mathematica
In[1]:= GraphicsArray[{Plot[Sin[x], {x, 0, 6}], Plot[Cos[x], {x, 0, 6}]}]  (* a plain list gives a row; a message says the name is obsolete *)
In[1]:= GraphicsArray[{{Plot[x, {x, 0, 1}]}, {Plot[x^2, {x, 0, 1}]}}]  (* a matrix gives a grid, here one column *)
In[1]:= Quiet[GraphicsArray[{Plot[x, {x, 0, 1}]}]] === GraphicsRow[{Plot[x, {x, 0, 1}]}]  (* the same result as GraphicsRow *)
In[1]:= Quiet[GraphicsArray[{{Plot[x, {x, 0, 1}]}}]] === GraphicsGrid[{{Plot[x, {x, 0, 1}]}}]  (* and as GraphicsGrid *)
In[1]:= Quiet[AbsoluteOptions[GraphicsArray[{{Plot[x, {x, 0, 1}], Plot[x, {x, 0, 1}]}}], PlotRange]]  (* cells of width 1 and a gap of 0.1 *)
In[1]:= Quiet[GraphicsArray[{Plot[x, {x, 0, 1}], Plot[1 - x, {x, 0, 1}]}, PlotLabel -> "two lines"]]  (* options apply to the whole picture *)
In[1]:= Quiet[GraphicsArray[{Plot[x^2, {x, 0, 1}], Null, Plot[x^3, {x, 0, 1}]}]]  (* Null leaves an empty place *)
In[1]:= Quiet[GraphicsArray[{1, 2}]]  (* numbers are not graphics: stays unevaluated *)
```

### Options

`GraphicsArray` has no options of its own. Options are passed to the resulting
[`Graphics`](Graphics.md); `Spacings` is accepted and ignored.

### Notes

`GraphicsArray` is an older name kept so that existing input works. It prints the message
`GraphicsArray::obs` and then acts as `GraphicsRow` for a list of graphics or `GraphicsGrid` for a matrix.
Use those two functions in new work; `Quiet` hides the message.

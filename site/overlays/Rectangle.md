### Worked examples

```mathematica
In[1]:= Graphics[Rectangle[{0, 0}, {3, 2}]]  (* lower left and upper right corners *)
In[1]:= Graphics[{Gray, Rectangle[{0, 0}, {4, 4}], Yellow, Rectangle[{1, 1}, {3, 3}]}]  (* later shapes cover earlier ones *)
In[1]:= Graphics[MapIndexed[{Hue[#2[[1]]/6.], Rectangle[{#2[[1]], 0}, {#2[[1]] + 0.8, #1}]} &, {3, 5, 2, 4}]]  (* a bar chart from four rectangles *)
In[1]:= Graphics[Table[{If[EvenQ[i + j], Black, LightGray], Rectangle[{i, j}, {i + 1, j + 1}]}, {i, 0, 7}, {j, 0, 7}]]  (* a chess board *)
In[1]:= AbsoluteOptions[Graphics[Rectangle[{1, 2}, {4, 8}]], PlotRange]  (* the corners set the plot range *)
```

### Notes

`Rectangle[{x1, y1}, {x2, y2}]` is a filled rectangle with sides parallel to the axes, given by two opposite
corners. Draw a `Line` through the four corners for an outline, and use `Polygon` for a rotated rectangle.

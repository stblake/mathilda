### Worked examples

```mathematica
In[1]:= blob = Image[{{0, 0, 0, 0, 0}, {0, 1, 1, 1, 0}, {0, 1, 1, 1, 0}, {0, 1, 1, 1, 0}, {0, 0, 0, 0, 0}}]; ImageData[DistanceTransform[blob, DistanceFunction -> ChessboardDistance]]  (* Distance to the background when a diagonal step costs 1 *)
In[2]:= corner = Image[{{0, 1, 1}, {1, 1, 1}, {1, 1, 1}}]; ImageData[DistanceTransform[corner, DistanceFunction -> ChessboardDistance]]  (* King moves from the one background pixel: the larger of the two coordinate differences *)
In[5]:= Table[Max[Abs[{i, j} - {2, 2}]], {i, 3}, {j, 3}]  (* The metric itself: one king move to each neighbour of the centre *)
In[3]:= ImageData[DistanceTransform[corner, DistanceFunction -> ManhattanDistance]]  (* For comparison, the sum of the two differences *)
In[4]:= ImageData[ImageCorrelate[Image[{{0., 0.2, 0.9}}, "Real"], {{0.2}}, ChessboardDistance]]  (* In ImageCorrelate: the largest difference between the neighbourhood and the kernel *)
```

### Notes

`ChessboardDistance` names the metric `Max[Abs[u - v]]`, the number of moves a chess king needs between two squares. It is a setting, not a function: `ChessboardDistance[u, v]` stays unevaluated. Use `Max[Abs[u - v]]` to compute the distance of two vectors.

It is accepted by `DistanceTransform` as the value of `DistanceFunction`, and by `ImageCorrelate` as the third argument. See also: `ManhattanDistance`, `EuclideanDistance`.

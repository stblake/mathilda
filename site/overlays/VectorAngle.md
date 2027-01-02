### Worked examples

```mathematica
In[1]:= VectorAngle[{1, 0}, {1, 1}]
In[2]:= VectorAngle[{1, 0, 0}, {0, 1, 0}]  (* Perpendicular vectors *)
In[3]:= VectorAngle[{1, 2}, {-2, -4}]  (* Opposite directions *)
In[4]:= VectorAngle[{1, 2, 3}, {4, 5, 6}]
In[5]:= VectorAngle[{1., 2., 3.}, {4., 5., 6.}]  (* In radians *)
In[6]:= VectorAngle[{1., 2.}, {2., 4.}]  (* Parallel vectors give zero, without a rounding error *)
In[7]:= VectorAngle[{1, 0}, {x, y}]  (* A general formula *)
In[8]:= N[VectorAngle[{1, 1, 1}, {1, 0, 0}]/Degree]  (* Between the diagonal and an edge of a cube, in degrees *)
In[9]:= VectorAngle[{1, 1, 1}, {-1, -1, 1}] == ArcCos[-1/3]  (* The bond angle of methane *)
In[10]:= With[{a = {0, 0}, b = {4, 0}, c = {0, 3}}, N[{VectorAngle[b - a, c - a], VectorAngle[a - b, c - b], VectorAngle[a - c, b - c]}]]  (* The angles of a 3-4-5 triangle *)
In[11]:= VectorAngle[{1, 0}, {0, 0}]  (* A zero vector has no direction, so this stays as it is *)
```

### Notes

- `VectorAngle[u, v]` is `ArcCos[u . v/(Norm[u] Norm[v])]`, between 0 and `Pi`. The order of the vectors does not matter and neither do their lengths.
- The two vectors must be lists of the same length. Otherwise, and for a zero vector, the call stays unevaluated.
- For a signed angle in the plane use `ArcTan[x, y]`.
- See also `Dot`, `Norm`, `ArcCos`, `Projection`.

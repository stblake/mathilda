### Worked examples

```mathematica
In[1]:= RotationMatrix[t]  (* the 2-D counterclockwise rotation by t *)
```

```mathematica
In[1]:= RotationMatrix[Pi/3]  (* exact angles give exact entries *)
```

```mathematica
In[1]:= RotationMatrix[t, {1, 0, 0}]  (* a 3-D rotation about an axis *)
```

```mathematica
In[1]:= RotationMatrix[Pi/2, {0, 0, 1}] . {1, 0, 0}  (* a quarter turn about z takes x to y *)
```

```mathematica
In[1]:= RotationMatrix[{{1, 2, 3}, {3, 2, 1}}]  (* the rotation taking one direction to another, rational with no radicals *)
```

```mathematica
In[1]:= RotationMatrix[{{1, 2, 3}, {3, 2, 1}}] . {1, 2, 3}  (* it maps the first vector onto the second *)
```

```mathematica
In[1]:= Simplify[Det[RotationMatrix[a, {1, 1, 1}]]]  (* a symbolic angle about an unnormalized axis: still a rotation *)
```

```mathematica
In[1]:= r = RotationMatrix[0.7, {1., 2., 2.}]; Norm[r . Transpose[r] - IdentityMatrix[3]] < 10^-12  (* machine input gives an orthogonal matrix *)
```

### Notes

- Forms: `RotationMatrix[t]` (2-D), `RotationMatrix[t, w]` (about the 3-D axis `w`), `RotationMatrix[{u, v}]` (taking the direction of `u` to that of `v`), and `RotationMatrix[t, {u, v}]` (in the plane of `u` and `v`).
- The 3-D forms use Rodrigues' formula without normalizing the axis, so rational vectors give rational matrices.
- Only 2-D and 3-D rotations are supported. An axis that is not of length 3 gives `RotationMatrix::v3d`. Anti-parallel 3-D vectors give `RotationMatrix::spln`.
- A symbolic axis is assumed real. There is no `Compile[]` lowering. Attributes: `Protected`.

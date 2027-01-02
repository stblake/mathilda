# RotationMatrix

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RotationMatrix[t]`**

the 2-D matrix {{Cos\[t\], -Sin\[t\]}, {Sin\[t\], Cos\[t\]}} rotating by t radians.

**`RotationMatrix[t, w]`**

the 3-D rotation by t counter-clockwise about the axis w.

**`RotationMatrix[{u, v}]`**

the 2-D or 3-D rotation taking the direction of u to that of v.

**`RotationMatrix[t, {u, v}]`**

the rotation by t in the plane of u and v, turning u toward v.

<details>
<summary>Notes</summary>

Exact input gives exact entries (Rodrigues' formula with the axis unnormalised).

</details>

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

The 2-D counterclockwise rotation by t

```mathematica
In[1]:= RotationMatrix[t]
Out[1]= {{Cos[t], -Sin[t]}, {Sin[t], Cos[t]}}
```

Exact angles give exact entries

```mathematica
In[2]:= RotationMatrix[Pi/3]
Out[2]= {{1/2, -1/2 Sqrt[3]}, {1/2 Sqrt[3], 1/2}}
```

A 3-D rotation about an axis

```mathematica
In[3]:= RotationMatrix[t, {1, 0, 0}]
Out[3]= {{1, 0, 0}, {0, Cos[t], -Sin[t]}, {0, Sin[t], Cos[t]}}
```

A quarter turn about z takes x to y

```mathematica
In[4]:= RotationMatrix[Pi/2, {0, 0, 1}] . {1, 0, 0}
Out[4]= {0, 1, 0}
```

The rotation taking one direction to another, rational with no radicals

```mathematica
In[5]:= RotationMatrix[{{1, 2, 3}, {3, 2, 1}}]
Out[5]= {{16/21, 4/21, 13/21}, {-8/21, 19/21, 4/21}, {-11/21, -8/21, 16/21}}
```

It maps the first vector onto the second

```mathematica
In[6]:= RotationMatrix[{{1, 2, 3}, {3, 2, 1}}] . {1, 2, 3}
Out[6]= {3, 2, 1}
```

A symbolic angle about an unnormalized axis: still a rotation

```mathematica
In[7]:= Simplify[Det[RotationMatrix[a, {1, 1, 1}]]]
Out[7]= 1
```

Machine input gives an orthogonal matrix

```mathematica
In[8]:= r = RotationMatrix[0.7, {1., 2., 2.}]; Norm[r . Transpose[r] - IdentityMatrix[3]] < 10^-12
Out[8]= True
```

## Algorithm

RotationMatrix -- 2-D and 3-D rotation matrices.

```text
  RotationMatrix[t]              {{Cos t, -Sin t}, {Sin t, Cos t}}
  RotationMatrix[{u, v}]         2-D or 3-D: the rotation taking the
                                 direction of u to that of v, in the plane
                                 they span (by the angle between them)
  RotationMatrix[t, w]           3-D: rotation by t about the axis w
                                 (counter-clockwise looking down w)
  RotationMatrix[t, {u, v}]      rotation by t in the plane of u and v, in
                                 the sense that turns u toward v
```

Every 3-D form is Rodrigues' formula with the axis left UNNORMALISED, so an exact input gives an exact matrix without a radical it does not need:

```text
  R = c I + (s / |w|) [w]x + ((1 - c) / w.w) w w^T,
```

and for {u, v}: w = u x v, c = u.v / N, s / |w| = 1 / N, N = Sqrt[(u.u)(v.v)] -- RotationMatrix[{{1,2,3},{3,2,1}}] is all rationals (16/21, ...).

The entries are built as expressions and evaluated, so symbolic angles and

```text
vectors work.  Deliberate difference: a symbolic axis is taken to be real
```

(the reference's general form carries Conjugate[] of each component); for

```text
real input the two agree.  Only 2-D and 3-D are supported (n-D stays
```

unevaluated).

Messages, as in the reference: RotationMatrix::inpf (not a scalar or a pair of vectors), ::v3d (an axis not of length 3), ::spln (u, v do not define a

```text
plane: anti-parallel 3-D vectors).  No numeric fast path: the result is a
```

small matrix, not an element-wise numeric map (documented EXEMPT).

Attributes: Protected.

## Implementation notes

**Algorithm.** `builtin_rotationmatrix` builds the entries as expressions and evaluates them, so exact, symbolic and machine angles all work. `RotationMatrix[t]` is `rm_2d(Cos[t], Sin[t])`. `RotationMatrix[{u, v}]` calls `rm_two_vectors`, which handles 2-D and 3-D and rotates the direction of `u` onto that of `v`. `RotationMatrix[t, w]` calls `rm_axis` (3-D only, `::v3d` otherwise). `RotationMatrix[t, {u, v}]` rotates in the plane of `u` and `v`, turning `u` toward `v`. In 2-D this flips the sign of `t` when `u × v < 0`, and in 3-D it uses the axis `u × v` (`rm_cross`). Every 3-D form is Rodrigues' formula with the axis left unnormalised: `R = c I + (s/|w|) [w]× + ((1 − c)/w.w) w wᵀ`. For a vector pair, `c = u.v/N`, `s/|w| = 1/N` and `N = Sqrt[(u.u)(v.v)]`, so rational input gives a rational matrix without an unnecessary radical. Anti-parallel 3-D vectors give `::spln`, and a list that is neither a scalar nor a vector pair gives `::inpf`.

**Data structures.** Small helper constructors (`rm_add`, `rm_mul`, `rm_pow`, `rm_div`, `rm_sqrt`, `rm_dot`) build `Expr` trees, and `rm_3d` assembles the nine entries.

**Complexity / limits.** Constant work. Only 2-D and 3-D rotations are supported, and `n`-D input stays unevaluated. A symbolic axis is assumed real, with no `Conjugate`. There is no numeric fast path or `Compile[]` lowering, because the result is a small matrix rather than an element-wise map. This is listed as a deliberate exemption.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [NDArray](../../linear-algebra/NDArray/), [Compile](../../control-flow/Compile/)

- Source: [`src/linalg/rotationmatrix.c`](https://github.com/stblake/mathilda/blob/main/src/linalg/rotationmatrix.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_eigensystem.c`](https://github.com/stblake/mathilda/blob/main/tests/test_eigensystem.c)
- Tests: [`tests/test_plot3d_styles.c`](https://github.com/stblake/mathilda/blob/main/tests/test_plot3d_styles.c)
- Tests: [`tests/test_rotationmatrix.c`](https://github.com/stblake/mathilda/blob/main/tests/test_rotationmatrix.c)

## Notes & additional examples

### Notes

- Forms: `RotationMatrix[t]` (2-D), `RotationMatrix[t, w]` (about the 3-D axis `w`), `RotationMatrix[{u, v}]` (taking the direction of `u` to that of `v`), and `RotationMatrix[t, {u, v}]` (in the plane of `u` and `v`).
- The 3-D forms use Rodrigues' formula without normalizing the axis, so rational vectors give rational matrices.
- Only 2-D and 3-D rotations are supported. An axis that is not of length 3 gives `RotationMatrix::v3d`. Anti-parallel 3-D vectors give `RotationMatrix::spln`.
- A symbolic axis is assumed real. There is no `Compile[]` lowering. Attributes: `Protected`.

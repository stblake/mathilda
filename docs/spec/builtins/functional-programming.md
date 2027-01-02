# Functional Programming

## Distribute
Implements the distributive law for operators `f` and `g`.
- `Distribute[expr]`: distributes the head of `expr` over `Plus` appearing in any of its arguments.
- `Distribute[expr, g]`: distributes over `g`.
- `Distribute[expr, g, f]`: performs the distribution only if the head of `expr` is `f`.
- `Distribute[expr, g, f, gp, fp]`: gives `gp` and `fp` in place of `g` and `f` respectively in the result of the distribution.

**Features**:
- `Protected`.
- `Distribute` explicitly constructs the complete result of a distribution; `Expand`, on the other hand, builds up results iteratively, simplifying at each stage.
- For pure products, `Distribute` gives the same results as `Expand`.
- A visible `NDArray`, as the expression or as one of its arguments,
  distributes as its List does: `Distribute[NDArray[{{1, 2}, {3, 4}}], List]`
  is `NDArray[{{1, 3}, {1, 4}, {2, 3}, {2, 4}}]`.

```mathematica
In[1]:= Distribute[(a + b) . (x + y + z)]
Out[1]= a . x + a . y + a . z + b . x + b . y + b . z

In[2]:= Distribute[f[a + b, c + d + e]]
Out[2]= f[a, c] + f[a, d] + f[a, e] + f[b, c] + f[b, d] + f[b, e]

In[3]:= Distribute[(a + b + c) (u + v), Plus, Times]
Out[3]= a u + a v + b u + b v + c u + c v

In[4]:= Distribute[{{a, b}, {x, y, z}, {s, t}}, List]
Out[4]= {{a, x, s}, {a, x, t}, {a, y, s}, {a, y, t}, {a, z, s}, {a, z, t}, {b, x, s}, {b, x, t}, {b, y, s}, {b, y, t}, {b, z, s}, {b, z, t}}

In[5]:= Distribute[{{}, {a}}, {{}, {b}}, {{}, {c}}, List, List, List, Join]
Out[5]= {{}, {c}, {b}, {b, c}, {a}, {a, c}, {a, b}, {a, b, c}}
```

## Pure Functions (Function, &)
`Function` is a pure (or "anonymous") function, analogous to $\lambda$ in LISP.
- `Function[body]` or `body &`: A pure function where formal parameters are `#` (or `#1`), `#2`, etc.
- `Function[x, body]` or `Function[{x1, x2, ...}, body]`: A pure function with named local formal parameters.
- `Function[params, body, attrs]`: A pure function treated as having the evaluation attributes `attrs`.
- `Function[Null, body, attrs]`: Slot form (`#`, `##`, etc.) with evaluation attributes.
- `Slot` (`#`): Represents the first argument. `#n` represents the $n$-th argument.
- `SlotSequence` (`##`): Represents all arguments sequence. `##n` represents all arguments starting from the $n$-th; it is the empty sequence when exactly $n-1$ arguments are supplied (`{##}&[]` is `{}`; audit SlotSequence#1).
- `#0` stands for the pure function itself, so `If[# == 0, 1, # #0[# - 1]] &[5]` is `120` (audit Function#1, Slot#1).
- `Slot` and `SlotSequence` have the attributes `{NHoldAll, Protected}`: `N[(2 + #) &, 20]` numericalises the body to `2.0000000000000000000 + #1 &`, never the slot index (before v0.6574 it became `Slot[1.000...]`, which no call can fill).

**Features**:
- **Lexical parameter binding**: named parameters are substituted into the body before evaluation (not bound via the global symbol table). This means held references to a parameter (for example `Unevaluated[x]` inside the body) see the substituted expression rather than the raw symbol.
- **No Hold by default**: the default `Function` has no hold attributes, so its arguments are evaluated before substitution, matching the reference. `(Hold[#]&)[1+2]` gives `Hold[3]`, not `Hold[1 + 2]`.
- **3-argument form attributes**: `Function[params, body, attrs]` can assign any of the standard evaluator attributes. Recognised attributes include `HoldFirst`, `HoldRest`, `HoldAll`, `HoldAllComplete`, `Listable`, `Flat`, `Orderless`, `OneIdentity`, `NumericFunction`, `SequenceHold`, `NHoldRest`. `attrs` may be a single attribute symbol or a list.
- `Slot` parameters are positionally mapped to arguments provided. Remaining arguments are ignored.
- Pure functions can be assigned to variables (e.g., `f = #^2 &`) and applied over lists (e.g., `f /@ {1, 2, 3}`).
- Properly scopes nested `Function` expressions: named inner variables shadow outer ones, and unnamed inner functions establish a new scope for `#` slots.
- **Capture-avoiding**: a nested `Function`, `Module` or `With` whose local occurs in an argument being substituted is alpha-renamed first, so `Function[x, Function[y, x + y]][y]` is `Function[y$n, y + y$n]` and `Function[x, With[{y = 2}, x + y]][y]` is `2 + y` (audit Function#2, Function#3). A `Module`/`With` that binds a parameter shadows it in its body; its init values still see the argument.

```mathematica
In[1]:= Function[u, 3 + u][x]
Out[1]= 3 + x

In[2]:= (#1^2 + #2^4)&[x, y]
Out[2]= x^2 + y^4

In[3]:= f[X, ##, Y, ##]&[a, b, c]
Out[3]= f[X, a, b, c, Y, a, b, c]

In[4]:= Function[{x}, Length[Unevaluated[x]], {HoldAll}][1+1+1]
Out[4]= 3

In[5]:= Function[{x}, Length[Unevaluated[x]]][1+1+1]
Out[5]= 0

In[6]:= (Hold[#]&)[1+2]
Out[6]= Hold[3]

In[7]:= Function[{a, b}, {Length[Unevaluated[a]], Length[Unevaluated[b]]}, HoldFirst][1+2+3, 4+5+6]
Out[7]= {3, 0}
```

## Named slots (#name, Slot["name"])
A named slot reads a key of the association a pure function is applied to.
- `#name` is `Slot["name"]`, where `name` is a letter or `$` followed by letters,
  digits, `$` or context marks (`` ` ``).
- `#"string"` is `Slot["string"]` for keys that are not plain names.
- `(... #name ...) &[assoc]` substitutes `assoc["name"]` for each named slot.

**Features**:
- Parsed exactly as the reference lexer does: `#1a` is still `#1*a`,
  `##a` is `##*a`, and `#a_b` is `#a*_b`; `#`, `#n`, `##` and `##n` are unchanged.
- Lookup uses the association's O(1) key index. `#a` reads the string key
  `"a"`, never the symbol key `a`.
- Named and numbered slots mix: `{#a, #} &[assoc]` gives `{assoc["a"], assoc}`.
- A slot that cannot be filled stays in place with a message, as in
  the reference: `Function::slota` when the association lacks the key,
  `Function::slot1` when the first argument is not an association.
- Printing round-trips: `Slot["a"]` prints as `#a` (`#"a b"` when quoting is
  needed); `FullForm` shows `Slot["a"]`.
- `Compile[]` does not lower named slots; such bodies run in the interpreter.

```mathematica
In[1]:= #a + #b &[<|"a" -> 1, "b" -> 2|>]
Out[1]= 3

In[2]:= Select[{<|"a" -> 1|>, <|"a" -> 3|>}, #a > 2 &]
Out[2]= {<|"a" -> 3|>}

In[3]:= #"first name" &[<|"first name" -> "Ada"|>]
Out[3]= "Ada"

In[4]:= FullForm[Hold[#name]]
Out[4]= Hold[Slot["name"]]

In[5]:= #a + #b &[<|"a" -> 1|>]
Function::slota: Named slot b in #a + #b & cannot be filled from <|"a" -> 1|>.
Out[5]= 1 + #b
```

## Operator forms (h[o][x])
Many heads have a curried "operator form": the call without its data argument
stays inert, and applying it to one expression supplies that argument.
- `h[o][x]` evaluates `h[x, o]` for the data-first heads below.
- `h[f][x]` evaluates `h[f, x]` for `Map`, `Apply`, `KeyMap`, `KeyValueMap`,
  `AssociationMap`.
- `Insert[e, n][x]` is `Insert[x, e, n]`; `TakeLargestBy[f, n][x]` and
  `TakeSmallestBy[f, n][x]` are `TakeLargestBy[x, f, n]` / `TakeSmallestBy[x, f, n]`.

**Features**:
- One generic mechanism (`src/opform.c`): each head registers its operator
  arity and the position of the data argument; the evaluator consults the table
  for a call `h[o...][x]` whose head is a registered symbol. Other modules add
  heads with `opform_register(head, min_ops, max_ops, insert_at)` from
  `src/opform.h`, and the head's docstring gains an "Operator form:" line.
- Data-first heads: `Select`, `SelectFirst`, `AllTrue`, `AnyTrue`, `NoneTrue`,
  `Lookup`, `KeyTake`, `KeyDrop`, `KeySelect`, `KeySortBy`, `KeyExistsQ`,
  `KeyMemberQ`, `KeyFreeQ`, `FreeQ`, `GroupBy`, `CountsBy`, `Merge`,
  `DeleteDuplicatesBy`, `ReplaceAll`, `Replace`, `ReplacePart`, `Append`,
  `Prepend`, `Delete`, `TakeLargest`, `TakeSmallest`. (`Cases`, `DeleteCases`,
  `Count`, `Position`, `Extract`, `MemberQ`, `MapAt`, `SortBy`, `MaximalBy`,
  `MinimalBy` already had operator forms.)
- Only forms that exist in the reference are registered: `Take[2][l]`,
  `Lookup[k, d][a]` and `Select[crit, n][l]` stay unevaluated, as they do there.
- Exactly one data argument: `Select[OddQ][x, y]` is left alone.
- If the rewritten call does not evaluate, the curried form is kept
  (`KeyValueMap[f][{1}]` stays `KeyValueMap[f][{1}]`).
- User-defined heads are unaffected: `f[1][2]` stays `f[1][2]`.

```mathematica
In[1]:= Select[OddQ][<|"a" -> 1, "b" -> 2, "c" -> 3|>]
Out[1]= <|"a" -> 1, "c" -> 3|>

In[2]:= Map[Lookup["a"], {<|"a" -> 1|>, <|"a" -> 2|>}]
Out[2]= {1, 2}

In[3]:= GroupBy[OddQ][{3, 1, 4, 1, 5}]
Out[3]= <|True -> {3, 1, 1, 5}, False -> {4}|>

In[4]:= KeyTake[{"a", "c"}][<|"a" -> 1, "b" -> 2, "c" -> 3|>]
Out[4]= <|"a" -> 1, "c" -> 3|>

In[5]:= Insert[x, 2][{a, b, c}]
Out[5]= {a, x, b, c}

In[6]:= Apply[f][{1, 2}]
Out[6]= f[1, 2]

In[7]:= TakeLargestBy[Minus, 2][{3, 1, 4, 1, 5}]
Out[7]= {1, 1}

In[8]:= Select[OddQ]
Out[8]= Select[OddQ]
```

## InterpolatingFunction

**Audit wave 6.** `InputForm` prints the object in full (a machine-data table as the boxed `{{c, v}, ...}` the constructor reads), so `ToExpression[ToString[InputForm[f]]]` is the same function; `StandardForm` keeps `InterpolatingFunction[domain, <>]`.

`InterpolatingFunction[domain, table]` represents an approximate function
whose values are found by interpolation, and — like `Function` — is evaluated
by applying it to arguments. Any number of real arguments (dimensions) is
supported.

Attributes `{HoldAll, NHoldAll, Protected}`: `N` and `SetPrecision` leave the
object's data alone (only the arguments of a call `ifun[x]` are numericalized),
so `SetPrecision[k[x, y] ifun[y], 25]` is still a valid integrand. The value at
an arbitrary-precision argument has the precision of the data: a machine table
gives a machine number (computed by the double kernels), a table of `p`-digit
values a `p`-digit number. An exact numeric argument that is not a rational
(`ifun[Pi]`, `ifun[1/2 + 2 Pi]`, `ifun[Sqrt[2]]`) is evaluated at its value
taken at the data's precision, as an exact rational is; a complex argument is
left unevaluated.

- `domain`: one interval per dimension, `{{x1min, x1max}, ..., {xmmin, xmmax}}`.
  The number of intervals `m` is the dimensionality.
- `table`: the data points, `{{coord1, val1}, {coord2, val2}, ...}`. For `m = 1`
  each `coord` is a scalar `x`; for `m ≥ 2` each `coord` is a list
  `{x1, ..., xm}`. The points must fill the Cartesian product of the
  per-dimension grids (a full tensor grid). Points may be given in any order;
  they are sorted by abscissa internally.
- `InterpolatingFunction[...][x1, ..., xm]` returns the interpolated value.
- **Jumps (1-D).** A repeated abscissa in a 1-D table, `{..., {{t}, left...},
  {{t}, right...}, ...}`, is a discontinuity at `t`: the object is evaluated on
  the piece between consecutive jumps that contains `x`, right-continuous at
  the jump (the last piece is closed at the domain end). An `NDSolve` solution
  through a `WhenEvent` state reset is stored this way, as in the reference.
- `InterpolatingFunction[domain, table, {d1, ..., dm}]` is the optional
  derivative-annotated form (see **Derivatives**).

**Method**: tensor-product piecewise-polynomial interpolation of default
order 3 (cubic) in every dimension. For a query point the bracketing interval
is found in each dimension and a sliding window of `order + 1` consecutive grid
points, centred on that interval, is selected; the value is the tensor product
of the per-dimension Newton divided-difference polynomials. The order drops to
`min(3, n_k - 1)` when a dimension has fewer than four grid points (two →
linear, three → quadratic). The windowing reproduces the reference's default
piecewise interpolant.

**Machine fast path (1-D).** A 1-D, scalar-valued, machine-precision object —
every `NDSolve` solution of an ODE, every `Interpolation` of `{x, y}` data — is
turned into its piecewise polynomial once, and evaluating it at a point is an
interval bracket (the previous call's interval is tried first, so a monotone
sweep never searches) and a Horner loop, with no expression allocated and no
walk over the table: about 0.3 µs per interpreted `ifun[x]`, whatever the
table size. The parsed table is kept per table (by identity, several at once), so the
interpolants of a system evaluated in turn — `x[t] /. sol` with `sol` the rule
list of three unknowns, which evaluates all three — no longer rebuild each
other's grids (issue #205: `Plot[x[t] /. sol, {t, 0, 20}]` went from 3 s to
13 ms). The form per method: the default sliding-window Newton polynomial as
per-segment monomial coefficients; a two-point Hermite interpolant (supplied
derivatives, or `Method -> "Hermite"`'s finite-difference slopes) in its basis
form with the node data as doubles; a natural or periodic cubic spline from
second derivatives solved once. Periodic default-method, array-valued,
multi-dimensional and arbitrary-precision objects take the general path.

**One helper, every surface.** The scalar call `ifun[x]`, the batch call
`ifun[array]` / `ifun[NDArray[...]]`, `Map[ifun, packed]` and `Compile[]` all call
the same machine helper, so they agree bit for bit. Applying a 1-D interpolant to
an array of query points evaluates every point in one C loop over the buffers
and returns a packed result (an `NDArray` for an `NDArray` argument), the
counterpart of numpy/scipy's `cs(array)`; `Map[ifun, packed]` takes the same loop
and still gives one `dmval` per out-of-domain element, as one call per element
does. Threads over derivatives (`ifun'[array]`) and every method above.

**Compile.** An applied 1-D interpolant lowers in `Compile[]` — `ifun[x]`,
`ifun'[x]`, `Derivative[n][ifun][x]` with the object injected by `With` or
`Evaluate`, and, in auto-compiled bodies (`Table`, `NIntegrate`, `FindRoot`,
`Plot`, `NMinimize`), `f[x]` with `f` a global holding the object — to one opcode
at a scalar argument and one buffer call at a rank-1 one, so a numeric body that
uses an interpolant is compiled whole instead of falling back to the interpreter
at every sample. `CompileDiagnostics[{{q, _Real}}, g[q]]` and
`CompileDiagnostics[{{v, _Real, 1}}, g[v]]` both report `Compiled -> True`; a
compiled out-of-domain call emits `InterpolatingFunction::dmval` as the
interpreter does. Objects outside the fast form are not lowered.

**Derivatives**: `Derivative[d1, ..., dm][InterpolatingFunction[...]]` (and so
`ifun'`, `D[ifun[x], x]`, `D[f[x,y], {x,2}]`, etc.) returns another
`InterpolatingFunction` carrying the accumulated derivative orders — exactly as
in the reference. When applied it evaluates the mixed partial
`∂^{d1}_{x1} ... ∂^{dm}_{xm}` of the windowed interpolant. Orders are additive
across repeated differentiation, and an order beyond the local polynomial
degree yields `0`.

**Properties**: `ifun["prop"]` queries the object instead of evaluating it.

| Property | Result |
|---|---|
| `"Domain"` | `{{x1min, x1max}, ...}`, one interval per dimension |
| `"Coordinates"` | `{{x1 abscissae...}, {x2 abscissae...}, ...}`, ascending |
| `"Grid"` | the tensor of grid points `{x1, ..., xm}` (shape `n1 × ... × nm × m`) |
| `"ValuesOnGrid"` | the tensor of tabulated values (shape `n1 × ... × nm`) |
| `"InterpolationOrder"` | `{o1, ..., om}`: the explicit order, else `2K+1` for `K` supplied derivatives (Hermite), else `min(3, n_k - 1)` |
| `"Properties"` | the list of property names |

Coordinates keep the type they were tabulated with (exact data stays exact). An
unknown property leaves the call unevaluated. For an `NDSolve` solution,
`"Domain"` is where the integration actually reached: a solution stopped at a
singularity reports the stopping point (`y' == 1 + y^2, y(0) == 0` gives
`{{0., 1.5708}}`).

**Semantics**:
- An *exact* argument tuple (Integer/Rational) coinciding with a grid node
  returns that node's stored value exactly (value queries only).  Any other
  query returns a machine real for machine data.  On arbitrary-precision data
  an exact or arbitrary-precision argument gives a number at the data's (or
  the argument's, if lower) precision, and a machine-number argument gives a
  machine number, computed at the data's precision and rounded once.
- An argument outside `domain` is extrapolated from the nearest window, and an
  `InterpolatingFunction::dmval` warning is issued (at machine and at
  arbitrary precision alike, so `Check` sees it).  A one-dimensional
  arbitrary-precision table with derivatives at every node (an `NDSolve`
  solution at `WorkingPrecision`) continues the last interval's two-point
  interpolant unless it departs from the end node's own Taylor polynomial
  `sum_a y^(a)(x_e) (x - x_e)^a / a!` by more than that polynomial's last two
  terms; then the Taylor polynomial is returned.  Near a singularity just past
  the data the interpolant's degree `2K+1` amplifies the data by
  `((x - x_e)/h)^(2K+1)` and nothing of it is left a few widths out, while for
  an analytic continuation it is the better of the two.
- A symbolic argument, a wrong number of arguments (≠ `m`), or a malformed
  object (fewer than two grid points in a dimension, an incomplete tensor grid,
  non-numeric data) leaves the application unevaluated.
- In standard output only the `domain` is shown; the rest is abbreviated as
  `<>`. `FullForm` reveals the full structure.

Attributes: `{HoldAll, NHoldAll, Protected}` (see above).

```mathematica
In[1]:= ifun = InterpolatingFunction[{{0, 5}}, {{0,0},{1,1},{2,3},{3,4},{4,3},{5,0}}]
Out[1]= InterpolatingFunction[{{0, 5}}, <>]

In[2]:= ifun[2.5]
Out[2]= 3.6875

In[3]:= ifun[2]
Out[3]= 3

In[4]:= ifun'[2.5]
Out[4]= 1.04167

In[5]:= f = InterpolatingFunction[{{0, 4}, {0, 4}}, {{{0,0},0}, ..., {{4,4},80}}];
        f[1.5, 2.5]              (* tensor-product 2-D interpolation *)
Out[5]= 17.875

In[6]:= Derivative[0, 1][f][1.5, 2.5]
Out[6]= 18.75
```

**Mesh functions.** The solutions of `NDSolve` over a region and the
eigenfunctions of `NDEigensystem` are `InterpolatingFunction[domain,
NDSolve`FEM`MeshFunction[mesh, values]]`: a quadratic function on a triangular
mesh, evaluated in the triangle containing the point (vectors of points
accepted), with `Derivative` up to total order 2 and the properties `"Domain"`,
`"Coordinates"`, `"ValuesOnGrid"`, `"ElementMesh"`; see
[numerical-calculus.md](numerical-calculus.md#finite-elements-ndeigenvalues-ndeigensystem-ndsolve-over-a-region).

## Interpolation
`Interpolation[data]` constructs an [`InterpolatingFunction`](#interpolatingfunction)
object that agrees with `data` at every supplied point. The data may be given as:

- `{f1, f2, ...}` — function values at `x = 1, 2, ...`.
- `{{x1, f1}, {x2, f2}, ...}` — values at the given abscissae.
- `{{{x1, y1, ...}, f1}, ...}` — values on a full m-dimensional tensor grid.
- `{{{x1, ...}, f1, df1, ddf1, ...}, ...}` — values **and supplied derivatives**
  at each node; `df` is the gradient (`D[f,{vars,1}]`, a scalar in 1-D, a length-m
  vector in m-D), `ddf` the Hessian (`D[f,{vars,2}]`), and so on.

`Interpolation[data, x]` builds the function and immediately evaluates it at the
point `x` (a number, or an `{x, y, ...}` coordinate list in m-D).

Values, coordinates and arguments may be exact numeric quantities that are not
rational (`Sqrt[10]`, `Pi`, `Log[2]`). They are read at the evaluation
precision: machine for a machine argument, the argument's own precision for an
arbitrary-precision one. The stored table keeps the exact data (issue #263):
`Interpolation[{{0, 0}, {10, Sqrt[10]}}][5.]` is `1.58114` and
`Interpolation[{{0, 0}, {10, Sqrt[10]}}][5`30]` is `Sqrt[10]/2` to 30 digits.

**Complex values.** The values may be complex (`Interpolation[{1, I, -1, -I}]`).
Interpolation is linear in the values, so the interpolant is the real-part
interpolant plus `I` times the imaginary-part one, exactly; the object keeps the
complex table and splits it (once, memoised) when it is applied, so
`Interpolation[{1, I, -1, -I}][2.5]` is `-0.625 + 0.625 I` and the value at a
node is the stored exact value (`[2]` is `I`). Derivatives split the same way.

**Exact abscissae.** A coordinate that is an exact numeric quantity but not a
rational (`Pi`, `2 Pi`, `Sqrt[2]`) is taken at machine precision when the object
is built: `Interpolation[{{0, 0}, {Pi, 1}, {2 Pi, 0}}]` is the function built from
`{{0, 0}, {N[Pi], 1}, {N[2 Pi], 0}}`, with domain `{{0, 6.28319}}`.

**Periodic data.** With `PeriodicInterpolation -> True` the two ends of a 1-D
period are one point and the value at the lower end is used for both. Data whose
first and last values differ are not periodic: `Interpolation::periodic` says so,
and an exact query at the upper end (`p[5]`) answers the lower end's value, as a
machine query (`p[5.0]`) does.

**Methods.** Value-only data uses piecewise Newton interpolation by default: on
each segment `[x_i, x_{i+1}]` the polynomial through `order + 1` consecutive data
points. The stencil holds both segment ends and grows one point at a time toward
whichever outer neighbour is nearer the segment midpoint; neighbours equally far
(to 64 ulps, so a rounded float grid such as `Table[x, {x, 0, 1, 0.1}]` counts as
uniform) are taken alternately, the first on the right. On uniform data that is
the index-centred window; on uneven data the segment is interpolated from the
points nearest it, as the reference does (issue #248):
`Interpolation[{{0,0}, {1,2}, {5,1}, {6,4}, {7,0}, {8,3}}][5.9]` is `4.246` (the
cubic through x = 5, 6, 7, 8; it was `3.9465`, through 1, 5, 6, 7). Periodic data
uses the same rule cyclically, every dimension of a grid uses it, and machine,
arbitrary-precision, vectorised and `Compile[]` evaluations choose the same
stencil.

- `Method -> "Spline"` — natural cubic spline (C², second derivative zero at the
  ends; reduces to linear for two points).
- `Method -> "Hermite"` — piecewise cubic Hermite with node slopes estimated by
  3-point finite differences (reproduces quadratics exactly).
- Derivative-supplied data is interpolated by **tensor-product Hermite** of
  per-dimension order `k = max(K, 1)`, where `K` is the highest supplied
  derivative order. Mixed partials not present in the data (e.g. `f_xy` from
  gradient-only data) are filled by central finite differences across the grid.
  This reproduces a cubic from `{f, f'}` and a quintic from `{f, f', f''}`
  exactly, and likewise for separable polynomials in m-D. Up to `K = 15`
  supplied derivatives (degree 31) are accepted; a 1-D evaluation reads only
  the two bracketing nodes, and the arbitrary-precision kernel carries
  `2K + 32` guard bits (the monomial basis of degree `2K+1` cancels about
  `2K+1` bits).

**Options.**

- `InterpolationOrder -> n` — degree of the piecewise-polynomial pieces
  (default `3`; `0` piecewise-constant, `1` piecewise-linear). Carried on the
  object and preserved through differentiation.
- `PeriodicInterpolation -> True` — build a periodic interpolant. The period in
  each dimension is the data span, and the data must repeat its first sample at
  the last (`f(x_max) = f(x_min)`). Out-of-range arguments wrap (no `dmval`
  warning); the seam is handled by wrap-around windows for the default/Hermite
  methods and a **cyclic** cubic spline for `Method -> "Spline"`. A per-dimension
  list `{True, False, …}` selects periodicity per axis.

Attributes: `Protected`. Options: `InterpolationOrder -> 3`, `Method -> Automatic`,
`PeriodicInterpolation -> False`.

**Vector/array-valued data.** A sample `f_i` may itself be a list or array (with
explicit coordinates, e.g. `{{x}, {v1, v2}}`). Each component is interpolated
independently and the result is an array of the same shape. This composes with
every method, with supplied derivatives (whose tensors carry the value-array axes
first, then the derivative axes), in n-D, and at MPFR precision.

The domain is inferred from the data (the min/max abscissa in each dimension),
preserving the data's number type (integer abscissae give an integer domain).

The `data` table may be a nested `List`, a packed array, or a visible
`NDArray[...]` (previously an `NDArray` argument was left unevaluated);
`Interpolation` is packed-array aware, so a packed table is not materialised
before it is read.

**Precision.** Interpolation is carried out at machine precision for machine data
and at the data's MPFR precision when the data or the evaluation point carry
arbitrary precision; the result is an `EXPR_MPFR` real in that case. All methods
and data forms support both precisions. The interpolants are mathematically
standard (passing through every data point and honouring every supplied
derivative); interior values need not match the reference's B-spline output bit-for-bit.

Attribute: `Protected`.

```mathematica
In[1]:= f = Interpolation[{1, 2, 3, 5, 8, 5}]
Out[1]= InterpolatingFunction[{{1, 6}}, <>]

In[2]:= f[2.5]
Out[2]= 2.4375

In[3]:= Interpolation[{1, 5, 7, 2, 3, 1}, InterpolationOrder -> 1][2.5]
Out[3]= 6.

In[4]:= Interpolation[{1, 4, 9, 16, 25}, Method -> "Hermite"][2.5]  (* x^2 *)
Out[4]= 6.25

In[5]:= (* f = x^3 with f and f' supplied: cubic reproduced exactly *)
        c = Interpolation[{{{0}, 0, 0}, {{1}, 1, 3}, {{2}, 8, 12}, {{3}, 27, 27}}];
        {c[1.5], c'[1.5]}
Out[5]= {3.375, 6.75}

In[6]:= (* high-precision data -> high-precision result *)
        Interpolation[N[{1, 2, 3, 5, 8, 5}, 30], Method -> "Spline"][N[5/2, 30]]
Out[6]= 2.473086124401913875598086124405

In[7]:= (* vector-valued: each component interpolated independently *)
        fv = Interpolation[{{{0.}, {1., 2.}}, {{1.2}, {3., 4.}}, {{2.1}, {5., 4.}}, {{3.}, {0., 4.}}}];
        fv[1.5]
Out[7]= {4.03175, 4.07143}

In[8]:= (* periodic: f[x] wraps with period = data span (5) *)
        fp = Interpolation[Table[{x, N[Sin[2 Pi x/5]]}, {x, 0, 5}], PeriodicInterpolation -> True];
        {fp[0.5], fp[5.5], fp[-4.5]}
Out[8]= {0.557674, 0.557674, 0.557674}
```

## ListInterpolation
`ListInterpolation[array]` constructs an [`InterpolatingFunction`](#interpolatingfunction)
from a raw rectangular **array of values** taken to lie on a regular grid. It is
the value-only companion to [`Interpolation`](#interpolation): instead of
`{x, f}` pairs it takes just the `f` values and synthesises the abscissae. The
nesting depth of `array` is the number of dimensions.

- `ListInterpolation[array]` — grid lines at integer positions `1, 2, …` in each
  direction (so `Domain -> {{1, d1}, {1, d2}, …}`).
- `ListInterpolation[array, {{xmin, xmax}, {ymin, ymax}, …}]` — grid lines
  equally spaced across the given interval in each direction. Exact integer
  endpoints produce an **exact** grid (interior lines are the rationals
  `xmin + i (xmax - xmin)/(d-1)`), so an MPFR data table keeps full precision.
- `ListInterpolation[array, {{x1, x2, …}, …}]` — explicit grid-line positions in
  each direction (one list per dimension, length = the extent along that axis).
  The positions on an axis must be distinct: a repeated one is
  `ListInterpolation::indup` and the call stays unevaluated (two values at one
  position are not a function).

Exact numeric bounds or positions that are not rationals (`{{0, Pi}}`,
`{{0, Sqrt[2], 3}}`) are taken at machine precision, and the values may be
complex, both exactly as for `Interpolation`.

Attributes: `Protected`. Options: `InterpolationOrder -> 3`, `Method -> Automatic`,
`PeriodicInterpolation -> False` — passed straight through to the `Interpolation`
engine, so `"Spline"`/`"Hermite"`, per-axis periodicity, and arbitrary order all
behave identically. `ListInterpolation` is packed-array aware (on `pack.c`'s
`AWARE` list), so the transparency gate does not materialise a packed / `NDArray`
value tensor. The resulting `InterpolatingFunction` applied to a packed array of
query points takes the vectorised zero-copy buffer path.

**Packed table representation.** For a machine-real, scalar-valued value tensor
the `InterpolatingFunction` stores its `{coord, value}` table as a packed
`n × (m+1)` `float64` array rather than *n* boxed `{coord, value}` pairs, and the
build fills that buffer directly — with double-only abscissae, no boxed
coordinates. This is a 10–40× faster build (a 10⁵-point 1-D grid drops from
~30 ms to ~0.8 ms, ahead of scipy/FITPACK) and a ~10× smaller stored object,
with identical results across the `List` / packed / `NDArray` surfaces.
Exact-`Integer`/`Rational`, MPFR, array-valued, and `"Hermite"` interpolants keep
the boxed table (so exact node values, arbitrary precision, and finite-difference
Hermite are preserved); an int64 value buffer likewise stays boxed to keep its
exact-`Integer` nodes.

1-D data with `K` supplied derivatives per node, `{{x}, y, y', ..., y^(K)}` — the
form of every `NDSolve` solution — is packed too, as an `n × (K+2)` array of rows
`{x, y, y', ..., y^(K)}`, when it is machine-real, not periodic, and its
abscissae strictly increase (a repeated abscissa is a jump, which keeps the
boxed table). An `NDSolve` solution of the Lorenz system over `t ∈ [0, 20]` is
233 kB instead of 3.3 MB, and `ReplaceAll` and the evaluator never walk into
its table. `InputForm` still writes the boxed `{{{x}, y, y', ...}, ...}` form.

A malformed call stays unevaluated: a jagged array, a `domain` whose length
differs from the array depth, a position list whose length does not match its
axis, a non-numeric value, or an unknown `Method`. `ListInterpolation[]` prints
`ListInterpolation::argt` (1 or 2 arguments expected).

```
In[1]:= f = ListInterpolation[{1, 2, 3, 5, 8, 5}]
Out[1]= InterpolatingFunction[{{1, 6}}, <>]

In[2]:= f[2.5]
Out[2]= 2.4375

In[3]:= ListInterpolation[{1, 2, 3, 5, 8, 5}, {{0, 1}}][0.5]
Out[3]= 3.875

In[4]:= ListInterpolation[{{1, 2}, {3, 4}}][1.5, 1.5]
Out[4]= 2.5
```

## InterpolatingPolynomial
- `InterpolatingPolynomial[{f1, f2, …}, x]` gives the single polynomial in `x`
  that reproduces the values `fi` at `x = 1, 2, …`, in nested (Horner) form.
  With `n` values the degree is `n-1`.
- `InterpolatingPolynomial[{{x1, f1}, {x2, f2}, …}, x]` interpolates the values
  `fi` at the abscissae `xi`. Abscissae and values may be arbitrary real or
  complex numbers, and in 1-D arbitrary symbolic expressions.
- `InterpolatingPolynomial[{{{x1, y1, …}, f1}, …}, {x, y, …}]` gives the
  multidimensional interpolating polynomial of **lowest total degree**.
- Derivatives as well as values: an entry `{xi, fi, dfi, …}` (1-D) or
  `{{coords}, fi, ti1, ti2, …}` (m-D) reproduces the supplied derivatives, where
  the order-`k` tensor `tik` is shaped like `D[f, {{x, …}, k}]` (`ti1` = gradient,
  `ti2` = Hessian, …). 1-D confluent data uses Newton–Hermite divided differences.
- Any value or derivative given as `Automatic` is filled in from the remaining
  conditions by the minimal-degree solve.
- Unlike `Interpolation`, the result is an ordinary polynomial expression (no
  `InterpolatingFunction` object).

**Engines.** 1-D with all values present uses Newton (confluent) divided
differences and prints the exact nested Newton–Horner form. The multivariate
case and any `Automatic` case use a minimal-total-degree solve over a graded
monomial basis: the degree is raised until the interpolation system is
**consistent** (not necessarily full-rank — a redundant condition still yields a
lower-degree fit), capped at the degree `d` with `Binomial[d+m, m] ≥ N` (`N`
known conditions, `m` variables). Exact rational input gives an exact rational
polynomial; the arithmetic is done through the CAS heads so a symbolic
right-hand side (e.g. a symbolic value `a`) flows through.

**Fast paths** (v0.7001). Both give byte-identical output to the general
engines; this was checked on random corpora of 300 exact and 1600 modular
interpolants.
- *Exact rational 1-D data* runs the divided differences in GMP `mpq` and feeds
  the same Newton coefficients to the same Newton–Horner builder. 200 points
  of 256-bit data went from 310 ms to 38 ms per call (benchmark 111).
- *1-D data with a prime `Modulus` and nodes distinct mod p* uses Newton
  mod p, expanded to monomial coefficients, in O(N²). The graded solve forms a
  system for every degree up to N − 1, which is O(N⁴). 120 points went from
  2.77 s to 4.1 ms.
- Derivative conditions, composite moduli and coincident nodes keep the
  graded solve.

**Diagnostics.** When no interpolant of the expected total degree exists,
`InterpolatingPolynomial::noipf` (1-D) or `::poised` (multi-D, degenerate point
configuration) is emitted and the call is left unevaluated.

**Option `Modulus -> n`** finds the interpolating polynomial over the integers
modulo `n` (exact integer data; `n` prime is the well-behaved case).

**NDArray / packed arrays.** A packed or visible `NDArray` data table is read
directly (int64 data stays exact; float64 data gives a numeric polynomial), so
`InterpolatingPolynomial` is packed-aware.

```mathematica
In[1]:= InterpolatingPolynomial[{1, 4, 9, 16}, x]
Out[1]= 1 + (-1 + x) (1 + x)

In[2]:= InterpolatingPolynomial[{4, 7, 2, {8, 0}, 9}, x]   (* value 8, slope 0 at x=4 *)
Out[2]= 4 + (-1 + x) (3 + (-2 + x) (-4 + (-3 + x) (19/6 + (-4 + x) (-107/36 + 109/72 (-4 + x)))))

In[3]:= Expand[InterpolatingPolynomial[
          {{{0, 0}, 1}, {{1, 0}, 7}, {{0, 1}, 10}, {{2, 1}, 40},
           {{3, 3}, 151}, {{1, 2}, 47}}, {x, y}]]
Out[3]= 1 + 2 x + 4 x^2 + 3 y + 5 x y + 6 y^2

In[4]:= Expand[InterpolatingPolynomial[
          {{-1, Automatic, 0}, {0, 1, 1}, {1, Automatic, 0}}, x]]
Out[4]= 1 + x - x^3/3

In[5]:= InterpolatingPolynomial[{1, 4, 9, 16}, x, Modulus -> 7]
Out[5]= x^2
```
- One abscissa given two different values (also `1` and `1.`) has no interpolant: `InterpolatingPolynomial::noipf`, the call unevaluated (audit InterpolatingPolynomial#1/#2).

## Map (/@)

Level specifications (shared by `Map`, `Apply`, `MapIndexed`, `Scan`, `FreeQ`, `Level`, `Cases`, `DeleteCases`, `Count`, `MemberQ`, `Position`, `FirstPosition`, `FirstCase`, `AllTrue`/`AnyTrue`/`NoneTrue`, `Total`, `Replace`): `n` (levels 1..n; a negative `n` is a depth bound, so `-1` is `{1, -1}` for every head -- the pattern heads used to read it as `{-1}`, audit Count#1, DeleteCases#1, MemberQ#1), `Infinity`, `All` (`{0, Infinity}`), `{n}`, `{n1, n2}`, each bound an integer, `Infinity` or `-Infinity`. A BigInt bound (`10^20`, `2^70`) is past every depth and selects what `Infinity` selects (audit Map#2, Count#2); `{-Infinity, -1}` includes level 0 (audit Level#4). One parser (`mth_level_spec_parse`, `src/funcprog.c`) serves them all; a malformed spec emits `Head::level` under the calling head and leaves the call unevaluated (audit Map#1, Apply#1, Scan#5, FirstPosition#2, Total#3).
- `f /@ expr` or `Map[f, expr]` applies `f` to each element at level 1;
  `Map[f, expr, levelspec]` maps at the parts selected by `levelspec`.
- **NDArray**: `Map[f, NDArray[…]]` applies `f` to each leading-axis part — a
  scalar for a rank-1 array, a sub-array row for higher rank. If every result is
  a machine number the output repacks into an `NDArray` (packed in → packed out,
  like `Sin[arr]`); a symbolic result yields a `List`. A non-default level spec
  materializes the array and maps generically.
- **Packed integer arrays** reach `Map` as buffers, the same as real ones, so `f` receives each row of a packed integer matrix as a packed row. Until v0.6996 the matrix was unpacked first and `Map[PackedArrayQ, Partition[Range[2048], 512]]` was all `False`. Every route reads the integers exactly.
- **Compilable** inside `Compile[]` over a rank-1 array argument at the default
  level. An elementwise body is fused into one strip-mined, optionally threaded
  pass; any other body runs a per-element loop. Rank ≥ 2 is not compiled, because
  there `Map` applies `f` to each *row*, and neither is a body whose result
  element type differs from the source's, because the repack above uses the
  SOURCE dtype. See [`control-flow.md`](control-flow.md) § Compile.

```mathematica
In[1]:= Map[#^2 &, NDArray[Range[4]]]
Out[1]= NDArray[{1., 4., 9., 16.}]

In[2]:= Map[f, NDArray[Range[3]]]
Out[2]= {f[1.], f[2.], f[3.]}
```

## MapIndexed
Maps `f` over the parts of an expression together with their positions.
- `MapIndexed[f, expr]`: applies `f` to the parts at level 1, giving the part
  specification of each as a second argument — `{f[e1, {1}], f[e2, {2}], ...}`.
- `MapIndexed[f, expr, levelspec]`: applies `f` to the parts on the levels
  selected by `levelspec`. The default is `{1}`.

The position handed to `f` is the one `Part` and `Extract` take, so
`Extract[expr, #2]` is `#1` at every visited part. Traversal is bottom-up: a
node's parts are rebuilt before `f` is applied to the node itself.

**Level specifications** follow the standard form:

| Spec | Levels |
|------|--------|
| `n` | 1 through `n` |
| `Infinity` | 1 through `Infinity` |
| `{n}` | level `n` only |
| `{n1, n2}` | `n1` through `n2` (either bound may be `Infinity`) |

A positive level `n` is the set of parts specified by `n` indices; a negative
level `-n` is the set of parts of depth `n`, so level `-1` is the atoms. Level
`0` is the whole expression, whose position is `{}`. An empty range (`0`,
`{3,1}`) leaves the expression unchanged.

**Options**: `Heads -> False` (default). With `Heads -> True` the function is
applied to heads as well, a head having index `0` in its position.

**Associations**: the parts of an association are its values, positioned by
`{Key[k]}` — the `Rule` wrapper is not a level of its own, so a value two
associations deep is at level 2 with a two-component position. Keys are
preserved, and a `RuleDelayed` entry stays delayed. The `Association` head is
never mapped.

**NDArray**: at the default level `MapIndexed[f, NDArray[…]]` pairs each
leading-axis part with its position `{i}` (a scalar for rank 1, a sub-array row
for higher rank), giving a `List`. Any other level spec materializes the array
and maps generically.

`MapIndexed` always effectively constructs a complete new expression and then
evaluates it — the `f[…]` applications are not evaluated one at a time, so
`MapIndexed[f, Hold[1 + 1]]` gives `Hold[f[1 + 1, {1}]]`.

A level spec it does not recognise, a non-option trailing argument
(`MapIndexed::nonopt`) or an unknown option (`MapIndexed::optx`) leaves the
call unevaluated; `MapIndexed[]` reports `MapIndexed::argb`.

```mathematica
In[1]:= MapIndexed[f, {10, 20, 30}]
Out[1]= {f[10, {1}], f[20, {2}], f[30, {3}]}

In[2]:= MapIndexed[First[#2] + f[#1] &, {a, b, c, d}]
Out[2]= {1 + f[a], 2 + f[b], 3 + f[c], 4 + f[d]}

In[3]:= MapIndexed[f, {{a, b}, {c, d, e}}, {2}]
Out[3]= {{f[a, {1, 1}], f[b, {1, 2}]}, {f[c, {2, 1}], f[d, {2, 2}], f[e, {2, 3}]}}

In[4]:= MapIndexed[f, {{a, b}, {c, d, {e}}}, {-1}]
Out[4]= {{f[a, {1, 1}], f[b, {1, 2}]}, {f[c, {2, 1}], f[d, {2, 2}], {f[e, {2, 3, 1}]}}}

In[5]:= MapIndexed[f, h0[h1[h2[h3[h4[a]]]]], {2, -3}]
Out[5]= h0[h1[f[h2[f[h3[h4[a]], {1, 1, 1}]], {1, 1}]]]

In[6]:= MapIndexed[f, {a, b}, {0, 1}]
Out[6]= f[{f[a, {1}], f[b, {2}]}, {}]

In[7]:= MapIndexed[f, p[x][a, b, c], Infinity, Heads -> True]
Out[7]= f[f[p, {0, 0}][f[x, {0, 1}]], {0}][f[a, {1}], f[b, {2}], f[c, {3}]]

In[8]:= MapIndexed[f, <|"a" -> 10, "b" -> 20|>]
Out[8]= <|"a" -> f[10, {Key["a"]}], "b" -> f[20, {Key["b"]}]|>

In[9]:= MapIndexed[h, <|a -> <|b -> c, p -> <|q -> r|>|>, d -> {e}|>, {2}]
Out[9]= <|a -> <|b -> h[c, {Key[a], Key[b]}], p -> h[<|q -> r|>, {Key[a], Key[p]}]|>, d -> {h[e, {Key[d], 1}]}|>
```

## MapThread

- A level that is not a non-negative machine integer is `MapThread::intnm` and the call stays unevaluated (audit MapThread#1).
Applies `f` to corresponding parts of several expressions — a generalization of
`Map` to functions of several variables. Unlike `Thread`, the function and its
argument lists are given separately.
- `MapThread[f, {{a1, a2, ...}, {b1, b2, ...}, ...}]`: gives
  `{f[a1, b1, ...], f[a2, b2, ...], ...}`, threading over level 1. All argument
  lists must have the same length.
- `MapThread[f, {e1, e2, ...}, n]`: applies `f` to the parts of the `ei` at level
  `n` (a non-negative integer). The `ei` must all have the same shape down
  through level `n`; `n = 0` gives `f[e1, e2, ...]`.
- Lists of associations with identical key sequences thread over their values:
  `MapThread[f, {<|a -> 1|>, <|a -> 2|>}]` gives `<|a -> f[1, 2]|>`.
- An `NDArray` entry threads like a list:
  `MapThread[f, {NDArray[{1, 2}], {a, b}}]` gives `{f[1., a], f[2., b]}`.
- A rank >= 2 packed array or `NDArray` as the second argument is the list of
  lists, one per row: `MapThread[f, Partition[Range[8], 2]]` gives
  `{f[1, 3, 5, 7], f[2, 4, 6, 8]}`. This is also what `{x, y}` becomes when two
  packed vectors are substituted into it, as in
  `g[x_, y_] := MapThread[#1 + #2 &, {x, y}]; g[Range[5], Range[5]]`. Rows
  stay packed while threading, and a numeric result comes back packed.

A dimension mismatch (unequal lengths, a non-list argument, or mismatched
association keys) leaves the expression unevaluated.

```mathematica
In[1]:= MapThread[f, {{a, b, c}, {x, y, z}}]
Out[1]= {f[a, x], f[b, y], f[c, z]}

In[2]:= MapThread[f, {{{a, b}, {c, d}}, {{u, v}, {s, t}}}, 2]
Out[2]= {{f[a, u], f[b, v]}, {f[c, s], f[d, t]}}

In[3]:= MapThread[Plus, {{a, b, c}, {u, v, w}, {x, y, z}}]
Out[3]= {a + u + x, b + v + y, c + w + z}
```

## Apply (@@, @@@)

- Below a held argument (`Hold`, `HoldForm`, a `HoldAll` head, ...) the new `f[...]` of a level spec is left unevaluated, as `Map` leaves it: `Apply[f, Hold[g[1 + 1]], {1}]` is `Hold[f[1 + 1]]` (audit Apply#3).
- `f @@ expr`: Level 0.
- `f @@@ expr`: Level 1.
- A visible `NDArray` answers as its List does, at every level:
  `Apply[Times, NDArray[{{1, 2, 3}, {5, 6, 7}}]]` is `NDArray[{5, 12, 21}]`
  and `f @@@ nd` gives `{f[1, 2, 3], f[5, 6, 7]}`. A machine-array result is
  presented as an `NDArray`; anything else (Rationals, symbolic) is a List.

## MapAll (//@)
- `f //@ expr`: Recursive map (applies `f` at every level, `{0, Infinity}`).
- `MapAll[f, NDArray[…]]` materializes the array and applies `f` at every level,
  including each scalar leaf and the whole array at level 0.

## MapAt
Applies a function to selected parts of an expression, identified by position specifications of the same form as those returned by `Position`.

- `MapAt[f, expr, n]`: applies `f` to the element at position `n` in `expr`. If `n` is negative, the position is counted from the end. `n = 0` targets the head of `expr`.
- `MapAt[f, expr, {i, j, ...}]`: applies `f` to the part of `expr` at position `{i, j, ...}` (equivalently `expr[[i, j, ...]]`).
- `MapAt[f, expr, {{i1, j1, ...}, {i2, j2, ...}, ...}]`: applies `f` to each of the listed parts of `expr`. If the same position appears more than once, `f` is applied repeatedly to that part.
- `MapAt[f, pos]`: the operator form, `MapAt[f, pos][expr] == MapAt[f, expr, pos]`.

**Features**:
- `Protected`.
- Path components may be integers (positive or negative), `All` (selects every child at that level), or `Span` expressions such as `i ;; j` or `i ;; j ;; k` (including `UpTo[n]` bounds).
- Works on expressions with any head (not just `List`); after substitution the evaluator re-applies canonical ordering for `Orderless` heads such as `Plus` and `Times`.
- On an `Association` a position is a key, `Key[k]`, or a positional index over the entries, and `f` is applied to the *value*; `All`, `Span` and `0` work there too. See [Data structures](data-structures.md#mapat).
- `MapAt[f, expr, {}]` is an **empty list of positions** and so maps nothing; the position of the whole expression is the empty path, `MapAt[f, expr, {{}}]`.
- A position that does not exist — an out-of-range index, an absent key, a malformed `Span`, or a path that runs into an atom such as a `Rational` — leaves `MapAt` unevaluated, as `Part` does for `{a, b, c}[[99]]`.
- The `f[part]` application is left for the evaluator to reduce, so a surrounding `Hold` suppresses it: `MapAt[f, Hold[1 + 1], 1]` is `Hold[f[1 + 1]]`.
- An `NDArray` is materialised to a nested list, mapped, then repacked when the result is still numeric.
- Position resolution is shared with [`ReplaceAt`](assignment-and-rules.md#replaceat) via one walker (`expr_apply_at_path`, `src/part.c`), so the two agree on every position spec by construction.

```mathematica
In[1]:= MapAt[f, {a, b, c, d}, 2]
Out[1]= {a, f[b], c, d}

In[2]:= MapAt[f, {a, b, c, d}, {{1}, {4}}]
Out[2]= {f[a], b, c, f[d]}

In[3]:= MapAt[f, {{a, b, c}, {d, e}}, {2, 1}]
Out[3]= {{a, b, c}, {f[d], e}}

In[4]:= MapAt[f, {{a, b, c}, {d, e}}, {All, 2}]
Out[4]= {{a, f[b], c}, {d, f[e]}}

In[5]:= MapAt[h, {{a, b, c}, {d, e}, f, g}, -3]
Out[5]= {{a, b, c}, h[{d, e}], f, g}

In[6]:= MapAt[h, {{a, b, c}, {d, e}, f, g}, {2, 1}]
Out[6]= {{a, b, c}, {h[d], e}, f, g}

In[7]:= MapAt[h, {{a, b, c}, {d, e}, f, g}, {{2}, {1}}]
Out[7]= {h[{a, b, c}], h[{d, e}], f, g}

In[8]:= MapAt[h, {{a, b, c}, {d, e}, f, g}, {{1, 1}, {2, 2}, {3}}]
Out[8]= {{h[a], b, c}, {d, h[e]}, h[f], g}

In[9]:= MapAt[f, {1, 2, 3, 4, 5, 6}, 3 ;; 4]
Out[9]= {1, 2, f[3], f[4], 5, 6}

In[10]:= MapAt[f, a + b + c + d, 2]
Out[10]= a + c + d + f[b]

In[11]:= MapAt[f, x^2 + y^2, {{1, 1}, {2, 1}}]
Out[11]= f[x]^2 + f[y]^2

In[12]:= MapAt[f, {a, b, c}, 0]
Out[12]= f[List][a, b, c]

In[13]:= MapAt[f, h[a, b], {}]
Out[13]= h[a, b]

In[14]:= MapAt[f, h[a, b], {{}}]
Out[14]= f[h[a, b]]

In[15]:= MapAt[f, 2][{a, b, c}]
Out[15]= {a, f[b], c}

In[16]:= MapAt[f, {a, b, c}, 99]
Out[16]= MapAt[f, {a, b, c}, 99]
```

## Nest
Applies a function repeatedly.
- `Nest[f, expr, n]`: gives an expression with `f` applied `n` times to `expr`.

**Features**:
- `Protected`.
- `n` must be a non-negative integer; `Nest[f, expr, 0]` returns `expr` unchanged.
- The function `f` may be a symbol, a built-in, or a pure function (`... &`).
- Each iteration evaluates `f[current]` before proceeding, so numeric computations collapse immediately.
- Returns unevaluated if `n` is not a non-negative integer or the argument count is wrong.
- **Compilable** inside `Compile[]` for a scalar accumulator, with any of the
  function spellings listed in [`control-flow.md`](control-flow.md) § Compile.
  A negative `n` declines there too, since it is unevaluated here.

**Examples**:
```
In[1]:= Nest[f, x, 3]
Out[1]= f[f[f[x]]]

In[2]:= Nest[(1 + #)^2 &, 1, 3]
Out[2]= 676

In[3]:= Nest[(1 + #)^2 &, x, 5]
Out[3]= (1 + (1 + (1 + (1 + (1 + x)^2)^2)^2)^2)^2

In[4]:= Nest[Sqrt, 100.0, 4]
Out[4]= 1.33352

In[5]:= Nest[1/(1 + #) &, x, 5]
Out[5]= 1/(1 + 1/(1 + 1/(1 + 1/(1 + 1/(1 + x)))))

In[6]:= Nest[x^# &, x, 6]
Out[6]= x^x^x^x^x^x^x

In[7]:= Nest[#(1 + 0.05) &, 1000, 10]
Out[7]= 1628.89

In[8]:= Nest[(# + 2/#)/2 &, 1.0, 5]
Out[8]= 1.41421

In[9]:= Nest[{{1, 1}, {1, 0}} . # &, {0, 1}, 10]
Out[9]= {55, 34}
```

## NestList
Applies a function repeatedly, collecting every intermediate result.
- `NestList[f, expr, n]`: gives a list of the results of applying `f` to `expr` 0 through `n` times.

**Features**:
- `Protected`.
- Returns a list of length `n + 1` whose first element is `expr` and whose `(k+1)`-th element is `f` applied `k` times to `expr`.
- `n` must be a non-negative integer; `NestList[f, expr, 0]` returns `{expr}`.
- The function `f` may be a symbol, a built-in, or a pure function (`... &`).
- Each iteration evaluates `f[current]` before proceeding, so numeric computations collapse immediately.
- Returns unevaluated if `n` is not a non-negative integer or the argument count is wrong.
- **Compilable** inside `Compile[]` for a scalar accumulator, with any of the
  function spellings listed in [`control-flow.md`](control-flow.md) § Compile.
  A negative `n` declines there too, since it is unevaluated here.
- `Last[NestList[f, expr, n]]` is equivalent to `Nest[f, expr, n]`.

**Examples**:
```
In[1]:= NestList[f, x, 4]
Out[1]= {x, f[x], f[f[x]], f[f[f[x]]], f[f[f[f[x]]]]}

In[2]:= NestList[Cos, 1.0, 10]
Out[2]= {1., 0.540302, 0.857553, 0.65429, 0.79348, 0.701369, 0.76396, 0.722102, 0.750418, 0.731404, 0.744237}

In[3]:= NestList[(1 + #)^2 &, x, 3]
Out[3]= {x, (1 + x)^2, (1 + (1 + x)^2)^2, (1 + (1 + (1 + x)^2)^2)^2}

In[4]:= NestList[Sqrt, 100.0, 4]
Out[4]= {100., 10., 3.16228, 1.77828, 1.33352}

In[5]:= NestList[2 # &, 1, 10]
Out[5]= {1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024}

In[6]:= NestList[# + 1 &, 0, 10]
Out[6]= {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10}

In[7]:= NestList[#^2 &, 2, 6]
Out[7]= {2, 4, 16, 256, 65536, 4294967296, 18446744073709551616}

In[8]:= NestList[#(1 + 0.05) &, 1000, 10]
Out[8]= {1000, 1050., 1102.5, 1157.63, 1215.51, 1276.28, 1340.1, 1407.1, 1477.46, 1551.33, 1628.89}

In[9]:= NestList[(# + 2/#)/2 &, 1.0, 5]
Out[9]= {1., 1.5, 1.41667, 1.41422, 1.41421, 1.41421}

In[10]:= NestList[If[EvenQ[#], #/2, (3 # + 1)/2] &, 100, 20]
Out[10]= {100, 50, 25, 38, 19, 29, 44, 22, 11, 17, 26, 13, 20, 10, 5, 8, 4, 2, 1, 2, 1}

In[11]:= NestList[Mod[59 #, 101] &, 1, 15]
Out[11]= {1, 59, 47, 46, 88, 41, 96, 8, 68, 73, 65, 98, 25, 61, 64, 39}
```

## NestWhile
Iteratively applies a function while a predicate continues to yield `True`.
- `NestWhile[f, expr, test]`: Starts with `expr` and keeps applying `f` until `test` no longer yields `True`.
- `NestWhile[f, expr, test, m]`: Supplies the most recent `m` results (not wrapped in a list) as arguments to `test`.
- `NestWhile[f, expr, test, All]`: Supplies every result so far as arguments to `test`.
- `NestWhile[f, expr, test, {mmin, mmax}]`: Defers the first test until `mmin` results exist, then supplies up to `mmax` most-recent results.
- `NestWhile[f, expr, test, m, max]`: Caps the number of `f` applications at `max` (may be `Infinity`).
- `NestWhile[f, expr, test, m, max, n]`: After the loop terminates, applies `f` an additional `n` times.
- `NestWhile[f, expr, test, m, max, -n]`: Returns the result produced `n` applications before the loop ended (i.e. `Part[NestWhileList[...], -n-1]`).

**Features**:
- `Protected`.
- If `test[expr]` does not yield `True` initially, the unchanged `expr` is returned.
- Results passed to `test` are in generation order with the most recent last, so e.g. `# > 1 &` inspects the oldest when more than one result is supplied.
- `NestWhile[f, expr, UnsameQ, 2]` is equivalent to `FixedPoint[f, expr]`.
- `NestWhile[f, expr, UnsameQ, All]` continues until any prior value reappears.
- `m` must be a positive integer, `All`, or a 2-element list `{mmin, mmax}` with `1 <= mmin <= mmax` (or `mmax = Infinity`); `max` must be a non-negative integer or `Infinity`; `n` must be an integer. Malformed specs leave `NestWhile` unevaluated.
- Pure functions (`... &`) are supported for both `f` and `test`.

**Examples**:
```
In[1]:= NestWhile[#/2 &, 123456, EvenQ]
Out[1]= 1929

In[2]:= NestWhile[Log, 100., # > 0 &]
Out[2]= -0.859384

In[3]:= NestWhile[Floor[#/2] &, 10, UnsameQ, 2]
Out[3]= 0

In[4]:= NestWhile[#/2 &, 123456, EvenQ, 1, 4]
Out[4]= 7716

In[5]:= NestWhile[Floor[#/2] &, 20, # > 1 &, 1, Infinity]
Out[5]= 1

In[6]:= NestWhile[Floor[#/2] &, 20, # > 1 &, 1, Infinity, 1]
Out[6]= 0

In[7]:= NestWhile[Floor[#/2] &, 20, # > 1 &, 1, Infinity, -1]
Out[7]= 2

In[8]:= NestWhile[# + 1 &, 888, !PrimeQ[#] &]
Out[8]= 907

In[9]:= NestWhile[# + 1 &, 888, !PrimeQ[#1] || !PrimeQ[#3] &, 3]
Out[9]= 1021

In[10]:= NestWhile[Mod[# + 3, 7] &, 0, UnsameQ, All]
Out[10]= 0

In[11]:= NestWhile[If[EvenQ[#], #/2, 3 # + 1] &, 27, # != 1 &]
Out[11]= 1
```

## NestWhileList
Like `NestWhile`, but returns the full list of intermediate results.
- `NestWhileList[f, expr, test]`: Generates `{expr, f[expr], f[f[expr]], ...}`, continuing while `test` applied to the most recent result yields `True`.
- `NestWhileList[f, expr, test, m]`: Supplies the most recent `m` results (not wrapped in a list) as arguments to `test`.
- `NestWhileList[f, expr, test, All]`: Supplies every result so far as arguments to `test`.
- `NestWhileList[f, expr, test, {mmin, mmax}]`: Defers the first test until `mmin` results exist, then supplies up to `mmax` most-recent results.
- `NestWhileList[f, expr, test, m, max]`: Caps the number of `f` applications at `max` (may be `Infinity`).
- `NestWhileList[f, expr, test, m, max, n]`: Appends `n` additional applications of `f` to the list after the loop terminates.
- `NestWhileList[f, expr, test, m, max, -n]`: Drops the last `n` elements from the list.

**Features**:
- `Protected`.
- Results are listed in generation order, including the final element on which `test` yielded a non-`True` value (or the last element produced when `max` iterations were reached).
- If `test[expr]` does not yield `True` initially, the result is just `{expr}`.
- `NestWhileList[f, expr, UnsameQ, 2]` is equivalent to `FixedPointList[f, expr]`.
- `NestWhileList[f, expr, test, All]` is equivalent to `NestWhileList[f, expr, test, {1, Infinity}]`.
- `NestWhileList[f, expr, UnsameQ, All]` continues until a previously-seen value reappears, and the repeat is included as the last element of the list.
- `m` must be a positive integer, `All`, or a 2-element list `{mmin, mmax}` with `1 <= mmin <= mmax` (or `mmax = Infinity`); `max` must be a non-negative integer or `Infinity`; `n` must be an integer. Malformed specs leave `NestWhileList` unevaluated.
- Pure functions (`... &`) are supported for both `f` and `test`.

**Examples**:
```
In[1]:= NestWhileList[#/2 &, 123456, EvenQ]
Out[1]= {123456, 61728, 30864, 15432, 7716, 3858, 1929}

In[2]:= NestWhileList[Log, 100., # > 0 &]
Out[2]= {100.0, 4.60517, 1.52718, 0.423423, -0.859384}

In[3]:= NestWhileList[Floor[#/2] &, 20, UnsameQ, 2, 4]
Out[3]= {20, 10, 5, 2, 1}

In[4]:= NestWhileList[Floor[#/2] &, 20, # > 1 &, 1, Infinity]
Out[4]= {20, 10, 5, 2, 1}

In[5]:= NestWhileList[Floor[#/2] &, 20, # > 1 &, 1, Infinity, 1]
Out[5]= {20, 10, 5, 2, 1, 0}

In[6]:= NestWhileList[Floor[#/2] &, 20, # > 1 &, 1, Infinity, -1]
Out[6]= {20, 10, 5, 2}

In[7]:= NestWhileList[# + 1 &, 899, !PrimeQ[#] &]
Out[7]= {899, 900, 901, 902, 903, 904, 905, 906, 907}

In[8]:= NestWhileList[Mod[2 #, 19] &, 2, # != 1 &]
Out[8]= {2, 4, 8, 16, 13, 7, 14, 9, 18, 17, 15, 11, 3, 6, 12, 5, 10, 1}

In[9]:= NestWhileList[Mod[5 #, 7] &, 4, Unequal, All]
Out[9]= {4, 6, 2, 3, 1, 5, 4}

In[10]:= NestWhileList[If[EvenQ[#], #/2, (3 # + 1)/2] &, 400, Unequal, All]
Out[10]= {400, 200, 100, 50, 25, 38, 19, 29, 44, 22, 11, 17, 26, 13, 20, 10, 5, 8, 4, 2, 1, 2}

In[11]:= NestWhileList[If[EvenQ[#], #/2, (3 # + 1)/2] &, 400, Unequal, All, Infinity, -1]
Out[11]= {400, 200, 100, 50, 25, 38, 19, 29, 44, 22, 11, 17, 26, 13, 20, 10, 5, 8, 4, 2, 1}
```

## FixedPointList
Generates the list of successive iterates of a function until a fixed point is reached.
- `FixedPointList[f, expr]`: Generates `{expr, f[expr], f[f[expr]], ...}`, continuing until two consecutive results are `SameQ`. The returned list always begins with `expr`, and its last two elements are always equal (the fixed point appears twice).
- `FixedPointList[f, expr, n]`: Stops after at most `n` applications of `f`. If `n` is reached before convergence, the last two elements need not be equal.
- `FixedPointList[f, expr, SameTest -> s]`: Uses the binary predicate `s` instead of `SameQ` to test successive pairs of results. Iteration stops when `s[prev, current]` evaluates to `True`.
- `SameTest -> Automatic`, the registered default (`Options[FixedPoint]`, `Options[FixedPointList]`), is the built-in comparison, as with no `SameTest`. It was applied as a function, `Automatic[a, b]`, which is never `True`, so the iteration ran to its safety cap and the call stayed unevaluated.
- `FixedPointList[f, expr, n, SameTest -> s]`: Combines a bounded iteration count with a custom equivalence test.

**Features**:
- `Protected`.
- `FixedPointList[f, expr]` is equivalent to `NestWhileList[f, expr, UnsameQ, 2]`.
- `n` (when given) must be a non-negative integer or `Infinity`. Malformed argument specs leave `FixedPointList` unevaluated.
- The default `SameQ` test is O(1) per step for a growing iterate: two expressions whose (memoised) hashes differ are not `SameQ`, so only a hash match pays a structural comparison. `FixedPointList[f, x, 100000]` runs in linear time (audit FixedPointList#1). `0.` and `-0.` are `SameQ` and hash alike.

```mathematica
In[1]:= FixedPointList[1 + Floor[#/2] &, 1000]
Out[1]= {1000, 501, 251, 126, 64, 33, 17, 9, 5, 3, 2, 2}

In[2]:= 1 + Floor[Last[%]/2]
Out[2]= 2

In[3]:= FixedPointList[# /. {a_, b_} /; b != 0 -> {b, Mod[a, b]} &, {28, 21}]
Out[3]= {{28, 21}, {21, 7}, {7, 0}, {7, 0}}

In[4]:= GCD[28, 21]
Out[4]= 7

In[5]:= FixedPointList[1 + Floor[#/2] &, 1000, 5]
Out[5]= {1000, 501, 251, 126, 64, 33}

In[6]:= FixedPointList[(# + 2/#)/2 &, 1.0]
Out[6]= {1.0, 1.5, 1.41667, 1.41422, 1.41421, 1.41421, 1.41421}

In[7]:= FixedPointList[(# + 2/#)/2 &, 1.0, SameTest -> (Abs[#1 - #2] < 0.01 &)]
Out[7]= {1.0, 1.5, 1.41667, 1.41422}
```

**Wave 5 G8.** `FixedPoint` and `FixedPointList` take two or three positional arguments (`::argtu` / `::nonopt` otherwise), and a negative bound is `::intnm` ("Non-negative machine-sized integer expected at position 3").

## Fold
Successively applies a binary function to an accumulating seed and the elements of a list.
- `Fold[f, x, list]`: Returns the last element of `FoldList[f, x, list]`, namely `f[...f[f[f[x, list[[1]]], list[[2]]], list[[3]]]..., list[[n]]]`.
- `Fold[f, list]`: Equivalent to `Fold[f, First[list], Rest[list]]`.

**Features**:
- `Protected`.
- The head of the third argument need not be `List` (any compound expression is accepted).
- `Fold[f, x, {}]` returns `x` (the function is never applied); `Fold[f, {a}]` returns `a`.
- `Fold[f, {}]` remains unevaluated (no seed, no elements).
- Each intermediate application is evaluated before the next one.
- **NDArray**: a packed argument is folded exactly as the equivalent `List` is —
  at rank ≥ 2 that means folding over *rows*. `FoldList` gives its history back
  packed, matching `Map[f, NDArray[…]]`.
- **Compilable** inside `Compile[]` over a rank-1 array argument, in both the
  seeded and seedless forms. See
  [`control-flow.md`](control-flow.md) § Compile for which function arguments
  are accepted.

```mathematica
In[0]:= Fold[Plus, 0., NDArray[{1., 2., 3.}]]
Out[0]= 6.0
```

```mathematica
In[1]:= Fold[f, x, {a, b, c, d}]
Out[1]= f[f[f[f[x, a], b], c], d]

In[2]:= Fold[List, x, {a, b, c, d}]
Out[2]= {{{{x, a}, b}, c}, d}

In[3]:= Fold[Times, 1, {a, b, c, d}]
Out[3]= a b c d

In[4]:= Fold[f, {a, b, c, d}]
Out[4]= f[f[f[a, b], c], d]

In[5]:= Fold[{2 #1, 3 #2} &, x, {a, b, c, d}]
Out[5]= {{{{16 x, 24 a}, 12 b}, 6 c}, 3 d}

In[6]:= Fold[f, x, p[a, b, c, d]]
Out[6]= f[f[f[f[x, a], b], c], d]

(* Horner-form evaluation: 2^3 + 2 + 1 at x = 2 *)
In[7]:= Fold[2 #1 + #2 &, 0, {1, 0, 1, 1}]
Out[7]= 11

(* Form a number from digits *)
In[8]:= Fold[10 #1 + #2 &, 0, {4, 5, 1, 6, 7, 8}]
Out[8]= 451678

(* Form a continued fraction *)
In[9]:= Fold[1/(#2 + #1) &, x, Reverse[{a, b, c, d}]]
Out[9]= 1/(a + 1/(b + 1/(c + 1/(d + x))))

(* Factorial via Times *)
In[10]:= Fold[Times, 1, Range[5]]
Out[10]= 120

(* When the pure function ignores its second argument, Fold coincides with Nest *)
In[11]:= Fold[f[#1] &, x, Range[5]]
Out[11]= f[f[f[f[f[x]]]]]

(* Edge cases *)
In[12]:= Fold[f, x, {}]
Out[12]= x

In[13]:= Fold[f, {a}]
Out[13]= a

In[14]:= Fold[f, {}]
Out[14]= Fold[f, {}]
```

## FoldList
Produces the list of intermediate fold values.
- `FoldList[f, x, list]`: Gives `{x, f[x, list[[1]]], f[f[x, list[[1]]], list[[2]]], ...}`.
- `FoldList[f, list]`: Gives `{list[[1]], f[list[[1]], list[[2]]], ...}`.

**Features**:
- `Protected`.
- With a length-`n` list, `FoldList` returns a list of length `n + 1` (or `n` in the no-seed form).
- The head of the third argument is preserved in the output: `FoldList[f, x, p[a, b]]` gives `p[x, f[x, a], f[f[x, a], b]]`.
- `FoldList[f, {}]` returns `{}` (an empty list with the input head); `FoldList[f, x, {}]` returns `{x}`.
- `Fold[f, x, list]` is equivalent to `Last[FoldList[f, x, list]]`.
- **Automatic machine loop.** A numeric pure function (`Plus`/`Times`/`Power` and
  the elementary functions) folded from a `Real` seed over machine numbers runs in
  compiled doubles, with no per-step evaluation. The elements may be exact integers
  when the body carries a `Real` literal, since every value such a body computes is
  then a `Real` and the interpreter would coerce each element to a double anyway:
  `FoldList[2. + #2/#1 &, 1., RandomChoice[{-1, 1}, 10^6]]` takes 56 ms (was 1.3 s),
  bit-identical to the interpreted result. A body that can hand an element back
  unchanged (`#2 &`) keeps the interpreter, so exact elements stay exact.
- **Rows, vector states and exact folds** (v0.6464). The compiled loop also
  covers four more shapes. The result is always bit-identical to the
  interpreter's; any other shape is left to the interpreter.
  - **Elements that are rows** of k ≤ 7 machine numbers, read through constant
    parts `#2[[j]]` (a packed rank-2 buffer or the boxed equivalent).
    Example: `FoldList[#2[[1]] + #2[[2]]/#1 &, 1., pairs]`.
  - **Exact rows with a `Real` accumulator.** A body every value of which
    carries the inexact accumulator, by contagion through `Plus`/`Times`, a
    non-zero literal power, or an elementary function, runs in doubles. The D10
    recurrence over 10⁶ pairs takes 34 ms (was 1.33 s).
  - **A vector accumulator**: a seed `{x1, ..., xA}` and a body returning
    `{c1, ..., cA}` in `#1[[i]]` and the element. In doubles there is one
    compiled program per component, all reading the old state. The history
    comes back as a packed `(n+1) × A` array.
  - **Exact integers**: an integer seed (scalar or vector), integer elements,
    and a body built from `Plus`, `Times`, integer constants and positive
    integer powers. This runs in GMP and is exact, so it equals the
    interpreter's value. `Fold[{#1[[2]], #2[[1]] #1[[2]] + #2[[2]] #1[[1]]} &,
    {1, 1}, pairs]` over 10⁴ pairs, reaching 4,739 digits, takes 3.1 ms (was
    33 ms).
  - **Exact rationals** (v0.6466): a rational constant, seed or negative
    integer power gives an exact `mpq` fold. A zero denominator declines, so
    the interpreter's `ComplexInfinity` and its message are unchanged. With a
    `5/2` coefficient, the same pair recurrence takes 23 ms (was 261 ms).
  - **An inner pure function applied in the body** (v0.6466), such as
    `{#1[[2]], g[#1, #2]} &` where `g` is a `Function`, is beta-reduced
    first, so it compiles like the spelled-out body. `##`, `#0`, or a slot
    beyond the arguments supplied declines.

```mathematica
In[1]:= FoldList[f, x, {a, b, c, d}]
Out[1]= {x, f[x, a], f[f[x, a], b], f[f[f[x, a], b], c], f[f[f[f[x, a], b], c], d]}

In[2]:= FoldList[f, {a, b, c, d}]
Out[2]= {a, f[a, b], f[f[a, b], c], f[f[f[a, b], c], d]}

(* Cumulative sums *)
In[3]:= FoldList[Plus, 0, Range[5]]
Out[3]= {0, 1, 3, 6, 10, 15}

(* Head preservation *)
In[4]:= FoldList[f, x, p[a, b, c, d]]
Out[4]= p[x, f[x, a], f[f[x, a], b], f[f[f[x, a], b], c], f[f[f[f[x, a], b], c], d]]

(* Fold to the right *)
In[5]:= FoldList[g[#2, #1] &, x, {a, b, c, d}]
Out[5]= {x, g[a, x], g[b, g[a, x]], g[c, g[b, g[a, x]]], g[d, g[c, g[b, g[a, x]]]]}

(* Successive factorials *)
In[6]:= FoldList[Times, 1, Range[10]]
Out[6]= {1, 1, 2, 6, 24, 120, 720, 5040, 40320, 362880, 3628800}

(* Build up a continued fraction *)
In[7]:= FoldList[1/(#2 + #1) &, x, Reverse[{a, b, c}]]
Out[7]= {x, 1/(c + x), 1/(b + 1/(c + x)), 1/(a + 1/(b + 1/(c + x)))}

(* Build up a number from digits *)
In[8]:= FoldList[10 #1 + #2 &, 0, {4, 5, 1, 6, 7, 8}]
Out[8]= {0, 4, 45, 451, 4516, 45167, 451678}

(* Horner-form polynomial evaluation at x = 2, coefficients {1, 0, 1, 1} *)
In[9]:= FoldList[2 #1 + #2 &, 0, {1, 0, 1, 1}]
Out[9]= {0, 1, 2, 5, 11}

(* Edge cases *)
In[10]:= FoldList[f, x, {}]
Out[10]= {x}

In[11]:= FoldList[f, {}]
Out[11]= {}

In[12]:= FoldList[f, p[]]
Out[12]= p[]
```

## Through
Distributes operators that appear inside the heads of expressions.
- `Through[expr]`: Distributes the top-level head.
- `Through[expr, h]`: Performs the transformation wherever `h` occurs in the head of `expr`.

**Features**:
- `Protected`.

```mathematica
In[1]:= Through[{f, g, h}[x]]
Out[1]= {f[x], g[x], h[x]}

In[2]:= Through[(f + g)[x, y]]
Out[2]= f[x, y] + g[x, y]
```
- `Through[expr, h]` applies only when the head of `expr` is `h[...]`; otherwise `expr` is returned unchanged (audit Through#2).

## Thread
Threads a function over the arguments that are lists (or have a given head).
- `Thread[f[args]]`: Threads `f` over any lists that appear in `args`.
- `Thread[f[args], h]`: Threads `f` over any objects with head `h` that appear in `args`.
- `Thread[f[args], h, n]`: Threads `f` over objects with head `h` that appear in the positions specified by `n`.

**Features**:
- `Protected`.
- Functions with attribute `Listable` are automatically threaded over lists.
- All the elements in the specified args whose heads are `h` must be of the same length; otherwise the expression is returned unchanged.
- Arguments that do not have head `h` are copied as many times as there are elements in the arguments that do have head `h`.
- The position specifier `n` uses the standard sequence specification:

  | Spec | Meaning |
  |------|---------|
  | `All` | all elements |
  | `None` | no elements |
  | `n` | elements 1 through `n` |
  | `-n` | last `n` elements |
  | `{n}` | element `n` only |
  | `{m, n}` | elements `m` through `n` inclusive |
  | `{m, n, s}` | elements `m` through `n` in steps of `s` |

- A visible `NDArray` argument threads as its List does:
  `Thread[f[NDArray[{3, 1, 2}], {a, b, c}]]` is `{f[3, a], f[1, b], f[2, c]}`.

```mathematica
In[1]:= Thread[f[{a, b, c}]]
Out[1]= {f[a], f[b], f[c]}

In[2]:= Thread[f[{a, b, c}, x]]
Out[2]= {f[a, x], f[b, x], f[c, x]}

In[3]:= Thread[f[{a, b, c}, {x, y, z}]]
Out[3]= {f[a, x], f[b, y], f[c, z]}

(* Convert equations for lists to lists of equations *)
In[4]:= Thread[{a, b, c} == {x, y, z}]
Out[4]= {a == x, b == y, c == z}

(* Apply a function to both sides of an equation *)
In[5]:= Thread[Log[x == y], Equal]
Out[5]= Log[x] == Log[y]

(* Thread over all arguments (the default) *)
In[6]:= Thread[f[{a, b}, {r, s}, {u, v}, {x, y}], List]
Out[6]= {f[a, r, u, x], f[b, s, v, y]}

(* Do not thread at all *)
In[7]:= Thread[f[{a, b}, {r, s}, {u, v}, {x, y}], List, None]
Out[7]= f[{a, b}, {r, s}, {u, v}, {x, y}]

(* Thread over the first two arguments only *)
In[8]:= Thread[f[{a, b}, {r, s}, {u, v}, {x, y}], List, 2]
Out[8]= {f[a, r, {u, v}, {x, y}], f[b, s, {u, v}, {x, y}]}

(* Thread over the last two arguments only *)
In[9]:= Thread[f[{a, b}, {r, s}, {u, v}, {x, y}], List, -2]
Out[9]= {f[{a, b}, {r, s}, u, x], f[{a, b}, {r, s}, v, y]}

(* Thread over arguments 2 through 4 *)
In[10]:= Thread[f[{a, b}, {r, s}, {u, v}, {x, y}], List, {2, 4}]
Out[10]= {f[{a, b}, r, u, x], f[{a, b}, s, v, y]}

(* Thread over every other argument *)
In[11]:= Thread[f[{a, b}, {r, s}, {u, v}, {x, y}], List, {1, -1, 2}]
Out[11]= {f[a, {r, s}, u, {x, y}], f[b, {r, s}, v, {x, y}]}

(* By default, does not thread over heads other than List *)
In[12]:= Thread[f[a + b, c + d]]
Out[12]= f[a + b, c + d]

(* Thread with respect to Plus *)
In[13]:= Thread[f[a + b, c + d], Plus]
Out[13]= f[a, c] + f[b, d]

(* Elements that are not lists are repeated *)
In[14]:= Thread[f[{a, b, c}, h, {x, y, z}]]
Out[14]= {f[a, h, x], f[b, h, y], f[c, h, z]}
```

## Select
Filters elements from an expression matching a criterion.
- `Select[list, crit]`: Returns an expression with the same head as `list`, containing only those elements `e` for which `crit[e]` evaluates to `True`.
- `Select[list, crit, n]`: Returns only the first `n` matching elements.

**Features**:
- **NDArray**: a packed argument gives a packed result, identical to the
  equivalent `List` call. An empty selection has no packed form and comes back
  as `{}`, exactly as the `List` call does. The same holds for `TakeWhile`,
  `LengthWhile`, `SelectFirst`, `AllTrue`/`AnyTrue`/`NoneTrue`, `Join`,
  `Differences`, `First`/`Last`/`Most`/`Rest`, `RotateLeft`/`RotateRight`,
  `Riffle` and `Partition` — every one of which used to return the call
  *unevaluated* on an `NDArray`, because an `NDArray` is atomic and their
  element walks looked straight past it.
- **Compilable** inside `Compile[]` over a rank-1 array argument, together with
  `TakeWhile`, `LengthWhile`, `AllTrue`, `AnyTrue`, `NoneTrue`, `First` and
  `Last`. See [`control-flow.md`](control-flow.md) § Compile.
- **Compiled predicate** (2026-07-31). Over a rank-1 `float64` buffer, a
  criterion that is an ordinary comparison is compiled to bytecode and run
  without the interpreter — `Select`, `AllTrue`, `AnyTrue`, `NoneTrue`,
  `TakeWhile`, `LengthWhile` and `SelectFirst` all take it. The subset is a tree
  of order comparisons (`<`, `<=`, `>`, `>=`, including chains like
  `0.25 < # < 0.75 &`) whose operands are ordinary numeric bodies, combined with
  `And`, `Or` and `Not`:

  ```mathematica
  # > 0.5 &        0.1 < # < 0.9 &       Abs[#] > 2. &
  #^2 + 1. > 3. &  Not[# > 0.] &         # < 0. || # > 1. &
  ```

  Anything else — `PrimeQ`, `Equal`, a pattern test, a symbolic body — runs the
  interpreter exactly as before. Measured over 10⁶: `AllTrue` 396 ms → 9.90 ms,
  `TakeWhile` 315 ms → 6.22 ms, `Select` 82.6 ms → 2.36 ms.

  The compiled comparison reproduces the interpreter's **relative 2⁻⁴⁶
  tolerance** on inexact operands (`Less[1., 1. + 2.^-47]` is `False`), which is
  why it is confined to `float64`: two exact Integers compare through GMP with
  no tolerance at all, so an `int64` buffer declines. Every case is pinned by
  `tests/test_pred_compile.c`, which evaluates each source twice — compiled and
  interpreted — and requires identical output.

```mathematica
In[0]:= Select[NDArray[{1., 2., 3.}], # > 1 &]
Out[0]= NDArray[{2.0, 3.0}]

In[1]:= Select[{1, 2, 4, 7, 6, 2}, EvenQ]
Out[1]= {2, 4, 6, 2}

In[2]:= Select[{1, 2, 4, 7, 6, 2}, # > 2 &, 1]
Out[2]= {4}
```
- The count must be a non-negative integer or `Infinity`; otherwise `Select::innf` and the call stays unevaluated (audit Select#1). `Select[crit][list]` is the operator form.

## TakeWhile, LengthWhile
Act on the *leading* run of elements satisfying a criterion.
- `TakeWhile[list, crit]`: the longest leading run of elements `e` for which `crit[e]` is `True` (same head as `list`).
- `LengthWhile[list, crit]`: the length of that run.
- Over an association the criterion tests the values: `TakeWhile` keeps the matching leading entries (keys preserved), `LengthWhile` counts them.

```mathematica
In[1]:= TakeWhile[{1, 2, 3, 5, 1}, # < 3 &]
Out[1]= {1, 2}

In[2]:= LengthWhile[{1, 2, 3, 5, 1}, # < 3 &]
Out[2]= 2

In[3]:= TakeWhile[<|"a" -> 1, "b" -> 2, "c" -> 5|>, # < 3 &]
Out[3]= <|"a" -> 1, "b" -> 2|>
```


## AllTrue, AnyTrue, NoneTrue

- `AllTrue[expr, test, levelspec]` (and `AnyTrue`, `NoneTrue`; optional `Heads -> True`) tests the parts at the levels of `levelspec`, as `Level` collects them: `AnyTrue[{1, {2}}, EvenQ, Infinity]` is `True` (audit AllTrue#1, AnyTrue#1, NoneTrue#1).
Test a predicate across the elements of a list (or the values of an association).
- `AllTrue[list, test]`: `True` if `test[e]` is `True` for every element (and for an empty list).
- `AnyTrue[list, test]`: `True` if `test[e]` is `True` for some element.
- `NoneTrue[list, test]`: `True` if `test[e]` is `True` for no element.

Left unevaluated when a test result is neither `True` nor `False`.

```mathematica
In[1]:= AllTrue[{2, 4, 6}, EvenQ]
Out[1]= True

In[2]:= AnyTrue[{1, 3, 4}, EvenQ]
Out[2]= True

In[3]:= NoneTrue[{1, 3, 5}, EvenQ]
Out[3]= True
```

## SortBy
Sort by a key function.
- `SortBy[list, f]`: sorts the elements of `list` by the canonical order of `f[element]` (the key is evaluated once per element).
- `SortBy[list, {f1, f2, ...}]`: sorts by `f1`, breaking ties with `f2`, and so on.
- `SortBy[assoc, f]`: sorts an association by `f` applied to each value (keys follow their values).
- `SortBy[f]`: operator form — `SortBy[f][expr]` is `SortBy[expr, f]`.
- A visible `NDArray` sorts as its List does and the result stays an
  `NDArray`: `SortBy[NDArray[{{1, 2, 3}, {5, 6, 7}}], -Total[#] &]` is
  `NDArray[{{5, 6, 7}, {1, 2, 3}}]`.

```mathematica
In[1]:= SortBy[{-3, 1, -2, 4}, Abs]
Out[1]= {1, -2, -3, 4}

In[2]:= SortBy[{"ccc", "a", "bb"}, StringLength]
Out[2]= {"a", "bb", "ccc"}

In[3]:= SortBy[Abs][{-3, 1, -2}]
Out[3]= {1, -2, -3}

In[4]:= SortBy[{{1, 3}, {1, 1}, {2, 0}, {1, 2}}, {First, Last}]
Out[4]= {{1, 1}, {1, 2}, {1, 3}, {2, 0}}
```

## MaximalBy, MinimalBy
Select the extreme elements by a key function.
- `MaximalBy[list, f]`: the element(s) of `list` for which `f` is maximal (all ties, in order).
- `MinimalBy[list, f]`: the element(s) for which `f` is minimal.
- Over an association, gives the entries whose value maximises/minimises `f` (an association).
- `MaximalBy[f]` / `MinimalBy[f]`: operator forms.
- A visible `NDArray` answers as its List does, as an `NDArray`:
  `MaximalBy[NDArray[{{1, 2, 3}, {5, 6, 7}}], Total]` is `NDArray[{{5, 6, 7}}]`.

```mathematica
In[1]:= MaximalBy[{1, -5, 3, -5, 2}, Abs]
Out[1]= {-5, -5}

In[2]:= MinimalBy[<|"a" -> 1, "b" -> 3, "c" -> 2|>, Identity]
Out[2]= <|"a" -> 1|>
```
- f-values are ranked numerically (`MaximalBy[{Pi, 4}, Identity]` is `{4}`), and `MaximalBy[list, f, n]` / `UpTo[n]` gives the n best, best first (audit MaximalBy#1/#2).

## TakeLargest, TakeSmallest, TakeLargestBy, TakeSmallestBy
Take the ranked extreme elements.
- `TakeLargest[list, n]`: the `n` largest elements, in descending order.
- `TakeSmallest[list, n]`: the `n` smallest, in ascending order.
- `TakeLargestBy[list, f, n]` / `TakeSmallestBy[list, f, n]`: rank by `f[element]`.
- Over an association these rank by value (or `f[value]`), returning an association.
- If `n` exceeds the length, all elements are returned (still ranked).
- `n` may be `UpTo[n]`: at most `n` elements (`TakeLargest[{3, 1, 2}, UpTo[5]]` is `{3, 2, 1}`).
- Real numbers rank by **numeric value** -- symbolic constants included, so
  `TakeLargest[{1, Pi, 4}, 1]` is `{4}` and `-Infinity` ranks below every
  real -- with close values decided by a certified comparison; anything that
  is not a real number ranks after them, in canonical order (audit
  TakeLargest#1/#2, TakeLargestBy#1, TakeSmallestBy#1).
- `TakeLargestBy` / `TakeSmallestBy` over a visible `NDArray` answer as on
  its List, presented as an `NDArray`.

```mathematica
In[1]:= TakeLargest[{3, 1, 4, 1, 5, 9, 2, 6}, 3]
Out[1]= {9, 6, 5}

In[2]:= TakeLargest[<|"a" -> 3, "b" -> 9, "c" -> 1, "d" -> 6|>, 2]
Out[2]= <|"b" -> 9, "d" -> 6|>

In[3]:= TakeLargestBy[{-9, 2, -3, 5}, Abs, 2]
Out[3]= {-9, 5}
```

> **Packed arrays.** Over a real buffer these keep a bounded heap, so the
> cost is `O(n log k)` rather than a full sort. An **integer** buffer takes
> the ordinary path: ordering it through `double` would compare two integers
> past 2^53 equal.
- The count may be `UpTo[n]`; `Missing[...]` and `Indeterminate` are excluded (audit TakeLargest#3/#4). The same holds for `TakeSmallest`, `TakeLargestBy` and `TakeSmallestBy`.

## ReverseSort, ReverseSortBy
Sort into descending order.
- `ReverseSort[list]`: descending order (Reverse of `Sort`).
- `ReverseSortBy[list, f]`: descending by `f[element]`.
- Over an association, sort the entries by value (or `f` of value), descending.

```mathematica
In[1]:= ReverseSort[{3, 1, 4, 1, 5, 9, 2}]
Out[1]= {9, 5, 4, 3, 2, 1, 1}

In[2]:= ReverseSort[<|"a" -> 3, "b" -> 1, "c" -> 2|>]
Out[2]= <|"a" -> 3, "c" -> 2, "b" -> 1|>
```

## SelectFirst, FirstCase
Find the first match, with a fallback.
- `SelectFirst[list, pred]`: the first element for which `pred` is `True`, else `Missing["NotFound"]`; `SelectFirst[list, pred, default]` uses `default`.
- `FirstCase[expr, patt]`: the first element matching `patt`, else `Missing["NotFound"]`; `FirstCase[expr, patt, default]` uses `default`.
- Over an association both test the values and return the first matching value.
- `FirstCase` is `HoldRest`: the default is evaluated only when nothing matches (audit FirstCase#1, v0.6709).

```mathematica
In[1]:= SelectFirst[{1, 3, 4, 5, 6}, EvenQ]
Out[1]= 4

In[2]:= FirstCase[{1, 2, 3, 4}, _?EvenQ]
Out[2]= 2

In[3]:= SelectFirst[{1, 3, 5}, EvenQ, None]
Out[3]= None
```

## Scan
- **Argument and option checks.** `Options[Scan]` is `{Heads -> False}`. Calls are checked against the declared arity and `Options[Scan]` before the C code runs (see `src/arity.h`): an unknown option is `Scan::optx` ("Unknown option Foo in ..."), a non-option beyond the positional arguments is `Scan::nonopt`, and a list of option rules is read as the rules themselves.
`Scan[f, expr]` applies `f` to each element of `expr` for its side effects and
returns `Null`, discarding the results (unlike `Map`, it builds no new
expression). `Scan[f, expr, levelspec]` applies `f` to the parts of `expr`
selected by `levelspec` (default `{1}`), traversing depth-first with leaves
visited before roots.

`levelspec` follows the standard convention: `n` = levels 1 through `n`,
`{n}` = level `n` only, `{n1, n2}` = levels `n1` through `n2`, `Infinity` =
all levels; negative levels count depth from the bottom (`-1` = leaves), and
positive/negative bounds may be mixed (e.g. `{2, -3}`). Level 0 is the whole
expression.

Early exit: a `Throw` inside `f` propagates to an enclosing `Catch`;
`Return[ret]` makes the final value of `Scan` equal to `ret`. With
`Heads -> True`, heads of expressions are also visited. Over an association at
the default level, `f` is applied to each value. `Scan` also fast-paths over a
packed `NDArray`, applying `f` to each leading-axis part (a scalar for a rank-1
array, a sub-array row for higher rank).

```mathematica
In[1]:= s = 0; Scan[(s = s + #) &, <|"a" -> 1, "b" -> 2, "c" -> 3|>]; s
Out[1]= 6

In[2]:= Scan[Print, {{{a}}}, Infinity]
        a
        {a}
        {{a}}

In[3]:= Catch[Scan[If[# > 5, Throw[#]] &, {2, 4, 6, 8}]]
Out[3]= 6

In[4]:= Scan[Print, {a, b}, Heads -> True]
        List
        a
        b
```

## Fold, FoldList over associations
`Fold` and `FoldList` leave an association unevaluated; fold over its `Values`.

```mathematica
In[1]:= Fold[Plus, 0, Values[<|"a" -> 1, "b" -> 2, "c" -> 3|>]]
Out[1]= 6

In[2]:= FoldList[Plus, 0, Values[<|"a" -> 1, "b" -> 2, "c" -> 3|>]]
Out[2]= {0, 1, 3, 6}
```

## The automatic numeric fast path

`Nest`, `NestList`, `Fold`, `FoldList`, `FixedPoint`, `FixedPointList`,
`NestWhile`, `NestWhileList`, `Map`, `Scan` and `Accumulate` recognise the case
where the whole loop is machine-real arithmetic and run it as compiled `double`
bytecode (`src/numloop.c`) instead of re-interpreting the body per element. It
is entirely transparent — the same answer, several times faster — and needs no
`Compile[]` wrapper:

```mathematica
In[1]:= Timing[Length[NestList[3.5 # (1 - #) &, 0.31, 200000]]][[1]]
Out[1]= 0.032
```

The path is declined, silently and with no change in result, whenever the body
leaves the arithmetic subset (a `Print`, an assignment, a symbolic head), any
element is not a machine number, or an intermediate goes non-finite — the
interpreter then produces the authoritative answer.

**Exactness is preserved position by position.** A value these heads *compute*
is inexact once the body carries a real literal, but a value they hand back
*unevaluated* keeps the exact type it came in with, and the fast path never
rounds one into the other — it is the same rule that makes `Out[8]` of the
`NestList` section above open on the exact Integer `1000`:

```mathematica
In[2]:= NestList[# + 0. &, 1, 3]
Out[2]= {1, 1., 1., 1.}

In[3]:= Map[# &, {1., 2, 3}]
Out[3]= {1., 2, 3}

In[4]:= Accumulate[{1, 2., 3}]
Out[4]= {1, 3., 6.}
```

The seed at `[[1]]` of every `*List` head, `Nest[f, x, 0]`, a `NestWhile` whose
test fails immediately, and any element a body simply returns (`#2 &`) are all
pass-through positions of this kind.

## Function

- `Function[params, body, Orderless]` takes its arguments in canonical order (audit Function#4). A named-parameter function called with fewer arguments than parameters issues `Function::fpct` and stays unevaluated (audit Function#5).

## ComposeList

- Each step is evaluated once and fed to the next, so side effects run once per function and long lists do not recurse (audit ComposeList#1/#2).

## MinimalBy

- f-values are ranked numerically, and `MinimalBy[list, f, n]` / `UpTo[n]` gives the n smallest, smallest first, ties by position (audit MinimalBy#1).

## FoldPairList, FoldPair
- `FoldPairList[f, y0, {a1, ..., an}]` gives `{x1, ..., xn}` where each step evaluates
  `f[y_(i-1), a_i] = {x_i, y_i}`: `x_i` is emitted and `y_i` is the state passed on.
  `FoldPairList[f, y0, list, g]` emits `g[{x_i, y_i}]` instead.
- `FoldPair[f, y0, list]` (and `FoldPair[f, y0, list, g]`) gives the last emitted value.
- A step that does not return a two-element list leaves the call unevaluated. `Protected`.

## FoldWhile, FoldWhileList
- `FoldWhile[f, x, {a1, a2, ...}, test]` folds `f` from `x` while `test` of the current value
  is `True`, and returns the first value for which it is not (or the last value when the list
  runs out): `FoldWhile[Plus, 0, {1, 2, 3, 4}, # < 5 &]` is `6`.
- `FoldWhileList` gives every value visited, `x` first. The multi-value test forms are not
  implemented. `Protected`.

## BlockMap
- `BlockMap[f, list, n]` is `Map[f, Partition[list, n]]`; `BlockMap[f, list, n, d]` uses
  offset `d`. The blocks are `Partition`'s, so nested lists and block-size lists work wherever
  `Partition` does. `Protected`.

## SequenceCases, SequencePosition, SequenceReplace
- `SequenceCases[list, patt]` gives the contiguous sublists of `list` matching the list
  pattern `patt` (`{x_, y_} /; y > x`, `{1, __}`, ...); `SequenceCases[list, patt -> rhs]`
  gives `rhs` for each; a third argument `n` stops after `n`. Matching is `MatchQ`'s, scanned
  left to right, longest match first at each position, non-overlapping unless
  `Overlaps -> True`.
- `SequencePosition[list, patt]` gives the `{start, end}` spans of those matches.
- `SequenceReplace[list, patt -> rhs]` replaces each matching sublist by the single element
  `rhs`; a list of rules is tried in order at each position, and a third argument limits the
  number of replacements. All `Protected`.

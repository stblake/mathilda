# Structural Manipulation

## Part
Extracts subparts of an expression.
- `expr[[i]]` or `Part[expr, i]`: Extracts the $i$-th element.
- `expr[[i, j, ...]]` or `Part[expr, i, j, ...]]`: Extracts nested parts.
- `expr[[{i, j, ...}]]`: Extracts a list of specific parts.
- `expr[[All]]`: Represents all elements at a given level.

A `Span` that runs off either end (`{a, b, c, d, e}[[2 ;; 10]]`) is
`Part::take` and the Part stays unevaluated; the empty span just inside the
list (`{a, b, c}[[3 ;; 2]]`) is `{}`. Lists and associations share the rule.

A part that cannot be taken names its defect and the Part stays unevaluated:
`Part::partw` for an index past the end (`{a, b, c}[[5]]`), `Part::partd` for an
index below an atom (`x[[1]]`, `{a, b}[[1, 1]]`), `Part::pkspec1` for a non-integer
number (`{a, b, c}[[1.5]]`). A symbolic index is left silent. `Extract` reports the
same cases as `Extract::partw` / `Extract::partd`.

**Features**: 
- Supports negative indices to count from the end (`-1` is the last element).
- `expr[[0]]` returns the `Head` of the expression. This is permitted even for atomic expressions.
- Mapping `All` across a dimension allows column extraction from matrices.

```mathematica
In[1]:= {a, b, c, d}[[2]]
Out[1]= b

In[2]:= {a, b, c, d}[[-1]]
Out[2]= d

In[3]:= 123[[0]]
Out[3]= Integer
```

## Indexed
`Indexed[expr, i]` or `Indexed[expr, {i, j, ...}]` is the component of `expr`
with those indices (`src/indexed.c`, issue #127).
- A single index becomes a list: `Indexed[x, 1]` is `Indexed[x, {1}]`;
  `Indexed[x, {}]` is `x`.
- While `expr` is not a List, it stays symbolic and works as a variable:
  `D[Indexed[x, 1]^2, Indexed[x, 1]]` is `2 Indexed[x, {1}]`.
- Once `expr` is a List (packed or not), the integer indices are applied one at
  a time: `Indexed[{a, b, c}, 2]` is `b`, `Indexed[x, 1] /. x -> {a, b}` is `a`.
  The walk stops at the first index that is not an integer, keeping the rest:
  `Indexed[{{a, b}, {c, d}}, {1, All}]` is `Indexed[{a, b}, {All}]`.
- A zero or non-integer numeric index emits `Indexed::ind`, an index past the
  end `Indexed::partw`; the call then stays as entered. An Association is left
  alone.
- `TeXForm` gives `x_{1\, 2}`. Attributes `NHoldRest`, `Protected` (the
  reference also has `ReadProtected`, which Mathilda does not set here). Structural:
  no numeric kernel or `Compile` lowering applies.

## Extract
Extracts the part of an expression at the position specified by `pos`.
- `Extract[expr, pos]`
- `Extract[expr, {pos1, pos2, ...}]`
- `Extract[expr, pos, h]`
- `Extract[pos]`

**Features**:
- Position specifications have the same form as those returned by `Position`.
- `Extract[expr, {i, j, ...}]` is equivalent to `Part[expr, i, j, ...]`.
- `pos` can be of the more general form `{part1, part2, ...}` where `parti` are `Part` specifications such as an integer `i`, `All` or `Span`.
- You can use `Extract[expr, ..., Hold]` to extract parts without evaluation.
- `Extract[expr, {}]` is `{}` (an empty list of positions), and `Extract[expr, {{}}]`
  is `{expr}` (the one empty path) (v0.586).
- Reads a [packed list](packed-arrays.md) through the buffer, the same gather
  `Part` uses, so pulling three elements out of a 10^6-element array costs three
  reads rather than a materialisation of the whole array. An element from an
  integer buffer comes back as an exact `Integer`. `Extract[expr, {0}]` is head
  extraction and is unaffected.

## Span
- `i;;j`: Represents a span of elements `i` through `j`.
- `i;;`: Represents a span from `i` to the end.
- `;;j`: Represents a span from the beginning to `j`.
- `;;`: Represents a span that includes all elements.
- `i;;j;;k`: Represents a span from `i` through `j` in steps of `k`.
- `i;;;;k`: Represents a span from `i` to the end in steps of `k`.
- `;;j;;k`: Represents a span from the beginning to `j` in steps of `k`.
- `;;;;k`: Represents a span from the beginning to the end in steps of `k`.

**Features**:
- `m[[i;;j;;k]]` is equivalent to `Take[m, {i, j, k}]` but evaluated natively within `Part`.
- `m[[i;;j]] = v` can be used to assign `v` iteratively over a span of elements. If `v` is a list, elements are assigned sequentially. If `v` is a non-list expression, it is assigned uniformly to all elements in the span.
- When used in `Part`, negative `i` and `j` count from the end.
- `i` and `j` can be of the form `UpTo[n]` to restrict endpoints to the actual length of the list.
- Any argument of `Span[...]` can be `All`.

```mathematica
In[1]:= {a, b, c, d, e, f, g, h}[[2;;5]]
Out[1]= {b, c, d, e}

In[2]:= {a, b, c, d, e, f, g, h}[[1;;-1;;3]]
Out[2]= {a, d, g}

In[3]:= t = {a, b, c, d, e, f, g, h}; t[[2;;5]] = x; t
Out[3]= {a, x, x, x, x, f, g, h}

In[4]:= t = {a, b, c, d, e, f, g, h}; t[[2;;5]] = {p, q, r, s}; t
Out[4]= {a, p, q, r, s, f, g, h}

In[5]:= Range[10][[3;;All]]
Out[5]= {3, 4, 5, 6, 7, 8, 9, 10}
```

## Head
Returns the top-level wrapper of an expression.
- `Head[expr]`: gives the head of `expr`.
- `Head[expr, h]`: wraps the result with `h`, i.e. returns `h[Head[expr]]`.

**Features**:
- For functions, returns the symbol or expression acting as the head.
- For atoms, returns the symbolic type name: `Integer`, `Real`, `Rational`, `Complex`, `Symbol`, or `String`.
- The raw objects return their own heads: `SparseArray`, `NDArray` (`List` for
  a packed list), and `CompiledFunction` for the object `Compile` returns
  (v0.6060; before, `Head` stayed unevaluated on it).

```mathematica
In[1]:= Head[f[x]]
Out[1]= f

In[2]:= Head[3/4]
Out[2]= Rational

In[3]:= Head[a + b, f]
Out[3]= f[Plus]
```

## Length
Returns the number of arguments in an expression.
- `Length[expr]`

**Features**: 
- Returns the count of top-level arguments for functions.
- Returns `0` for all atomic expressions, including rational and complex
  numbers (`Length[3/4]` and `Length[2 + 3 I]` are `0`).

**Rational and Complex are atoms.** `3/4` and `2 + 3 I` are stored as
two-argument `Rational`/`Complex` nodes, but every structural builtin treats
them as atoms (shared helper `expr_is_number_atom`, `src/common.h`):

| Builtin | Result on a number atom |
|---|---|
| `Dimensions`, `ArrayDepth` | `{}`, `0` |
| `Apply`, `ReplacePart` | unchanged |
| `Take`, `Drop`, `Append`, `Prepend`, `Sort`, `SortBy`, `Reverse`, `Flatten`, `Select` | `::normal`, unevaluated |
| `Delete` | `::partw`, unevaluated |
| `Insert` | `::ins`, unevaluated |

Patterns still see the stored form: `MatchQ[1/2, Rational[a_, b_]]` and
`MatchQ[1/2, h_[___]]` are `True`.

```mathematica
In[1]:= Length[{a, b, c}]
Out[1]= 3
```

## Dimensions

- No depth cap: a plain nest is measured to any depth (`Length[Dimensions[Nest[List, 1, 70]]]` is `70`; it stopped at 64, audit Dimensions#2). `Dimensions[expr, Infinity]` takes the `Infinity` symbol too.
Returns the list of lengths of levels in a nested rectangular structure.
- `Dimensions[expr]`: gives the dimensions of `expr` at every level where
  it is not ragged.
- `Dimensions[expr, n]`: limits the result to the first `n` levels.

`expr` is treated as a full array only at levels where every sub-piece
shares the same head and length; ragged levels are not counted.
`Dimensions` always returns a `List` (the empty `List {}` for atoms).

```mathematica
In[1]:= Dimensions[{{1, 2}, {3, 4}}]
Out[1]= {2, 2}

In[2]:= Dimensions[{{a, b, c}, {d, e}, {f}}]
Out[2]= {3}

In[3]:= Dimensions[{{{{a, b}}}}]
Out[3]= {1, 1, 1, 2}

In[4]:= Dimensions[{{{{a, b}}}}, 2]
Out[4]= {1, 1}

In[5]:= Dimensions[1]
Out[5]= {}
```

## First, Last, Most, Rest
Convenience functions for accessing parts of a sequence.
- `First[expr]`: Equivalent to `expr[[1]]`.
- `Last[expr]`: Equivalent to `expr[[-1]]`.
- `Most[expr]`: Returns all elements except the last.
- `Rest[expr]`: Returns all elements except the first.

## Reverse

- The level argument is a positive machine integer or a list of them; anything else (`0`, `-1`, `x`, `1.5`, `{1, x}`) is `Reverse::ilsmp` and the call stays unevaluated (audit Reverse#2).
Reverses the order of elements.
- `Reverse[expr]`: Reverses top-level elements.
- `Reverse[expr, n]`: Reverses elements at level `n`.
- `Reverse[expr, {n1, n2, ...}]`: Reverses at levels `n1`, `n2`, etc.
- Numbers are atoms: a level past the array never reaches inside a `Rational`
  or a `Complex`, so `Reverse[{5/4, 7/2}, 2]` is `{5/4, 7/2}` (non-atomic
  expressions of any head are reversed: `Reverse[{f[1, 2]}, 2]` is `{f[2, 1]}`).

An atom (`Reverse[x]`, `Reverse[5]`) is `Reverse::normal`, unevaluated.

## RotateLeft, RotateRight
Cycles elements.
- `RotateLeft[expr, n]`: Cycles `n` positions to the left.
- `RotateLeft[expr]`: Cycles 1 position to the left.
- `RotateLeft[expr, {n1, n2, ...}]`: Cycles at successive levels.
- `RotateRight[...]`: Similar, but cycles to the right.

## PadLeft, PadRight
Pads a (possibly ragged, possibly nested) array to a requested length or set
of dimensions. `PadLeft` pads on the left; `PadRight` is its exact mirror,
padding on the right. The head of `list` need not be `List` (it is preserved).
- `PadLeft[list, n]`: length-`n` list, padded with `0` on the left.
- `PadLeft[list, n, x]`: pads by repeating the element `x`.
- `PadLeft[list, n, {x1, x2, ...}]`: pads by cyclically repeating the `xi`.
- `PadLeft[list, n, padding, m]`: leaves a margin of `m` padding elements on
  the right (`PadRight`: on the left); negative `m` truncates `m` elements.
- `PadLeft[list, {n1, n2, ...}]`: builds a full nested array with length `ni`
  at level `i`, padding ragged data; a nested `padding` block is tiled.
- `PadLeft[list]` / `PadLeft[list, Automatic, x]`: pads a ragged array to a
  full rectangular array (with `0`, resp. `x`).
- A negative length `n` pads on the opposite side.

A margin that is not a machine integer or a List of them (`m`, `2.`) is
`PadRight::ilsmp` / `PadLeft::ilsmp`, unevaluated -- never read as 0.

```
In[1]:= PadLeft[{a, b, c}, 10, {x, y, z}]
Out[1]= {z, x, y, z, x, y, z, a, b, c}

In[2]:= PadRight[{{a, b}, {c}}, {3, 5}]
Out[2]= {{a, b, 0, 0, 0}, {c, 0, 0, 0, 0}, {0, 0, 0, 0, 0}}
```

## Transpose

- `Transpose[list, m <-> n]` exchanges levels `m` and `n` (audit Transpose#1).
Transposes levels in a rectangular array.
- `Transpose[list]`: Transposes the first two levels.
- `Transpose[list, {n1, n2, ...}]`: Level `k` becomes level `nk` in result.
  A repeated index (e.g. `{1, 1}`) extracts the corresponding diagonal; a spec
  shorter than the depth leaves the remaining levels in place.

**Features**:
- `Protected`.
- Works only on rectangular arrays.
- A vector is its own transpose: `Transpose[{1, 2, 3}]` and
  `Transpose[{1, 2, 3}, {1}]` are `{1, 2, 3}` (a packed vector stays packed).
- `Transpose[m, {1, 1}]` extracts the diagonal of a square matrix; levels of
  unequal lengths emit `Transpose::diagnl` ("Level rearrangement {1, 1} would
  require collapsing dimensions of unequal lengths.") and stay unevaluated --
  for a `SparseArray` too.
- Spec messages (the call stays unevaluated): `::perm1` (an entry that is not
  a positive machine integer), `::perm2` (an entry beyond the spec's length),
  `::newdims` (a result level with no source, `{2, 2}`), `::tperm` (a
  non-identity spec longer than the depth), `::permspec` (a non-list spec),
  `::nmtx` (`Transpose[{a, {b}}]`: the first two levels are not rectangular).

```mathematica
In[1]:= Transpose[{{a, b}, {c, d}}]
Out[1]= {{a, c}, {b, d}}

In[2]:= Transpose[{{a, b}, {c, d}}, {1, 1}]
Out[2]= {a, d}
```

## ConjugateTranspose

- A ragged list whose top two levels are not rectangular (`{{1, I}, {3}}`) is `ConjugateTranspose::nmtx`, unevaluated -- it was conjugated as if it were a vector (audit ConjugateTranspose#1).
Conjugate transpose (Hermitian transpose) of an array.
- `ConjugateTranspose[m]`: equivalent to `Conjugate[Transpose[m]]`.
- `ConjugateTranspose[m, spec]`: equivalent to `Conjugate[Transpose[m, spec]]`.

**Features**:
- `Protected`.
- On a 1-D vector, `ConjugateTranspose[vec]` conjugates the entries but
  does not change the shape of `vec` (matches the reference convention).
- For symbolic entries, `Conjugate[x]` is left wrapped around `x`.
- Works on higher-rank tensors with the same `spec` semantics as
  `Transpose`.
- Reads and returns a [packed list](packed-arrays.md) at every rank, including
  the rank-1 form. A **real** buffer skips the conjugation entirely — it is the
  identity there, and running it would be a second full pass over the data.

```mathematica
In[1]:= ConjugateTranspose[{{1, 2 I, 3}, {3 + 4 I, 5, I}}]
Out[1]= {{1, 3 - 4 I}, {-2 I, 5}, {3, -I}}

In[2]:= ConjugateTranspose[{{a + b I, c + d I}}]
Out[2]= {{Conjugate[a] - I Conjugate[b]}, {Conjugate[c] - I Conjugate[d]}}

In[3]:= ConjugateTranspose[{1, 2 I, 3 + 4 I}]
Out[3]= {1, -2 I, 3 - 4 I}
```

## Take, Drop
- `UpTo[n]` needs `n >= 0`: `Take[list, UpTo[-2]]` is `Take::seqs` (and `Drop::seqs`), unevaluated; it used to read as the last two.

## Reverse, RotateLeft, RotateRight

An atom is `RotateLeft::normal` / `RotateRight::normal`, and an explicit
non-integer amount `::rspec`, each leaving the call unevaluated; a symbolic
amount stays unevaluated silently. The amount is reduced modulo the length
before it changes sign, so `RotateRight[{a, b, c}, -2^63]` is `{c, a, b}`.

```mathematica
In[1]:= Reverse[{a, b, c}]
Out[1]= {c, b, a}

In[2]:= RotateLeft[{a, b, c}, 1]
Out[2]= {b, c, a}

In[3]:= RotateRight[{a, b, c}, 1]
Out[3]= {c, a, b}
```

## Most, Rest

An atom is `Most::normal` / `Rest::normal`; an expression with no elements
is `Most::norest` / `Rest::norest` ("Cannot take Most of expression {} with
length zero."). Either way the call stays unevaluated.

```mathematica
In[1]:= Most[{a, b, c}]
Out[1]= {a, b}

In[2]:= Rest[f[x, y]]
Out[2]= f[y]
```

## Take, Drop
Extract or remove sequences of elements.
- `Take[expr, spec]`: Extracts elements according to `spec`.
- `Drop[expr, spec]`: Removes elements according to `spec`.

Positions off the end are `Take::take` / `Drop::drop`, naming them as
written (`Take[{a, b, c}, {-4}]`: "positions -4 through -4"). An atom is
`::normal`; a spec that is not a sequence specification (`1.5`, a symbol)
is `::seqs` at its position; more specs than the object has levels
(`Take[{a, b, c}, 1, 1]`) is `::partd`. Each leaves the call unevaluated.

## Flatten

- `Flatten[list, {{s11, s12, ...}, {s21, ...}, ...}]` combines levels `s11, s12, ...` of `list` into level 1 of the result, `s21, ...` into level 2, and so on (unnamed levels up to the deepest named one follow as levels of their own): `Flatten[m, {{2}, {1}}]` is the transpose, ragged lists included (`Flatten[{{a, b, c}, {d, e}, {f}}, {{2}, {1}}]` is `{{a, d, f}, {b, e}, {c}}`; audit Flatten#2). A level that is neither a non-negative integer, `Infinity` (a positive BigInt counts as `Infinity`), nor such a list is `Flatten::flev` (audit Flatten#4).
Flattens out nested lists.
- `Flatten[list]`: Flattens all levels.
- `Flatten[list, n]`: Flattens up to level `n`; `n` may be `Infinity`.
- `Flatten[list, n, h]`: Flattens subexpressions with head `h`.
- The default head is the head of `list` itself, so
  `Flatten[f[a, f[b, c], f[f[d]]]]` is `f[a, b, c, d]` (it used to be always
  `List`, so a non-List expression came back unchanged).
- A negative level emits `Flatten::flev` and stays unevaluated, for a List, a
  packed list and a `SparseArray` alike.

## FlattenAt
Splices the subexpression at one or more positions into its parent, removing
that subexpression's head. Works on any head, not just `List`. Position
resolution (negative indices, single deep path, list of paths) is the shared
`MapAt`/`ReplaceAt` walker; an out-of-range position leaves the call
unevaluated. Attribute: `Protected`.
- `FlattenAt[list, n]`: Flattens the sublist at element `n`; a negative `n`
  counts from the end. `FlattenAt[{a,{b,c},{d,e},{f}}, 2]` → `{a,b,c,{d,e},{f}}`.
- `FlattenAt[expr, {i,j,...}]`: Flattens the part at a single deep position.
- `FlattenAt[expr, {{i1,...},{i2,...},...}]`: Flattens at several positions,
  each resolved against the original expression.
  `FlattenAt[{a,{b,c},{d,e},{f}}, {{2},{4}}]` → `{a,b,c,{d,e},f}`.
- Exactly two arguments: `FlattenAt[{a, {b}}]` is `FlattenAt::argr` ("FlattenAt
  called with 1 argument; 2 arguments are expected.") and stays unevaluated; it
  used to return its argument.

The splice is done by `FlattenAt` itself, so it also happens inside
`HoldComplete` (`FlattenAt[HoldComplete[{a, b}], 1]` is `HoldComplete[a, b]`);
position `{}` names the whole expression, which has nothing to splice into
(`FlattenAt::psl`, unevaluated).

Because the head at the position is removed, `FlattenAt[{1,{{2},{3}},4}, {2}]`
gives `{1,{2},{3},4}`; use `MapAt[Flatten, …]` to flatten *within* a part
instead.

## ArrayFlatten
Creates a single flattened matrix from a matrix of matrices (block matrix).
- `ArrayFlatten[a]`: For a matrix of matrices, yields a matrix whose elements are in the same order as in `MatrixForm[a]`. Equivalent to `Flatten[a, {{1,3},{2,4}}]`.
- `ArrayFlatten[a, r]`: Flattens out `r` pairs of levels of a rank-`2r` array, giving a rank-`r` array. Equivalent to `Flatten[a, {{1,r+1},...,{r,2r}}]`.

**Features**:
- `Protected`. Default `r = 2`.
- Blocks must fit: matrices in the same grid row must share their first dimension, and matrices in the same column their second; the output size along an axis is the sum of the block sizes. Disagreeing blocks leave the call unevaluated.
- Elements whose array depth is less than `r` are treated as scalars and replicated to fill a rank-`r` block (e.g. `0` becomes a zero block).
- Only a block's first `r` levels are inspected; anything deeper (however deeply nested, or ragged) is element content carried along verbatim (audit ArrayFlatten#1).

```
In[1]:= m = {{1, 2}, {3, 4}}; ArrayFlatten[{{0, 0, m}, {m, m, 0}}]
Out[1]= {{0, 0, 0, 0, 1, 2}, {0, 0, 0, 0, 3, 4}, {1, 2, 1, 2, 0, 0}, {3, 4, 3, 4, 0, 0}}
```

## Join
Concatenates lists or other expressions that share the same head.
- `Join[list1, list2, ...]`: Concatenates the elements of all lists into a single expression.
- `Join[list1, list2, ..., n]`: Joins the objects at level `n` in each of the lists.
- `Join[]` is `{}`. An atom operand is `Join::normal`, operands of different heads
  `Join::heads` ("Heads List and f at positions 1 and 2 are expected to be the
  same."); either way the call stays unevaluated.

**Features**:
- `Flat`, `OneIdentity`, `Protected` (audit Join#2, v0.6709).
- All arguments must share the same head; returns unevaluated if heads differ.
- Works on any head, not just `List` (e.g., `Join[f[a], f[b]]` gives `f[a, b]`).
- `Join[list1, list2, ..., n]` handles ragged arrays by concatenating successive elements at level `n`.
- Packed operands of one dtype whose dimensions agree except at level `n` join on the buffer: one copy per slab, and the result is packed. An NTT butterfly `Join[Mod[u + v, q], Mod[u - v, q], 2]` on 8×64 blocks went from 110 µs to 0.7 µs. Anything else (plain lists, mixed dtypes, ragged shapes) takes the list path.

```mathematica
In[1]:= Join[{a, b, c}, {x, y}, {u, v, w}]
Out[1]= {a, b, c, x, y, u, v, w}

In[2]:= Join[{1, 2}, {3, 4}]
Out[2]= {1, 2, 3, 4}

In[3]:= Join[f[a, b], f[c, d]]
Out[3]= f[a, b, c, d]

In[4]:= Join[{{a, b}, {c, d}}, {{1, 2}, {3, 4}}, 2]
Out[4]= {{a, b, 1, 2}, {c, d, 3, 4}}

In[5]:= Join[{{1}, {5, 6}}, {{2, 3}, {7}}, {{4}, {8}}, 2]
Out[5]= {{1, 2, 3, 4}, {5, 6, 7, 8}}

In[6]:= Join[{{x}}, {{1, 2}, {3, 4}}, 2]
Out[6]= {{x, 1, 2}, {3, 4}}
```

## Catenate
`Catenate[{e1, e2, ...}]` takes a single list and flattens one level: the `ei`
must share a head, and their elements are concatenated under it. A list of
associations gives the List of all their values, in order (it does not merge
the associations; `Merge` / `Join` do that).

**Features**:
- `Protected`.
- All elements must share a head; returns unevaluated for mixed heads.
- `Catenate[{}]` gives `{}`.

```mathematica
In[1]:= Catenate[{{1, 2}, {3, 4}, {5}}]
Out[1]= {1, 2, 3, 4, 5}

In[2]:= Catenate[{<|"a" -> 1, "b" -> 2|>, <|"b" -> 3, "c" -> 4|>}]
Out[2]= {1, 2, 3, 4}

In[3]:= Catenate[Values[GroupBy[Range[6], EvenQ]]]
Out[3]= {1, 3, 5, 2, 4, 6}
```

## Partition
Partitions a list into sublists.
- `Partition[list, n]`: Non-overlapping sublists of length `n`.
- `Partition[list, n, d]`: Sublists with offset `d`.
- `Partition[list, {n1, n2, ...}]`: Multi-level partitioning.
- `Partition[list, spec, dspec]`: Multi-level partitioning with offsets.
- `Partition[m, {n1, n2}]` is an `N1 x N2` grid of `n1 x n2` blocks:
  `Partition[{{1,2,3},{4,5,6}}, {2,2}]` is `{{{{1, 2}, {4, 5}}}}` (dimensions
  `{1, 1, 2, 2}`), and likewise at every depth -- all grid indices first, then
  the block indices. (The row index of a block was left above the grid,
  giving `{{{{1, 2}}, {{4, 5}}}}`.)
- `Partition[list, UpTo[n]]`: Allows shorter final sublist.
- `Partition[list, n, d, {kL, kR}]`: Overhang form: the first element of `list` sits at position `kL` of the first sublist and the last element at or after position `kR` of the last; padding is cyclic from `list` itself. A bare `k` means `{k, k}`; negative `k` counts from the end of a sublist.
- `Partition[list, n, d, {kL, kR}, x]`: Pads with `x`; `{x1, x2, ...}` pads cyclically with the `xi` (aligned on the absolute index, so `Partition[{a, b, c, d, e, f, g}, 3, 3, 1, {x, y, z}]` ends `{g, y, z}`); `{}` means no padding, so the edge sublists are shorter.

A block size or offset that is not a positive machine integer (`0`, `x`,
`10^30`, `UpTo[0]`) is `Partition::ilsmp` and the call stays unevaluated.

**Features**:
- `Protected`.
- Works on any expression with arguments.
- `Partition[list, n, d]` only includes full sublists of length `n` unless `UpTo` is used (equivalent to the alignment `{1, -1}`).
- The overhang forms take integer `n` and `d` (one level); a packed argument is partitioned as the equivalent List and repacked.
- `Partition[list, 2, 1, 1]` is the cyclic edge walk of a closed polygon: `{{p1, p2}, ..., {pn, p1}}`.

```mathematica
In[1]:= Partition[{a, b, c, d, e}, 2]
Out[1]= {{a, b}, {c, d}}

In[2]:= Partition[{a, b, c, d, e}, 2, 1]
Out[2]= {{a, b}, {b, c}, {c, d}, {d, e}}

In[3]:= Partition[{a, b, c, d, e}, UpTo[2]]
Out[3]= {{a, b}, {c, d}, {e}}

In[4]:= Partition[{{1, 2, 3}, {4, 5, 6}}, {2, 2}]
Out[4]= {{{{1, 2}, {4, 5}}}}

In[5]:= Partition[{a, b, c, d, e}, 2, 1, 1]
Out[5]= {{a, b}, {b, c}, {c, d}, {d, e}, {e, a}}

In[6]:= Partition[{a, b, c, d, e}, 3, 1, {-1, 1}, {x, y}]
Out[6]= {{x, y, a}, {y, a, b}, {a, b, c}, {b, c, d}, {c, d, e}, {d, e, y}, {e, y, x}}

In[7]:= Partition[{a, b, c, d, e}, 3, 3, 1, {}]
Out[7]= {{a, b, c}, {d, e}}
```

## Split
Splits a list into sublists of identical adjacent elements.
- `Split[list]`
- `Split[list, test]`

A `Throw` from the test ends `Split` at once; the test is not called again
(this holds for every builtin that calls a user function per element: the first
parked unwind stops all further callbacks in that call).

**Features**:
- `Protected`.
- Uses `SameQ` as the default test.
- Result has the same head as the input.
- Only *adjacent* elements are grouped. To collect equal elements from anywhere
  in the list, use [`Gather`](data-structures.md#gather):
  `Split[{a, b, a}]` gives `{{a}, {b}, {a}}` where `Gather` gives `{{a, a}, {b}}`.

```mathematica
In[1]:= Split[{a, a, a, b, b, a, a, c}]
Out[1]= {{a, a, a}, {b, b}, {a, a}, {c}}

In[2]:= Split[{1, 2, 3, 4, 3, 2, 1}, Less]
Out[2]= {{1, 2, 3, 4}, {3}, {2}, {1}}
```

## Order
- `Order[e1, e2]`: Gives `1` if `e1` is before `e2` in canonical order, `-1` if `e1` is after `e2`, and `0` if `e1` is identical to `e2`.

**Features**:
- `Protected`.
- Uses the same internal canonical comparison (`expr_compare`) as `Sort` and `OrderedQ` — see the canonical-order rules under `Sort` below.
- Compares **structurally**, not by numerical value: `Order[6, Pi]` is `1` (the Integer `6` sorts before the symbol `Pi`), whereas `Order[6, N[Pi]]` is `-1` (two numeric atoms, compared by value).
- Compilable inside `Compile[]` and auto-compiled by `Plot`/`Table`/`NIntegrate`: over machine numbers it lowers to `Sign[e2 - e1]`, returning the Integer `{1, 0, -1}` (matching the interpreter's head). Complex/array arguments fall back to the interpreter.
- Requires exactly two arguments; otherwise it stays unevaluated.

```mathematica
In[1]:= {Order[a, a], Order[a, b], Order[b, a]}
Out[1]= {0, 1, -1}

In[2]:= {Order[6, Pi], Order[6, N[Pi]]}
Out[2]= {1, -1}

In[3]:= Order @@@ Tuples[{0, 1, 2}, 2]
Out[3]= {0, 1, 1, -1, 0, 1, -1, -1, 0}
```

## OrderedQ
- `OrderedQ[expr]`: Gives `True` if the elements of `expr` are in canonical order, and `False` otherwise.
- `OrderedQ[expr, p]`: Uses the ordering function `p` to determine whether each pair of elements is in order.

**Features**:
- `Protected`.
- Uses the same internal canonical comparison logic as `Sort` by default.
- Custom ordering function `p` may return `1`, `0`, `-1`, `True`, or `False`.
- `OrderedQ` works with any expression head, not just `List`.
- Automatically handles 0- and 1-element lists.

```mathematica
In[1]:= OrderedQ[{1, 4, 2}]
Out[1]= False

In[2]:= OrderedQ[{"cat", "catfish", "fish"}]
Out[2]= True

In[3]:= OrderedQ[{1, Sqrt[2], 2, E, 3, Pi}, Less]
Out[3]= True

In[4]:= OrderedQ[{{a, 2}, {c, 1}, {d, 3}}, #1[[2]] < #2[[2]] &]
Out[4]= False

In[5]:= OrderedQ[f[b, a, c]]
Out[5]= False
```

## Sort
Sorts elements of an expression into canonical order.
- `Sort[list]`
- `Sort[list, p]`

**Features**:
- `Protected`.
- Uses an efficient quicksort algorithm.
- Canonical order (v0.597; each rule measured against the reference):
    - **Numbers first, by value.** A complex number orders by its real part,
      then by the size of its imaginary part, negative first:
      `-1 < -1 - I < 0 < -I < I < 1 < 1 - I < 1 + I < 1 - 2 I`. Equal values
      put Integer before Real before Rational (`1 < 1.`, `0.5 < 1/2`).
      Values of different kinds compare **exactly** (v0.6594): a double, an
      MPFR number and an exact number are all compared as the rationals they
      are, so `2.^53` sorts between `2^53` and `2^53 + 1`, and MPFR values past
      the double range order by value (`N[10^400] < N[10^500]`; they tied at
      `inf` and kept their input order).
    - **Products** compare their non-numeric factors from the *last* one
      backwards (any other expression counts as one factor), the shorter list
      winning a tie, and then their numeric coefficients:
      `-2 x < -x < x < 2 x < x^2`, `b < a x`, `y < x y < y^2 < x z`.
    - **Powers** compare bases, then exponents, and any other expression
      counts as `base^1`: `x^-1 < Sqrt[x] < x < x^2 < x^n < y`, and
      `E^x < x` since `E < x`.
    - **Sums** compare their terms the same way as products, with the
      numeric term compared last: `a < 2 + a < a + b < 1 + a + b < a + c`.
      A power is compared before a sum (`x^2 < a + x`, against `(a + x)^1`),
      and a product before both (`a b < a + b`).
    - **Atoms come before compound expressions**, and strings before
      symbols. Symbols use the string collation of their names below, so
      `a < A < b < B` and `x < x1 < xa < x$`.
    - **Other expressions** compare their heads, then their lengths, then
      their arguments from left to right: `f[b] < f[a, b] < g[a] < f[x][a]`,
      and `{b} < {a, b}`.
    - `Infinity` and `ComplexInfinity` order as the `DirectedInfinity[1]` and
      `DirectedInfinity[]` they stand for.
- The same comparison orders the arguments of `Orderless` heads, so
  `Plus` and `Times` print in the reference's order: `a b C d`, `x^-2 + x^-1 + Sqrt[x]`.
- Custom ordering function `p` can return `1`, `0`, `-1`, `True`, or `False`.

**String order.** This is the same collation as WL's, checked against its sort
of 5,233 random printable-ASCII strings and of 1,040 random strings mixing
ASCII, accented Latin, Greek, CJK, the named symbol characters and random BMP
code points (issue #160). The weight of every BMP character is a measured
table, `src/sort_collation_table.h`, read off the reference's sort of all
63,487 one-character strings. The three levels:

1. **Primary characters only.** Digits come before letters; Latin letters
   are compared with case and accents folded (`a`, `A`, `ä`, `Å` are one
   letter; `ß` is an `s`); then the script, Gothic and double-struck letters,
   Greek (`ϵ`, `ε`, `Ε` together), the Hebrew-letter symbols `ℵ`..`ℸ`, then
   `$`, then the named symbol characters ordered by their long name
   (`\[ClubSuit]` < `\[DiamondSuit]` < `\[HeartSuit]` < `\[SpadeSuit]`,
   `\[Cent]` < `\[Copyright]` < ...). About 930 BMP characters have such a
   weight; every other character -- ASCII punctuation, space, controls, CJK,
   Hebrew, most of Unicode, and anything above the BMP -- is ignored at this
   level.
2. **Where the ignored characters fall.** A string with more leading
   punctuation sorts first (`"!-0" < "!0" < "0"`). Among punctuation-only
   strings, the shorter comes first.
3. **Position by position.** An ignored character is compared by its rank:
   ``! @ # % ^ & * ( ) _ - + = ~ ` { [ } ] | \ < > . , ; " ? ' / :``, then the
   control characters, then space, then the rest of Unicode (mostly by code
   point). A letter is compared by its place in its group: lowercase before
   uppercase, the plain letter before its accented forms
   (`e < é < è < ê < ë < E < É`).

The result: `"a" < "A" < "a!" < "a1"`,
`"a_b" < "a-b" < "a.b" < "ab" < "aB" < "Ab" < "ab."`, and `".hid"` sorts
beside `"hid"`, after `"a.m"`. Only identical strings tie. Symbols use the
same collation on their names, without the context (v0.597).

```mathematica
In[1]:= Sort[{d, b, c, a}]
Out[1]= {a, b, c, d}

In[2]:= Sort[{Pi, E, 2, 3, 1, Sqrt[2]}, Less]
Out[2]= {1, Sqrt[2], 2, E, 3, Pi}
```

## Ordering
Gives the permutation of positions that sorts an expression.
- `Ordering[list]`: The positions in `list` at which each successive element of `Sort[list]` appears, so that `list[[Ordering[list]]]` is `Sort[list]`.
- `Ordering[list, n]`: The positions of the `n` smallest elements; `Ordering[list, -n]` gives the positions of the `n` largest.
- `Ordering[list, seq]`: Equivalent to `Take[Ordering[list], seq]`; `seq` may be an integer `n` or `-n`, a `{m, n}` or `{m, n, s}` span, `UpTo[k]`, or `All`.
- `Ordering[list, seq, p]` / `Ordering[list, All, p]`: Orders using the ordering function `p`, as in `Sort[list, p]`.

**Features**:
- `Protected`.
- Uses the same internal canonical comparison (`expr_compare`) as `Sort`, and the same custom-ordering-function convention (`p` may return `1`, `0`, `-1`, `True`, or `False`).
- **Stable**: ties are broken by original position, so `Ordering[list, 1]` gives the position of the *first* minimum and `Ordering[{2, 2, 1}]` is `{3, 1, 2}`.
- The result is always a `List` of integer positions, regardless of `list`'s head — `Ordering[f[3, 1, 2]]` is `{2, 3, 1}`.
- Over an `Association`, orders by the **values** and returns their positions.
- Packed-array fast path: on a machine-number vector it argsorts the buffer directly (int64 argsort past `2^53` is exact), returning a packed int64 permutation.
- Compilable inside `Compile[]` and auto-compiled: `Ordering[vector]` lowers to a delegated buffer argsort whose result element type is always integer. A complex dtype, rank ≥ 2, or a custom comparator fall back to the interpreter.

```mathematica
In[1]:= Ordering[{c, a, b}]
Out[1]= {2, 3, 1}

In[2]:= Ordering[{2, 6, 1, 9, 1, 2, 3}, 4]
Out[2]= {3, 5, 1, 6}

In[3]:= Ordering[{2, 6, 1, 9, 1, 2, 3}, -1]
Out[3]= {4}

In[4]:= Ordering[{2, 6, 1, 9, 1, 2, 3}, All, Greater]
Out[4]= {4, 2, 7, 6, 1, 5, 3}

In[5]:= Ordering[<|1 -> c, 2 -> a, 3 -> b|>]
Out[5]= {2, 3, 1}
```

## Union
Gives a sorted list of all distinct elements from one or more expressions.
- `Union[list]`
- `Union[list1, list2, ...]`
- `Union[..., SameTest -> test]` (or `SameTest :> test`)
- Operands of different heads are `Union::heads` (likewise `Intersection::heads`,
  `Complement::heads`); an atom operand is `::normal`.

With `SameTest -> f`, each element is compared with every element already
kept, not only the last one: `Union[Range[6], SameTest -> (Mod[#1 - #2, 3] == 0 &)]`
is `{1, 2, 3}`.

**Features**:
- `Flat`, `OneIdentity`, `Protected`.
- Without `SameTest`, duplicates are removed by hashing first and only the
  distinct elements are sorted (v0.6052). This is O(total + unique log unique)
  rather than a sort of every element.
- All expressions must have the same head.
- Result has the same head as the inputs.

```mathematica
In[1]:= Union[{1, 2, 1, 3, 6, 2, 2}]
Out[1]= {1, 2, 3, 6}

In[2]:= Union[{a, b, a, c}, {d, a, e, b}, {c, a}]
Out[2]= {a, b, c, d, e}
```

`Union`, `Intersection`, `Complement` and `DeleteDuplicates` have a machine
fast path over a rank-1 buffer of exact integers — the domain where a set
operation is most often a graph traversal or a k-mer count. It is reached from
**either** array representation, the invisible packed `List` and an explicit
`NDArray[...]`, and the result keeps whichever it was given. Until 2026-08-01
only the packed form reached it, so the same call on the same values ran 145×
slower when the argument was written as an `NDArray`.

Reals are deliberately excluded: `0.` and `-0.` compare equal and print
differently, so which of two equal elements survived would depend on the
representation. A custom `SameTest`, a non-`List` head, or any other element
type takes the general path and gives the same answer.

## Intersection
Gives a sorted list of the elements common to all of the inputs.
- `Intersection[list]`
- `Intersection[list1, list2, ...]`
- `Intersection[..., SameTest -> test]`

`SameTest -> Automatic` is the default comparison, for `Intersection`,
`Union` and `Complement` alike.

**Features**:
- `Flat`, `OneIdentity`, `Protected`.
- All expressions must have the same head, which need not be `List`.
- Result has the same head as the inputs; the empty intersection is `{}`.
- With `SameTest -> f`, elements `a`, `b` are treated as equal when `f[a, b]`
  is `True`; the canonically-greatest member of each class is kept.

```mathematica
In[1]:= Intersection[{1, 1, 2, 3}, {3, 1, 4}, {4, 1, 3, 3}]
Out[1]= {1, 3}

In[2]:= Intersection[f[a, b], f[c, a], f[b, b, a]]
Out[2]= f[a]

In[3]:= Intersection[Divisors[45], Divisors[78]]
Out[3]= {1, 3}

In[4]:= Intersection[{1.1, 3.4, .5, 7.6, 7.1, 1.9}, {1.2, 3.3, 7.7, 1.3},
          SameTest -> (Floor[#1] == Floor[#2] &)]
Out[4]= {1.9, 3.4, 7.6}
```

## Complement
Gives the sorted list of the distinct elements of the first argument that are
not in any of the others (set difference).
- `Complement[eall, e1, e2, ...]`
- `Complement[eall, ..., SameTest -> test]`

**Features**:
- `Protected`. Unlike `Union`/`Intersection`, `Complement` is order-sensitive in
  its first argument, so it is *not* `Flat`/`OneIdentity`.
- All expressions must have the same head, which need not be `List`.
- Result has the same head as the inputs; deduplicated and sorted into standard
  order. If nothing survives the removals the result is `{}`.
- Default option `SameTest -> Automatic` (`Options[Complement]`). With
  `SameTest -> f`, elements `a`, `b` are treated as equal when `f[a, b]` is
  `True`; the canonically-smallest member of each class is kept.

```mathematica
In[1]:= Complement[{a, b, c, d, e}, {a, c}, {d}]
Out[1]= {b, e}

In[2]:= Complement[f[a, b, c, d], f[c, a], f[b, b, a]]
Out[2]= f[d]

In[3]:= Complement[{b, e, d, a, b, c, d}, {b, c}]
Out[3]= {a, d, e}

In[4]:= Complement[{1.1, 3.4, .5, 7.6, 7.1, 1.9}, {1.2, 3.3, 1.3},
          SameTest -> (Floor[#1] == Floor[#2] &)]
Out[4]= {0.5, 7.1}
```

## DeleteDuplicates
Removes duplicate elements while preserving order.
- `DeleteDuplicates[list]`
- `DeleteDuplicates[list, test]`

`DeleteDuplicates[assoc, test]` keeps the first entry of each class of
values under `test` (`DeleteDuplicates[<|a -> 1, b -> 1, c -> 2|>, Equal]` is
`<|a -> 1, c -> 2|>`). `DeleteDuplicatesBy` hashes the computed keys, so it is
linear in the number of distinct keys.

**Features**:
- `Protected`.
- Preserves the order of first occurrences.

```mathematica
In[1]:= DeleteDuplicates[{a, a, b, a, c, b, a}]
Out[1]= {a, b, c}
```

## IntersectingQ
`IntersectingQ[a, b]` gives `True` if `a` and `b` have at least one element in
common, and `False` otherwise.
- Elements are compared with `SameQ`, so `1` and `1.` differ.
- `SameTest -> f` counts `x` and `y` as common when `f[x, y] === True`.
- `a` and `b` may have any head, but it must be the same head for both. A
  mismatch emits `IntersectingQ::heads`; an atom emits `IntersectingQ::lsa`.
- `Protected`. Options: `SameTest -> Automatic`.
- Performance: the default test hashes `b` and probes `a`. Two packed int64
  lists intersect on their machine words, and any other packed or `NDArray`
  shape is delisted. `SameTest` is O(|a| |b|).
- `Compile`: `IntersectingQ[v, w]` over two `_Integer` or `_Real` vectors
  lowers to a Boolean, delegated to this builtin.

## DuplicateFreeQ
`DuplicateFreeQ[list]` gives `True` if no two elements of `list` are the same
(`SameQ`), and `False` otherwise.
- `DuplicateFreeQ[list, test]` counts `x` and `y` as the same when
  `test[x, y]` gives `True`.
- Any head is accepted. An atom emits `DuplicateFreeQ::normal`.
- `Protected`.
- Performance: one hash pass that stops at the first repeat. A packed int64
  list is checked on its machine words.
- `Compile`: `DuplicateFreeQ[v]` over an `_Integer` or `_Real` vector lowers to
  a Boolean.

## Tally

**Audit wave 6.** Elements are compared with `SameQ`, which ignores the last `Internal`$SameQTolerance` bits of a machine real, so `Tally[{0.1 + 0.2, 0.3}]` is one class `{{0.30000000000000004, 2}}` (the first value met is shown). Packed and unpacked lists agree; `DeleteDuplicates` and `Commonest` share the classes.

Counts occurrences of elements.
- `Tally[list]`
- `Tally[list, test]`

`Tally` of an atom is `Tally::list`, unevaluated.

**Features**:
- `Protected`.
- Returns a list of `{element, count}` pairs.
- Elements appear in the order of their first occurrence.

```mathematica
In[1]:= Tally[{a, a, b, a, c, b, a}]
Out[1]= {{a, 4}, {b, 2}, {c, 1}}
```

## Commonest
Gives a list of the elements that are the most common in an expression.
- `Commonest[list]`
- `Commonest[list, n]`
- `Commonest[list, UpTo[n]]`

**Features**:
- `Protected`.
- When several elements occur with equal frequency, `Commonest` picks first the ones that occur first in `list`.
- `Commonest[list, n]` returns the `n` commonest elements in the order they appear in `list`.
- `Commonest[list, UpTo[n]]` returns the `n` commonest elements, or as many as are available.
- A message `Commonest::dstlms` is generated if there are fewer distinct elements than requested by an integer `n`.
- `n` zero or negative selects nothing.
- **Packed / NDArray fast path.** A rank-1 `int64` or `float64` buffer is
  counted on the machine words, sharing `Tally`'s counting routine so the two
  agree on how a count tie breaks. The selected elements come out of the buffer,
  so the result keeps the input's dtype and stays packed. Everything else (rank
  ≥ 2, a complex dtype, a count that is neither an `Integer` nor
  `UpTo[Integer]`) is answered by the ordinary list code.

```mathematica
In[1]:= Commonest[{b, a, c, 2, a, b, 1, 2}]
Out[1]= {b, a, 2}

In[2]:= Commonest[{b, a, c, 2, a, b, 1, 2}, 4]
Out[2]= {b, a, c, 2}

In[3]:= Commonest[{b, a, c, 2, a, b, 1, 2}, UpTo[6]]
Out[3]= {b, a, c, 2, 1}

In[4]:= Commonest[{1, 2, 2, 3, 3, 3, 4}]
Out[4]= {3}

In[5]:= Commonest[{a, E, Sin[y], E, a, 7}]
Out[5]= {a, E}
```

## Min, Max
Returns the numerically smallest or largest elements.
- `Min[x1, x2, ...]`
- `Max[x1, x2, ...]`
- `Min[{x1, x2, ...}, {y1, ...}, ...]`
- An explicit complex number has no order: `Max[1, 2 I]` is `Max::nord` ("Invalid
  comparison with 2 I attempted.") and stays unevaluated.

**Features**:
- `Flat`, `NumericFunction`, `OneIdentity`, `Orderless`, `Protected`.
- Flattens `List` arguments.
- `Min[]` returns `Infinity`.
- `Max[]` returns `-Infinity`.
- Handles `Infinity` and `-Infinity`.
- Simplifies numeric arguments to a single value; a single element reduces to
  itself (`Min[5]` is `5`, `Max[x]` is `x`).
- Over an association, uses the values (`Min[<|"a" -> 3, "b" -> 1|>]` is `1`).
- Real numeric quantities order with the numbers and keep their exact form
  (v0.477): `Max[1, Pi] = Pi`, `Max[1., Pi] = Pi`, `Min[1/2, Sqrt[2]] = 1/2`,
  `Max[1., Pi, x] = Max[Pi, x]`. A complex quantity has no order and stays.
- Packed arrays and `NDArray`s flatten like Lists, also among other
  arguments: `Max[NDArray[{1., 5.}], 2]` is `5.`, `Max[Range[10], {20}]` is
  `20`. Each array is reduced over its buffer first, so `Max[v, 2]` over 10^6
  elements costs one buffer scan (~0.4 ms), not one Expr per element. An empty
  array contributes nothing: `Max[NDArray[{}]]` is `-Infinity`, as `Max[{}]`
  is.

```mathematica
In[1]:= Min[9, 2]
Out[1]= 2

In[2]:= Min[{4, 1, 7, 2}]
Out[2]= 1

In[3]:= Max[Infinity, 5]
Out[3]= Infinity
```

## RankedMin, RankedMax
Selects the *n*-th smallest or largest element of a list — the order statistics
between `Min`/`Max`.
- `RankedMin[list, n]` — the *n*-th **smallest** element; `RankedMin[list, -n]`
  the *n*-th **largest**.
- `RankedMax[list, n]` — the *n*-th **largest** element; `RankedMax[list, -n]`
  the *n*-th **smallest**.

**Features**:
- `Protected`.
- `RankedMax[list, k]` is `RankedMin[list, -k]`.
- `RankedMin[list, 1]` is `Min[list]`; `RankedMin[list, -1]` is `Max[list]`.
- Yields a definite result whenever every element is a real number, including
  symbolic real constants (`Pi`, `E`, `Sqrt[2]`, `Pi + E`), which order by value;
  `Infinity`/`-Infinity` rank as `±∞`. Returns the element in its exact form.
  Close values are ordered by a certified comparison, not their doubles
  (`RankedMax[{Pi, 314159265358979/10^14}, 1]` is `Pi`).
- Exact for arbitrary-precision integers and rationals; a symbolic non-real
  element (a free symbol or a non-real complex), an empty list, or `|n|` out of
  range leaves the call unevaluated.
- Packed-array fast path (int64 exact, real via O(*n*) quickselect) and a
  `Compile[]` lowering, so `RankedMin[v, k]`/`RankedMax[v, k]` compile and
  auto-compile.

```mathematica
In[1]:= RankedMin[{12, 13, 11}, 2]
Out[1]= 12

In[2]:= RankedMin[{Pi, Sqrt[2], E, 3}, 3]
Out[2]= 3

In[3]:= RankedMax[{2.5, E, 12, 15, 485}, -2]
Out[3]= E

In[4]:= RankedMax[{Infinity, 5, Infinity, -Infinity}, 2]
Out[4]= Infinity
```

## MinMax
`MinMax[list]` gives `{Min[list], Max[list]}` in one shot — the range of the
data, handy for plot bounds. Over an association it uses the values. Delegates
to `Min` / `Max`, so it inherits their numeric handling.

`MinMax[list, d]` pads the range: `d` on both sides, `{dmin, dmax}`, or
`Scaled[s]` (`s` times the range on each side). `Min` and `Max` read an
`Interval` argument's extreme endpoint among other arguments
(`Max[Interval[{1, 3}], 5]` is `5`).

Packed-array aware, and `int64`-exact, since 2026-07-31: it accepts a buffer and
passes it to `Min` and `Max` intact, each of which takes its own buffer path
(`ndred_min` / `ndred_max`). Before that the head was absent from `pack.c`'s
`AWARE` list, so the transparency gate materialised one `Expr` per element and
both delegates ran the generic List code on the boxed copy — 307 ms on a 10⁶
vector against 483 µs now.

```mathematica
In[1]:= MinMax[{3, 1, 4, 1, 5, 9, 2}]
Out[1]= {1, 9}

In[2]:= MinMax[<|"a" -> 3, "b" -> 1, "c" -> 9|>]
Out[2]= {1, 9}
```

## Flatten (levels and heads)

- `Protected`.
- Default head to flatten is `List`.
- An atom (`Flatten[x]`) is `Flatten::normal`, unevaluated.
- $n$ must be a non-negative integer.

```mathematica
In[1]:= Flatten[{{a, b}, {c, {d, e}}}]
Out[1]= {a, b, c, d, e}

In[2]:= Flatten[{{a, b}, {c, {d, e}}}, 1]
Out[2]= {a, b, c, {d, e}}

In[3]:= Flatten[f[f[a], b], -1, f]
Out[3]= f[a, b]
```

## Take, Drop (sequence specifications)

- `n`: first `n` elements.
- `-n`: last `n` elements.
- `{m, n}`: elements from `m` to `n`.
- `{m, n, s}`: elements from `m` to `n` with step `s`.
- `UpTo[n]`: up to `n` elements as available.

```mathematica
In[1]:= Take[{a, b, c, d}, 2]
Out[1]= {a, b}

In[2]:= Drop[{a, b, c, d}, -1]
Out[2]= {a, b, c}
```

## Append, Prepend
Adds an element to the end or beginning of an expression.
- `Append[expr, elem]`
- `Prepend[expr, elem]`

```mathematica
In[1]:= Append[{a, b}, c]
Out[1]= {a, b, c}
```

- A List result that a buffer can hold is offered to the packer, so an
  accumulator `l = Append[l, i]` over machine numbers packs once it is long and
  each later step is two `memcpy`s (2*10^4 steps: 34 s before, 0.13 s now).
- On an association a single new rule is one pass over the entries (an equal
  key is dropped from its old place); the result keeps its entries' evaluation
  stamps, so the evaluator does not re-walk them.

## AppendTo, PrependTo
Updates a variable by appending or prepending an element.
- `AppendTo[symbol, elem]`
- `PrependTo[symbol, elem]`

An indexed target with no value (`PrependTo[h[1], z]`) is `::rvalue`, as an
unset symbol is; no definition is created.

**Features**:
- `HoldFirst`. The target may be a symbol or any assignable form with a value,
  such as `m[[1]]`, `f[1]`, `Options[f]`, or a `Module` local.
- The new value is `Append[x, elem]` / `Prepend[x, elem]`, so these accept every
  representation `Append` does. A packed array keeps its buffer
  (`a = Range[5]; AppendTo[a, 6]` leaves `a` packed), and an element whose
  type does not fit the buffer gives an ordinary List (`AppendTo[a, x]`).
  Before v0.522 any packed variable was silently left unchanged.
- An association appends by key; a non-rule element assigns the unevaluated
  `Append[assoc, elem]`, as in the reference.
- `X::rvalue` when the symbol has no value; `X::normal` when the value is an
  atom (`b = 5; AppendTo[b, 1]`). Both leave the call unevaluated.

```mathematica
In[1]:= m = Table[i + j, {i, 2}, {j, 2}]; AppendTo[m[[1]], 9]; m
Out[1]= {{2, 3, 9}, {3, 4}}
```

## Insert, Delete
Inserts or removes elements at specified positions.
- `Insert[expr, elem, pos]`
- `Delete[expr, pos]`

A position that is no index (`Insert[{a, b}, x, y]`, `1.5`, `10^30`, a mixed
`{{1}, 2}`) is `Insert::psl` and the call stays unevaluated.
`Delete[assoc, Key[k]]` and `Delete[assoc, "k"]` delete the entry with that
key, as `Delete[assoc, {Key[k]}]` does.

**Features**:
- `pos` can be a single index, a list (path), or a list of paths.
- `Delete[expr, 0]` replaces the head with `Sequence`.
- **A position that is not in `expr` is an error.** The call stays unevaluated
  with `Insert::ins` ("Cannot insert at position {10} in {1, 2}") or
  `Delete::partw` ("Part {5} of {1, 2} does not exist.").
  - Insert's slots run from 1 to `Length + 1`, or -1 to `-(Length + 1)` from the
    end; 0 is not a slot.
  - A deeper path must reach every level; a path that runs into an atom is
    reported as `Delete::partw` "Part 1 of 1 does not exist.".
  - In a list of positions, Insert names the first bad one and Delete the last,
    since it processes the list from the end, as the reference does.
  - Before v0.6637, `Insert[{1, 2}, x, 10]` clamped to `{1, 2, x}` and
    `Delete[{1, 2}, 5]` returned `{1, 2}`, so `Check` took the wrong branch.
  - A position through an association, or with a `Key[k]` step, keeps its own
    rules (an absent key deletes nothing).
- **Every position in a list of positions names a part of the original
  expression.** Negative indices are resolved against `expr` before anything is
  changed, so `Delete[{a, b, c}, {{-3}, {2}}]` is `{c}` and
  `Insert[{a, b, c}, x, {{-1}, {-2}}]` is `{a, b, x, c, x}`. A position named
  twice (`{{2}, {2}}`, or the aliases `{-1}` and `{3}` of a length-3 list) is
  deleted once; Insert inserts once per listing.

```mathematica
In[1]:= Insert[{a, b, c}, x, 2]
Out[1]= {a, x, b, c}

In[2]:= Delete[{a, b, c}, 2]
Out[1]= {a, c}
```

## Depth
Gives the maximum number of indices needed to specify any part of expr, plus 1.
- `Depth[expr]`

**Features**:
- `Protected`.
- Default option: `Heads -> False`.
- Raw objects (atoms) have depth 1.
- Numbers, `Rational`, and `Complex` have depth 1.
- Symbolic constants like `Pi`, `E`, `I` have depth 1.
- Compound expressions have depth `1 + Max(depths of arguments)`; an empty one
  has depth 2 (`Depth[{}]` is 2, as in the reference).
- An association counts only its values: `Depth[<|a -> 1|>]` is 2 (see
  [Association atomicity](data-structures.md#association-atomicity-structural-functions)).
- With `Heads -> True`, it includes heads of expressions and their parts.
- An argument after the first that is not an option rule (`Depth[x, y]`, `Depth[x, Rule[]]`) emits `Depth::nonopt` and leaves the call unevaluated (audit Depth#1).
- The walk is iterative, so any nesting depth is measured (`Depth[Nest[List, 1, 200000]]` is 200001; audit Depth#2). `LeafCount` and `ByteCount` likewise.

```mathematica
In[1]:= Depth[f[g[h[x]]]]
Out[1]= 4

In[2]:= Depth[1/2]
Out[2]= 1

In[3]:= Depth[h[{{{a}}}][x, y]]
Out[3]= 2

In[4]:= Depth[h[{{{a}}}][x, y], Heads -> True]
Out[4]= 6
```

## Level
Gives a list of all subexpressions of expr on levels specified by levelspec.
- `Level[expr, levelspec]`
- `Level[expr, levelspec, f]`

**Features**:
- `Protected`.
- Default option: `Heads -> False`.
- `Level[expr, levelspec, f]` applies `f` to the sequence of parts:
  `Level[a + b, {1}, g]` is `g[a, b]` (the third argument was ignored).
- Standard level specifications:
  - `n`: levels 1 through `n`.
  - `Infinity`: levels 1 through `Infinity`.
  - `{n}`: level `n` only.
  - `{n1, n2}`: levels `n1` through `n2`.
- Positive level `n` refers to distance from the top (level 0 is the whole expression).
- Negative level `-n` refers to distance from the bottom (depth `n`).
- Level `-1` corresponds to atomic objects.
- An association's parts are its values: `Level[<|a -> 1, b -> 2|>, {1}]` is
  `{1, 2}` (see [Association atomicity](data-structures.md#association-atomicity-structural-functions)).
- Lists subexpressions in post-order (depth-first), resulting in lexicographic ordering of indices.
- A visible `NDArray` answers as its List does:
  `Level[NDArray[{{1, 2, 3}, {5, 6, 7}}], {2}]` is `NDArray[{1, 2, 3, 5, 6, 7}]`.

```mathematica
In[1]:= Level[a + f[x, y^n], {-1}]
Out[1]= {a, x, y, n}

In[2]:= Level[a + f[x, y^n], 2]
Out[2]= {a, x, y^n, f[x, y^n]}

In[3]:= Level[x^2 + y^3, 3, Heads -> True]
Out[3]= {Plus, Power, x, 2, x^2, Power, y, 3, y^3}
```

## Variables
Gives an ordered list of all independent variables in a polynomial.
- `Variables[poly]`

Symbols with the `Constant` attribute (`EulerGamma`, `Catalan`, `Degree`,
`GoldenRatio`, `Khinchin`, `Glaisher`, as `Pi` and `E`) are numbers, not
variables.

**Features**:
- `Protected`.
- Looks for variables only inside `Plus`, `Times`, and `Power` with rational exponents.
- Returns a sorted `List` of variables.
- Symbolic constants like `Pi`, `E`, and `I` are not treated as variables.
- **A power with a symbolic exponent splits** as the reference reads it:
  `b^(n + k t)` is `b^n (b^t)^k`, so `Variables[x^(1 + e) + x^(2 + e)]` is
  `{x, x^e}`. `x^(2 e)` and `x^(-e)` give `x^e`, while `x^(e/2)` and
  `x^(a e)` are their own variables. A numeric base is a constant:
  `Variables[2^(1 + x)]` is `{}`. The same generators drive `Factor` and
  `FactorList` (`src/poly/expsplit.c`).

```mathematica
In[1]:= Variables[(x + y)^2 + 3 z^2 - y z + 7]
Out[1]= {x, y, z}

In[2]:= Variables[Sin[x] + Cos[x]]
Out[2]= {Cos[x], Sin[x]}

In[3]:= Variables[E^x]
Out[3]= {}
```

## Expand
`Options[Expand]` is `{Modulus -> 0, Trig -> False}`; `Expand[]` is `Expand::argt`.

Expands out products and positive integer powers in an expression.
- `Expand[expr]`
- `Expand[expr, patt]`

Options: `Trig -> True` expands trigonometric functions of sums and multiples
first (`Expand[Cos[x + y], Trig -> True]` is `Cos[x] Cos[y] - Sin[x] Sin[y]`);
`Modulus -> m` reduces the expanded coefficients modulo `m`
(`Expand[(1 + x)^3, Modulus -> 2]` is `1 + x + x^2 + x^3`).

**Features**:
- `Protected`.
- Options `Trig -> False` and `Modulus -> 0` (the defaults) are read as
  options, never as `patt`: `Expand[(a+b)^2, Trig -> False]` is
  `a^2 + 2 a b + b^2`. Other settings (`Trig -> True`, a nonzero `Modulus`)
  are not implemented and leave the call unevaluated.
- Works only on positive integer powers and distributes products over sums.
- A sum created while multiplying out, when a radical meets itself
  (`Sqrt[1 - 4 a]^2` is `1 - 4 a`), is distributed in turn:
  `Expand[(1 + Sqrt[1 - 4 a])^4]` is
  `8 + 8 Sqrt[1 - 4 a] - 32 a - 16 Sqrt[1 - 4 a] a + 16 a^2`, with no
  `4 (1 - 4 a)` left over.
- Threads over equations, inequalities, and lists.
- **Polynomials over the rationals are expanded through FLINT** (packed
  `fmpq_mpoly` arithmetic), which distributes and collects like terms orders of
  magnitude faster than the generic tree multiplier on dense, high-degree
  inputs — e.g. `(1 + x + 5 x^3 + 8 x^17)^341` (degree 5797, 5758 terms) expands
  in a few hundredths of a second. Non-polynomial parts (transcendental heads,
  symbolic/fractional exponents, inexact coefficients) fall back to the generic
  binary-splitting distributor and repeated-squaring power expander.
- **Opaque kernels are FLINT generators too** (v0.6054). A polynomial in
  kernels such as `f[1]`, `g[x[i], x[j]]`, `Sin[x]` or `Log[y]` is expanded in
  packed arithmetic, each distinct kernel one variable (found through a hash
  table), and the result is evaluated, so products that `Times` rewrites
  (`Sin[x] Csc[x]` is `1`) come out exactly as term-by-term distribution gives
  them. Speed-ups: `(f[1] + ... + f[6])^8` takes 4.9 ms (was 78 ms), and
  `(x + Sin[x] + g[y] + 1)^12` takes 1.4 ms (was 26 ms).
  - **When it is used.** Only when sums are actually multiplied together (a
    power of a sum, or two or more sum factors). Distributing one monomial over
    an expanded sum stays on the classical path, which keeps canonical order.
  - **What stays classical.** Heads with their own multiplication semantics:
    System heads without `NumericFunction` (`List`, `Interval`, `SeriesData`,
    `ConditionalExpression`, ...), a head with UpValues, user rules for
    `Plus`/`Times`/`Power`, and inputs needing more than 128 generators.
- In a **mixed product** — one where a non-polynomial factor (e.g. `Log[x]`)
  would otherwise force the whole product onto the generic path — the
  polynomial-over-`Q` factors are still multiplied together through FLINT, and
  only the non-polynomial factors are distributed generically. So
  `Expand[Log[x] (1+y)^300 (1-y)^300]` collapses the two degree-300 factors in
  packed arithmetic rather than distributing 90 601 terms by hand.
- `ExpandNumerator` and `ExpandDenominator` inherit the same acceleration (they
  expand their numerator/denominator polynomial through the same path).
- **Never silently declines.** `Expand` expands anything that fits in memory; an
  expansion whose (estimated) size exceeds the memory ceiling returns
  `Overflow[]` rather than leaving the expression unevaluated. The size estimate
  is a Newton-box upper bound — the tighter of the multinomial term count and
  the per-variable degree box — so univariate and low-dimensional expansions of
  *any* degree are recognised as cheap and always run; only a genuinely
  high-dimensional combinatorial blow-up (e.g. `(a+b+c+d+e+f+g)^60`) overflows.
- **`Overflow[]` is a user-level answer only.** A call made from inside another
  builtin (`eval_builtin_depth() > 1`: Simplify's passes, the helpers of
  Together, Cancel and the integrators, which reach `Expand` through the
  evaluator) gets its subject back unexpanded instead, which has the same
  value. `Overflow[]` was not a value for those callers: it entered their
  arithmetic, and `Overflow[]/Overflow[]` is `Indeterminate`. That is how
  Simplify returned `Indeterminate` for a 1152-leaf algebraic derivative: its
  trig-rational pass multiplied a 530k-leaf denominator by its conjugate, both
  expansions overflowed, and `Indeterminate` won on leaf count. It now returns a
  75-leaf form equal to the integrand (82 leaves).
- `Expand[expr, patt]` leaves unexpanded any parts of `expr` that are free of the pattern `patt`. Inside a product, pattern-free factors are carried along as an unexpanded coefficient rather than being distributed.

```mathematica
In[1]:= Expand[(x+3)(x+2)]
Out[1]= 6 + 5 x + x^2

In[2]:= Expand[(x+y)^2 (x-y)^2]
Out[2]= x^4 - 2 x^2 y^2 + y^4

In[3]:= Expand[(x+1)^2 + (y+1)^2, x]
Out[3]= 1 + 2x + x^2 + (1+y)^2

In[4]:= Expand[(a+b)(x[1]+x[2])^2, x[_]]
Out[4]= (a+b) x[1]^2 + 2 (a+b) x[1] x[2] + (a+b) x[2]^2

In[5]:= Length[Expand[(1 + x + 5 x^3 + 8 x^17)^341]]
Out[5]= 5758

In[6]:= Expand[(a+b+c+d+e+f+g)^60]
Out[6]= Overflow[]
```

## ExpandNumerator
A negative power of any size is a denominator: `(1 + x)^(-10^20)` stays below the line.

Expands out products and powers that appear in the numerator of an expression.
- `ExpandNumerator[expr]`

**Features**:
- `Protected`.
- Acts only on factors with positive integer exponents (the "numerator part" of `expr`).
- Applies only to the top level in `expr`; it does not descend into function bodies.
- Leaves the denominator factors (those with negative integer exponents) unchanged.
- Does not separate the fraction into a sum of fractions; only `Expand` does that.
- Threads over `List`, `Equal`, `Unequal`, `Less`, `LessEqual`, `Greater`, `GreaterEqual`, `And`, `Or`, `Not`, and `Plus` (so each summand of a sum-of-fractions is processed independently).

```mathematica
In[1]:= ExpandNumerator[(x-1)(x-2)/((x-3)(x-4))]
Out[1]= (2 - 3 x + x^2)/((x-3)(x-4))

In[2]:= ExpandNumerator[(a+b)^2/x + (c+d)(c-d)/y]
Out[2]= (a^2 + 2 a b + b^2)/x + (c^2 - d^2)/y

In[3]:= ExpandNumerator[x == (a+b)^2/c && y >= (a-b)^2/c]
Out[3]= x == (a^2 + 2 a b + b^2)/c && y >= (a^2 - 2 a b + b^2)/c
```

## ExpandDenominator
Expands out products and powers that appear as denominators in an expression.
- `ExpandDenominator[expr]`

**Features**:
- `Protected`.
- Acts only on factors with negative integer exponents (the "denominator part" of `expr`).
- Combines all denominator factors of a top-level `Times` into a single expanded polynomial wrapped in `Power[..., -1]`.
- Applies only to the top level in `expr`; it does not descend into function bodies.
- Leaves the numerator factors unchanged.
- Threads over `List`, `Equal`, `Unequal`, `Less`, `LessEqual`, `Greater`, `GreaterEqual`, `And`, `Or`, `Not`, and `Plus`.

```mathematica
In[1]:= ExpandDenominator[(x-1)(x-2)/((x-3)(x-4))]
Out[1]= ((x-1)(x-2))/(12 - 7 x + x^2)

In[2]:= ExpandDenominator[1/(x+1) + 2/(x+1)^2 + 3/(x+1)^3]
Out[2]= 1/(1 + x) + 2/(1 + 2 x + x^2) + 3/(1 + 3 x + 3 x^2 + x^3)

In[3]:= ExpandDenominator[(a+b)(a-b)/((c+d)(c-d))]
Out[3]= ((a+b)(a-b))/(c^2 - d^2)
```

## ExpandAll
Takes `Modulus` and `Trig` as `Expand` does: `ExpandAll[(a + b)^2, Modulus -> 2]` is `a^2 + b^2`.

Expands out all products and integer powers in *any* part of an expression.
- `ExpandAll[expr]`
- `ExpandAll[expr, patt]`

A product of reciprocals is combined into one expanded denominator
(`ExpandAll[1/((x + 1)(x + 2))]` is `1/(2 + 3 x + x^2)`), and the operands of
`And` / `Or` are expanded too.

**Features**:
- `Protected`.
- A thin recursive driver over the accelerated `Expand`: it descends into every
  part of `expr` — function heads, arguments, exponents, and the bases of
  denominators — and applies `Expand` (and `ExpandDenominator`) at each node,
  where a top-level `Expand` reaches none of them.
- `ExpandAll[expr, patt]` avoids expanding parts of `expr` that do not contain
  terms matching the pattern `patt`.
- Held parts are left alone: an argument that its head holds (`HoldForm[x]`,
  `Hold[...]`, the branches of `If`) is not descended into, so a held
  abbreviation is never evaluated (v0.586).
- Threads over `List`, equations, inequalities, and logic functions.
- Called with a number of arguments other than 1 or 2, emits `ExpandAll::argt`
  and stays unevaluated.

```mathematica
In[1]:= ExpandAll[1/(1+x)^3 + Sin[(1+x)^3]]
Out[1]= 1/(1 + 3 x + 3 x^2 + x^3) + Sin[1 + 3 x + 3 x^2 + x^3]

In[2]:= ExpandAll[(x+z)^2/(x+y)^2]
Out[2]= x^2/(x^2 + 2 x y + y^2) + (2 x z)/(x^2 + 2 x y + y^2) + z^2/(x^2 + 2 x y + y^2)

In[3]:= ExpandAll[E^(I a (t-b))]
Out[3]= E^(-I a b + I a t)

In[4]:= ExpandAll[((1+a) (1+b))[x]]
Out[4]= (1 + a + b + a b)[x]

In[5]:= ExpandAll[(f[(x+y)^2] + g[(y+z)^2])^2, x]
Out[5]= f[x^2 + 2 x y + y^2]^2 + 2 f[x^2 + 2 x y + y^2] g[(y+z)^2] + g[(y+z)^2]^2
```

## PowerExpand

**Audit wave 6.** `PowerExpand[expr, {vars}]` leaves the `Log` of a rational number alone, since it mentions none of the variables: `PowerExpand[Log[12], {x}]` is `Log[12]`; the unrestricted `PowerExpand[Log[12]]` is still `2 Log[2] + Log[3]`.

`PowerExpand[e, {}]` (an empty variable list) expands nothing.

Expands powers of products and nested powers, and logarithms/arguments of
products and powers.
- `PowerExpand[expr]`
- `PowerExpand[expr, {x1, x2, ...}]`
- `PowerExpand[expr, Assumptions -> assum]`

**Features**:
- `Protected`.
- Applies `(a b)^c -> a^c b^c`, `(a^b)^c -> a^(b c)`, `Log[a b] -> Log[a] + Log[b]`,
  `Log[a^b] -> b Log[a]`, and `Arg[a b] -> Arg[a] + Arg[b]`. Because `Sqrt[x]` is
  `Power[x, 1/2]` and `Log[1/z]` is `Log[z^-1]`, these also give
  `Sqrt[x y] -> Sqrt[x] Sqrt[y]`, `Sqrt[z^2] -> z`, and `Log[1/z] -> -Log[z]`.
- **The log of a rational splits into prime logs** (v0.6131), as in the
  reference: `PowerExpand[Log[12]]` is `2 Log[2] + Log[3]`,
  `PowerExpand[Log[3/4]]` is `-2 Log[2] + Log[3]`, `PowerExpand[Log[-8]]` is
  `I Pi + 3 Log[2]`. This is exact on the principal branch, so it needs no
  assumption. `Log[7]` is left alone.
- Rules are applied top-down to a fixed point, so `Log[(a b)^c]` becomes
  `c (Log[a] + Log[b])` rather than expanding the inner power first.
- When a product raised to a non-integer (root) exponent carries a negative
  numeric coefficient together with a `Plus` factor, the sign is folded into
  that factor so the root stays real, e.g.
  `Sqrt[-4 Dt[u]^2 (-1 + u)] -> 2 Dt[u] Sqrt[1 - u]` rather than
  `2 I Dt[u] Sqrt[-1 + u]`. This is value-preserving since `(-1)^c p^c = (-p)^c`.
  The `Plus` may sit under an odd integer power (a reciprocal included), and the
  sign goes to the first such factor in canonical order, so a radicand and its
  reciprocal expand to the same root: `(-((-2 + x) (2 + x)))^(3/2)`,
  `(-1/((-2 + x) (2 + x)))^(3/2)` and `(-4/((-2 + x) (2 + x)))^(3/2)` all take
  `(2 - x)` (the last is `8 (2 - x)^(-3/2) (2 + x)^(-3/2)`; it was
  `-8 I (-2 + x)^(-3/2) (2 + x)^(-3/2)`, beside `(2 - x)^(3/2) (2 + x)^(3/2)` for
  the first). An even power cannot take the sign: `Sqrt[-4/(-1 + v)^2]` is
  `2 I/(-1 + v)`.
- `f^-1[f[x]] -> x` for the inverse-trig / inverse-hyperbolic pairs
  (`ArcTan[Tan[x]] -> x`, `ArcSin[Sin[x]] -> x`, …).
- The default `Assumptions -> Automatic` makes the textbook transforms, which
  are correct when the bases are positive reals or the exponents are integers;
  branch cuts are otherwise ignored.
- `Assumptions -> True` emits the universally-correct result, attaching a
  branch-correction term built from `Floor`, `Arg`, `Im`, `E`, `I`, and `Pi`.
- `Assumptions -> assum` emits the `True`-mode formula and then refines the
  correction terms under `assum` (resolving `Arg`/`Im` of known-sign reals and
  evaluating `Floor` over assumption-bounded intervals). This is faithful on
  the documented examples; for assumptions outside this reasoning it degrades
  to the symbolic `True`-mode form.
- `PowerExpand[expr, {x1, ...}]` expands only subexpressions that mention one
  of the listed variables.
- Threads over `List`, equations, inequalities, and logic functions.

Limitations: in `Assumptions -> True` mode the nested-power correction is left
in `Im[...]` form rather than rewritten to `Arg[...]` (mathematically equal).

```mathematica
In[1]:= PowerExpand[Sqrt[x y]]
Out[1]= Sqrt[x] Sqrt[y]

In[2]:= PowerExpand[Log[(a b)^c]]
Out[2]= c (Log[a] + Log[b])

In[3]:= PowerExpand[Sqrt[a b] + Sqrt[c d], {a, b}]
Out[3]= Sqrt[a] Sqrt[b] + Sqrt[c d]

In[4]:= PowerExpand[Sqrt[z^2], Assumptions -> z < 0]
Out[4]= -z

In[5]:= PowerExpand[Log[x y], Assumptions -> True]
Out[5]= Log[x] + Log[y] + 2 I Pi Floor[1/2 - Arg[x]/(2 Pi) - Arg[y]/(2 Pi)]
```

## Exponent
A numerical coefficient of the form, of any kind (`2`, `1/2`, `I`), is ignored:
`Exponent[x^4, I x^2]` is `2`.

Gives the maximum power with which a form appears in the expanded form of an expression.
- `Exponent[expr, form]`
- `Exponent[expr, form, h]`

**Features**:
- `Listable`, `Protected`.
- The default aggregator is `h = Max`. `Exponent[expr, form, Min]` gives the lowest power; `Exponent[expr, form, List]` gives the sorted, de-duplicated set of exponents.
- `form` may be a symbol, a kernel (e.g. `Sin[x]`), or a product of terms.
- Works whether or not `expr` is explicitly given in expanded form (it expands internally).
- Purely syntactic: it does not attempt to recognise zero coefficients.
- Exponents may be rational numbers or symbolic expressions.
- A monomial given as a non-flat nested `Times` is handled: a term such as
  `Times[-1, Times[a, x^2]]` (which `-a x^2` evaluates to beside a complex
  sibling like `I x`) is recursed into, so `Exponent[-a x^2 + I x, x]` is `2`,
  not `1`.
- `Exponent[0, x]` is `-Infinity` (empty exponent set, `h = Max`).
- The `Listable` attribute makes `Exponent[expr, {form1, form2, ...}]` give the list of exponents for each `formi`.

```mathematica
In[1]:= Exponent[1 + x^2 + a x^3, x]
Out[1]= 3

In[2]:= Exponent[0, x]
Out[2]= -Infinity

In[3]:= Exponent[x^(n+1) + 2 Sqrt[x] + 1, x]
Out[3]= Max[1/2, 1 + n]

In[4]:= Exponent[(x^2+1)^3 - 1, x, Min]
Out[4]= 2

In[5]:= Exponent[1 + x^2 + a x^3, x, List]
Out[5]= {0, 2, 3}
```

## Coefficient
`Coefficient[p, x, n]` takes an exponent `n` of any size (`10^20`).

Gives the coefficient of a specific form in a polynomial.
- `Coefficient[expr, form]`
- `Coefficient[expr, form, n]`

A power series reads as its terms: `Coefficient[Series[E^x, {x, 0, 5}], x, 3]`
is `1/6`.

**Features**:
- `Protected`, `Listable`.
- `Coefficient[expr, form, 0]` picks out terms that do NOT contain `form`.
- `n` may be negative: `Coefficient[a/x + b x, x, -1]` is `a`, and a term in
  `1/x` is not part of the `x^0` coefficient (`Coefficient[x1/e + x2, e, 0]`
  is `x2`).
- A term whose other factors put `form` in a denominator (`x/(1 + x)` for form
  `x`) has no coefficient of any order; factors that merely contain `form`
  elsewhere count (`Coefficient[x Sin[x] + x, x]` is `1 + Sin[x]`).
- `Coefficient[expr, form, n]` stays unevaluated when `n` is not an explicit
  integer (a symbol, `Real`, or `Rational`).
- A number is not a variable. `Coefficient[expr, 1]`, `Coefficient[3 + 2 x, 2]`,
  `Coefficient[e, 1/2]` and `Coefficient[e, I]` are `Coefficient::ivar` and
  stay unevaluated, as in the reference. The constant term is
  `Coefficient[expr, x, 0]`. These had answered `0`, or `x` for
  `Coefficient[3 + 2 x, 2]`, or `1` for `(1 + x)^2`. A symbolic constant is a
  valid form: `Coefficient[a + 3 Pi + Pi x, Pi]` is `3 + x`.
- A number factor of a term is its coefficient and never merges with a radical
  of the same base. `Coefficient[a + 2 Sqrt[2], Sqrt[2]]` is `2`; it was `0`,
  because `2 Sqrt[2]` was read as `2^(3/2)`.
- Expands only in `form`, as the reference does, after taking out the factors
  free of it: `Coefficient[(a l^2 + b l^2 + c)/d, l, 2]` is `(a + b)/d` and
  `Coefficient[(a + b) x/c + d x, x]` is `(a + b)/c + d` (v0.592).
- Treats distinct transcendental powers as algebraically unrelated (e.g., `x^s` is treated as a separate base from `x`).

```mathematica
In[1]:= Coefficient[(x+1)^3, x, 2]
Out[1]= 3

In[2]:= Coefficient[(x+y)^4, x y^3]
Out[2]= 4

In[3]:= Coefficient[x^s x, x^s]
Out[1]= x
```

## CoefficientList
`CoefficientList[p, vars, dims]` pads with zeros or truncates to `dims`.

Gives a list of coefficients of powers of variables in a polynomial.
- `CoefficientList[poly, var]`
- `CoefficientList[poly, {var1, var2, ...}]`

`CoefficientList[{p1, p2, ...}, vars]` gives each coefficient array, padded
with 0 to one common shape (`CoefficientList[{1 + x, 1 + x^2}, x]` is
`{{1, 1, 0}, {1, 0, 1}}`).

A power variable `b^k` reads `b^(q k)` as its `q`-th power, as in the
reference: `CoefficientList[e + g x^2 + i x^4 + k x^6, x^2]` is
`{e, g, i, k}`, `CoefficientList[a + b x^n + c x^(2 n), x^n]` is `{a, b, c}`,
`CoefficientList[x^2 + y x^4, {x^2, y}]` is `{{0, 0}, {1, 0}, {0, 1}}`.

**Features**:
- `Protected`.
- Gives an array of coefficients starting with power 0.
- Returns a full rectangular array for multiple variables. Combinations of powers that do not appear in `poly` give zeros in the array.
- Automatically expands the polynomial internally.
- A non-polynomial input -- the variable under a power that is not a
  non-negative integer, as in `1/x + x`, `x^n`, `Sqrt[x]`, `x^2.`,
  `1/(1 + x)` -- is `CoefficientList::poly` and stays unevaluated; those terms
  used to be dropped silently. An opaque x-dependent kernel (`Sin[x]`, `E^x`)
  is still a coefficient.
- A degree too large for a dense coefficient list to index (past `2^31 - 1`,
  `CoefficientList[x^(10^16) + 1, x]`) leaves the call unevaluated; the
  allocation size used to overflow and abort the process (issue #172).

```mathematica
In[1]:= CoefficientList[1 + 6 x - x^4, x]
Out[1]= {1, 6, 0, 0, -1}

In[2]:= CoefficientList[(1 + x)^10, x]
Out[2]= {1, 10, 45, 120, 210, 252, 210, 120, 45, 10, 1}

In[3]:= CoefficientList[1 + a x^2 + b x y + c y^2, {x, y}]
Out[3]= {{1, 0, c}, {0, b, 0}, {a, 0, 0}}
```

## MonomialList
Gives the list of monomials of a polynomial, sorted by a monomial order.
- `MonomialList[poly]`
- `MonomialList[poly, {var1, var2, ...}]`
- `MonomialList[poly, vars, order]`

**Features**:
- `Protected`.
- `MonomialList[poly]` is equivalent to `MonomialList[poly, Variables[poly]]`.
- Works whether or not `poly` is given in expanded form (it is expanded internally).
- `order` is `"Lexicographic"` (default), `"DegreeLexicographic"`,
  `"DegreeReverseLexicographic"`, `"NegativeLexicographic"`,
  `"NegativeDegreeLexicographic"`, `"NegativeDegreeReverseLexicographic"`, or an
  explicit weight matrix `w` (monomials ranked by the lexicographic order of `w.v`).
- `"NegativeLexicographic"` is `Sort` of the exponent vectors; `"Lexicographic"` is
  its reverse.
- `Modulus -> m` reduces coefficients modulo `m` (dropping monomials whose
  coefficient vanishes).
- `vars` may be `All` (equivalent to `Variables[poly]`).
- `Plus @@ MonomialList[poly, vars]` reconstructs the expanded polynomial.
- Exponents are exact at full 64-bit width (as are `CoefficientRules`'):
  `MonomialList[x^(2^40) + 1, x]` is `{x^1099511627776, 1}` and
  `MonomialList[x^2147483647 x, x]` is `{x^2147483648}`. They were C `int`s,
  which truncated or wrapped above `2^31` and merged distinct monomials. An
  exponent sum past `2^63`, or an order weight that overflows, declines.

```mathematica
In[1]:= MonomialList[(x + y)^3]
Out[1]= {x^3, 3 x^2 y, 3 x y^2, y^3}

In[2]:= MonomialList[x^2 y^2 + x^3, {x, y}, "DegreeLexicographic"]
Out[2]= {x^2 y^2, x^3}

In[3]:= MonomialList[(x + 1)^5, x, Modulus -> 2]
Out[3]= {x^5, x^4, x, 1}
```

## CoefficientRules
Gives the exponent vectors and coefficients of the monomials of a polynomial as rules.
- `CoefficientRules[poly]`
- `CoefficientRules[poly, {var1, var2, ...}]`
- `CoefficientRules[poly, vars, order]`

`CoefficientRules[{p1, p2, ...}, vars]` (and `MonomialList`) gives the rules of
each polynomial; with no variables, those of the whole list.

**Features**:
- `Protected`.
- Returns `{expvec -> coeff, ...}`, one rule per monomial; the exponent vector lists
  the powers of `vars` in order.
- `CoefficientRules[poly]` is equivalent to `CoefficientRules[poly, Variables[poly]]`.
- Same `order` settings and `Modulus -> m` option as `MonomialList`; `vars` may be
  `All`. Works whether or not `poly` is expanded.
- `FromCoefficientRules` is the inverse.
- Note: the no-variable form uses `Variables[poly]`, which Mathilda returns in
  canonical (sorted) order — so e.g. `CoefficientRules[y + x z]` uses the variable
  order `{x, y, z}`.
- Polynomials whose coefficients live in one number field `Q(θ)`
  (`AlgebraicNumber[θ, {..}]`, all sharing one θ — the ParallelMixedTower assembly's
  representation) take a native FLINT read-off (θ→a fresh variable, group over the
  field, read each coefficient back mod θ's minimal polynomial), byte-identical to
  the generic path but without the per-term evaluator work. `MonomialList` shares it.

```mathematica
In[1]:= CoefficientRules[(x + y)^3]
Out[1]= {{3, 0} -> 1, {2, 1} -> 3, {1, 2} -> 3, {0, 3} -> 1}

In[2]:= CoefficientRules[a x y^2 + b x^2 z, {x, y, z}, "DegreeReverseLexicographic"]
Out[2]= {{1, 2, 0} -> a, {2, 0, 1} -> b}

In[3]:= CoefficientRules[(x + 1)^5, x, Modulus -> 2]
Out[3]= {{5} -> 1, {4} -> 1, {1} -> 1, {0} -> 1}
```

## CoefficientArrays
Gives the coefficient arrays of a polynomial or polynomial system, grouped by total degree.
- `CoefficientArrays[polys, vars]`
- `CoefficientArrays[poly, vars]` (a non-List first argument is one polynomial)

An equation that is not a polynomial in the variables (`Sin[x] + x` in `x`) is
`CoefficientArrays::poly`, unevaluated.

**Features**:
- `Protected`. `vars` may be `All` or omitted (then `Variables` of the whole input).
- Element `d + 1` holds every degree-`d` coefficient at the index tuple naming its
  variables in non-decreasing order (upper-triangular, not symmetric); a system
  carries the equation index as the leading axis, so `{b, m} = CoefficientArrays[eqs, vars]`
  is the constant vector and the coefficient matrix of a linear system.
- **Equations** `lhs == rhs` are read as the polynomial `lhs - rhs` (v0.6144), so
  for `eqns = {2 x + 3 y + 4 z == 5, ...}`, `{b, m} = CoefficientArrays[eqns, {x, y, z}]`
  gives `b = {-5, ...}` and `LinearSolve[m, -b]` solves the system. Any other
  relation (`x < 2`, `x != 1`) is `CoefficientArrays::poly` and stays unevaluated.
- **Every array element is a `SparseArray`** with background `0`;
  the constant term of a single polynomial is a scalar. Storage follows the number of
  terms, not `k^d`. `Normal` gives the dense arrays; `Part`, `Dot`, `Map`, `Transpose`
  and the linear-algebra heads accept the result (v0.586).
- An element of rank above 32 (degree 33 or more) has no SparseArray and is a dense
  nested List; a dense total over 2·10⁷ entries is declined with `CoefficientArrays::dense`.
- `Modulus -> p` reduces the coefficients (a Mathilda extension).
- With no variables (`CoefficientArrays[p, {}]`, or a constant input) the answer is the
  degree-0 element alone: `CoefficientArrays[0, {}]` is `{0}`, a system gives `{SparseArray[...]}`
  (v0.6141, #120).

```mathematica
In[1]:= CoefficientArrays[{x + 2 y - 1, 3 x - y}, {x, y}]
Out[1]= {SparseArray[<1>, {2}], SparseArray[<4>, {2, 2}]}

In[2]:= Normal[%]
Out[2]= {{-1, 0}, {{1, 2}, {3, -1}}}

In[3]:= CoefficientArrays[x y + c y^2 + a x, {x, y}] // Normal
Out[3]= {0, {a, 0}, {{0, 1}, {0, c}}}
```

## GroebnerBasis`DistributedTermsList
The distributed form of a polynomial: its terms as exponent vectors with coefficients.
- ``GroebnerBasis`DistributedTermsList[poly, vars]``
- ``GroebnerBasis`DistributedTermsList[{poly1, ...}, vars]``

**Features**:
- `Protected`. An internal helper that symbolic packages call directly.
- Returns `{{{e1, ..., ek}, c}, ...}, vars}` in descending monomial order; a list of
  polynomials gives one term list per polynomial. `{{}, vars}` for `0`.
- Option `MonomialOrder -> o` (default `Lexicographic`); `o` may be a string or a
  symbol, as in `CoefficientRules` (which now also accepts a symbol order).
- A generalised variable that would have to be adjoined (`y^(1/2)` in `vars` `{x, y}`)
  is declined.

```mathematica
In[1]:= GroebnerBasis`DistributedTermsList[a x^2 + 3 x y + 5 y^3, {x, y}]
Out[1]= {{{{2, 0}, a}, {{1, 1}, 3}, {{0, 3}, 5}}, {x, y}}
```

## FromCoefficientRules
An exponent past int64 (`{{10^20} -> 1}`) is accepted.

Reconstructs a polynomial from its `CoefficientRules` representation.
- `FromCoefficientRules[rules, {var1, var2, ...}]`

**Features**:
- `Protected`.
- Builds `Sum[coeff * var1^e1 * var2^e2 * ..., over rules]`; the exponent vectors must
  match the number of variables.
- Inverse of `CoefficientRules`: `FromCoefficientRules[CoefficientRules[poly, vars], vars]`
  is `Expand[poly]`.

```mathematica
In[1]:= FromCoefficientRules[{{2, 0} -> a, {1, 1} -> b, {0, 2} -> c}, {x, y}]
Out[1]= a x^2 + b x y + c y^2
```

## Collect
A real power of the variable is collected: `Collect[a x^2.5 + b x^2.5, x]` is `(a + b) x^2.5`.

Collects together terms involving the same powers of objects matching a variable or variables.
- `Collect[expr, x]`
- `Collect[expr, {x1, x2, ...}]`
- `Collect[expr, var, h]`

Every power of the key's base in a term counts, symbolic exponents included:
`Collect[a x^n + b x^n + c, x]` is `c + (a + b) x^n` and
`Collect[a x^(n+1) + b x^(n+1), x]` is `(a + b) x^(1 + n)`.

**Features**:
- `Protected`.
- Automatically threads over lists, equations, inequalities, and logic functions.
- Effectively writes `expr` as a polynomial in `x` or a fractional power of `x`.
- `Collect[expr, var, h]` applies `h` to the expression that forms the coefficient of each term obtained. `h` runs at the caller's level (v0.6176), so `Collect[e, v, Together]` gives `Together`'s user-level factored form, as in the reference (`(a b)/(x0 (1 + x0))`, not `(a b)/(x0 + x0^2)`).
- `var` may be a pattern (`Power[_, 1/2]`, `f[_]`, `x^_`, `p | q`, `f[n_] /; n > 0`). Every distinct subexpression of `expr` that matches it, at levels 1 to Infinity, becomes a collection variable of its own, in canonical order (v0.516).
- Numeric coefficients are never powers of the key: `Collect[2 x + 2 y, Sqrt[2]]` stays `2 x + 2 y` (v0.516).
- A fractional power of another power of the key's base is not a power of the key: `Collect[E^x + Sqrt[E^(2 x)], E^x]` stays `E^x + Sqrt[E^(2 x)]`, because `Sqrt[E^(2 x)]` is `E^x` only where `-Pi/2 < Im[x] <= Pi/2` (v0.6962; it was `2 E^x`). An integer power still counts: `(E^(2 x))^3` is `(E^x)^6`.

```mathematica
In[1]:= Collect[a x + b y + c x + d y, x]
Out[1]= b y + d y + (a + c) x

In[2]:= Collect[a x^4 + b x^4 + 2 a^2 x - 3 b x + x - 7, x]
Out[2]= -7 + (1 + 2 a^2 - 3 b) x + (a + b) x^4

In[3]:= Collect[a Sqrt[x] + Sqrt[x] + x^(2/3) - c x + 3x - 2b x^(2/3) + 5, x]
Out[3]= 5 + (1 + a) Sqrt[x] + (1 - 2b) x^(2/3) + (3 - c) x

In[4]:= Collect[1 + 3 Sqrt[1 + x^2] + x Sqrt[1 + x^2], Power[_, 1/2]]
Out[4]= 1 + (3 + x) Sqrt[1 + x^2]

In[5]:= Collect[a f[1] + b f[1] + c f[2] + d f[2], f[_]]
Out[5]= (a + b) f[1] + (c + d) f[2]
```

## FactorSquareFree
Pulls out any multiple factors in a polynomial.
- `FactorSquareFree[poly]`
- `FactorSquareFree[poly, Extension -> None]` -- factor over Q (the default).
- `FactorSquareFree[poly, Extension -> alpha]` -- decompose over Q(alpha) (`alpha` = `Sqrt[c]`, `c^(1/n)`, `I`, or a list of generators).
- `FactorSquareFree[poly, Modulus -> p]` -- decompose over GF(p).

Powers with a symbolic or fractional exponent are read over a common
generator, as `Factor` does: `FactorSquareFree[E^(2 x) + 2 E^x + 1]` is
`(1 + E^x)^2`.

**Features**:
- `Listable`, `Protected`.  `Options[FactorSquareFree]` is `{Extension -> None, Modulus -> 0, Trig -> False}`; any other option is `FactorSquareFree::optx` (in particular `GaussianIntegers`).
- **FLINT** (v0.6061): a polynomial over Q, and each side of a rational function, decomposes through `fmpq_mpoly_factor_squarefree`, 65-340x faster than the classical Yun loop on expression trees (a 4-variable, 10920-term input: 102.7 s -> 0.57 s).  The numerical content stands in front, monomial factors are split out and each factor has a positive leading coefficient: `FactorSquareFree[x + 7 x^2 + 12 x^3]` is `x (1 + 7 x + 12 x^2)`, `FactorSquareFree[(x^2 - 1)^2/(x + 1)^3]` is `(-1 + x)^2/(1 + x)`.  The classical path below remains for builds without FLINT and for inputs FLINT declines.
- `Modulus -> p` decomposes over GF(p) (`fmpz_mod_mpoly_factor_squarefree`): `FactorSquareFree[x^3 + x^2, Modulus -> 2]` is `x^2 (1 + x)`.
- Automatically threads over lists, as well as equations, inequalities and logic functions.
- Works on both univariate and multivariate polynomials.
- Bigint coefficients (above 2^63) are coefficients, not variables: `FactorSquareFree[Expand[3^45 (1 + t)^2]]` gives `2954312706550833698643 (1 + t)^2` (v0.458; it used to come back unfactored).
- Self-checking: if the computed content and square-free factors do not reproduce the input exactly, which can happen when the "variables" are transcendental atoms over a coefficient ring the classical PRS does not model, the input is returned unfactored, never as an unequal product (v0.458).
- `Extension` runs the decomposition over an algebraic number field Q(alpha).  It reduces to `Factor[poly, Extension -> alpha]` (Trager engine) and groups the irreducible-over-Q(alpha) factors by multiplicity, so it also accepts inputs with algebraic-number coefficients, e.g. `FactorSquareFree[x^2 - 2 Sqrt[2] x + 2, Extension -> Sqrt[2]]` → `(-Sqrt[2] + x)^2`.  Because square-free structure is field-independent for rational inputs, an extension leaves a rational-coefficient answer unchanged; the default `Extension -> None` uses the fast over-Q Yun path.
- Multivariate inputs use a cheap squarefree pre-check (F4 Stage 1): after content extraction in the main variable, `sqfree_cheap_check` substitutes integer values from `{1, -1, 2, -2, 3, -3, 4}` for the other variables and tests `gcd(image, image')` over `Z[x]`.  If any image is squarefree at an alpha that preserves the leading-x degree, the pre-check proves `pp` is squarefree in x and the expensive multivariate `gcd(pp, pp')` is skipped.  Soundness comes from content extraction guaranteeing any repeated factor of `pp` involves the main variable nontrivially.  Measured 6.6× speedup on 4-variable squarefree inputs (6.27 s → 0.95 s); non-squarefree inputs fall through to the original Yun loop with negligible overhead.
- The cheap pre-check's univariate `gcd(image, image')` runs through `zupoly_gcd` (subresultant PRS, GMP `mpz_t` coefficients).  The previous implementation used `poly_gcd_internal` (Knuth-style primitive PRS at the Expr level) which suffers exponential coefficient growth on the intermediate pseudo-remainders; on a degree-31 univariate image (e.g. `Factor[Expand[x^2 (z^13 - x^12)(z^4 + 3 x^9 - y^13)(17 - 5 y - z^14)]]`) it ran for >120 s.  Routing the same gcd through subresultant PRS keeps coefficient sizes polynomially bounded and runs in sub-millisecond time on the same input, bringing the full Factor call to under 1 s.

```mathematica
In[1]:= FactorSquareFree[x^5 - x^3 - x^2 + 1]
Out[1]= (-1 + x)^2 (1 + 2 x + 2 x^2 + x^3)

In[2]:= FactorSquareFree[x^4 - 9x^3 + 29x^2 - 39x + 18]
Out[2]= (-3 + x)^2 (2 - 3 x + x^2)

In[3]:= FactorSquareFree[x^5 - x^3 y^2 - x^2 y^3 + y^5]
Out[3]= (x - y)^2 (x^3 + 2 x^2 y + 2 x y^2 + y^3)

In[4]:= FactorSquareFree[{(x^2 - 1)(x - 1), (x^4 - 1)(x^2 - 1)}]
Out[4]= {(1 + x) (-1 + x)^2, (1 + x^2) (-1 + x^2)^2}
```

## FactorSquareFreeList
Every listed factor has a positive leading coefficient (an even power needs no sign in
the constant): `{{1, 1}, {-Sqrt[2] + x, 2}}`.

Gives a list of the square-free factors of a polynomial together with their multiplicities.
- `FactorSquareFreeList[poly]`
- `FactorSquareFreeList[poly, Extension -> alpha]`
- `FactorSquareFreeList[poly, Modulus -> p]`

**Features**:
- `Protected` (not `Listable`, v0.6066: a list or an equation is one factor of itself, `{{1, 1}, {list, 1}}`).
- A thin wrapper over `FactorSquareFree`: it decomposes via `FactorSquareFree[poly, opts...]` and splits the product into `{factor, exponent}` pairs.  Options are validated under its own name (`FactorSquareFreeList::optx`, `::modp`).  The relationship to `FactorSquareFree` is exactly `FactorList`'s to `Factor`.
- The first element is the overall numerical factor `{c, 1}` — `{1, 1}` when there is none; a rational factor `p/q` is listed as `{p, 1}, {q, -1}`, as in `FactorList`.
- Each square-free factor keeps its multiplicity; unlike `FactorList`, the factors are *not* further reduced to irreducibles (`x^2 - 1` stays whole rather than splitting into `(-1 + x)(1 + x)`).
- `Times @@ Power @@@ FactorSquareFreeList[poly]` reconstructs `poly` (up to `FactorSquareFree`'s normal form).

```mathematica
In[1]:= FactorSquareFreeList[x^5 - x^3 - x^2 + 1]
Out[1]= {{1, 1}, {-1 + x, 2}, {1 + 2 x + 2 x^2 + x^3, 1}}

In[2]:= FactorSquareFreeList[2 x^3 + 2 x^2 - 2 x - 2]
Out[2]= {{2, 1}, {-1 + x, 1}, {1 + x, 2}}

In[3]:= FactorSquareFreeList[x^2 - 2 Sqrt[2] x + 2, Extension -> Sqrt[2]]
Out[3]= {{1, 1}, {-Sqrt[2] + x, 2}}
```

## Factor
Factors a polynomial over the rationals, or over an algebraic extension or a finite field.
- `Factor[poly]` -- over Q.
- `Factor[poly, Extension -> alpha]` / `Extension -> {a1, ...}` / `Extension -> Automatic` -- over Q(alpha).
- `Factor[poly, GaussianIntegers -> True]` -- over the Gaussian rationals Q(I).
- `Factor[poly, Modulus -> p]` -- over GF(p), p prime.
- `Factor[poly, Trig -> True]` -- accepted; no trigonometric rewriting is done.

A polynomial with Gaussian-rational coefficients in one or two variables is
factored over Q(i) by default (in two variables, when it splits there), as with `GaussianIntegers -> True`:
`Factor[2 + 2 y - I x - I x y + x^2 + x^2 y]` is `(I + x) (-2 I + x) (1 + y)`.

**Features**:
- `Listable`, `Protected`.  `Options[Factor]` is `{Extension -> None, GaussianIntegers -> False, Modulus -> 0, Trig -> False}`; `SetOptions` applies.
- **Sign convention** (v0.6132, as the reference). Every polynomial factor has a positive leading coefficient, "leading" meaning lexicographic over the variables in the order they first appear in the input (the order the reference's `Variables` reports), and the sign goes into the numeric content: `Factor[(1 - 4 x) (1 + 3 y)]` is `-((-1 + 4 x) (1 + 3 y))`, `Factor[(3 - D) s]` is `-((-3 + D) s)`, `Factor[12 - 16 eps]` is `-4 (-3 + 4 eps)`, `Factor[-2 a c + 2 b]` is `2 (b - a c)`. A lone irreducible factor with unit content keeps the form it came in (`Factor[1 - x]` is `1 - x`, `Factor[-a - b]` is `-a - b`). Mathilda used to keep the constant term positive and to pass an already-factored product through unchanged; FeynCalc's traces (DiracTrace, PauliTrace, Tdec, FourSeries) depend on the reference's choice.
- **A product with Gaussian coefficients takes its sign from the expansion** (v0.6168). A product of a negative real number and a sum with non-real coefficients is factored as its expansion, as in the reference: `Factor[-2 (I x - y)]` is `2 (-I x + y)`, the same as `Factor[-2 I x + 2 y]`. It used to be factored factor by factor and kept `-2 (I x - y)`, so two equal Dirac traces (BMHV scheme) did not cancel. A power of such a sum still factors base by base. The reference's choice of Gaussian unit is not a monomial order (`Factor[I x - y]` is `I (x + I y)`, but `-I x + y` stays as it is); Mathilda keeps such a lone sum as written.
- **Option handling** (v0.6062). Options are parsed once: every trailing argument must be a rule (`Factor::nonopt`) naming one of the four options (`Factor::optx`, e.g. `Method`, which `Factor` does not have); the first occurrence of an option wins.  A call whose options are all at their defaults (`Extension -> None`, `Modulus -> 0`, ...) is the plain form and takes every fast path; before, *any* option pushed a multivariate input onto the classical path (`Factor[x^99 - y^99, Extension -> None]`: over 100 s, now 4 ms).
- **Arbitrary precision is kept; the factors are monic** (v0.6147, #124). When every inexact coefficient is arbitrary-precision, the round trip runs at the lowest of their precisions: each is made exact as the simplest rational within a quarter ulp at that precision (not through a double), and the result is numericalised back to it. `Factor[N[Pi, 50] x + 1]` is `3.14159...(50 digits) (0.31830... + x)` with 50-digit coefficients; it was `1.2778445685836367*^-8 (78256779. + 245850922. x)` at machine precision, digits wrong from the 17th. One machine number makes the whole round trip machine precision. Every polynomial factor of an approximate factorisation is written monic in its lexicographically leading monomial, the leading coefficients gathered in front, as in the reference: `Factor[2.5 x + 1]` is `2.5 (0.4 + x)` (it was `0.5 (2. + 5. x)`), `Factor[2.5 x + 3.5 y + 1]` is `2.5 (0.4 + x + 1.4 y)`. The reference also splits an approximate polynomial into its numerical real roots (`Factor[x^2 - 2.]` is `(-1.41421 + x) (1.41421 + x)`); Mathilda factors over Q only and leaves it whole.
- **Inexact input.** Machine and arbitrary-precision coefficients are rationalised, factored exactly and numericalised back. A number inside a kernel (`f[1.]`, `x[0.5]`) is part of an indeterminate, not a coefficient: it neither triggers that round trip nor is touched by it, so `Factor[f[1.] x + f[1.]]` is `f[1.] (1 + x)` with exact 1s (v0.6141, #121). `FactorSquareFree`, `Together`, `Cancel`, `Apart` and `PolynomialGCD` follow the same rule.
- **`Modulus -> p`** (v0.6062) factors over GF(p) through `fmpz_mod_mpoly_factor`, for a prime of any size and any number of variables: monic factors with coefficients in `[0, p)`, the leading coefficient in front.  `Factor[3 x^2 + 3, Modulus -> 5]` is `3 (2 + x) (3 + x)`, `Factor[x^4 - y^4, Modulus -> 3]` is `(x + y) (x + 2 y) (x^2 + y^2)`, `Factor[x^4 + 1, Modulus -> 18446744073709551629]` works past a machine word.  A rational coefficient `a/b` is `a b^-1 mod p`; a rational function factors its numerator and denominator; lists and relations thread; a product or power factors base by base, so `(1 + x)^32768 (1 + x + x^2)` is never expanded over Q.  `Modulus -> 0` or a symbolic value means Q and `-p` means `p`.  Messages: `Factor::modp` (not a prime, e.g. 9 or 1), `::bmod` (not an integer), `::mext` (with an extension), `::facim` (with `GaussianIntegers -> True` or a complex coefficient), `::nmod` (a coefficient denominator divisible by p), `Power::infy` (a denominator that vanishes mod p).  A non-polynomial input is returned unchanged.
- **Fast entry** (v0.6063). A `Times` or an integer power factors base by base and multiplies back — factoring is multiplicative and equal factors merge — so `Factor[(x + 1)^500 (x - 1)^500]` takes 0.06 ms (1.44 s before, through the expansion) and `Factor[(x^2 - 1)/(x + 1)]` cancels to `-1 + x`.  A polynomial over Q in plain symbols goes straight to FLINT ahead of the pre-stage cascade.
- **Cyclotomic splitting.** `c x^k (x^m ± 1)` factors into cyclotomic polynomials (`fmpz_poly_cyclotomic`) instead of a general factorisation: `x^2310 - 1` (33 factors) went from 2.9 s to milliseconds.
- **Exponent bound.** A variable exponent of `2^20` or more is refused with `Factor::lrgexp`; it was read through an `int`, so `Factor[x^(2^32 + 2) + x^2 - 1]` returned `(-1 + x) (1 + x)`.  A large power of a sum is fine: `Factor[(x^2 - 1)^(2^31)]` is `(-1 + x)^2147483648 (1 + x)^2147483648`.
- **Huge radical index.** A fractional power `B^(p/q)` is factored over the generator `g = B^(1/Q)` (`Q` the lcm of `B`'s indices), which turns `q` into polynomial degree. A power whose generator degree would reach the same `2^20` bound is an opaque atom instead, in Factor, Together, Cancel, Apart and Simplify's radical passes (`POLY_RADICAL_GEN_MAX_DEGREE`, `src/poly/poly.h`): `Factor[k^(1 + 10^-13)]` is `k^(1 + 1/10000000000000)` with no message (it was `Factor::lrgexp` and `$RecursionLimit`), and `Simplify[k^(1 + 10^-13)/(1 + k)^(1 + 10^-13)]` returns at once (it ran for minutes). Simplify's radical rationaliser reduces modulo `g^Q - B` by exponent arithmetic, linear in `Q` (index 3000: 15 s -> 3 s).
- **Kernels as generators** (v0.6065). A numeric base under a symbolic exponent (`E^x`, `2^x`, `Pi^x`, `(-1)^n`) and a positive fractional power (`x^(1/3)`, `(1 + x^2)^(1/4)`, `Sqrt[2]`) are generators of their own: `Factor[E^x y - E^x]` is `E^x (-1 + y)`, `Factor[(Sqrt[2] x^2 - Sqrt[2])/(x - 1)]` is `Sqrt[2] (1 + x)`.  Treating a radical as independent of the other variables can miss a factorisation, never invent one.
- **Rational functions** (v0.6061): each side of `Together`'s fraction goes to FLINT whatever its variable count.  A univariate side used to take the int64 Berlekamp-Zassenhaus path, which hung on `Factor[1/(x^43 - 1)]`, crashed on `Factor[1/(x^6001 + x + 1)]` and left wide-coefficient sides unfactored.
- **Inexact input** is made exact, factored, and numericalised.  A coefficient below `1e-4` was rationalised to `0` (`Factor[x - 0.000001]` gave `x`), and a real of `2^63` or more sent the round trip into infinite recursion (a crash); both fixed in v0.6061. Only the coefficients are numericalised (v0.6114): a kernel of the input comes back as it was written, so `Factor[0.4 a + c[1] + d]` is `0.4 (a + 2.5 d + 2.5 c[1])` (monic since v0.6147), not `... c[1.0]`, and `f[0.5]` is not returned as `f[1/2]`. The same holds for every head that uses the round trip (`Together`, `Cancel`, `Apart`, `Simplify`, `Series`, `Limit`, `PolynomialGCD`, `PolynomialLCM`, `FactorSquareFree`).
- **Gaussian-rational coefficients are fast** (v0.6051, issue #114). A
  multivariate polynomial with `I` in its coefficients is still factored over
  `Q(I)`, as in the reference (`Factor[Expand[(x + I)^2 (1 + y)]]` is
  `(I + x)^2 (1 + y)`), but FLINT's `fmpq_mpoly_factor` declines it, and the
  classical path was slow: a 28-term, 30-kernel irreducible input took 63 s
  and now takes 26 ms. Two changes did this. A polynomial of degree 1 in some
  variable with coprime coefficients is concluded irreducible (Gauss's lemma),
  provided every variable is a genuine indeterminate (not `Sqrt[3]`, a `Root`
  or an `AlgebraicNumber`). And the FLINT zero test now accepts Gaussian
  coefficients by mapping `I` to a fresh generator, instead of recursing
  through the classical zero test.
- **FLINT acceleration** (when built with FLINT): a univariate polynomial over Q is factored via `fmpz_poly_factor`, read in one pass (no coefficient extraction per degree), and a multivariate polynomial over Q via `fmpq_mpoly_factor`. This turns the exponential-in-variable-count classical multivariate factoriser — which hangs on inputs like `Factor[x^99 - y^99]` (> 20 s) — into a few-millisecond call. **Sign convention** (v0.6063): each irreducible factor has a positive *lexicographic* leading coefficient, the variables taken in canonical order (`a < A < aa < b < x < X < x1`, as `Sort` orders them) with the first most significant; the discarded signs fold into the content.  So `Factor[y^2 - x^2]` is `-(x - y)(x + y)` and `Factor[X^2 - a^2]` is `-((a - X)(a + X))` (it was `(-a + X)(a + X)` under a degree-lexicographic order with `strcmp`-sorted names). Inputs that are not a polynomial over Q (a denominator, fractional/symbolic exponent, or a non-polynomial head such as `Sqrt`/`Sin`) fall through to the classical path unchanged; `Extension`/`GaussianIntegers`/`Modulus` option forms travel their own branch and are untouched. See also the `` FLINT`Factor `` builtin.
- **Gaussian-integer content** (v0.6018), as in the reference. A polynomial
  with Gaussian-integer coefficients, at least one not real, takes its
  content over Z[i]:
  - `Factor[(1 + I) a + 2 b]` is `(1 + I) (a + (1 - I) b)`. The content is the
    first-quadrant associate of the gcd.
  - When what is left is purely imaginary, `I` joins the content:
    `Factor[4 I a - 4 I b]` is `(4 I) (a - b)`, and `Factor[I x^2 - I]` is
    `I (-1 + x) (1 + x)`.
  - In at most two variables the primitive part's sign moves into the
    content too (`Factor[-I a + I b]` is `-I (a - b)`). Over more variables
    the input's orientation is kept, as the reference keeps it.
  - A product with such a coefficient keeps it and factors the rest:
    `Factor[-(16 I) (56 - 30 D + 3 D^2) a b]` stays as it is. It used to come
    back as `16 a b (-56 I + (30 I) D - (3 I) D^2)`.
  - A univariate polynomial with Gaussian coefficients factors fully over
    Q(I) (v0.6069): `Factor[x^2 + 2 I x - 1]` is `(I + x)^2`, and
    `Factor[I x^2 + I]` is `I (-I + x) (I + x)` (an associate of the
    reference's `(1 + I x) (I + x)`: the unit sits in front).  A multivariate
    one still factors over Q unless `GaussianIntegers -> True` is given.
- **Number fields** (v0.6069). `Extension -> alpha | {a1, ...} | Automatic`
  and `GaussianIntegers -> True` work in any number of variables through
  `src/poly/flint_trager.c`: Trager's method, with a random shift until the
  norm is square-free, the norm from `fmpq_mpoly_resultant` and factored by
  `fmpq_mpoly_factor`, and each factor recovered with the certified modular
  field GCD.  The whole answer is checked by exact division before it is
  returned, and any decline falls back to the univariate `qafactor.c` path.
  Factors are spelled in the caller's own radicals, primitive over Z (over
  Z[i] for Q(I)), with the generator term leading and positive:
  `Factor[x^2 - 2 y^2, Extension -> Sqrt[2]]` is `-(-x + Sqrt[2] y) (x + Sqrt[2] y)`,
  `Factor[x^2 + y^2, GaussianIntegers -> True]` is `(x - I y) (x + I y)`.
  A polynomial over Q is factored over Q first and each irreducible factor
  over the field separately (v0.6071: `x^120 - 1` over Q(I) in 14 ms).
  `Extension -> Automatic` takes every generator in the input, and
  coefficients may be big rationals.
  **The field is generated by the numbers, not by their atoms** (v0.7310).
  `Extension -> Sqrt[-2]` is Q(Sqrt[-2]) of degree 2, although `Sqrt[-2]`
  evaluates to `I Sqrt[2]`, whose atoms `I` and `Sqrt[2]` generate a field of
  degree 4. Each generator counts whole, and so does each product of algebraic
  constants multiplying a monomial of the input (`I Sqrt[2]` in
  `I Sqrt[2] x`). So `Factor[x^2 - 2, Extension -> Sqrt[-2]]` is
  `-2 + x^2`, and `Factor[x^4 + 1, Extension -> Sqrt[-2]]` is
  `-(1 + I Sqrt[2] x - x^2) (-1 + I Sqrt[2] x + x^2)`.
  `Extension -> {Sqrt[-2], Sqrt[3]}` contains `I Sqrt[6]` but not `Sqrt[2]`
  or `I`, and `Extension -> 2^(1/4) I` contains `Sqrt[2]` but not `2^(1/4)`.
  `FactorList` and `Apart` with `Extension` use the same field.  Timings against the old path
  (degree-40 products over fields of degree 2, 4, 6): 0.78 s -> 0.027 s,
  17.4 s -> 0.34 s, 87.8 s -> 0.39 s.
- When given a rational expression, first resolves dependencies over `Together` before factoring.
- **Powers with a symbolic exponent factor over their generators.** The input
  is rewritten with each `b^t` as a private symbol, factored, and put back
  together, as in the reference: `Factor[x^(2 + e) - x^e]` is
  `(-1 + x) x^e (1 + x)`, and `Factor[x^(1 + e) + x^(2 + e)]` is
  `x^(1 + e) (1 + x)`. A single power such as `(x + y)^(-3 + 3 e)` stays.
- Threads over lists, equations, inequalities and logical combinations.
- Bivariate inputs whose leading coefficient (in some variable) is the constant `-1` are handled via Wang's leading-coefficient correction, Stage 1: the input is pre-negated to make it monic, the existing monic Hensel pipeline runs on `-P`, and the overall sign is absorbed into the highest-degree factor via `Expand`.  This unlocks inputs of shape `Factor[(1 - x^k)(x - y^m)]` (and similar non-monic cases with constant `±1` LC) that previously fell back to the legacy linear-trial-division loop.
- Bivariate inputs whose leading coefficient (in some variable) is a non-unit integer constant `a` (with `|a| > 1`) are handled via Wang's leading-coefficient correction, Stage 2: the monic substitution `Q(x, y) = a^(d-1) · P(x/a, y)` makes the lift's input monic in x with integer coefficients.  After lifting `Q = G_1 · ... · G_r` via the existing pipeline, the true factors of `P` are recovered as `F_i = G_i(a·x, y) / cont_Z(G_i(a·x, y))`, where the integer content collects exactly the share of `a^(d-1)` redistributed into G_i by the substitution.  Stages 1 and 2 compose, so inputs with negative non-unit LC (e.g. `lc_x(P) = -6`) also enter the structured pipeline.  This unlocks inputs like `Factor[Expand[(2x+3y)(3x+5y)]]`, `Factor[2 a^2 - 5 a b + 3 b^2]`, and three-factor non-monic forms whose LCs are constant in y (or constant in x).
- Bivariate inputs whose leading coefficient (in some variable) is a non-constant polynomial in the other variable are handled via Wang's leading-coefficient correction, Stage 3 (predicted-LC two-factor Hensel).  When `lc_x(P)(y) = A(y)`, Mathilda factors `A` over `Z[y]`, finds `α` with `A(α) = +1` so the squarefree univariate image `P(x, α)` factors into monic Z[x] pieces `u`, `v`, then enumerates distributions of `A`'s irreducible factors between two predicted leading coefficients `q_u, q_v` (with `q_u · q_v = A` and `q_u(α) = q_v(α) = +1`).  The Hensel iteration is modified so each `Δu` correction has its leading-x coefficient PINNED to the y^k coefficient of `q_u`, keeping `lc_x(U)(y) = q_u(y)` invariant across the lift.  This unlocks inputs like `Factor[Expand[(xy+1)(xy+2)]]`, `Factor[Expand[((y²+1)x+1)(x+3)]]`, `Factor[Expand[((y+1)x+1)((y+1)x+2)]]`.  MVP scope: r = 2 (two univariate factors), both monic, `|cont(A)| = 1`, and inputs with non-trivial monomial content fall through so `heuristic_factor`'s Phase 0 path produces the canonical fully-factored form.
- **Binomial-descent soundness.** The heuristic two-term `a^k ± b^k` descent fires only when *both* terms of the `Plus` parse as genuine polynomial monomials (an integer times variables and integer powers). A term with a non-polynomial head — `Cos[r^2]`, `r^2 Sin[r^2]`, a generic `f[r^2]` — is no longer misread as the bare constant `1`. Previously the monomial parse silently dropped such factors, so `Factor[Cos[r^2] - r^2]` returned the unsound `-(-1 + r)(1 + r)`, and, because `Simplify` runs `Factor` as a candidate and keeps the shorter form, `Simplify[Laplacian[Sin[r^2], {r, t}, "Polar"]]` collapsed to `4 - 4 r^2`. Such inputs are now returned unfactored.
- **A product never comes back as a sum.** `Factor` normalises through `Together`, and `Together` expands a multivariate product: `Together[E^x (x^2 - 1)]` is `-E^x + x^2 E^x`. That expansion is not a polynomial in the single variable `collect_variables` finds (`x`) — its coefficients carry `E^x` — so there was nothing to factor and the expansion came straight back: `Factor[E^x (x^2 - 1)]` returned `-E^x + x^2 E^x`, *less* factored than its own input, and `Integrate[x^5 E^x, x] // Factor` multiplied the integrator's answer out. Factoring is multiplicative, so a **denominator-free** product is now factored factor by factor: `Factor[E^x (x^2 - 1)]` → `E^x (-1 + x) (1 + x)`, `Factor[Log[x] (x^2 - 1)]` → `(-1 + x) (1 + x) Log[x]`, and an irreducible polynomial factor is returned whole rather than expanded. The denominator case is deliberately excluded, because a sum is the right answer there: `Factor[(x^2 - 1)/(x - 1)]` is `1 + x`, and threading over that `Times` would hand back an uncancelled `(x - 1) (x + 1)/(x - 1)`. Under that guard the rewrite fires only where the polynomial path has already failed, so nothing that factors today changes route. (The root defect is `Together`'s expansion, left alone here: a great deal of the integrator, `DSolve` and `Simplify` is tuned around the shape it returns.)
- **Function kernels are opaque generators.** Every non-symbol generator (`BesselJ[1/3, x]`, `Log[x]`, `f[x]`, `E^x`) is mapped to a fresh symbol before factoring and restored afterwards. Before this, the multivariate paths specialised a *symbol* generator by structural substitution: the ≥3-generator z-split step ran `ReplaceAll[P, x -> 0]`, which also rewrote the `x` *inside* `BesselJ[-2/3, x]`. That substitution is not a specialisation of the polynomial at all. For `BesselJ[-2/3, 0]` it produced `0 ComplexInfinity`, so `Factor` (and `Simplify`, which calls it) printed `Infinity::indet`. For `f[x]` it silently specialised to `f[0]`. The answer was still correct because candidates are trial-divided, but `Check` took the failure branch. Now `Factor[x^2 BesselJ[-2/3, x]^2 + x BesselJ[1/3, x]^2 + 1]` emits no message, and the FLINT multivariate fast path, which declines on unknown heads, takes these inputs. The fresh symbols are named in the kernels' canonical order, so the sign/ordering convention of the result is unchanged (`Factor[x^2 a[x]^2 - b[x]^2]` → `(x a[x] - b[x]) (x a[x] + b[x])`).
- **Uncombined-fraction soundness.** `Factor` derives its numerator/denominator from `Together`, then factors each as a polynomial. When `Together` *declines* to combine a sum of fractions (notably a sum whose numerators share ≥2 dependent trig/hyperbolic kernels over `Q(i)`, which `Together` leaves uncombined to avoid a GCD blow-up), the "numerator" is still a `Plus` carrying `Power[linear, -1]` denominators — not a polynomial. Feeding it to the polynomial factorer treated `1/(x - I)` as an indeterminate and returned a **non-equivalent** result: `Factor[(-1/2*I) (Cosh[x] + Sinh[x])/(-I + x) + (1/2*I) (Cosh[x] + Sinh[x])/(I + x)]` collapsed to `0`, which (via the same `Simplify`-trusts-`Factor` path) made `D[Integrate[Exp[x]/(x^2 + 1), x], x] // Simplify` return `0` instead of `E^x/(1 + x^2)`. `Factor` now verifies the numerator/denominator are genuinely denominator-free before factoring and, when they are not, returns the input unchanged rather than a false factorisation. The well-combined cases (polynomials, single-trig, symbol sums, real-denominator sums, `f[x] + g[x]`, Gaussian-integer polynomials) are unaffected.

```mathematica
In[1]:= Factor[1 + 2x + x^2]
Out[1]= (1 + x)^2

In[2]:= Factor[x^10 - 1]
Out[2]= (-1 + x) (1 + x) (1 + x + x^2 + x^3 + x^4) (1 - x + x^2 - x^3 + x^4)

In[3]:= Factor[x^10 - y^10]
Out[3]= (x + y) (x - y) (x^4 + x^3 y + x^2 y^2 + x y^3 + y^4) (x^4 - x^3 y + x^2 y^2 - x y^3 + y^4)

In[4]:= Factor[2x^3 y - 2a^2 x y - 3a^2 x^2 + 3a^4]
Out[4]= (a + x) (a - x) (3 a^2 - 2 x y)

In[5]:= Factor[(x^3 + 2x^2)/(x^2 - 4y^2) - (x + 2)/(x^2 - 4y^2)]
Out[5]= ((-1 + x) (1 + x) (2 + x))/((x - 2 y) (x + 2 y))

In[6]:= Factor[x^4 + 1, Modulus -> 3]
Out[6]= (2 + x + x^2) (2 + 2 x + x^2)

In[6a]:= Factor[x^4 - y^4, Modulus -> 3]
Out[6a]= (x + y) (x + 2 y) (x^2 + y^2)

In[7]:= Factor[x^4 + 1, Extension -> Sqrt[2]]
Out[7]= (1 + Sqrt[2] x + x^2) (1 - Sqrt[2] x + x^2)

In[8]:= Factor[Integrate[f[x], x] x^2 - Integrate[f[x], x]]
Out[8]= (-1 + x) (1 + x) Integrate[f[x], x]
```

**v0.6035.** The transcendental constants Pi, E, EulerGamma and Catalan, and their fractional powers (`Sqrt[Pi]`), are indeterminates to the multivariate factoriser, so a rational expression carrying them reaches FLINT. A 13-generator Struve residual went from 61 s to 2.5 ms. `Factor[x^2 - Pi^2]` is `(-Pi + x) (Pi + x)`.

## FactorList
Gives a list of the irreducible factors of a polynomial together with their exponents.
- `FactorList[poly]`
- `FactorList[poly, GaussianIntegers -> True]`
- `FactorList[poly, Extension -> {a1, a2, ...}]`
- `FactorList[poly, Modulus -> p]`

**Features**:
- `Protected`; not `Listable` (v0.6066): `FactorList[{x^2 - 1, x}]` is `{{1, 1}, {{-1 + x^2, x}, 1}}` and an equation is likewise one factor of itself.  `Options[FactorList]` is `Factor`'s.
- **Sign convention** (v0.6132): each listed polynomial factor has a positive leading coefficient in the order the input's variables first appear, and the constant entry carries the sign, as in the reference: `FactorList[-2 a c + 2 b]` is `{{2, 1}, {b - a c, 1}}`, `FactorList[1 - x]` is `{{-1, 1}, {-1 + x, 1}}`.
- A thin wrapper over `Factor`: it validates the options under its own name (`FactorList::optx`, `::modp`, ...; it used to wrap an unevaluated `Factor[...]` as a factor), factors via `Factor[poly, opts...]` and splits the product into `{factor, exponent}` pairs.
- **A power with a symbolic exponent lists its generators** as the reference
  does: `FactorList[(x + y)^(-3 + 3 e)]` is
  `{{1, 1}, {(x + y)^e, 3}, {x + y, -3}}`, and `FactorList[x^(1 + e) y^(2 - e)]`
  is `{{1, 1}, {x^e, 1}, {y^e, -1}, {x, 1}, {y, 2}}`. The generators come right
  after the constant, in order of appearance, and the ordinary factors keep
  `FactorList`'s own order. That order comes from refactoring the restored
  product with the generator pass switched off (v0.7029): its factors can still
  hold splittable powers, and re-splitting them recursed without end —
  `FactorList[-1 + E^(3 x)]` is `{{1, 1}, {-1 + E^x, 1}, {1 + E^x + E^(2 x), 1}}`,
  not a `$RecursionLimit` message and `Hold[Factor[...]]` debris.
- The first element is the overall numerical factor `{c, 1}` — `{1, 1}` when there is none.  A rational factor `p/q` is listed as `{p, 1}, {q, -1}`, the `{p, 1}` dropped when `p` is 1 (v0.6061): `FactorList[-15/2 (x^2 - 1)]` is `{{-15, 1}, {2, -1}, {-1 + x, 1}, {1 + x, 1}}`, `FactorList[(x^2 - 1)/(6 x + 6)]` is `{{6, -1}, {-1 + x, 1}}`.
- Every factor has a positive leading coefficient (lexicographic, as `CoefficientRules` orders terms), its sign going into the numerical factor: `FactorList[-x - 1]` is `{{-1, 1}, {1 + x, 1}}`, `FactorList[y - x]` is `{{-1, 1}, {x - y, 1}}`. Needed since `-(1 + x)` itself evaluates to `-1 - x` (v0.591).
- Denominator factors of a rational function appear with negative exponents.
- `Times @@ Power @@@ FactorList[poly]` reconstructs `poly` (up to `Factor`'s normal form).
- Because it delegates to `Factor`, the factorisation depth and normal form (factor ordering, `Extension`/`GaussianIntegers` handling) are exactly `Factor`'s.

```mathematica
In[1]:= FactorList[x^2 - 1]
Out[1]= {{1, 1}, {-1 + x, 1}, {1 + x, 1}}

In[2]:= FactorList[2 x^3 + 2 x^2 - 2 x - 2]
Out[2]= {{2, 1}, {-1 + x, 1}, {1 + x, 2}}

In[3]:= FactorList[(x^3 + 2 x^2)/(x^2 - 4 y^2) - (x + 2)/(x^2 - 4 y^2)]
Out[3]= {{1, 1}, {-1 + x, 1}, {1 + x, 1}, {2 + x, 1}, {x - 2 y, -1}, {x + 2 y, -1}}

In[4]:= FactorList[x^2 + 1, Extension -> I]
Out[4]= {{1, 1}, {-I + x, 1}, {I + x, 1}}
```

## FactorTerms
A rational function factors its numerator and denominator:
`FactorTerms[(2 x + 2)/(4 y + 4)]` is `(1 + x)/(2 (1 + y))`. Past two positional
arguments is `FactorTerms::nonopt`.

Pulls out an overall numerical factor in a polynomial, or factors that do
not depend on a given set of variables.
- `FactorTerms[poly]` -- pulls out any overall numerical factor in `poly`.
- `FactorTerms[poly, x]` -- pulls out any overall factor in `poly` that
  does not depend on `x` (i.e. extracts the polynomial content of `poly`
  with respect to `x`).
- `FactorTerms[poly, {x_1, x_2, ...}]` -- pulls out any overall factor
  in `poly` that does not depend on any of the `x_i`. The result is then
  recursively refined by extracting content with respect to the smaller
  subsets `{x_1, ..., x_{n-1}}`, ..., `{x_1}`.

Fractional powers are read as indeterminates of their own:
`FactorTerms[2 Sqrt[x] + 4]` is `2 (2 + Sqrt[x])` (likewise `FactorTermsList`).

**Features**:
- `Protected`.  `FactorTerms[poly, Modulus -> p]` reduces the coefficients mod p first (`FactorTerms[3 x + 6, Modulus -> 3]` is `0`).
- The numerical factor is signed so the rest has a positive leading term (lexicographic, variables in canonical order): `FactorTerms[-6 x^2 - 12 x y]` is `-6 (x^2 + 2 x y)` (v0.6061).
- Auto-threads over `List`, `Equal`, `Unequal`, `Less`, `LessEqual`,
  `Greater`, `GreaterEqual`, `And`, `Or`, `Not`, `Xor`.
- Together-normalises rational inputs before extracting content from the
  numerator, then divides the denominator back through, so rational
  functions round-trip.
- Numerical content over `Z` is computed via the integer GCD of monomial
  coefficients. Gaussian-integer content (e.g. `5 I` from `5 I x^2 + ...`)
  is not extracted as a Gaussian unit; the integer GCD `5` is returned
  instead, with the leading factor of `I` left inside the residue. The
  resulting factorization is mathematically equivalent.
- The content of a nonzero input is always a unit — never `0`. If an upstream
  `Together` leaves a Laurent term (e.g. `b^-1`) inside the numerator, the
  nonnegative-degree coefficient extraction sees no monomials; the content is
  then taken as `1` (nothing is factored, the residue is intact) rather than a
  spurious `0`. (A `0` content formerly multiplied the whole result to `0` and
  silently poisoned `Simplify`, which trusts a transform's literal `0`.)

```mathematica
In[1]:= FactorTerms[3 + 6x + 3x^2]
Out[1]= 3 (1 + 2 x + x^2)

In[2]:= FactorTerms[3 + 3a + 6 a x + 6 x + 12 a x^2 + 12 x^2, x]
Out[2]= 3 (1 + a) (1 + 2 x + 4 x^2)

In[3]:= FactorTerms[12 a^4 + 9 x^2 + 66 b^2]
Out[3]= 3 (4 a^4 + 22 b^2 + 3 x^2)

In[4]:= FactorTerms[7 x + (14 y + 21)/z]
Out[4]= (7 (3 + 2 y + x z))/z

In[5]:= FactorTerms[{5 x^2 - 15, 7 x^4 - 77, 8 x^8 - 24}]
Out[5]= {5 (-3 + x^2), 7 (-11 + x^4), 8 (-3 + x^8)}

In[6]:= FactorTerms[1 < 77 x^3 - 21 x + 35 < 2]
Out[6]= 1 < 7 (5 - 3 x + 11 x^3) < 2

In[7]:= f = 2 x^2 y z + 2 x^2 y + 4 x^2 z + 4 x^2 + 4 y^2 z^2 + 4 z y^2
        + 8 z^2 y + 2 z y - 6 y - 12 z - 12;
        FactorTerms[f, x]
Out[7]= 2 (2 + y + 2 z + y z) (-3 + x^2 + 2 y z)

In[8]:= FactorTerms[f, {x, y}]
Out[8]= 2 (2 + y) (1 + z) (-3 + x^2 + 2 y z)
```

## FactorTermsList
Lists the factors that `FactorTerms` would multiply together.
- `FactorTermsList[poly]` -- gives `{numerical_factor, residue}`.
- `FactorTermsList[poly, x]` -- gives
  `{numerical_factor, x_independent_factor, residue}`.
- `FactorTermsList[poly, {x_1, ..., x_n}]` -- gives a list whose first
  element is the overall numerical factor; the second is a factor that
  does not depend on any of the `x_i`; each subsequent element is a
  factor depending on progressively more of the `x_i`; and the final
  element is the residue.

**Features**:
- `Protected`.
- The product of the returned list always reproduces the input (after
  Together-normalisation), so `Apply[Times, FactorTermsList[poly]]` is a
  faithful round-trip.
- A power of a numeric constant to a non-constant exponent (`E^x`, `2^x`) is a
  generator like `a^x` or `Sin[x]`: `FactorTermsList[2 E^x + 4]` is
  `{2, 2 + E^x}` (it put the whole sum in the numerical-factor slot).
- Variables in the second argument that do not actually appear in `poly`
  are filtered out, so the output never contains spurious trailing `1`s.
- The numerical factor (v0.6066) is rational and signed: `FactorTermsList[-6 x^2 - 12 x y]` is `{-6, x^2 + 2 x y}`, `FactorTermsList[3/4 x + 3/2]` is `{3/4, 2 + x}` (the integer content of a denominator belongs to it: `FactorTermsList[(4 x + 4)/(6 y)]` is `{2/3, 1/y + x/y}`), and `FactorTermsList[0]` is `{1, 0}`.  A list argument is `General::poly`.  `Modulus -> p` reduces the coefficients first.
- **The numerical factor alone is one pass over the terms (2026-12-29).** For
  an expanded polynomial with rational coefficients and no variable in a
  denominator, `FactorTermsList[poly]` reads the factor as the gcd of the
  numerators over the lcm of the denominators and divides it out term by term.
  Before, a full Together, a content recursion over every variable and degree,
  and a multivariate exact division took 0.5 s on a 6700-leaf polynomial in
  six variables; this takes 0.014 s. Other inputs (a denominator, a complex
  coefficient, a fractional power, named variables) take the general path.

```mathematica
In[1]:= FactorTermsList[3 + 6 x + 3 x^2]
Out[1]= {3, 1 + 2 x + x^2}

In[2]:= FactorTermsList[14 x + 21 y + 35 x y + 63]
Out[2]= {7, 9 + 2 x + 5 x y + 3 y}

In[3]:= FactorTermsList[3 + 3 a + 6 a x + 6 x + 12 a x^2 + 12 x^2, x]
Out[3]= {3, 1 + a, 1 + 2 x + 4 x^2}

In[4]:= FactorTermsList[-6 y - 6 a y + 2 x^2 y + 2 a x^2 y + 4 a y^2
                        + 4 a^2 y^2, {x, y}]
Out[4]= {2, 1 + a, y, -3 + x^2 + 2 a y}

In[5]:= Times @@ FactorTermsList[14 x + 21 y + 35 x y + 63]
Out[5]= 7 (9 + 2 x + 5 x y + 3 y)
```

## PolynomialGCD

**Registered defaults.** `Modulus -> 0` and `Extension -> None`
(`Options[PolynomialGCD]`), spelled out or written with `:>`, are the plain
call, in `PolynomialGCD`, `PolynomialLCM`, `PolynomialQuotient`,
`PolynomialRemainder` and `PolynomialQuotientRemainder` (and `Modulus` in
`PolynomialExtendedGCD`, `Method`/`Modulus` in `Resultant`). `Modulus -> 0`
left the call unevaluated, and `PolynomialGCD[p, q, Modulus :> 0]` took the
rule for a third polynomial and answered `1`; `Modulus :> p` now means
`Modulus -> p`.

**Audit wave 6.** Symbolic-exponent powers are generators (`x^(2a) = (x^a)^2`): `PolynomialGCD[x^a - 1, x^(2a) - 1]` is `-1 + x^a`.

Of exact rational numbers: the gcd of the numerators over the lcm of the denominators
(`PolynomialGCD[3/2, 9/4]` is `3/4`).

Gives the greatest common divisor of the polynomials.
- `PolynomialGCD[poly1, poly2, ...]`
- `PolynomialGCD[poly1, poly2, ..., Extension -> alpha]`
- `PolynomialGCD[poly1, poly2, ..., Modulus -> p]`

**Features**:
- `Protected`, `Listable`.
- Handles univariate and multivariate polynomials.
- **FLINT engine** (`src/poly/ratfun_gcd.inc`, v0.6077): any number of arguments over Q[vars, kernels] share ONE FLINT context (the atoms Together uses: symbols, `Log`/inverse-trig kernels, inert heads, and `E^(k u)` as powers of one generator, so `PolynomialGCD[E^(2x) - 1, E^x - 1]` is `-1 + E^x`). Each argument is converted once, the gcd folds `fmpz_mpoly_gcd` (`fmpz_poly_gcd` for one dense variable) and stops at 1, and the content is the `fmpq` gcd of the contents. The answer is the expanded gcd times that content, built canonical and certified. `MATHILDA_POLYGCD_FLINT=off` restores the classical path.
- **`Modulus -> p`** (p prime): the monic gcd over GF(p) on `nmod_mpoly`, in any number of variables (formerly one variable only). A composite or symbolic modulus leaves the call unevaluated.
- `PolynomialGCD[0, 0]` is `0`.
- Treats algebraic numbers (like `I`) as independent variables or constants seamlessly during complex arithmetic evaluations.
- Pre-extracts common factors before falling back to a full primitive Euclidean algorithm computation.
- **Option `Extension -> alpha`** (Phase 0 of the Integrate plan): computes the GCD over `Q(alpha)` for `alpha` ∈ {`Sqrt[c]`, `c^(1/n)`, `I`} via lifting both inputs into the QAUPoly substrate (`src/poly/qaupoly.h`) and folding `qaupoly_gcd`. Extension support requires univariate inputs (after stripping the alpha-render symbol). Defaults `Extension -> None` and `Extension -> Automatic` work over the rationals and treat algebraic numbers as opaque variables. `Extension -> {alpha_1, ..., alpha_n}` (tower form) currently falls back to the no-extension path; tower-aware GCD is a Phase 0.5 follow-up.
- **Related algebraic atoms.** Coefficients may mix algebraic numbers that are tied by relations, such as a nested radical and its powers. With `q = Sqrt[3/4 - 1/Sqrt[2]]` and `d1 = 7 + 5 Sqrt[2] - 4 x q`, `PolynomialGCD[Expand[d1 (3 - Sqrt[2] x + q^3)], Expand[d1^2]]` is `-17/2 - 6 Sqrt[2] + x`, which is `d1` up to a unit. The same answer comes with or without `Extension -> Automatic`. After `Expand` such operands carry `q`, `q^3`, `(3/4 - 1/Sqrt[2])^2` and `Sqrt[2]` as separate atoms. When the product of the atoms' degrees exceeds the degree of the field they generate (here `q = 1/Sqrt[2] - 1/2`, so the field is `Q(Sqrt[2])`), the atoms are dependent. The gcd is then computed and certified over that number field, and the answer is written back in the caller's own radicals. Before v0.6505 this case returned `1`, a wrong answer (found via issue #133). Univariate inputs with one atom, or with independent atoms, keep their existing route. Known gap: `Together` on the large rational function in `tasks/polygcd_together_deficiencies/` (D2) still does not finish.

```mathematica
In[1]:= PolynomialGCD[(1+x)^2(2+x)(4+x), (1+x)(2+x)(3+x)]
Out[1]= (1+x) (2+x)

In[2]:= PolynomialGCD[x^2+4x+4, x^2+2x+1]
Out[2]= 1

In[3]:= PolynomialGCD[x^2-1, x^3-1, x^4-1, x^5-1, x^6-1, x^7-1]
Out[3]= -1 + x

In[4]:= PolynomialGCD[x^2 - 2, x - Sqrt[2], Extension -> Sqrt[2]]
Out[4]= -Sqrt[2] + x

In[5]:= PolynomialGCD[x^3 - 2, x - 2^(1/3), Extension -> 2^(1/3)]
Out[5]= -2^(1/3) + x
```

## PolynomialExtendedGCD
A non-integer `Modulus` is `::bmod`; a number as the variable is `::ivar`.

Gives the extended GCD of polynomials.
- `PolynomialExtendedGCD[poly1, poly2, x]`
- `PolynomialExtendedGCD[poly1, poly2, x, Modulus -> p]`

A List or other non-polynomial argument leaves the call unevaluated; under
`Modulus -> m` only a prime `m` is answered (a composite one has no Euclidean
algorithm).

**Features**:
- `Protected`.
- Returns `{d, {a, b}}` such that $a \cdot poly1 + b \cdot poly2 = d$.
- $d$ is the GCD, normalized to be monic.
- Efficiently handles termination when a constant remainder is reached.
- Optimized for cases where the divisor is a constant.

```mathematica
In[1]:= PolynomialExtendedGCD[2x^5-2x, (x^2-1)^2, x]
Out[1]= {-1 + x^2, {x/4, (-4 - 2 x^2)/4}}

In[2]:= PolynomialExtendedGCD[a (x+b)^2, (x+a)(x+b), x]
Out[2]= {b + x, {-(1/(a (a - b))), 1/(a - b)}}
```

## PolynomialLCM

**Audit wave 6.** Powers with a symbolic exponent are generators: `x^(2a)` is `(x^a)^2`, so `PolynomialLCM[x^a - 1, x^(2a) - 1]` is `-1 + x^(2 a)` and `PolynomialLCM[x^a, x^(2a)]` is `x^(2 a)` (`PolynomialGCD` likewise: `-1 + x^a`).

Gives the least common multiple of the polynomials.
- `PolynomialLCM[poly1, poly2, ...]`
- `PolynomialLCM[poly1, poly2, ..., Extension -> alpha]`
- `PolynomialLCM[poly1, poly2, ..., Modulus -> p]`

**Features**:
- `Protected`, `Listable`.
- Handles univariate and multivariate polynomials.
- **FLINT engine** (v0.6077), same context as `PolynomialGCD`. The shape is the classical fold's: L ← (L/g) aᵢ or L (aᵢ/g), whichever quotient has fewer terms (g including the rational content), kept as a product (`PolynomialLCM[2x + 2, 4x - 4]` is `(1 + x)(-4 + 4x)`). The running LCM is held as its shown factors and gcd(L, aᵢ) is taken factor by factor, so each gcd is the size of one argument rather than of the growing product.
- An argument `0` gives `0`.
- **Coefficients rational in a parameter** (v0.6101): when every other path declines and an argument has a symbolic denominator (`b/a + x^3`), the LCM is LCM(numerators)/GCD(denominators) after `Together` -- `PolynomialLCM[1, b/a + x^3]` is `b + a x^3`, `PolynomialLCM[x^2/a - 1/a, x/b - 1/b]` is `x^2 - 1`. Such calls stayed unevaluated before. A fractional power of a non-numeric base, or another opaque kernel, in a coefficient (v0.6106) is an indeterminate of its own, as in `PolynomialGCD` and `Factor`: each kernel is mapped to a fresh symbol, the LCM taken, and the kernel mapped back -- `PolynomialLCM[-3 + 2 Sqrt[c] w, w]` is `w (-3 + 2 Sqrt[c] w)`. `collect_variables` read `Sqrt[c]` as the variable `c`, and the call stayed unevaluated.
- **`Modulus -> p`** (p prime): the LCM over GF(p), each factor reduced to its residues. Before v0.6077 the option was multiplied into the answer as a factor.
- Treats algebraic numbers (like `I`) as independent variables or constants seamlessly during complex arithmetic evaluations.
- Preserves explicit factored forms where possible.
- **Option `Extension -> alpha`** computes the LCM over `Q(alpha)` via `lcm(a, b) = a*b / PolynomialGCD[a, b, Extension -> alpha]`, returning the monic, expanded form. Same scope and fallback as `PolynomialGCD`'s extension option.

```mathematica
In[1]:= PolynomialLCM[(1+x)^2(2+x)(4+x), (1+x)(2+x)(3+x)]
Out[1]= (1+x)^2 (2+x) (3+x) (4+x)

In[2]:= PolynomialLCM[x^4-4, x^4+4 x^2+4]
Out[2]= (-2+x^2) (4+4 x^2+x^4)

In[3]:= PolynomialLCM[x - Sqrt[2], x + Sqrt[2], Extension -> Sqrt[2]]
Out[3]= -2 + x^2
```

## PolynomialQuotient
Gives the quotient of $p$ and $q$, treated as polynomials in $x$, with any remainder dropped.
- `PolynomialQuotient[p, q, x]`
- `PolynomialQuotient[p, q, x, Extension -> alpha]` -- divide over $\mathbb{Q}(\alpha)$.

A dividend or divisor that is not a polynomial in the variable (`x^2.5`,
`Sqrt[x]`, a List) is `PolynomialQuotient::poly`, unevaluated.

**Several variables, rational leading coefficient** (issue #204). When `p` and
`q` are polynomials over Q in several variables and the leading coefficient of
`q` in `x` is a rational number, the division runs in FLINT (multivariate
division in lex order with `x` first, which is the univariate division in
`Q[others][x]`), here and in `PolynomialRemainder` /
`PolynomialQuotientRemainder`. Same quotient and remainder as before;
`PolynomialQuotient[x^3 d^2 + d^3 y + d^5 g^7 h, d, d]` takes 14 µs instead
of 0.13-0.24 ms. A symbolic leading coefficient keeps the classical division.

**Rational dividend** (as in the reference; issue #154). A dividend `p = N/Q`
that is a rational function of `x` with exact coefficients divides too, here
and in `PolynomialRemainder` / `PolynomialQuotientRemainder`: the remainder
is the residue `R = N Q^-1 mod q` (`deg R < deg q`) and the quotient is
`(p - R)/q`, a rational function with denominator `Q`, so `p == quotient q +
remainder` still holds. `PolynomialQuotient[(x^5 + 1)/x, x^2 + 1, x]` is
`(1 - x + x^3)/x` with remainder `1 - x`; `1/x + x^2` by `x + 1` is
`(1 - x + x^2)/x` with remainder 0. Coefficients may be symbolic or carry
radicals. When `Q` and `q` share a factor `g = s Q + t q`, the residue is
taken modulo `q/g`: `R = (N s mod q/g)/g` (`1/x` by `x` gives `{x^-2, 0}`). An
inexact coefficient is still `::poly`. Rubi divides `(d + e x)^m Pq` by a
quadratic with `m < 0` this way (rule 1.2.1.7).
Under `Modulus -> m` a divisor whose leading coefficient is not a unit modulo
`m` (`2 x + 1` modulo 4) leaves the call unevaluated.

**Features**:
- `Protected`.
- Default path uses polynomial long division over the field of rational functions in the coefficients.
- Option `Extension -> alpha` (default `None`) lifts $p, q$ into $\mathbb{Q}(\alpha)[x]$ and runs the Q($\alpha$)-aware long division (`qaupoly_divrem`). Recognised forms for $\alpha$: `Sqrt[c]`, `c^(1/n)`, and `I`. `Extension -> None` and `Extension -> Automatic` are accepted and currently behave as the default. The extension path requires univariate input (a single live polynomial variable other than the alpha generator); multivariate inputs fall through to the standard path.
- Threading Extension here keeps the polynomial arithmetic in the Q($\alpha$)[x] substrate and avoids the multivariate Q[$\alpha$, x] subresultant-PRS path that is exponentially slow on Sqrt[$\alpha$]-laden coefficients.
- **Algebraic-number coefficients over a rational leading coefficient.** When the divisor's leading coefficient is rational and every coefficient is a constant algebraic number (rationals, radicals, `I`, `Root` objects, also inside denominators -- no free parameter), each division step only combines like terms. Whether a coefficient is zero is decided exactly, in the number field the coefficients' atoms generate. The coefficients are no longer put over a common denominator with `Together` / `Cancel`: that cannot reduce a `Root` object by its minimal polynomial, and it multiplied the denominators out at every step. The answer keeps the input's form of each coefficient. The same applies to `PolynomialRemainder` and `PolynomialQuotientRemainder`. A degree-12 dividend with coefficients rational in `Root[-1 - 4 #1 + #1^3 &, 1]`, over a monic degree-6 divisor, took over 20 s and now takes about 20 ms. A free parameter keeps the `Together` / `Cancel` step.

```mathematica
In[1]:= PolynomialQuotient[x^4+2x+1, x^2+1, x]
Out[1]= -1 + x^2

In[2]:= PolynomialQuotient[x^2+2x+1, x^3, x]
Out[2]= 0

In[3]:= PolynomialQuotient[x^2+x+1, 2x+1, x]
Out[3]= 1/4 + x/2

In[4]:= PolynomialQuotient[x^2 - 2, x - Sqrt[2], x, Extension -> Sqrt[2]]
Out[4]= Sqrt[2] + x

In[5]:= PolynomialQuotient[x^3 - 2, x - 2^(1/3), x, Extension -> 2^(1/3)]
Out[5]= 2^(2/3) + 2^(1/3) x + x^2

In[6]:= PolynomialQuotient[x^2 + 1, x - I, x, Extension -> I]
Out[6]= I + x
```

## PolynomialRemainder
Gives the remainder from dividing $p$ by $q$, treated as polynomials in $x$.
- `PolynomialRemainder[p, q, x]`
- `PolynomialRemainder[p, q, x, Extension -> alpha]` -- compute the remainder over $\mathbb{Q}(\alpha)$.

**Features**:
- `Protected`.
- The degree of the result in $x$ is guaranteed to be smaller than the degree of $q$.
- If the dividend is a multiple of the divisor, then the remainder is zero.
- Option `Extension -> alpha`: see `PolynomialQuotient` for the recognised alpha forms and the fall-through rules.
- Algebraic-number coefficients over a rational leading coefficient (radicals, `I`, `Root` objects, also in denominators) skip the per-step `Together` / `Cancel` and are zero-tested exactly, as for `PolynomialQuotient`.
- **Dense route over Q** (v0.7001). When both polynomials are expanded, in
  the one symbol `x`, with Integer or Rational coefficients, and either has
  degree 16 or more, the division runs in FLINT `fmpq_poly_divrem`
  (`src/poly/poly_dense_q.c`). The same route serves `PolynomialQuotient` and
  `PolynomialQuotientRemainder`.
  - The quotient and remainder over Q[x] are unique, so only the speed changes.
    Results were byte-identical to the classical path on a 450-case corpus.
  - Reducing a degree-254 product mod `x^128 + 1` went from 1.13 s to 0.35 ms.
  - Anything else takes the classical path: another symbol, a radical or
    inexact coefficient, or a term that is not c·x^k.

```mathematica
In[1]:= PolynomialRemainder[x^4+2x+1, x^2+1, x]
Out[1]= 2 + 2 x

In[2]:= PolynomialRemainder[x^3, a x+b, x]
Out[2]= -(b^3/a^3)

In[3]:= PolynomialRemainder[x^2 - 2, x - Sqrt[2], x, Extension -> Sqrt[2]]
Out[3]= 0

In[4]:= PolynomialRemainder[x^2 - 3, x - Sqrt[2], x, Extension -> Sqrt[2]]
Out[4]= -1
```

## PolynomialQ
Tests whether an expression is a polynomial in one or more variables.
- `PolynomialQ[expr, var]`: Yields `True` if `expr` is a polynomial in `var`.
- `PolynomialQ[expr, {var1, var2, ...}]`: Tests whether `expr` is a polynomial in the set of variables.

A power with a positive BigInt exponent (`x^(10^20)`) is a monomial, and a
compound variable occurs only as a whole subexpression: `x[2]` is free of
`x[1]`, `Cos[x]` of `Sin[x]` (`PolynomialQ[Cos[x] + Sin[x]^2, Sin[x]]` is
`True`).

A power variable `b^k` takes `b^(q k)` as its `q`-th power (issue #153, as in
the reference): `PolynomialQ[e + g x^2 + i x^4 + k x^6, x^2]` and
`PolynomialQ[x^(2 n) + x^n, x^n]` are `True`; `PolynomialQ[x^3, x^2]` and
`PolynomialQ[x, x^2]` are `False`.

**Features**:
- `Protected`.
- Variables can be symbols or compound expressions.
- Constants (expressions free of the specified variables) are polynomials of degree 0.
- `Power[base, exp]` is a polynomial if `exp` is a non-negative integer and `base` is a polynomial.

**`` Internal`RationalFunctionQ ``** (v0.6139). `` Internal`RationalFunctionQ[expr, vars] `` is `True` when `expr` is a rational function of `vars` (one variable or a list). That means it is built from `Plus`, `Times` and integer powers of the variables and of subexpressions free of them. `Sin[x]` is a coefficient for `D`; `Sqrt[D]`, `D^2.5`, `2^D`, `f[D]`, a list or an equation are not rational in `D`. A variable may be compound. Called with one argument it gives `::argr` and stays unevaluated. FeynCalc's `PaVeLimitTo4` checks its `D`-dependent prefactors with it.

```mathematica
In[1]:= PolynomialQ[x^3 - 2x/y + 3x z, x]
Out[1]= True

In[2]:= PolynomialQ[x^3 - 2x/y + 3x z, y]
Out[2]= False

In[3]:= PolynomialQ[x^2 + a x y^2 - b Sin[c], {x, y}]
Out[3]= True

In[4]:= PolynomialQ[f[a] + f[a]^2, f[a]]
Out[4]= True
```

## PolynomialMod
Gives the polynomial reduced modulo `m`.
- `PolynomialMod[poly, m]`
- `PolynomialMod[poly, {m1, m2, ...}]`

**Features**:
- `Protected` only, not `Listable`: a List second argument is a set of moduli,
  each reduced by in turn, so threading over it would change the answer. A List,
  equation, inequality or logical combination as the first argument is threaded
  over explicitly (`PolynomialMod[{x^2, x^3}, x - 1]` is `{1, 1}`).
- Reduces a polynomial modulo an integer, another polynomial, or a list of integers/polynomials.
- A polynomial modulus is reduced by without dividing: a step subtracts
  `q x^k m` with `q` the integer part (toward zero) of the term's coefficient
  over the leading coefficient of `m` (or the exact quotient when it needs no
  new denominator), so `PolynomialMod[x^3, 2x - 1]` is `x^3`,
  `PolynomialMod[2x^2 + 1, 2x + 1]` is `1 - x` and
  `PolynomialMod[3x^3 + 21x^2 - 7x + 55, 2x^2 - 7]` is `125 + x^2 + x^3` (they
  were `1/8`, `3/2` and `257/2 + 7/2 x`, the remainders over Q).
- The integer modulus may be a bignum: `PolynomialMod[10^25 x + 3, 10^20 + 3]`
  is `3 + 99999999999999700003 x` (a bignum modulus used to be ignored).
- Rational coefficients reduce through the modular inverse, including each
  part of a Gaussian coefficient: `PolynomialMod[3/2 + 3 I, 5]` is `4 + 3 I`.
- Always gives a result with minimal degree and leading coefficients.

```mathematica
In[1]:= PolynomialMod[3x^2+2x+1,2]
Out[1]= 1 + x^2

In[2]:= PolynomialMod[3x^2+2x+1,x^2+1]
Out[2]= -2 + 2 x

In[3]:= PolynomialMod[35x^3+21x^2 y^2-17x y^3+55z-123,19]
Out[3]= 10 + 2 x y^3 + 16 x^3 + 2 x^2 y^2 + 17 z

In[4]:= PolynomialMod[3x^3+21x^2 y^2-7x y^3+55,{2x^2-7,x y-3, 9}]
Out[4]= 1 + 7 x + x^3 + 4 y^2
```

## Resultant
Computes the resultant of two polynomials.
- `Resultant[poly1, poly2, var]`

`Resultant[0, q, x]` is `0` (also for `q = 0`). Options: `Modulus -> m`
reduces the resultant modulo `m`; `Options[Resultant]` is
`{Method -> Automatic, Modulus -> 0}`.

**Features**:
- `Protected`, `Listable`.
- Computes the resultant of polynomials `poly1` and `poly2` with respect to the variable `var`.
- The resultant is independent of common roots and vanishes exactly when the polynomials have roots in common.
- Default algorithm is Bronstein's subresultant PRS (Symbolic Integration I, p.24): a linear chain of pseudo-remainders with scalar exact divisions in the coefficient ring, avoiding the (n+m)x(n+m) Sylvester matrix construction and its O(n^3) Bareiss reduction.  For Z/Q coefficients this is materially faster than the matrix path, and on inputs with symbolic coefficients it sidesteps the O(n!) Laplace expansion that the matrix path falls back to when Bareiss exact-division certification fails.
- Inputs containing algebraic-number coefficients (e.g. `Sqrt[N]`, cube roots — any `Power[X, Rational[a,b]]` with `b > 1`) are routed to the Sylvester+Det path instead, because the subresultant chain bloats geometrically when `Power[base, k/m]` forms can't be combined with their `Times[base^q, Sqrt[base]]` equivalents by `Plus` alone.
- A size-budget guard inside the subresultant path falls back to Sylvester+Det for any pathological input where chain elements exceed ~30x the input leaf-count.
- Automatically preserves multiplicativity (e.g., $Res(A \cdot B, Q) = Res(A, Q) Res(B, Q)$ and $Res(A^k, Q) = Res(A, Q)^k$).
- The result is a polynomial in the remaining symbols. Since v0.6568, a fallback result that comes back as an uncancelled fraction is cancelled to that polynomial. This happened with Gaussian-rational coefficients, where it read as a sum of terms over `32 + 64 x + 32 x^2`.
- **FLINT acceleration** (when built with FLINT): plain rational inputs are computed via `fmpq_mpoly_resultant`, which avoids the subresultant PRS coefficient growth on higher-degree / multivariate inputs. FLINT's convention matches the classical output exactly; inputs with algebraic-number or otherwise non-rational coefficients fall through to the paths above. The same kernel is exposed directly as `` FLINT`Resultant `` (see the FLINT` context section).

```mathematica
In[1]:= Resultant[x^2 - 2x + 7, x^3 - x + 5, x]
Out[1]= 265

In[2]:= Resultant[x^3 - 5x^2 - 7x + 14, x^3 - 8x^2 + 9x + 58, x]
Out[2]= 0
```

## Discriminant
`Discriminant[p, x, Modulus -> n]` is the discriminant over the integers mod n.

Computes the discriminant of the polynomial with respect to the variable.
- `Discriminant[poly, var]`

**Features**:
- `Protected`, `Listable`.
- Computes the discriminant of polynomial `poly` with respect to `var`.
- The discriminant is zero if and only if the polynomial has multiple roots.
- Derived symbolically utilizing the formula $D = \frac{(-1)^{n(n-1)/2}}{a_n} Resultant(P, P', var)$.

```mathematica
In[1]:= Discriminant[a x^2 + b x + c, x]
Out[1]= b^2 - 4 a c

In[2]:= Discriminant[5 x^4 - 3 x + 9, x]
Out[2]= 23273325

In[3]:= Discriminant[(x-1)(x-2)(x-3), x]
Out[3]= 4

In[4]:= Discriminant[(x-1)(x-2)(x-1), x]
Out[4]= 0
```

## HornerForm
A non-polynomial is `HornerForm::poly`, said once.

Puts a polynomial or rational function into Horner form.
- `HornerForm[poly]`
- `HornerForm[poly, vars]`
- `HornerForm[poly1/poly2, vars1, vars2]`

`HornerForm::poly` goes through the message funnel (`Quiet` silences it,
`Check` sees it).

## GroebnerBasis

**Audit wave 6.** Gaussian-rational coefficients: the basis is computed over `Q[vars, t]` with `t^2 + 1` adjoined (t least), mapped back with `t -> I`, made monic and inter-reduced over Q(i). `GroebnerBasis[{x^2 + 1, x - I}, x]` is `{-I + x}` and `GroebnerBasis[{x^2 - I, x}, x]` is `{1}`. Only the plain two-argument (lexicographic) form.

Computes a Gröbner basis for the ideal generated by a list of polynomials.
- `GroebnerBasis[{p1, p2, ...}, {x1, x2, ...}]`
- `GroebnerBasis[{p1, p2, ...}, {x1, x2, ...}, {y1, y2, ...}]` — eliminates
  the `yi`.

**Features**:
- `Protected`.
- **Generalised atoms** (v0.6132). Any maximal subexpression that is not a
  polynomial operation (not `Plus`, `Times` or an integer `Power`) and not a
  numeric quantity is an indeterminate of its own, whether a variable or a
  coefficient: `GroebnerBasis[{m^2 x[1]^2, 2 m^2 x[1]}, {x[1]}]` is `{m^2 x[1]}`,
  coefficients like `SPD[p, p]` are parameters, and `Sin[x]` is an indeterminate
  (`GroebnerBasis[{Sin[x] + x, x^2 - 1}, {x}]` is `{-1 + Sin[x]^2, x + Sin[x]}`),
  all as in the reference. Each atom is replaced by a fresh symbol for the
  computation and restored afterwards.
- Computes the *reduced* Gröbner basis under the requested monomial order
  via Buchberger's algorithm.  Each basis polynomial is returned in
  primitive-over-Z form with positive leading coefficient and the basis is
  sorted ascending by leading monomial.
- **FLINT engine** (`src/poly/gb_flint.c`, v0.6078) for `Lexicographic`,
  `DegreeLexicographic` and `DegreeReverseLexicographic`, over Q and under
  `Modulus -> p`: polynomials are `fmpz_mpoly` (kept primitive) or
  `nmod_mpoly` (kept monic); pairs are chosen by the sugar strategy and
  pruned by the Gebauer–Möller criteria; every S-polynomial gets its full
  normal form by the shortest applicable reducer (over Z fraction-free,
  the joint content divided out after every scaling step; over GF(p) one
  heap division), every basis element remaining a reducer.  It is also
  the engine behind `Eliminate`, `Solve`'s and `NSolve`'s polynomial
  systems and `Method -> "GroebnerWalk"` targets it has.  Elimination
  block orders and general weight matrices keep the classical engines.
  `MATHILDA_GB_FLINT=off` restores them.
- **F4 over GF(p)** (`src/poly/gb_f4.c`): every GF(p) basis -- `Modulus -> p`
  and the per-prime bases of the modular routes below -- comes from
  Faugère's F4: normal-strategy selection under the Gebauer–Möller
  criteria, symbolic preprocessing over a monomial hash table, the matrix
  reduced against the reducer rows and the S-rows reduced before, then a
  heap interreduction to the reduced basis.  `MATHILDA_GB_F4=off` restores
  Buchberger.  Since v0.6968:
  - the monomial table (`src/poly/gb_mons.h`) hashes linearly (a product's
    hash is one addition) and carries a 64-bit divisibility mask with up to
    eight exponent thresholds per variable, so a non-divisor is rejected by
    one instruction; each monomial remembers its reducer, so a later round
    scans only the elements added since;
  - the matrix (`src/poly/gb_f4_internal.h`, shared with F5) is split
    Faugère–Lachartre style -- pivot columns first, then the rest -- with
    32-bit column indices and, below 2^32, 32-bit coefficients; each column
    is reduced by a precomputed inverse, not a division, and the inner loop
    is unrolled;
  - the new rows of a round are put in **reduced** row echelon form before
    they join the basis, as msolve does: unreduced, their tails held the
    leading terms of the rows found after them, and the longer elements
    pulled more reducer rows into later rounds (katsura-9: 41k rows, now
    27k against msolve's 26k);
  - each round's S-rows are reduced by the known pivots on worker threads
    (v0.6973; the `mp_parallel_for` pool, `MATHILDA_MP_THREADS`) and the
    remainders echelonised serially in their order, so the elements and
    their order do not depend on the number of threads; a round inside the
    multimodular driver's per-prime workers stays serial
    (`MATHILDA_GB_THREADS=off` keeps every round serial); for p < 2^31 the
    D rows go through a dense kernel (v0.6974, `src/poly/gb_dense.c`): 32-bit
    residues, 64-bit lazy sums in [0, p^2), AVX2 when the CPU has it (chosen
    at run time), the scalar loop otherwise -- the same residues either way;
  - for a prime past 2^63 a 128-bit lazy sum can no longer absorb a product
    (one nears 2^128), so each is reduced at once (no user input reached
    that range: the multimodular primes are below 2^62 and `Modulus` stopped at
    2^31).
- **Pair updates and sparse rows** (v0.7485): F4's Gebauer–Möller update
  builds each candidate pair from leading monomials unpacked once per
  element, ORs the two masks for the lcm's, tests the chain criterion against
  the surviving candidates only, and does not form a candidate whose leading
  monomials are coprime unless that element's leading monomial divides
  another active one (it could neither kill another candidate nor share an
  lcm). A very sparse F4 matrix (reducer rows averaging under 1/64 of the
  columns: brent, sat, colour) reduces each S-row through a min-heap of the
  columns it touches instead of scanning its span; a row that fills in goes
  back to the dense scan (`MATHILDA_GB_SPARSE_RED=off` keeps the scan). F5
  hands its signature basis to the final interreduction in its own monomial
  table (`gb_f4_reduce_table`) instead of writing it out as `nmod_mpoly` and
  re-interning it, keeps its syzygy masks and leading-monomial masks in
  contiguous arrays, and moves the syzygy that killed a candidate to the
  front. The exact engine's update (`gf_update`) uses the same
  survivors-only chain test, and stops at a nonzero constant. The bases are
  unchanged. Since v0.7488: above 24 variables F4's update runs every test
  on the leading monomials' supports (`f4_update_sparse`;
  `MATHILDA_GB_SPARSE_UPDATE_NV` moves the threshold), the exact engine
  keeps its pairs in a heap (popping was a scan of every pair), does not
  form coprime candidates either, and filters its reducer search by masks.
  Since v0.7489: mod 2 a round goes to the bit rows of G3.6 only when its
  reducer rows average at least 1/256 of the columns; a sparser matrix
  (sr-n, AES: about 60 entries over 92,000 columns) runs the sparse rows,
  where a bit row would cost ncols/64 words per update.
- **GF(p) output in machine words** (v0.7544): a basis under `Modulus` that
  goes straight to the canonical output (no elimination variables, no
  parameters, plain symbols) leaves the engine as one `GBWordBasis`
  (exponent rows and word coefficients, three allocations for the whole
  basis) instead of one `GBPoly` per element with an `mpq_t` per term, and
  the `Expr` is built from it directly; when the basis has at least p terms
  (p ≤ 2^20) every coefficient value is one shared `Integer` node. The
  output is the same expression (`MATHILDA_GB_WORD_OUT=off` keeps the
  `GBPoly` path for A/B).
- **F5's S-pair candidates** (v0.7545): a candidate whose first element has
  a smaller index loses the signature comparison by position, so only the
  other multiple is formed; the syzygy criterion tests the raw exponent
  vector against the table's packed entries, and the candidate is packed and
  hashed only when it survives (99 % die there); its divisibility mask comes
  from a lookup table (one per variable, no branch per threshold). Over Q,
  the rational reconstruction of a lifted element runs from its last term
  back, where the largest coefficients are, so an element not yet
  reconstructible fails at once. The bases are unchanged.
- **Output** (v0.6968): when `Plus`, `Times` and `Power` carry no user rules
  and every variable is a plain symbol, the basis is built in canonical form
  (the evaluator's own orderless sort) and stamped as evaluated, instead of
  being re-evaluated: for noon-7 mod p the re-evaluation of its 71k terms
  cost more than the Gröbner computation.  The GF(p) route also hands the
  rational generators to the FLINT engine directly (no GF(p)-polynomial
  round trip through `mpq`).
- **Over Q: certified multi-modular routes.**  The fraction-free run pays
  for coefficient growth in every intermediate polynomial; the modular
  routes compute the basis modulo word-size primes (batches on worker
  threads), combine the images by CRT and rational reconstruction (an
  unlucky prime -- different leading monomials -- is dropped; two primes
  agreeing against the reference replace it), and **certify** the candidate
  G exactly, never probabilistically:
  (a) every Gebauer–Möller S-pair and (b) every input reduces to 0 by G over
  Z, and (c) in a degree order, the Hilbert series of LT(G) equals that of
  the homogenised system modulo p (an upper bound on the Hilbert function of
  the ideal), so ⟨F⟩ = ⟨G⟩.  When the homogenised system has components at
  infinity (cyclic-n, noon-n) the leading monomials come instead from a
  certified basis of the homogenised ideal.  In Lex, (c) is replaced by
  membership of every element in the ideal, tested against the certified DRL
  basis; zero-dimensional ideals get their Lex image per prime by FGLM from
  the F4 DRL basis, positive-dimensional ones by F4 in Lex.  A small system
  is first tried directly under a work budget.  The result is the reduced
  basis the fraction-free engine would return.  `MATHILDA_GB_MODULAR_OFF=1`
  disables the routes.  cyclic-7 DRL over Q: 6.8 s (beyond 120 s before);
  katsura-8 DRL: 2.9 s.
- **Lex over Q in shape position** (the generic zero-dimensional case: the
  basis is h(w), x_i - g_i(w)): h and the rational univariate representation
  q_i = g_i h' mod h are lifted instead of the g_i, which are D times larger
  (1303 bits instead of 15997 on four quadrics with 6-digit coefficients);
  g_i = q_i / h' mod h follows from cheap modular images, each checked
  exactly.  Certified by the coprime leading monomials, an integer
  divisibility test for the inputs, and dim Q[X]/⟨F⟩ ≤ D from the Hilbert
  function of the homogenised system mod p.  `MATHILDA_GB_SHAPE_OFF=1`
  disables it.
- **Lex over Q, zero-dimensional ideals: DRL then FGLM.**  The DRL basis
  is computed first; the multiplication matrices of the quotient (dimension
  D ≤ 600) are built exactly; FGLM runs modulo 62-bit primes (a prime with
  a different staircase is dropped as unlucky); the coefficients are
  combined by CRT and rationally reconstructed until two reconstructions
  agree, and the result is **certified exactly** — every element reduces
  to 0 by the DRL basis and the leading monomials leave exactly D standard
  monomials, so LT(I) = ⟨LM(G)⟩.  Positive-dimensional ideals run Lex
  directly.  `MATHILDA_GB_FGLM_OFF=1` disables the conversion.
- **Sparse FGLM mod p in shape position** (G3.7): every FGLM from a DRL
  basis mod p (Lex under `Modulus`, the per-prime images of the Lex routes
  over Q, `Solve`/`Eliminate` through them) first tries the Faugère–Mou
  shape-position algorithm: h is the minimal polynomial of the sequence
  r · T^j 1 (Berlekamp–Massey on 2D terms, T the multiplication by the last
  variable, mostly shifts), and g_i = N_i / N_0 mod h from the same
  sequence.  It is taken only when that minimal polynomial has degree D,
  which proves shape position, so the basis is the one the dense FGLM
  returns; anything else (not shape position, an unlucky vector over a small
  field) runs the dense FGLM, whose matrix products now also use the sparse
  matrices.  katsura-7 and eco-8 Lex mod 65521 ×2.8.
  `MATHILDA_GB_SPARSEFGLM=off` disables the shape path.
- Polynomial *equations* (`Equal[a, b]`) are accepted in place of
  polynomials; each is rewritten as `a - b` and `Expand`ed before
  conversion.
- The single-variable shorthand `GroebnerBasis[polys, x]` is accepted as
  a synonym for `GroebnerBasis[polys, {x}]`.
- **Parameters**: any free symbol that appears in the polynomials but is
  not in the explicit `vars`, the elimination block, or the
  `ParameterVariables` list — and is not a known mathematical constant
  (`Pi`, `E`, `EulerGamma`, `Catalan`, `Degree`, `Infinity`, `True`,
  `False`, ...) — is automatically promoted to a parameter and appended
  to the joint variable array in last-priority lex position.  This is
  the conventional "Gröbner basis over `Z[params][main_vars]`" form;
  consistency constraints on the parameter values themselves (purely-
  parameter polynomials) are kept in the output.
- **Cooperative abort**: the engines poll the deadline
  (`tc_deadline_passed`) once per S-pair and inside long reductions, so
  `TimeConstrained[GroebnerBasis[...], t]` returns `$Aborted` when the
  budget expires.  On a timeout every engine frees its state and returns;
  no later, slower route is tried, and the timeout is recorded with
  `tc_note_deadline` (v0.6972), which never takes TimeConstrained's
  backstop jump, so an aborted call holds no memory.
- **Methods** (v0.6463):
  - `Automatic` runs, for every basis over GF(p) in a degree order
    (`Modulus -> p`, and each prime of the multi-modular routes over Q, whose
    bases are combined by CRT and rational reconstruction and then
    certified), the **hybrid** of v0.6969 (`gb_f5_nmod_hybrid`): the matrix
    F5 index by index while every row is regular and no batch is cut short
    (a regular sequence: katsura-n, eco-n, noon-n), and at the first index
    where either fails F4, seeded with the finished indices -- a Gröbner
    basis of the inputs before it, whose own S-pairs are not formed
    (`gb_f4_nmod_seeded`).  Lex runs F4, and so does a system with more
    nonzero inputs than variables, which is never a regular sequence: the
    position-over-term order finishes the basis of each prefix of the inputs
    at that prefix's own, higher, degree of regularity, and the later
    equations that bring the degree down come too late (boolean MQ mod 2
    with the field equations last: mq20 took 121–172 s, now 1.05 s).
    `MATHILDA_GB_HYBRID=off` gives F4 alone. Elsewhere it uses Buchberger's algorithm with the
    Gebauer–Möller criteria: a small system over Q runs it directly under a
    work budget, and so do elimination orders and weight matrices.
  - `"F4"` skips that direct run, so every Q basis comes from F4 at each
    prime. If F4 produced no basis at all, which happens for an order,
    coefficient domain or form it does not cover
    (`CoefficientDomain -> Integers`, `MonomialOrder -> EliminationOrder`,
    ...; the three-argument elimination form is covered), the Buchberger basis is returned
    with a `GroebnerBasis::f4na` note.
  - `"F5"` (v0.6967) is `"F4"` with the signature-based F5 as the engine at
    every prime instead of F4 (`src/poly/gb_f5.c`). It is the rewrite-basis
    form of F5: position-over-term signatures, the principal
    syzygies as the syzygy criterion, and the add-order rewrite criterion. No
    S-pair of a regular sequence (katsura-n, eco-n, noon-n, a generic dense
    system) is reduced to zero, which is the work F4 spends on its zero rows.
    Since v0.6969 it is the **matrix** F5 in a degree order: one matrix per
    input index and signature degree, the S-pairs and reducer rows (for each
    column the divisor multiple of smallest signature, when that is below
    the batch's largest) eliminated in increasing signature, so a row is
    reduced only by rows of smaller signature; the results are added in
    signature order, and when a reduction dropped the degree and an added
    element creates an S-pair of smaller signature than a result not yet
    added, the rest of the batch is queued again (`f5_batch`).  Lex keeps
    the polynomial-at-a-time loop (`MATHILDA_GB_F5_SEQ` forces it); F5C
    interreduction between indices is opt-in (`MATHILDA_GB_F5C`), being
    slower on every family measured.
    Over Q the per-prime bases are lifted and certified exactly as for F4, so
    the certificate does not depend on the engine. A form it does not cover
    gets the Buchberger basis with a `GroebnerBasis::f5na` note. The basis is
    the same reduced basis as every other method's. The plan, with targets
    and the open phases (matrix F5), is in `docs/notes/f5_plan.md`.
  - `"Buchberger"` switches F4 off for the call. The basis is the same; only
    the engine differs, which is useful for A/B comparison.
  - `"GroebnerWalk"` converts a degree-reverse-lexicographic basis along the
    Gröbner fan to a target weight-matrix order. For Lexicographic,
    DegreeReverseLexicographic and DegreeLexicographic the target order is
    computed directly (sugar keeps Lex tractable), so there it gives exactly
    what `Automatic` gives.
- **Unproven lift over Q** (`Method -> {method, "Certify" -> False}`): the
  method name is optional (`Method -> {"Certify" -> False}` is `Automatic`),
  and any method takes the sub-option. The default, `"Certify" -> True`, is
  the certified basis described above. With `False`, every multi-modular
  route over Q accepts the lifted basis **without the exact proof**:
  - **Grevlex / DegLex.** A candidate from CRT and rational reconstruction
    is accepted once it reproduces the image of one more prime, a prime it
    was not built from, and every input polynomial reduces to 0 by it over
    Q. That reduction is the one check kept. It catches the usual
    bad-prime failure, a basis lifted from images of the wrong ideal.
    Certificate (a), every S-pair reduced to 0 over Z, is not run, and
    neither is (c), the Hilbert-series comparison with a homogenised image.
    The homogenised route taken when (c) fails is skipped too. A
    reconstruction is tried at every prime instead of at geometric
    checkpoints, and image batches are no larger than the worker count, so
    no image is computed after the one that settles the lift.
  - **Lex.** The analogous steps are skipped. The shape route drops (c),
    the homogenised staircase count, and keeps its input check (b). The
    general route lifts the DRL basis unproven and then the Lex basis with
    (b) alone, without (c') (membership in the certified DRL ideal) or
    (c''). The shape route's remaining cost is building the output: the
    quotients `x_i = q_i / h'` modulo `h`, which carry their own exact
    check. On katsura-n Lex that cost dominates, so the unproven mode
    saves little there.

  Unlucky primes are handled as in the certified route. A prime whose
  leading-monomial set differs from the reference's is discarded, and two
  primes that agree with each other replace the reference.

  **The images over Q, DRL and DegLex (G3.4).** Both modes, certified and
  unproven, compute their GF(p) images the same way:
  - The first two images come from the `Automatic` engine at 62-bit
    primes, and a reconstruction is tried. When every element already has
    one with at least 16 bits of slack, one more image settles the lift.
  - Otherwise the next image runs F4 and records a **trace**: the rows of
    every matrix (with their columns already computed), which S-rows reduce
    to zero, the column each surviving row leads in, each new element's
    support, and the steps of the final interreduction. Every later image
    **replays** it at a prime below 2^31. A replay has no pair selection, no
    symbolic preprocessing, no monomial products and no zero rows. It checks
    every prediction: each surviving row must lead in its column, and each
    input, new element and output element must stay in its learned support.
    A replay that misses is recomputed from scratch; after two misses the
    trace is learned again.
  - A replay reproduces the learning prime's leading monomials, so an
    unlucky learning prime would not show in the replays. The trace is
    therefore trusted only after a second prime computed from scratch has
    confirmed its leading monomials. If an unconfirmed trace meets other
    leading monomials, or the reference is replaced, the trace is dropped
    and learned again.
  - Reconstruction is element by element. An element whose reconstruction
    has met a prime it was not built from is not merged or reconstructed
    again. Before an element is attempted, a sample of its coefficients is
    reconstructed: the terms where its last attempts failed, and eight
    spread over the element. Each element is still checked against a prime
    its reconstruction did not use, as the whole candidate was before.
  - With the unproven mode the budgeted direct run over Q is not tried
    first: without the certificate's fixed costs, the lift is cheaper on
    every small benchmark case.
  - `Method -> "F5"` and `"Buchberger"` keep their own engines at 62-bit
    primes. `MATHILDA_GB_TRACE=off` turns the trace off,
    `MATHILDA_GB_QPRIME_BITS=62` keeps 62-bit replays, and
    `MATHILDA_GB_DIRECT=on|off` forces the direct run either way.
    `MATHILDA_GB_TRACE_MB` caps a trace (default 1024 MB).

  **Failure model.** The basis is correct with high probability but is
  **not proven**. In principle a wrong basis can be returned: a basis of a
  larger ideal that contains every input, or coefficients that agree with
  the true ones modulo every prime used. Either needs a coincidence modulo a
  prime of 31 bits or more. A failed input check never returns a basis; it starts more
  primes instead. The third failure in a route withdraws the request for
  the rest of the call, and the certified route computes the basis.
  Over GF(p) (`Modulus -> p`) the option is accepted and does nothing,
  because that basis is already exact. Routes that are not multi-modular,
  such as the direct fraction-free run for small systems and
  `CoefficientDomain -> Integers`, are exact anyway.

  **Scope.** The request covers the one call that asked for it. It is
  recorded with the evaluator's builtin depth of that call and honoured only
  at that depth, so Solve, Reduce, Eliminate, CAD and the other internal
  callers never inherit it. This holds when they run after the call, and
  also when a nested evaluation reaches them inside it. A nested
  `GroebnerBasis` call without the option is certified. The state is
  restored when the call returns, and the TimeConstrained unwind restores
  it after an abort. `Eliminate` takes the same `Method` value and honours
  it for its own basis.

  Benchmark 272 at one thread, Q, certified against unproven:
  - katsura-9 grevlex goes from 93 s to 3.9 s, reimer-6 from 89 s to
    0.57 s, and eco-11 from 265 s to 4.2 s.
  - cyclic-8, katsura-10/11 and eco-12, which time out certified, now
    finish.
  - The geometric mean of certified/unproven is 12.3 in grevlex and 2.2 in
    Lex. Against grobx's default probabilistic mode, grevlex is now 4.8×
    behind (it was 53× certified) and Lex 1.5×.
  - Every unproven basis equals the certified one.

  The per-case table is in `benchmarks/272-groebner-sympy-thread/README.md`.
- **Performance note**: a positive-dimensional Lex basis can still suffer
  coefficient growth; `MonomialOrder -> DegreeReverseLexicographic` is then
  usually far faster.  `Method -> "GroebnerWalk"` converts a grevlex basis
  along the Gröbner fan for the orders the FLINT engine lacks.

**Options**:

| Option               | Default          | Supported                                           |
| -------------------- | ---------------- | --------------------------------------------------- |
| `MonomialOrder`      | `Lexicographic`  | `Lexicographic`, `DegreeLexicographic`, `DegreeReverseLexicographic`, `EliminationOrder`, or an integer **weight matrix** `{{...}, ...}` (one column per variable) defining a custom term order. The `Negative*` orders are not well-founded (global) term orders, so they fall back to `Lexicographic` with a note. |
| `CoefficientDomain`  | `Automatic` (`Rationals`; `InexactNumbers` for approximate input) | `Rationals`, `Automatic`, `Integers` (strong Gröbner basis over Z), `RationalFunctions` (basis over the field Q(params)), `Polynomials[x, ...]` (named symbols become coefficient-ring parameters), `InexactNumbers[p]` (monic basis with `p`-digit real coefficients) |
| `Method`             | `Automatic`      | `Automatic`, `"F4"`, `"F5"`, `"Buchberger"`, `"GroebnerWalk"` (v0.6463; `"F5"` v0.6967), each optionally as `{method, "Certify" -> True \| False}`. `"Certify" -> False` gives the unproven lift over Q. See the **Methods** list and **Unproven lift over Q** above the table. |
| `Sort`               | `False`          | `True` reverses the main-variable list before the basis is computed (matching the reference's empirical behaviour). |
| `ParameterVariables` | (unset)          | Symbol or list of symbols treated as coefficient-ring parameters; with no positional `vars` argument the main-variable list is auto-derived from the polynomials. |
| `Modulus`            | `0`              | `Modulus -> p` with a **prime** `p` below 2^64 computes the basis over `GF(p)` (the FLINT engines; `gbmod.c` below 2^31 without FLINT), in `Lexicographic`, `DegreeLexicographic` or `DegreeReverseLexicographic`, also for the elimination form and with parameters (both plain Lex). `-p` means `p` and `0` the rationals, as for `Factor`. Since v0.6971 nothing else returns a basis: a non-prime value is `GroebnerBasis::modp`, a prime past 2^64 `::modbig`, a coefficient whose denominator `p` divides `::nmod` (1/p does not exist in GF(p)), `RationalFunctions` with parameters or `InexactNumbers` `::modnimpl`, a weight matrix `::modord`; each leaves the call unevaluated. They used to return the basis over Q. |

A **weight-matrix** `MonomialOrder` must be a rectangular list of integer
rows with exactly one column per main variable, and must define a valid
term order: full column rank (so distinct monomials never tie) and a
positive first non-zero entry in every column (so each variable exceeds
1, making the order well-founded).  Matrices that fail either condition,
or that are used together with elimination/parameter variables, emit
`GroebnerBasis::nimpl` and fall back to `Lexicographic`.

Settings outside this table emit a `GroebnerBasis::nimpl` diagnostic to
`stderr` and fall back to the default.

The engines hold exponents up to 2^31 − 1 (`GB_EXP_MAX`). When an input
exponent, or an exponent of the basis, would pass that bound, the call
stays unevaluated with `GroebnerBasis::expbig` (`Eliminate::expbig` for
`Eliminate`). For example, the Lex basis of three trinomials of degree
below 4·10^4 can have an exponent near 3·10^9. Until v0.70XX such calls
segfaulted. A big-integer exponent (`x^(10^30)`) is instead treated as an
opaque indeterminate.  `MonomialOrder ->
DegreeLexicographic` and the other named orders are built from a shared
named-order weight matrix (`gb_build_order_matrix` in `src/poly/groebner.c`,
also used by `PolynomialReduce` and the `CoefficientRules` / `MonomialList`
family), so a named order and its explicit weight-matrix spelling return
the identical basis.

`CoefficientDomain -> Integers` computes a strong Gröbner basis over the
ring Z (any parameter symbol is treated as an ordinary variable of the
polynomial ring Z[vars]).  Because the leading coefficients are not units,
the strong basis generally carries more generators than the rational
basis — completion forms, per pair, both the S-polynomial (coefficient
lcm) and a Bézout G-polynomial (coefficient gcd), and reduction cancels a
term only when the divisor's leading coefficient divides it.  Polynomial
content is preserved (it is ideal data over Z), so a constant generator
`c` denotes the ideal `c·Z[x]` rather than `{1}`.

`CoefficientDomain -> Polynomials[x, ...]` makes the named symbols
coefficient-ring variables (equivalent to listing them in
`ParameterVariables`).  `CoefficientDomain -> InexactNumbers[p]` returns
a monic basis with `p`-digit machine/MPFR real coefficients; inexact
(`Real`) input coefficients are rationalised before the computation.  Inexact
in, inexact out: under the default domain an approximate input coefficient
selects `InexactNumbers` at the input's precision, so
`GroebnerBasis[{x^2 + y^2 - 1.5, x - 2.1 y}, {x, y}]` is the monic
`{-0.277264 + 1. y^2, 1. x - 2.1 y}` with machine-real coefficients (an
arbitrary-precision input gives the least input precision).  An explicit
`CoefficientDomain -> Rationals` keeps the exact basis of the rationalised
input.  For a
zero-dimensional ideal in a lexicographic order the coefficients come from
a numeric FGLM: the DRL basis and the multiplication matrices exactly, the
lex staircase and leading monomials from modular FGLM runs (two primes
agreeing), and each relation's coefficients by MPFR linear algebra at two
precisions that must agree to `p` digits plus a guard (else the precision
doubles) — not from the exact rationals, whose CRT and rational
reconstruction are most of the exact computation (ISSAC '97 problem 6: ~900
digit coefficients, the inexact basis 3x faster than the exact one).
Otherwise the exact basis is computed and rounded.  Either way the exponent
vectors are the exact basis's.

`CoefficientDomain -> RationalFunctions` computes the basis over the field
Q(params), where the parameters (the non-main symbols) are units.

**By interpolation (unreleased: rf-modular).** The reduced basis is read off
specialisations of the parameters (`src/poly/gb_ratfun.c`):

1. At random points mod 62-bit primes, the GF(p) engine computes the
   reduced Lex basis of the specialised system. F4 learns its trace once and
   replays it at every later point. Images whose leading monomials differ
   from the majority's are unlucky and dropped.
2. Every coefficient is rebuilt as a rational function of the parameters.
   Along a line `a = s + t z` it is a univariate rational function of `t`,
   found by rational reconstruction. With several parameters, its `t^i`
   coefficients are homogeneous in `z` and are interpolated over a grid of
   directions.
3. The coefficients are lifted over Q by CRT and rational reconstruction.
4. The candidate is **certified exactly** over Q(params), so no answer is
   probabilistic. Every S-pair reduces to 0 and every input reduces to 0, so
   the input ideal lies in the candidate's. The reverse inclusion:
   - zero-dimensional: the homogenised inputs, specialised mod a fresh prime,
     bound the dimension of the quotient by the candidate's number of
     standard monomials;
   - solutions at infinity (that bound is then not sharp: two circles,
     `{x^2 - a, x y - 1}`): the dimension comes from the DRL basis of the
     homogenised ideal `<F^h>` over Q(params), lifted the same way. For a
     homogeneous ideal the two reductions alone certify it;
   - positive-dimensional: every candidate element reduces to 0 by that DRL
     basis, dehomogenised.

The answer is the basis the ring route returns, normalised the same way.
Kauers' logarithmic-part system for `D[Log[x + y]]` on
`(y^2 - a)^2 = x^3 + 1` (three generators in `x`, `y`, `Z22`) took over
90 s that way and takes 0.01 s this way. The unit ideal is proven by the
dimension bound alone. Small systems that took 0.2 ms by the ring route take
about 1 ms. `TimeConstrained` stops the route at the next image. It declines,
and the ring route answers, only when its budgets run out: degrees in the
parameters, grid size, number of primes.

**The ring route.** The ring basis over Q[params][main vars] is computed under a block order (lex
on the main variables, then degree-reverse-lex on the parameters; full lex
on all of them cost over a minute on a 4-unknown, 4-parameter system that
now takes ~0.1 s) and interreduced over Q(params) with FLINT
rational-function coefficients (`fmpz_mpoly_q`, each generator monic):
generators whose main leading monomial is a multiple of another's drop
out.  Each generator is then cleared of denominators and divided by its
content in Z[params], so `Q x2 - p1 Q` is reported as `-p1 + x2`.  Until
v0.6127 the reduction was a fraction-free pseudo-division that scaled only
half of each polynomial, which could leave a parameter-only "generator"
(a false unit ideal).  Honoured in the plain form only (no elimination
block) and equivalent to `Rationals` when there are no parameters.

```mathematica
In[1]:= GroebnerBasis[{x^2 - 2 y^2, x y - 3}, {x, y}]
Out[1]= {-9 + 2 y^4, 3 x - 2 y^3}

In[2]:= GroebnerBasis[{x + y, x^2 - 1, y^2 - 2 x}, {x, y}]
Out[2]= {1}

In[3]:= GroebnerBasis[{(x-1)(x-2), (x-2)(x-3)}, x]
Out[3]= {-2 + x}            (* univariate -> PolynomialGCD *)

In[4]:= GroebnerBasis[{x + 2 y + 3 z, 4 x + 5 y + 6 z, 7 x + 8 y + 9 z},
                      {x, y, z}]
Out[4]= {y + 2 z, x - z}    (* linear -> Gaussian elimination *)

In[5]:= GroebnerBasis[{x^2 - 2 y^2 == 1, x y == 3}, {x, y}]
Out[5]= {-9 + y^2 + 2 y^4, 3 x - y - 2 y^3}

In[6]:= GroebnerBasis[{x^2 + y^2 + z^2 - 1, x y - z + 2, z^2 - 2 x + 3 y},
                      {x, y}, {z}]
Out[6]= {28 + 8 y + 41 y^2 - 26 y^3 + 55 y^4 - 8 y^5 + 7 y^6 - 6 y^7 + y^8,
         16 + 20 x - 10 y + 28 y^2 - 57 y^3 + 4 y^4 - 6 y^5 + 6 y^6 - y^7}

In[7]:= GroebnerBasis[{x^2 + y^2 + z^2 - 1, x - z + 2, z^2 - x y},
                      {x, y, z},
                      MonomialOrder -> DegreeReverseLexicographic]
Out[7]= {2 + x - z, -2 y + y z - z^2, 3 + y^2 - 4 z + 2 z^2,
         -6 + 4 y + 11 z - 6 z^2 + 3 z^3}

(* Implicit parameter: `a` is not in vars -> auto-promoted. *)
In[8]:= GroebnerBasis[{a x^2 + 5 x - 1, 2 x + 3 x y + y^2}, {x, y}]
Out[8]= {-4 - 12 y - 19 y^2 - 15 y^3 + a y^4,
         18 + 4 a x + 27 y + 45 y^2 + 2 a y^2 - 3 a y^3,
         2 x + 3 x y + y^2}

(* Subset-of-variables: `x` is auto-promoted to a parameter. *)
In[9]:= GroebnerBasis[
          {-5 x^2 + y z - x - 1, 2 x + 3 x y + y^2, x - 3 y + x z - 2 z^2},
          {y, z}]
Out[9]= {2 + 8 x + 113 x^2 + 212 x^3 + 938 x^4 + 364 x^5 + 1980 x^6
           - 1000 x^7 + 1625 x^8,
         -289274 - 1958323 x - 7458871 x^2 - 14140053 x^3 - 20245223 x^4
           - 19904560 x^5 + 4016500 x^6 - 24451375 x^7 + 202126 z,
         -46518 + 1236672 x + ... + 202126 y}

(* ParameterVariables -> ...: main vars auto-derived from polys. *)
In[10]:= GroebnerBasis[polys, ParameterVariables -> x]
Out[10]= (* same basis as In[9] *)

(* CoefficientDomain -> RationalFunctions: basis over the field Q(a). *)
In[11]:= GroebnerBasis[{a x^2 + 5 x - 1, 2 x + 3 x y + y^2}, {x, y},
                       CoefficientDomain -> RationalFunctions]
Out[11]= {-4 - 12 y - 19 y^2 - 15 y^3 + a y^4,
          18 + 4 a x + 27 y + 45 y^2 + 2 a y^2 - 3 a y^3}

(* CoefficientDomain -> InexactNumbers[p]: monic, approximate output. *)
In[12]:= GroebnerBasis[{a x^2 + 5 x - 1, 2 x + 3 x y + y^2}, {x, y},
                       CoefficientDomain -> InexactNumbers[20]]
Out[12]= {-4.0 - 12.0 y - 19.0 y^2 - 15.0 y^3 + 1.0 a y^4,
          4.5 + 1.0 a x + 6.75 y + 11.25 y^2 + 0.5 a y^2 - 0.75 a y^3,
          0.666... x + 1.0 x y + 0.333... y^2}

(* CoefficientDomain -> Integers: strong Gröbner basis over Z. *)
In[13]:= GroebnerBasis[{a x^2 + 5 x - 1, 2 x + 3 x y + y^2}, {x, y},
                       CoefficientDomain -> Integers]
Out[13]= {-4 - 12 y - 19 y^2 - 15 y^3 + a y^4,
          18 + 4 a x + 27 y + 45 y^2 + 2 a y^2 - 3 a y^3,
          2 x + 3 x y + y^2,
          6 + 2 a x + 9 y + a x y + 15 y^2 + a y^2 - a y^3,
          -1 + 5 x + a x^2}

(* Sort -> True reverses the variable list. *)
In[11]:= GroebnerBasis[polys, {x, y, z}, Sort -> True] ===
         GroebnerBasis[polys, {z, y, x}]
Out[11]= True

(* TimeConstrained correctly aborts the Buchberger run. *)
In[12]:= TimeConstrained[GroebnerBasis[hard_polys, {x, y, z}], 3]
Out[12]= $Aborted

(* Custom term order from a weight matrix (one column per variable). *)
In[13]:= GroebnerBasis[{-5x^2 + y z - x - 1, 2x + 3 x y + y^2,
                        x - 3y + x z - 2 z^2}, {x, y, z},
                       MonomialOrder -> {{1, 3, 1}, {-1, 2, 0}, {4, -3, 2}}]
Out[13]= (* Gröbner basis under the weight-matrix order *)

(* The Gröbner walk returns the identical reduced basis to Buchberger. *)
In[14]:= GroebnerBasis[polys, {x, y, z}, Method -> "GroebnerWalk"] ===
         GroebnerBasis[polys, {x, y, z}]
Out[14]= True
```

## PolynomialReduce
Multivariate polynomial division with cofactors.
- `PolynomialReduce[poly, {p1, p2, ...}, {x1, x2, ...}]`
- `PolynomialReduce[poly, {p1, p2, ...}]` — variables from `Variables`.
- `PolynomialReduce[poly, {p1, ...}, x]` — single-variable shorthand.
- **Degenerate forms** (v0.7033), as in the reference:
  - A variable list naming no variable, `{}` or `{{}}`, is the default, the variables of the input: `PolynomialReduce[x^2, {x}, {}]` is `{{x}, 0}`.
  - A single divisor may be written bare: `PolynomialReduce[x^2, x + 1]` is `{{-1 + x}, 1}`, and the quotients are still a list.
  - No divisor leaves the expanded polynomial as the remainder: `PolynomialReduce[(x + 1)^2, {}]` is `{{}, 1 + 2 x + x^2}`.
  - With no variable at all, every input is a coefficient. The first nonzero divisor is then a unit: `PolynomialReduce[5, {3, 2}]` is `{{5/3, 0}, 0}`. If every divisor is zero, the remainder is the polynomial.
  - A zero divisor gets quotient `0`. The reference fails internally there (`Thread::tdlen` and a malformed result), so it is not followed.

Inexact input gives an inexact answer: `PolynomialReduce[x^2 + 1.5, {x - 0.5}, x]`
is `{{0.5 + x}, 1.75}`.

Returns `{{a1, a2, ...}, b}` such that `a1 p1 + a2 p2 + ... + b == poly`
exactly, with `b` *minimal*: no term of `b` is divisible by any leading term
of the `pi` under the chosen monomial order.  When the `pi` are a Gröbner
basis this uniquely determines the remainder `b`, so `b == 0` is an exact
ideal-membership test.

**Features**:
- `Protected`.
- Over Q the division is FLINT's `fmpq_mpoly_divrem_ideal` for
  `Lexicographic`, `DegreeLexicographic` and `DegreeReverseLexicographic`
  (v0.6078; formerly `Lexicographic` only), the variables in the user's
  order — the same division as `gb_divmod` (`src/poly/groebner.c`), which
  remains for general weight matrices and when FLINT is absent
  (`MATHILDA_POLYREDUCE_FLINT=off`).
- Shares `GroebnerBasis`'s monomial orders (including `DegreeLexicographic`
  via the shared named-order weight matrix) and its parameter discovery: a
  free symbol outside the variable list is a coefficient-field parameter.
- Exact constants outside Q, such as `Pi`, `E` and `Sqrt[2]`, are field
  coefficients even when no free parameter is present (v0.537), so
  `PolynomialReduce[b c, {Pi - b c}, {b, c}]` → `{{-1}, Pi}`. Before this, the
  rational engine declined such input and the call stayed unevaluated.
- The quotients and the remainder depend on the monomial order and on the
  order of the `pi` (as in `GroebnerBasis` / the multivariate division
  algorithm).
- Inputs are `Expand`ed and (inexact leaves) rationalised before division.

**Options** (as for `GroebnerBasis`):

| Option               | Default              | Supported                                          |
| -------------------- | -------------------- | -------------------------------------------------- |
| `MonomialOrder`      | `Lexicographic`      | `Lexicographic`, `DegreeLexicographic`, `DegreeReverseLexicographic`, or an integer weight matrix. Non-well-founded (`Negative*`) orders fall back to `Lexicographic`. |
| `CoefficientDomain`  | `RationalFunctions`  | `RationalFunctions` (the default; over the field `Q(params)`, so cofactors may carry parameter denominators), `Rationals` (over `Q`; requires every symbol to be a variable). |
| `Modulus`            | `0`                  | `Modulus -> p` (a prime `p` below 2^64; `-p` is `p`; anything else is `PolynomialReduce::modp`, unevaluated, since v0.6971 -- it reduced over Q with a note) reduces over `GF(p)` in any order: `Lexicographic` / `DegreeReverseLexicographic` by `gfp_divmod`, `DegreeLexicographic` and weight matrices by `gb_divmod_mod` (v0.6970; they were reduced in `Lexicographic` with a `nimpl` note). Not combined with parameters. |
| `ParameterVariables` | `{}`                 | Symbol or list of symbols treated as coefficient-field parameters. |
| `Tolerance`          | `0`                  | Only `0` is supported. |

**Deferred** (accepted, then the head declines with a
`PolynomialReduce::nimpl` note): `CoefficientDomain -> Integers` and
`InexactNumbers`, and a nonzero `Tolerance`.

```mathematica
In[1]:= PolynomialReduce[x^3 + y^3, {x^2 - y^2 - 1, x + 2 y - 7}, {x, y}]
Out[1]= {{x, 1 + y^2}, 7 - 2 y + 7 y^2 - y^3}

(* f is a linear combination of the divisors plus the remainder. *)
In[2]:= f == First[%].{x^2 - y^2 - 1, x + 2 y - 7} + Last[%] // Expand
Out[2]= True

(* Not a Gröbner basis -> nonzero remainder even though f is in the ideal. *)
In[3]:= PolynomialReduce[2 x^3 + y^3 + 3 y, {x^2 + y^2 - 1, x y - 2}, {x, y}]
Out[3]= {{2 x, -2 y}, 2 x - y + y^3}

(* Ideal membership: remainder modulo a Gröbner basis is 0. *)
In[4]:= gb = GroebnerBasis[{x^2 - y^3 - 5, y^2 - x^3 + 7}, {x, y}];
        PolynomialReduce[x^6 - 14 x^3 - y^4 + 49, gb, {x, y}][[2]]
Out[4]= 0

(* Variable order changes the result. *)
In[5]:= PolynomialReduce[x^5 + (x + y)^2, {x^2 - y^3 - 5, y^3 - x^3 + 7}, {y, x}]
Out[5]= {{0, 0}, x^2 + x^5 + 2 x y + y^2}

(* RationalFunctions (default): cofactors over Q(a) carry a in the denominator. *)
In[6]:= gb1 = GroebnerBasis[{a x^2 + 5 y - 1, 2 x + x y - y^2}, {x, y},
                            CoefficientDomain -> RationalFunctions];
        PolynomialReduce[a^2 x - x y + y^2 - 3, gb1, {x, y}][[1]]
Out[6]= {1/(4 a), a/4 - y/(4 a)}    (* signs relative to gb1's normalisation *)

(* Reduce over GF(7). *)
In[7]:= PolynomialReduce[x^3, {x^2 + 1}, {x}, Modulus -> 7]
Out[7]= {{x}, 6 x}
```

## Eliminate
Eliminates variables between a set of simultaneous equations.
- `Eliminate[eqns, vars]`
- `Eliminate[eqns, var]` — single-symbol shorthand for `Eliminate[eqns, {var}]`.
- An equation between lists is read elementwise (issue #161):
  `Eliminate[{x, y} == {2 t + 1, t - 3}, t]` is `7 + 2 y == x`. See
  *Equations between lists* under `Solve` in `solutions-of-equations.md`.
- `Eliminate[eqns, vars, Method -> m]` (v0.6967) selects the engine of the
  elimination's Gröbner basis. `m` is `GroebnerBasis`'s vocabulary with the
  same meanings: `Automatic` (default), `"F4"`, `"F5"`, `"Buchberger"`
  or `"GroebnerWalk"`. The eliminant is the same whatever the method. A
  method that does not cover the system notes `Eliminate::f4na` /
  `Eliminate::f5na` and Buchberger computes it. Any other value is
  `Eliminate::bdmtd` and an unknown option is `Eliminate::optx`; both
  leave the call unevaluated. `Options[Eliminate]` is
  `{Method -> Automatic}`. Why one shared vocabulary rather than
  Eliminate-specific methods: `docs/notes/groebner_review.md` §5.

For a system the polynomial elimination cannot take (a transcendental or
inexact equation), an elimination variable fixed by an equation `v == c` is
substituted first: `Eliminate[{x == E^y, y == 0}, y]` is `x == 1`.

`eqns` is a list `{eq1, eq2, ...}` or a conjunction `eq1 && eq2 && ...` of
`lhs == rhs` equations (a single `Equal[lhs, rhs]` is also accepted).
Surviving constraints are returned as balanced `Equal[posPart, negPart]`
equations, joined with `&&` when more than one remains; the empty
elimination ideal collapses to `True` and an inconsistent system to
`False`.

**Features**:
- `Protected`.
- Gaussian-rational coefficients are eliminated over `Q(i)`: `i` is adjoined
  as a parameter `g` with `g^2 + 1 == 0`, ordered last, and read back as `I`.
  `Eliminate[{x == I y, y == 2}, y]` is `x == 2 I`.
- Drives the lex-order Buchberger engine (`GroebnerBasis`, the FLINT
  engine since v0.6078) with an elimination block: `vars` are placed in
  the high-priority block so that any polynomial mentioning them is
  filtered out before output.
- The eliminant of a system that is polynomial as given is returned whole:
  `Eliminate[{x^2+y+z == 1, x+y^2+z == 1, x+y+z^2 == 1}, {y, z}]` is
  `4x^3 + x^6 == x^2 + 4x^4`, keeping the factor `x^2` (the solution
  `(0, 0, 1)`).  Before v0.6078 a monomial factor was always divided out,
  which lost such roots; that division is now made only after the radical,
  kernel or inverse-function pre-passes, whose cross-multiplication is
  where spurious monomial factors come from.
- A single-layer principal-branch inverse-function pre-pass handles
  equations of the form `f[u] == v` (or `v == f[u]`) for `f` in
  `{Sin, Cos, Tan, Sinh, Cosh, Tanh, Exp, Log}` and their inverses,
  rewriting to `u == InverseF[v]`.  Whenever a rewrite fires Eliminate
  emits the `Eliminate::ifun` diagnostic, signalling that the principal
  branch was used and some solutions may be missed — use `Reduce` for
  complete solution information.
- An algebraisation pre-pass handles inputs containing
  `Power[base, p/q]` with `q > 1` (i.e. `Sqrt[...]`, `(...)^(1/3)`,
  `(...)^(3/2)`, `1/Sqrt[...]`, ...) whose base mentions an elim
  variable.  Each unique base gets a fresh auxiliary symbol `$elN$`
  with the constraint `Power[$elN$, L] == base` (L the LCM of all
  rational-exponent denominators for that base), the power is rewritten
  as `Power[$elN$, p*L/q]`, and `$elN$` is appended to the elim list.
  Nested radicals (e.g. `Sqrt[x + Sqrt[x]]`) work in one shot because
  the constraint substitutes inner aux vars as well.  When the pass
  fires, `Eliminate::alg` is emitted to flag that the returned
  polynomial relation is the cross-multiplied generic consequence —
  sign / branch information may be lost.
- A transcendental algebraisation pre-pass (the general sibling of the
  radical pass) handles elim variables appearing inside circular /
  hyperbolic trig, exponential (`b^x`), or logarithmic functions — even
  in multiple places, where the single-layer inverse pre-pass cannot
  help.  Each equation is first expanded (`TrigExpand` for trig;
  `b^(p+q) -> b^p b^q`, `b^(k m) -> (b^m)^k` for exp; `Log[a b] ->
  Log[a]+Log[b]`, `Log[a^n] -> n Log[a]` for log) so every kernel lands
  on an *atomic* argument; thus `Sin[x]` and `Sin[3x]`, or `Exp[x]` and
  `Exp[2x]`, collapse onto one shared aux.  Exponentials whose exponents
  differ only by a *rational* factor of a shared monomial are commensurate
  and also collapse: for each `(base, monomial)` group the atomic kernel is
  `base^((1/L) m)` with `L` the LCM of the coefficient denominators, so
  `E^(x/3)` and `E^(x/2)` both become powers of `E^(x/6)`
  (`E^(x/3) = (E^(x/6))^2`, `E^(x/2) = (E^(x/6))^3`) — without this they
  register as independent kernels and Gate A rejects the system as `nlin`.  Each `Sin[θ]`/`Cos[θ]`
  (resp. `Sinh`/`Cosh`) becomes a fresh aux pair `$tsN$`,`$tcN$` with
  the Pythagorean constraint `s^2 + c^2 == 1` (circular) /
  `c^2 - s^2 == 1` (hyperbolic); each `b^θ` / `Log[θ]` becomes a single
  algebraically-free aux `$teN$` / `$tlN$`.  The auxes join the elim
  list and `Eliminate::ifun` is emitted (branch / sign information may be
  lost).  Two conservative soundness gates bail to `Eliminate::nlin`
  rather than emit a wrong relation: when an elim variable is shared
  across two distinct kernels (e.g. `Sin[x]` and `Sin[x*y]`, or `Sin[x]`
  and `Exp[x]`), or when it still appears as a bare polynomial atom after
  substitution (e.g. `x` alongside `Sin[x]`).  This is what lets the
  integration-by-substitution pattern
  `Eliminate[{Dt[y] == Cos[x] Sqrt[1-Sin[x]] Dt[x], u == Sin[x],
  Dt[u] == Cos[x] Dt[x]}, {x, Dt[x]}]` return `Dt[y]^2 == (1-u) Dt[u]^2`.
- An inverse-function substitution pre-pass handles the mirror shape,
  where an *inverse* trig / hyperbolic function of an elim variable sits
  buried inside a product (so the single-layer inverse pre-pass cannot
  reach it) but a *defining* equation `M == ArcF[x]` is present (`M`
  elim-free, `x` a single elim symbol, `ArcF` in `{ArcSin, ArcCos,
  ArcTan, ArcSinh, ArcCosh, ArcTanh}`).  The pass propagates
  `ArcF[x] -> M` through the whole system, rewrites the companion base
  `c + s·x^2 = co[M]^(2·co_sign)` to a power of the co-function of the
  *main* angle for **any** rational exponent — the half-integer (radical)
  case `Sqrt[1-x^2] -> Cos[M]` (ArcSin; `-> Sin[M]` ArcCos, `Sqrt[1+x^2]
  -> Cosh[M]` ArcSinh, `Sqrt[x^2-1] -> Sinh[M]` ArcCosh, `-> Sec[M]`/
  `Sech[M]` ArcTan/ArcTanh) **and** the integer (rational-denominator) case
  `1/(1+x^2) -> Cos[M]^2` (ArcTan), `1/(1-x^2) -> Cosh[M]^2` (ArcTanh) — then
  pins `x == F[M]` (F the forward function).  Because the co-function is a
  trig call of the retained variable `M`, any factor of it left after
  elimination is a main-variable monomial that is divided out cleanly (or
  cancels directly in the Groebner step) — so the u-substitution shapes
  `Eliminate[{Dt[y] == x ArcSin[x]/Sqrt[1-x^2] Dt[x], u == ArcSin[x],
  Dt[u] == Dt[x]/Sqrt[1-x^2]}, {x, Dt[x]}]` and
  `Eliminate[{Dt[y] == ArcTan[x]/(1+x^2) Dt[x], u == ArcTan[x],
  Dt[u] == Dt[x]/(1+x^2)}, {x, Dt[x]}]` return `u Sin[u] Dt[u] == Dt[y]`
  and the fully-reduced `u Dt[u] == Dt[y]` respectively (with
  `Eliminate::ifun`).  A `Log` defining
  equation `M == Log[x]` is handled by the same pass (forward function
  `Exp`, no companion radical) — but only as a *fallback*, when `x` also
  occurs as a genuine polynomial atom (e.g. `1/x`), which is exactly the
  case the forward log pass cannot capture (Gate B).  Rather than
  substituting `x -> E^M`, it pins `x == E^M` so `E^M` stays a single
  main-variable atom (the Groebner term reader treats a `Power[base, exp]`
  with symbolic exponent as one opaque indeterminate); when `x` appears
  solely inside logs the forward pass gives a tidier answer and is used
  instead.  So `Eliminate[{Dt[y] == Log[x]/x Dt[x], u == Log[x],
  Dt[u] == -Dt[x]/x^2}, {x, Dt[x]}]` returns `u Dt[u] E^u + Dt[y] == 0`
  (i.e. `-Dt[y] == E^u u Dt[u]`).  This is the pass that unlocks
  `Integrate[x ArcSin[x]/Sqrt[1-x^2], x]` and its inverse-trig /
  inverse-hyperbolic kin — and now `Integrate[Log[x]/x, x]`-style log
  substitutions — through `DerivativeDivides`.
- Equations are normalised through `Numerator[Together[lhs - rhs]]`
  before Buchberger, clearing any `Power[t, -k]` denominators
  introduced by the algebraisation pre-passes.  Surviving basis
  polynomials are stripped of any common monomial factor so the
  reported equation matches the primitive form (no spurious factor
  of a main variable from a `u == Sqrt[...]` equation).
- Equations that remain non-polynomial after both pre-passes (e.g.
  `Sin[x*y] == ...` with `x` in the elim set) return the expression
  unevaluated with `Eliminate::nlin`.
- Main-block variables (the implicit free parameters) are discovered
  automatically by walking the equations; mathematical constants such
  as `Pi`, `E`, and `EulerGamma` flow through as parameter symbols.
  Function-shaped subexpressions whose head is not one of
  `{Plus, Times, Power, List, And, Equal, Or, Not}` are treated as
  single polynomial atoms (so `Dt[y]`, `f[a]`, `Sin[k]` etc. are
  whole-expression variables rather than products of their heads and
  arguments).

```mathematica
In[1]:= Eliminate[{x == 2 + y, y == z}, y]
Out[1]= 2 + z == x

In[2]:= Eliminate[{f == x^5 + y^5, a == x + y, b == x y}, {x, y}]
Out[2]= a^5 + 5 a b^2 == 5 a^3 b + f                  (* equiv to f == a^5 - 5 a^3 b + 5 a b^2 *)

In[3]:= Eliminate[(2 x + 3 y + 4 z == 1) && (9 x + 8 y + 7 z == 2), z]
Out[3]= 22 x + 11 y == 1

In[4]:= Eliminate[{x^2 + y^2 + z^2 == 1, x - y + z == 2,
                   x^3 - y^2 == z + 1}, z]
Out[4]= 27 + 4 x^2 + 8 x^4 + 4 x^5 + 4 x^6 == 18 x + 28 x^3
        && 12 + 2 x + 5 x^2 + y == 8 x^3 + 4 x^4 + 2 x^5

In[5]:= Eliminate[{x^2 + y^2 + z^2 == 1, x - y + z == 2,
                   x^3 - y^2 == z + 1}, {y, z}]
Out[5]= 27 + 4 x^2 + 8 x^4 + 4 x^5 + 4 x^6 == 18 x + 28 x^3

In[6]:= Eliminate[{x - a == 0, x - b == 0}, x]  (* common-root condition *)
Out[6]= b == a

In[7]:= Eliminate[1 == 2, x]                    (* inconsistent -> False *)
Out[7]= False

In[8]:= Eliminate[x + y == 0, y]                (* solvable -> True *)
Out[8]= True

In[9]:= Eliminate[{u == Sqrt[x^2 + 1], v == 1/Sqrt[x^2 + 1]}, x]
Out[9]= u v == 1                                (* shared base, single aux *)

In[10]:= Eliminate[{Dt[y] == x^3/Sqrt[x^2 + 1] Dt[x], u == x^2 + 1,
                    Dt[u] == 2 x Dt[x]}, {Dt[x], x}]
Out[10]= Dt[u]^2 + u^2 Dt[u]^2 == 2 u Dt[u]^2 + 4 u Dt[y]^2
         (* algebraisation pre-pass; equivalent to the reference's
            u^2 Dt[u]^2 + u(-2 Dt[u]^2 - 4 Dt[y]^2) == -Dt[u]^2 *)

In[11]:= Eliminate[{u == x^(1/3), v == x^(2/3)}, x]
Out[11]= v == u^2                               (* exponent LCM = 3 *)
```

**Features**:
- `Protected`.
- Nests multiplications instead of using powers (e.g., $a + x(b + c x)$ instead of $a + bx + cx^2$).
- Identifies variables using `Variables` if not explicitly specified.
- Issues an error and returns unevaluated if the expression is not a polynomial or rational function in the target variables.

```mathematica
In[1]:= HornerForm[11 x^3 - 4 x^2 + 7 x + 2]
Out[1]= 2 + x (7 + x (-4 + 11 x))

In[2]:= HornerForm[a + b x + c x^2, x]
Out[2]= a + x (b + c x)

In[3]:= HornerForm[(11 x^3 - 4 x^2 + 7 x + 2)/(x^2 - 3 x + 1)]
Out[3]= (2 + x (7 + x (-4 + 11 x))) / (1 + x (-3 + x))

In[4]:= HornerForm[1 + x^a, x]
HornerForm::poly: 1+x^a is not a polynomial.
Out[4]= HornerForm[1 + x^a, x]
```


## FLINT` context (direct FLINT kernels)

The `FLINT`` context exposes FLINT's kernels directly at the REPL, in parallel
with the transparent acceleration of the corresponding `System`` builtins. Each
is `Protected`, carries a docstring (`?FLINT`Factor`), and its symbol is interned
in `sym_names.c`. All require a build with FLINT (`USE_FLINT`); without it — or
when the argument is out of FLINT's scope (non-polynomial / non-rational
coefficients, a symbolic matrix, a symbolic function argument or a pole) — the
call is returned unevaluated rather than approximated.

Polynomial kernels (`fmpq_mpoly`):

- `` FLINT`PolynomialGCD[a, b] `` — the **monic** GCD of `a` and `b` over the
  rationals (`fmpq_mpoly_gcd`), multivariate. Note this is FLINT's monic
  representative (e.g. `` FLINT`PolynomialGCD[2 x - 1, 4 x^2 - 1] `` is
  `x - 1/2`), which differs from `PolynomialGCD`'s primitive-over-Z form
  (`2 x - 1`).
- `` FLINT`Resultant[a, b, x] `` — the resultant eliminating `x`
  (`fmpq_mpoly_resultant`); other free symbols are treated as coefficients.
- `` FLINT`Factor[p] `` — irreducible factorisation over Q
  (`fmpq_mpoly_factor`), returned as `Times[const, factor^exp, …]`,
  multivariate. (`System`Factor` on a **univariate** polynomial over Z is
  transparently routed through FLINT's `fmpz_poly_factor`, giving primitive
  positive-leading factors + integer content — the reference's convention. This
  also fixes a bug where a univariate polynomial with a bignum coefficient came
  back unfactored. Transparent *multivariate* Factor is not rewired: FLINT's
  factor sign-form / ordering differs from the classical output.)
- `` FLINT`FactorSquareFree[p] `` — squarefree factorisation
  (`fmpq_mpoly_factor_squarefree`).

Exact linear algebra (integer / rational matrices, `fmpq_mat`); each also
transparently accelerates the corresponding `System`` builtin on all-rational
matrices (the results — determinant, inverse, RREF, unique solution, rank — are
unique / basis-independent, so they match the classical output):

- `` FLINT`Det[m] `` — exact determinant via `fmpq_mat_det` (see *Linear
  Algebra → Det*).
- `` FLINT`Inverse[m] `` — exact inverse via `fmpq_mat_inv`; unevaluated for a
  singular or non-rational matrix.
- `` FLINT`RowReduce[m] `` — reduced row echelon form via `fmpq_mat_rref`.
- `` FLINT`LinearSolve[m, b] `` — square nonsingular solve via `fmpq_mat_solve`
  (vector or matrix RHS); unevaluated otherwise.
- `` FLINT`MatrixRank[m] `` — rank via `fmpq_mat_rref`.

Arbitrary-precision special functions (arb/acb ball arithmetic; result
precision follows the arguments, machine precision for exact input):

- `` FLINT`Zeta[s] `` — Riemann ζ (`acb_dirichlet_zeta`).
- `` FLINT`HurwitzZeta[s, a] `` — Hurwitz ζ (`acb_dirichlet_hurwitz`).
- `` FLINT`PolyGamma[n, z] `` — ψ⁽ⁿ⁾, `n = 0` is digamma (`acb_polygamma`).
- `` FLINT`StieltjesGamma[n] `` / `` [n, a] `` — Stieltjes constants
  (`acb_dirichlet_stieltjes`); non-negative integer `n`.

```mathematica
In[1]:= FLINT`Factor[x^2 - 2 x y + y^2]
Out[1]= (x - y)^2

In[2]:= FLINT`Resultant[x^2 - a, x^2 - b, x]
Out[2]= a^2 - 2 a b + b^2

In[3]:= FLINT`Det[{{1/2, 1/3}, {1/5, 1/7}}]
Out[3]= 1/210

In[4]:= FLINT`Zeta[2] - N[Pi^2/6]
Out[4]= 0.
```

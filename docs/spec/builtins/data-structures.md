# Data Structures

Associations (`<| key -> value, ... |>`) are Mathilda's key–value data structure,
modelled on the reference. Keys are unique and insertion-ordered (the
first occurrence fixes a key's position, the last occurrence its value), and
bulk operations are backed by a hash index for amortised `O(n)` construction,
grouping and lookup.

**Single-key access is amortised `O(1)`.** A persistent key→position hash index
is cached on the association (see `src/assoc_index.h`) and built on first
single-key read, so `Lookup[a, k]`, `KeyExistsQ`/`KeyMemberQ`/`KeyFreeQ`,
`a[[key]]`, `a[key]` and `Key[k][a]` do not scan. The index reuses spare space in
the expression node, so it costs no extra memory per non-association value, and it
is transparent — `SameQ`, `Union` and `Sort` see the association exactly as
before. Repeated access to a bound association stays `O(1)` per probe — including
inside `Do`/`Table`/`Fold`: a loop-invariant association (or any value built from
literals under `List`/`Association`/`Rule`/`Complex`/`Rational`) is a GROUND fixed
point that survives the iterator rebinding's eval-clock churn, so it is re-checked
in `O(1)` per iteration rather than re-canonicalised in `O(n)` (see the
evaluator's rule-epoch / GROUND-flag mechanism in `src/eval.c`).

### The association toolchain at a glance

| Category | Operations |
|----------|------------|
| **Construct** | `Association` / `<\|…\|>`, `AssociationThread`, `AssociationMap`, `Association[{rules}]` (splice) |
| **Access** | `assoc[key]`, `assoc[k1, k2]` (nested), `assoc[[key]]` / `[[Key[k]]]` / `[[i]]`, `Lookup`, `Normal` |
| **Write** | `assoc[[key]] = v`, `AssociateTo`, `Append`, `Prepend`, `Join` (merge) |
| **Keys & values** | `Keys`, `Values`, `KeyMap`, `KeyValueMap`, `KeyUnion`, `KeyIntersection`, `KeyComplement` |
| **Presence** | `KeyExistsQ`, `KeyMemberQ`, `KeyFreeQ`, `MemberQ` |
| **Transform** | `Map`, `Select`, `Discard`, `KeySelect`, `KeyTake`, `KeyDrop`, `DeleteMissing`, `Transpose`, arithmetic (Listable threading) |
| **Combine** | `JoinAcross`, `Merge`, `Join`, `SubsetQ`, `CountDistinct`, `CountDistinctBy` |
| **Aggregate** | `Total`, `Min`, `Max`, `Mean`, `Counts`, `CountsBy`, `GroupBy` (+reducer, `key->val`), `Gather`, `GatherBy`, `Merge`, `PositionIndex` |
| **Order / rank** | `Sort`, `SortBy` (multi-key), `ReverseSort`, `ReverseSortBy`, `KeySort`, `KeySortBy`, `MaximalBy`, `MinimalBy`, `TakeLargest`(`By`), `TakeSmallest`(`By`), `Reverse` |
| **Iterate / reduce** | `Table`/`Do`/`Sum`/`Product` (`{v, assoc}`), `Fold`, `FoldList`, `Scan`, `Cases`, `Count`, `DeleteCases`, `Position`, `FirstPosition`, `SelectFirst`, `FirstCase`, `AllTrue`, `AnyTrue`, `NoneTrue` |
| **Structural** | `First`, `Last`, `Rest`, `Most`, `Take`, `Drop`, `Length` |
| **Patterns** | `KeyValuePattern` (destructure/match, incl. in function definitions) |

Functions that consume or reduce a collection operate on an association's
**values**, keeping keys aligned (see *Design notes: value threading* below).

## Association
Represents a mapping from keys to values, written `<|k1 -> v1, k2 -> v2, ...|>`
or `Association[k1 -> v1, ...]`.
- Arguments may be rules, lists of rules, or other associations (which are spliced).
  Lists may nest to any depth (`Association[{{a -> 1}, {b -> 2}}]`), and
  `Splice[{rules}]` splices into a literal (see [Splice](#splice)).
- Duplicate keys collapse with last-value-wins, preserving first-occurrence order.
- `assoc[[key]]`, `assoc[[Key[key]]]` and `assoc[[i]]` extract values (a missing
  key gives `Missing["KeyAbsent", key]`); `assoc[[{k1, k2, ...}]]` gives the list
  of those values.
- **`assoc[key]`** — an association applied as a function looks the key up (the
  idiomatic accessor), giving the value or `Missing["KeyAbsent", key]`. Its
  argument is always the literal key: `assoc[Key[k]]` looks up the key `Key[k]`
  itself, as in the reference (`<|"b" -> 2|>[Key["b"]]` is
  `Missing["KeyAbsent", Key["b"]]`); `assoc[[Key[k]]]`, `Lookup` and
  `Key[k][assoc]` are the forms that unwrap `Key` (audit Key#1).
- **`Key[k][assoc]`** — the curried complement: `Key[k]` applied to an association
  extracts the value at `k`. This is the record-field extractor for pipelines —
  `GroupBy[records, Key["field"]]`, `SortBy[records, Key["field"]]`,
  `Map[Key["field"], records]`.

```mathematica
In[1]:= <|"a" -> 1, "b" -> 2|>
Out[1]= <|"a" -> 1, "b" -> 2|>

In[2]:= <|"a" -> 1, "b" -> 2, "a" -> 99|>
Out[2]= <|"a" -> 99, "b" -> 2|>

In[3]:= <|"a" -> 10, "b" -> 20|>[["b"]]
Out[3]= 20

In[4]:= <|"a" -> 10, "b" -> 20|>["a"]
Out[4]= 10

In[5]:= <|"a" -> <|"b" -> 5|>|>["a", "b"]
Out[5]= 5

In[6]:= Association[{{"a" -> 1}, {"b" -> 2, {"c" -> 3}}}]
Out[6]= <|"a" -> 1, "b" -> 2, "c" -> 3|>
```

## AssociationQ
Tests whether an expression is an association.

- `AssociationQ[expr]`: `True` only for a *well-formed* association, one whose
  every entry is a two-argument `Rule` or `RuleDelayed`. A malformed
  `Association[1, 2]`, which the constructor leaves unevaluated as the reference
  does, gives `False`.

```mathematica
In[1]:= AssociationQ[<|"a" -> 1|>]
Out[1]= True

In[2]:= AssociationQ[{1, 2, 3}]
Out[2]= False

In[3]:= AssociationQ[Association[f[a -> 1]]]
Out[3]= False
```

## Association atomicity (structural functions)
An evaluated association is an **atom**, as in the reference: its parts are its
values, and its keys and `Rule` wrappers are not parts at all.

- `AtomQ[assoc]` is `True`; `Depth`, `LeafCount`, `Level`, `FreeQ`,
  `OrderedQ`, `MemberQ`, `Count`, `Cases`, `Position` and `DeleteCases` see the
  values only.
- `Position` names a value by `Key[k]`, at any nesting depth.
- `ReplaceAll`, `ReplaceRepeated` and `Replace` (with any level spec) rewrite
  values, never keys, and never match a whole `k -> v` entry. The head is still
  offered to the rules: `<|a -> 1|> /. Association -> g` is `g[a -> 1]`.
- `Map`, `MapAll`, `MapIndexed`, `Apply` and `Scan` use the same levels, so a
  level spec can never build a malformed `Association[f[a -> 1]]`. A
  `RuleDelayed` entry stays delayed.
- An association can serve as a rule set: `ReplaceAll`, `ReplaceRepeated`,
  `Replace` and `ReplaceList` accept it, with its keys matched literally (not
  as patterns) by a hash lookup.
- `Equal` and `Unequal` compare two associations entry by entry, in order: keys
  (and `Rule`/`RuleDelayed`) must be identical, values are compared with
  `Equal`. When a value comparison is undecided, the result stays unevaluated.

**Features**
- One rule, in one place: `src/assoc_struct.h` gives every level walker the
  parts of an association (its values) and rebuilds it with its keys intact.
  So the behaviour is the same across all these functions, and a rebuilt
  association never needs its keys re-canonicalised.
- Only a well-formed association is atomic. `Association[1, 2]` is an ordinary
  expression: `AtomQ` is `False` and `Level` sees `1` and `2`.
- Linear time: the well-formedness check is paid once per visited node, and an
  association used as a rule set costs one O(1) lookup per subexpression, not
  one pattern match per key.
- Differences from the reference, both deliberate:
  - The reference does not re-evaluate the values of an association built by
    `/.`: `<|"a" -> x^2|> /. x -> 3` is `<|"a" -> 3^2|>`. Mathilda gives
    `<|"a" -> 9|>`. It has no "already evaluated" mark on the rebuilt node, so
    the evaluator reduces the new values, as it does for a `List`.
  - The reference treats an *unevaluated* `Association[...]` inside `Hold` as an
    ordinary expression, so `Hold[<|a -> 1|>] /. a -> b` renames the key.
    Mathilda has a single representation for both, so the key is left alone
    there too.

```mathematica
In[1]:= AtomQ[<|a -> 1|>]
Out[1]= True

In[2]:= {Depth[<|a -> 1|>], Depth[<|a -> <|b -> 1|>|>], LeafCount[<|a -> 1|>]}
Out[2]= {2, 3, 2}

In[3]:= Level[<|a -> f[1], b -> 2|>, Infinity]
Out[3]= {1, f[1], 2}

In[4]:= FreeQ[<|a -> 1|>, a]
Out[4]= True

In[5]:= Position[{<|a -> 1, b -> {1}|>}, 1]
Out[5]= {{1, Key[a]}, {1, Key[b], 1}}

In[6]:= <|a -> 1, b -> 2|> /. b -> a
Out[6]= <|a -> 1, b -> 2|>

In[7]:= <|a -> 1, b -> 2|> /. 1 -> 5
Out[7]= <|a -> 5, b -> 2|>

In[8]:= Map[f, <|a -> {1}|>, {2}]
Out[8]= <|a -> {f[1]}|>

In[9]:= Apply[f, <|a -> {1}|>, {1}]
Out[9]= <|a -> f[1]|>

In[10]:= ReplaceAll[{x, y}, <|x -> 1|>]
Out[10]= {1, y}

In[11]:= <|a -> 1, b -> 2|> == <|b -> 2, a -> 1|>
Out[11]= False

In[12]:= <|a -> 1|> == <|a -> 1.|>
Out[12]= True

In[13]:= OrderedQ[<|a -> 2, b -> 1|>]
Out[13]= False

In[14]:= DeleteCases[{<|a -> 1, b -> 2|>}, 1, Infinity]
Out[14]= {<|b -> 2|>}
```

## Keys
`Keys[x]` of an atom is `Keys::invrl`; `Keys[]` and three arguments are `Keys::argt`.

Gives the list of keys of an association (or a list of rules).
- `Keys[assoc]` gives `{k1, k2, ...}`; also accepts a rule or a list of rules.
- `Keys[{assoc1, assoc2, ...}]` threads over a list (to any depth) of
  associations and lists of rules.
- `Keys[assoc, f]` wraps each key: `{f[k1], f[k2], ...}`.

**Features**: an invalid list element gives `Keys::invrl` and leaves the call
unevaluated. The reference has no level argument (`Keys[a, 2]` is the `f` form
with `f = 2`), and neither does Mathilda.

```mathematica
In[1]:= Keys[<|"a" -> 1, "b" -> 2|>]
Out[1]= {"a", "b"}

In[2]:= Keys[<|"a" -> 1, "b" -> 2|>, f]
Out[2]= {f["a"], f["b"]}

In[3]:= Keys[{<|"a" -> 1|>, <|"b" -> 2, "c" -> 3|>}]
Out[3]= {{"a"}, {"b", "c"}}
```

A wrong argument count prints Keys::argt; an atom argument prints Keys::invrl.

## Values
Gives the list of values of an association (or a list of rules).
- `Values[assoc]` gives `{v1, v2, ...}`; also accepts a rule or a list of rules.
- `Values[{assoc1, assoc2, ...}]` threads like `Keys`.
- `Values[assoc, f]` wraps each value: `{f[v1], f[v2], ...}`.

**Features**: same threading and error rules as `Keys`.

```mathematica
In[1]:= Values[<|"a" -> 1, "b" -> 2|>]
Out[1]= {1, 2}

In[2]:= Values[<|"a" -> 1, "b" -> 2|>, f]
Out[2]= {f[1], f[2]}

In[3]:= Values[{<|"a" -> 1|>, {"b" -> 2}}]
Out[3]= {{1}, {2}}
```

A wrong argument count prints Values::argt; an atom argument prints Values::invrl (Values[x]).

## Lookup
A number or string, or a list holding something that is neither a rule nor an association
(`{a -> 1, b}`, `{{a, 1}}`), is `Lookup::invrl` and the call stays unevaluated.

Looks up the value stored under a key.
- `Lookup[assoc, key]` gives the value, or `Missing["KeyAbsent", key]`.
- `Lookup[assoc, key, default]` uses `default` when the key is absent.
- `Lookup[assoc, {k1, k2, ...}]` looks up several keys with a single hash-index
  build (`O(n + m)`).
  An element `Key[k]` of the key list is the literal key `k`, as in the
  single-key form. So `Lookup[a, Key /@ {{1, 1}, {2, 1}}, 0]` looks up the two
  list-valued keys (v0.6462).
- `Lookup[{a1, a2, ...}, key]` threads over a list of associations, extracting
  the key from each (a key/default thread through) — handy for pulling one field
  out of a column of records. The list may mix associations and lists of rules:
  `Lookup[{<|"a" -> 1|>, {"a" -> 3}, {}}, "a", 0]` gives `{1, 3, 0}`.
- Also accepts a bare list of rules (like `Keys`/`Values`).
- `Lookup[key][assoc]` is the operator form (see *Operator forms* in
  `functional-programming.md`); `Lookup[key, default][assoc]` is not one, as in
  the reference.

**Features**:
- `HoldAll`, as in the reference: the association and key are evaluated, the
  default only when a key is actually absent (once per absent key), so a
  default with side effects runs only when needed.

```mathematica
In[1]:= Lookup[<|"a" -> 1, "b" -> 2|>, "b"]
Out[1]= 2

In[2]:= Lookup[<|"a" -> 1|>, "z", 0]
Out[2]= 0

In[3]:= Lookup[{<|"a" -> 1, "b" -> 2|>, <|"a" -> 3|>}, "a", 0]
Out[3]= {1, 3}

In[4]:= Lookup[<|"a" -> 1|>, "a", Print["never printed"]; 0]
Out[4]= 1

In[5]:= Lookup["a"][<|"a" -> 7|>]
Out[5]= 7
```

## KeyExistsQ, KeyMemberQ, KeyFreeQ
`KeyExistsQ` tests whether a literal key is present. `KeyMemberQ` tests whether
some key matches a pattern; `KeyFreeQ` is its complement. All three accept an
association or a bare list of rules.
- `KeyExistsQ[assoc, key]`, `KeyMemberQ[assoc, patt]`, `KeyFreeQ[assoc, patt]`.
- Operator forms: `KeyExistsQ[key][assoc]`, `KeyMemberQ[patt][assoc]`,
  `KeyFreeQ[patt][assoc]`.

`PatternSequence`, `OrderlessPatternSequence`, `Longest`, `Shortest` and
`KeyValuePattern` in a key make it a pattern for `KeyMemberQ` / `KeyFreeQ`
(`KeyMemberQ[<|f[1, 2] -> 0|>, f[PatternSequence[1, 2]]]` is `True`).

**Features**:
- A pattern-free key keeps the O(1) index probe; a key containing a pattern
  construct (`_`, `x_h`, `Alternatives`, `Except`, `PatternTest`, `Condition`,
  ...) is matched against every key.
- `KeyExistsQ` never treats its key as a pattern: `KeyExistsQ[a, _]` looks for
  the literal key `_`, as in the reference.

```mathematica
In[1]:= KeyExistsQ[<|"a" -> 1|>, "a"]
Out[1]= True

In[2]:= KeyFreeQ[<|"a" -> 1|>, "b"]
Out[2]= True

In[3]:= KeyMemberQ[<|1 -> "x", "b" -> "y"|>, _Integer]
Out[3]= True

In[4]:= KeyFreeQ[<|"a" -> 1|>, _Integer]
Out[4]= True

In[5]:= KeyExistsQ[<|"a" -> 1|>, _]
Out[5]= False
```

## KeyDrop
`KeyDrop[5, "a"]` (an atom) is `KeyDrop::invrl`.

Gives an association with the specified key or keys removed (order preserved).

A List of rules is accepted and answered as a List of rules
(`KeyDrop[{"a" -> 1, "b" -> 2}, "a"]` is `{"b" -> 2}`); so for `KeyTake`.

```mathematica
In[1]:= KeyDrop[<|"a" -> 1, "b" -> 2, "c" -> 3|>, "b"]
Out[1]= <|"a" -> 1, "c" -> 3|>

In[2]:= KeyDrop[<|"a" -> 1, "b" -> 2, "c" -> 3|>, {"a", "c"}]
Out[2]= <|"b" -> 2|>
```

`KeyDrop` (like `KeyTake`) also threads over a list of associations — dropping
the keys from each record:

```mathematica
In[3]:= KeyDrop[{<|"a" -> 1, "b" -> 2|>, <|"a" -> 3, "b" -> 4|>}, "b"]
Out[3]= {<|"a" -> 1|>, <|"a" -> 3|>}
```

## KeyTake
- `KeyTake[assoc, {k1, k2, ...}]` gives the association of only the specified
  keys, **in the requested order**.
- `KeyTake[{assoc1, ...}, keys]` threads over a list of associations.

A List of rules is accepted and answered as a List of rules.

**Features**
- Matches the reference: absent keys are skipped, and a key requested more
  than once is placed at its last occurrence (`{"c", "a", "c"}` gives
  `<|"a" -> .., "c" -> ..|>`).
- `O(n + m)`: the association's entries are hash-indexed once; `RuleDelayed`
  entries stay delayed.

```mathematica
In[1]:= KeyTake[<|"a" -> 1, "b" -> 2, "c" -> 3|>, {"c", "a"}]
Out[1]= <|"c" -> 3, "a" -> 1|>

In[2]:= KeyTake[{<|"a" -> 1, "b" -> 2|>, <|"a" -> 3, "b" -> 4|>}, {"a"}]
Out[2]= {<|"a" -> 1|>, <|"a" -> 3|>}
```

## KeyUnion
`KeyUnion[{assoc1, assoc2, ...}]` pads every association to the union of all
their keys (in first-appearance order), filling a key absent from an
association with `Missing["KeyAbsent", key]`. The result is the list of
equalised associations — a common preparation step before row-wise or tabular
processing. Hash-indexed: the union and every rebuild are `O(n)`.

A present entry is carried over whole, so a `RuleDelayed` stays delayed.

```mathematica
In[1]:= KeyUnion[{<|"a" -> 1, "b" -> 2|>, <|"b" -> 3, "c" -> 4|>}]
Out[1]= {<|"a" -> 1, "b" -> 2, "c" -> Missing["KeyAbsent", "c"]|>,
         <|"a" -> Missing["KeyAbsent", "a"], "b" -> 3, "c" -> 4|>}

In[2]:= KeyUnion[{<|"a" -> 1|>, <|"b" -> 2|>}, 0 &]
Out[2]= {<|"a" -> 1, "b" -> 0|>, <|"a" -> 0, "b" -> 2|>}
```

- `KeyUnion[{...}, f]` fills an absent key `k` with `f[k]` instead of `Missing`.
- The list may also hold rules and lists of rules.

## KeyValueMap
Applies `f` to each key–value pair, giving `{f[k1, v1], f[k2, v2], ...}`.

```mathematica
In[1]:= KeyValueMap[f, <|a -> 1, b -> 2|>]
Out[1]= {f[a, 1], f[b, 2]}

In[2]:= KeyValueMap[Plus, <|1 -> 10, 2 -> 20|>]
Out[2]= {11, 22}
```

## AssociationThread
Builds an association from parallel key and value lists.

```mathematica
In[1]:= AssociationThread[{"a", "b"}, {1, 2}]
Out[1]= <|"a" -> 1, "b" -> 2|>

In[2]:= AssociationThread[{"a", "b"} -> {1, 2}]
Out[2]= <|"a" -> 1, "b" -> 2|>

In[3]:= AssociationThread[{a, b, c} -> True]
Out[3]= <|a -> True, b -> True, c -> True|>
```

A value that is not a list is given to every key. Lists of different lengths
emit `AssociationThread::idim` and leave the call unevaluated.

## Counts
Tallies each distinct element of a list, giving `<|element -> count, ...|>`.
Hash-indexed: a single `O(n)` pass. Over an association it tallies the values.

```mathematica
In[1]:= Counts[{1, 2, 2, 3, 3, 3}]
Out[1]= <|1 -> 1, 2 -> 2, 3 -> 3|>

In[2]:= Counts[<|"a" -> 1, "b" -> 1, "c" -> 2|>]
Out[2]= <|1 -> 2, 2 -> 1|>
```

> **Packed arrays.** Over a packed list or an `NDArray`, `Counts` keys on the
> raw machine words — the same count `Tally` does — and relabels the result as
> an `Association`, at one pass over the *distinct* values.

## GroupBy
Groups the elements of a list by the value of `f` applied to each element.
Hash-indexed grouping in `O(n)` plus the cost of `f`.
- `GroupBy[list, f, g]` applies the reducer `g` to each group (split-apply-combine).
- `GroupBy[list, keyfn -> valfn]` groups by `keyfn[x]` but collects `valfn[x]` in
  each group; `GroupBy[list, keyfn -> valfn, g]` then reduces — the full
  group / extract / reduce pipeline in one call.
- `GroupBy[assoc, f]` groups an association's **entries** by `f[value]` into
  sub-associations (keys preserved); `GroupBy[assoc, f, g]` reduces each
  sub-association (so `GroupBy[assoc, f, Total]` composes with value-threading
  `Total`). Distinct from `GroupBy[records, Key["field"]]`, which groups a
  *list* of record-associations by a field.
- `GroupBy[list, {f1, f2, ...}]` groups at several levels, giving nested
  associations (group by `f1`, then each group by `f2`, ...);
  `GroupBy[list, {f1, f2, ...}, g]` applies the reducer `g` at the innermost
  level only. A level written `keyfn -> valfn` transforms the elements the next
  level sees, as in the reference.

```mathematica
In[1]:= GroupBy[{1, 2, 3, 4, 5, 6}, EvenQ]
Out[1]= <|False -> {1, 3, 5}, True -> {2, 4, 6}|>

In[2]:= GroupBy[Range[10], EvenQ, Total]
Out[2]= <|False -> 25, True -> 30|>

In[3]:= GroupBy[{{"x", 1}, {"y", 2}, {"x", 3}}, First -> Last, Total]
Out[3]= <|"x" -> 4, "y" -> 2|>

In[4]:= GroupBy[{1, 2, 3, 4, 5, 6}, {EvenQ, # > 3 &}]
Out[4]= <|False -> <|False -> {1, 3}, True -> {5}|>, True -> <|False -> {2}, True -> {4, 6}|>|>

In[5]:= GroupBy[{1, 2, 3, 4, 5, 6}, {EvenQ, # > 3 &}, Total]
Out[5]= <|False -> <|False -> 4, True -> 5|>, True -> <|False -> 2, True -> 10|>|>

In[4]:= GroupBy[<|"a" -> 1, "b" -> 2, "c" -> 3, "d" -> 4|>, EvenQ]
Out[4]= <|False -> <|"a" -> 1, "c" -> 3|>, True -> <|"b" -> 2, "d" -> 4|>|>

In[5]:= GroupBy[<|"a" -> 1, "b" -> 2, "c" -> 3, "d" -> 4|>, EvenQ, Total]
Out[5]= <|False -> 4, True -> 6|>
```

## Gather
Gathers identical elements into sublists, in order of each element's first
occurrence; within a sublist elements keep their input order. Equal elements are
collected from anywhere in the list, not only from adjacent runs — this is the
difference from [`Split`](structural-manipulation.md#split). Equivalent to
`GatherBy[list, Identity]`, and implemented on the same grouping engine
(hash-indexed, O(n)) with the identity key applied directly rather than as `n`
`Identity[x]` applications.

The default equivalence is `SameQ`, which treats approximate numbers that differ
only within `` Internal`$SameQTolerance `` (the last binary digit) as the same:
`Gather[{0.1 + 0.2, 0.3}]` is `{{0.3, 0.3}}`. The hash grouping is exact (a
tolerance that is not transitive cannot be hashed), so the exact groups whose keys
are `SameQ` are joined afterwards: the keys holding approximate numbers are sorted
by an order in which `SameQ` numbers tie and neighbours that are `SameQ` are
joined -- `O(g log g)` for `g` groups, nothing at all when fewer than two keys
hold an approximate number. A joined group keeps its elements in input order.
`GatherBy` compares its keys the same way.

`Gather[list, test]` takes the equivalence from `test`: each element joins the
first sublist whose first element `e` gives `test[e, elem] === True`, else it
opens a new sublist (O(n g) test calls for g sublists; a result other than
`True` never joins two elements).

```mathematica
In[1]:= Gather[{1, 7, 3, 7, 2, 3, 9}]
Out[1]= {{1}, {7, 7}, {3, 3}, {2}, {9}}

In[2]:= Gather[{a, b, a}]
Out[2]= {{a, a}, {b}}

In[3]:= Gather[{1, 2, 3, 4, 5}, Mod[#1, 2] == Mod[#2, 2] &]
Out[3]= {{1, 3, 5}, {2, 4}}

In[3]:= Gather[{}]
Out[3]= {}
```

Notes:
- Group order is first-occurrence order, not sorted order.
- Elements are grouped by structural identity (`expr_eq`), so `1` and `1.0` are
  distinct: `Gather[{1, 1.0}]` gives `{{1}, {1.0}}`.
- Anything other than a list (an association included), and any arity other than 1, is
  returned unevaluated.

## GatherBy
Gathers the elements with equal `f[element]` into sublists, in first-appearance
order (like `GroupBy` but returning the groups as a plain list of lists). An
association is left unevaluated: `Values[GroupBy[assoc, f]]` gives its entries
gathered by `f[value]`.
`GatherBy[list, {f1, f2, ...}]` gathers by `f1`, then each group by `f2`, and so
on, giving a nested list (audit GatherBy#1).

```mathematica
In[1]:= GatherBy[{1, 2, 3, 4, 5, 6}, EvenQ]
Out[1]= {{1, 3, 5}, {2, 4, 6}}

In[2]:= Values[GroupBy[<|"a" -> 1, "b" -> 2, "c" -> 3, "d" -> 4|>, EvenQ]]
Out[2]= {<|"a" -> 1, "c" -> 3|>, <|"b" -> 2, "d" -> 4|>}
```

## Merge
Combines several associations, applying `f` to the list of values collected for
each key (in first-seen key order). The first argument may be a list *or* an
association of associations. The list may also hold rules and lists of rules;
each rule contributes one value (`Merge[{a -> 1, a -> 2}, Total]` is `<|a -> 3|>`).

```mathematica
In[1]:= Merge[{<|"a" -> 1|>, <|"a" -> 2, "b" -> 3|>}, Total]
Out[1]= <|"a" -> 3, "b" -> 3|>

In[2]:= Merge[<|"g1" -> <|"a" -> 1|>, "g2" -> <|"a" -> 2, "b" -> 3|>|>, Total]
Out[2]= <|"a" -> 3, "b" -> 3|>

In[3]:= Merge[{"a" -> 1, "b" -> 2, "a" -> 3}, Total]
Out[3]= <|"a" -> 4, "b" -> 2|>
```

## KeyDropFrom
`KeyDropFrom[s, key]` and `KeyDropFrom[s, {keys}]` remove the keys from the
association held by the symbol `s`, modify `s` in place and return the new
association: the mutating twin of `KeyDrop`, as `AssociateTo` is of `Append`.
An absent key is ignored. Attributes `HoldFirst`, `Protected`. A symbol with no
value is `KeyDropFrom::rvalue`; a symbol holding something other than an
association leaves the call unevaluated.

`s[key] =.` on a symbol holding an association removes that key the same way
(the inverse of the `s[key] = v` sugar). In both directions a key written
`Key[k]` names the key `k`: `s[Key["q"]] = 1` stores `"q" -> 1`, as the lookup
`s[Key["q"]]` reads it.

```mathematica
In[1]:= as = <|"a" -> 1, "b" -> 2, "c" -> 3|>; KeyDropFrom[as, "b"]; as
Out[1]= <|"a" -> 1, "c" -> 3|>

In[2]:= as["a"] =.; as
Out[2]= <|"c" -> 3|>
```

## AssociateTo
A symbol with no value is `AssociateTo::rvalue`.

Adds or updates key–value pairs in the association held by a symbol, modifying
the symbol in place (like `AppendTo`). Has attribute `HoldFirst`.

An association of new entries merges like the List of its rules:
`AssociateTo[a, <|"y" -> 2|>]`.

```mathematica
In[1]:= asc = <|"a" -> 1|>; AssociateTo[asc, "b" -> 2]; asc
Out[1]= <|"a" -> 1, "b" -> 2|>
```

**Cost.** `AssociateTo[a, k -> v]`, `AppendTo[a, k -> v]` (a new key) and
`a[[Key[k]]] = v` / `a["k"] = v` update the association *in place* when the
variable is its only owner, so a loop of n updates is O(n) in total (about
200 ns per update; 10^6 inserts take 0.25 s) instead of O(n^2). If anything
else holds the value -- a second variable (`b = a`), a saved `Block` value, an
enclosing expression -- the update copies and the other holder is unchanged.
`a = Append[a, k -> v]` (the pure form) still builds a new association each
time and stays O(n) per update; use `AppendTo` or `AssociateTo` in loops.

## Part assignment
Associations support in-place update through `Part`: `a[[key]] = val` updates an
existing key or adds a new one, `a[[Key[k]]] = val` targets a key explicitly,
and `a[[i]] = val` updates the i-th value positionally. `a[[All]] = val`,
`a[[i ;; j]] = val` and `a[[{k1, ...}]] = val` assign into every / spanned /
listed entry's value. Multi-index assignment descends into nested associations
and lists (`a[[k1, k2]] = val`).

```mathematica
In[1]:= a = <|"x" -> 1, "y" -> 2|>; a[["x"]] = 99; a
Out[1]= <|"x" -> 99, "y" -> 2|>

In[2]:= a[["z"]] = 5; a
Out[2]= <|"x" -> 99, "y" -> 2, "z" -> 5|>

In[3]:= n = <|"p" -> <|"q" -> 1|>|>; n[["p", "q"]] = 42; n
Out[3]= <|"p" -> <|"q" -> 42|>|>
```

## Min, Max, MinMax
`Min[assoc]` / `Max[assoc]` give the extreme values; `MinMax[assoc]` gives
`{min, max}` in one shot (the value-range, e.g. for plot bounds).

```mathematica
In[1]:= MinMax[<|"a" -> 3, "b" -> 1, "c" -> 9|>]
Out[1]= {1, 9}
```

An `Indeterminate` element makes the extremum `Indeterminate`: `Max[1, Indeterminate]`
and `MinMax[{Indeterminate, 1}]` (`{Indeterminate, Indeterminate}`; audit MinMax#2).

## Apply (@@)
`f @@ assoc` uses the association's **values** as `f`'s arguments —
`f @@ <|k1 -> v1, ...|>` is `f[v1, ...]` (so `Total[assoc]` is `Plus @@ assoc`,
and `Apply[List, assoc]` is `Values[assoc]`).

```mathematica
In[1]:= Plus @@ <|"a" -> 1, "b" -> 2, "c" -> 3|>
Out[1]= 6

In[2]:= Apply[List, <|"a" -> 1, "b" -> 2|>]
Out[2]= {1, 2}
```

## Mean
`Mean[assoc]` averages the association's values (like `Total`/`Min`/`Max`).

```mathematica
In[1]:= Mean[<|"a" -> 2, "b" -> 4, "c" -> 6|>]
Out[1]= 4
```

## Median, Variance, StandardDeviation
The rest of the descriptive-statistics family reduces over an association's
values too, matching `Mean`.

```mathematica
In[1]:= Median[<|"a" -> 1, "b" -> 3, "c" -> 5|>]
Out[1]= 3

In[2]:= Variance[<|"a" -> 2, "b" -> 4, "c" -> 6|>]
Out[2]= 4

In[3]:= StandardDeviation[<|"a" -> 2, "b" -> 4, "c" -> 6|>]
Out[3]= 2
```

## Accumulate, Differences, Ratios
These windowed transforms act on the values but — unlike `Total`,
which collapses — keep the association shape. `Accumulate[assoc]` gives the
running totals with every key retained; `Differences[assoc]` and `Ratios[assoc]`
give the successive differences / ratios, keyed by the trailing key of each pair
(so the leading key drops, `n` entries → `n - 1`). `Fold` and `FoldList` leave an
association unevaluated; fold over `Values[assoc]`.

```mathematica
In[1]:= Accumulate[<|"a" -> 1, "b" -> 2, "c" -> 3|>]
Out[1]= <|"a" -> 1, "b" -> 3, "c" -> 6|>

In[2]:= Differences[<|"a" -> 1, "b" -> 4, "c" -> 9|>]
Out[2]= <|"b" -> 3, "c" -> 5|>

In[3]:= Ratios[<|"a" -> 1, "b" -> 2, "c" -> 6|>]
Out[3]= <|"b" -> 2, "c" -> 3|>

In[4]:= FoldList[Times, Values[<|"a" -> 2, "b" -> 3, "c" -> 4|>]]
Out[4]= {2, 6, 24}
```

## Tally, Commonest
`Tally[assoc]` tallies the association's values as `{value, count}` pairs, and
`Commonest[assoc]` returns the most frequent value(s) — the value-oriented
siblings of `Counts` / `CountsBy`.

```mathematica
In[1]:= Tally[<|"a" -> 1, "b" -> 1, "c" -> 2|>]
Out[1]= {{1, 2}, {2, 1}}

In[2]:= Commonest[<|"a" -> 1, "b" -> 1, "c" -> 2|>]
Out[2]= {1}
```

## TakeWhile, LengthWhile
Act on the leading run of **values**. `TakeWhile[assoc, crit]` keeps the leading
entries whose value satisfies `crit` (keys preserved); `LengthWhile[assoc, crit]`
counts them. (See functional-programming for the list forms.)

```mathematica
In[1]:= TakeWhile[<|"a" -> 1, "b" -> 2, "c" -> 5, "d" -> 1|>, # < 3 &]
Out[1]= <|"a" -> 1, "b" -> 2|>

In[2]:= LengthWhile[<|"a" -> 1, "b" -> 2, "c" -> 5|>, # < 3 &]
Out[2]= 2
```

## Cases, Count, DeleteCases
Pattern operations act on the **values** of an association. `Cases` returns the
list of matching values, `Count` their number, and `DeleteCases` returns the
association with the matching-value entries removed.

```mathematica
In[1]:= Cases[<|"a" -> 1, "b" -> 2, "c" -> 3|>, x_ /; x > 1]
Out[1]= {2, 3}

In[2]:= Count[<|"a" -> 1, "b" -> 2, "c" -> 3|>, x_ /; x > 1]
Out[2]= 2

In[3]:= DeleteCases[<|"a" -> 1, "b" -> 2, "c" -> 3|>, x_ /; x > 1]
Out[3]= <|"a" -> 1|>
```

## Top-N by value (TakeLargest, TakeSmallest)
`TakeLargest[assoc, n]` / `TakeSmallest[assoc, n]` return the `n` entries with
the largest / smallest values (as an association, ranked). `TakeLargestBy` /
`TakeSmallestBy` rank by `f` of each value. Ties are stable, for lists and
associations alike: of two equal keys the one that comes first wins the tie and
is listed first, and numbers tie by value (`3` and `3.` are equal keys).

```mathematica
In[1]:= TakeLargest[<|"a" -> 3, "b" -> 9, "c" -> 1, "d" -> 6|>, 2]
Out[1]= <|"b" -> 9, "d" -> 6|>
```

## Extremes by value (MaximalBy, MinimalBy)
`MaximalBy[assoc, f]` / `MinimalBy[assoc, f]` return the entries whose value
maximises / minimises `f` (all ties), as an association.

```mathematica
In[1]:= MaximalBy[<|"a" -> 1, "b" -> 3, "c" -> 3|>, Identity]
Out[1]= <|"b" -> 3, "c" -> 3|>
```

## DeleteMissing

- A BigInt level is past any depth and acts as `Infinity` (audit DeleteMissing#1).
Removes `Missing[...]` elements — the natural cleanup after a multi-key
`Lookup`. Over an association it drops entries whose value is `Missing[...]`.

- `DeleteMissing[expr, n]` removes `Missing[...]` at levels 1 through `n`
  (`n` a positive integer or `Infinity`); association values count as one level
  below the association.
- `DeleteMissing[expr, n, d]` removes the elements at levels 1..`n` that contain
  a `Missing[...]` at depth `d` or less (`d = 0`: the element itself). Levels are
  processed deepest first, so a sublist emptied at a deeper level is kept.
- A first argument that is not a list or an association gives
  `DeleteMissing::invrp`.

```mathematica
In[1]:= DeleteMissing[Lookup[<|"a" -> 1, "b" -> 2|>, {"a", "z", "b"}]]
Out[1]= {1, 2}

In[2]:= DeleteMissing[{1, {Missing[], 2}}, 2]
Out[2]= {1, {2}}

In[3]:= DeleteMissing[{{1, Missing[]}, {2}}, 1, 1]
Out[3]= {{2}}
```

## DeleteDuplicates
Over an association, keeps the first entry for each distinct value and returns
an association (values are compared, keys along for the ride). Hash-indexed: a
single `O(n)` pass.

```mathematica
In[1]:= DeleteDuplicates[<|"a" -> 1, "b" -> 1, "c" -> 2, "d" -> 2, "e" -> 3|>]
Out[1]= <|"a" -> 1, "c" -> 2, "e" -> 3|>
```

## DeleteDuplicatesBy
`DeleteDuplicatesBy[expr, f]` keeps the first element for each distinct
`f[element]`, preserving order. Over an association, `f` is applied to the
values and the surviving entries keep their keys.

```mathematica
In[1]:= DeleteDuplicatesBy[{1, 12, 3, 14, 5}, EvenQ]
Out[1]= {1, 12}

In[2]:= DeleteDuplicatesBy[<|"a" -> 1, "b" -> 12, "c" -> 3|>, EvenQ]
Out[2]= <|"a" -> 1, "b" -> 12|>
```

## ReplacePart
`ReplacePart[assoc, {Key[k]} -> v]` (or bare `Key[k]`, or a positional `i`)
replaces the value at that key; several positions may be given at once. It is
replace-only — an absent key is left unchanged (unlike Part assignment, which
would add it).

```mathematica
In[1]:= ReplacePart[<|"a" -> 1, "b" -> 2, "c" -> 3|>, {{Key["a"]} -> 10, {Key["c"]} -> 30}]
Out[1]= <|"a" -> 10, "b" -> 2, "c" -> 30|>
```

## Delete
`Delete[expr, {}]` is `expr`: `{}` is an empty list of positions, so
`Delete[l, Position[l, 0]]` with no zeros deletes nothing (v0.586); `{{}}` is the
path to the whole expression.

A position repeated in a list of positions names one part and deletes it once:
`Delete[Range[5], {{2}, {2}}]` is `{1, 3, 4, 5}` (before v0.6632 the 3 that
slid into position 2 was deleted too).

`Delete[assoc, {Key[k]}]` removes an entry by key position; a nested position
(`{Key[k1], Key[k2]}`) descends into inner associations, and a list of positions
(`{{Key[k1]}, {Key[k2]}}`) removes several. (`KeyDrop` is the key-oriented
equivalent.)

```mathematica
In[1]:= Delete[<|"a" -> 1, "b" -> 2, "c" -> 3|>, {Key["b"]}]
Out[1]= <|"a" -> 1, "c" -> 3|>

In[2]:= Delete[<|"a" -> <|"x" -> 5, "y" -> 6|>|>, {Key["a"], Key["x"]}]
Out[2]= <|"a" -> <|"y" -> 6|>|>
```

## MapAt
`MapAt[f, assoc, key]` (or `Key[k]`, a positional index, or a nested position
`{Key[k1], Key[k2]}`) applies `f` to the value at that position — composing with
the `{Key[k]}` positions `Position` returns. `All`, `Span` and the head index `0`
address the entry list, as they do for a `List`. An absent key or an
out-of-range index leaves `MapAt` unevaluated. `ReplaceAt` accepts exactly the
same association positions.

```mathematica
In[1]:= MapAt[#^2 &, <|"a" -> 3, "b" -> 4|>, "b"]
Out[1]= <|"a" -> 3, "b" -> 16|>

In[2]:= p = <|"a" -> 1, "b" -> 9|>; MapAt[-# &, p, First[Position[p, 9]]]
Out[2]= <|"a" -> 1, "b" -> -9|>

In[3]:= MapAt[f, <|"a" -> 1, "b" -> 2|>, All]
Out[3]= <|"a" -> f[1], "b" -> f[2]|>

In[4]:= MapAt[f, <|"a" -> 1, "b" -> 2, "c" -> 3|>, 1 ;; 2]
Out[4]= <|"a" -> f[1], "b" -> f[2], "c" -> 3|>

In[5]:= ReplaceAt[<|"a" -> 1, "b" -> 2|>, 1 -> 9, Key["a"]]
Out[5]= <|"a" -> 9, "b" -> 2|>
```

## Position
`Position[assoc, patt]` gives the positions of matches inside the **values** as
`{Key[k], subpos...}` (the reference semantics), descending into nested values; the
positions round-trip through `Part`/`Extract`.

```mathematica
In[1]:= Position[<|"a" -> 1, "b" -> 2, "c" -> 1|>, 1]
Out[1]= {{Key["a"]}, {Key["c"]}}

In[2]:= Position[<|"a" -> {1, 2}, "b" -> 3, "c" -> 1|>, 1]
Out[2]= {{Key["a"], 1}, {Key["c"]}}

In[3]:= Extract[<|"a" -> {10, 20}|>, {Key["a"], 2}]
Out[3]= 20
```

`FirstPosition[assoc, patt]` returns the first such `{Key[k], subpos...}` (or
`Missing["NotFound"]` / a supplied default), sharing this Key-remapping with
`Position`.

## Predicate tests on values (AllTrue, AnyTrue, NoneTrue, MemberQ)
Predicate tests apply to the **values** of an association (and to the elements
of a list). `AllTrue`/`AnyTrue`/`NoneTrue` are left unevaluated if a test
result is neither `True` nor `False`.

```mathematica
In[1]:= AllTrue[<|"a" -> 2, "b" -> 4|>, EvenQ]
Out[1]= True

In[2]:= AnyTrue[{1, 3, 4}, EvenQ]
Out[2]= True

In[3]:= NoneTrue[{1, 3, 5}, EvenQ]
Out[3]= True

In[4]:= MemberQ[<|"a" -> 1, "b" -> 2|>, 2]
Out[4]= True
```

## Map, Select
`Map` and `Select` thread over the **values** of an association, preserving keys
(matching the reference semantics) — `Map[f, <|k -> v|>]` gives `<|k -> f[v]|>`, and
`Select` keeps the entries whose value satisfies the predicate.

```mathematica
In[1]:= Map[#^2 &, <|"x" -> 3, "y" -> 4|>]
Out[1]= <|"x" -> 9, "y" -> 16|>

In[2]:= Select[<|"a" -> 1, "b" -> 2, "c" -> 3|>, # > 1 &]
Out[2]= <|"b" -> 2, "c" -> 3|>
```

## Sort, SortBy, Total, Min, Max, Join
Ordering and aggregation act on the **values** of an association: `Sort` orders
the entries by value and `SortBy[assoc, f]` by `f` of each value (keys follow),
while `Total`/`Min`/`Max` reduce over the values. `Join` merges associations
(later values win).
- `Sort[assoc, p]` / `Sort[list, p]` order with the ordering function `p`.
- `SortBy[coll, f, p]` compares the `f`-values with `p`; `SortBy[coll, f]`
  breaks ties by the canonical order of the elements (entries, for an
  association), `SortBy[coll, {f1, f2, ...}]` by input position.
- `Ordering[assoc]`, `Ordering[assoc, n]`, `Ordering[assoc, n, p]` give
  positions over the values.
- `ReverseSort[assoc]` is descending with ties kept in input order;
  `ReverseSort[coll, p]` is `Reverse[Sort[coll, p]]`;
  `ReverseSortBy[coll, f, p]` is `SortBy[coll, f, p[#2, #1] &]`.

**Features**
- With an ordering function, the sort is the reference's top-down merge sort
  (the merge keeps the left element unless `p[left, right]` is `False` or
  `-1`), so ties under a strict `p` such as `Greater` land exactly where
  the reference puts them. `Ordering[..., p]` and `KeySort[assoc, p]` share it.

```mathematica
In[1]:= Sort[<|"a" -> 3, "b" -> 1, "c" -> 2|>]
Out[1]= <|"b" -> 1, "c" -> 2, "a" -> 3|>

In[2]:= SortBy[<|"a" -> {9}, "b" -> {1}|>, First]
Out[2]= <|"b" -> {1}, "a" -> {9}|>

In[3]:= Total[<|"a" -> 3, "b" -> 1, "c" -> 2|>]
Out[3]= 6

In[4]:= Join[<|"a" -> 1, "b" -> 2|>, <|"b" -> 3, "c" -> 4|>]
Out[4]= <|"a" -> 1, "b" -> 3, "c" -> 4|>

In[5]:= Sort[<|"a" -> 2, "b" -> 3, "c" -> 1|>, Greater]
Out[5]= <|"b" -> 3, "a" -> 2, "c" -> 1|>

In[6]:= SortBy[<|"a" -> {1, 2}, "b" -> {0, 5}, "c" -> {1, 1}|>, First, Greater]
Out[6]= <|"a" -> {1, 2}, "c" -> {1, 1}, "b" -> {0, 5}|>

In[7]:= Ordering[<|"a" -> 2, "b" -> 2, "c" -> 1|>, All, Greater]
Out[7]= {2, 1, 3}

In[8]:= ReverseSort[<|"a" -> 2, "b" -> 2, "c" -> 1|>]
Out[8]= <|"a" -> 2, "b" -> 2, "c" -> 1|>
```

## KeySort
- `KeySort[assoc]` sorts an association into canonical key order.
- `KeySort[assoc, p]` sorts the entries by key using the ordering function `p`.

**Features**
- `KeySort[assoc, p]` orders the keys exactly as `Sort[Keys[assoc], p]` would
  (the shared merge sort), so a `p` that does not evaluate to `False`/`-1`
  leaves the order alone, as in the reference.

```mathematica
In[1]:= KeySort[<|"c" -> 3, "a" -> 1, "b" -> 2|>]
Out[1]= <|"a" -> 1, "b" -> 2, "c" -> 3|>

In[2]:= KeySort[<|"c" -> 1, "a" -> 2, "b" -> 3|>, -Order[#1, #2] &]
Out[2]= <|"c" -> 1, "b" -> 3, "a" -> 2|>
```

## KeySortBy
Sorts an association by `f` applied to each key (stable on ties).

```mathematica
In[1]:= KeySortBy[<|"bbb" -> 1, "a" -> 2, "cc" -> 3|>, StringLength]
Out[1]= <|"a" -> 2, "cc" -> 3, "bbb" -> 1|>
```

## KeyMap
Applies `f` to every key, keeping values. Keys that collide collapse with
last-value-wins.

A `RuleDelayed` entry keeps its head: `KeyMap[f, <|x :> e|>]` is
`<|f[x] :> e|>`, `e` unevaluated.

```mathematica
In[1]:= KeyMap[f, <|1 -> 10, 2 -> 20|>]
Out[1]= <|f[1] -> 10, f[2] -> 20|>
```

## KeySelect
Keeps the entries whose **key** satisfies the predicate.

```mathematica
In[1]:= KeySelect[<|1 -> 10, 2 -> 20, 3 -> 30|>, EvenQ]
Out[1]= <|2 -> 20|>
```

## CountsBy
Tallies elements of a list by `f[element]`, giving `<|f[x] -> count, ...|>`.
Hash-indexed, `O(n)`.

```mathematica
In[1]:= CountsBy[Range[10], EvenQ]
Out[1]= <|False -> 5, True -> 5|>
```

## PositionIndex
Maps each distinct element of a list to the list of 1-based positions where it
occurs — `<|value -> {positions}|>`. Hash-indexed, `O(n)`.

`PositionIndex[assoc]` maps each distinct value to the list of keys at which
it occurs.

```mathematica
In[1]:= PositionIndex[{a, b, a, c, a, b}]
Out[1]= <|a -> {1, 3, 5}, b -> {2, 6}, c -> {4}|>

In[2]:= PositionIndex[<|"a" -> x, "b" -> y, "c" -> x|>]
Out[2]= <|x -> {"a", "c"}, y -> {"b"}|>
```

## AssociationMap
Builds `<|k1 -> f[k1], k2 -> f[k2], ...|>` from a list of keys.
- `AssociationMap[f, assoc]` applies `f` to each rule `k -> v`; each result may
  be a rule, a list of rules, an association, or `{}`/`Nothing` (dropped), and
  together they form the new association (last value wins on a repeated key).
  Any other result gives `AssociationMap::invrlf`.

Over an association, `f` is applied to each entry as it is: a `RuleDelayed`
entry stays delayed and its value unevaluated
(`AssociationMap[Identity, <|a :> 1 + 1|>]` is `<|a :> 1 + 1|>`).

```mathematica
In[1]:= AssociationMap[#^2 &, {1, 2, 3, 4}]
Out[1]= <|1 -> 1, 2 -> 4, 3 -> 9, 4 -> 16|>

In[2]:= AssociationMap[Reverse, <|"a" -> 1, "b" -> 2|>]
Out[2]= <|1 -> "a", 2 -> "b"|>
```

## Iterating an association
Iterator-driven builtins (`Table`, `Do`, `Sum`, `Product`) walk an association's
**values** when given `{var, assoc}`.

```mathematica
In[1]:= Table[v^2, {v, <|"a" -> 2, "b" -> 3|>}]
Out[1]= {4, 9}

In[2]:= Sum[v, {v, <|"a" -> 10, "b" -> 20|>}]
Out[2]= 30
```

## Design notes: value threading

A unifying principle runs through the association operations above: **functions
that consume or reduce a collection operate on an association's values, keeping
keys aligned**, matching the reference.

- Element-wise (`Map`, `Select`) return an association: `Map[f, <|k -> v|>]` is `<|k -> f[v]|>`.
- Reductions (`Total`, `Min`, `Max`, `Mean`) return a scalar over the values — and are
  defined to be exactly the list reduction over `Values[assoc]`, so empty-collection and
  edge behaviour is identical to the list case (`Total[<||>]` behaves as `Total[{}]`).
- Ordering (`Sort`, `SortBy`, `ReverseSort`, `MaximalBy`, `TakeLargest`) reorders/selects
  entries by value, keeping the entries intact.
- Pattern/predicate ops (`Cases`, `Count`, `DeleteCases`, `MemberQ`, `AllTrue`, `SelectFirst`,
  `FirstCase`) test the values; `Cases`/`SelectFirst`/`FirstCase` return the matching values,
  while `DeleteCases`/`Select` return the surviving entries as an association.

Because these all thread through a single shared helper (`assoc_apply_over_values`)
or the same key-preserving rebuild, they compose predictably into pipelines —
e.g. `ReverseSort[GroupBy[txns, First, Total[#[[All, 2]]] &]]` groups, reduces
and ranks in one expression (see [`../../../examples/association-showcase.md`](../../../examples/association-showcase.md)).

## Append, Prepend
- `Append[assoc, rule]` / `Prepend[assoc, rule]` add an entry at the end / the
  front; `rule` may also be a list of rules or an association.
- `AppendTo[a, rule]` / `PrependTo[a, rule]` do the same and assign back to `a`.

**Features**
- As in the reference, an existing entry with the same key is **moved**: it is
  removed from its old position and the new value is placed at the end
  (`Append`) or the front (`Prepend`).
- A non-rule element leaves `Append`/`Prepend` unevaluated; `AppendTo[a, 5]`
  assigns the unevaluated `Append[a, 5]`, exactly like the reference.
- `O(n + m)`: membership is tested through an indexed association of the new
  rules.

```mathematica
In[1]:= Append[<|"a" -> 1, "b" -> 2|>, "c" -> 3]
Out[1]= <|"a" -> 1, "b" -> 2, "c" -> 3|>

In[2]:= Append[<|"a" -> 1, "b" -> 2|>, "a" -> 9]
Out[2]= <|"b" -> 2, "a" -> 9|>

In[3]:= Prepend[<|"a" -> 1, "b" -> 2|>, "b" -> 9]
Out[3]= <|"b" -> 9, "a" -> 1|>
```

## Part (reading an association)
- `assoc[[i]]`, `assoc[["k"]]`, `assoc[[Key[k]]]` give one value.
- `assoc[[All]]`, `assoc[[m ;; n ;; s]]` give a sub-association.
- `assoc[[{i, j, ...}]]` and `assoc[[{"k1", Key[k2], ...}]]` give a
  sub-association in the requested order.
- Deeper indices apply to the selected values: `assoc[[All, 1]]`,
  `assoc[[All, "x"]]`, `list[[All, Key[k]]]`.
- `assoc[key]` (the accessor) takes a **literal** key: it does not unwrap
  `Key[...]`.

**Features**
- An absent key gives `Missing["KeyAbsent", spec]` with the spec as written:
  `<|"a" -> 1|>[[Key["b"]]]` is `Missing["KeyAbsent", Key["b"]]`; inside a key
  list it becomes the entry `k -> Missing[...]`.
- As in the reference, the Part stays unevaluated for a position out of range,
  a span running off either end (an empty span just inside, such as `3 ;; 2`,
  gives `<||>`), positions mixed with keys, a bare symbol or real as the spec,
  or a deeper index that fails on any selected value. (the reference also prints
  `Part::partw`, `Part::take`, `Part::pmix`, `Part::pkspec1` or `Part::partd`;
  Mathilda does not print these messages.)
- Sub-associations share their entries with the source, so `RuleDelayed`
  values stay delayed.

```mathematica
In[1]:= <|"a" -> 1, "b" -> 2, "c" -> 3, "d" -> 4|>[[2 ;; 3]]
Out[1]= <|"b" -> 2, "c" -> 3|>

In[2]:= <|"a" -> 1, "b" -> 2, "c" -> 3, "d" -> 4|>[[{-1, 1}]]
Out[2]= <|"d" -> 4, "a" -> 1|>

In[3]:= <|"a" -> 1, "b" -> 2, "c" -> 3, "d" -> 4|>[[{"c", "z"}]]
Out[3]= <|"c" -> 3, "z" -> Missing["KeyAbsent", "z"]|>

In[4]:= <|"x" -> {1, 2}, "y" -> {3, 4}|>[[All, 1]]
Out[4]= <|"x" -> 1, "y" -> 3|>

In[5]:= <|"a" -> 1|>[Key["a"]]
Out[5]= Missing["KeyAbsent", Key["a"]]
```

## Catenate, Insert, Pick, Partition, Reverse on associations
- `Catenate[{assoc1, list2, ...}]` and `Catenate[assoc]` take each
  association's **values**, giving a List.
- `Insert[assoc, rule(s), pos]` inserts at an integer position, a key, `Key[k]`,
  `{pos}` or `{{pos1}, {pos2}, ...}`; `{p, i, ...}` inserts into the value at `p`.
- `Pick[assoc, {sel1, ...}]` / `Pick[assoc, sel, patt]` pick entries by position,
  testing the values' selectors.
- `Partition[assoc, n]` stays unevaluated.
- `Reverse[assoc, levels]` descends into values below level 1.

**Features**
- `Insert` removes an existing entry with the inserted key, so the new position
  wins; a non-rule element returns the association unchanged, and an
  out-of-range position or absent key leaves the call unevaluated
  (the reference).
- An association used as a `Pick` selector is atomic: the whole expression if
  it matches the pattern, else `Sequence[]`, as in the reference (it no longer
  builds malformed `Rule[]` nodes).

```mathematica
In[1]:= Catenate[{<|"a" -> 1|>, <|"b" -> 2|>}]
Out[1]= {1, 2}

In[2]:= Insert[<|"a" -> 1, "b" -> 2, "c" -> 3|>, "d" -> 4, Key["b"]]
Out[2]= <|"a" -> 1, "d" -> 4, "b" -> 2, "c" -> 3|>

In[3]:= Insert[<|"a" -> 1, "b" -> 2, "c" -> 3|>, "a" -> 9, 3]
Out[3]= <|"b" -> 2, "a" -> 9, "c" -> 3|>

In[4]:= Pick[<|"a" -> 1, "b" -> 2, "c" -> 3|>, {True, False, True}]
Out[4]= <|"a" -> 1, "c" -> 3|>

In[5]:= Partition[<|"a" -> 1, "b" -> 2|>, 1]
Out[5]= Partition[<|"a" -> 1, "b" -> 2|>, 1]

In[6]:= Reverse[<|"x" -> {1, 2}, "y" -> {3, 4}|>, 2]
Out[6]= <|"x" -> {2, 1}, "y" -> {4, 3}|>
```

## KeyValuePattern
`KeyValuePattern[{k1 -> p1, ...}]` is a **pattern** that matches an association
(or a list of rules) containing keys matching `k1, ...` with values matching
`p1, ...`. Value patterns may bind, so associations can be destructured in rules
and used to filter records.

An element pattern that is not itself a rule -- `_Rule`, an `Alternatives`
of rules, a rule under a `Condition` -- is matched against each whole entry
(`MatchQ[<|"a" -> 1|>, KeyValuePattern[{_Rule}]]` is `True`).

```mathematica
In[1]:= MatchQ[<|"a" -> 1, "b" -> 2|>, KeyValuePattern[{"a" -> _}]]
Out[1]= True

In[2]:= Replace[<|"a" -> 5, "b" -> 2|>, KeyValuePattern[{"a" -> v_}] :> v]
Out[2]= 5

In[3]:= Cases[{<|"t" -> 1|>, <|"t" -> 2|>, <|"x" -> 3|>}, KeyValuePattern[{"t" -> _}]]
Out[3]= {<|"t" -> 1|>, <|"t" -> 2|>}
```

Requirements are matched with backtracking (so shared bound variables resolve),
and the pattern composes with a `/;` condition over its bindings:

```mathematica
In[4]:= Cases[{<|"p" -> 3|>, <|"p" -> 9|>}, KeyValuePattern[{"p" -> v_}] /; v > 5 :> v]
Out[4]= {9}
```

`KeyValuePattern` also works in function definitions, so associations can be
destructured directly in a rule's left-hand side:

```mathematica
In[4]:= area[KeyValuePattern[{"w" -> w_, "h" -> h_}]] := w h; area[<|"w" -> 3, "h" -> 4|>]
Out[4]= 12
```

## First, Last, Rest, Most, Take, Drop
Structural extractors follow the reference semantics on associations: `First`/`Last`
give the first/last **value**, while `Rest`/`Most`/`Take`/`Drop` slice **entries**
and return an association (order preserved). `First[expr, default]` and
`Last[expr, default]` return `default` when `expr` has no elements (an empty
association, empty list, or an atom) — this works for lists too.

A sequence spec out of range (`Drop[{a, b, c}, {1, 2^63 - 1}]`) is range-checked before any index buffer is sized, and the call stays unevaluated (audit Drop#1).

```mathematica
In[1]:= First[<|"a" -> 10, "b" -> 20|>]
Out[1]= 10

In[1b]:= First[<||>, 0]
Out[1b]= 0

In[2]:= Rest[<|"a" -> 10, "b" -> 20, "c" -> 30|>]
Out[2]= <|"b" -> 20, "c" -> 30|>

In[3]:= Take[<|"a" -> 1, "b" -> 2, "c" -> 3|>, 2]
Out[3]= <|"a" -> 1, "b" -> 2|>
```

## Arithmetic threading over associations
Listable functions (`Plus`, `Times`, `Power`, `Sqrt`, `Sin`, `Abs`, `N`,
`StringLength`, any user symbol with the `Listable` attribute, ...) map over
the values of association arguments, keeping the keys.
- Non-association arguments are repeated for every key: `<|a -> 1|> + 1` is
  `<|a -> 2|>`.
- Several association arguments must have the same keys **in the same order**;
  otherwise `Association::incmp` is issued and the call stays unevaluated (as in
  the reference, where `<|a -> 1, b -> 2|> + <|b -> 1, a -> 2|>` is also
  rejected).
- When a `List` argument is present too, List threading runs first, so the list
  is the outer level: `<|a -> 1, b -> 2|> + {10, 20}` is a list of two
  associations.
- `Total`, `Mean` and the other reductions over a *list* of associations
  follow from this (they reduce with `Plus`), while `Total[assoc]` and
  `Mean[assoc]` still reduce the values of a single association.
- A `RuleDelayed` entry of the first association stays delayed.

**Features**: the rule lives in the evaluator's Listable step
(`assoc_thread_listable`, `src/assoc_ops.c`). One pass classifies the
arguments, so calls with a `List` argument, or with neither kind, take exactly
the path they took before.

```mathematica
In[1]:= <|"a" -> 1, "b" -> 2|> + 10
Out[1]= <|"a" -> 11, "b" -> 12|>

In[2]:= 2 <|"a" -> 1, "b" -> 2|> + <|"a" -> 100, "b" -> 200|>
Out[2]= <|"a" -> 102, "b" -> 204|>

In[3]:= Sqrt[<|"a" -> 4, "b" -> 9|>]
Out[3]= <|"a" -> 2, "b" -> 3|>

In[4]:= <|"a" -> 1, "b" -> 2|> + {10, 20}
Out[4]= {<|"a" -> 11, "b" -> 12|>, <|"a" -> 21, "b" -> 22|>}

In[5]:= Total[{<|"a" -> 1, "b" -> 2|>, <|"a" -> 3, "b" -> 4|>}]
Out[5]= <|"a" -> 4, "b" -> 6|>

In[6]:= Mean[{<|"a" -> 1, "b" -> 2|>, <|"a" -> 3, "b" -> 4|>}]
Out[6]= <|"a" -> 2, "b" -> 3|>

In[7]:= <|"a" -> 1, "b" -> 2|> + <|"b" -> 1, "a" -> 2|>
Association::incmp: The arguments <|"a" -> 1, "b" -> 2|> and <|"b" -> 1, "a" -> 2|> in <|"a" -> 1, "b" -> 2|> + <|"b" -> 1, "a" -> 2|> are incompatible.
Out[7]= <|"a" -> 1, "b" -> 2|> + <|"b" -> 1, "a" -> 2|>
```

## Key
`Key[k]` names the key `k` of an association.
- `Key[k][assoc]` gives the value at `k`, or `Missing["KeyAbsent", k]`.
- `assoc[[Key[k]]]` and `Lookup[assoc, Key[k]]` read the key literally, which
  matters when `k` is an integer (not a position) or a list (not a list of
  keys). The accessor `assoc[Key[k]]` does not unwrap `Key` -- it looks up the
  key `Key[k]` -- as in the reference (audit Key#1).
- Key specs in `GroupBy`, `SortBy`, `JoinAcross`, `MapAt`,
  `ReplacePart` and `Extract` accept `Key[k]`.

**Features**: attributes `{Protected}`.

```mathematica
In[1]:= Key["b"][<|"a" -> 1, "b" -> 2|>]
Out[1]= 2

In[2]:= Lookup[<|1 -> "one", {1, 2} -> "pair"|>, Key[{1, 2}]]
Out[2]= "pair"

In[3]:= Key["z"][<|"a" -> 1|>]
Out[3]= Missing["KeyAbsent", "z"]
```

## Missing
`Missing[]`, `Missing["reason"]` and `Missing["reason", data]` represent missing
data. Key access on an absent key gives `Missing["KeyAbsent", k]`; `KeyUnion`
fills gaps with `Missing["KeyAbsent", k]` and `JoinAcross` with
`Missing["Unmatched"]` / `Missing["NotAvailable"]`.
- Test with [`MissingQ`](#missingq); remove with [`DeleteMissing`](#deletemissing).

**Features**: an inert head; attributes `{Protected}` (the reference also sets
`ReadProtected`, which no Mathilda builtin carries).

```mathematica
In[1]:= <|"a" -> 1|>["q"]
Out[1]= Missing["KeyAbsent", "q"]

In[2]:= Missing["NotAvailable"]
Out[2]= Missing["NotAvailable"]

In[3]:= DeleteMissing[{1, Missing["NotAvailable"], 3}]
Out[3]= {1, 3}
```

## MissingQ
`MissingQ[expr]` gives `True` if `expr` has head `Missing`, and `False`
otherwise.

**Features**: attributes `{Protected}`; any other argument count gives
`MissingQ::argx`.

```mathematica
In[1]:= MissingQ[Missing["KeyAbsent", "z"]]
Out[1]= True

In[2]:= MissingQ[<|"a" -> 1|>["z"]]
Out[2]= True

In[3]:= Select[{1, Missing[], 3}, Not @* MissingQ]
Out[3]= {1, 3}
```

## KeyIntersection
`KeyIntersection[{assoc1, assoc2, ...}]` restricts every association to the
keys common to all of them, in the key order of `assoc1`.
- Elements may also be rules or lists of rules.
- `KeyIntersection[{}]` is `{}`; anything else that is not a list of
  associations or rules gives `KeyIntersection::invar`.

Entries are carried over whole, so a `RuleDelayed` stays delayed.

**Features**: attributes `{Protected}`; `O(total size)` via the persistent key
index.

```mathematica
In[1]:= KeyIntersection[{<|"a" -> 1, "b" -> 2|>, <|"b" -> 3, "c" -> 4|>}]
Out[1]= {<|"b" -> 2|>, <|"b" -> 3|>}

In[2]:= KeyIntersection[{<|"a" -> 1, "b" -> 2|>, <|"b" -> 3, "a" -> 4|>}]
Out[2]= {<|"a" -> 1, "b" -> 2|>, <|"a" -> 4, "b" -> 3|>}
```

## KeyComplement
`KeyComplement[{assoc1, assoc2, ...}]` gives the entries of `assoc1` whose keys
occur in none of the other associations.
- Elements may also be rules or lists of rules; an empty list gives
  `KeyComplement::empt`.

**Features**: attributes `{Protected}`; `O(total size)`.

```mathematica
In[1]:= KeyComplement[{<|"a" -> 1, "b" -> 2, "c" -> 3|>, <|"b" -> 0|>, <|"c" -> 0|>}]
Out[1]= <|"a" -> 1|>
```

## Discard
A positive BigInt count drops every match; 0 or 4+ arguments are `Discard::argb`.

The complement of `Select`.
- `Discard[expr, crit]` drops the elements `e` for which `crit[e]` is `True`.
- `Discard[expr, crit, n]` drops only the first `n` of them (`n` a non-negative
  integer or `Infinity`).
- On an association `crit` tests the values and the surviving entries keep
  their keys; any other non-atomic expression keeps its head.

**Features**: attributes `{Protected}`. An atomic first argument gives
`Discard::normal`, a bad `n` gives `Discard::innf`. The operator form
`Discard[crit]` is provided by the generic curried-form mechanism.

```mathematica
In[1]:= Discard[{1, 2, 3, 4, 5, 6}, EvenQ]
Out[1]= {1, 3, 5}

In[2]:= Discard[<|"a" -> 1, "b" -> 2, "c" -> 4|>, EvenQ]
Out[2]= <|"a" -> 1|>

In[3]:= Discard[{1, 2, 3, 4, 5, 6}, EvenQ, 2]
Out[3]= {1, 3, 5, 6}
```

## CountDistinct
`CountDistinct[expr]` gives the number of distinct elements of `expr` (of its
values, for an association).

`CountDistinct[list, test]` counts the classes `DeleteDuplicates[list, test]`
keeps (`CountDistinct[{1, 1.}, Equal]` is `1`). A `Throw` from the
`CountDistinctBy` key function ends the call at once.

**Features**: attributes `{Protected}`; one hash pass, `O(n)`; elements are
distinct under `SameQ`, so `1` and `1.` count separately. An atomic argument
gives `CountDistinct::normal`.

```mathematica
In[1]:= CountDistinct[{1, 2, 1, 3, 2}]
Out[1]= 3

In[2]:= CountDistinct[<|"a" -> 1, "b" -> 1, "c" -> 2|>]
Out[2]= 2
```

## CountDistinctBy
`CountDistinctBy[expr, f]` gives the number of distinct values of `f[e]` over the
elements `e` of `expr` (the values, for an association).

**Features**: attributes `{Protected}`; `f` is applied once per element.

```mathematica
In[1]:= CountDistinctBy[{1, 2, 3, 4, 5}, EvenQ]
Out[1]= 2

In[2]:= CountDistinctBy[{"apple", "avocado", "banana"}, StringTake[#, 1] &]
Out[2]= 2
```

## SubsetQ
`SubsetQ[a, b]` gives `True` if every element of `b` occurs in `a`.
- Multiplicity is ignored: `SubsetQ[{1, 1, 2}, {1, 1, 1}]` is `True`.
- Lists and associations (compared by value) may be mixed; any other two
  expressions must share their head (`SubsetQ[f[1, 2], f[1]]`), otherwise
  `SubsetQ::heads`.

**Features**: attributes `{Protected}`; `O(|a| + |b|)` with a hash set.

```mathematica
In[1]:= SubsetQ[{1, 2, 3}, {3, 1}]
Out[1]= True

In[2]:= SubsetQ[{1, 2}, {1, 4}]
Out[2]= False

In[3]:= SubsetQ[<|"a" -> 1, "b" -> 2|>, {2}]
Out[3]= True
```

## Splice
`Splice[{e1, e2, ...}]` is replaced by the sequence `e1, e2, ...` when it appears
as an argument of a `List` or an `Association`.
- `Splice[list, h]` splices into any head matching the pattern `h`
  (`Splice[list, _]` everywhere). As in the reference, an explicit `h` never
  splices into an `Association`.
- Anywhere else it stays inert, so `f[Splice[{1, 2}]]` is unchanged.

**Features**: attributes `{Protected}`. Handled in the evaluator's
Sequence-flattening step, only once a `Splice` argument has been seen, so no
other call pays for it; heads with `SequenceHold`/`HoldAllComplete` are left
alone.

```mathematica
In[1]:= {1, Splice[{2, 3}], 4}
Out[1]= {1, 2, 3, 4}

In[2]:= <|"a" -> 1, Splice[{"b" -> 2, "c" -> 3}]|>
Out[2]= <|"a" -> 1, "b" -> 2, "c" -> 3|>

In[3]:= Table[Splice[{i, -i}], {i, 3}]
Out[3]= {1, -1, 2, -2, 3, -3}

In[4]:= f[1, Splice[{2, 3}]]
Out[4]= f[1, Splice[{2, 3}]]

In[5]:= f[1, Splice[{2, 3}, _]]
Out[5]= f[1, 2, 3]
```

## JoinAcross
Joins two lists of associations on shared key values (a relational join).
- `JoinAcross[{a1, ...}, {b1, ...}, spec]` merges each `ai` with every `bj`
  whose join keys agree (inner join). `spec` is a key `k`, `Key[k]`, `k1 -> k2`
  (keys named differently on the two sides), or a list of these (join on
  several keys).
- `JoinAcross[..., spec, "Inner" | "Left" | "Right" | "Outer"]` keeps unmatched
  left and/or right rows; an unmatched row gets `Missing["Unmatched"]` for the
  other side's keys.
- Option `KeyCollisionFunction -> Left` (default) | `Right` | `f` resolves a
  non-join key present on both sides; `f[k]` gives the pair of keys under which
  the left and right values are kept.

**Features**: attributes `{Protected}`; `Options[JoinAcross]` is
`{KeyCollisionFunction -> Left}`. The right rows are hash-indexed on the
join-key tuple, so a join costs `O(|left| + |right| + |output|)`. Output order
matches the reference: matched pairs (left-major), then unmatched left rows,
then unmatched right rows; rows whose key sets then differ are padded to the
union with `Missing["NotAvailable"]`.

```mathematica
In[1]:= JoinAcross[{<|"id" -> 1, "name" -> "Ada"|>, <|"id" -> 2, "name" -> "Bob"|>}, {<|"id" -> 1, "dept" -> "R&D"|>, <|"id" -> 3, "dept" -> "Ops"|>}, Key["id"]]
Out[1]= {<|"id" -> 1, "name" -> "Ada", "dept" -> "R&D"|>}

In[2]:= JoinAcross[{<|"id" -> 1, "name" -> "Ada"|>, <|"id" -> 2, "name" -> "Bob"|>}, {<|"id" -> 1, "dept" -> "R&D"|>, <|"id" -> 3, "dept" -> "Ops"|>}, "id", "Outer"]
Out[2]= {<|"id" -> 1, "name" -> "Ada", "dept" -> "R&D"|>, <|"id" -> 2, "name" -> "Bob", "dept" -> Missing["Unmatched"]|>, <|"id" -> 3, "name" -> Missing["Unmatched"], "dept" -> "Ops"|>}

In[3]:= JoinAcross[{<|"k" -> 1, "x" -> 10|>}, {<|"key" -> 1, "y" -> 20|>}, "k" -> "key"]
Out[3]= {<|"k" -> 1, "x" -> 10, "key" -> 1, "y" -> 20|>}

In[4]:= JoinAcross[{<|"a" -> 1, "v" -> "L"|>}, {<|"a" -> 1, "v" -> "R"|>}, "a", KeyCollisionFunction -> Right]
Out[4]= {<|"a" -> 1, "v" -> "R"|>}
```

## ApplyTo
An indexed variable (`h[1] = 3; ApplyTo[h[1], # + 1 &]`) is updated through its
DownValue.

`ApplyTo[x, f]` sets `x` to `f[x]` and returns the new value (`x //= f` in
the reference's notation).
- `x` may be a symbol with a value, a part `s[[i]]`, or an association entry
  `s[key]`; the write-back goes through `Set`.
- A target without a value gives `ApplyTo::rvalue` and stays unevaluated.

**Features**: attributes `{HoldFirst, Protected}`.

```mathematica
In[1]:= x = 5; ApplyTo[x, #^2 &]; x
Out[1]= 25

In[2]:= r = <|"n" -> 1|>; ApplyTo[r["n"], # + 10 &]; r
Out[2]= <|"n" -> 11|>
```

## AssociationComap
`AssociationComap[{f1, f2, ...}, x]` gives `<|f1 -> f1[x], f2 -> f2[x], ...|>`.

**Features**: attributes `{Protected}`; a first argument that is not a list
gives `AssociationComap::invl`. The operator form `AssociationComap[{f, ...}]`
is provided by the generic curried-form mechanism.

```mathematica
In[1]:= AssociationComap[{Min, Max, Length}, {3, 1, 2}]
Out[1]= <|Min -> 1, Max -> 3, Length -> 3|>
```

## Transpose (associations)
`Transpose[<|k1 -> <|j1 -> v11, ...|>, ...|>]` swaps the two key levels of an
association of associations.
- The inner associations must share their keys in the same order, otherwise
  `Transpose::nmtx`.
- A list of associations is a vector (associations are atomic at that level),
  which `Transpose` returns unchanged.

```mathematica
In[1]:= Transpose[<|"a" -> <|"x" -> 1, "y" -> 2|>, "b" -> <|"x" -> 3, "y" -> 4|>|>]
Out[1]= <|"x" -> <|"a" -> 1, "b" -> 3|>, "y" -> <|"a" -> 2, "b" -> 4|>|>

In[2]:= Transpose[{<|"x" -> 1|>, <|"x" -> 2|>}]
Out[2]= {<|"x" -> 1|>, <|"x" -> 2|>}
```

## Normal (associations)
`Normal[expr]` converts every association in `expr` to its list of rules, at
any depth, but does not descend into the values of a converted association
(the reference's rule). `Normal[expr, Association]` converts only associations.
Held expressions (`Hold`, `HoldComplete`, ...) are left alone.

```mathematica
In[1]:= Normal[{<|"a" -> 1|>, f[<|"b" -> 2|>]}]
Out[1]= {{"a" -> 1}, f[{"b" -> 2}]}

In[2]:= Normal[<|"a" -> <|"b" -> 1|>|>]
Out[2]= {"a" -> <|"b" -> 1|>}
```

## SparseArray

- `SparseArray[{pos1 -> v1, pos2 -> v2, ...}]` gives a sparse array whose
  elements are zero except the `vi` at the positions `posi`.
- `SparseArray[list]` gives a sparse array version of a (dense, possibly packed)
  array.
- `SparseArray[data, {d1, d2, ...}]` gives a `d1 x d2 x ...` sparse array;
  `SparseArray[data, n]` uses `n` for every dimension.
- `SparseArray[data, dims, val]` takes unspecified elements to be `val`.
- `SparseArray[s]`, `SparseArray[s, dims]`, `SparseArray[s, dims, val]` for an
  existing sparse array: drop explicit background entries, crop or pad, or
  change the background.

Attributes: `{Protected}`.

**Representation.** A SparseArray is a native raw object (`EXPR_SPARSE`,
`src/sparse/`), always in one standard form, which is what `InputForm` and
`FullForm` print and what the constructor reads back:

```
SparseArray[Automatic, dims, val, {1, {rowptr, colidx}, vals}]
```

`rowptr` (0-based) delimits, for each index of the first dimension, the stored
entries of that slice; `colidx` holds each entry's remaining coordinates
(1-based tuples, increasing within a slice); `vals` the entries. A vector has a
single slice (`rowptr = {0, nnz}`). The standard form is unique, so `===` is
equality of arrays and hashing (`Union`, Association keys) works. Output shows
the summary `SparseArray[<nnz>, dims]`.

Storage is compressed sparse row generalised to any rank, with values in one
typed machine buffer (Integer, Real or Complex) whenever every value has that
type, boxed otherwise; column indices are 32-bit when every dimension allows.
The index structure is shared by every array derived from it element-wise
(`2 s`, `s + 1`, `Sin[s]`, `N[s]` copy no indices).

**A raw object.** `AtomQ[s]` is `True`; only `_SparseArray` (or a SameQ literal)
matches it, so `SparseArray[___]` patterns and `ReplaceAll` do not destructure
it. Its values are never re-evaluated: after `s = SparseArray[{1 -> x}]; x = 7`,
`s` still holds `x`.

**Rules.**
- A position is an Integer list (an Integer for a vector); negative indices
  count from the end. Without dims the size is the per-coordinate maximum of
  `|index|` over the explicit positions and Bands.
- `{pos1, pos2, ...} -> {v1, v2, ...}` and `{pos1, pos2, ...} -> v`. With a
  packed position matrix and a packed value vector the array is built straight
  from the buffers (a stable radix sort; 10^6 entries in about 40 ms).
- `patt -> v` and `patt :> v` fill every matching position (`{i_, i_}` walks
  only the diagonal); conditions are allowed. A rule matching every position
  (`_`, `x_`, `{_, _}`) sets the background when no `val` is given, and shadows
  the rules after it.
- `Band[start] -> v`, `Band[start, end]`, `Band[start, end, step]`: `v` a scalar
  (the whole band), a vector (successive entries; `SparseArray::bndtr` when
  they overflow the band), a rank-r block placed at `start`, or a list of
  blocks placed successively down the diagonal.
- When several rules name one position the **first** wins. Entries equal to
  the background are not stored (`0.` counts as equal to `0`), except in the
  standard form, which is taken at its word.
- A dense array whose leaves are all machine Reals/Complexes has background
  `0.`, otherwise `0`. An explicit Real background makes a machine-number array
  Real.
- Elements cannot be lists (`SparseArray::valnl`), nor can the background
  (`SparseArray::ilist`). Malformed specifications emit `SparseArray::list`,
  `::rect`, `::posd`, `::pos`, `::posr`, `::rule1`, `::adims`, `::exdims` or
  `::drnk` and stay unevaluated; all route through `Quiet`/`Check`.
- Given dimensions with a zero among them hold no element: the rules form
  answers that empty array as an ordinary List, whatever the rules say --
  `SparseArray[{}, {0}]` is `{}`, `SparseArray[{}, {3, 0}]` is
  `{{}, {}, {}}`. (The standard form `SparseArray[Automatic, {0}, ...]` is kept
  as a SparseArray.)

**Structure.** `Normal[s]` is the dense array (a packed array when values and
background share one machine type); `Normal` converts SparseArrays nested
inside other expressions too. `Length`, `Dimensions`, `ArrayDepth`, `ArrayQ`,
`VectorQ` and `MatrixQ` (with element tests) answer from the shape. `Part`
reads an element by binary search, and a selection (`All`, spans, index lists,
repeats) as a SparseArray built from the stored entries; `s[[0]]` is `List`.
A SparseArray reached through an enclosing List takes the rest of the
spec the same way: `{c0, s}[[2, 1, 2]]` and `Extract[{1, s}, {2, 1, 1}]` read
`s` (v0.586; such a Part used to stay unevaluated).
`s[[i, j]] = v` inserts, replaces or (for the background) removes one entry;
other Part assignments go through the dense array and back.

**Properties.** `s["prop"]` for `"NonzeroPositions"` / `"ExplicitPositions"`,
`"NonzeroValues"` / `"ExplicitValues"`, `"Background"` / `"ImplicitValue"`,
`"ExplicitLength"`, `"Density"`, `"RowPointers"`, `"ColumnIndices"`,
`"AdjacencyLists"`, `"BandWidth"` and `"Properties"`; the bulk ones come back
packed. An unknown name gives `SparseArray::nomthd`.

**Element-wise operations.** Every Listable head threads over SparseArray
arguments (and `N` numericalises one) by one rule: the result's background is
`f` of the backgrounds, and its explicit entries are `f` at the union of the
operands' explicit positions, an operand's background standing in where it has
none. Times keeps only the common positions when every background is zero.
Nothing is re-minimised (`s - s` keeps explicit zeros; `SparseArray[s]` drops
them). Unequal dimensions give `Thread::tdlen`. A SparseArray beside a dense
List gives the dense List.

Three tiers, which agree: typed C loops for Plus/Times/Power (overflow-checked
Integers, Reals, machine Complex); the head's own packed/NDArray kernel run over
the value vector (Sin, Exp, BesselJ, Floor, ... -- the same kernel the packed
surface uses); and per-entry evaluation for everything else, including symbolic
values and user Listable functions. Against scipy.sparse on 10^6 entries, every
tier-1/2 operation is faster (benchmarks/120-sparse-arrays).

**Element-wise exactness.** Element-wise results are exactly the operation
applied to `Normal[...]`, element by element: an exact Integer entry meeting a
Real operand's implicit `0.` stays the Integer that sum gives, and no operand is
coerced to Reals as a whole. Column indices within a slice are always sorted.

**Not yet supported:** native sparse `LinearSolve` / `Eigenvalues` (they
answer on the dense form, under the densify cap), and graph functions
returning SparseArrays. Every other builtin either has a native sparse kernel,
answers through the transparency gate below, or treats the array as an atom
by design.

```mathematica
In[1]:= s = SparseArray[{{1, 1} -> 1, {2, 3} -> x}, {3, 3}]
Out[1]= SparseArray[<2>, {3, 3}]

In[2]:= InputForm[s]
Out[2]= SparseArray[Automatic, {3, 3}, 0, {1, {{0, 1, 2, 2}, {{1}, {3}}}, {1, x}}]

In[3]:= Normal[s + 1]
Out[3]= {{2, 1, 1}, {1, 1, 1 + x}, {1, 1, 1}}

In[4]:= InputForm[Cos[SparseArray[{1 -> 1.}, 3]]]
Out[4]= SparseArray[Automatic, {3}, 1, {1, {{0, 1}, {{1}}}, {0.5403023058681398}}]

In[5]:= Normal[SparseArray[Band[{1, 2}] -> {p, q}, {3, 3}]]
Out[5]= {{0, p, 0}, {0, 0, q}, {0, 0, 0}}

In[6]:= ArrayRules[s]
Out[6]= {{1, 1} -> 1, {2, 3} -> x, {_, _} -> 0}
```

**Other functions on a SparseArray** (the transparency gate,
`src/sparse/sparse_gate.c`). Outside the Listable heads, a function sees a
SparseArray in one of four ways (each head's way was settled call shape by
call shape), and `tools/sparse_stress.py` re-checks the invariant
`Normal[f[s]] == f[Normal[s]]` on random arrays:

| behaviour | heads (selection) | `f[s]` |
|---|---|---|
| answers as on `Normal[s]` | `Total`, `Max`, `Min`, `Mean`, `Tr`, `Det`, `Inverse`, `LinearSolve`, `Eigenvalues`, `MatrixRank`, `Accumulate`, `Differences`, `Equal`, `Tally`, `Inner`, `s . v`, `Union`, `Split`, `Gather`, `Ordering`, `Counts`, `MapAt`, `MapAll`, `AnyTrue`, `Complement`, `Intersection` | the dense answer |
| array answer stays sparse | `Transpose`, `Flatten`, `ArrayReshape`, `Reverse`, `Take`, `Drop`, `First`, `Rest`, `Join`, `Append`, `Partition`, `Diagonal`, `KroneckerProduct`, `ArrayFlatten`, `PadRight`, `Chop`, `Clip`, `Expand`, `Sort`, `SortBy` | a SparseArray over the leading array's background (or, when the head changed every background element -- `Clip[v - 1, {0, 10}]` -- over the answer's commonest element) |
| walks level 1 | `Map`, `Apply`, `MapIndexed`, `Scan`, `Select`, `MapThread`, `Fold` | the rows, themselves SparseArrays (`Map` over a vector maps the elements and the background) |
| atom | `Count`, `Cases`, `Position`, `MemberQ`, `ReplaceAll`, `Level`, containers, user functions | the SparseArray itself |

An array answer stays sparse only when an array leads: `Join[s, s]` is sparse
and `Join[s, m]` with a dense `m` is dense. `ArrayFlatten[{{s, s}}]` is sparse
when any block is. A SparseArray nested in a List is seen by `Flatten`
(`Flatten[{s, s}]`), `Thread` (`Thread[f[s, v]]`, `Thread[{s, v}]`), `Outer`
and `MapThread`.

**Functional and procedural heads** (`src/sparse/sparse_func.c`, `src/iter.c`).

| call | answer |
|---|---|
| `Map[f, s, lev]`, `lev` the leaf level (`{r}`, or `{-1}` / `Infinity` over atomic elements) | f over the stored values and once over the background, O(nnz): a SparseArray with background `f[bg]` |
| `Map[f, s, lev]`, any other level | as on `Normal[s]`; sparse again when the answer keeps the array's shape (`Map[f, s, {-1}]` over `x^2` entries) |
| `MapIndexed`, `Apply`, `Scan` with a level spec | as on `Normal[s]` (`f @@@ m`, `Scan[f, m, {2}]`, `MapIndexed[f, m, {2}]`) |
| `Table`, `Do`, `Sum`, `Product` over `{i, s}` | iterate the level-1 parts: a vector's elements, a matrix's sparse rows (`Sum[i, {i, m}]` is a sparse vector) |
| `Fold[f, x, s]`, `FoldList[f, s]` | over the level-1 parts; a SparseArray *initial value* stays one (`Fold[Plus, s0, {s1, s2}]`) |
| `Sort`, `SortBy`, `ReverseSort` | answered on `Normal[s]`, kept sparse |
| `Union`, `DeleteDuplicates`, `Split`, `Gather`, `GatherBy`, `Ordering`, `Counts`, `AnyTrue` / `AllTrue` / `NoneTrue`, `MapAt`, `Subsets`, `Complement`, `Intersection` | answered on `Normal[s]` |
| `AppendTo[s, e]`, `PrependTo`, `s += t`, `s *= c`, `s[[i]] = e`, `s[[All, k]] = t` | assigned back; sparse while the array keeps its shape (a SparseArray right-hand side is spliced as its values), an ordinary List when the assignment breaks it (`s[[1]] = x` on a matrix) |
| `Thread[f[s, v]]`, `Thread[s]` | thread over `Normal[s]` |
| `Outer[Times, s, v]`, `Outer[f, s]` | sparse; any other `Outer` is dense |
| `s v`, `s m` (Times with dense arrays whose dimensions prefix `s`'s) | sparse on `s`'s pattern when `s`'s background is `0` and no operand holds an infinity; `s + v` is dense |
| `s + v`, `s v` with both sparse, `v` of lower rank | `v` broadcasts as Listable pairs it (`m + v` adds `v[[i]]` to row `i`) |

Two deliberate differences from the reference:

- **Traversal order.** `Scan`, `Select`, `Do`, `Table` and `Fold` visit the
  elements in order, background included, exactly as over `Normal[s]`. The
  reference visits the stored values first and then the background once
  (`Scan[Print, SparseArray[{2 -> 3}, 3]]` prints `3`, `0` there and `0`, `3`,
  `0` here), and `Do[..., {i, s}]` with `Break[]` then stops at a different
  element.
- **Computed instead of refused.** `Sort`, `SortBy`, `Union`, `Split`,
  `Gather`, `GatherBy`, `Ordering`, `Fold` and `FoldList` answer on a
  SparseArray; the reference leaves them unevaluated with `H::normal`. A
  genuine atom still gets the message (`Sort[x]` prints `Sort::normal`), and
  `Table[i, {i, s}]` is a List where the reference re-sparsifies a
  one-dimensional Table.

A level spec or an iterator that has to visit every position of an array
larger than the densify cap is refused with `SparseArray::dense`, once
(`Scan[f, s, {2}]` on a 10^5 x 10^5 array); a leaf-level `Map` never densifies.

```mathematica
In[1]:= s = SparseArray[{{1, 1} -> 1, {2, 3} -> 2, {3, 2} -> -1, {3, 3} -> 4}, {3, 3}];

In[2]:= {Total[s], Det[s], s . {1, 2, 3}}
Out[2]= {{1, -1, 6}, 2, {1, 6, 10}}

In[3]:= Transpose[s]
Out[3]= SparseArray[<4>, {3, 3}]

In[4]:= {Count[s, 1], MemberQ[s, 2]}
Out[4]= {0, False}
```

**Dot, MatrixPower and Inner (native).**

| product | answer |
|---|---|
| `s . v`, `v . s`, `s . m`, `m . s` (a dense operand) | dense, packed |
| `s1 . s2`, `s . sv`, `sv . s` | SparseArray |
| `sv1 . sv2`, `sv . v` | scalar |

- **Explicit entries.** An entry of a sparse product is explicit when a product
  of two explicit entries lands on it, even if those products cancel.
- **Background.** It is `0.` for a machine result with entries, and `0`
  otherwise. A factor with no explicit entries makes the product an empty
  SparseArray.
- **Values.**
  - Integer, Real and machine-Complex values use typed, threaded kernels:
    two-pass Gustavson for sparse x sparse.
  - Integer overflow, and exact or symbolic values, are computed exactly.
  - A machine number in an all-numeric pair makes the product machine.
- **Backgrounds and shapes.** Only zero backgrounds are handled natively; a
  nonzero background gives the dense answer. Mismatched shapes report
  `Dot::dotsh` once and leave the call unevaluated without densifying.
- **MatrixPower and Inner.**
  - `MatrixPower[s, k]` with `k >= 1` is sparse, by repeated squaring.
  - `MatrixPower[s, k, v]` is dense.
  - Other exponents and nonzero backgrounds are computed on the dense form.
  - `Inner[Times, a, b, Plus]` equals Dot, with a dense answer.

**Structural operations (native).** The following work directly on the stored
entries, at O(rows + nnz) cost (O(rows + nnz in range) for a slice), and
answer with a SparseArray over the operand's background:

- `Transpose` (any level permutation) and `ConjugateTranspose`;
- `Flatten` (`n` and level groups), `ArrayReshape` (with pad) and `Partition`;
- `Join` (levels 1 and 2), `Append` and `Prepend`;
- `Take`, `Drop`, `Rest`, `Most`, `First`, `Last` and `Reverse` (any levels);
- `Diagonal`, `DiagonalMatrix` and `KroneckerProduct`;
- `ArrayFlatten`, `UpperTriangularize` and `LowerTriangularize`;
- `ArrayPad`, `PadLeft` and `PadRight`;
- `Map` over a vector.

`IdentityMatrix[n, SparseArray]` and `IdentityMatrix[{m, n}, SparseArray]`
build the identity sparse.

The answer is dense where the semantics make it so:

- a triangular part or Kronecker product over a non-zero background;
- `ArrayFlatten` with a dense block or mismatched backgrounds;
- a ragged `Join` or `Append`;
- `PadRight[matrix, n]` with a scalar length;
- an empty selection, which gives `{}`;
- `Map` whose values are lists.

A Kronecker product or `DiagonalMatrix` of an all-numeric array that contains
machine numbers is a machine array with background `0.`. `Join` keeps the
first operand's background when the backgrounds are equal in value.

**Reductions and comparisons (native).** `Total`, `Mean`, `Variance`,
`StandardDeviation`, `Tr`, `Max`, `Min`, `MinMax`, `Norm`, `Accumulate`,
`Equal` and `Unequal` read the explicit entries directly. The background is
accounted for arithmetically: each implicit position of a reduced cell
contributes it once. So `Total[s]` of a `10^5 x 10^5` array with `10^6` entries
costs O(nnz).

- **Exactness.** A value is exact exactly when every element combined is exact:
  `Total[SparseArray[{{1, 1} -> 1.5}, {2, 2}, 3]]` is `{4.5, 6}`. Over machine
  values and the exact background 0, an empty cell is `0.`.
- **Result kind.** `Total` and `Mean` return a SparseArray when the result has
  rank >= 2 and the background is the exact 0. Otherwise they return a dense
  List or a scalar. Negative and `Infinity` levels count array depth.
- **Max / Min** include the background only when some position is implicit.
- **Norm** supports:
  - vector p-norms: 1, 2, Infinity, integer and real p >= 1, and `"Frobenius"`;
  - matrix 1, Infinity and `"Frobenius"` norms;
  - the machine matrix 2-norm, by a Lanczos iteration on A^T A to machine
    precision.
- **Equal** merges the explicit positions of both operands, or walks a dense
  one, with the scalar `Equal`'s tolerance. Arrays of different dimensions are
  unequal.

Densifying is implicit only up to 2^27 elements. Beyond that the call is left
unevaluated with `SparseArray::dense`. For example, `Total` of a
`10^5 x 10^5` array never allocates the 80 GB dense form.

- A literal position with a `0` index (`SparseArray[{{0, 1} -> 1}]`) is `SparseArray::pos`, naming the rule (it was `::exdims` "from the positions {}").

## ArrayRules

- `ArrayRules[s]` gives the rules `{pos1 -> v1, ..., {_, _, ...} -> val}` that
  specify the sparse array `s`; `SparseArray[ArrayRules[s]]` rebuilds it.
- `ArrayRules[list]` converts the dense array first; `ArrayRules[s, val]`
  gives the rules with `val` as the default.

Attributes: `{Protected}`.

## ArrayQ

- No depth cap for a plain nested List (it stopped at 32 levels; audit ArrayQ#1).

- `ArrayQ[expr]` is `True` for a full array: a List (or SparseArray) whose
  every element sits at the same depth.
- `ArrayQ[expr, patt]` also requires the depth to match `patt`.
- `ArrayQ[expr, patt, test]` tests the parts at a level, Lists included, so a
  ragged nest can be an array of shallower depth (probed against the
  reference): an integer `patt` `n` asks for a structure rectangular to depth
  `n` whose level-`n` parts all pass `test` (`ArrayQ[{{1, 2}, {3, 4}}, 1, ListQ]`
  is `True`); any other `patt` is matched against the deepest rectangular depth
  `d` and the level-`d` parts must pass (`ArrayQ[{{{1, 2}, {3, 4}}, {1, 2}, 3.},
  _, FreeQ[#, _SparseArray] &]` is `True`, `ArrayQ[{{1, 2}, {3, 4}}, _, ListQ]`
  is `False`).

Attributes: `{Protected}`. Reads packed arrays from their shape.

## ArrayDepth

- `ArrayDepth[expr]` gives the depth to which `expr` is a full array (`0` for
  an atom); a SparseArray's rank.

Attributes: `{Protected}`.


## LinkedList

`LinkedList` is Mathilda's **mutable** sequence: a list object that can be grown
and shrunk in place in `O(1)` at either end, indexed in `O(1)`, and held in a
variable or passed to a function while it is built. Design:
[`docs/design/linkedlist.md`](../../design/linkedlist.md).

It is **not a cons list**, despite the name. The elements live in chunks whose
capacities double (chunk `k` holds `8·2^k`), reached through a fixed table of
chunk pointers; the chunk holding element `i` is found by one count-leading-zeros,
so `ll[[i]]` and `ll[[i]] = v` are `O(1)`, like an array. Growing at either end
never moves an existing element. What a cons list does and this does not is
splice in the middle in `O(1)`: `Insert` and `Delete` copy, as they do for a List.

- `LinkedList[]` creates an empty list; `LinkedList[list]` one holding the
  elements of `list` (a List, packed array or `NDArray`; a packed argument is
  copied buffer-to-buffer, never unpacked).
- `LinkedList[ll]` returns an independent **shallow** copy of the linked list
  `ll` (`O(n)`; elements are shared, a LinkedList stored inside is still the
  same object).
- The object is an atom: `AtomQ[ll]` is `True`, `Head[ll]` is `LinkedList`,
  `MatchQ[ll, _LinkedList]` is `True`, and it prints as `LinkedList[<n>]` in
  every form (a mutable object has no literal that reads back).
- **Reference semantics.** `ll2 = ll` and passing `ll` to a function share the
  one list; it is the only mutable, shared value in the system (see the design
  document, §3.4, for why). Equality is identity: `ll === ll2` is `True` for the
  same object, and two distinct lists are never `SameQ` even with equal
  elements; compare contents with `Normal[a] === Normal[b]`.
- `Normal[ll]` gives the elements as a List, packed when the elements are all
  machine integers, all machine reals or all machine complex numbers.
- `Length[ll]` is `O(1)`.

**Reading heads.** These work on the chunk storage itself: no List is built and
no element is copied out, and the answers are the same as for `Normal[ll]`.

| Head | On a LinkedList | Cost |
|---|---|---|
| `ll[[i]]`, `ll[[-i]]` | element `i` (negative counts from the end); further subscripts are that element's own Part: `ll[[i, j]]` | `O(1)` |
| `ll[[All]]`, `ll[[m ;; n ;; s]]`, `ll[[{i1, i2, ...}]]` | a **new LinkedList** of the selected elements, each with the further subscripts applied (`ll[[All, 2]]`) | `O(k)` for `k` selected; typed slots copy unboxed |
| `ll[[0]]` | `LinkedList` | `O(1)` |
| `First[ll]`, `Last[ll]`, `First[ll, def]` | the end element, or `def` | `O(1)` |
| `Total[ll]`, `Total[ll, spec]` | integers: exact int64, promoted to a bignum on overflow; reals and complexes: bit-for-bit the packed `Total` of `Normal[ll]` (same pairwise tree, threaded); anything else: one `Plus` of the elements | `O(n)`, no allocation per element |
| `MemberQ[ll, p, ...]`, `Count[ll, p, ...]` | every level spec, negative levels and `Heads`, as for a List | `O(n)`; literal integers and `_`, `_Integer`, `_Real`, `_Complex` scan raw slots |
| `Extract[ll, {i, ...}]` | as `Part` | |

A LinkedList nested inside a List or another LinkedList is walked like a List
by `Part`, `MemberQ`, `Count` and `Total` at every depth:
`Count[LinkedList[{LinkedList[{1, 2}], LinkedList[{3, x}]}], _Integer, 2]` is `3`.

`Part` messages: `Part::partw` (an index out of range) and `Part::take` (a span
running off the end: `3 ;; 2` is `{}`, `3 ;; 1` is an error), naming the list as
`LinkedList[<n>]`; the call stays unevaluated. `First::nofirst` /
`Last::nolast` for an empty list with no default.

**Mutating heads.** Only these change a LinkedList, and they change it **in
place**: the list is the one shared object, so every variable holding it, and
every function it was passed to, sees the write.

| Head | Effect | Cost |
|---|---|---|
| `AppendTo[ll, e]`, `PrependTo[ll, e]`, `Push[ll, e]` | grow at the back / front; return `ll` | `O(1)` |
| `Pop[ll]`, `PopFirst[ll]` | remove and return the last / first element | `O(1)` |
| `ll[[i]] = v`, `ll[[-i]] = v` | overwrite one element | `O(1)` |
| `ll[[All]] = v`, `ll[[m ;; n ;; s]] = v`, `ll[[{i1, ...}]] = v` | a List or LinkedList `v` of matching length is distributed over the positions, anything else broadcast (as for a List); a packed `v` is copied buffer to slot | `O(k)` |
| `ll[[i, j, ...]] = v` | rewrites element `i` at `j, ...` (copy-on-write for an immutable element; a LinkedList element is written in place) | `O(1)` + the element's own Part assignment |

The target may be a variable or the list object itself, so
`setFirst[l_, v_] := (l[[1]] = v)` and `add[l_, x_] := AppendTo[l, x]` mutate
the caller's list. A write is all-or-nothing: `Set::partw` (index out of range),
`Set::take` (span out of range) and `Set::llcyc` / `AppendTo::llcyc` /
`PrependTo::llcyc` (the value would make the list contain itself, directly or
through other lists) leave the list unchanged and the call unevaluated.

**Copying heads.** A head that gives a List for a List gives a **new
LinkedList** for a LinkedList, and leaves its argument unchanged. Each works on
the chunks; none builds a List of the argument.

| Head | On a LinkedList | Cost (n elements) |
|---|---|---|
| `Take[ll, spec, ...]`, `Drop[ll, spec, ...]` | every sequence spec: `n`, `-n`, `{m}`, `{m, n}`, `{m, n, s}`, `All`, `None`, `UpTo[n]`; further specs act inside the elements | the copied part, a chunk span (`memcpy`) at a time |
| `Most[ll]`, `Rest[ll]` | | `O(n)` span copy |
| `Reverse[ll]`, `Reverse[ll, n \| {n1, ...}]` | levels below 1 reverse inside the elements | `O(n)`, each span reversed in one pass |
| `Append[ll, e]`, `Prepend[ll, e]` | | `O(n)` span copy |
| `Join[a, b, ...]`, `Join[a, b, ..., n]` | if any argument is a LinkedList; the others may be Lists or packed arrays | span copies |
| `Insert[ll, e, n \| {i, j, ...} \| {{...}, ...}]` | several positions name places in the original list | span copies between the positions |
| `Delete[ll, n \| {i, j, ...} \| {{...}, ...}]` | a repeated position deletes once; `Delete[ll, 0]` is the elements as a `Sequence`, `Delete[ll, {{}}]` is `Sequence[]` | span copies between the positions |
| `ReplacePart[ll, rules]` | every rule form (deep, negative, patterns, `:>`); index 0 is not a part of a LinkedList | literal positions: a span copy plus the named elements; a pattern position visits every element |
| `Map[f, ll]`, `Map[f, ll, levelspec]` | a numeric pure function runs compiled on each typed slot (as `Map` on a packed List); any other `f` is applied element by element; deeper levels map inside the elements | as `Map` on a packed List |
| `Select[ll, crit]`, `Select[ll, crit, n]` | a compiled predicate on machine reals reads each slot; otherwise `crit[e]` per element | as on a packed List |
| a `Listable` head: `Sin[ll]`, `ll + 1`, `ll1 ll2`, `ll^2`, `Mod[ll, 3]`, `ll + {…}` | threads like a List; every threaded operand (LinkedList, List, packed) must have one length, else `Thread::tdlen` | the very kernel or buffer arithmetic a packed List reaches, fed from the slots (`NDOperand`); otherwise `head[e_i, ...]` per element |

Results agree with the same head on `Normal[ll]`, bit for bit on machine
numbers: the element-computing heads run the very packed kernels (`Sin`, `Exp`,
`Plus`, ...), and where the packed path declines (an overflow that the numeric
tower carries to MPFR, an exact `0`) so does the LinkedList path, the same way.

10⁶ machine reals, LinkedList against a packed List: `Insert` 0.8 ms vs 86 ms,
`Delete` 0.8 ms vs 85 ms, `ReplacePart` 0.8 ms vs 214 ms, `Reverse` 1.6 ms vs
3.4 ms, `Join` 4.5 ms vs 7.6 ms; `Sin` 1.39 ms vs 1.35 ms, `ll + 1.` 1.21 ms vs
1.17 ms; `Take`, `Drop`, `Map`, `Select` within a few percent.

Messages, each leaving the call unevaluated: `Take::take` / `Drop::drop`
(positions outside the list), `Take::seqs` / `Drop::seqs` (not a sequence
specification), `Most::nomost` / `Rest::norest` (empty list), `Insert::ins`,
`Delete::partw`, `Join::heads` (an argument that is neither a list nor a
LinkedList), `Thread::tdlen`.

**Everywhere else.** Every other head treats a LinkedList as the List of its
elements, and works on the chunks directly: no List, packed List or NDArray of
the elements is built (`Internal`LinkedListConversionCount[]` counts any that
is; only `Normal` may, and `make check-linkedlist` checks every head against
`H[Normal[ll]]`, the counter and the argument). The rules:

- **Same answer as `Normal[ll]`.** `H[ll, ...]` gives `H[Normal[ll], ...]`, with
  every LinkedList in the answer standing for its elements; machine numbers to
  the bit (the packed List's own kernels run on the slots).
- **Closure.** A head that gives a List for a List gives a new LinkedList:
  `Sort`, `Union`, `Cases`, `DeleteCases`, `Accumulate`, `Partition` (whose
  pieces are LinkedLists too), `Split`, `Gather`, `Riffle`, `StringSplit`,
  `Standardize`, `ll /. rules`, `MapIndexed`, `MapThread`, `Outer`,
  `FoldList`, .... Records keep their List: `Position`, `Tally` pairs,
  `MinMax`, `Quartiles`, `Dimensions`; constructors such as `Table` and
  `Level` give Lists. Scalars stay scalars (`Max`, `Mean`, `Fold`, `FreeQ`,
  `Norm`, `Dot` of vectors).
- **A rank-1 container.** `VectorQ`, `MatrixQ`, `ArrayQ`, `Dimensions`,
  `Depth`, `Level`, `Position`, `Cases`, `FreeQ`, `Apply`, `Replace` and the
  iterators see its elements one level down (a LinkedList has no head part);
  a LinkedList of equal-length lists or LinkedLists is a matrix. `ListQ[ll]` is
  `False` and `{__}` does not match it: its head is `LinkedList`.
- **Iterators.** `Table`, `Do`, `Sum` and `Product` iterate `{i, ll}` over the
  values the list had when the loop began: `Do[AppendTo[ll, i], {i, ll}]` runs
  once per original element.
- **Callbacks see a snapshot.** A head that runs user code per element (`Map`,
  `Select`, `Scan`, `Fold`, `SortBy`, `GroupBy`, a `:>` rule, ...) reads the
  elements the list had when it was called, so a callback may change the list.
- **Identity.** `ll /. rules` that matches nothing is `ll` itself.
- **Specifications.** A LinkedList of indices works in `Part` and `Extract`, a
  LinkedList of rules in `ReplaceAll`/`Replace`, of separators or patterns in
  the string functions, a LinkedList of atoms as the sequence of
  `SequenceCases`/`SequencePosition`; a LinkedList used as a level, position or
  dimension specification elsewhere (`Delete`, `Reverse[l, levels]`, `Array`,
  `RotateLeft[l, {n}]`), or as a list of variables or equations (`Solve`,
  `Reduce`, `SatisfiableQ`, `Collect`), is not supported and the call stays as
  written (`PolynomialQ` and `Grad` do read one).
- **Equality.** `ll == list` compares element by element, as two Lists do;
  `ll === list` is `False`, since the heads differ.

Not covered: matrix-only linear algebra (`Det`, `Inverse`, `Minors`, the
decompositions), graphs, machine learning, plotting and images take Lists.

**Compile and auto-compilation.** A LinkedList of machine Integers, Reals or
Complexes (one kind per list) compiles.
- **Where a compiled list comes from:**
  - a `Module` local, `Module[{b = LinkedList[]}, …]` or `LinkedList[arr]`;
  - an argument, `{b, _LinkedList}` or `{b, _LinkedList, _Integer}`;
  - in auto-compiled code, a global whose value is a LinkedList.
- **What lowers:**

  | Kind | Heads |
  |---|---|
  | creating | `LinkedList[]`, `LinkedList[arr]` |
  | mutating | `AppendTo`, `PrependTo`, `Push`, `Pop`, `PopFirst`, `b[[i]] = v` |
  | reading | `Length`, `b[[i]]`, `First`, `Last`, `Total`, `Normal` |
  | copying | `Most`, `Rest`, `Reverse`, `Take[b, k]`, `Drop[b, k]`, `Append`, `Prepend`, `Join[b1, b2]` |

- **Reference semantics carry over.** `b = a` inside the body is the same list, a
  list argument is mutated in place, and returning it returns the same object.
- **Element type.** Every value pushed must have the list's element type. A mixed
  list such as `{1, 2.5}` is not a machine list, so the body runs through the
  interpreter.
- **An abandoned call leaves no trace.** A compiled call that cannot finish (an
  empty `Pop`, an index out of range, an Integer `Total` past int64) is abandoned
  and the interpreter answers. Every change it made to a list it did not create is
  reverted first, so the caller's list ends up exactly as one interpreted run
  leaves it, with the interpreter's message.
- **Whole loops.** `Do`, `For` and `While` whose body works on a global LinkedList
  compile as one program: `ll = LinkedList[]; Do[AppendTo[ll, N[i]], {i, 10^6}]`
  takes 37 ms, against about 0.5 s interpreted. Branches of two types keep the
  interpreter's types: `Do[AppendTo[ll, If[EvenQ[i], i, N[i]]], {i, 4}]` gives
  `{1., 2, 3., 4}`.
- **Read-only elsewhere.** `Table`, `Map` and the other per-element auto-compiled
  bodies may read a global list but not change it. They are re-run from the start
  when an element declines, so a change made by an earlier element would happen
  twice.

Messages: `LinkedList::list` (argument not a list), `LinkedList::argt` (more
than one argument).

Attributes: `{Protected}`.

## Push

- `Push[ll, e]` appends `e` to the end of the linked list `ll` in place, in
  `O(1)`, and returns `ll` (the same object).
- `Push[s, e]` for a variable `s` holding a plain List appends `e` and resets
  `s`, exactly as `AppendTo` (`O(n)`), so stack code runs on either
  representation.
- The first argument is held: a symbol (which must have a value) or any
  expression that evaluates to a LinkedList, so a helper
  `enqueue[q_, x_] := Push[q, x]` mutates its caller's list.
- With `Pop`, a last-in first-out stack; with `PopFirst`, a first-in first-out
  queue.

```
st = LinkedList[]; Push[st, a]; Push[st, b];
{Pop[st], Normal[st]}            (* {b, {a}} *)
```

Messages: `Push::rvalue` (a symbol with no value), `Push::normal` (the value is
not a list), `Push::llcyc` (storing the list into itself, directly or through
other lists, would make a reference cycle; the list is left unchanged).

Attributes: `{HoldFirst, Protected}`.

## Pop, PopFirst

- `Pop[ll]` removes the **last** element of the linked list `ll` in place and
  returns it; `PopFirst[ll]` removes the **first**. Both are `O(1)`; the
  storage reclaims a queue's consumed prefix, so a long-running queue holds
  `O(live)` memory.
- `Pop[s]` / `PopFirst[s]` for a variable `s` holding a plain List return its
  last / first element and reset `s` to `Most[s]` / `Rest[s]` (`O(n)`).

```
q = LinkedList[{1, 2}]; Push[q, 3];
{PopFirst[q], PopFirst[q], Normal[q]}   (* {1, 2, {3}} *)
```

Messages: `Pop::empty` / `PopFirst::empty` (the list is empty; the call stays
unevaluated), `::rvalue`, `::normal`, as for `Push`.

Attributes: `{HoldFirst, Protected}`.

## PVector, PVectorQ

`PVector[]` is an empty persistent vector and `PVector[list]` holds the elements
of a `List` or packed array. `PVectorQ[e]` is `True` for a persistent vector.

A persistent vector is an immutable **value**. Every update returns a new vector
that shares all untouched storage with the old one, so holding on to the old
value is free:

```
v = PVector[Range[100]];
w = v; w[[50]] = -1;      (* v[[50]] is still 50 *)
snaps = {}; Do[v[[i]] = 0; AppendTo[snaps, v], {i, 100}]   (* 100 snapshots, shared *)
```

It is a 32-way bitmapped trie with a separate tail leaf (the Clojure / Scala
`Vector` layout), reference counted per node. A node held once is edited in
place; a node held more than once is copied before it is edited (path copying).

| Operation | Cost |
|---|---|
| `Length`, `Dimensions` | O(1) |
| `v[[i]]` | O(log32 n), at most 7 levels for 10^10 elements |
| `v[[i]] = x`, `Append`, `AppendTo`, `Most` | O(log32 n) at worst; amortised O(1) when the vector is held once |
| `Prepend`, `Rest`, `Take`, `Drop`, `Join`, `Reverse` | O(n) (a new vector) |

The pure form `v = Append[v, x]`, which is quadratic for a `List` (about 42 µs per
append at n = 6000), costs about 0.26 µs per append here, flat in n, because the
update copies one tail leaf instead of the vector.

**Storage is typed.** While every element is a machine integer the leaves hold raw
`int64`, while every element is a machine real they hold raw `double`; the first
element of any other kind converts the vector to boxed leaves once. A vector made
from a packed rank-1 integer or real array copies straight into typed leaves.

**Operations.** Native on the vector, with no materialisation: `Length`,
`Dimensions`, `Part` (an integer is one element; `All`, a `Span` or a list of
positions give a new `PVector`), `Part` assignment, `First`, `Last`, `Most`,
`Rest`, `Append`, `Prepend`, `AppendTo`, `PrependTo`, `Normal`, `Head` and the
pattern `_PVector`. Structure-preserving heads (`Map`, `Select`, `Take`, `Drop`,
`Join`, `Reverse`, `Sort`, `Insert`, `Delete`, `ReplacePart`, `Riffle`,
`DeleteCases`, `DeleteDuplicates`, `Union`, `Accumulate`, `FoldList`,
`Differences`, `RotateLeft`, `RotateRight`, `PadLeft`, `PadRight`) and every
`Listable` function (`v + 1`, `2 v`, `Sin[v]`) run on the equivalent `List` and
return a `PVector`; reductions and queries (`Total`, `Max`, `Min`, `Mean`,
`Count`, `Position`, `MemberQ`, `Flatten`, `Fold`, `Apply`, `Tally`, ...) answer
exactly as they do for the `List`. Parity with `List` holds by construction and is
tested for every one of them over integer, real, mixed, empty and multi-leaf data.

**Equality.** `PVector[{1, 2}] === PVector[{1, 2}]` is `True` whatever the storage
kind or how each was built, and a `PVector` is never `===` a `List`. A `PVector`
works as an `Association` key and in `Union` / `DeleteDuplicates`. The hash
samples at most 16 elements, so it is O(1).

**Printing.** `PVector[<n>]`, like `SparseArray` and `LinkedList`; a literal that
reads back is a later step. `Normal[v]` gives the elements.

**`Compile[]`.** A `PVector` is lowered like a `LinkedList`, but as an immutable
VALUE (`src/compile/compile_pvec.c`, `compile_pvec_vm.c`; compile type `CT_PVEC`,
opcodes `PV_*`). Elements are machine Integers or machine Reals, one kind per
vector. Lowered:

| | |
|---|---|
| create | `PVector[]` (element type guessed, Real first, then retried with the type the first store shows, as for `LinkedList[]`), `PVector[array]` over a rank-1 Integer or Real array |
| read | `Length`, `v[[i]]` (negative `i` counts from the end), `First`, `Last`, `Total`, `Normal` (a plain `List`, as in the interpreter) |
| update | `v = Append[v, x]`, `AppendTo[v, x]`, `v[[i]] = x`, `v = Most[v]`; `Append[v, x]` and `Most[v]` as values |
| declare | `{v, _PVector}`, `{v, _PVector, _Integer}`, `{v, _PVector, _Real}` |
| return | a `PVector` result comes back as the interpreter's own `PVector` |

A vector comes from a `Module` local or an argument. An update of a local that holds
its vector once (`v = Append[v, x]`, `AppendTo`, `v[[i]] = x`, `Most`) edits it in
place, so a compiled append/part loop is O(1) per op (measured 8.7 ns per append,
4.2 ns per `Part` read, doubling ratio 2.0, 31x to 91x faster than the interpreter).
`w = v` retains: both names share one vector and the next update through either
copies the touched nodes, so an old value kept inside a compiled body is never
disturbed. There is no undo log (unlike `LinkedList`): a vector argument is only
borrowed and never changed, and a failed run just drops its registers.

The compiled answer is the interpreter's exactly, or the call is declined and the
interpreter re-runs the body from the start. Declined (the body does not compile, or
the VM refuses at run time): a vector of any other element kind (boxed, mixed,
strings), an argument vector whose storage differs from the declared element kind
(`_PVector` with no element type tries Real, then Integer, so a vector of the other
kind runs in the interpreter; declare the element type), a store of the other
machine type (the interpreter keeps `{1, 2.5}` boxed; no widening), a List literal
`PVector[{...}]` (the compiler has no List-literal lowering), `Part` out of range or
index 0 (the interpreter's `Part::partw`), `First`, `Last`, `Most`, `Normal` of an
empty vector, an Integer `Total` past int64, `Total` of an empty Real vector, an
assignment inside another operand of the same op (evaluation order), a `With`
constant, a global vector, assignment to an argument, `Part` assignment to an
argument, and a `PVector` passed through a function application, a conditional join,
`Nest`/`Fold`/`Map`, or to a `CompiledFunction`. `Total` of a Real vector runs the
interpreter's own `Total` over the equivalent `List`, so the order of summation is
the evaluator's.

**Not yet:** a persistent *map* or *set*.

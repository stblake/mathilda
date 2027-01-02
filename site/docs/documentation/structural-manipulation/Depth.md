# Depth

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Depth[expr]`**

gives the maximum number of indices needed to specify any part of expr, plus 1.

**`Depth[expr, Heads -> True]`**

counts the heads of expressions as parts too.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= Depth[f[g[h[x]]]]
Out[1]= 4

In[2]:= Depth[1/2]
Out[2]= 1

In[3]:= Depth[h[{{{a}}}][x, y]]
Out[3]= 2
```

### Options (1)

```mathematica
In[4]:= Depth[h[{{{a}}}][x, y], Heads -> True]
Out[4]= 6
```

### Applications (7)

An atom has depth 1

```mathematica
In[5]:= Depth[x]
Out[5]= 1
```

One more than the deepest part

```mathematica
In[6]:= {Depth[{1, 2}], Depth[{{1, {2}}, 3}]}
Out[6]= {2, 4}
```

Any head counts as a level

```mathematica
In[7]:= Depth[f[g[h[x]]]]
Out[7]= 4
```

Rational and complex numbers are atoms

```mathematica
In[8]:= Depth[1/2 + I]
Out[8]= 1
```

Heads are included only on request

```mathematica
In[9]:= {Depth[f[x][y]], Depth[f[x][y], Heads -> True]}
Out[9]= {2, 3}
```

An association counts its values

```mathematica
In[10]:= Depth[<|"a" -> {1}|>]
Out[10]= 3
```

The walk is iterative, so deep nesting is safe

```mathematica
In[11]:= Depth[Nest[List, 1, 10000]]
Out[11]= 10001
```

## Implementation notes

**Algorithm.** `builtin_depth` validates that every argument after the first is an option rule (else `Depth::nonopt`), reads `Heads -> True`, and calls `get_expr_depth_ex`. That function uses `depth_leaf` to settle atoms (depth 1, including `Rational` and `Complex`), typed LinkedList/payload sequences (via `ds_each`) and empty containers, then walks function nodes with an explicit stack of `DepthFrame {e, next, max_d, assoc}`, taking each frame's maximum child depth plus one as it pops. With `Heads -> True` the head is visited as an extra child; associations are walked through their values (`struct_part`).

**Data structures.** A heap-allocated `DepthFrame` stack that doubles on demand, so no C recursion is used.

**Complexity / limits.** O(size of the expression) time, O(depth) memory. Deeply nested input such as `Nest[List, 1, 200000]` is safe.

- `Protected`.
- Default option: `Heads -> False`.
- Raw objects (atoms) have depth 1.
- Numbers, `Rational`, and `Complex` have depth 1.
- Symbolic constants like `Pi`, `E`, `I` have depth 1.
- Compound expressions have depth `1 + Max(depths of arguments)`; an empty one
  has depth 2 (`Depth[{}]` is 2, as in the reference).
- An association counts only its values: `Depth[<|a -> 1|>]` is 2 (see
  [Association atomicity](../data-structures/index.md)).
- With `Heads -> True`, it includes heads of expressions and their parts.
- An argument after the first that is not an option rule (`Depth[x, y]`, `Depth[x, Rule[]]`) emits `Depth::nonopt` and leaves the call unevaluated (audit Depth#1).
- The walk is iterative, so any nesting depth is measured (`Depth[Nest[List, 1, 200000]]` is 200001; audit Depth#2). `LeafCount` and `ByteCount` likewise.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Rational](../../arithmetic/Rational/), [Complex](../../arithmetic/Complex/), [Pi](../../mathematical-constants/Pi/), [E](../../mathematical-constants/E/), [I](../../mathematical-constants/I/), [LeafCount](../../expression-information/LeafCount/), [ByteCount](../../expression-information/ByteCount/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_assoc_atomicity.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_atomicity.c)
- Tests: [`tests/test_audit_structural_manipulation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_structural_manipulation.c)
- Tests: [`tests/test_core.c`](https://github.com/stblake/mathilda/blob/main/tests/test_core.c)
- Tests: [`tests/test_eval.c`](https://github.com/stblake/mathilda/blob/main/tests/test_eval.c)

## Notes & additional examples

### Notes

- `Depth[expr]` is one more than the maximum number of indices needed to reach any part; an atom has depth 1.
- `Rational` and `Complex` numbers are atoms. Heads are ignored unless `Heads -> True`. An association counts its values.
- The walk uses an explicit heap stack, so arbitrarily deep expressions are measured without exhausting the C stack.
- Attributes: `Protected`.

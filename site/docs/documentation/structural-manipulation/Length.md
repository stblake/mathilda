# Length

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Length[expr]`**

gives the number of top-level elements in expr (the arity of its head).  Length of any atom is 0.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= Length[{a, b, c}]
Out[1]= 3
```

### Applications (8)

The number of elements of a list

```mathematica
In[2]:= Length[{a, b, c}]
Out[2]= 3
```

The argument count of any function

```mathematica
In[3]:= Length[f[x, y]]
Out[3]= 2
```

Plus[a, b, c] has three arguments

```mathematica
In[4]:= Length[a + b + c]
Out[4]= 3
```

An atom has no parts

```mathematica
In[5]:= Length[x]
Out[5]= 0
```

Only the top level counts: a matrix has as many elements as rows

```mathematica
In[6]:= Length[{{1, 2}, {3, 4}, {5, 6}}]
Out[6]= 3
```

The number of entries of an association

```mathematica
In[7]:= Length[<|"a" -> 1, "b" -> 2|>]
Out[7]= 2
```

Numbers and strings are atoms; StringLength counts characters

```mathematica
In[8]:= {Length[3/4], Length["text"], StringLength["text"]}
Out[8]= {0, 0, 4}
```

Counting the primes up to 100

```mathematica
In[9]:= Length[Select[Range[100], PrimeQ]]
Out[9]= 25
```

## Options & behaviour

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

## Implementation notes

**Algorithm.** `builtin_length` returns the number of arguments stored in a compound expression, whatever its head. `Rational` and `Complex` numbers count as atoms and give 0, as do all other numbers, strings and symbols. Data held in a special representation reports its own length through the `length` entry of its operation table (`ds_ops`): the size of the first dimension for an `NDArray`, a packed list or a `SparseArray`, and the element count for a `LinkedList`.

**Complexity / limits.** Constant time in every case: nothing is traversed or unpacked. The argument is evaluated first, so the length is that of the result: `Length[a + a]` is the length of `2 a`. A call with any other number of arguments stays unevaluated. Attribute: `Protected`. For the sizes of all levels of an array use `Dimensions`; for the number of leaves, `LeafCount`.

- Returns the count of top-level arguments for functions.
- Returns `0` for all atomic expressions, including rational and complex
  numbers (`Length[3/4]` and `Length[2 + 3 I]` are `0`).

**Attributes:** `Protected`.

## References

**See also:** [Rational](../../arithmetic/Rational/), [Complex](../../arithmetic/Complex/), [Dimensions](../../structural-manipulation/Dimensions/), [ArrayDepth](../../data-structures/ArrayDepth/), [Apply](../../data-structures/Apply/), [ReplacePart](../../assignment-and-rules/ReplacePart/), [Take](../../data-structures/Take/), [Drop](../../data-structures/Drop/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_adversarial_regressions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_adversarial_regressions.c)
- Tests: [`tests/test_alg_curves_ff.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_ff.c)
- Tests: [`tests/test_alg_curves_local.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_local.c)
- Tests: [`tests/test_alg_curves_modp.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_modp.c)

## Notes & additional examples

### Notes

`Length[expr]` returns the number of top-level arguments (`arg_count`) when
`expr` is a function, and `0` for every atom — a symbol, number, or string has no
parts. Because a sum is `Plus[...]` and a list is `List[...]` internally, the
same count works on both; `Length` makes no distinction between a `List` and any
other head.

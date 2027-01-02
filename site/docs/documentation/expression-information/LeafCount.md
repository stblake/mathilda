# LeafCount

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`LeafCount[expr]`**

gives the total number of indivisible subexpressions in expr.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= LeafCount[1 + a + b^2]
Out[1]= 6

In[2]:= LeafCount[f[a, b][x, y]]
Out[2]= 5

In[3]:= LeafCount[{1/2, 1 + I}]
Out[3]= 7
```

### Applications (9)

The head Plus and two symbols

```mathematica
In[4]:= LeafCount[x + y]
Out[4]= 3
```

Heads and atoms, at every level

```mathematica
In[5]:= LeafCount[a + b^2 + Sin[c d]]
Out[5]= 9
```

A rational counts as Rational[1, 2]

```mathematica
In[6]:= LeafCount[1/2]
Out[6]= 3
```

The head List counts too

```mathematica
In[7]:= LeafCount[{1, 2, 3}]
Out[7]= 4
```

Count without heads

```mathematica
In[8]:= LeafCount[{1, 2, 3}, Heads -> False]
Out[8]= 3
```

Expansion makes an expression larger

```mathematica
In[9]:= LeafCount[Expand[(1 + x)^10]]
Out[9]= 48
```

Simplification makes it smaller

```mathematica
In[10]:= Map[LeafCount, {(x^2 - 1)/(x - 1), Simplify[(x^2 - 1)/(x - 1)]}]
Out[10]= {11, 3}
```

The smallest of several forms

```mathematica
In[11]:= First[SortBy[{Sin[x]^2 + Cos[x]^2, 1, 2 x/(2 x)^0}, LeafCount]]
Out[11]= 1
```

As the measure that Simplify minimises

```mathematica
In[12]:= Simplify[(x - 1)^2 - x^2, ComplexityFunction -> LeafCount]
Out[12]= 1 - 2 x
```

## Implementation notes

**Algorithm.** `builtin_leafcount` reads the option `Heads` and calls `leaf_count_internal`. The walk uses
an explicit stack of pending nodes instead of recursion, so expressions of any depth can be
counted. An atom adds 1. A function node adds nothing itself; its head (unless
`Heads -> False`) and its arguments are pushed on the stack.

Since rational and complex numbers are stored as `Rational[p, q]` and `Complex[a, b]`, they count as
three leaves. An association counts its head and its values, not its keys. A `LinkedList` is
counted like the list that it stands for.

**Complexity / limits.** Linear in the number of nodes. Large integers count as one leaf whatever their
size. One or two arguments are accepted. Attribute: `Protected`.

- `Protected`.
- Counts the number of subexpressions in `expr` that correspond to "leaves" on the expression tree.
- By default `Heads -> True` includes the head of expressions and their parts. With `Heads -> False`, it excludes them.
- Evaluates atoms like `Rational` and `Complex` based on their structural representation as functions.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Rational](../../arithmetic/Rational/), [Complex](../../arithmetic/Complex/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_assoc_atomicity.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_atomicity.c)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_audit_structural_manipulation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_structural_manipulation.c)
- Tests: [`tests/test_bronstein_general_integrate.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bronstein_general_integrate.c)

## Notes & additional examples

### Options

| option | default | meaning |
|---|---|---|
| `Heads` | `True` | `True`: the heads of expressions are counted; `False`: only the arguments |

### Notes

`LeafCount[expr]` gives the number of atoms in `expr`, heads included. It is a simple measure of the
size of an expression, independent of how the expression is stored. The size of a number does
not matter: `10^100` is one leaf. `ByteCount` measures memory instead.

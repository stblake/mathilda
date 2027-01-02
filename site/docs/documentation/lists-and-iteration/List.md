# List

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

{e1, e2, ...} or List\[e1, e2, ...\] represents an ordered list of the elements ei. List is the fundamental container head: vectors are lists, matrices are lists of lists, and the structural operators (Part, Map, Take, Drop, Length, ...) act on List. Elements are evaluated normally and kept in the given order (List has no Orderless attribute). The parser writes the {...} syntax to List, and the printer renders List\[...\] back as {...}.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

Braces are syntax for List

```mathematica
In[1]:= FullForm[{p, q, r}]
Out[1]= List[p, q, r]
```

```mathematica
In[2]:= Head[{1, 2, 3}]
Out[2]= List
```

The long form and the brace form are identical

```mathematica
In[3]:= List[1, 2, 3] === {1, 2, 3}
Out[3]= True
```

Arithmetic functions are Listable and work element by element

```mathematica
In[4]:= {1, 2, 3} + {10, 20, 30}
Out[4]= {11, 22, 33}
```

A matrix is a list of rows

```mathematica
In[5]:= {{1, 2}, {3, 4}}[[2, 1]]
Out[5]= 3
```

Assigning to several symbols at once

```mathematica
In[6]:= {u, v} = {1, 2}; u + v
Out[6]= 3
```

Replacing the head of an expression by List collects its parts

```mathematica
In[7]:= List @@ (p + q + r)
Out[7]= {p, q, r}
```

Sequence is spliced in and Nothing disappears

```mathematica
In[8]:= {1, Sequence[2, 3], Nothing, 4}
Out[8]= {1, 2, 3, 4}
```

A list pattern

```mathematica
In[9]:= MatchQ[{1, 2}, {__Integer}]
Out[9]= True
```

## Implementation notes

**Definition.** `List` has no C function of its own. A list is an ordinary `EXPR_FUNCTION` node whose head is the symbol `List` (interned as `SYM_List`); the evaluator evaluates the elements, splices `Sequence`, drops `Nothing`, and leaves the node in place. The attributes are `Locked` and `Protected`.

**Representation.** The parser (`src/parse.c`) turns `{...}` into a `List[...]` node and the printer (`src/print.c`) writes it back with braces; `FullForm` shows the head. A rectangular list of machine numbers can be stored as a dense buffer (`src/pack.c`): large numeric results of functions such as `Range` and `Table` are packed automatically. A packed list still has the head `List`, prints the same and compares equal to the ordinary one; `PackedArrayQ` tells them apart.

**Who reads it.** `Listable` functions thread over lists in the evaluator. Structural functions in `src/list/` and `src/part.c` accept any head but use `List` for their results, and functions that take ranges, variables or specifications expect them in a `List`.

**Complexity / limits.** Reading an element is constant time. Appending or prepending copies the list.

**Attributes:** `Locked`, `Protected`.

## References

- Source: [`src/parse.c`](https://github.com/stblake/mathilda/blob/main/src/parse.c)
- Specification: [`docs/spec/builtins/lists-and-iteration.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/lists-and-iteration.md)
- Tests: [`tests/test_array_flatten.c`](https://github.com/stblake/mathilda/blob/main/tests/test_array_flatten.c)
- Tests: [`tests/test_audit_elementary_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_elementary_functions.c)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_autocompile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_autocompile.c)

## Notes & additional examples

### Notes

`List[e1, e2, ...]`, written `{e1, e2, ...}`, is the general ordered container.
Vectors are lists of numbers, matrices are lists of equally long rows, and `{}` is the
empty list. Lists also serve as argument groups, as in `Table[f, {i, 1, 10}]` or
`Solve[eqns, {x, y}]`.

- The elements are evaluated and keep their order: `{3, 1, 2}` is not sorted.
- Elements may be of any kind and may be lists themselves, of any lengths.
- `List` has the attributes `Locked` and `Protected`; neither changes how a list is evaluated.
- Common operations: `Part`, `Take`, `Drop`, `Join`, `Append`, `Map`, `Select`, `Sort`, `Length`, `Flatten`.

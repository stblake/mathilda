# RemoveNotation

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RemoveNotation[boxes ⟺ expr]`**

removes the indicated directions of a declaration.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

A notation for input and output

```mathematica
In[1]:= Notation[RowBox[{"<", a__, ">"}] ⟺ vec[a__]]; vec[1, 2]
Out[1]= <1, 2>
```

Remove the output direction

```mathematica
In[2]:= RemoveNotation[RowBox[{"<", a__, ">"}] ⟸ vec[a__]]; vec[1, 2]
Out[2]= vec[1, 2]
```

Input still works

```mathematica
In[3]:= FullForm[<1, 2>]
Out[3]= vec[1, 2]
```

Remove the rest

```mathematica
In[4]:= RemoveNotation[RowBox[{"<", a__, ">"}] ⟹ vec[a__]]; ToString[vec[1, 2]]
Out[4]= "vec[1, 2]"
```

Another notation

```mathematica
In[5]:= Notation[SuperscriptBox[a_, "T"] ⟺ Transpose[a_]]; Transpose[q]
Out[5]= q^T
```

It is active in input

```mathematica
In[6]:= FullForm[Hold[m^T]]
Out[6]= Hold[Transpose[m]]
```

Remove both directions

```mathematica
In[7]:= RemoveNotation[SuperscriptBox[a_, "T"] ⟺ Transpose[a_]]; Transpose[q]
Out[7]= Transpose[q]
```

The input is a power again

```mathematica
In[8]:= FullForm[Hold[m^T]]
Out[8]= Hold[Power[m, T]]
```

Nothing is left to remove: a message and $Failed

```mathematica
In[9]:= RemoveNotation[SuperscriptBox[a_, "T"] ⟺ Transpose[a_]]
Out[9]= $Failed
```

The builtin meaning of the dot returns

```mathematica
In[10]:= Notation[RowBox[{a_, ".", b_}] ⟹ join[a_, b_]]; RemoveNotation[RowBox[{a_, ".", b_}] ⟹ join[a_, b_]]; {1, 2} . {3, 4}
Out[10]= 11
```

## Implementation notes

**Algorithm.** `change_notation` in `src/notation.c` serves `Notation` and `RemoveNotation`; the name of the function that was called decides which. The
argument is compiled by `compile_pair`, exactly as for a declaration. The list of rules is then searched for entries with the same head, the same
token and the same fixed variables. For each match, the reading or writing flag named by the arrow is cleared. A rule with neither
flag left is unlinked and freed.

After a change the evaluation clock is advanced (`eval_clock_bump`), so that cached results do not keep the old form. If nothing matched, the
function emits `RemoveNotation::notdef` and returns `$Failed`.

**Data structures.** The linked list `notation_rules`, shared with `Notation` and `InfixNotation`.

**Complexity / limits.** Linear in the number of declarations. Only the shapes that `Notation` supports are accepted. Attributes: `HoldAllComplete`,
`Protected`.

**Attributes:** `HoldAllComplete`, `Protected`.

## References

- Source: [`src/notation.c`](https://github.com/stblake/mathilda/blob/main/src/notation.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)

## Notes & additional examples

### Notes

`RemoveNotation[boxes ⟺ expr]` removes a declaration made with `Notation`. Write the same boxes and the same expression; the names of the pattern variables
do not matter. The arrow selects what is removed: `⟺` both directions, `⟹` input, `⟸` output. Functions and their
definitions are not affected.

If no declaration matches, the message `RemoveNotation::notdef` is given and the result is `$Failed`. Declarations made inside `Block` need no
removal. For operators declared with `InfixNotation`, use `RemoveInfixNotation`.

# All

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`All`**

selects everything: all elements in Part (m\[\[All, 1\]\]), all levels or the whole range in an option such as PlotRange -\> All.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

The second column: all rows, element 2

```mathematica
In[1]:= m = {{1, 2, 3}, {4, 5, 6}}; m[[All, 2]]
Out[1]= {2, 5}
```

Assign to a whole column

```mathematica
In[2]:= m[[All, 1]] = 0; m
Out[2]= {{0, 2, 3}, {0, 5, 6}}
```

All rows, the first two columns

```mathematica
In[3]:= Take[{{a, b, c}, {d, e, f}}, All, 2]
Out[3]= {{a, b}, {d, e}}
```

Keep the empty string at the end

```mathematica
In[4]:= StringSplit["a,b,,c,", ",", All]
Out[4]= {"a", "b", "", "c", ""}
```

Every level, including the whole expression

```mathematica
In[5]:= Level[f[g[x], y], All]
Out[5]= {x, g[x], y, f[g[x], y]}
```

The first element of each value of an association

```mathematica
In[6]:= <|"p" -> {1, 2}, "q" -> {3, 4}|>[[All, 1]]
Out[6]= <|"p" -> 1, "q" -> 3|>
```

## Implementation notes

**What it is.** A plain symbol with the attribute `Protected`, which it gets from the table
`builtin_attrs` in `src/attr.c`. It has no value and no function; each function that accepts it
compares its argument with the interned name `SYM_All`.

**Who reads it.** `src/part.c` treats it as the span of all elements, both when taking parts and when
assigning to them. `src/list/take_drop.c` does the same for `Take` and `Drop`, and
`src/list/subsets.c` for the sizes of subsets. The functions with level specifications
(`src/funcprog.c`) read it as the levels from 0 to infinity. `src/strings/stringsplit.c` checks it
as the third argument, `spec_covers` in `src/message.c` for `Quiet`, and the graphics
code as an option value. Where a function does not expect it, `All` is just an
unknown symbol.

**Attributes:** `Protected`.

## References

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

`All` is a symbol without a value. It means "everything" in a place where a function expects a part
specification, a level specification or an option value:

| where | meaning |
|---|---|
| `expr[[All, ...]]`, `Take`, `Drop` | all elements at that level |
| `Level`, `Cases`, `Count`, `Position` | all levels, the whole expression included |
| `StringSplit[s, patt, All]` | keep empty strings at the ends |
| `Quiet[expr, All]` | all messages |
| `PlotRange -> All` | show all points |

`None` is the opposite in several of these places.

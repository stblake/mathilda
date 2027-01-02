# Notation

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Notation[boxes ⟺ expr]`**

declares a literal RowBox pattern and its expression.

<details>
<summary>Notes</summary>

Use ⟹ for input only or ⟸ for output only. Example: Notation\[RowBox\[{"\<",a\_\_,"\>"}\] ⟺ v\[a\_\_\]\].

</details>

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

Display a function with angle brackets

```mathematica
In[1]:= Notation[RowBox[{"<", a__, ">"}] ⟺ vec[a__]]; vec[1, 2, 3]
Out[1]= <1, 2, 3>
```

The same notation is accepted as input

```mathematica
In[2]:= FullForm[<x, y>]
Out[2]= vec[x, y]
```

A letter as superscript

```mathematica
In[3]:= Notation[SuperscriptBox[a_, "T"] ⟺ Transpose[a_]]; Transpose[q]
Out[3]= q^T
```

It is read as the function

```mathematica
In[4]:= m = {{1, 2}, {3, 4}}; m^T
Out[4]= {{1, 3}, {2, 4}}
```

A prefix operator with fixed variables; the arguments of Notation are held

```mathematica
In[5]:= Notation[RowBox[{"∇", f_}] ⟺ Grad[f_, {x, y}]]; Attributes[Notation]
Out[5]= {HoldAllComplete, Protected}
```

The gradient; a notation can be used from the next input on

```mathematica
In[6]:= ∇ (x^2 y)
Out[6]= {2 x y, x^2}
```

Output only

```mathematica
In[7]:= Notation[RowBox[{"(", a__, ")"}] ⟸ tuple[a__]]; tuple[1, 2]
Out[7]= (1, 2)
```

Input only, so the display does not change

```mathematica
In[8]:= Notation[RowBox[{a_, " ", b_}] ⟹ NonCommutativeMultiply[a_, b_]]; NonCommutativeMultiply[p, q]
Out[8]= p ** q
```

A space now means another product

```mathematica
In[9]:= FullForm[Hold[p q]]
Out[9]= Hold[NonCommutativeMultiply[p, q]]
```

An operator symbol; the second argument is its spelling in text

```mathematica
In[10]:= Notation[FractionBox["∂", RowBox[{"∂", "x"}]] ⟺ ddx[x], "∂/∂x"]; ddx[x]
Out[10]= ∂/∂x
```

Inside Block a declaration is temporary

```mathematica
In[11]:= Block[{}, Notation[RowBox[{a_, ".", b_}] ⟺ join[a_, b_]]; ToString[join[u, v]]]
Out[11]= "u . v"
```

Outside it is gone

```mathematica
In[12]:= join[u, v]
Out[12]= join[u, v]
```

## Implementation notes

**Algorithm.** `change_notation` implements all four notation functions. `compile_pair` matches the declaration against a small set of literal shapes and
fills in a `NotationRule`: the kind (angle brackets, parentheses, neighbours, superscript, prefix, grid, coordinate), the token, the
head, the precedence, and flags for reading and writing. A rule that overlaps an existing one is rejected.

**Reading.** The parser asks `notation_reader` and its relatives whether a token has a rule. They answer only while `notation_set_reading` has switched
notation on, which the command line, script files, `ToExpression` and `MakeExpression` do around each parse. Library files and `Get` read plain
syntax. No user function is called during reading.

**Writing.** The printers, the LaTeX writer and the box builder call `notation_writer` to find a rule for the head and the number of
arguments.

**Data structures.** A linked list of rules. `Block` saves and restores it with `notation_save` and `notation_restore`.

**Complexity / limits.** A lookup is linear in the number of declarations. Attributes: `HoldAllComplete`, `Protected`.

**Attributes:** `HoldAllComplete`, `Protected`.

## References

- Source: [`src/notation.c`](https://github.com/stblake/mathilda/blob/main/src/notation.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)

## Notes & additional examples

### Notes

`Notation[boxes ⟺ expr]` declares how a function is written. The arrow gives the direction: `⟺` for input and output, `⟹` for input only,
`⟸` for output only. The pattern variables `a_` (one argument) and `a__` (a sequence) must be the same on both sides. These
patterns are supported:

| boxes | expression |
|---|---|
| `RowBox[{"<", a__, ">"}]`, `RowBox[{"(", a__, ")"}]` | `f[a__]` |
| `RowBox[{a_, " ", b_}]`, `RowBox[{a_, ".", b_}]` | `f[a_, b_]` |
| `SuperscriptBox[a_, "T"]`, with any single letter | `f[a_]` |
| `RowBox[{"∇", a_}]`, also with `∇·`, `∇×`, `∇²` | `f[a_]` or `f[a_, {x, y}]` |
| `RowBox[{"[", GridBox[a_], "]"}]` | `a_`, matrices in square brackets |
| `RowBox[{"d", "x"}]` or a fraction such as `∂/∂x`, with the text, such as `"dx"`, as second argument | `f[x]` |

Any other form gives the message `Notation::syntax` and `$Failed`; a second declaration for the same input or the same function gives
`Notation::conflict`. An input line is read as a whole before it is evaluated, so a new notation can be typed from the next
input on. Declarations last for the session and affect only what you type and see: files read with `Get` always use
plain syntax. Use `InfixNotation` for an infix operator, and `RemoveNotation` to undo a declaration.

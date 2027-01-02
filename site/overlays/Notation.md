### Worked examples

```mathematica
In[1]:= Notation[RowBox[{"<", a__, ">"}] ⟺ vec[a__]]; vec[1, 2, 3]  (* Display a function with angle brackets *)
In[2]:= FullForm[<x, y>]  (* The same notation is accepted as input *)
In[3]:= Notation[SuperscriptBox[a_, "T"] ⟺ Transpose[a_]]; Transpose[q]  (* A letter as superscript *)
In[4]:= m = {{1, 2}, {3, 4}}; m^T  (* It is read as the function *)
In[5]:= Notation[RowBox[{"∇", f_}] ⟺ Grad[f_, {x, y}]]; Attributes[Notation]  (* A prefix operator with fixed variables; the arguments of Notation are held *)
In[6]:= ∇ (x^2 y)  (* The gradient; a notation can be used from the next input on *)
In[7]:= Notation[RowBox[{"(", a__, ")"}] ⟸ tuple[a__]]; tuple[1, 2]  (* Output only *)
In[8]:= Notation[RowBox[{a_, " ", b_}] ⟹ NonCommutativeMultiply[a_, b_]]; NonCommutativeMultiply[p, q]  (* Input only, so the display does not change *)
In[9]:= FullForm[Hold[p q]]  (* A space now means another product *)
In[10]:= Notation[FractionBox["∂", RowBox[{"∂", "x"}]] ⟺ ddx[x], "∂/∂x"]; ddx[x]  (* An operator symbol; the second argument is its spelling in text *)
In[11]:= Block[{}, Notation[RowBox[{a_, ".", b_}] ⟺ join[a_, b_]]; ToString[join[u, v]]]  (* Inside Block a declaration is temporary *)
In[12]:= join[u, v]  (* Outside it is gone *)
```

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

### Worked examples

```mathematica
In[1]:= LeanForm[x^2 + 2 x + 1]  (* Lean 4 operators with their usual spacing *)
```

```mathematica
In[1]:= LeanForm[a/b - 3 c]  (* negative terms are written as subtraction *)
```

```mathematica
In[1]:= LeanForm[3/4 x]  (* a rational coefficient is kept as a parenthesised factor *)
```

```mathematica
In[1]:= LeanForm[x^-2]  (* a negative power becomes a reciprocal *)
```

```mathematica
In[1]:= LeanForm[ForAll[x, x^2 >= 0]]  (* quantifiers become Lean binders *)
```

```mathematica
In[1]:= LeanForm[x == y && z != 2]  (* relations and connectives use Lean's symbols *)
```

```mathematica
In[1]:= LeanForm[Sqrt[x] + Sin[y]]  (* elementary functions map to Mathlib names *)
```

```mathematica
In[1]:= LeanForm[Function[x, x + 1]]  (* a pure function becomes a lambda *)
```

### Notes

- `LeanForm` is an inert display wrapper. The printer renders its argument as Lean 4 text through `lean_form_string` (`src/print_lean.c`), and `ToString[LeanForm[e]]` gives the text.
- `=` `≠` `<` `≤` `>` `≥`, `∧` `∨` `¬` `→` `↔`, `∀`/`∃` binders, `fun x => b`, `[a, b]` lists. `Log`, `Exp`, `Sin`, `Cos`, `Tan`, `ArcTan`, `Sinh`, `Cosh`, `Pi`, `E`, `I` and `Sqrt` map to `Real.*` and `Complex.I`. Any other `f[x, y]` prints as the application `f x y`.
- A symbol that is not a plain Lean identifier (one with `$` or a context mark, or a Lean keyword) is escaped in French quotes, e.g. `«$x»`.
- The display form never refuses. The strict translator behind ``Lean`Internal`ToLean`` (`lean_form_string_ex`) shares the printer but rejects anything with no faithful Lean counterpart.
- Attributes: `Protected`.

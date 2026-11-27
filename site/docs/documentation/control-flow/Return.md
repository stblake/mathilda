# Return

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Return[expr]`**

returns the value expr from a function.

**`Return[]`**

returns the value Null.

**`Return[expr, h]`**

returns expr from the nearest enclosing construct whose head is h.

**`Return[expr]`**

exits control structures within the definition of a function,

**`Return[expr, h]`**

exits at once, through any builtin, to the nearest

<details>
<summary>Notes</summary>

and gives the value expr for the whole function. It passes through If, Which, Switch, CompoundExpression, Module, Block, With, Catch, While, For and pure functions. It is consumed by the definition (a DownValue, OwnValue, SubValue or UpValue), or by an enclosing Do or Scan, which then gives expr. Elsewhere it stays a value: Table\[Return\[1\], {2}\] is {Return\[1\], Return\[1\]}. enclosing Module, Block, With, Function, Do, For, While, Scan or definition of h.

</details>

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (5)

```mathematica
In[1]:= f[x_] := Module[{}, With[{a = 2 x}, If[x > 0, Return[a]]]; 0]; {f[3], f[-3]}
Out[1]= {6, 0}

In[2]:= g[] := Module[{}, Do[If[i == 2, Return[i]], {i, 3}]; 99]; g[]
Out[2]= 99

In[3]:= h[] := Module[{}, Do[If[i == 2, Return[i, Module]], {i, 3}]; 99]; h[]
Out[3]= 2

In[4]:= k[] := Module[{}, Table[If[i == 2, Return[i, Module], i], {i, 3}]; 99]; k[]
Out[4]= 2

In[5]:= Module[{}, Do[Return[5, Block], {3}]]
Out[5]= Return[5, Block]
```

### Applications (3)

Return exits the enclosing Function body

```mathematica
In[6]:= Function[x, If[x > 0, Return[pos], Return[neg]]][3]
Out[6]= Return[pos]
```

Breaks out of a loop inside a Module

```mathematica
In[7]:= h[n_] := Module[{s = 0}, Do[s += i; If[s > 10, Return[i]], {i, 1, n}]]; h[10]
Out[7]= 5
```

The two-argument form targets a named boundary; with no Block here it survives

```mathematica
In[8]:= Module[{}, Do[Return[5, Block], {3}]]
Out[8]= Return[5, Block]
```

## Implementation notes

**Algorithm.** `Return` has no C builtin handler; it is a control-flow marker (just `ATTR_PROTECTED` in `attr.c`) recognized by `eval_classify_return` in `src/eval.c`. A `Return[...]` expression simply evaluates to itself and bubbles up through `CompoundExpression` and enclosing constructs unchanged until it reaches a boundary that inspects it. `eval_classify_return(e, boundary_head, &out)` uses pointer equality on the interned `SYM_Return` head and returns one of three actions: `CONSUME` with an out-value (the loop yields it), `PROPAGATE` (keep bubbling), or `NONE`. `Return[]` consumes with a fresh `Null`; `Return[expr]` consumes at the nearest boundary regardless of head, copying `expr`; `Return[expr, h]` consumes only at a boundary whose head symbol equals `h` (else PROPAGATE). The classifier is deliberately side-effect free — the single allocation on CONSUME is the copied payload, needed because the caller frees the original marker. The iteration loops (`Do`/`For`/`While`) call it via `iter_flow_classify`, and the body of user functions / `CompoundExpression` is the other principal boundary. Extra arguments beyond the second are ignored.

- `Protected`. No Hold attributes: arguments are evaluated before the marker takes effect.
- `Return[a, b, c]` (three or more arguments) is not a Return and stays as it is.

**Attributes:** `Protected`.

## References

**See also:** [Do](../../control-flow/Do/), [Scan](../../functional-programming/Scan/), [While](../../control-flow/While/), [For](../../control-flow/For/), [Module](../../scoping-constructs/Module/), [Block](../../scoping-constructs/Block/), [With](../../scoping-constructs/With/), [Function](../../functional-programming/Function/)

- Source: [`src/eval.c`](https://github.com/stblake/mathilda/blob/main/src/eval.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_dialog.c`](https://github.com/stblake/mathilda/blob/main/tests/test_dialog.c)
- Tests: [`tests/test_flint_polymat.c`](https://github.com/stblake/mathilda/blob/main/tests/test_flint_polymat.c)
- Tests: [`tests/test_iter.c`](https://github.com/stblake/mathilda/blob/main/tests/test_iter.c)

## Notes & additional examples

### Notes

`Return[expr]` yields `expr` from the innermost enclosing scope or loop boundary —
`Function`, `Module`, `Block`, `With`, `Do`, `For` or `While`. `Return[]` is
shorthand for `Return[Null]`.

`CompoundExpression` and the `Hold`-free heads (`If`, `Which`, `Switch`, …) let
the marker bubble through unchanged so it can reach the enclosing boundary. The
two-argument `Return[expr, h]` skips past intervening boundaries to the nearest
one whose head is `h`; if none matches, the marker survives at top level as a
literal expression (as in the third example, where there is no enclosing `Block`).

# Composition

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Composition[f1, f2, f3, ...]`**

represents a composition of the functions f1, f2, f3, ....

<details>
<summary>Notes</summary>

Composition allows you to build up compositions of functions which can later be applied to specific arguments. Applied to arguments, the composition acts innermost-first: Composition\[f, g, h\]\[x, y\]  -\>  f\[g\[h\[x, y\]\]\]. Composition has the attributes Flat and OneIdentity. Composition can be entered in the form f1 @\* f2 @\* .... Composition objects containing Identity or InverseFunction\[f\] are automatically simplified when possible:

```text
Composition[]                       ->  Identity
Composition[f]                      ->  f
Composition[f, Identity, g]         ->  Composition[f, g]
```

Composition\[f, InverseFunction\[f\]\]  -\>  Identity.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (5)

```mathematica
In[1]:= Composition[f, g, h][x, y]
Out[1]= f[g[h[x, y]]]

In[2]:= f @* g @* h @ x
Out[2]= f[g[h[x]]]

In[3]:= Composition[f, Identity, g]
Out[3]= Composition[f, g]

In[4]:= Composition[f, InverseFunction[f]][x]
Out[4]= x

In[5]:= Composition[f, g] @* Composition[a, b]
Out[5]= Composition[f, g, a, b]
```

### Worked examples (3)

```mathematica
In[6]:= Composition[f, g, h][x, y]
Out[6]= f[g[h[x, y]]]

In[7]:= Composition[f, Identity, g]
Out[7]= Composition[f, g]

In[8]:= Composition[f, InverseFunction[f]]
Out[8]= Identity
```

### Applications (3)

```mathematica
In[9]:= Composition[f, g, h][x]
Out[9]= f[g[h[x]]]

In[10]:= Composition[Sqrt, Abs][-16]
Out[10]= 4

In[11]:= Composition[f, InverseFunction[f]]
Out[11]= Identity
```

## Implementation notes

`builtin_composition` (`src/core.c`) handles only the algebraic simplifications of `Composition[f1,...,fn]`: `Composition[]` -> `Identity`, `Composition[f]` -> `f`, dropping `Identity` arguments, and cancelling adjacent `f`/`InverseFunction[f]` pairs (in either order, iterated to fixed point). The actual application `Composition[f1,...,fn][args]` -> `f1[f2[...fn[args]...]]` is performed in the evaluator (`eval.c`). The symbol carries `ATTR_FLAT | ATTR_ONEIDENTITY`.

**Attributes:** `Flat`, `OneIdentity`, `Protected`.

## References

**See also:** [Flat](../../expression-information/Flat/), [OneIdentity](../../expression-information/OneIdentity/), [Identity](../../expression-information/Identity/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_compile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile.c)
- Tests: [`tests/test_parse.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parse.c)
- Tests: [`tests/test_sparse_func.c`](https://github.com/stblake/mathilda/blob/main/tests/test_sparse_func.c)

## Notes & additional examples

### Notes

`Composition[f1, f2, ...]` represents a function that acts innermost-first when applied. It has attributes `Flat` and `OneIdentity`, and can be entered as `f1 @* f2 @* ...`. Compositions containing `Identity` or `InverseFunction[f]` automatically simplify.

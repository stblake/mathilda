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

## Examples (18)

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

### Applications (10)

The last function is applied first

```mathematica
In[9]:= Composition[f, g, h][x]
Out[9]= f[g[h[x]]]
```

Infix form; the innermost function gets all the arguments

```mathematica
In[10]:= (f @* g)[x, y]
Out[10]= f[g[x, y]]
```

Abs, then Sqrt

```mathematica
In[11]:= Composition[Sqrt, Abs][-16]
Out[11]= 4
```

A function built from two others, without naming a variable

```mathematica
In[12]:= Map[StringReverse @* ToString, {123, 456}]
Out[12]= {"321", "654"}
```

Identity is dropped

```mathematica
In[13]:= Composition[f, Identity, g]
Out[13]= Composition[f, g]
```

A function and its inverse cancel

```mathematica
In[14]:= Composition[f, InverseFunction[f], g]
Out[14]= g
```

Nested compositions are flattened

```mathematica
In[15]:= Composition[Composition[f, g], h]
Out[15]= Composition[f, g, h]
```

The inverses in reverse order

```mathematica
In[16]:= InverseFunction[Composition[Sin, Exp]]
Out[16]= Composition[Log, ArcSin]
```

The chain rule

```mathematica
In[17]:= D[Composition[Sin, Exp][x], x]
Out[17]= E^x Cos[E^x]
```

From a list of functions: square, double, add 1

```mathematica
In[18]:= steps = {# + 1 &, 2 # &, #^2 &}; (Composition @@ steps)[3]
Out[18]= 19
```

## Implementation notes

**Algorithm.** Two parts of the system work together.

`builtin_composition` calls `composition_simplify`, which removes `Identity` and cancels adjacent pairs
of `f` and `InverseFunction[f]` in either order, repeating until no pair is left. No arguments give
`Identity`, and one argument gives the function itself. If nothing changes, the composition stays
as it is, since it is a normal form.

The application `Composition[f1, ..., fn][args]` is handled in `evaluate_step_core` in `src/eval.c`, which
builds `f1[f2[... fn[args]]]` and lets the evaluator continue. Only the innermost function receives
several arguments.

**Attributes.** `Flat`, `OneIdentity` and `Protected`. The attribute `Flat` merges nested compositions.

**Complexity / limits.** Linear in the number of functions, except that cancelling many pairs rescans the
list after each one. Inverses are recognised only in the form `InverseFunction[f]`.

**Attributes:** `Flat`, `OneIdentity`, `Protected`.

## References

**See also:** [Flat](../../expression-information/Flat/), [OneIdentity](../../expression-information/OneIdentity/), [Protected](../../expression-information/Protected/), [Identity](../../expression-information/Identity/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_compile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile.c)
- Tests: [`tests/test_parse.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parse.c)
- Tests: [`tests/test_solve.c`](https://github.com/stblake/mathilda/blob/main/tests/test_solve.c)

## Notes & additional examples

### Notes

`Composition[f1, ..., fn]`, or `f1 @* ... @* fn`, is the function that applies `fn` first and `f1` last. It
is useful as an argument of `Map`, `Select` and similar functions. `RightComposition` applies the
functions in the order in which they are written. `Composition[]` is `Identity` and `Composition[f]` is `f`.

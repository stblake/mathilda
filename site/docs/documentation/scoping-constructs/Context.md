# Context

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Context[]`**

gives the current context ($Context).

**`Context[sym]`**

gives the context in which sym resides.

**`Context["name"]`**

gives the context of the symbol named "name" if it exists.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= BeginPackage["Test`"]; T1 = 137; $T2 = 42;

In[2]:= {Context[T1], Context[$T2]}
Out[2]= {"Test`", "Test`"}

In[3]:= EndPackage[]; {Context[$T2], Context[$Version], Context[Pi], Context[x]}
Out[3]= {"Test`", "System`", "System`", "Test`"}
```

### Applications (2)

```mathematica
In[4]:= Context[]
Out[4]= "Global`"

In[5]:= Context[Sin]
Out[5]= "System`"
```

## Options & behaviour

**The `Mathilda`` context.** About 65 kernel builtins and variables have no
counterpart among the reference language's `System`` names. Examples are
`DataType`, `NDArray`, `ToNDArray`, `CompileDiagnostics`, `PDEClassify`, the
`Hypergraph*` family and `$SimplifyDebug`. They report `"Mathilda`"`.
- `Mathilda`` is on the default `$ContextPath`
  (`{"Global`", "Mathilda`", "System`"}`, after any loaded packages) and is
  listed in `$Packages`, so the names work bare at the top level.

**Kernel packages.** Some kernel functions are packages that the kernel reads
itself: `FullSimplify``, `SeparablePolynomialDecomposition`` and `Lean`` at
startup, and Integrate's method packages (`ParallelMixed``, `Trager``, ...)
when they are first needed. Their contexts are not put on `$ContextPath` or
`$Packages`, which list only what the user loaded. A fresh session's
`$ContextPath` is `{"Global`", "Mathilda`", "System`"}`.
- Their exported symbols still resolve by short name and print short:
  `Certify` is ``Lean`Certify``, and `Context[Certify]` is `"Lean`"`.
- A user's own `Global`` symbol of the same name comes first at the top level.
- Inside `BeginPackage` they are not visible, as before. A package that wants
  them asks for them, for example `BeginPackage["P`", {"Lean`"}]`.
- `Needs["Lean`"]` does not reload the package. It puts `Lean`` on
  `$ContextPath`, as asked.
- `Mathilda`Name` reaches the builtin from anywhere.
- `Needs["Mathilda`"]` is a no-op.

**Resolution inside a package.** `BeginPackage["P`"]` sets `$ContextPath` to
`{"P`", "System`"}`. A bare name then resolves to an existing symbol only if
its home context is visible, meaning it is current or on `$ContextPath`.
`System`` is always visible.
- Neither a `Global`` symbol (even one that has a value, or one the kernel's
  own `.m` code created) nor a Mathilda-only builtin is visible inside a
  package. A package's `x` or `DataType` is therefore a new ``P`x`` or
  ``P`DataType``, and defining it raises no `Set::wrsym`.
- After `EndPackage[]` the package symbol comes first on the path.
- `EndPackage[]` closes the innermost `BeginPackage` even when a
  `Begin["`Private`"]` inside it was never closed: the open `Begin` frames are
  unwound first, so `$Context` and `$ContextPath` return to their values before
  `BeginPackage` (EndPackage#1; it used to pop only the `Begin`). With no open
  package it issues `EndPackage::noctx`.
- A package that wants the kernel builtins asks for them:
  `BeginPackage["P`", {"Mathilda`"}]`.
- `BeginPackage["P`", {"need1`", ...}]` first calls `Needs` on each needed
  context not already loaded, as in the reference, so the package it names is
  read (or reported: `Get::noopen`, `Needs::nocont`), then sets the path to
  `{"P`", "need1`", ..., "System`"}`. A kernel package read by `LoadModule`
  orders its own loads and is left alone.
- `Begin["ctx`"]` without `BeginPackage` leaves the path unchanged, so
  `Global`` and `Mathilda`` stay visible.

- `Context["`x"]` resolves the relative name against `$Context` (audit Context#1). `Begin` rejects a context whose segments are not symbol names (`Begin::cxt`, audit Begin#1).

## Implementation notes

`builtin_context` (`src/context.c`) has three forms. `Context[]` returns `context_current()` (the `g_current` string, default `"Global`"`). `Context[sym]` / `Context["name"]` (the symbol form is held — `ATTR_HOLDFIRST`) report the symbol's context: if the name already carries a backtick prefix it is peeled off and returned via `context_prefix_len`; otherwise the symbol is looked up with `symtab_lookup` and reported as `"System`"` when it is a builtin (`def->builtin_func != NULL`), else `"Global`"`. An unknown string-form name emits `Context::notfound` and leaves the call unevaluated; an unassigned bare symbol defaults to `"Global`"`.

- `Protected`, `HoldFirst`.
- A qualified symbol reports its prefix (`Context[a`b`x]` is `"a`b`"`).
- A bare symbol reports `"System`"` in four cases: builtins; kernel System
  symbols without a function definition (`Pi`, `Automatic`, `List`,
  `$Version`, `$Failed`, …); heads defined by the kernel's own `.m`
  modules, such as `DiracDelta`; and a new symbol first written with an
  explicit ``System` `` context. Otherwise it reports `"Global`"`.
  - **Explicit `System`` context** (issue #201). A name written with a context
    is created in that context: after ``System`MyTint = 1``, `Context[MyTint]`
    is `"System`"`, `Names["System`MyTint"]` lists it, and a package's private
    code that writes `MyTint` finds it (`System`` is on every `$ContextPath`).
    This holds for any spelling (``System`myTint`` too). Only a name that does
    not exist yet is created in `System``: a kernel symbol, or a `Global``
    symbol already written (even without a value), is not moved. Since
    `Global`` and `System`` symbols share bare names, ``System`x`` then refers
    to that existing symbol.
  - The module case is decided when the symbol is first defined inside a
    module load, and only for names spelled like System names (a leading
    capital or `$`). A module's lowercase pattern variables stay ordinary, and
    a scratch name the kernel interns (`x`, `t`) is `Global`` once you define it.
  - `Names` uses the same rule (`context_home`), so `Names["Global`*"]` in a
    fresh session lists no kernel symbols.
- New symbols, **including `$`-prefixed ones**, are created in `$Context`: inside
  `BeginPackage["P`"]` or `Begin["P`"]`, `$x = 1` creates ``P`$x`` (issue #104).
  System `$`-variables (`$RecursionLimit`, `$Assumptions`, …) still resolve to
  System. After `EndPackage[]` the short name `$x` finds ``P`$x`` via `$ContextPath`.
- `Context["name"]` resolves a bare name the way the parser does, through
  `$Context` and then `$ContextPath`: after `EndPackage[]`, `Context["f"]`
  reports the package context of an existing ``P`f``.
- **Search order for a bare name.** The contexts on `$ContextPath` are
  searched in order, and the first that already has the symbol wins; then
  `$Context`; otherwise the symbol is created in `$Context`. `Global`` takes
  part at its own position even though its symbols are stored under bare
  names: after `zz = 1`, appending `"Foo`Private`"` to the path and defining
  ``Foo`Private`zz`` leaves `zz` meaning `Global`zz`, while a context put
  *before* `Global`` (as `EndPackage` does) wins over it. So a symbol typed
  before a package loads does not hide the package's export of that name.
  Two deviations remain: a non-`Global`` `$Context` (inside `Begin`) is
  searched before the path, and `System``/`Mathilda`` names are found after
  the explicit path contexts. No `General::shdw` warning is emitted.
- `Context["name"]` for a name that does not exist emits `Context::notfound`
  and stays unevaluated.

**Attributes:** `HoldFirst`, `Protected`.

## References

**See also:** [$Context](../../scoping-constructs/$Context/), [Protected](../../expression-information/Protected/), [HoldFirst](../../expression-information/HoldFirst/), [Pi](../../mathematical-constants/Pi/), [Automatic](../../expression-information/Automatic/), [List](../../lists-and-iteration/List/), [$Version](../../expression-information/$Version/), [$Failed](../../control-flow/$Failed/)

- Source: [`src/context.c`](https://github.com/stblake/mathilda/blob/main/src/context.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_bertrand_data.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bertrand_data.c)
- Tests: [`tests/test_bronstein_hermite_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bronstein_hermite_special.c)
- Tests: [`tests/test_bronstein_params.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bronstein_params.c)

## Notes & additional examples

### Notes

`Context[]` returns the current context (the same value as `$Context`), while `Context[sym]` returns the context in which a symbol lives — built-ins such as `Sin` reside in `"System`"`.

# Block

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Block[{x, y, ...}, expr]`**

evaluates expr with local values for x, y, ....

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (4)

```mathematica
In[1]:= x = 10
Out[1]= 10

In[2]:= Block[{x = 3}, x^2]
Out[2]= 9

In[3]:= x
Out[3]= 10

In[4]:= Block[{n = 5}, Sum[k, {k, 1, n}]]
Out[4]= 15
```

## Implementation notes

**Algorithm.** `builtin_block` (in `src/modular.c`) implements **dynamic scoping** by save/restore of global symbol state — it does *not* rename anything (contrast `Module`). `Block` carries `HoldAll | Protected` (set in `src/attr.c`). For each local `x` (or `x = init`) the handler looks up the symbol's `SymbolDef`, saves its current `own_values` chain and `attributes` into a `SavedVar` record, then clears `own_values` to `NULL` so the name is unbound inside the block. If an initializer is given it is evaluated (in the surrounding scope) and installed as a fresh `OwnValue` on the *same* global symbol.

The body is then `evaluate`d directly — any reference to `x` anywhere in the call tree (even inside functions defined elsewhere) sees the block-local value, which is the defining property of dynamic scope. `Return[v]`/`Return[v, Block]` is trapped via `eval_classify_return`. On exit the handler frees the OwnValues created during the block and restores each symbol's saved `own_values` and `attributes`, so the global binding is left exactly as it was — even if the body threw or returned early.

**Data structures.** A `SavedVar[]` array (name, saved `Rule*` own-value list, saved attribute bitmask) parallel to the variable list.

- `HoldAll`, `Protected`.
- Affects only values, not names.
- **Localises attributes and built-in rules too** (v0.6170), as in the reference: inside
  `Block[{f}, ...]` the symbol has no attributes and no C builtin, so `Attributes[f]` is `{}`,
  an `Orderless` `f[b, a]` stays unsorted, `Block[{Sin}, Sin[{0, 1}]]` is `Sin[{0, 1}]`, and
  `Block[{Message}, ...]` makes `Message` calls inert. Before, the attributes were saved and
  restored but never cleared. Inside `Block[{Times}, ...]` the reference still multiplies
  numbers (`Times[2, 3, b]` is `6 b`); Mathilda leaves a blocked `Times` entirely inert.
- Restores original values, attributes and builtins after execution.
- **A duplicate local is rejected** (audit Block#1): `Block[{x = 1, x = 2}, x]` issues
  `Block::dup` and stays unevaluated, leaving the outer `x` untouched; `Module::dup` and
  `With::dup` likewise. Before, the frame saved `x` twice and its exit restored `x = 1`.
- **The returned value is evaluated again once the symbols are restored**
  (v0.6053), as in the reference: `x = 5; Block[{x}, x + y]` is `5 + y`, and
  with `f[a_] := a^2`, `Block[{f}, f[3]]` is `9`. Before, the fixed-point stamp
  made while the symbol was blocked survived the restore, so these came back
  as `x + y` and `f[3]`.
- **A malformed local is rejected** (audit Block#2): `Block[{1}, 2]` issues `Block::lvsym` and stays unevaluated.
- **A Locked symbol cannot be localized** (issue #170), as in the reference: `Block[{s}, ...]`
  issues `Block::lockv` and `Block[{s = v}, ...]` `Block::lockt`, and the Block stays
  unevaluated. `Table`, `Module` and `With` are not affected.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [HoldAll](../../expression-information/HoldAll/), [Orderless](../../expression-information/Orderless/), [Message](../../control-flow/Message/), [Times](../../arithmetic/Times/), [Table](../../lists-and-iteration/Table/), [Module](../../scoping-constructs/Module/), [With](../../scoping-constructs/With/)

- Source: [`src/modular.c`](https://github.com/stblake/mathilda/blob/main/src/modular.c)
- Specification: [`docs/spec/builtins/scoping-constructs.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/scoping-constructs.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_abort_poison.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort_poison.c)
- Tests: [`tests/test_adversarial_regressions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_adversarial_regressions.c)
- Tests: [`tests/test_alg_curves_tuitman.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_tuitman.c)

## Notes & additional examples

### Notes

`Block` localizes the *values* of the listed symbols: it temporarily resets them for the duration of the body and restores the outer values on exit. Unlike `Module`, it does not rename the symbols, so the same global `x` is reused with a saved-and-restored value.

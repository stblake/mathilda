# Block

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Block[{x, y, ...}, expr]`**

evaluates expr with local values for x, y, .... Block\[{x = x0, ...}, expr\] gives x the value x0 for the duration; Block\[{x := x0, ...}, expr\] the delayed value x0.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

The value is changed for the time of the evaluation only

```mathematica
In[1]:= x = 10; {Block[{x = 3}, x^2], x}
Out[1]= {9, 10}
```

Block acts on functions that are called inside; Module makes a new variable, which g does not know

```mathematica
In[2]:= g := k^2; {Block[{k = 3}, g], Module[{k = 3}, g]}
Out[2]= {9, k^2}
```

Without an initial value the symbol has no value inside

```mathematica
In[3]:= {ValueQ[x], Block[{x}, ValueQ[x]], Block[{x}, Head[x]]}
Out[3]= {True, False, Symbol}
```

The initial values are computed in order

```mathematica
In[4]:= Block[{a = 1, b = a + 1}, {a, b}]
Out[4]= {1, 2}
```

The definitions of a function are saved too

```mathematica
In[5]:= f[n_] := n!; {Block[{f = Sqrt}, f[16]], f[4]}
Out[5]= {4, 24}
```

Even a built-in function can be replaced for a moment

```mathematica
In[6]:= Block[{Plus = Times}, 2 + 3]
Out[6]= 6
```

The old value comes back also after Throw

```mathematica
In[7]:= y = 1; {Catch[Block[{y = 2}, Throw[y]]], y}
Out[7]= {2, 1}
```

The usual way to change a setting for one computation

```mathematica
In[8]:= Block[{$RecursionLimit = 50}, $RecursionLimit]
Out[8]= 50
```

```mathematica
In[9]:= fib[n_] := Block[{u = 0, v = 1}, Do[{u, v} = {v, u + v}, n]; u]; fib[50]
Out[9]= 12586269025

In[10]:= Table[Block[{z = k}, z^2], {k, 4}]
Out[10]= {1, 4, 9, 16}

In[11]:= Attributes[Block]
Out[11]= {HoldAll, Protected}
```

## Implementation notes

**Algorithm.** `builtin_block` checks the list of variables; something that is not a list gives `Block::lvlist`, and a name that occurs twice `Block::dup`. `mth_block_enter` then saves and clears the state of each symbol: its OwnValues, DownValues, UpValues, attributes and the C handler of a builtin. That is why `Block[{Plus = Times}, ...]` works. The initial values are evaluated in order, each after the earlier variables have been set, and become OwnValues of the same global symbols.

The body is then evaluated as it stands; nothing is substituted. Any function called from it sees the temporary values. `mth_block_leave` discards what was defined inside and puts the saved state back. This also happens after `Throw`, `Abort` and `Return`, which reach this function as ordinary result expressions. `Return[v, Block]` is consumed here, while a plain `Return[v]` is passed on.

**Data structures.** An array with one record of saved values per variable.

**Complexity / limits.** The saved rule lists are moved and not copied, so the cost is small and does not depend on the number of definitions. Results cached by the evaluator are invalidated on entering and leaving. Attributes: `HoldAll`, `Protected`.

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
- **A delayed local** `x := x0` holds `x0` and evaluates it at each use (issue #232), with the Block's locals in force: `Block[{a = 1, b := a}, b]` is `1`. The symbol's own definitions are restored on exit as for any local.
- **A malformed local is rejected** (audit Block#2): `Block[{1}, 2]` issues `Block::lvsym`, `Block[{f[x] := 2}, 1]` `Block::lvset`, and the call stays unevaluated.
- **A Locked symbol cannot be localized** (issue #170), as in the reference: `Block[{s}, ...]`
  issues `Block::lockv` and `Block[{s = v}, ...]` `Block::lockt`, and the Block stays
  unevaluated. `Table`, `Module` and `With` are not affected.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [HoldAll](../../expression-information/HoldAll/), [Protected](../../expression-information/Protected/), [Orderless](../../expression-information/Orderless/), [Message](../../control-flow/Message/), [Times](../../arithmetic/Times/), [Table](../../lists-and-iteration/Table/), [Module](../../scoping-constructs/Module/), [With](../../scoping-constructs/With/)

- Source: [`src/modular.c`](https://github.com/stblake/mathilda/blob/main/src/modular.c)
- Specification: [`docs/spec/builtins/scoping-constructs.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/scoping-constructs.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_abort_poison.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort_poison.c)
- Tests: [`tests/test_adversarial_regressions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_adversarial_regressions.c)
- Tests: [`tests/test_alg_curves_tuitman.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_tuitman.c)

## Notes & additional examples

### Notes

- `Block[{x, y = v, ...}, body]` evaluates `body` while the listed symbols have no value or the given one. Afterwards their former values, definitions and attributes are back.
- The symbols themselves are not renamed. That is dynamic scoping: code called from the body sees the changed values. `Module` creates new symbols instead, and `With` inserts constants.
- If the result still contains a symbol without a value in the block, it is evaluated again outside and takes the outer value.
- `Return[v, Block]` leaves the block with the value `v`.
- Attributes: `HoldAll`, `Protected`.

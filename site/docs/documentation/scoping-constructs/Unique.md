# Unique

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Unique[x]`**

generates a new symbol x$nnn (numbered by $ModuleNumber); Unique\["x"\] generates xnnn; Unique\[\] generates $nnn; Unique\[{x, ...}\] gives a list of fresh symbols. Each is Temporary and never previously used.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= {Unique[a], Unique[{a, a}], Unique[{a, b}], Unique["x"], Unique[]}
Out[1]= {a$1, {a$2, a$3}, {a$4, b$4}, x1, $2}
```

### Applications (4)

```mathematica
In[2]:= Unique[]
Out[2]= $1

In[3]:= Unique[x]
Out[3]= x$1

In[4]:= Unique["c"]
Out[4]= c2

In[5]:= Unique[{p, q}]
Out[5]= {p$2, q$2}
```

## Options & behaviour

- `Unique["str"]` needs a valid symbol name: `Unique["1abc"]` issues `Unique::usym` (audit Unique#1).
- `Unique[x, attrs]` (and `Unique[{x, ...}, attrs]`) gives the fresh symbols the attributes `attrs` as well as `Temporary` (audit Unique#2).

- The `$ModuleNumber` counter is not bounded by the machine range: past
  `2^63 - 1` it keeps counting in GMP, so `$ModuleNumber = 2^63 - 1
  {Unique[w], Unique[v]}` is `{w$9223372036854775807, w$9223372036854775808}`
  (the second was `v$-9223372036854775808`), and `$ModuleNumber = 10^30` is
  honoured by `Unique` and `Module` alike.

## Implementation notes

**Algorithm.** `builtin_unique` (`src/modular.c`) generates fresh, never-before-used
symbols. `Unique[]` uses the prefix `"$"`; `Unique[x]` or `Unique["x"]` uses the
symbol's name or the string as prefix (`unique_prefix_of`); `Unique[{a, b, ...}]`
returns a list of fresh symbols, one per element, all sharing one numeric suffix
(the Wolfram behaviour). The suffix is drawn from the module counter
`module_number`, the same monotone source `Module` uses for its `x$n` temporaries.

`unique_make_batch` guarantees freshness by *scanning*: it advances
`module_number` until `prefix<n>` names no existing symbol for every prefix in
the batch, then takes that value and post-increments. Each generated symbol is
created with `expr_new_symbol` and tagged `ATTR_TEMPORARY`, and the user-visible
`$ModuleNumber` OwnValue is re-synced from the counter (`unique_sync_module_number`),
so `Unique` and `Module` share one numbering. An unusable prefix (not a symbol or
string) makes the batch fail and the head returns `NULL`.

**Attributes & limits.** `Unique` has no special attributes — its single argument
is evaluated normally. It accepts zero or one argument; the list form yields one
suffix-sharing symbol per element.

- `Protected`.
- Every suffix is advanced until the generated name is unused. In a list,
  distinct sources share one number (`{a$5, b$5}`), while a repeated source gets
  a new number each time (`Unique[{a, a}]` is `{a$5, a$6}`); `$ModuleNumber` then
  moves past the largest number used.
- `Unique["x"]` and `Unique[]` draw from their own counter, not `$ModuleNumber`.
- A user assignment to `$ModuleNumber` is honoured, as for `Module`.
- An argument that is neither a symbol nor a string emits `Unique::usym` and is
  left unevaluated.
- Created symbols have the `Temporary` attribute.
- **They are removed once nothing refers to them**, exactly like `Module`
  locals (same mechanism, same timing). Before, every `Unique` symbol stayed for
  the session, and so did every alpha-renamed local of capture avoidance
  (`Function[x, Function[y, x + y]][y]` minted a permanent `y$n`); internal
  `.m` methods that make a scratch symbol per call with `Unique` (Trager,
  ParallelMixedTower) grew the symbol table on every `Integrate`. A symbol that
  is still referenced -- stored in a variable, held in a result or a
  definition -- stays, with its values: `s = Unique["k"]; Evaluate[s] = 5` keeps
  `k1`.
- C code takes its scratch symbols from the same source
  (`mth_scratch_symbol(prefix)`, `src/modular.h`): the substitution variables
  of `Integrate`'s LinearRadicals, QuadraticRadicals, ChebychevAlgebraic,
  linear-argument and unknown-function methods, `Solve`'s compound-variable
  stand-ins and `Minimize`'s multipliers. They were interned from session-long
  counters (`Integrate`LinearRadicals`u$N`, `Solve$var$N`, ...) and never removed.
- The reclamation sweep runs to a fixed point, so a `Module` local whose value is
  a `Unique` symbol (`Module[{s = Unique["s"]}, ...]`) frees both in one sweep.

**Attributes:** `Protected`.

## References

**See also:** [Module](../../scoping-constructs/Module/), [Protected](../../expression-information/Protected/), [Temporary](../../scoping-constructs/Temporary/), [Integrate](../../calculus/Integrate/), [Solve](../../solutions-of-equations/Solve/), [Minimize](../../calculus/Minimize/)

- Source: [`src/modular.c`](https://github.com/stblake/mathilda/blob/main/src/modular.c)
- Specification: [`docs/spec/builtins/scoping-constructs.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/scoping-constructs.md)
- Tests: [`tests/test_audit_scoping_constructs.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_scoping_constructs.c)
- Tests: [`tests/test_bronstein_divisors_torsion.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bronstein_divisors_torsion.c)
- Tests: [`tests/test_parallelmixed_data.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parallelmixed_data.c)
- Tests: [`tests/test_parallelmixedtower.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parallelmixedtower.c)

## Notes & additional examples

### Notes

`Unique[]` generates a brand-new symbol, `Unique[x]` or `Unique["x"]` uses the
given name as a prefix, and `Unique[{a, b, ...}]` returns a list of fresh symbols
sharing one numeric suffix. Each name is formed from a prefix and a number drawn
from the `$ModuleNumber` counter — the same counter `Module` uses for its
locals.

Freshness is guaranteed by construction: the counter is advanced until the
candidate name is unused for every prefix in the batch, so a returned symbol has
never named anything before. Each generated symbol is `Temporary`.

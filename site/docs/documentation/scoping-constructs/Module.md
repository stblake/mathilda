# Module

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Module[{x, y, ...}, expr]`**

specifies that x, y, ... are local variables.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= x = 1; Module[{x = 2}, x + 1]
Out[1]= 3

In[2]:= x
Out[2]= 1
```

### Applications (5)

```mathematica
In[3]:= Module[{x = 5}, x^2 + 1]
Out[3]= 26

In[4]:= Module[{a = 2, b = 3}, a*b + a + b]
Out[4]= 11

In[5]:= f[n_] := Module[{s = 0}, s = n^2 + n; s]; f[4]
Out[5]= 20

In[6]:= g[n_] := Module[{f}, f[0] = 1; f[k_] := k*f[k - 1]; f[n]]; g[6]
Out[6]= 720

In[7]:= Module[{x = 1}, Do[x = x + 1/x, {5}]; x]
Out[7]= 969581/272890
```

## Options & behaviour

- **A malformed local is rejected** (audit Block#2): an entry that is neither a symbol nor `sym = v` (`Module[{f[1]}, 2]`) issues `Module::lvsym` and the call stays unevaluated. Local names of any length stay unique (audit Module#1).

## Performance

Against other systems, from the benchmark suite (same input, results cross-checked for agreement):

| case | Mathilda | Wolfram | Python |
|---|---:|---:|---:|
| return {real, int, mask}, then Total | 61.2 s | 0.344 s | 0.983 s |
| return {real, int}, then Total | 42 s | 0.219 s | 0.41 s |
| return {real, int, mask}, discarded | 41.5 s | 0.244 s | 0.972 s |
| return ragged {n, 1000, 100}, then Total | 20.2 s | 0.033 s | 0.051 s |
| return {real, real}, then Total | 0.89 s | 0.161 s | 0.242 s |

## Implementation notes

**Algorithm.** `builtin_module` (in `src/modular.c`) implements lexical scoping by **alpha-renaming** locals to unique temporaries. `Module` carries `HoldAll | Protected` (set in `src/attr.c`), so the variable list and body arrive unevaluated. The handler reads (and post-increments) the global `$ModuleNumber` counter and forms a per-invocation suffix; each local `x` (or `x = init`) becomes a fresh symbol `x$<n>` (e.g. `x$7`). Each temporary is tagged `ATTR_TEMPORARY`, and if it had an initializer (evaluated in the outer scope) that value is installed as an `OwnValue` on the renamed symbol.

The rename is applied to the body by `substitute_scoping`, a recursive tree walk over a `ScopingEnv` linked list mapping old name → replacement symbol. Crucially this walk is shadow-aware: when it descends into a *nested* scoping construct (`Module`/`Block`/`With`/`Function`/`Table`) that rebinds one of the same names, that name is dropped from the environment passed downward, so inner bindings are not corrupted; and binding RHSs are substituted with the outer environment (so `With[{q=...}, With[{k=q},...]]` resolves correctly) while binding LHS names are left intact. The renamed body is then `evaluate`d. `Return[v]` (or `Return[v, Module]`) targeting this boundary is trapped via `eval_classify_return`. Finally the `ScopingEnv`, the `VarInfo` temporaries, and the evaluated initializers are freed (the renamed symbols' OwnValues persist in the symbol table).

**Limit.** Body is taken as a single expression (arg_count must be 2).

- `HoldAll`, `Protected`.
- Variables are renamed to `name$nnn` using `$ModuleNumber`.
- **`$ModuleNumber` is a counter, read through `Internal`ModuleNumber[]`** (v0.6653).
  The symbol holds the delayed OwnValue `$ModuleNumber :> Internal`ModuleNumber[]`, so
  `Module` and `Unique` advance the counter without rewriting a definition or moving the
  evaluation clock. A user `$ModuleNumber = n`, or `Clear[$ModuleNumber]`, takes effect
  at the next `Module` or `Unique`. A fresh local's initial value is bound without a
  clock bump.
  - Divergences: `OwnValues[$ModuleNumber]` shows the sentinel rule. Modules run inside
    `Block[{$ModuleNumber = n}, …]` leave the counter where they left it.
  - See `docs/design/scoping_substitution.md`.
- Created symbols have the `Temporary` attribute.
- **Temporary locals are removed once nothing refers to them** (v0.6056), as
  in the reference.
  - **Before.** Every local stayed for the session: about 550 bytes and one
    symbol per local per call, and +111,005 symbols (+44 MB) after one issue
    #112 Dirac trace.
  - **When.** A local is removed at its `Module`'s exit, or, if it escaped
    (returned, stored, captured by a closure, a rule or an UpValue), when the
    last outside reference is gone. That is checked as each top-level
    evaluation ends, and also during a long evaluation once a few thousand
    escaped locals are waiting (v0.6058). So a loop that stores and drops a
    `Module` result or closure per iteration runs in bounded memory: 200,000
    such iterations in one `Do` leave +0.9 MB, where they left +50 MB before.
  - **Nothing is left behind** (v0.6058). The removed symbol's name is freed
    too. Before, names were kept, at about 23 bytes per local.
  - **Exemptions.** A local whose `Temporary` attribute is cleared is kept, as
    is one created over a name that already existed.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [HoldAll](../../expression-information/HoldAll/), [Unique](../../scoping-constructs/Unique/), [Do](../../control-flow/Do/)

- Harold Abelson and Gerald Jay Sussman, *Structure and Interpretation of Computer Programs*, 2nd ed., §3.1 (local state and lexical scoping).
- Source: [`src/modular.c`](https://github.com/stblake/mathilda/blob/main/src/modular.c)
- Specification: [`docs/spec/builtins/scoping-constructs.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/scoping-constructs.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_abort_poison.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort_poison.c)
- Tests: [`tests/test_algebraicnumber.c`](https://github.com/stblake/mathilda/blob/main/tests/test_algebraicnumber.c)
- Tests: [`tests/test_assoc_read.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_read.c)

## Notes & additional examples

### Notes

`Module[{vars}, body]` introduces lexically scoped local variables, optionally
with initial values (`{x = 5}`). The locals are renamed to unique symbols so they
never collide with global definitions of the same name. Inside the body, locals
can be reassigned (`s = n^2 + n`) and a sequence of statements separated by `;`
is evaluated left to right, with the last expression returned. This makes
`Module` the standard tool for writing multi-step function definitions. The local
symbols can even carry their own `DownValues`: in the factorial example a *local*
`f` is given a base case and a recursive rule, so the recursion runs entirely
inside the module without polluting any global `f`. The continued-fraction
example iterates `x -> x + 1/x` five times with `Do`, returning the exact rational
result thanks to arbitrary-precision arithmetic.

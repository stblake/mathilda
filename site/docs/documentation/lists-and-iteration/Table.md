# Table

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Table[expr, n]`**

generates a list of n copies of expr.

**`Table[expr, {i, imax}]`**

generates a list of the values of expr with i running from 1 to imax.

**`Table[expr, {i, imin, imax}]`**

starts with i = imin.

**`Table[expr, {i, imin, imax, di}]`**

uses steps di.

**`Table[expr, {i, {i1, i2, ...}}]`**

uses the successive values i1, i2, ....

**`Table[expr, iter1, iter2, ...]`**

gives a nested list; iter1 is the outermost iterator.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= Table[i^2, {i, 4}]
Out[1]= {1, 4, 9, 16}

In[2]:= Table[x, {x, 0, Pi, 0.5}]
Out[2]= {0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0}

In[3]:= Table[x, {x, 0, 2 Pi, Pi/2}]
Out[3]= {0, 1/2 Pi, Pi, 3/2 Pi, 2 Pi}
```

### Applications (7)

```mathematica
In[4]:= Table[i^2, {i, 1, 5}]
Out[4]= {1, 4, 9, 16, 25}

In[5]:= Table[i + j, {i, 1, 2}, {j, 1, 3}]
Out[5]= {{2, 3, 4}, {3, 4, 5}}

In[6]:= Table[x, 4]
Out[6]= {x, x, x, x}

In[7]:= Table[i, {i, 0, 1, 1/2}]
Out[7]= {0, 1/2, 1}

In[8]:= Table[Fibonacci[n], {n, 1, 12}]
Out[8]= {1, 1, 2, 3, 5, 8, 13, 21, 34, 55, 89, 144}

In[9]:= Table[Sum[1/k, {k, 1, n}], {n, 1, 5}]
Out[9]= {1, 3/2, 11/6, 25/12, 137/60}

In[10]:= Table[If[i == j, 1, 0], {i, 1, 3}, {j, 1, 3}]
Out[10]= {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}
```

## Performance

Against other systems, from the benchmark suite (same input, results cross-checked for agreement):

| case | Mathilda | Wolfram | Python |
|---|---:|---:|---:|
| Interpolation evaluate, 20000 points | 18.9 s | 18.1 s | 0.073 s |
| Interpolation over 10^5 array | 1.26 s | 4.57 s | 4.44 s |
| Fit degree-8 polynomial, 5000 points | 0.999 s | 1.29 s | 0.327 s |
| LeastSquares 2000x20 | 0.496 s | 0.612 s | 0.293 s |
| Fit trig basis, 5000 points | 0.224 s | 0.409 s | 0.092 s |
| Fit quadratic, 5000 points | 0.223 s | 0.413 s | 0.141 s |

## Implementation notes

**Algorithm.** `builtin_table` (in `src/list.c`) implements iterator-driven list construction. `Table` carries `HoldAll | Protected` (set in `src/attr.c`), so the body and iterator specs arrive unevaluated. Multi-iterator forms `Table[expr, spec1, ..., specN]` are handled by *rewriting*: the handler peels off the outermost iterator, wraps the remaining iterators in a fresh `Table[Table[expr, ..., specN], spec1]`, and recurses through the evaluator — so nesting depth equals iterator count and the rightmost spec varies fastest.

For a single iterator the spec is parsed by the shared `iter_spec_parse` (`src/iter.c`) into an `IterSpec` discriminated by `kind`: `ITER_KIND_COUNT` (`{n}` or bare `n` — repeat the body), `ITER_KIND_LIST` (`{i, {v1, v2, ...}}` — iterate over explicit values), or `ITER_KIND_RANGE` (`{i, imax}`, `{i, imin, imax}`, `{i, imin, imax, di}`). Range bounds are resolved to doubles via `iter_spec_resolve_numeric` (with `allow_inf=false`, since `Table` never iterates to `Infinity`).

**Localization.** The iteration variable is dynamically scoped, not renamed. `iter_spec_shadow(var)` saves and clears the symbol's `own_values` chain; each step calls `symtab_add_own_value` to bind the current index, `evaluate`s the body, then the next index is computed symbolically (`evaluate(Plus[curr, di])`) so exact integers/rationals are preserved while a parallel `double` accumulator drives loop termination (with a `1e-14` tolerance and a 1,000,000-step safety cap). `iter_spec_restore` reinstalls the saved `own_values` afterward, so the variable's outer value is untouched.

**Data structures.** Results accumulate in a geometrically grown `Expr**` buffer, finally wrapped as `List[...]`.

- `HoldAll`: `expr` is evaluated once for each step.
- Supports nested iterators to create matrices.
- **Indexed iterator variables.** The variable can be `v[k]` as well as a
  symbol: `Table[ll[1], {ll[1], 0, 2}]` is `{0, 1, 2}`. Each step binds the
  DownValue `v[k] = value`, so later iterator bounds and anything the body
  calls see it (`Do[..., {ll[1], 0, 1}, {ll[2], 0, ll[1]}]`), and a `v[k]` rule
  that existed before is restored afterwards. The same holds for `Do`, `Sum`
  and `Product`; `Sum`/`Product` only enumerate such a variable (a symbolic or
  infinite range over one stays unevaluated), and the compiled fast paths
  apply to symbol variables only (v0.591).
- **Machine-real iterators take a compiled fast path.** When the iterator is
  inexact (`{x, 0., 1., 0.01}`) and `expr` is in the compilable subset, the body
  is compiled once and run per point over machine numbers instead of through the
  evaluator. Exact (Integer / BigInt / Rational) iterators are untouched and
  stay bit-for-bit identical. Each element keeps its own type, so an
  integer-valued body still yields Integers. A point where the compiled program
  cannot produce a value (non-finite, or complex where a real was promised)
  falls back to the interpreter for that element alone.
  Nested iterators compile too: the outer variables are folded in as the
  constants they currently hold. Calls to a `CompiledFunction` inside the body
  are inlined rather than dispatched per point.
- **Exact integer iterators take an exact-rational kernel.** When the iterator
  is an exact `Integer` range and `expr` is built from integer and `Rational`
  literals, the iterator, symbols already holding exact numbers (an enclosing
  iterator, a constant), `Plus`, `Times`, `Power`, `Abs`, `Min`, `Max` and
  `Factorial` — optionally wrapped in `N[...]` or `N[..., MachinePrecision]` —
  the body is evaluated per element in overflow-checked `int64` rationals
  instead of through the evaluator, with an element that overflows `int64`
  redone in GMP rationals. Calls of a pure function the head names by a pure
  lookup — a symbol whose value is a `Function`, or `f[k]` matching a literal
  definition `f[k] = Function[...]` when every definition of `f` is literal —
  are inlined (`Table[N[ent[1][i, j]], ...]`). Exact arithmetic has one answer,
  so the result is exactly the interpreter's (the `N` form rounds the exact
  quotient once, as `N` of a `Rational` does). An element the kernel cannot
  finish (`1/0`, `0^0`, a radical, a result past the double range under `N`)
  is evaluated by the interpreter on its own, with its usual value and message.
  `Table[N[1/((i + j - 1) (i + j - 2)/2 + j)], {i, 500}, {j, 500}]` builds in
  25 ms (was 450 ms) as a packed rank-2 array.
- **Under `N`, the kernel also takes `Sin`, `Cos`, `Tan`, `Sinh` and `Cosh`
  of an exact integer.** The interpreter keeps `Cos[6]` symbolic, folds the
  exact factors of a product and the exact terms of a sum into one number each,
  and `N` then numericalizes the leaves and combines the machine numbers. The
  kernel carries an inexact value the same way, as an exact coefficient times
  the machine value of its one transcendental factor. That value is the
  builtin's own formula, `Re[f[k + 0. I]]`, and `f[0]` stays exact. The
  coefficient is multiplied in or added where `N` would do it. So
  `Table[N[Cos[i j]/(i + j)], {i, 100}, {j, 100}]` is bit for bit the
  interpreter's answer, packed, ~20× faster (47 → 2.2 ms on a loaded machine).
  The interpreter evaluates an element on its own when its rounding could
  depend on something the kernel does not model:
  - a product or sum with two inexact operands, where term merging could
    change the order of the roundings;
  - a transcendental of a non-integer;
  - `Power`, `Abs`, `Min` or `Max` of an inexact value;
  - a non-normal result;
  - an element `N` itself raises to MPFR, because a lossy exact leaf survives
    beside a call. `-12/7 + Sinh[12]/50` is one: `-12/7` has more numerator
    than denominator bits. An integer past 2^53 is another.
- **Large machine-number results pack.** A result at or above the packing
  threshold that is a rectangular block of uniformly exact or uniformly inexact
  machine numbers is returned as a [packed list](../packed-arrays/index.md): an ordinary `List` held as a
  dense buffer, distinguishable only by `NDArrayQ`. A machine-real compiled body writes the
  buffer directly, without building the elements first; every other branch is
  offered for packing once built. `Table[i j, {i, 300}, {j, 300}]` is one rank-2
  packed array, not a list of packed rows.
- **Exact termination and a real element backstop.** An integer range terminates
  on an exact comparison of the running value against the bound, so it is correct
  anywhere in the `int64` range — `Table[i, {i, 9223372036854775805, 9223372036854775807}]`
  is the three-element list, not a runaway. A range longer than
  `100000000` elements (matching `Sum`/`Product`) returns `Table[…]` unevaluated
  rather than silently truncating; an exact-integer range is rejected up front,
  before any element is allocated.

- **Numeric symbolic bounds.** A bound or step that is not an explicit number
  but has a real value (`Pi`, `2 Pi`, `Pi/2`, `Sqrt[2]`) iterates the lattice
  `imin + k di`, `k = 0, ..., Floor[(imax - imin)/di]`, as in the reference:
  `Table[x, {x, 0., 2 Pi, 1.}]` has seven elements and
  `Table[x, {x, 0, 2 Pi, Pi/2}]` is `{0, Pi/2, Pi, 3 Pi/2, 2 Pi}`. The shared
  iterator parser (`iter_normalize_bounds`, `src/iter.c`) replaces such an
  upper bound by the exact last lattice point, so `Do`, `Sum`, `Product` and
  `Range` agree; these all used to stay unevaluated (`Do` looped forever on a
  symbolic running value). A free symbol (`{x, 1, n}`) is still not a bound.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [Range](../../lists-and-iteration/Range/), [HoldAll](../../expression-information/HoldAll/), [Do](../../control-flow/Do/), [Sum](../../calculus/Sum/), [Product](../../calculus/Product/), [CompiledFunction](../../control-flow/CompiledFunction/), [Rational](../../arithmetic/Rational/), [Plus](../../arithmetic/Plus/)

- Source: [`src/info.c`](https://github.com/stblake/mathilda/blob/main/src/info.c)
- Specification: [`docs/spec/builtins/lists-and-iteration.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/lists-and-iteration.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_appell.c`](https://github.com/stblake/mathilda/blob/main/tests/test_appell.c)
- Tests: [`tests/test_array_pad.c`](https://github.com/stblake/mathilda/blob/main/tests/test_array_pad.c)
- Tests: [`tests/test_assoc_ops.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_ops.c)

## Notes & additional examples

### Notes

The single-argument iterator `{i, imax}` runs `i` from 1 to `imax`; `{i, imin,
imax}` and `{i, imin, imax, step}` give explicit bounds and a step. The step may
be an exact rational, so the values stay exact (`{0, 1/2, 1}`). Multiple iterator
specifications nest: the leftmost varies slowest, producing a list of lists.
`Table[expr, n]` with a plain count simply repeats `expr` `n` times. `Table` holds
its arguments, so the body is only evaluated as each iterator value is assigned —
the body may itself be a `Sum`, `D`, or any other computation (giving exact
harmonic numbers, identity matrices, and the like).

# Do

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Do[expr, n]`**

evaluates expr n times.

**`Do[expr, {i, imax}]`**

evaluates expr with i successively taking on values 1 through imax.

**`Do[expr, {i, imin, imax}]`**

starts with i = imin.

**`Do[expr, {i, imin, imax, di}]`**

uses steps di.

**`Do[expr, {i, {i1, i2, ...}}]`**

uses the successive values i1, i2, ....

**`Do[expr, {n}]`**

evaluates expr n times with no iteration variable.

**`Do[expr, iter1, iter2, ...]`**

iterates over multiple variables, with the rightmost varying fastest.

**`Break[]`**

inside expr exits the Do (all of a multi-iterator Do).

**`Continue[]`**

inside expr skips the rest of expr and proceeds to the next iteration.

**`Return[v]`**

inside expr exits the Do (all of a multi-iterator Do), which then gives v; it does not leave the enclosing function. Otherwise Do returns Null.

<details>
<summary>Notes</summary>

Do has attribute HoldAll: expr and the iterator specifications are held unevaluated until each iteration.

</details>

## Examples (14)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= Do[Print[i], {i, 3}] 1 2 3
Out[1]= 6 Null

In[2]:= Do[If[i == 3, Break[]]; Print[i], {i, 5}] 1 2
Out[2]= 2 Null
```

### Applications (12)

The value of Do is Null, so the result is read from a variable

```mathematica
In[3]:= s = 0; Do[s += i, {i, 5}]; s
Out[3]= 15
```

Repeating without a loop variable

```mathematica
In[4]:= p = 1; Do[p = 2 p, 3]; p
Out[4]= 8
```

Start, end and step

```mathematica
In[5]:= r = {}; Do[AppendTo[r, i^2], {i, 2, 8, 3}]; r
Out[5]= {4, 25, 64}
```

Steps may be negative and exact fractions

```mathematica
In[6]:= r = {}; Do[AppendTo[r, i], {i, 1, 1/4, -1/4}]; r
Out[6]= {1, 3/4, 1/2, 1/4}
```

The last iterator runs fastest and may depend on the earlier ones

```mathematica
In[7]:= r = {}; Do[AppendTo[r, {i, j}], {i, 3}, {j, i}]; r
Out[7]= {{1, 1}, {2, 1}, {2, 2}, {3, 1}, {3, 2}, {3, 3}}
```

Running over the elements of a list

```mathematica
In[8]:= r = ""; Do[r = c <> r, {c, {"x", "y", "z"}}]; r
Out[8]= "zyx"
```

Continue goes to the next value and Break ends the loop

```mathematica
In[9]:= r = {}; Do[If[EvenQ[i], Continue[]]; If[i > 7, Break[]]; AppendTo[r, i], {i, 100}]; r
Out[9]= {1, 3, 5, 7}
```

Return ends the loop and gives it a value

```mathematica
In[10]:= Do[If[i^2 > 50, Return[i]], {i, 100}]
Out[10]= 8
```

The loop variable is local to the loop

```mathematica
In[11]:= i = "outer"; Do[Null, {i, 3}]; i
Out[11]= "outer"
```

Symbolic limits work if their difference is a number

```mathematica
In[12]:= r = {}; Do[AppendTo[r, k], {k, a, a + 2}]; r
Out[12]= {a, 1 + a, 2 + a}
```

Three Newton steps for the square root of 2

```mathematica
In[13]:= x = 1; Do[x = x/2 + 1/x, 3]; x
Out[13]= 577/408
```

The body is held and evaluated anew in every pass

```mathematica
In[14]:= Attributes[Do]
Out[14]= {HoldAll, Protected}
```

## Options & behaviour

(`Do` returns `Null`, which the REPL does not display.)

**Wave 4 G8.** A symbolic range whose length is known, `{i, a, a + 2}` ((imax - imin)/di an explicit number), iterates over its values `a, 1 + a, 2 + a` (Table too).

**Wave 5 G8.** An iterator whose bounds are not numbers is `Do::iterb` ("Iterator {i, x} does not have appropriate bounds.") and leaves the call unevaluated.

## Implementation notes

**Algorithm.** `builtin_do` calls `do_core`. Several iterators are turned into nested single loops; the inner ones are marked as internal, so that `Break` and `Return` leave all of them. One iterator is parsed into an `IterSpec`: a count, a range or a list. Anything that cannot be used as an iterator issues `Do::iterb`. For a symbolic range such as `{i, a, a + 2}` the list of values is formed first.

Three shortcuts are tried for suitable bodies: `numloop_do_count` and `numloop_do_range` run simple numeric updates on machine numbers, and `autocompile_run_closed_stmt` runs the whole loop as compiled code. They decline whenever the result could differ.

The general loop saves the value of the loop variable, assigns each new value, and evaluates the held body. The next value of an exact range is computed with `Plus`, so it stays exact. After each pass `iter_flow_classify` looks at the result: `Break` ends the loop, `Continue` has already skipped the rest of the body, `Return` supplies the value, and `Throw` or `Abort` is passed on after the variable has been restored.

**Data structures.** One `IterSpec` and the saved OwnValue of the variable.

**Complexity / limits.** One evaluation of the body per pass, and constant memory. Attributes: `HoldAll`, `Protected`.

- `HoldAll`, evaluating its body only after arguments are substituted.
- Employs exact dynamic iteration identical to `Table` but discards the evaluated results, returning `Null`.
- Supports explicit break states (`Return`, `Break`, `Continue`, `Throw`, `Abort`, `Quit`). `Return[v]` exits only the `Do`, which yields `v`. A multi-iterator `Do[body, s1, s2, ...]` is one loop: `Break[]` and `Return` leave all of it.
- Can execute an infinite loop using `Do[expr, Infinity]`.
- Numeric symbolic bounds (`Do[..., {x, 0, 2 Pi, Pi/2}]`) iterate the lattice
  up to the bound, as `Table` does; the loop used to run forever because its
  termination test never advanced on a symbolic running value.
- A body that is machine-numeric throughout takes an automatic fast path
  (`src/numloop.c`) that runs it as a double-stack program with no `Expr`
  allocation. The fast path is built without evaluating anything: loop-invariant
  terms are folded only when they are syntactically numeric (literals, `Pi`,
  `Sqrt[2]`, `p/q`, arithmetic and elementary heads). A body containing anything
  else — notably a call to a user-defined function — declines the fast path and
  runs interpreted, so `expr` is evaluated exactly as many times as the iterator
  specifies and its side effects fire exactly that often. The same rule governs
  `For`, `While`, `Nest`, `NestWhile`, `FixedPoint`, `Fold` and `Map`.
- An **exact-integer** counter body (`Do[s = s + i, {i, 1, n}]`, `For[...]`, no
  inexact leaf) takes the same fast path in overflow-checked `int64` and returns
  an exact `Integer` — the double stack is used only when the body is inexact. On
  an `int64` overflow, or a step that is not integer-closed (a `Rational` from a
  division, a transcendental), the whole run bails to the interpreter, so the
  answer is always the interpreter's: `Do[p = p*i, {i, 1, 25}]` is the full `25!`
  bignum, `Do[s = s + i/2, {i, 1, 10}]` is `55/2`, never a wrapped machine
  integer.
- An **integer range** terminates on an exact comparison of the running value
  against the bound, so a span anywhere in the `int64` range is correct — including
  at the very top, where consecutive values differ by less than the `double`
  spacing: `Do[…, {i, 9223372036854775805, 9223372036854775807}]` runs exactly 3
  times. This holds on all three paths — interpreter, the `numloop.c` fast path
  (whose counter increment is overflow-checked so it stops at the edge rather than
  wrapping), and `Compile[]` (whose loop-control arithmetic stays overflow-checked
  even under `RuntimeOptions -> "Speed"`, bailing to the interpreter at the
  boundary; only *value* arithmetic wraps in that mode). `Sum`, `Product` and
  `Table` share the same termination.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [HoldAll](../../expression-information/HoldAll/), [Table](../../lists-and-iteration/Table/), [Null](../../control-flow/Null/), [Return](../../control-flow/Return/), [Break](../../control-flow/Break/), [Continue](../../control-flow/Continue/), [Throw](../../control-flow/Throw/), [Abort](../../control-flow/Abort/)

- Source: [`src/iter.c`](https://github.com/stblake/mathilda/blob/main/src/iter.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_alg_curves_modp.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_modp.c)
- Tests: [`tests/test_alg_curves_tuitman.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_tuitman.c)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)

## Notes & additional examples

### Notes

- Iterators: `n` or `{n}` repeats `n` times; `{i, max}`, `{i, min, max}` and `{i, min, max, step}` run over a range; `{i, {a, b, ...}}` runs over a list. With several iterators the first is the outermost loop.
- The value is `Null`, except after `Return[v]`.
- `Break[]` and `Return[v]` leave the whole `Do`, also one with several iterators.
- The loop variable gets its value as an assignment, not by substitution, so functions called in the body see it. Its former value is restored at the end.
- To collect results use `Table`, which is shorter than `AppendTo` in a loop.
- Attributes: `HoldAll`, `Protected`.

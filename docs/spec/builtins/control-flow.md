# Control Flow

## Do
Evaluates an expression sequentially over an iteration range.
- `Do[expr, n]`: Evaluates `expr` `n` times.
- `Do[expr, {i, imax}]`: Evaluates `expr` with `i` from 1 to `imax`.
- `Do[expr, {i, imin, imax, di}]`: Evaluates `expr` with `i` taking values from `imin` to `imax` in steps of `di`.
- `Do[expr, {i, list}]`: Evaluates `expr` with `i` taking values from `list`.
- `Do[expr, spec1, spec2, ...]`: Evaluates `expr` looping over `spec1` internally.

**Features**:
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

```mathematica
In[1]:= Do[Print[i], {i, 3}]
1
2
3

In[2]:= Do[If[i == 3, Break[]]; Print[i], {i, 5}]
1
2
```

(`Do` returns `Null`, which the REPL does not display.)

**Wave 4 G8.** A symbolic range whose length is known, `{i, a, a + 2}` ((imax - imin)/di an explicit number), iterates over its values `a, 1 + a, 2 + a` (Table too).

**Wave 5 G8.** An iterator whose bounds are not numbers is `Do::iterb` ("Iterator {i, x} does not have appropriate bounds.") and leaves the call unevaluated.

## For
Executes a loop with an initialization, condition test, increment, and body.
- `For[start, test, incr, body]`: Evaluates `start`, then repeatedly evaluates `body` and `incr` until `test` fails to give `True`.
- `For[start, test, incr]`: Executes the loop with a `Null` body.

**Features**:
- Evaluates its arguments in a nonstandard way (sequence: `test`, `body`, `incr`).
- Has attribute `HoldAll`.
- `Break[]` exits the loop.
- `Continue[]` skips the rest of the body and proceeds to evaluating `incr`.
- Exits as soon as `test` fails.
- A `Throw`, `Abort[]` or `Return` raised by `start` or by `test` leaves the loop at once
  (audit For#1/#2): `Catch[For[Throw[7], True, i++]]` is `7`, where it used to loop forever.
  The same holds for a bound of a `Do`/`Table`/`Sum`/`Product` iterator
  (`Catch[Do[1, {i, Throw[3]}]]` is `3`).
- Returns `Null`. A `Return[v]` in the body stops the loop and leaves the enclosing function with `v`; `Return[v, For]` makes the `For` yield `v`.

```mathematica
In[1]:= For[i=0, i<4, i++, Print[i]]
0
1
2
3
```

## While

The compiled numeric loop path (`numloop`) engages only when every assigned variable is provably inexact after a pass; a loop that keeps an exact counter or overwrites a Real with an exact value runs in the interpreter, so the answer's types are the interpreter's (audit While#1, For#3).
Evaluates a test expression and, while it yields `True`, repeatedly evaluates a body expression.
- `While[test, body]`: Evaluates `test`, then `body`, repeatedly, until `test` first fails to give `True`.
- `While[test]`: Executes the loop with a `Null` body. Useful when `test` itself has side-effects.

**Features**:
- Has attribute `HoldAll`; both `test` and `body` are re-evaluated each iteration.
- `Break[]` inside `body` exits the loop, yielding `Null`.
- `Continue[]` inside `body` skips the rest of `body` and returns to re-evaluating `test`.
- `Return[v]` inside `body` stops the loop and leaves the enclosing function with `v` (the `While` does not consume it; see [Return](#return)). `Return[v, While]` makes the `While` yield `v`.
- `Throw`, `Abort`, and `Quit` propagate unchanged.
- If the very first evaluation of `test` is not `True`, `body` is never evaluated.
- Returns `Null` unless an explicit `Return` is issued.

```mathematica
In[1]:= n = 1; While[n < 4, n = n + 1]; n
Out[1]= 4

In[2]:= {a, b} = {27, 6}; While[b != 0, {t1, t2} = {b, Mod[a, b]}; a = t1; b = t2]; a
Out[2]= 3

In[3]:= n = 1; While[True, If[n > 10, Break[]]; n = n + 1]; n
Out[3]= 11
```

## Break
Exits the nearest enclosing `Do`, `For`, or `While` loop.
- `Break[]`: Takes no arguments; the enclosing loop terminates and yields `Null`.

**Features**:
- Has attribute `Protected`.
- Takes effect as soon as it is evaluated (e.g. inside an `If` within the body),
  escaping only the *innermost* enclosing loop. Inside a loop it unwinds argument
  evaluation like a `Throw`, so `Do[Print[If[i == 2, Break[]]], {i, 3}]` leaves the
  loop instead of printing `Break[]` (audit Break#1).
- Outside any loop, `Break[]` emits the message `Break::nofwd` and returns
  `Hold[Break[]]` (inert, so feeding it back does not re-trigger).

```mathematica
In[1]:= Do[Print[i]; If[i > 2, Break[]], {i, 10}]
1
2
3

In[2]:= For[i = 1, i <= 10, i++, If[i > 2, Break[]]]; i
Out[2]= 3
```

## Continue
Proceeds to the next iteration of the nearest enclosing `Do`, `For`, or `While` loop.
- `Continue[]`: Takes no arguments; the remainder of the current loop body is skipped.

**Features**:
- Has attribute `Protected`.
- Takes effect as soon as it is evaluated, from anywhere in the body's dynamic
  extent (function arguments included: audit Continue#1). In `Do` it advances the iterator and
  re-tests; in `For` it evaluates the increment step then re-tests; in `While` it
  re-evaluates the test.
- Outside any loop, `Continue[]` emits the message `Continue::nofwd` and returns
  `Hold[Continue[]]`.

```mathematica
In[1]:= r = 0; Do[If[EvenQ[i], Continue[]]; r += i, {i, 10}]; r
Out[1]= 25

In[2]:= r = 0; For[i = 1, i <= 10, i++, If[EvenQ[i], Continue[]]; r += i]; r
Out[2]= 25
```

## If
Evaluates condition and executes the corresponding branch.
- `If[condition, t, f]`: Gives `t` if `condition` evaluates to `True`, and `f` if it evaluates to `False`.
- `If[condition, t, f, u]`: Gives `u` if `condition` evaluates to neither `True` nor `False`.

**Features**:
- `HoldRest`, evaluating only the chosen branch.
- Remains unevaluated if the condition is undetermined and `u` is not provided.
- `If[condition, t]` returns `Null` if `condition` evaluates to `False`.

```mathematica
In[1]:= If[True, x, y]
Out[1]= x

In[2]:= If[a < b, 1, 0, Indeterminate]
Out[2]= Indeterminate
```

## Which
Selects a value based on the first satisfied test.
- `Which[test1, value1, test2, value2, ...]`: Evaluates each `test_i` in turn, returning the corresponding `value_i` for the first test that yields `True`.

**Features**:
- Has attribute `HoldAll`; tests and values are held until `Which` examines them.
- If every `test_i` evaluates to `False`, `Which` returns `Null`. `Which[]` (no arguments) likewise yields `Null`.
- If a `test_i` evaluates to something other than `True` or `False`, a `Which` containing that test (in evaluated form) plus the remaining elements is returned unevaluated.
- A trailing test of `True` acts as a default clause.
- An odd number of arguments is a usage error; the expression is returned unevaluated.
- **Compiles** under `Compile[]` and auto-compilation over a machine-numeric body: a first-match chain of `If`s. A run with no matching test and no `True` catch-all hands back to the interpreter (the `Null` it would return). See [Compile / CompiledFunction](#compile--compiledfunction).

```mathematica
In[1]:= Which[False, a, True, b]
Out[1]= b

In[2]:= Which[1 < 0, a, x == 0, b, 0 < 1, c]
Out[2]= Which[x == 0, b, 0 < 1, c]

In[3]:= Which[a == 1, x, a == 2, b] /. a -> 2
Out[3]= b

In[4]:= sign[x_] := Which[x < 0, -1, x > 0, 1, True, Indeterminate]; sign /@ {-2, 0, 3}
Out[4]= {-1, Indeterminate, 1}
```

**Wave 5 G8.** A test wrapped in `Unevaluated` is evaluated without the wrapper: `Which[Unevaluated[1 > 0], 1]` is `1`.

## Switch
Selects a value by matching an expression against a sequence of patterns.
- `Switch[expr, form_1, value_1, form_2, value_2, ...]`: Evaluates `expr`, then pattern-matches it against each `form_i` in turn, returning the `value_i` for the first match.

**Features**:
- Attribute `HoldRest`; the form/value pairs are held until `Switch` examines them.
- Each `form_i` is evaluated immediately before its match is tried; only the chosen `value_i` is evaluated.
- A trailing form of `_` (Blank) acts as a catch-all default clause.
- If no `form_i` matches `expr`, the call is returned unevaluated.
- Wrong arity (no form/value pair, or an odd number of arguments after `expr`) is a usage error; the expression is returned unevaluated.
- Pattern variables bound by `form_i` (e.g. `{x_, y_}`) are *not* substituted into `value_i`; the form acts purely as a discriminator.
- `Break`, `Return`, and `Throw` inside the chosen value propagate as they do in any other held context.
- **Compiles** under `Compile[]` and auto-compilation when the discriminant is a machine number and every form is a numeric literal or the bare `_` catch-all: a chain of machine-equality tests (integer dispatch is bit-identical to the interpreter). A typed or bound pattern form declines. See [Compile / CompiledFunction](#compile--compiledfunction).

```mathematica
In[1]:= Switch[42, _Integer, "int", _Real, "real", _, "other"]
Out[1]= "int"

In[2]:= t[e_] := Switch[e, _Plus, Together, _Times, Apart, _, Identity]; t[(1+x)/(1-x) + x/(1+x)]
Out[2]= Together

In[3]:= Switch[#, 1, one, 2, two, _, other] & /@ {1, 2, 3}
Out[3]= {one, two, other}
```

## Piecewise
Represents a piecewise function defined by a list of `{value, condition}` clauses.
- `Piecewise[{{val_1, cond_1}, {val_2, cond_2}, ...}]`: Returns the `val_i` paired with the first `cond_i` that yields `True`.
- `Piecewise[{{val_1, cond_1}, ...}, default]`: Uses `default` if none of the `cond_i` apply.
- `Piecewise[conds]` automatically rewrites to `Piecewise[conds, 0]`.
- Attribute `HoldAll` — only the values kept in the returned form are evaluated: the selected `val_i`, or, for a symbolic result, every surviving `val_i` and the default (`Piecewise[{{1 + 1, x > 0}}, 2 + 2]` is `Piecewise[{{2, x > 0}}, 4]`; Piecewise#1).

**Simplification semantics**:
- Conditions are evaluated left-to-right.
- `{val_i, False}` clauses are dropped.
- At the first `{val_i, True}` all later clauses (and the default) are dropped; after inconclusive clauses, that `val_i` becomes the default: `Piecewise[{{a, x > 0}, {b, True}}]` is `Piecewise[{{a, x > 0}}, b]` (Piecewise#2).
- If all preceding conditions are literally `False`, the value at the first `True` is returned directly.
- Consecutive clauses with structurally equal values are merged: their conditions are combined with `Or`.

**Compiles** under `Compile[]` and auto-compilation (`Plot`, `Table`, `NIntegrate`, …) over a machine-numeric body: a first-match chain of `If`s, always yielding a value because the default (explicit or the implied `0`) is always present. See [Compile / CompiledFunction](#compile--compiledfunction).

```mathematica
In[1]:= Piecewise[{{Sin[x]/x, x < 0}, {1, x == 0}}, -x^2/100 + 1]
Out[1]= Piecewise[{{Sin[x]/x, x < 0}, {1, x == 0}}, (-x^2)/100 + 1]

In[2]:= Piecewise[{{e1, True}, {e2, d2}, {e3, d3}}]
Out[2]= e1

In[3]:= Piecewise[{{a, d1}, {b, d2}, {c, False}, {d, d4}}, ef]
Out[3]= Piecewise[{{a, d1}, {b, d2}, {d, d4}}, ef]

In[4]:= Piecewise[{{a, d1}, {b, d2}, {b, d3}, {c, d4}}, ef]
Out[4]= Piecewise[{{a, d1}, {b, d2 || d3}, {c, d4}}, ef]

In[5]:= Piecewise[{{Sin[x]/x, x < 0}, {1, x == 0}}, -x^2/100 + 1] /. x -> 5
Out[5]= 3/4
```

Piecewise[x] for an atom x, or a first argument with a non-pair element, prints Piecewise::pairs and stays unevaluated; a wrong argument count prints Piecewise::argt. A compound non-list first argument (a pattern) stays silent.

## Not
Logical negation.
- `Not[e]`, `!e`

**Features**:
- `Protected`.
- `Not[True]` is `False`, `Not[False]` is `True`.
- **Written negations** (v0.6139), as the reference writes them. `!!a` is `a`, and a two-argument relation flips: `!(x == 0)` is `x != 0`, `!(x != 0)` is `x == 0`, `!(x < 1)` is `x >= 1`, `!(x > 1)` is `x <= 1`. `!Element[x, d]` is `NotElement[x, d]`. A chain (`x == y == z`, `x < y < z`) and a connective (`!(a && b)`) stay under `Not`.

## And, Or
Logical conjunction and disjunction.
- `And[e1, e2, ...]`, `e1 && e2 && ...`: `False` as soon as one `ei` evaluates to `False`; `True` when all are `True`.
- `Or[e1, e2, ...]`, `e1 || e2 || ...`: `True` as soon as one `ei` evaluates to `True`; `False` when all are `False`.

**Features**:
- `Flat`, `HoldAll`, `OneIdentity`, `Protected`. The arguments are evaluated in order, and evaluation stops at the first deciding value (`False` for `And`, `True` for `Or`), so later arguments never run.
- The neutral value is dropped (`True` from `And`, `False` from `Or`), and other arguments are kept in evaluated form. `And[]` is `True`, `Or[]` is `False`, and `And[e]` and `Or[e]` are `e`.
- Only literal Booleans fold: `a && a`, `a && !a` and `a || !a` stay as written until `Simplify` or `LogicalExpand`.
- `Compile[]` lowers both over Boolean operands, evaluating every operand.

```mathematica
In[1]:= x > 0 && True && y
Out[1]= x > 0 && y

In[2]:= i = 0; (i++; False) && (i++; True); i
Out[2]= 1

In[3]:= a || False || b
Out[3]= a || b

In[4]:= {And[], Or[], And[a]}
Out[4]= {True, False, a}

In[5]:= FullForm[a && (b && c)]
Out[5]= And[a, b, c]

In[6]:= Select[Range[20], # < 4 || Divisible[#, 5] &]
Out[6]= {1, 2, 3, 5, 10, 15, 20}
```

## Xor
Logical exclusive OR.
- `Xor[e1, e2, ...]`: Yields `True` when an **odd** number of the `ei` are `True`.

**Attributes**: `Flat`, `Orderless`, `OneIdentity`, `Protected`. Nested `Xor`
flattens and the arguments are canonically ordered. Evaluation folds the literal
Booleans and cancels duplicate arguments (`a` Xor `a` is `False`): `Xor[]` is
`False`, `Xor[e]` is `e`, `Xor[True, False]` is `True`, `Xor[True, True]` is
`False`, `Xor[True, a]` is `!a`, and `Xor[a, b, a]` is `b`. A `Xor` with only
symbolic, distinct arguments stays unevaluated (`Xor[p, q, r]`).

```mathematica
In[1]:= Xor[True, False]
Out[1]= True

In[2]:= Xor[p, q, p]
Out[2]= q

In[3]:= Xor[True, a]
Out[3]= Not[a]
```

## Equivalent
Logical equivalence.
- `Equivalent[e1, e2, ...]`: Yields `True` when **all** of the `ei` share one
  truth value (all `True` or all `False`).

**Attributes**: `Orderless`, `Protected` -- not `Flat`: `Equivalent[a, Equivalent[b, c]]`
tests `a` against the truth value of `b <=> c`, which is not `Equivalent[a, b, c]`
(audit Equivalent#1, v0.6709). Evaluation folds
literal Booleans and cancels duplicate arguments: `Equivalent[]` and
`Equivalent[e]` are `True`; a `True` and a `False` together give `False`
(`Equivalent[True, False]`); a single literal forces the remaining atoms
(`Equivalent[True, a, b]` is `a && b`, `Equivalent[False, a]` is `!a`);
`Equivalent[a, a]` is `True`; and `Equivalent[a, b]` (distinct symbolic atoms)
stays unevaluated. `LogicalExpand`, `Reduce`, and `FindInstance` expand
`Equivalent` to the cyclic conjunction `Implies[a1,a2] && … && Implies[an,a1]`.

```mathematica
In[1]:= Equivalent[True, a, b]
Out[1]= a && b

In[2]:= Equivalent[False, a]
Out[2]= Not[a]

In[3]:= Equivalent[True, False]
Out[3]= False
```

## Implies
Material implication.
- `Implies[p, q]`: The statement `p ⟹ q`, equivalent to `!p || q`.

**Attributes**: `Protected`. `Implies[False, q]` and `Implies[p, True]` are
`True`, `Implies[True, q]` is `q`, `Implies[p, False]` is `!p`, and
`Implies[p, p]` is `True`; otherwise it stays unevaluated. (`LogicalExpand` and
`Reduce` expand `Implies[p, q]` to `!p || q`.)

```mathematica
In[1]:= Implies[True, q]
Out[1]= q

In[2]:= Implies[p, False]
Out[2]= Not[p]

In[3]:= LogicalExpand[Implies[p, q]]
Out[3]= Not[p] || q
```

## Nand, Nor, Xnor
The negated n-ary connectives.
- `Nand[e1, e2, ...]` is `Not[And[e1, e2, ...]]`: `True` as soon as an argument is `False`,
  `False` when all are `True`. `True` arguments drop; a single survivor `e` gives `!e`;
  `Nand[]` is `False`.
- `Nor[e1, e2, ...]` is `Not[Or[e1, e2, ...]]`: `False` as soon as an argument is `True`,
  `True` when all are `False`. `False` arguments drop; `Nor[e]` is `!e`; `Nor[]` is `True`.
- `Xnor[e1, e2, ...]` is `Not[Xor[e1, e2, ...]]`: `True` when an even number of the
  arguments are `True`. Literals fold into a parity and duplicate pairs cancel; `Xnor[]` is
  `True`, `Xnor[e]` is `!e`, and `Xnor[True, a, b]` is `Xor[a, b]`.

**Attributes**: `Orderless`, `Protected`. Symbolic arguments with nothing to fold stay
unevaluated (`Nand[a, b]`).

## BooleanTable
- `BooleanTable[expr, {a1, ..., an}]` gives the values of `expr` for the `2^n` assignments of
  `True`/`False` to the `ai`, in the order of `Tuples[{True, False}, n]` (all `True` first).
- `BooleanTable[expr]` uses the Boolean variables of `expr` (the maximal subexpressions that
  are not `And`/`Or`/`Not`/`Xor`/`Nand`/`Nor`/`Xnor`/`Implies`/`Equivalent`), in canonical
  order.
- `HoldAll`, `Protected`. Each row is evaluated as `Block[{a1 = v1, ...}, expr]`, so `expr`
  may have non-Boolean parts: `BooleanTable[If[a, 1, 0], {a}]` is `{1, 0}`. Up to 20
  variables.

## TautologyQ, SatisfiableQ
- `TautologyQ[bf]` is `True` if the Boolean expression `bf` is `True` for every assignment of
  `True`/`False` to its Boolean variables; `SatisfiableQ[bf]` is `True` if some assignment
  makes it `True`. Both answer `False` otherwise.
- `TautologyQ[bf, {a1, ...}]` / `SatisfiableQ[bf, {a1, ...}]` use the given variables; a part
  of `bf` that is neither a connective nor one of them makes the answer `False`.
- Decided by a bit-parallel truth table: each variable is a 64-bit word holding its value in
  64 assignments, so a 20-variable table is 16384 tree walks of word operations. Up to 28
  variables; past that the call stays unevaluated. `Protected`.

## BooleanMinimize
- `BooleanMinimize[expr]` (or `BooleanMinimize[expr, "DNF"]`) gives a minimal disjunctive
  normal form of the Boolean expression `expr`: fewest terms, then fewest literals. A
  constant function gives `True` or `False`.
- Quine-McCluskey prime implicants, then an exact set cover by branch and bound (a greedy
  cover past a 200000-node budget). Literals appear in canonical variable order. Up to 16
  Boolean variables; other forms (`"CNF"`, ...) stay unevaluated. `Protected`.

```mathematica
In[1]:= BooleanMinimize[(a && b) || (a && !b)]
Out[1]= a

In[2]:= BooleanMinimize[(a && b && c) || (a && b && !c) || (a && !b && c)]
Out[2]= a && b || a && c
```

## TrueQ
Tests whether an expression evaluates explicitly to `True`.
- `TrueQ[expr]`: Yields `True` if `expr` is `True`, and `False` otherwise.

## Boole
Indicator function (Iverson bracket) — converts logical values to 0/1.
- `Boole[expr]`: Yields `1` if `expr` is `True` and `0` if it is `False`. Stays unevaluated otherwise.

**Attributes**: `Listable`, `Protected`. Boole automatically threads over `List` arguments, so a vector of predicates becomes a vector of 0/1 indicators.

**Packed arrays and `Compile[]`.** A packed bool list (or a visible bool
`NDArray`) maps straight to a packed `int64` list. In `Compile[]`, `Boole[b]` of
a Boolean scalar lowers to the exact `Integer` 1/0 (a compiled truth value is
already 0/1 in its register, so it costs one move), and of a rank-1 bool array
to an `int64` buffer — so `Total[Boole[Positive[v]]]` compiles whole. `Boole`
of a number is unevaluated in the interpreter and declines in `Compile[]`. Any
other visible `NDArray` threads as its List does: `Boole[NDArray[{1., 0.}]]` is
`{Boole[1.], Boole[0.]}`, and `Boole[NDArray[{}]]` is `{}`.

Useful for expressing integrals and sums over predicate regions, and for one-hot / dummy encoding of categorical variables in statistics. `Boole[expr]` is semantically equivalent to `If[expr, 1, 0]` but is `Listable` and so vectorises naturally.

```mathematica
In[1]:= {Boole[False], Boole[True]}
Out[1]= {0, 1}

In[2]:= Boole[{True, False, True, True, False}]
Out[2]= {1, 0, 1, 1, 0}

In[3]:= Boole[x]
Out[3]= Boole[x]

In[4]:= Total[Boole[# > 0 & /@ {-1, 2, -3, 4, 5}]]
Out[4]= 3
```

## ConditionalExpression

A `ConditionalExpression` argument of a `NumericFunction` (and `Listable`) head is lifted out: `1 + ConditionalExpression[x, x > 0]` is `ConditionalExpression[1 + x, x > 0]`, several conditions are joined by `And` (audit ConditionalExpression#1).
Symbolic construct representing a value that is defined only when a condition holds.
- `ConditionalExpression[expr, cond]`: Represents `expr` when `cond` is `True`.
- `ConditionalExpression[expr, True]`: Evaluates to `expr`.
- `ConditionalExpression[expr, False]`: Evaluates to `Undefined`.
- Nested forms collapse: `ConditionalExpression[ConditionalExpression[e, c1], c2]` reduces to `ConditionalExpression[e, c1 && c2]`.

**Attributes**: `Protected`.

```mathematica
In[1]:= ConditionalExpression[a, True]
Out[1]= a

In[2]:= ConditionalExpression[a, False]
Out[2]= Undefined

In[3]:= ConditionalExpression[x^2, x > 0]
Out[3]= ConditionalExpression[x^2, x > 0]

In[4]:= ConditionalExpression[ConditionalExpression[e, c1], c2]
Out[4]= ConditionalExpression[e, c1 && c2]
```

## Return
Exits the enclosing function, or a Do or Scan loop, with a value.
- `Return[expr]`: the enclosing definition yields `expr`.
- `Return[]`: yields `Null` (shorthand for `Return[Null]`).
- `Return[expr, h]`: exits at once to the nearest enclosing construct whose head is `h`.

**Which construct consumes a Return** (each row checked against the reference kernel, 2026-11-22):

| Construct | `Return[v]` | `Return[v, h]` |
|---|---|---|
| definition (down, own, sub or up value) | consumed; the call yields `v` | consumed when `h` is the definition's head (an extension) |
| `Do`, `Scan` | consumed; the loop yields `v` | consumed when `h` is `Do` / `Scan` |
| `While`, `For` | stops the loop and passes `Return[v]` up | consumed when `h` is `While` / `For` |
| `Module`, `Block` | passes through | consumed when `h` is `Module` / `Block` |
| `With`, pure `Function` | passes through | consumed when `h` is `With` / `Function` (an extension: the reference says `Return::nofunc`) |
| `CompoundExpression`, `If`, `Which`, `Switch`, `Catch`, `Check`, `Quiet`, `TimeConstrained`, `Set` | passes through | passes through |
| `Table`, `Map`, `Select`, any other builtin or argument | stays a value: `Table[Return[1], {2}]` is `{Return[1], Return[1]}` | passes through: a non-local exit, like `Throw` |
| top level | stays as it is: `Module[{}, Return[1]; 2]` is `Return[1]` | stays as it is |

So `f[] := Module[{}, With[{a = 1}, If[c, Return[a]]]; rest]` leaves `f` when `c` holds. The same goes for a `Return` inside a nested `Module`, a `Block`, a `While` or a `For`. A `Return` inside a `Do` leaves only the `Do`; to leave the function from there, use `Return[v, Module]`. A multi-iterator `Do[body, s1, s2, ...]` is one loop: `Break[]` and `Return` leave all of it.

A definition strips only one top-level Return: `f[x_] := Return[x] + 1` gives `1 + Return[x]`, and `Return[Return[x]]` gives `Return[x]`, as in the reference. Only rules that can produce a Return pay for the check: those whose right-hand side mentions `Return`, and the rules of a holding head (whose held argument can carry one in). A plain Return passed in through an evaluated argument (`g[x_] := x; g[Return[1]]`) is not caught at `g`, unlike the reference.

**Features**:
- `Protected`. No Hold attributes: arguments are evaluated before the marker takes effect.
- `Return[a, b, c]` (three or more arguments) is not a Return and stays as it is.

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

## Quit / Exit
Ends the Mathilda session.
- `Quit[]`: ends the session, running `$Epilog` first. The exit status is 0.
- `Quit[n]`: ends the session with process exit status `n` (a machine integer).
- `Exit[]`, `Exit[n]`: synonyms for `Quit[]`, `Quit[n]`.

**Features**:
- Works wherever the expression is evaluated: at the REPL (`If[done, Quit[]]`,
  not only a literal `Quit[]` line), in a `-file` script, and inside a file read
  with `Get`. A `Get`'d file that quits ends the outer script too, with its status.
- `Quit[...]` stays inert, so `CompoundExpression`, `Do`, `While`, `FixedPoint`
  and friends stop at it exactly as they stop at `Abort[]`; nothing after it in
  the current input runs. The top-level driver then shuts down.
- `Quit[x]` with a non-integer argument emits `Quit::intm` and does not quit
  (the script continues), as in WL. A bare `Quit` symbol does not quit.
- Pipe (sidecar) mode ignores the request, so a notebook cell cannot kill its kernel.
- Attributes: `Protected`.

**Wave 4 G8.** A rejected `Quit["a"]` (Quit::intm) is an inert expression: it does not stop a CompoundExpression or a loop.

**Wave 5 G8.** More than one argument is `Quit::argt` / `Exit::argt` and does not quit. `Exit[x]` with a non-integer `x` is `Exit::intm` and stays `Exit[x]` (it used to be rewritten to `Quit[x]` first).

## Dialog
Opens a nested session inside an evaluation: a sequence of input and output
lines, read from the terminal, until the user returns.
- `Dialog[]`: initiates a dialog.
- `Dialog[expr]`: initiates a dialog with `expr` as the current value of `%`
  (shown as the dialog's first `Out` line).
- `Dialog[expr, DialogSymbols :> {x, y = y0, ...}]`: gives `x`, `y`, ... local
  values within the dialog (`y` starting at `y0`), restored on exit.
- `Dialog[expr, DialogProlog :> pro]`: evaluates `pro` before the dialog starts.

**Exit and value**:
- `Return[expr]` exits, and `expr` is the value of `Dialog`. `Return[]` exits
  with the value of the last line; so does an end of input when
  `$IgnoreEOF = False` (the default). The value is `Null` if no line ran.
- Only an input that *is* `Return[]` or `Return[x]` exits. A `Return` that
  evaluation produces is an ordinary value: `If[True, Return[4]]` and
  `Return[4];` print `Return[4]` and stay in the dialog, and `z := Return[9]; z`
  is `9`.
- A trailing `;` hides a line's `Out` but keeps its value: `8;` stores
  `Out[n] = 8`, and a following `Return[]` returns `8`.
- `$IgnoreEOF = True` ignores an end-of-file character typed at a terminal; at
  the end of a pipe or file the dialog ends anyway.
- `Quit[]` in a dialog ends the session.

**Session behaviour**:
- Order on entry: localize (`$Line`, `$MessageList`, `$Epilog`, then the
  `DialogSymbols`), evaluate `DialogProlog`, evaluate `expr`.
- Numbering continues from the global `$Line` (`Dialog[5]` on line 2 shows
  `Out[3]= 5` and then prompts `In[4]:=`). On exit it reverts: the next line
  is numbered as if there had been no dialog. `In[n]`/`Out[n]` written in the
  dialog stay defined.
- Prompts and `Out` lines are indented one space per open dialog.
- `$MessageList` is fresh on each dialog line; the outer one is restored on
  exit. A `$Epilog` set inside the dialog is evaluated when it exits; the
  global one is not.
- `$PreRead`, `$Pre`, `$Post` and `$PrePrint` apply to dialog lines as at the
  top level.
- Each dialog line is a top level of its own: an uncaught `Throw` is reported
  (`Throw::nocatch`) and becomes `Hold[Throw[...]]`, `Abort[]` gives `$Aborted`,
  `Break[]` gives `Break::nofwd` -- and the dialog continues. An enclosing
  `Catch` does not see a `Throw` typed in the dialog. A `Throw` from
  `DialogProlog` or `expr` does leave `Dialog`, which then never prompts.
- A `TimeConstrained` timeout through a dialog restores everything it
  localized, as for `Block`.
- Input comes from readline at the terminal and from stdin under `-file`. With
  no input source -- the NDJSON pipe protocol, an embedding host -- a dialog
  sees an end of input at once: it localizes, runs `DialogProlog`, evaluates
  `expr`, runs its `$Epilog` and returns `expr`, printing nothing.

**Messages**: `Dialog::nonopt` (a second positional argument), `Dialog::optx`
(an unknown option), `Dialog::lvlist` (`DialogSymbols` not a list),
`Dialog::lvsym` (an entry that is not a symbol or `sym = value`),
`Dialog::dup` (a symbol twice). Each leaves the call unevaluated.

**Attributes**: `Dialog` is `HoldAll, Protected`; `DialogSymbols`,
`DialogProlog` are `Protected`. `Options[Dialog]` is
`{DialogProlog -> Null, DialogSymbols -> {}}` (`SetOptions` applies). A list
of option rules is accepted as the options, and the first setting of an
option wins.

```mathematica
In[1]:= x = 1
Out[1]= 1

In[2]:= r = Dialog[x + 1, DialogSymbols :> {x = 10}]
 Out[3]= 11

 In[4]:= x = 5
 Out[4]= 5

 In[5]:= Return[x^2]
Out[2]= 25

In[3]:= {r, x, $Line}
Out[3]= {25, 1, 3}
```

## DialogProlog, DialogSymbols
Options of `Dialog` (see `Dialog` above).
- `DialogProlog :> expr`: evaluates `expr` once, after the dialog's symbols are localised and before `Dialog`'s argument. The default `Null` does nothing. A `Throw` or abort from it leaves `Dialog` before it prompts.
- `DialogSymbols :> {x, y = y0, ...}`: gives the listed symbols `Block`-style local values for the dialog, with `y` starting at `y0`, restored on exit. A non-list is `Dialog::lvlist`, a bad entry `Dialog::lvsym`, and a repeated symbol `Dialog::dup`; each leaves the `Dialog` call unevaluated.

**Features**:
- Both are `Protected` `System`` symbols. `Options[Dialog]` holds their defaults, and `SetOptions[Dialog, ...]` changes them. In a call, the first setting of an option wins.
- `Dialog` is `HoldAll`, so neither value is evaluated before the dialog starts, whether given with `->` or `:>`.

```mathematica
In[1]:= Options[Dialog, DialogSymbols]
Out[1]= {DialogSymbols -> {}}

In[2]:= SetOptions[Dialog, DialogProlog :> Print["entering a dialog"]]
Out[2]= {DialogProlog :> Print["entering a dialog"], DialogSymbols -> {}}

In[3]:= SetOptions[Dialog, DialogProlog -> Null]
Out[3]= {DialogProlog -> Null, DialogSymbols -> {}}

In[4]:= Attributes[{DialogProlog, DialogSymbols}]
Out[4]= {{Protected}, {Protected}}
```

## $IgnoreEOF
Whether an end-of-file character typed at a terminal is ignored inside a `Dialog`.
- `$IgnoreEOF = False` (the default): an end of input ends the dialog with the value of its last line.
- `$IgnoreEOF = True`: the keystroke is ignored, and the dialog continues until a `Return`.

**Features**:
- Applies only to a dialog reading from an interactive terminal. At the end of a pipe or a `-file` script the dialog ends anyway, and the top-level REPL does not consult it.
- An ordinary variable with no attributes: only the symbol `True` enables it, and it can be `Block`-scoped.

```mathematica
In[1]:= $IgnoreEOF
Out[1]= False

In[2]:= Block[{$IgnoreEOF = True}, $IgnoreEOF]
Out[2]= True

In[3]:= Attributes[$IgnoreEOF]
Out[3]= {}
```

## Monitor
Shows the progress of an evaluation in the interactive REPL's status line.
- `Monitor[expr, mon]`: evaluates `expr` and returns its value. While it runs
  in the interactive session with the status line on (an evaluation longer
  than 200 ms), the current value of `mon` is shown in the line and refreshed
  about ten times a second.
- `mon` is evaluated on the main thread, at a loop step (`Do`, `Table`,
  `Sum`, `Product`, `Nest`, ...) or the evaluator's periodic check, only when
  the line asks for a fresh value; its messages are suppressed and its text is
  cut to fit. A quick `expr`, pipe mode, `-file` and an embedding host never
  evaluate `mon`, so there `Monitor[expr, mon]` is just `expr`.
- Nested `Monitor`s show the innermost `mon`.

**Attributes**: `HoldAll, Protected`. `Monitor::argrx` for a wrong number of
arguments (the call stays unevaluated).

```mathematica
In[1]:= Monitor[Table[Pause[0.01]; Prime[k], {k, 300}], {k, Prime[k]}] // Length
⠼ Table 140/300 ▕████▋     ▏ 46% · {140, 809} · 1.4s · cpu 0.0s · mem 96 MB (0.6%)
Out[1]= 300
```

## SlashCommand
Adds commands to the interactive REPL (see [`../repl.md`](../repl.md#slash-commands)).
A line typed at the prompt that starts with `/` is a command, never input.
- `SlashCommand["name", f, "summary"]`: `/name text` evaluates `f["text"]`,
  where `"text"` is the trimmed rest of the line (`""` when there is none),
  and prints the result unless it is `Null` (a string as plain text). The
  summary is shown in the `/` menu and in `/help`. Returns `"/name"`.
- `SlashCommand["name", f]`: the same without a summary.
- `SlashCommand["name", None]`: removes the command.
- `SlashCommand["name"]`: its summary, or `None` when there is no such
  command.
- `SlashCommand[]`: every command, built-in ones first, as
  `{"/help" -> "list the commands and keys", ...}`.
- A leading `/` in the name is ignored. Names are a letter followed by
  letters and digits; defining a name again replaces it. A command defined
  while a mod (`~/.mathilda/init.m`, `~/.mathilda/mods/*.m`) loads is
  listed under that mod by `/mods` and `/help`.
- A command's messages are printed and an abort prints `/name: aborted`;
  either way the session returns to the prompt. Outside the interactive
  session the commands are recorded but nothing runs them.

**Messages**: `SlashCommand::name` (not a valid name) and
`SlashCommand::builtin` (a built-in command: `/help`, `/theme`, `/history`,
`/timing`, `/statusline`, `/clear`, `/mods`, `/quit`) return `$Failed`;
`SlashCommand::string` (a name or summary that is not a string) and
`SlashCommand::argb` (more than 3 arguments) leave the call unevaluated.

**Attributes**: `Protected`. Context: `Mathilda``.

```mathematica
(* ~/.mathilda/init.m *)
SlashCommand["n", Function[s, N[ToExpression[s], 30]], "30 digits: /n Pi"];

In[1]:= /n Pi
3.14159265358979323846264338328
```

**Wave 4 G8.** The built-in command names (/help, /theme, /history, /timing, /statusline, /clear, /mods, /quit) are reserved in every mode -- a -file script cannot redefine them -- and SlashCommand[] lists them first.

**Wave 5 G8.** A command name is at most 32 characters; `SlashCommand::name` says so.

## Catch / Throw
Non-local exit: `Throw` stops evaluation and hands a value to the nearest
enclosing `Catch`. Unlike `Return` (which only escapes a scope boundary), a
`Throw` propagates through *any* enclosing expression — `Plus`, `Times`,
function application, `Map`, `Sum`, `Table`, etc.

- `Throw[value]`: returns `value` to the nearest enclosing `Catch`.
- `Throw[value, tag]`: caught only by a `Catch[expr, form]` whose `form` matches `tag`.
- `Throw[value, tag, f]`: if uncaught, the top-level value is `f[value, tag]`.
- `Catch[expr]`: returns the argument of the first `Throw` generated while evaluating `expr`, or `expr` itself if none is thrown.
- `Catch[expr, form]`: returns `value` from the first `Throw[value, tag]` whose `tag` matches `form`; throws with a non-matching tag propagate to an outer `Catch`. `tag` is re-evaluated each time it is compared to `form`.
- `Catch[expr, form, f]`: returns `f[value, tag]` instead of `value`.

**Features**:
- `Throw` is `Protected`; `Catch` is `HoldFirst, Protected` (it drives evaluation of its body itself, so it can intercept a throw; `form` and `f` evaluate normally).
- Implemented by sentinel propagation through the evaluator's normal return paths (no `setjmp`/`longjmp`), so every frame runs its own cleanup — leak-free.
- The first `Throw` evaluated wins; a tagless `Throw[value]` is not caught by a form-`Catch`.
- An uncaught `Throw[value]`/`Throw[value, tag]` returns `Hold[Throw[...]]` with a `Throw::nocatch` message; an uncaught `Throw[value, tag, f]` returns `f[value, tag]`.

```mathematica
In[1]:= Catch[a; b; Throw[c]; d; e]
Out[1]= c

In[2]:= f[x_] := If[x > 10, Throw[overflow], x!]; Catch[f[2] + f[11]]
Out[2]= overflow

In[3]:= Catch[Do[If[i! > 10^10, Throw[i]], {i, 100}]]
Out[3]= 14

In[4]:= Catch[Throw[a, u], u]
Out[4]= a

In[5]:= Catch[Throw[v, tg], tg, {#1, #2} &]
Out[5]= {v, tg}
```

**Throws from callbacks.** A `Throw` raised inside a user callback leaves
the builtin that called the callback:
- predicates: `Select`, `TakeWhile`, `LengthWhile`, `KeySelect`;
- comparators and same-tests: `Sort`, `Split`, `DeleteDuplicates`, `Union`
  with `SameTest`, `Tally`;
- key functions: `SortBy`, `GatherBy`, `SplitBy`, `GroupBy`, `MaximalBy`,
  `MinimalBy`;
- pattern tests and guards: `_?f` and `/; cond` in `Cases`, `Count`,
  `DeleteCases`, `Position`, `MemberQ`, `FreeQ`, `MatchQ`, `ReplaceAll` and
  DownValue dispatch.

Before, such a builtin read the in-flight `Throw` as "not `True`" and dropped
it, so `Catch[Select[{1, 2, 3}, If[# == 2, Throw[9], True] &]]` gave
`{1, 3}`; it now gives `9`. Speculative internal evaluation is not a callback,
so `Sum`'s symbolic probe of its summand does not leak a `Throw` that its
numeric loop never reaches.

**Wave 5 G8.** `Throw[]` and `Throw` with more than three arguments are `Throw::argb` and stay unevaluated.

**System exceptions (`General::nomem`).** A computation that runs out of
memory -- a size checked up front (`Table[1, {10^12}]`, `Tuples[{1, 2}, 40]`,
`N[Pi, 10^14]`, `SetPrecision[1, 10^15]`) or a GMP/MPFR/FLINT allocation that
fails mid-computation -- issues `General::nomem` and then throws
`Throw[SystemException["MemoryAllocationFailure"], SystemException["MemoryAllocationFailure", {}]]`,
as the reference does. It is a `Throw`, not an abort:
- `Catch[expr, _SystemException]` (or any form matching the tag, such as `_`)
  catches it; `Catch[expr, _SystemException, f]` gives
  `f[SystemException["MemoryAllocationFailure"], tag]`. Such a `Catch` runs its
  body under a fault recovery point, so it also catches a failure raised deep
  inside a C allocation.
- A one-argument `Catch` does not catch a `SystemException`-tagged throw, even
  one the user threw: `Catch[Throw[1, SystemException["X"]]]` is uncaught.
- `CheckAbort`, `Check`, `Quiet`, `AbortProtect` and `TimeConstrained` let it
  pass (`TimeConstrained` does not answer its failexpr). Inside a
  `MemoryConstrained` the frame is tripped instead, with no message:
  `MemoryConstrained[SetPrecision[1, 10^15], 10^6, "mf"]` is `"mf"`.
- Uncaught at the top level it is `Throw::sysexc`, and the input's value is
  `SystemException["MemoryAllocationFailure"]`. A `-file` script stops there.

**Uncaught unwinds and `-file` scripts.** The reference runs a whole
`wolframscript -file` script as one evaluation, so an uncaught `Throw`, an
uncaught system exception and an abort all end the script, not just the
statement; a `TimeConstrained` or `MemoryConstrained` that answers its failexpr,
or a `CheckAbort`/`Catch` that takes the unwind, does not. Mathilda's `-file`
does the same: `Throw::nocatch` / `Throw::sysexc` are printed and the script
stops (an abort also prints `$Aborted`). `Get` stops reading at an abort or a
`Throw` and passes it on (`Catch[Get["f"]]` of a file holding `Throw[3]` is
`3`). The interactive REPL and the pipe protocol evaluate each input
separately: an unwind ends that input only (`Hold[Throw[7]]`,
`SystemException["MemoryAllocationFailure"]`, `$Aborted`), and the session
carries on.

## Abort / CheckAbort / AbortProtect / $Aborted

An `Abort[]` (or `Throw`) raised by an `NIntegrate` integrand unwinds the `NIntegrate` call; it is not taken as a non-numeric sample (audit Abort#1).
- `Abort[]` aborts the current evaluation. The abort unwinds every enclosing
  computation, including `Map`, `Table`, the loops, the functional iterators,
  `Block`/`Module` (whose scoping is restored), user functions, and callbacks
  as described above.
  - `Catch`, `Check`, `Quiet` and `TimeConstrained` do not stop it.
  - At the top level the result is `$Aborted`. A `-file` script prints
    `$Aborted` and stops.
  - `Get` stops reading and passes the abort on, so the statement containing
    `Get` aborts too. `ToExpression`'s statements stop as well.
  - `General::stack` and `FLINT::exc` end the evaluation the same way: at the
    top level the result is `$Aborted`, and a `-file` script stops.
- `CheckAbort[expr, failexpr]` gives `expr`'s value, or `failexpr` if an abort
  occurs inside it. Scoping inside `expr` is unwound before `failexpr` runs. A
  `Throw` passes through unchanged, and so does the `General::nomem` system
  exception (see Catch / Throw above): `CheckAbort[SetPrecision[1, 10^15], c]`
  is uncaught, as in the reference. `HoldAll`.
  - The kernel's own aborts are aborts here: a stack overflow
    (`General::stack`) or a FLINT exception (`FLINT::exc`) anywhere inside
    `expr` gives `failexpr`. `CheckAbort` runs `expr` under a fault recovery
    point for that, since those unwinds jump rather than return. (The reference
    has no such abort: its kernel exits on a stack overflow.)
  - `failexpr` is abort-protected, as in the reference: an abort raised while it
    runs (an `Abort[]`, Ctrl-C, a timeout or a memory overrun) waits until it
    ends and then propagates.
    `CheckAbort[CheckAbort[Abort[], Abort[]; Print["after"]], "o"]` prints
    `after` and gives `"o"`.
  - Option `PropagateAborts` (`Options[CheckAbort]` is
    `{PropagateAborts -> Automatic}`). `True` passes the caught abort on after
    `failexpr` has run, and `False` absorbs it. `Automatic` passes on the abort
    of a `TimeConstrained` or `MemoryConstrained` (to the constraint that owns
    it) but absorbs `Abort[]` and Ctrl-C. All three behave as in the reference.
  - It sees those constraint aborts: `failexpr` runs, and under the default the
    constraint then fires. With `PropagateAborts -> False` the body around it
    carries on. An absorbed timeout never fires again, so that
    `TimeConstrained` frame runs unconstrained.
- `AbortProtect[expr]` runs `expr` to completion even if `Abort[]` is called
  inside it. The abort then takes effect when the outermost `AbortProtect`
  returns. `HoldAll`.
- In the interactive REPL, Ctrl-C during an evaluation raises the same abort:
  the result is `$Aborted`, `CheckAbort` catches it, and `AbortProtect` defers
  it to the end of its body (see [`docs/spec/repl.md`](../repl.md)).
- `Abort[]` itself is the in-flight sentinel, like a `Throw` node. It rides the
  ordinary return path, so every frame's cleanup runs (no `longjmp`).
  - It never becomes data. A head that evaluates to `Abort[]` or a `Throw`
    unwinds the call, as an argument does: `CheckAbort[(Abort[])["E"], "ab"]` is
    `"ab"` and `Catch[(Throw[7])[x]]` is `7`. An initializer of `Module`, `With`
    or `Block` that aborts leaves the construct before the body runs. (Both used
    to keep the sentinel as a value: `Abort[]["E"]`, or a local bound to
    `Abort[]`.)
  - No cache keeps a value computed while an abort is due (a timeout, a memory
    overrun or Ctrl-C that the evaluator is turning into `Abort[]`), and a
    timeout that unwinds a `Simplify` takes that `Simplify`'s Factor/Together
    memo with it. Such a memo used to outlive the timeout and could hand a
    later, unconstrained computation an `Abort[]` that no constraint owned.
  - An assignment whose read of the variable is aborted does not happen:
    `a[k] = v`, `a[[i]] = v`, `AppendTo`, `AddTo` and friends read the current
    value, and when a constraint trips during that read the abort goes on and
    the variable keeps its value.  `a[k] = v` used to store `Abort[]` as `a`
    itself, so every later read of `a` aborted (a session-wide memo of the
    integrator made a later `Integrate` return `$Aborted` after a timed-out
    stage).
  - Evaluating the sentinel again while a constraint's abort is unwinding (a
    caller that built a new expression from an aborted result) does not raise
    the sticky flag described below: the constraint already re-raises its abort
    at every poll until its own frame consumes it, and the flag would have
    outlived the frame as an abort no constraint owned.
- `Interrupt[]` is not implemented: outside a notebook it ends the session in
  the reference, which is not an abort.

```mathematica
In[1]:= CheckAbort[Map[If[# == 2, Abort[], #] &, {1, 2, 3}], "aborted"]
Out[1]= "aborted"

In[2]:= ap = 0; CheckAbort[AbortProtect[Abort[]; ap = 1]; ap = 2, {"ab", ap}]
Out[2]= {"ab", 1}
```

**Wave 4 G8.** Abort[] is sticky, as an interactive interrupt is: besides the sentinel, it raises the interrupt flag until a CheckAbort or the top level consumes the abort. A callee that only inspects a value (FindMinimum / FindRoot / NSum / NIntegrate / NDSolve / Plot meeting a non-numeric sample) can no longer swallow it: the evaluator's next poll re-raises it. A CheckAbort inside AbortProtect absorbs the abort it catches (its body runs unprotected); an abort deferred by the enclosing protection before it began is left pending.

## MemoryConstrained
- `MemoryConstrained[expr, b]` evaluates `expr`, stopping if more than `b`
  bytes of additional memory are requested. `MemoryConstrained[expr, b,
  failexpr]` gives `failexpr` instead of `$Aborted`. `failexpr` is evaluated
  only if the constraint fires, after the constraint is gone (so under any
  enclosing one). `MemoryConstrained[expr, Infinity]` imposes no constraint.
  Attributes `HoldAll`, `Protected`; only `b` is evaluated up front.
- `b` must be a positive machine integer or `Infinity`. Otherwise
  `MemoryConstrained::ipnfm` is issued and the call stays unevaluated. Arity
  errors give `::argt` / `::argtu`.
- **Net accounting.** The kernel keeps one count of the bytes it holds
  (`src/memacct.{c,h}`). It covers expression nodes, string bytes, array
  buffers (packed and `NDArray`), and GMP/MPFR limbs. A budget is measured
  from the count at entry. Memory freed again inside `expr` is not charged:
  `MemoryConstrained[Do[Range[10^4], {1000}], 10^6]` is `Null`, as in the
  reference.
  - A variable-size block counts as soon as it is requested, even if it is
    freed before the next evaluation step.
  - Large producers ask before they allocate (`Range`, `RandomReal`,
    `RandomInteger`, `RandomComplex`, `ConstantArray`, every packed builder,
    and the `Compile` VM's arrays). An over-budget request is refused, so
    `MemoryConstrained[RandomReal[1, 10^10], 10^3]` never touches 80 GB.
  - Not counted: FLINT's own allocations, worker-thread allocations, and
    malloc's bookkeeping. Byte counts per object differ from the reference,
    so a budget near an object's size can decide differently: `Range[10]`
    fits in 200 bytes here but not in the reference.
- **The abort.** An overrun becomes the ordinary `Abort[]` sentinel, so every
  enclosing construct unwinds through its normal cleanup and `CheckAbort`
  catches it. The `MemoryConstrained` whose budget broke consumes it. With
  nested constraints, that is the outermost frame that is over budget, and
  its `failexpr` is the one that is returned.
  - A plain `Abort[]`, Ctrl-C, or `Throw` inside the body is not caught; it
    passes through.
  - An `AbortProtect` *inside* `expr` defers the abort until it ends. One
    *enclosing* the `MemoryConstrained` does not: the constraint still fires,
    and the protected code around it then continues.
  - `CheckAbort`'s second argument is not constrained: it runs to completion,
    and then the constraint takes effect.
  - The two constraints share one frame stack (`src/memacct.h`) and nest in
    either order; the frame whose limit broke answers.
- **Compile.** `MemoryConstrained[body, b, fail]` lowers natively, with no
  call back into the interpreter: `CompileDiagnostics` reports
  `Compiled -> True`.
  - `OP_MC_ENTER` pushes the frame and a handler. An allocation the VM's
    array opcodes are refused resumes at that handler. `OP_MC_LEAVE` pops the
    frame, or jumps to the handler if it tripped. Growth through `A_PUSH` is
    charged as it happens.
  - The two-argument form fails the call to the interpreter on an overrun,
    and the interpreter answers `$Aborted`.
  - With a third argument, the branches join like `If`'s, so array-valued
    branches are refused. A program containing `MemoryConstrained` is
    compiled without the optimiser.
  - Auto-compiled `Table`/`Sum` bodies are covered through the packed
    builders' requests.

```mathematica
In[1]:= MemoryConstrained[Range[10^6], 10000]
Out[1]= $Aborted

In[2]:= MemoryConstrained[Range[10], 10, "too much memory"]
Out[2]= "too much memory"

In[3]:= MemoryConstrained[CheckAbort[Range[10^6]; Echo["first"], Echo["second"],
          PropagateAborts -> False]; Echo["finished CheckAbort"], 10^4]
>> second
>> finished CheckAbort
Out[3]= "finished CheckAbort"

In[4]:= AbortProtect[MemoryConstrained[RandomReal[1, 10^5]; Echo["eval"], 10^4,
          Echo["constraint"]]; Echo["past MemoryConstrained"]]
>> constraint
>> past MemoryConstrained
Out[4]= "past MemoryConstrained"

In[5]:= f = Compile[{{n, _Integer}}, MemoryConstrained[Total[Range[n]], 10^4, -1]];
        {f[10], f[10^6]}
Out[5]= {55, -1}
```

## Goto / Label
Imperative jumps within a `CompoundExpression`. `Goto[tag]` transfers control to
the `Label[tag]` in the compound expression the `Goto` appears in directly, then
in enclosing ones. `Label[tag]` marks a jump target; as a statement it evaluates
to `Null`.

- `Goto[tag]`: scans the enclosing `CompoundExpression`'s statements for
  `Label[tag]` and resumes evaluation there — a forward jump (skipping the
  statements in between) or a backward jump (forming a loop). If no matching
  `Label` is found in the current compound expression, the `Goto` propagates to
  the enclosing one; if none matches anywhere it is left unevaluated.
- `Label[tag]`: marks a point that `Goto[tag]` can jump to. It must appear as an
  explicit element of a `CompoundExpression`.

**Features**:
- Both are `Protected`. `tag` is evaluated (conventionally a literal symbol or
  integer) and compared structurally to each `Label`'s tag.
- Like `Catch`/`Throw`, `Goto` is implemented by sentinel propagation through the
  evaluator's normal return paths (no `setjmp`/`longjmp`), so a `Goto` fired
  inside a nested call (e.g. an `If` branch) still reaches the enclosing
  `CompoundExpression`. Leak-free.
- A `Goto` loop is a genuine loop with no artificial iteration cap; termination
  is the program's responsibility (as with `While`).
- A `Goto[tag]` that reaches the top level with no matching `Label` anywhere
  emits a `Goto::nolabel` message (stderr) and returns the inert `Goto[tag]`
  node. The message fires only when truly unmatched — a `Goto` that legitimately
  propagates from an inner to an outer `CompoundExpression` mid-evaluation is
  silent.

```mathematica
In[1]:= Module[{i = 0, s = 0}, Label[top]; i = i + 1; s = s + i;
          If[i < 5, Goto[top]]; s]
Out[1]= 15

In[2]:= f[a_] := Module[{x = 1., xp}, Label[begin];
          If[Abs[xp - x] < 10^-8, Goto[end]]; xp = x; x = (x + a/x)/2;
          Goto[begin]; Label[end]; x];
        f[2]
Out[2]= 1.41421
```

**Wave 4 G8.** A Goto inside a Do / While / For / Scan body leaves the loop and reaches a Label in the CompoundExpression around the loop.


## Compile / CompiledFunction

`Compile[{arg, ...}, expr]` or `Compile[{{arg, _Type}, ...}, expr]` builds a
`CompiledFunction` object that evaluates `expr` over raw machine numbers,
bypassing the symbolic evaluator entirely. Argument types are `_Real` (the
default for a bare symbol), `_Integer`, or `_Complex`. Applying the object to
numeric arguments runs typed bytecode with no `Expr` allocation; a symbolic
argument, or a body outside the compilable subset, transparently falls back to
the interpreter, so a `CompiledFunction` always returns what the original
expression would.

- **Attributes:** `HoldAll`, `Protected`. The body is compiled in its raw
  (unevaluated) form; the argument symbols stay local, so a global value for one
  of them does not leak in.
- **Underflow falls back** (v0.6595). A call whose machine result underflowed
  (the IEEE underflow flag was raised during the run, or the result is
  subnormal) is answered by the interpreter, which keeps the value at machine
  precision in MPFR: `Compile[{{x, _Real}}, x x][1.*^-200]` is `1.*10^-400`
  (it was `0.`). Overflow already fell back. The same holds for `Table`'s
  auto-compiled elements. Inside `NIntegrate` / `Plot` / `FindMinimum` /
  `NDSolve` an underflowed sample is kept: it only feeds a sum or a sample
  point. A buffer split across worker threads raises the flag there, so for
  such an array result only a subnormal entry is detected.
- **Non-finite entries of a complex array fall back** (2026-12-29). A
  real-typed step that goes non-real, such as `Log` of a negative, leaves a NaN.
  When the result is a complex array, that NaN sits in a complex entry, and the
  result scan used to skip complex arrays. So
  `Compile[{{u, _Real}}, {Log[1 - u] + ArcTanh[u], ArcCoth[u]}][1.0001]` was
  `{nan - 1.5708 I, 4.95177}`. Through the DownValue JIT, every later call of
  an `f[u_] := {...}` with that body gave the same wrong value. A complex array
  is now scanned for NaN, infinite and subnormal entries like a real one, and
  such a call is answered by the interpreter.
- **The object** (v0.6060). `Head` gives `CompiledFunction`, so does part 0,
  and `_CompiledFunction` matches it. The `CompiledFunction` symbol is
  `HoldAll`, `NHoldAll` and `Protected`, as in the reference less
  `ReadProtected`, which no Mathilda builtin carries.
  - **Deliberate difference.** The object is an atom (`AtomQ` is `True`). The
    reference's is a normal expression with nine parts of bytecode data, which
    Mathilda's opaque object does not have.
- **Compilable subset** (shared with the internal engine behind NDSolve): full
  scalar arithmetic and comparisons, `Mod`/`Quotient`, integer/real/complex
  `Power`, all elementary functions and every special function that has a
  machine kernel (`Gamma`, `Erf`, `BesselJ`, `Zeta`, …), `If`,
  `Which`/`Switch`/`Piecewise` (see below), `Sum`/`Product`,
  `With`/`Module` locals with `Set`/`AddTo`/`TimesBy`/`Increment`/…,
  `Do`/`While`/`For`, `CompoundExpression`, the functional heads (see below),
  and machine arrays (see further below). Anything else (a user-defined
  function, exact symbolic algebra) routes that application through the
  interpreter fallback. Use `CompileDiagnostics` to find out which.
- **Functional heads.** `Nest`, `NestList`, `Fold`, `FoldList`, `FixedPoint`,
  `FixedPointList`, `NestWhile`, `NestWhileList`, `Map`, `Scan`, `Select`,
  `TakeWhile`, `LengthWhile`, `AllTrue`, `AnyTrue`, `NoneTrue`, `First`, `Last`
  and `Table` compile, as do the structural heads
  `Reverse`, `Sort`, `Accumulate`, `Flatten`, `Transpose`, `Take[a, n]` and
  `Drop[a, n]` — those last are delegated to the same `NDArray` entry points the
  interpreter uses, so their compiled subset is the interpreted one, and a spec
  outside it (a `Sort` comparator, `Take[v, {2, 4}]`) declines cleanly.

  The function argument may be `Function[u, body]`, `Function[{u, …}, body]`,
  `Function[body]` using `#`/`#1`/`#2`, a bare head (`Sin`, `Plus`, or any
  builtin with a machine kernel), a symbol holding another `CompiledFunction`,
  `Composition[…]`, or `Identity`. It must be one of those *at compile time* —
  there is no runtime function value — and its arity must match exactly, since
  a short call leaves a parameter symbolic and so is not a machine value. A
  `Slot` inside a **named** lambda (`Function[u, # + u]`) is not bound, matching
  the interpreter, which substitutes names only there.

  `Fold[f, x, v]`, `Fold[f, v]`, `Map[f, v]` and `Scan[f, v]` take a rank-1
  array. `FixedPoint[f, x]`, `FixedPoint[f, x, n]`, `FixedPoint[f, x, SameTest -> s]`
  and `NestWhile[f, x, test]` are all supported.

  These decline rather than answer differently:

  - `Table` needs **integer** iterators — a real iterator is walked by repeated
    addition in the interpreter, which a closed form does not reproduce
    exactly — and a **non-integer-valued body**, because a packed buffer has no
    integer dtype and `Table[i, {i, 1, n}]` holds exact `Integer`s.
    `Table[1.0 i, {i, 1, n}]` is the compilable spelling.
  - `Map` needs rank 1 (at rank ≥ 2 it maps over *rows*) and a result element
    type equal to the source's, because mapping over a packed array repacks with
    the source dtype.
  - `Fold` over an empty vector, and `Nest`/`NestList`/`FixedPoint` with a
    negative count, fall back: all are left unevaluated by the interpreter.
  - `NestList`, `FoldList`, `FixedPointList` and `NestWhileList` refuse an
    integer element type, for the same reason `Table` does — a packed buffer has
    no integer dtype.
  - `Select` and `TakeWhile` fall back when nothing is selected: an empty result
    has no packed form, so the interpreter answers with a `List` and a length-0
    array would not be the same value.
  - An unbounded `FixedPoint`/`NestWhile` that does not converge falls back at
    the same 10⁶-application cap the interpreter uses, and is then left
    unevaluated exactly as the interpreter leaves it.
  - `Do`, `While`, `For` and `Scan` answer `Null`, which the machine lattice has
    no room for, so they compile only where their value is discarded — inside a
    `CompoundExpression`, not as the whole body.
- **Conditional ladders.** `Which[t1, v1, …]`, `Switch[e, f1, v1, …]` and
  `Piecewise[{{v1, c1}, …}, default]` compile as a first-match-wins chain of
  branches, exactly the `If` structure repeated: the result type is the common
  numeric type of every reachable value, and the machine value is produced with
  no `Expr` allocation. Both stand alone and nest inside any other compiled body
  (`10 Which[…] + Piecewise[…]`).
  - A `Which`/`Piecewise` guard must be a machine Boolean (a comparison, `And`,
    `Not`, …). A literal `True` clause becomes the unconditional final case and a
    literal `False` clause is dropped, matching the interpreter; the reachable
    values are then the only ones typed, so a dead clause of another type does
    not force a fallback.
  - A `Piecewise` always has a default (the explicit one, else the implied `0`),
    so it always yields a value. A `Which` with no matching clause and no `True`
    catch-all, or a `Switch` with no matching form, aborts the compiled call and
    the interpreter takes over — returning the `Null` (Which) or unevaluated
    `Switch` it would have anyway.
  - `Switch` forms must be numeric literals or the bare `_` catch-all; the
    discriminant is compared to each form with machine equality at the common
    numeric type. A typed or bound pattern (`_Integer`, `x_`, `_ ? test`) is not
    in the subset and declines. As with `Equal`, equality of inexact reals is
    exact in compiled code where the interpreter's structural match is stricter,
    so a real discriminant tested against a literal can differ — integer dispatch
    (the common case) is bit-identical.
- **Machine arrays.** An argument spec `{v, _Real, 1}` (or `_Complex`, any rank)
  declares an array parameter. A `List` argument is packed into a flat machine
  buffer at the boundary and the result is unpacked back to a `List`; an
  `NDArray` argument is used in place and an `NDArray` comes back, so state kept
  packed across many calls converts once rather than per call. Elementwise
  expressions over whole arrays are fused into a single strip-mined pass.

  Inside a body:

  - **`Part` reads** accept the full spec vocabulary. One scalar subscript per
    axis (`v[[i]]`, `m[[i, j]]`, `t[[i, j, k]]`, negatives counting from the
    end, computed indices) lowers *inline* — no allocation, and each axis is
    range-checked separately, because `m[[1, ncols + 5]]` is inside the buffer
    but off the end of its row. Every other spec — `Span`, `All`, a list of
    positions, partial indexing like `m[[2]]` for a row, or any mixture such as
    `m[[k, 2 ;; 4]]` — is delegated to the same `ndarray_part` the interpreter
    uses, so the compiled answer *is* the interpreted one by construction, at
    the cost of allocating the result.
  - **`Part` assignment** with the same vocabulary: `u[[i, j]] = x`,
    `u[[2 ;; 4]] = 0.`, `u[[All, 2]] = 0.`, `u[[{1, 3}]] = 7.`, and
    `u[[1 ;; 3]] = w` from a matching array. `+=`, `-=`, `*=`, `/=` work on a
    scalar position. The target must be an array the program **owns** — a
    `Module`/`With` local — because the write goes into the buffer in place.
    Writing through an *argument* is not in the subset: argument arrays are
    borrowed, and for a `List` argument packed at the boundary the write would
    vanish silently. Copy it into a local first.
  - **`ConstantArray[v, n]`** and `ConstantArray[v, {n1, n2, …}]` create one,
    at any rank. The rank must be evident from the source; the dimensions are
    ordinary expressions evaluated per call. An *integer* fill is refused on
    purpose — `ConstantArray[0, n]` holds exact integer zeros in the interpreter
    and an `NDArray` has no integer dtype, so compiling it would answer
    differently, not just faster. Use `ConstantArray[0., n]`.
  - **`Module`/`With` locals may be arrays**, including as the result. A local
    initialised from an argument is a copy, matching the interpreter's value
    semantics.
  - Not in the subset: array-valued `If` branches, `Sum` accumulators or `Nest`
    state (each would duplicate a handle without duplicating ownership), and
    `Table` as an array constructor.
- **LinkedList arguments and locals.** An argument spec `{b, _LinkedList}` or
  `{b, _LinkedList, _Integer|_Real|_Complex}` passes the caller's own
  [LinkedList](data-structures.md#linkedlist), which the body mutates in place,
  as the interpreter would. Without the element type, `Compile` tries Real, then
  Integer, then Complex. `Module[{b = LinkedList[]}, …]` locals compile too. See
  the LinkedList section for the lowered heads and for the undo log, which
  keeps an abandoned compiled call from leaving any change on the caller's list.
- **`N[x]`** of a machine number lowers: an Integer becomes the Real `(double) x`,
  a Real or Complex passes through, and an Integer array becomes `1. v`.
  `N[x, prec]` is not lowered.
- **Association parameter bags (read-only).** An argument spec `{p, _Association}`
  (value element type defaults `_Real`) or `{p, _Association, _Real|_Integer|_Complex}`
  declares a read-only association parameter. The bag is borrowed — the program
  reads it and never mutates or frees it. Inside a body: `Lookup[p, key]`,
  `Lookup[p, key, default]`, `KeyExistsQ`/`KeyMemberQ`/`KeyFreeQ`, `Length[p]` and
  `Values[p]` (a packed vector). The default must be literal; a **constant-key**
  `Lookup` is O(1) and, being pure, is hoisted out of an enclosing loop and
  computed once. A **runtime-varying integer or real key** — the `Lookup[p, i]`-in-
  a-loop pattern — also compiles (O(1) per probe, no per-iteration allocation); a
  key past the machine-scalar boundary (a string, an array) makes the whole body
  fall back to the interpreter. A looked-up value that does not fit the
  declared type, or an absent key with no default, cleanly declines to the
  interpreter. A **constant** association (a literal `<|…|>`, or a global captured
  under auto-compilation) is folded at compile time, so a `Table`/`Plot` body that
  reads a captured global association compiles. Compiled code can also **produce**
  associations as first-class values: `KeyDrop[p, keys]`, `KeyTake[p, keys]` (keys
  literal) and `Counts[v]` (a machine array to an `element -> count` association)
  build a new association the compiled function can return, feed to any reader
  (`Lookup[KeyDrop[p, "x"], "y"]`, `Total[Values[Counts[v]]]`), or chain through
  another transform (`KeyTake[KeyDrop[p, a], b]`) to any depth. Higher-order
  transforms compile the embedded function into a callee run per value (no
  interpreter at runtime): `Map[f, assoc]` transforms each value (keys copied
  through), `Select[assoc, pred]` filters by value — `f`/`pred` may be a pure
  function (`#^2 &`), a `Function[…]`, or a bare head, and a `Map`/`Select` may
  itself consume a produced association (`Map[f, KeyDrop[p, k]]`). A callee
  outside the compilable subset makes the whole body fall back. Compiled code can
  also functionally **update** an association: `Append[assoc, key -> value]`
  returns a new association with the key set (an existing key moves to the end, as
  the interpreter's `Append` does in the reference; a new key is appended),
  the value being any compiled machine expression. The mutating `AssociateTo[sym,
  …]` is not compiled (it rebinds a symbol) and stays in the interpreter, as do
  `KeyUnion` (a key list), `PositionIndex` (list-valued entries) and the grouping
  family (`Merge`/`GroupBy`).
- **Counted iterators** in `Do`/`Sum`/`Product` accept every integer-bounded
  spelling the interpreter does: `Do[body, n]` and `Do[body, {n}]` (repeat n
  times), `{i, hi}`, `{i, lo, hi}`, and `{i, lo, hi, di}` with a nonzero integer
  literal step. `Sum`/`Product` require a named iterator, matching the
  interpreter, which does not accept a bare count for them. A missing spelling
  is not merely a slower loop — it makes the whole surrounding body fall back to
  the interpreter.
- **Result** is a boxed machine number: an `Integer`, `Real`, or `Complex`
  (real part only if the imaginary part is zero), or `True`/`False` for a
  Boolean body.
- Applying with the wrong number of arguments leaves the application
  unevaluated. The object is reference-counted and leak-free.
- **Option `RuntimeAttributes`** — default `{}`; the only other setting is
  `Listable` (written either `RuntimeAttributes -> Listable` or
  `RuntimeAttributes -> {Listable}`). A `Listable` object threads over its
  list-valued arguments exactly as a `Listable` symbol does:

  - Threading happens over the levels a parameter does **not** consume, so for a
    scalar parameter any list threads, while a rank-*r* array parameter
    (`{v, _Real, r}`) takes an *r*-deep list whole and threads only over deeper
    ones — a `Listable Compile[{{v, _Real, 1}}, Total[v]]` maps over the rows of
    a matrix.
  - Nested lists thread level by level; `{}` threads to `{}`; a non-list
    argument is reused for every element; and lists of unequal length report
    `Thread::tdlen` and leave the application unevaluated.
  - The attribute belongs to the **object**, not to its bytecode: a body outside
    the compilable subset threads too, and each element independently takes
    either the compiled or the interpreted path (so a symbolic element in an
    otherwise numeric list still gives the symbolic answer for that element).
  - An `NDArray` argument threads by the same rank rule and the result is packed
    back into an `NDArray`, so a packed array and the `List` it packs give the
    same answer. A [packed `List`](packed-arrays.md) threads the same way and
    comes back packed, with the element type **re-sniffed** rather than forced to
    `Real` — so an integer-valued body over a packed integer list returns
    `Integer`s.
  - `Options[Compile]` reports the default and `SetOptions[Compile, …]` changes
    it. An unrecognised option, or a `RuntimeAttributes` setting other than the
    two above, leaves `Compile[…]` unevaluated rather than quietly ignoring it.
  - `CompilePrint` shows an `Attributes  Listable` line for such an object.

- **Machine integers.** Integer arithmetic is exact: every integer operation that
  can overflow an `int64` abandons the compiled call, and the interpreter re-runs
  the body and promotes to a bigint, so `Compile[{{n, _Integer}}, n^3][3000000]`
  gives `27000000000000000000` and not a wrapped value. Loop accumulators inherit
  this, as do the integer-CLOSED heads — `Power` with a non-negative exponent,
  `Factorial`, `Gamma`, `Binomial`, `Pochhammer`, `Fibonacci`, `LucasL`, `Im`,
  `Arg`, `FractionalPart` — each of which returns an **Integer**, matching the
  interpreter's head, and defers outside the domain where the interpreter returns
  an integer at all (`Factorial[-1]` is `ComplexInfinity`, `7^-3` is `1/343`).
  `GCD`, `LCM`, `PowerMod`, `Divisible`, `EvenQ`, `OddQ`, `IntegerLength` and
  `IntegerExponent` compile over integer arguments.

  `Sqrt`, `Divide` and the transcendentals still widen an integer argument to a
  Real, so `Compile[{{n, _Integer}}, n/2][3]` is `1.5` where the interpreter says
  `3/2`. That divergence is inherent rather than an oversight: Rationals and
  symbolic radicals are not machine numbers, and the reference's `Compile`
  behaves the same way.

- **Packed array arguments.** A [packed `List`](packed-arrays.md) — an ordinary
  `List` that Mathilda stores as a dense buffer — is borrowed at the boundary and
  returned packed, so packing survives a compiled call:

  ```mathematica
  In[1]:= f = Compile[{{u, _Real, 1}}, u^2 + 1.];
          r = f[Range[1., 200000.]]; {NDArrayQ[r], Head[r]}
  Out[1]= {True, List}
  ```

  The result's presentation follows its argument: a plain `List` gives a plain
  `List`, a packed one gives a packed one (at any size — a *derived* array
  inherits presentation, so no threshold applies), and `NDArray[...]` gives
  `NDArray[...]`. A body that BUILDS its array (`ConstantArray`, `Table`,
  `NestList`) has nothing to inherit and follows the producer rule instead. A
  complex result is never packed, because `Complex[re, 0.]` is not a form the
  evaluator produces.

  A dtype mismatch — `Range[n]` infers `int64` and can reach a `_Real` parameter —
  costs one O(n) cast rather than declining the call to the interpreter. The cast
  declines rather than rounds: an `int64` magnitude past 2^53 has no exact
  `double`, and narrowing a float into an `_Integer` slot would change values.
  Both cases leave the interpreter to answer.

- **`$AutoCompilation`.** Many builtins compile a body *behind the caller's
  back*, purely as an optimisation: `Plot`, `Plot3D`, `ContourPlot`,
  `DensityPlot`, the parametric and vector plots, `Table` over an inexact
  iterator, `NIntegrate`, `NSum`, `FindRoot`, `NDSolve`, and the bodies of `Do`,
  `For`, `While`, `Map`, `Nest`, `Fold` and `FixedPoint`. `$AutoCompilation` is
  `True` by default and switches all of that off when set to `False`.

  ```mathematica
  In[1]:= $AutoCompilation = False; Table[i^2, {i, 1., 4.}]
  Out[1]= {1., 4., 9., 16.}
  ```

  An automatically compiled body is contracted to give the interpreter's answer,
  so this changes speed and nothing else. It is there so the two paths can be
  compared — a differential run flips it and diffs every output, and a user who
  suspects a compiled path has it wrong can confirm in one line.

  `Compile[]` and any `CompiledFunction` the user built are **not** affected:
  those were asked for. Only `True` or `False` is accepted; anything else is
  refused with an `$AutoCompilation::flagset` message and the symbol is rolled
  back to the live state, so reading it back never lies about which path is
  running. The environment variable `MATHILDA_NO_AUTOCOMPILE` starts a session
  with it off (and `MATHILDA_NO_NUMLOOP` covers the loop-body compiler alone).

  The companion switch for the other invisible optimisation is
  `$AutoArrayPacking` — see
  [`packed-arrays.md`](packed-arrays.md#turning-it-off--autoarraypacking).

- **`RuntimeOptions`.** `RuntimeOptions -> {"CatchMachineIntegerOverflow" ->
  False}` keeps the wrapped `int64` instead of deferring to the interpreter;
  `"Speed"` and `"Quality"` are shorthands for `False` and the default `True`.
  It is a **semantics** switch, not a performance one — the choice is compiled
  into each instruction rather than tested per call, so leaving checking on costs
  nothing measurable. Turning it off makes the object answer differently from the
  interpreter once a result leaves the machine-integer range, which is why it is
  opt-in. Auto-compiled paths (`Plot`, `Table`, `NIntegrate`, `NDSolve`) always
  check, and `SetOptions[Compile, …]` does not reach them.

- **Integer arrays.** `{v, _Integer, r}` is a rank-`r` machine-integer array
  parameter, alongside `_Real` and `_Complex`. `Range[n]`, an integer-valued
  `Table`, and `ConstantArray` with an integer fill build packed integer buffers
  and return Lists of **Integers**, matching the interpreter element for element
  and staying exact past 2^53. A `List` of Integers goes in and a `List` of
  Integers comes back — never an `NDArray`, since no user syntax builds an
  integer-typed one.

```mathematica
In[1]:= f = Compile[{{x, _Real}}, x^2 + 1]
Out[1]= CompiledFunction[{x}, x^2 + 1]

In[2]:= f[3.0]
Out[2]= 10.0

In[3]:= f[a]                 (* symbolic argument -> interpreter fallback *)
Out[3]= 1 + a^2

In[4]:= g = Compile[{{n, _Integer}}, Module[{s = 0.}, Do[s = s + 1/i^2, {i, 1, n}]; s]];
        g[100]
Out[4]= 1.63498

In[5]:= Compile[{{z, _Complex}}, z^2][1.0 + 2.0 I]
Out[5]= -3.0 + 4.0*I

In[6]:= Compile[{{m, _Real, 2}}, m[[All, 1]]][{{1., 2.}, {3., 4.}}]
Out[6]= {1.0, 3.0}

In[7]:= (* RuntimeAttributes -> Listable: the object threads over lists *)
        h = Compile[{{x, _Real}}, If[x > 0, 1., -1.], RuntimeAttributes -> Listable];
        h[{1., -2., 3.}]
Out[7]= {1.0, -1.0, 1.0}

In[8]:= (* a rank-1 parameter consumes one level, so this maps over the rows *)
        Compile[{{v, _Real, 1}}, Total[v], RuntimeAttributes -> Listable][
          {{1., 2.}, {3., 4.}}]
Out[8]= {3.0, 7.0}

In[9]:= (* a 5-point stencil: read an argument grid, write a local copy *)
        Compile[{{a, _Real, 2}},
          Module[{n = Length[a], b = a},
            Do[b[[i, j]] = (a[[i - 1, j]] + a[[i + 1, j]] +
                            a[[i, j - 1]] + a[[i, j + 1]])/4,
               {i, 2, n - 1}, {j, 2, n - 1}];
            b]][Table[1.0 (10 i + j), {i, 1, 3}, {j, 1, 3}]]
Out[9]= {{11.0, 12.0, 13.0}, {21.0, 22.0, 23.0}, {31.0, 32.0, 33.0}}
```

A worked end-to-end example — an explicit finite-difference solver for the 2-D
wave equation, verified against an exact discrete solution and benchmarked
against the interpreter, the reference and `NDSolve` — is summarised in
[`docs/design/compile_state.md`](../../design/compile_state.md).

### Arbitrary precision (opt-in)

By default a `CompiledFunction` runs over machine numbers. Two options opt a
function into arbitrary precision; both are **off by default**, so the machine
path (and its speed) is unchanged when neither is given.

- **`WorkingPrecision -> n`** — a numeric `n` (decimal digits) compiles
  real/complex arithmetic in MPFR at that precision, held **fixed for the whole
  function** (this sidesteps precision-contagion and keeps the internal
  containers warm). `MachinePrecision` (the default) is the ordinary machine
  path. The compilable subset here is straight-line arithmetic —
  `Plus`/`Times`/`Subtract`/`Divide`/`Power` and the unary elementary functions
  (`Sin`, `Cos`, `Tan`, `Exp`, `Log`, `Sqrt`, `Sinh`, `Sech`, `Csch`, `Coth`,
  `ArcSinh`, `ArcCosh`, `ArcTanh`, …) — over `_Real`, `_Complex` and
  `_Integer` (integers lift to reals), plus `With[{v = e, …}, body]`, lowered
  as the substituted body with each shared `e` evaluated once (value
  numbering). **Every special function** lowers too — `Erf`, `Gamma`,
  `BesselK`, `AiryAi`, `Hypergeometric1F1`/`2F1`/`PFQ`/`U`, `EllipticK`/`E`/`F`/
  `Pi`, the Jacobi and Weierstrass families, `MathieuC`/`S`, `Zeta`, `PolyLog`,
  `LerchPhi`, `MeijerG`, the orthogonal polynomials, … (142 heads; the list is
  ``Internal`CompileArbitraryPrecisionHeads[]``), for real and complex
  arguments — as one instruction that hands its operands to the head's **own**
  arbitrary-precision evaluator, the routine `N[f[...], n]` runs, so the
  compiled value is the interpreted one. Closed parameters stay exact (the `2`
  of `BesselJ[2, x]`, the parameter Lists of `HypergeometricPFQ`/`MeijerG`/
  `WeierstrassP`), and a closed call (`BesselJZero[0, 3]`, `Gamma[1/3]`) is
  folded to a constant at the working precision. A head that is complex-valued
  on the real line (`HankelH1`, `SphericalHankelH1/H2`, `DirichletL` with a
  complex character) compiles to an `"MPFRComplex"` result. Anything else
  (control flow, arrays, an integer-valued head like `Floor`) transparently
  falls back to the interpreter *at that precision*, so the answer is always
  what `N[expr, n]` of the substituted body would give; so does a point where a
  real-typed function meets a complex value.
- **`"BigIntegers" -> True`** — integer arithmetic (`Plus`/`Times`/`Subtract`/
  non-negative `Power`) is exact GMP instead of int64, so a result past the
  machine-integer range is computed exactly rather than routed to the
  interpreter. Independent of `WorkingPrecision` (integers have no precision).

```
In[1]:= f = Compile[{{x, _Real}}, Sin[x] Cos[x] + x^3, WorkingPrecision -> 40];
        f[N[7/5, 40]]
Out[1]= 2.9114940750779524597719268763562110530148   (* N[body, 50] gives ...0530151532...: fixed 40-digit working precision *)

In[2]:= Compile[{{n, _Integer}}, n^20, "BigIntegers" -> True][99]
Out[2]= 8179069375972308708891986605443361898001

In[3]:= Compile[{{z, _Complex}}, Exp[z] + z^2, WorkingPrecision -> 45][N[1/2 + I/3, 45]]
Out[3]= 1.696859506173835946311071541529964410492750645 + 0.8727861896014286091867555415942467494395774456*I

In[4]:= Compile[{{x, _Real}}, Erf[x] + BesselK[2, x] Sin[x], WorkingPrecision -> 30][N[7/10, 30]]
Out[4]= 3.03649471340395693927736515763
```

The same lowering serves auto-compilation: `NIntegrate`, `NSum`, `FindRoot`,
`NDSolve` and `Table` (over a List, or a range, of arbitrary-precision reals)
at `WorkingPrecision -> n` compile a special-function body in MPFR instead of
interpreting it at every sample. ``Internal`CompileArbitraryPrecisionStats[]``
counts the compiled special-function calls, the calls that declined to the
interpreter, and the auto-compilations that bailed.

Deferred (see [`docs/design/compile-arbitrary-precision.md`](../../design/compile-arbitrary-precision.md)):
arbitrary-precision *arrays*, and control flow / procedural constructs in a
managed body.

**Wave 4 G8.** `True | False` is accepted as the Boolean type spec (the same as `_Boolean`). A compiled `0.^0.` is not 1.0: the call goes to the interpreter, which gives Power::indet and Indeterminate.

**Wave 5 G8.**
- `Compile[{}, body]` is a compiled constant, called as `cf[]`: `Compile[{}, 3.][]` is `3.`.
- A numeric constant argument (`Pi`, `Sqrt[2]`) is converted to a machine number on the way in: `Compile[{x}, x][Pi]` is `3.14159`.
- A call with the wrong number of arguments is `CompiledFunction::cfct` ("Number of arguments 2 does not match the length 1 of the argument template.") and stays unevaluated.
- An argument the template does not admit (`cf["a"]` for `{x, _Real}`, `1.5` for `_Integer`, a matrix for a rank-1 slot) is `CompiledFunction::cfsa` ("Argument "a" at position 1 should be a machine-size real number."), and the call is answered by the uncompiled body; `Check[cf["a"], fail]` is `fail`.
- An option `Compile` does not have (`RuntimeErrorHandler`, which belongs to FunctionCompile in the reference) is `Compile::optx`, and `Compile[...]` stays unevaluated.
- `Break[]` and `Continue[]` compile inside `Do` (integer iterator, one iterator), `While` and `For`, reached through `CompoundExpression`, `If`, `Which`, `Switch`, `Module`, `Block` or `With`; elsewhere (inside a `Table`, a `Scan`, an inlined function, a real or list iterator, a multi-iterator `Do`) the body runs interpreted, with the interpreter's meaning.
- A CompiledFunction is a value: two built from the same signature, body and options are `SameQ` (and hash alike).
- `CompilationTarget`, `Parallelization` and `CompilationOptions` are accepted (the bytecode VM is the only target), and so is the third argument, the list of local-variable types `{{y, _Real}, ...}`, which inference does not need.

### Lists, destructuring, and user definitions compiled on use (v0.7005)

- **List construction.** `{e1, ..., en}` compiles to a vector when every element has one scalar type: all Integer, all Real or all Complex. A mixed list (`{x, 2.5}` with `x` an Integer) still bails, because the interpreter keeps it mixed.
- **Destructuring.** `{a1, ..., an} = rhs` with a vector right-hand side computes the whole right side first, so `{a, b} = {b, a}` swaps, then assigns element by element. A length other than `n` hands the call to the interpreter, which issues `Set::shape`. Each target must be a scalar local of the element's type.
- **List-index Part assignment.** `r[[{i, j, ...}]] = {u, v, ...}` on a vector stores each value in order, so a repeated index keeps the last value, as in the interpreter.
- **User definitions compiled on use** (`src/compile/jit.c`).
  - **When it applies.** A rule `f[x_, y_] := body`, or `f[s_, {i_, j_, k_}] := body` (plain blanks and flat lists of blanks), is compiled the second time it is called with machine Integers, machine Reals or machine arrays. Later calls with the same argument types run the compiled body.
  - **The rewrite before compiling:**
    - another user function with a single rule of that shape, whose right side binds nothing, is inlined; the entry is used only while that rule is unchanged;
    - a free symbol holding a machine number or array (`$M32 = 2^32`, a table of constants) becomes an extra parameter, read at every call;
    - a Module initialiser the compiler cannot lower is evaluated by the interpreter at entry and passed in.
  - **Locals.** Module locals declared without a value take the single type their assignments give them. A local that might be read before it is assigned refuses the body.
  - **Exactness.** The interpreter's exact answers are kept: Integer/Integer division, an Integer power with a non-literal exponent, and elementary or special functions of Integers bail, as does an `If`/`Which`/`Switch` with branches of different numeric types.
  - **Declining.** The compiled body has no fallback of its own. On an overflow, a failed `Part` or an argument of another shape it declines, and the rule applies as usual, so results never depend on whether it ran. A test suite compares every case with the JIT off and on.
  - **Cache.** Each rule keeps its own compiled entries (up to four argument signatures) and its "does not compile" verdicts, freed with the rule and dropped when it is redefined. So a body is compiled, or found not to compile, once per signature however many definitions are in use.
  - **Not compiled:** functions local to a Module (their symbols must stay reclaimable). It is also off under `Trace`, and off entirely with `MATHILDA_NO_AUTOCOMPILE`.
  - **Diagnostics.** `Internal`JitStats[]` counts compiled runs, compilations and bails. `MATHILDA_COMPILE_DIAG=1` names each definition that did not compile and the subexpression that stopped it.
  - **Effect** (benchmark 115, ms):

    | case | before | after | Python | PARI |
    |---|---:|---:|---:|---:|
    | SHA-256 "abc" ×40 | 63 | 2.2 | 8.2 | 20 |
    | ChaCha20, 48 blocks | 81 | 9.3 | 7.4 | 30 |

    The AES S-box (benchmark 114) went from 326 to 18 ms. AES encryption itself still interprets: its round functions use `Map` over rows, `MapThread` and `RotateLeft`.

## CompileDiagnostics

`CompileDiagnostics[argspec, expr]` reports whether `expr` compiles for the given
`Compile[]` argument specification, and if not, **which subexpression stopped
it**. `argspec` is exactly what `Compile` takes.

This exists because a bail is otherwise invisible. When the compiler meets a
construct it cannot lower it returns nothing, the caller quietly interprets, and
the answer is still correct — just an order of magnitude slower. And the cost is
not proportional: the compilable subset is a *cliff*, so a single unsupported
head anywhere in a body costs the **entire** body, including everything in it
that would have compiled.

- **Attributes:** `HoldAll`, `Protected`.
- **On success** the result carries `"Compiled" -> True`, the `"ResultType"`
  (`"Real"`, `"Integer"`, `"Complex"`, `"Boolean"`), the `"Instructions"` count,
  the number of `"CommonSubexpressions"` the optimiser hoisted, and
  `"InstructionsUnoptimized"` — the same body compiled with the optimiser off,
  so what code generation actually removed is visible.
- **Arbitrary precision.** It accepts the same `WorkingPrecision -> n` and
  `"BigIntegers" -> True` options as `Compile[]`, so it reports whether the
  *arbitrary-precision* subset lowers — the `"ResultType"` is then `"MPFRReal"`,
  `"MPFRComplex"`, or `"BigInteger"`. This is the only way to tell that the
  managed path actually compiled rather than silently falling back (a bailed body
  still returns the correct value through the interpreter).
- **On failure** it gives `"Compiled" -> False`, a `"Reason"`, and the
  `"Subexpression"` — the **innermost** node the emitter could not lower, which
  is the actual cause rather than the construct that happens to contain it.
- A malformed argspec leaves the call unevaluated, exactly as `Compile` does.

Setting the environment variable `MATHILDA_COMPILE_DIAG=1` makes the same report
appear on stderr whenever a numeric builtin (`Plot`, `NIntegrate`, `NSum`,
`ContourPlot`, …) falls back to the interpreter because its body did not compile.

```mathematica
In[1]:= CompileDiagnostics[{{x, _Real}}, Sin[x] + x^2]
Out[1]= {"Compiled" -> True, "ResultType" -> "Real", "Instructions" -> 4,
         "CommonSubexpressions" -> 0, "InstructionsUnoptimized" -> 4}

In[2]:= CompileDiagnostics[{{x, _Real}}, Sin[x] + BarnesG[x]]
Out[2]= {"Compiled" -> False,
         "Reason" -> "no machine lowering for this head at these argument types",
         "Subexpression" -> "BarnesG[x]"}

In[3]:= CompileDiagnostics[{{x, _Real}}, Sin[x] + y]
Out[3]= {"Compiled" -> False,
         "Reason" -> "symbol is not a declared argument or a local variable of the compiled code",
         "Subexpression" -> "y"}

In[4]:= "Compiled" /. CompileDiagnostics[{{z, _Complex}}, Zeta[z]]   (* Zeta has a complex kernel *)
Out[4]= True
```

**Wave 5 G8.** `CompileDiagnostics[{}, body]` diagnoses a constant body. The reason for an undeclared symbol is now "symbol is not a declared argument or a local variable of the compiled code" (a global's value is never read into a `Compile[]` object, whatever it holds).

## CompilePrint

`CompilePrint[cf]` prints the bytecode of a `CompiledFunction`. Where
`CompileDiagnostics` says how *much* code there is, this says **which** code —
the only way to see whether the optimiser folded the constants, whether an array
chain fused, or whether a map will actually fan out across cores.

- **Attributes:** `Protected`. Deliberately **not** `HoldAll`, unlike `Compile`
  and `CompileDiagnostics`: the argument has to evaluate down to the compiled
  object, so both `CompilePrint[Compile[…]]` and `f = Compile[…];
  CompilePrint[f]` work. Anything that is not a `CompiledFunction` is left
  unevaluated. Returns `Null`.
- **Header** — the signature, an `Attributes` line when the object carries a
  `RuntimeAttributes` setting (threading happens before any bytecode runs, so it
  must not be invisible), each argument's register and declared type (an argument
  the body never reads is marked `(unused)`), the result register and type, the
  sizes of the three register banks, and the instruction, CSE and parallel-loop
  counts.
- **Registers** are named by bank and numbered by frame slot: `R` scalar, `V`
  array handle, `T` strip-mining tile.
- **Each instruction** gives the opcode and its raw operands on the left and a
  readable rendering on the right. A `>` in the gutter marks a branch target.
- **No addresses appear.** Machine kernels are resolved back to their symbol
  names, and callee programs and parallel loops are numbered, so the output is
  stable enough to diff between two versions of a body.
- **An uncompiled object** has no bytecode to show, so it reports the bail
  reason and the offending subexpression instead — the same answer
  `CompileDiagnostics` gives about a body, asked about an object.

```mathematica
In[1]:= CompilePrint[Compile[{{x, _Real}}, x^2 + 2.5 x + 1]]
Signature   CompiledFunction[{x : Real}, x^2 + 2.5 x + 1]
Arguments   1
              R0   : Real         x
Result      R1 : Real
Registers   3 scalar, 0 array, 0 tile   (frame 3 slots)
Program     5 instructions, 0 CSE, all-Real fast path

    0  POWI_R     R1, R0, 2                       R1 = R0^2
    1  MUL_RK     R2, R0, 2.5                     R2 = R0 * 2.5
    2  ADD_R      R1, R1, R2                      R1 = R1 + R2
    3  ADD_RK     R1, R1, 1                       R1 = R1 + 1
    4  RET        R1                              return R1
```

`MUL_RK` and `ADD_RK` are the optimiser's `K_BINK` forms — the constant lives
*in* the instruction, so no register has to be materialised for it. Seeing
`CONST` instructions here instead would mean the folding pass did not engage.

An array body shows all three banks, the strip-mined loop and the fan-out
marker:

```mathematica
In[2]:= CompilePrint[Compile[{{v, _Real, 1}}, v^2 + 2 v + 1]]
Signature   CompiledFunction[{v : Real[1]}, v^2 + 2 v + 1]
Arguments   1
              V0   : Real[1]      v
Result      V4 : Real[1]
Registers   4 scalar, 1 array, 3 tile   (frame 200 slots)
Program     19 instructions, 0 CSE, 1 parallel loop

    0  A_SIZE     R1, V0                          R1 = Length[V0] (flat)
    1  A_NEWLIKE  V4, V0, V0  [a:arr b:arr -> Real]  V4 = buffer like V0 (Real)
    2  CONST      R2, 0                           R2 = 0
    3  GT_IK      R3, R1, 0                       R3 = R1 > 0
    4  JZ         R3, -> 18                       if !R3 goto 18
    5  APAR       R2, R1, -> 18  <ploop #0>       parallel R2 over [0, R1), else fall through; join 18
>   6  VSETLEN    R2, R1                          vlen = min(R1 - R2, 64)
    7  VLOAD_R    T5, V0, R2                      T5 = V0[R2 ...]
    ...
   17  LOOP       R2, R1, -> 6                    if ++R2 < R1 goto 6
>  18  RET        V4                              return V4
```

Special functions lower to machine kernels, which are named rather than printed
as pointers:

```mathematica
In[3]:= CompilePrint[Compile[{{x, _Real}}, Gamma[x^2 + 2.5]]]
    ...
    2  KERN_RR    R1, R1, <Gamma>                 R1 = Gamma[R1]
    3  RET        R1                              return R1

In[4]:= CompilePrint[Compile[{x}, Integrate[x, x]]]
Signature   CompiledFunction[{x : Real}, Integrate[x, x]]
Program     not compiled — every call runs the interpreter
Reason      no machine lowering for this head at these argument types
Bailed on   Integrate[x, x]
```

**Wave 4 G8.** The managed types of a `WorkingPrecision` / `"BigIntegers"` program print as MPFRReal / MPFRComplex / BigInteger, and an argument such a program reads is no longer marked (unused).

**Wave 5 G8.** An arbitrary-precision constant shows its value (`MG_RCONST T1, 1.0000...`), and an `MG_RBIN` / `MG_RUN` names its operation (`T2 = R0 + T1`, `T3 = Sin[T2]`).

## Quiet
Evaluates an expression with messages suppressed.
- `Quiet[expr]`: Evaluates `expr` and returns its value, suppressing any messages generated during the evaluation.
- `Quiet[expr, spec]`: Suppresses only the messages `spec` names: `sym::tag`, `General::tag` (that tag under every head), `All`, `None`, or a list of these. Other messages print as usual.

**Features**:
- `HoldAll`, so the argument is evaluated under the suppression, not before it. The `spec` is read as written: a symbol whose value is a list of messages names nothing, as in the reference.
- A suppressed message is hidden from every `Check` *outside* the `Quiet`, and seen by a `Check` *inside* it: `Check[Quiet[1/0]; 5, 7]` is `5`, while `Quiet[Check[1/0; 5, 7]]` is `7`. It is not added to `$MessageList`.
- `Quiet[expr, moff, mon]`: the third argument (messages to switch back on) is ignored.

```mathematica
In[1]:= Quiet[1/0]
Out[1]= ComplexInfinity

In[2]:= Quiet[Log[0]]
Out[2]= -Infinity
```

**Wave 5 G8.** A spec that is not `All`, `None`, a message name, a message group (a string) or a list of names is `Quiet::anmlist` (`Quiet[1/0, Power]`), and the call stays unevaluated.

## Check
Detects whether a message was generated while evaluating an expression.
- `Check[expr, failexpr]`: Returns `failexpr` if any message is generated during the evaluation of `expr`, otherwise the value of `expr`.
- `Check[expr, failexpr, spec]`: Same, but only the messages `spec` names count (`sym::tag`, `General::tag`, or a list).
- `Check[expr, failexpr, s1::t1, s2::t2, ...]`: Several names (or lists of names) as separate arguments; any of them counts (v0.6553).

**Features**:
- `HoldAll`. A `Throw` inside `expr` propagates (it is not a message).
- A message suppressed by a `Quiet` *inside* the `Check` does not count (`Check[Quiet[1/0]; 5, 7]` is `5`). A message an inner `Check` already caught still counts for an outer one (`Check[Check[1/0, a], b]` is `b`).
- Typically wrapped as `Quiet[Check[expr, failexpr]]` to detect a failure without printing its message.

```mathematica
In[1]:= Check[2 + 2, failed]
Out[1]= 4

In[2]:= Check[1/0, failed]
Out[2]= failed

In[3]:= Quiet[Check[1/0, caughtit]]
Out[3]= caughtit
```

**Wave 5 G8.** Fewer than two arguments is `Check::argm` / `Check::argmu`.

## Message
Prints a named message.
- `Message[sym::tag, e1, e2, ...]` prints `sym::tag: text`.

**Text and slots**:
- The text is `sym::tag`'s own. If `sym::tag` has none, the text of
  `General::tag` is used. Without either, the text is
  `-- Message text not found --`, followed by each `ei` in parentheses.
- Mathilda has the standard `General::` texts built in: `argx`, `argr`,
  `argrx`, `argt`, `argb`, `argm`, `string`, `int`, `intp`, `optx`, `sym`,
  `normal`, `heads`, `partw`, `wrsym` and others. An assignment
  `General::tag = "..."` takes precedence over the built-in text.
- The slots `` `1` ``, `` `2` ``, ... of the text are filled with the `ei` in
  OutputForm, and each ` `` ` takes the next argument in turn.
- A slot with no matching argument emits `StringForm::sfr` and is left as written.

**Features**:
- `HoldFirst`. Returns `Null`.
- The message goes through the diagnostic funnel. `Quiet` silences the print,
  but `Check` still sees the message.
- A message switched off with `Off` is neither printed nor seen by `Check`.

```mathematica
In[1]:= f::m = "bad `1` and `2`"; Message[f::m, 7, x^2]
f::m: bad 7 and x^2

In[2]:= Message[f::argx, f, 3]
f::argx: f called with 3 arguments; 1 argument is expected.

In[3]:= Quiet[Check[Message[g::x]; 7, flagged]]
Out[3]= flagged
```

**Wave 4 G8.** `f::m::lang` parses as the single `MessageName[f, "m", "lang"]`; `Message[f::m::lang, ...]` uses the text of `f::m::lang`, else that of `f::m` (then `General::m`).

**Wave 5 G8.**
- `Message[]` is `Message::argm`; a first argument that is not `symbol::tag` is `Message::name` ("Message name 3 is not of the form symbol::name or symbol::name::language.").
- **General::stop.** Within one top-level calculation a message `s::t` prints at most three times. The third is followed by `General::stop: Further output of s::t will be suppressed during this calculation.`, and later ones are not printed, though they are still generated: `Check` sees them and `$MessageList` lists them. The count restarts with each top-level evaluation; `Off[General::stop]` lifts the limit.

## Off, On
Switch messages off and back on.
- `Off[sym::tag]`: from now on `sym::tag` is not printed and `Check` does not
  see it. This applies to messages from builtins as well as from `Message`.
- `Off[General::tag]`: switches `tag` off for every symbol.
- `Off[sym]`: switches off every message of `sym`.
- `Off[s1, s2, ...]`, `Off[{s1, ...}]`: several specs at once.
- `On[...]`: undoes the matching `Off`.

**Features**:
- `HoldAll`, `Protected`. Both return `Null`.
- A message-group string such as `Off["Global`*"]` is not supported; it emits
  `Off::mgre` (or `On::mgre`).
- `Off` is session-wide, unlike `Quiet`, which applies only during one
  evaluation.

```mathematica
In[1]:= Off[f::m]; Check[Message[f::m, 1, 2]; ok, caught]
Out[1]= ok
```

**Wave 5 G8.** Besides `Off`, a message is switched off automatically after its third printing in one calculation (`General::stop`, see `Message`).

## $MessageList
The messages printed during the current input line, each as `HoldForm[sym::tag]`.
- The REPL and the pipe protocol reset it to `{}` at each new input: every
  REPL line, every notebook-cell statement and every plain pipe request. A
  `-file` script accumulates it, since the whole script is one input.
- A message silenced by `Quiet` or `Off` is not listed.
- It is an ordinary variable, so `Block[{$MessageList = {}}, ...]` scopes it to
  one evaluation.

## Parallel computation: ParallelMap, ParallelTable, ParallelEvaluate, Kernels, LaunchKernels, DistributeDefinitions
Mathilda runs a single kernel: `$KernelCount` is `0` and `$KernelID` is `0`.
The parallel functions therefore have the serial meaning of a kernel with no
subkernels. Code that branches on `$KernelCount` or `$KernelID` runs
unchanged.

| Call | Result |
|---|---|
| `ParallelMap[f, expr]`, `ParallelMap[f, expr, levelspec]` | `Map[f, expr, ...]` |
| `ParallelTable[body, iterators...]` | `Table[body, iterators...]` (`HoldAll`) |
| `ParallelEvaluate[expr]` | `{}`: there is no subkernel to run on, and `expr` is not evaluated (`HoldFirst`) |
| `Kernels[]` | `{}` |
| `DistributeDefinitions[s1, ...]` | `{}` (`HoldAll`) |
| `LaunchKernels[...]` | emits `LaunchKernels::nopar` and gives `{}` |

- Trailing options are ignored, because they only control how work is split
  between subkernels. Examples: `DistributedContexts -> ...`,
  `Method -> "CoarsestGrained"`, `Method -> "ItemsPerEvaluation" -> n`.
- The option names `ParallelKernels` and `DistributedContexts` are `System``
  symbols.
- All heads are `Protected`. Implemented in `src/parallel.c`.

**Wave 4 G8.** Only arguments after the positional ones are taken as options: `ParallelMap[f, a -> b]` maps over the rule (`f[a] -> f[b]`).

**Wave 5 G8.** `ParallelEvaluate` takes one or two arguments; more is `ParallelEvaluate::argt`.

## ParallelMap
`ParallelMap[f, expr]` and `ParallelMap[f, expr, levelspec]` evaluate as `Map[f, expr]` and `Map[f, expr, levelspec]`, because Mathilda has no parallel subkernels (see the parallel-computation section above).
- The first two arguments are always positional, so `ParallelMap[f, a -> b]` maps over the rule. Trailing options (`DistributedContexts`, `Method`) are dropped.
- Fewer than two arguments leave the call unevaluated. Attributes: `Protected`.

```mathematica
In[1]:= ParallelMap[f, {{1, 2}, {3, 4}}, {2}]
Out[1]= {{f[1], f[2]}, {f[3], f[4]}}

In[2]:= ParallelMap[f, a -> b]
Out[2]= f[a] -> f[b]

In[3]:= ParallelMap[#^2 &, Range[5], Method -> "CoarsestGrained"]
Out[3]= {1, 4, 9, 16, 25}
```

## Assert
- `Assert[test]` evaluates `test` and, unless it gives `True`, issues `Assert::asrtf`
  ("Assertion test failed.", naming the unevaluated test); `Assert[test, tag]` issues
  `Assert::asrtfl` naming the tag. The result is always `Null`.
- `HoldAll`, `Protected`. The message goes through the message funnel, so `Quiet[...]` and
  `Off[Assert::asrtf]` silence it and `Check[Assert[False], alt]` returns `alt`. Assertions are
  always on (there is no `$AssertFunction`).

## $RecursionLimit, $IterationLimit

- `$RecursionLimit` (default 1024) bounds evaluation depth. Past it the call
  that would recurse comes back in `Hold` with `$RecursionLimit::reclim`.
- While the recursion unwinds, no rule -- DownValue, SubValue or UpValue --
  fires and each of its frames stops after one more step; builtins still run,
  so arithmetic, `Throw`/`Catch` and `Check`'s fallback behave normally. This
  keeps the unwind linear: a memoised `g[n_] := g[n] = g[n-1] + g[n-2]` past
  the limit used to re-descend from every sibling call (~2^depth calls).
- The unwind ends when the recursion's outermost call returns: everything
  evaluated after it in the same statement evaluates normally. With
  `gg[x_] := 1 + gg[x]` and `h = Hold[Sin[1.]]`, `(Quiet[gg[1]]; {ReleaseHold[h],
  h[[1]], Sin[1.]})` is `{0.841471, 0.841471, 0.841471}`, a `FindRoot` released
  from `Hold` after it runs, and every iteration of a `Do` around it is
  evaluated (until v0.7387 the unwind lasted to the end of the statement, and
  these stayed `Sin[1.]`, an unevaluated `FindRoot`, ...).
- The heads that recursed (those whose rules the calls nearest the limit
  fired) stay switched off for the rest of the statement, so neither a later
  call nor the partial result the overflow returned -- whose unfired calls are
  still live -- can go round the recursion again: after `Quiet[gg[1]]`, `gg[2]`
  in the same statement stays `gg[2]`. The next top-level statement starts
  afresh (the limit is hit, and reported, again), and so does a caller that
  contains the overflow (`Check`, which then runs its fallback normally).
  A recursion through builtins only, with no rule near the limit, keeps the
  unwind to the end of the statement.
- The reference instead abandons the whole statement at the limit (version
  14.0 returns `TerminatedEvaluation["RecursionLimit"]` whatever surrounds the
  call, `Quiet`, `Check` and `CheckAbort` included); Mathilda returns the held
  call and goes on.
- `$IterationLimit` (4096) bounds the rewrites of one expression at one level.
  Hitting it emits `$IterationLimit::itlim` through the message funnel (`Quiet`
  silences it, `Check` sees it) and returns the unfinished expression in
  `Hold`, so nothing re-runs it.

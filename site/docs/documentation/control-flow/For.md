# For

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`For[start, test, incr, body]`**

executes start, then repeatedly evaluates body and incr until test fails to give True.

**`For[start, test, incr]`**

runs with an empty body, useful when incr or test carries the side-effect.

**`Break[]`**

inside body exits the loop.

**`Continue[]`**

inside body skips the rest of body and re-evaluates incr then test.

**`Return[v]`**

inside body stops the loop and leaves the enclosing function with v; Return\[v, For\] leaves only the For, which then gives v. Otherwise For returns Null.

<details>
<summary>Notes</summary>

For has attribute HoldAll: start, test, incr, and body are all held unevaluated until For drives them.

</details>

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= For[i=0, i<4, i++, Print[i]] 0 1 2 3
Out[1]= 0
```

### Applications (11)

The loop variable is not local: it keeps the value that ended the loop

```mathematica
In[2]:= s = 0; For[i = 1, i <= 5, i++, s += i]; {s, i}
Out[2]= {15, 6}
```

The first part may hold several statements

```mathematica
In[3]:= For[r = {}; i = 10, i > 0, i -= 3, AppendTo[r, i]]; r
Out[3]= {10, 7, 4, 1}
```

Two variables

```mathematica
In[4]:= For[r = {}; a = 0; b = 5, a < b, a++; b--, AppendTo[r, {a, b}]]; r
Out[4]= {{0, 5}, {1, 4}, {2, 3}}
```

The number of steps of the Collatz iteration from 27

```mathematica
In[5]:= For[n = 27; k = 0, n != 1, k++, n = If[EvenQ[n], n/2, 3 n + 1]]; k
Out[5]= 111
```

Without a body: the first power of 2 that is at least 1000

```mathematica
In[6]:= For[i = 1, 2^i < 1000, i++]; i
Out[6]= 10
```

After Continue the step i++ is still made

```mathematica
In[7]:= r = {}; For[i = 1, i <= 10, i++, If[OddQ[i], Continue[]]; AppendTo[r, i]]; r
Out[7]= {2, 4, 6, 8, 10}
```

```mathematica
In[8]:= For[i = 1, True, i++, If[i^2 > 50, Break[]]]; i
Out[8]= 8
```

Return with the head For gives the loop a value

```mathematica
In[9]:= For[i = 1, i < 100, i++, If[i^2 > 150, Return[i, For]]]
Out[9]= 13
```

```mathematica
In[10]:= firstPrimeAfter[m_] := Module[{k}, For[k = m + 1, True, k++, If[PrimeQ[k], Return[k, Module]]]]; firstPrimeAfter[100]
Out[10]= 101
```

A test that stays undecided is not True, so the body does not run

```mathematica
In[11]:= For[i = 1, i < lim, i++, "never"]; i
Out[11]= 1
```

```mathematica
In[12]:= Attributes[For]
Out[12]= {HoldAll, Protected}
```

## Implementation notes

**Algorithm.** `builtin_for` calls `for_core` with three or four held arguments. It evaluates `start` once and then repeats: evaluate `test` and stop unless the result is exactly `True`; evaluate `body`; evaluate `incr`. Each result is examined by `iter_flow_classify`. A `Break` in any part ends the loop with the value `Null`. A `Continue` in the body goes on with `incr`. `Return[v, For]` is consumed here and supplies the value, while a plain `Return[v]` is passed on to the enclosing definition. `Throw`, `Abort` and `Quit` are passed on as well.

Before the general loop, `numloop_for` tries the loop on machine numbers. It takes loops whose test, step and body are simple numeric updates of variables with machine values, and declines everything else.

**Data structures.** None of its own. The variables are those of the session, and no value is saved or restored.

**Complexity / limits.** One evaluation of the test, the body and the step per pass. There is no limit on the number of passes; `TimeConstrained` can stop a loop that does not end. Attributes: `HoldAll`, `Protected`.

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

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [True](../../control-flow/True/), [Null](../../control-flow/Null/), [HoldAll](../../expression-information/HoldAll/), [Throw](../../control-flow/Throw/), [Return](../../control-flow/Return/), [Do](../../control-flow/Do/), [Table](../../lists-and-iteration/Table/), [Sum](../../calculus/Sum/)

- Source: [`src/iter.c`](https://github.com/stblake/mathilda/blob/main/src/iter.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_autocompile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_autocompile.c)
- Tests: [`tests/test_compile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile.c)

## Notes & additional examples

### Notes

- `For[start, test, incr, body]` evaluates `start` once. Then, as long as `test` gives `True`, it evaluates `body` and after it `incr`. The test comes first, so the body may not run at all.
- The value is `Null`. A plain `Return[v]` in the body is passed on to the function that contains the loop; `Return[v, For]` ends only the loop.
- Variables used in the loop are ordinary variables. Put the loop into a `Module` to keep them local, or use `Do`.
- The parts are separated by commas and the statements inside one part by semicolons.
- Attributes: `HoldAll`, `Protected`.

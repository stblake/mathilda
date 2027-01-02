# Quit

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Quit[]`**

terminates the Mathilda session, running $Epilog first. Quit\[n\] terminates with process exit status n. Works at the REPL, in -file scripts and inside files read with Get.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

```mathematica
In[1]:= Attributes[Quit]
Out[1]= {Protected}
```

A conditional quit, held so it does not run

```mathematica
In[2]:= Hold[If[done, Quit[]]] // FullForm
Out[2]= Hold[If[done, Quit[]]]
```

```mathematica
In[3]:= Head[Unevaluated[Quit[]]]
Out[3]= Quit
```

The status form takes a machine integer

```mathematica
In[4]:= MatchQ[Hold[Quit[2]], Hold[Quit[_Integer]]]
Out[4]= True
```

```mathematica
In[5]:= Context[Quit]
Out[5]= "System`"
```

## Options & behaviour

**Wave 4 G8.** A rejected `Quit["a"]` (Quit::intm) is an inert expression: it does not stop a CompoundExpression or a loop.

**Wave 5 G8.** More than one argument is `Quit::argt` / `Exit::argt` and does not quit. `Exit[x]` with a non-integer `x` is `Exit::intm` and stays `Exit[x]` (it used to be rewritten to `Quit[x]` first).

## Algorithm

quit.c - Quit[] / Quit[n] and Exit[] / Exit[n].

See quit.h for the design: the head stays inert (it is the sentinel the control-flow constructs already stop at) and evaluation records a quit

```text
request that the top-level drivers act on.  Quit[n] with a machine
```

integer sets the process exit status; any other argument emits Quit::intm

```text
and does not quit.  Exit is a synonym, rewritten to Quit so the sentinel
```

sites only ever have to recognise one head.

## Implementation notes

**Algorithm.** `builtin_quit` records a quit request and always returns `NULL`, so `Quit[...]` stays unevaluated and acts as a control-flow sentinel: `CompoundExpression`, the loops and the other constructs that stop at `Abort[]` stop at it too, and nothing after it in the current input runs. `Quit[]` sets status 0, and `Quit[n]` with a machine integer sets status `n`. Any other single argument emits `Quit::intm` and records nothing. The top-level drivers in `src/repl.c` poll `mth_quit_requested()` after each evaluation, run `$Epilog`, and exit with `mth_quit_status()`. A `Get`'d file that quits ends the outer script as well.

**Data structures.** Two globals in `src/quit.c`: the request flag and the exit status.

**Complexity / limits.** O(1). The NDJSON pipe (notebook) mode ignores the request, so a cell cannot kill its kernel. A bare `Quit` symbol does nothing. More than one argument is `Quit::argt` and does not quit. `Protected`.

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

**Attributes:** `Protected`.

## References

**See also:** [Exit](../../control-flow/Exit/), [$Epilog](../../control-flow/$Epilog/), [Get](../../file-io/Get/), [CompoundExpression](../../assignment-and-rules/CompoundExpression/), [Do](../../control-flow/Do/), [While](../../control-flow/While/), [FixedPoint](../../functional-programming/FixedPoint/), [Protected](../../expression-information/Protected/)

- Source: [`src/quit.c`](https://github.com/stblake/mathilda/blob/main/src/quit.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_dialog.c`](https://github.com/stblake/mathilda/blob/main/tests/test_dialog.c)
- Tests: [`tests/test_repl_hooks.c`](https://github.com/stblake/mathilda/blob/main/tests/test_repl_hooks.c)

## Notes & additional examples

### Notes

- `Quit[]` ends the session with exit status 0, running `$Epilog` first. `Quit[n]` exits with status `n`, a machine integer. It works wherever it is evaluated: at the REPL (including inside `If`), in a `-file` script, and inside a file read with `Get`, where it ends the outer script too.
- `Quit[...]` stays unevaluated, so `CompoundExpression` and the loops stop at it as they stop at `Abort[]`. Nothing after it in the current input runs.
- A non-integer argument is `Quit::intm`, and more than one argument is `Quit::argt`; neither quits. A bare `Quit` symbol does nothing.
- The notebook pipe protocol ignores the request, so a cell cannot end its kernel. For the same reason, these examples only hold the expression.
- Attributes: `Protected`. See also: `Exit`, `$Epilog`, `Abort`.

# Exit

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Exit[]`**

terminates the Mathilda session; Exit\[n\] terminates with exit status n. A synonym for Quit.

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (4)

```mathematica
In[1]:= Attributes[Exit]
Out[1]= {Protected}
```

Exit with status 3, held so it does not run

```mathematica
In[2]:= Hold[Exit[3]] // FullForm
Out[2]= Hold[Exit[3]]
```

```mathematica
In[3]:= Head[Unevaluated[Exit[]]]
Out[3]= Exit
```

A valid Exit call is rewritten to this Quit call when evaluated

```mathematica
In[4]:= Hold[Exit[3]] /. Exit -> Quit
Out[4]= Hold[Quit[3]]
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

**Algorithm.** `builtin_exit` validates its argument first: a single non-integer argument emits `Exit::intm` and leaves `Exit[x]` unevaluated, so the message names `Exit`. Otherwise it moves its arguments into a new `Quit[...]` node, which `builtin_quit` then turns into the quit request. The control-flow sites therefore only need to recognise one sentinel head. `Exit[]` ends the session with status 0, and `Exit[n]` with status `n`.

**Data structures.** None of its own: the arguments are moved into the `Quit` node, and the request lives in `src/quit.c`'s globals.

**Complexity / limits.** O(1). It shares all of `Quit`'s behaviour, including `$Epilog`, ending a `-file` script or a `Get`'d file, and being ignored in pipe mode. More than one argument is `Exit::argt`. `Protected`.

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

**See also:** [Quit](../../control-flow/Quit/), [$Epilog](../../control-flow/$Epilog/), [Get](../../file-io/Get/), [CompoundExpression](../../assignment-and-rules/CompoundExpression/), [Do](../../control-flow/Do/), [While](../../control-flow/While/), [FixedPoint](../../functional-programming/FixedPoint/)

- Source: [`src/quit.c`](https://github.com/stblake/mathilda/blob/main/src/quit.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_repl_hooks.c`](https://github.com/stblake/mathilda/blob/main/tests/test_repl_hooks.c)

## Notes & additional examples

### Notes

- `Exit[]` and `Exit[n]` are synonyms for `Quit[]` and `Quit[n]`: they end the session (status `n`, default 0) after running `$Epilog`. Evaluation rewrites a valid `Exit` call to `Quit`, which carries out the request.
- A non-integer argument emits `Exit::intm` and leaves `Exit[x]` unevaluated. More than one argument is `Exit::argt`. Neither ends the session.
- The notebook pipe protocol ignores the request, so these examples only hold the expression.
- Attributes: `Protected`. See also: `Quit`, `$Epilog`.

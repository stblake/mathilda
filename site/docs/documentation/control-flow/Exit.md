# Exit

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Exit[]`**

terminates the Mathilda session; Exit\[n\] terminates with exit status n. A synonym for Quit.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

A valid call ends the session, so here it is only shown held

```mathematica
In[1]:= Hold[Exit[3]]
Out[1]= Hold[Exit[3]]
```

When evaluated, a valid call becomes this call of Quit

```mathematica
In[2]:= Hold[Exit[]] /. Exit -> Quit
Out[2]= Hold[Quit[]]
```

The status must be an integer; otherwise Exit::intm is issued and the session goes on

```mathematica
In[3]:= Quiet[Exit["a"]]
Out[3]= Exit["a"]
```

```mathematica
In[4]:= Quiet[Check[Exit[2.5], "not an integer"]]
Out[4]= "not an integer"

In[5]:= Quiet[Check[Exit[1, 2], "too many arguments"]]
Out[5]= "too many arguments"
```

A script usually reports 0 for success and 1 for failure

```mathematica
In[6]:= finish[errors_] := Hold[Exit[n]] /. n -> Min[errors, 1]; {finish[0], finish[7]}
Out[6]= {Hold[Exit[0]], Hold[Exit[1]]}
```

HoldPattern keeps the Exit in the pattern from being evaluated

```mathematica
In[7]:= Cases[Hold[If[bad, Exit[1]]; Exit[0]], HoldPattern[Exit[n_]] :> n, Infinity]
Out[7]= {1, 0}
```

The argument is evaluated, so Exit[1 - 1] has the status 0

```mathematica
In[8]:= Attributes[Exit]
Out[8]= {Protected}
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

**See also:** [Quit](../../control-flow/Quit/), [$Epilog](../../control-flow/$Epilog/), [Get](../../file-io/Get/), [CompoundExpression](../../assignment-and-rules/CompoundExpression/), [Do](../../control-flow/Do/), [While](../../control-flow/While/), [FixedPoint](../../functional-programming/FixedPoint/), [Protected](../../expression-information/Protected/)

- Source: [`src/quit.c`](https://github.com/stblake/mathilda/blob/main/src/quit.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_repl_hooks.c`](https://github.com/stblake/mathilda/blob/main/tests/test_repl_hooks.c)

## Notes & additional examples

### Notes

- `Exit[]` ends the session with status 0 and `Exit[n]` with the status `n`. It does the same as `Quit`. The value of `$Epilog`, if there is one, is evaluated first.
- In a script run with `-file`, and in a file read with `Get`, nothing after the `Exit` is evaluated.
- An argument that is not an integer issues `Exit::intm`, and more than one argument issues `Exit::argt`. In both cases the call stays unevaluated and the session continues.
- The pipe protocol used by notebooks ignores the request.
- Attributes: `Protected`.

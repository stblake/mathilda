# WhenEvent

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`WhenEvent[event, action]`**

given among the equations of NDSolve, runs action whenever event occurs during the integration.  event is lhs == rhs (a zero crossing in either direction), an inequality (fires when it becomes True), any other condition (fires when it becomes True), or a list of events. The event time is located to the integrator's accuracy.  action is "StopIntegration" (the solution's domain ends at the event), "RemoveEvent", a state reset u'\[t\] -\> expr or a list of resets (integration restarts from the event with the new state), any expression (evaluated at the event with t and the state bound, e.g. Sow\[t\]), or a list of actions.  WhenEvent holds its arguments.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= NDSolveValue[{y'[t] == y[t], y[0] == 1, WhenEvent[y[t] == 2, "StopIntegration"]}, y["Domain"], {t, 0, 5}]
Out[1]= {{0.0, 0.693147}}

In[2]:= Round[Reap[NDSolve[{y''[t] == -9.8, y[0] == 1, y'[0] == 0, WhenEvent[y[t] == 0, {y'[t] -> -0.9 y'[t], Sow[t]}]}, y, {t, 0, 2}]][[2, 1]], 0.0001]
Out[2]= {0.4518, 1.2649, 1.9968}

In[3]:= Round[Reap[NDSolve[{y'[t] == 1, y[0] == 0, WhenEvent[Mod[t, 1] == 1/2, Sow[t]]}, y, {t, 0, 3}]][[2, 1]], 0.0001]
Out[3]= {0.5, 1.5, 2.5}
```

### Applications (7)

Stop when y reaches 2, at t = Log[2]

```mathematica
In[4]:= NDSolveValue[{y'[t] == y[t], y[0] == 1, WhenEvent[y[t] == 2, "StopIntegration"]}, y["Domain"], {t, 0, 5}]
Out[4]= {{0.0, 0.693147}}
```

Record the zeros of Cos[t]: Pi/2, 3 Pi/2, 5 Pi/2

```mathematica
In[5]:= Round[Reap[NDSolve[{y''[t] == -y[t], y[0] == 1, y'[0] == 0, WhenEvent[y[t] == 0, Sow[t]]}, y, {t, 0, 10}]][[2, 1]], 0.0001]
Out[5]= {1.5708, 4.7124, 7.854}
```

A bouncing ball: reset the velocity and record each impact

```mathematica
In[6]:= Round[Reap[NDSolve[{y''[t] == -9.8, y[0] == 1, y'[0] == 0, WhenEvent[y[t] == 0, {y'[t] -> -0.9 y'[t], Sow[t]}]}, y, {t, 0, 2}]][[2, 1]], 0.0001]
Out[6]= {0.4518, 1.2649, 1.9968}
```

Reset the state at a fixed time

```mathematica
In[7]:= c = NDSolveValue[{y'[t] == 1 - y[t], y[0] == 0, WhenEvent[t == 1, y[t] -> 0]}, y, {t, 0, 2}];
```

The solution restarts from 0 at t = 1

```mathematica
In[8]:= Round[{c[0.99], c[1.01], c[2]}, 0.0001]
Out[8]= {0.6284, 0.01, 0.6321}
```

A periodic event fires only at the half-integers, not at the wrap of Mod

```mathematica
In[9]:= Round[Reap[NDSolve[{y'[t] == 1, y[0] == 0, WhenEvent[Mod[t, 1] == 1/2, Sow[t]]}, y, {t, 0, 3}]][[2, 1]], 0.0001]
Out[9]= {0.5, 1.5, 2.5}
```

The "RemoveEvent" action makes it fire once

```mathematica
In[10]:= Round[Reap[NDSolve[{y''[t] == -y[t], y[0] == 1, y'[0] == 0, WhenEvent[y[t] == 0, {Sow[t], "RemoveEvent"}]}, y, {t, 0, 10}]][[2, 1]], 0.0001]
Out[10]= {1.5708}
```

## Implementation notes

**Algorithm.** `WhenEvent[event, action]` is inert, with attributes `HoldAll` and `Protected`. `NDSolve` recognises it among the equations (`nd_is_when_event`), and `nd_events_build` compiles each one into an `NdEvent`. An event comes in one of three kinds:
- **`EVK_ZERO`.** For `lhs == rhs`, the event function `g = lhs - rhs` is watched for a sign change in either direction. A periodic `Mod[u, p] == c` is rewritten by `ev_periodic_g` so that the wrap-around jump does not count as a crossing.
- **`EVK_RISE`.** An inequality fires when it becomes true.
- **`EVK_BOOL`.** Any other condition fires when it becomes `True`, located by bisection.

After every accepted step, `nd_events_locate` evaluates the event functions at the new node. When one has changed, `ev_solve` locates the event time with a safeguarded Illinois (regula falsi) iteration. The state at interior times comes from the integrator itself: a one-step re-integration, a Taylor series, a BDF corrector polynomial or a Hermite cubic, depending on the method. So the event time is as accurate as the solution. `ev_run_actions` then applies the actions:
- `"StopIntegration"` truncates the domain.
- `"RemoveEvent"` disarms the event.
- A state reset `u'[t] -> expr` restarts the integration. Every right-hand side sees the pre-event state, and the jump is recorded as a repeated abscissa.
- Any other expression is evaluated with `t` and the state bound.

MPFR twins (`nd_events_locate_mp`) handle `WorkingPrecision` solves.

**Data structures.** An `NdEvents` array of `NdEvent` records. Each record holds the kind, the event function `g` in the reduced state, the reset indices and right-hand sides, the held actions, the node value from the previous step, and an optional autocompiled `g` (machine or MPFR).

**Complexity / limits.** One evaluation of `g` per accepted step, plus a few per located event. The machine `g` is compiled when it lies in the compilable subset. Events are not supported in PDEs, boundary-value problems (`NDSolve::bvev`) or complex-valued ODEs (`NDSolve::cev`). An event that holds at the initial point does not fire there. A condition that is not numeric at the start raises `NDSolve::evnum`.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [HoldAll](../../expression-information/HoldAll/), [Protected](../../expression-information/Protected/), [NDSolve](../../numerical-calculus/NDSolve/), [NDSolveValue](../../numerical-calculus/NDSolveValue/), [True](../../control-flow/True/)

- Source: [`src/numerical_calculus/ndsolve_events.c`](https://github.com/stblake/mathilda/blob/main/src/numerical_calculus/ndsolve_events.c)
- Specification: [`docs/spec/builtins/numerical-calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/numerical-calculus.md)
- Tests: [`tests/test_audit_numerical_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_numerical_calculus.c)
- Tests: [`tests/test_ndsolve.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ndsolve.c)
- Tests: [`tests/test_ndsolve_core.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ndsolve_core.c)
- Tests: [`tests/test_ndsolve_discont.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ndsolve_discont.c)

## Notes & additional examples

### Notes

- `lhs == rhs` fires on a zero crossing in either direction, an inequality fires when it
  becomes true, and any other condition fires when it becomes `True`. An event that holds at
  the initial point does not fire there.
- The actions are `"StopIntegration"`, `"RemoveEvent"`, state resets `u[t] -> expr` (or a list
  of them), and any other expression evaluated at the event. A list runs several.
- The event time is located to the integrator's own accuracy, including at `WorkingPrecision`.
- Attributes: `HoldAll`, `Protected`. Events are not supported in PDEs, boundary-value
  problems or complex-valued ODEs.
- See also: `NDSolve`, `NDSolveValue`, `Reap`.

---
source:
  - src/numerical_calculus/ndsolve_events.c
  - src/numerical_calculus/ndsolve.c
---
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

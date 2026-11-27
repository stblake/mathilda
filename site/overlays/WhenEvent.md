### Worked examples

```mathematica
In[1]:= NDSolveValue[{y'[t] == y[t], y[0] == 1, WhenEvent[y[t] == 2, "StopIntegration"]}, y["Domain"], {t, 0, 5}]  (* stop when y reaches 2, at t = Log[2] *)
```

```mathematica
In[1]:= Round[Reap[NDSolve[{y''[t] == -y[t], y[0] == 1, y'[0] == 0, WhenEvent[y[t] == 0, Sow[t]]}, y, {t, 0, 10}]][[2, 1]], 0.0001]  (* record the zeros of Cos[t]: Pi/2, 3 Pi/2, 5 Pi/2 *)
```

```mathematica
In[1]:= Round[Reap[NDSolve[{y''[t] == -9.8, y[0] == 1, y'[0] == 0, WhenEvent[y[t] == 0, {y'[t] -> -0.9 y'[t], Sow[t]}]}, y, {t, 0, 2}]][[2, 1]], 0.0001]  (* a bouncing ball: reset the velocity and record each impact *)
```

```mathematica
In[1]:= c = NDSolveValue[{y'[t] == 1 - y[t], y[0] == 0, WhenEvent[t == 1, y[t] -> 0]}, y, {t, 0, 2}];  (* reset the state at a fixed time *)
```

```mathematica
In[1]:= Round[{c[0.99], c[1.01], c[2]}, 0.0001]  (* the solution restarts from 0 at t = 1 *)
```

```mathematica
In[1]:= Round[Reap[NDSolve[{y'[t] == 1, y[0] == 0, WhenEvent[Mod[t, 1] == 1/2, Sow[t]]}, y, {t, 0, 3}]][[2, 1]], 0.0001]  (* a periodic event fires only at the half-integers, not at the wrap of Mod *)
```

```mathematica
In[1]:= Round[Reap[NDSolve[{y''[t] == -y[t], y[0] == 1, y'[0] == 0, WhenEvent[y[t] == 0, {Sow[t], "RemoveEvent"}]}, y, {t, 0, 10}]][[2, 1]], 0.0001]  (* the "RemoveEvent" action makes it fire once *)
```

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

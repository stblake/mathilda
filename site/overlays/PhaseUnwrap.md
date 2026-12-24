### Worked examples

```mathematica
In[1]:= w = Mod[N[Range[0, 7]], 2 Pi, -Pi]; Round[w, 0.0001]  (* a linear phase wrapped into [-Pi, Pi) *)
```

```mathematica
In[1]:= Round[PhaseUnwrap[w], 0.0001]  (* unwrapping restores the straight line *)
```

```mathematica
In[1]:= PhaseUnwrap[{0., 3., 6., 9.}]  (* steps smaller than Pi are left alone *)
```

```mathematica
In[1]:= Round[PhaseUnwrap[{0., 4., 8.}], 0.0001]  (* a step of 4 exceeds Pi, so it is corrected by -2 Pi *)
```

```mathematica
In[1]:= PhaseUnwrap[{0., 4., 8.}, 5]  (* a jump tolerance of 5 accepts the same steps *)
```

```mathematica
In[1]:= PhaseUnwrap[{0., 170., 340., 150.}, Period -> 360]  (* phases in degrees *)
```

```mathematica
In[1]:= Round[PhaseUnwrap[Transpose[{{0., 3., -0.28}, {0., -3., 0.28}}]], 0.0001]  (* a matrix is time x channels: each column is unwrapped *)
```

```mathematica
In[1]:= Round[Take[PhaseUnwrap[Arg[AnalyticSignal[N[Cos[2 Pi 2 Range[0, 15]/16]]]]], 6], 0.0001]  (* the instantaneous phase of an analytic signal *)
```

```mathematica
In[1]:= cpu = Compile[{{v, _Real, 1}}, PhaseUnwrap[v]]; Round[cpu[w], 0.0001]  (* the head lowers inside Compile *)
```

### Notes

- This is `numpy.unwrap` and MATLAB's `unwrap`. Wherever consecutive values differ by more
  than the tolerance (default half the period), a multiple of the period is added so that the
  step falls in `[-period/2, period/2)`. The correction uses numpy's floor-mod, so a jump of
  exactly half a period resolves as numpy's does.
- `PhaseUnwrap[p, tol]` sets the jump tolerance. A value below half the period is raised to
  it, which is numpy's rule. `Period` defaults to `2 Pi`.
- The first sample is kept; corrections accumulate along the time level. Real data, machine
  precision; exact input is numericalised.
- Surfaces: plain, packed and `NDArray` input; `PhaseUnwrap[v]` and `[v, tol]` compile.

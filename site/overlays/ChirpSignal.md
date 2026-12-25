### Worked examples

```mathematica
In[1]:= ChirpSignal[{0., 0.1, 0.2, 0.3, 0.4}, {1, 1, 3}]  (* a linear sweep from 1 Hz at t = 0 to 3 Hz at t = 1 *)
```

```mathematica
In[1]:= ChirpSignal[{0., 0.1, 0.2, 0.3, 0.4}, {1, 1, 3}, "Quadratic"]  (* a quadratic sweep with its vertex at t = 0 *)
```

```mathematica
In[1]:= ChirpSignal[{0., 0.1, 0.2, 0.3, 0.4}, {1, 1, 3}, "Quadratic", VertexZero -> False]  (* the vertex moved to t = t1 *)
```

```mathematica
In[1]:= ChirpSignal[{0., 0.1, 0.2, 0.3, 0.4}, {1, 1, 3}, "Logarithmic"]  (* an exponential (geometric) frequency sweep *)
```

```mathematica
In[1]:= ChirpSignal[{0., 0.1, 0.2, 0.3, 0.4}, {1, 1, 3}, "Hyperbolic"]  (* a hyperbolic sweep: the period changes linearly *)
```

```mathematica
In[1]:= ChirpSignal[0.1, {1, 1, 3}, Phase -> -Pi/2]  (* the phase option is in radians: -Pi/2 turns the cosine into a sine *)
```

```mathematica
In[1]:= t = Range[0., 1., 1/1000];  (* one second sampled at 1 kHz *)
```

```mathematica
In[1]:= Count[Differences[Sign[ChirpSignal[t, {10, 1, 100}]]], Except[0]]  (* a 10 to 100 Hz linear sweep averages 55 Hz, so about 110 zero crossings *)
```

```mathematica
In[1]:= ChirpSignal[NDArray[{0., 0.2, 0.4}], {2, 1, 4}]  (* an NDArray of times stays an NDArray *)
```

```mathematica
In[1]:= Compile[{{v, _Real, 1}}, ChirpSignal[v, {1, 1, 3}]][{0., 0.1}]  (* a time vector compiles with the sweep as a literal *)
```

### Notes

- `ChirpSignal[t, {f0, t1, f1}]` is `Cos[phase[t]]` for a sweep whose instantaneous frequency is `f0` at `t = 0` and `f1` at `t = t1` (frequencies in cycles per unit time). The sweeps are `"Linear"` (default), `"Quadratic"`, `"Logarithmic"` and `"Hyperbolic"`, with scipy's phase formulas.
- This is `scipy.signal.chirp(t, f0, t1, f1, method)` and MATLAB `chirp`. `Phase -> phi` is in **radians**; scipy's and MATLAB's `phi` is in degrees. `VertexZero -> True` (the default) puts the quadratic's vertex at `t = 0`, as scipy's `vertex_zero`.
- `t1` must be positive; the logarithmic sweep needs `f0` and `f1` nonzero and of one sign, the hyperbolic one both nonzero (messages `ChirpSignal::spec`, `ChirpSignal::freq`).
- Machine precision; exact input is numericalised. A packed list or `NDArray` of times is processed in one pass and keeps its form. `Compile[]` lowers a time-vector argument (the sweep, method and options as literals) and a scalar `t`, with the same values bit for bit.

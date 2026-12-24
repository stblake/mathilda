### Worked examples

```mathematica
In[1]:= TransferFunctionPoles[TransferFunctionModel[(s + 2)/(s^2 + 3 s + 1), s]]  (* an exact model has exact poles, from Solve *)
```

```mathematica
In[1]:= TransferFunctionPoles[TransferFunctionModel[(1. s + 2.)/(s^2 + 3. s + 1.), s]]  (* the same model with machine coefficients is rooted numerically, in C *)
```

```mathematica
In[1]:= TransferFunctionPoles[TransferFunctionModel[{{1/(s + 1), 1/(s^2 + 4)}}, s]]  (* one root list per entry of the transfer-function matrix *)
```

```mathematica
In[1]:= TransferFunctionPoles[TransferFunctionModel[1/(s^2 + a s + 1), s]]  (* symbolic coefficients give symbolic poles *)
```

```mathematica
In[1]:= TransferFunctionPoles[ButterworthFilterModel[{3, 2.}, s]]  (* a Butterworth design's poles lie on the circle of radius wc *)
```

```mathematica
In[1]:= Abs[TransferFunctionPoles[ToDiscreteTimeModel[ButterworthFilterModel[4, s], 0.5, z]]]  (* the bilinear transform maps the left half-plane inside the unit circle *)
```

```mathematica
In[1]:= TransferFunctionPoles[TransferFunctionModel[{{{{-1}}}, {{{-2, -3}}}, {{4}}}, s, "ZeroPoleGain"]]  (* a zero-pole-gain model *)
```

```mathematica
In[1]:= TransferFunctionPoles[StateSpaceModel[{{{0, 1}, {-2, -3}}, {{0}, {1}}, {{1, 0}}}]]  (* a state-space model's poles are the eigenvalues of its a matrix *)
```

### Notes

- The result is a matrix of root lists, `{{{p1, p2, ...}}}` for a SISO model,
  with multiplicity: a repeated pole appears once per order.
- Exact and symbolic models are solved by `Solve` on each entry's denominator
  (after `Together`), so answers are radicals or `Root` objects. A SISO
  transfer function with machine coefficients is rooted factor by factor in C:
  linear and quadratic factors in closed form, higher degrees by companion-matrix
  eigenvalues, so a repeated or clustered pole keeps its accuracy.
- scipy counterparts: `tf2zpk` / `lti(...).poles`; MATLAB `pole`.

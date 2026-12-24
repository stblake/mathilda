### Worked examples

```mathematica
In[1]:= KaiserWindow[{-0.5, -0.25, 0., 0.25, 0.5}]  (* with the default a = 3 the ends sit at 1/BesselI[0, 3] *)
```

```mathematica
In[1]:= KaiserWindow[1/4]  (* exact input keeps the Bessel functions *)
```

```mathematica
In[1]:= N[KaiserWindow[1/4, 8], 20]  (* numericalising reaches any precision *)
```

```mathematica
In[1]:= KaiserWindow[{-0.5, -0.25, 0., 0.25, 0.5}, 8.6]  (* a larger a narrows the window and lowers the sidelobes *)
```

```mathematica
In[1]:= KaiserWindow[Range[-0.5, 0.5, 0.125], 0]  (* the parameter 0 gives the rectangular window *)
```

```mathematica
In[1]:= {n, b} = KaiserWindowParameters[60, 0.1]  (* the taps and shape for 60 dB of attenuation *)
```

```mathematica
In[1]:= Take[WindowSequence[{KaiserWindow, b}, n], 3]  (* the head sampled with that shape matches scipy's kaiser(n, beta) *)
```

```mathematica
In[1]:= KaiserWindow[NDArray[{-0.5, 0., 0.25}], 5.]  (* an NDArray of points with a machine parameter *)
```

```mathematica
In[1]:= CompileDiagnostics[{{v, _Real, 1}, {a, _Real}}, KaiserWindow[v, a]]  (* the two-argument array form compiles *)
```

### Notes

- `KaiserWindow[x, a]` is `BesselI[0, a Sqrt[1 - 4 x^2]]/BesselI[0, a]` on `|x| <= 1/2`, `0` outside, with default `a = 3`. `a` is scipy's and MATLAB's `beta`; `a >= 0` is required, otherwise the call stays unevaluated.
- `WindowSequence[{KaiserWindow, b}, n]` equals `scipy.signal.windows.kaiser(n, b)`, MATLAB `kaiser(n, b)` and `WindowSequence[{"Kaiser", b}, n]`. `KaiserWindowParameters` gives `b` and `n` for a target attenuation.
- Machine evaluation uses the shared machine `I0` kernel; exact arguments keep the closed form in `BesselI`, and `N` evaluates it at any precision.
- Scalar, packed, `NDArray` and `Compile[]` share one helper. `KaiserBesselWindow` is a cosine-sum approximation, not this window.

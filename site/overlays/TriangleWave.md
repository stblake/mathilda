### Worked examples

```mathematica
In[1]:= TriangleWave[{0., 0.125, 0.25, 0.5, 0.75, 1.}]  (* 0, 1, 0, -1 at the quarter periods, linear in between *)
```

```mathematica
In[1]:= TriangleWave[1/8]  (* an exact argument *)
```

```mathematica
In[1]:= TriangleWave[-0.125]  (* the wave is odd about 0 *)
```

```mathematica
In[1]:= TriangleWave[{0, 10}, {0., 0.25, 0.5, 0.75}]  (* rescaled to range from 0 to 10, centred on 5 *)
```

```mathematica
In[1]:= TriangleWave[{0, 10}, 1/8]  (* exact levels and argument *)
```

```mathematica
In[1]:= t = Range[0., 2., 1/64];  (* two periods of sample times *)
```

```mathematica
In[1]:= Max[Abs[TriangleWave[t] - (1 - 4 Abs[SawtoothWave[t + 0.25] - 0.5])]]  (* the triangle is a folded sawtooth shifted by a quarter period *)
```

```mathematica
In[1]:= Mean[TriangleWave[Range[0., 0.99, 0.01]]^2]  (* the mean square over a period is close to 1/3 *)
```

```mathematica
In[1]:= TriangleWave[NDArray[{0.1, 0.6}]]  (* an NDArray stays an NDArray *)
```

### Notes

- `TriangleWave[x]` has period 1 and passes through `0, 1, 0, -1` at `x = 0, 1/4, 1/2, 3/4`, linear between them. `TriangleWave[{min, max}, x]` is `(min + max)/2 + (max - min)/2 TriangleWave[x]`.
- The phase is that of a sine: it starts at `0` and rises. scipy's `signal.sawtooth(2 Pi x, width=0.5)` is a triangle with a different phase (it starts at `-1`).
- Exact arguments give exact answers; machine arguments, packed lists and `NDArray` use one C helper shared by the scalar and array `Compile[]` forms. Symbolic and complex arguments stay unevaluated. Not `Listable`.

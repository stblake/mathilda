### Worked examples

```mathematica
In[1]:= SawtoothWave[{0., 0.25, 0.5, 0.75, 1.}]  (* it rises from 0 toward 1 and resets at every integer *)
```

```mathematica
In[1]:= SawtoothWave[7/4]  (* an exact argument gives an exact fractional part *)
```

```mathematica
In[1]:= SawtoothWave[-0.25]  (* negative arguments wrap: x - Floor[x] *)
```

```mathematica
In[1]:= SawtoothWave[{-1, 1}, {0., 0.25, 0.5, 0.75}]  (* rescaled to rise from -1 to 1 *)
```

```mathematica
In[1]:= SawtoothWave[{-1, 1}, 1/4]  (* exact levels and an exact argument give an exact value *)
```

```mathematica
In[1]:= SawtoothWave[N[7/10, 30]]  (* a 30-digit argument keeps its precision *)
```

```mathematica
In[1]:= SawtoothWave[NDArray[{0.1, 1.6, -0.3}]]  (* an NDArray stays an NDArray *)
```

```mathematica
In[1]:= SawtoothWave[3 Range[0., 1., 0.125]]  (* three periods over the unit interval *)
```

```mathematica
In[1]:= CompileDiagnostics[{{x, _Real}}, SawtoothWave[x]]  (* the scalar form compiles *)
```

### Notes

- `SawtoothWave[x]` is `x - Floor[x]`: period 1, rising from `0` (included) toward `1` (excluded). `SawtoothWave[{min, max}, x]` is `min + (max - min) SawtoothWave[x]`.
- scipy's `signal.sawtooth(2 Pi x)` and MATLAB `sawtooth` rise from `-1` to `1` over a period of `2 Pi`; that is `SawtoothWave[{-1, 1}, t/(2 Pi)]`.
- Exact arguments give exact answers; an arbitrary-precision argument keeps its precision; machine arguments, packed lists and `NDArray` buffers use one C helper, which the scalar and array `Compile[]` forms share. Symbolic and complex arguments stay unevaluated.
- Not `Listable`: a list of points maps explicitly.

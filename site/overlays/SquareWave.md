### Worked examples

```mathematica
In[1]:= SquareWave[{0., 0.25, 0.5, 0.75, 1.}]  (* +1 on the first half period, -1 on the second, as exact integers even for machine input *)
```

```mathematica
In[1]:= SquareWave[7/4]  (* an exact argument *)
```

```mathematica
In[1]:= SquareWave[-0.25]  (* negative arguments wrap with period 1 *)
```

```mathematica
In[1]:= SquareWave[{2, 5}, {0.1, 0.6}]  (* two levels: the second on the first half period, the first on the second half *)
```

```mathematica
In[1]:= SquareWave[{0, 1}, Range[0., 0.875, 0.125]]  (* a 0/1 pulse train with 50% duty cycle *)
```

```mathematica
In[1]:= SquareWave[NDArray[{0.1, 0.6, 1.2}]]  (* an NDArray answers an int64 NDArray *)
```

```mathematica
In[1]:= Total[SquareWave[Range[0, 0.99, 0.01]]]  (* one period of samples sums to 0 *)
```

```mathematica
In[1]:= Compile[{{v, _Real, 1}}, SquareWave[v]][{0.1, 0.6}]  (* compiled over an array *)
```

### Notes

- `SquareWave[x]` is `1` for `0 <= FractionalPart[x] < 1/2` and `-1` for `1/2 <= FractionalPart[x] < 1` (with `x - Floor[x]` as the fractional part, so negative `x` wraps): period 1, value `1` at `x = 0`.
- `SquareWave[{y1, y2}, x]` gives `y2` on the first half period and `y1` on the second. The level is picked, not computed, so exact levels stay exact over a machine time vector.
- The result is an exact Integer even for a machine `x`; over a packed list or `NDArray` it is an int64 array. scipy's `signal.square(2 Pi x)` and MATLAB `square` are the same wave with period `2 Pi` and machine-real values.
- Not `Listable` (a two-element list as the first argument would be ambiguous); a list of points maps, and a packed or `NDArray` buffer runs the machine helper in one pass. The scalar and array forms compile. Symbolic and complex arguments stay unevaluated.

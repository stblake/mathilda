### Worked examples

```mathematica
In[1]:= TukeyWindow[{-0.5, -0.4, -0.25, 0., 0.25, 0.5}]  (* the default a = 2/3 is flat for |x| <= 1/6 and tapers with a cosine beyond *)
```

```mathematica
In[1]:= TukeyWindow[1/4]  (* an exact point on the taper *)
```

```mathematica
In[1]:= TukeyWindow[{-0.5, -0.4, -0.25, 0., 0.25, 0.5}, 0.5]  (* the parameter 1/2 tapers only the outer quarter on each side *)
```

```mathematica
In[1]:= Table[TukeyWindow[0.375, a], {a, {0, 0.25, 0.5, 0.75, 1}}]  (* the parameter runs from the rectangular window at 0 to the Hann window at 1 *)
```

```mathematica
In[1]:= TukeyWindow[Range[-0.5, 0.5, 0.125], 1] == HannWindow[Range[-0.5, 0.5, 0.125]]  (* the a = 1 limit is exactly Hann *)
```

```mathematica
In[1]:= WindowSequence[{TukeyWindow, 0.5}, 9]  (* the parameter form inside WindowSequence *)
```

```mathematica
In[1]:= Max[Abs[WindowSequence[{TukeyWindow, 0.3}, 64] - WindowSequence[{"Tukey", 0.3}, 64]]]  (* the head agrees with scipy's tukey to roundoff *)
```

```mathematica
In[1]:= TukeyWindow[NDArray[{0.1, 0.3, 0.45}], 0.5]  (* an NDArray of points with a machine parameter *)
```

```mathematica
In[1]:= Compile[{{v, _Real, 1}, {a, _Real}}, TukeyWindow[v, a]][{0.1, 0.3, 0.45}, 0.5]  (* compiled, with the parameter as an argument *)
```

### Notes

- `TukeyWindow[x, a]` is `1` for `|x| <= (1 - a)/2` and `(1 + Cos[2 Pi (|x| - (1 - a)/2)/a])/2` on the taper out to `|x| = 1/2`, `0` outside: a cosine-tapered (split cosine bell) window. The default is `a = 2/3`.
- `a` must lie in `[0, 1]`; `a = 0` gives the rectangular window, `a = 1` the Hann window. Any other parameter leaves the call unevaluated.
- `WindowSequence[{TukeyWindow, a}, n]` matches `scipy.signal.windows.tukey(n, a)` and MATLAB `tukeywin(n, a)`, also spelled `WindowSequence[{"Tukey", a}, n]`. scipy's default `alpha` is 0.5, not 2/3.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper (the parameter rides the binary kernel); exact arguments give exact results.

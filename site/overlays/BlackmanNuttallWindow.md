### Worked examples

```mathematica
In[1]:= BlackmanNuttallWindow[{-0.5, -0.25, 0., 0.25, 0.5}]  (* the end value 0.0003628 is the pedestal of Nuttall's minimum four-term window *)
```

```mathematica
In[1]:= BlackmanNuttallWindow[1/4]  (* exact at the quarter point *)
```

```mathematica
In[1]:= BlackmanNuttallWindow[1/8]  (* exact radicals *)
```

```mathematica
In[1]:= Max[Abs[WindowSequence[BlackmanNuttallWindow, 9] - WindowSequence["Nuttall", 9]]]  (* the scipy nuttall window has these coefficients, so the string "Nuttall" matches this head and not NuttallWindow *)
```

```mathematica
In[1]:= BlackmanNuttallWindow[Range[-0.5, 0.5, 0.25]]  (* a packed list *)
```

```mathematica
In[1]:= With[{w = WindowSequence[BlackmanNuttallWindow, 256]}, 256 Total[w^2]/Total[w]^2]  (* about 1.98 bins of noise bandwidth *)
```

```mathematica
In[1]:= NIntegrate[BlackmanNuttallWindow[x], {x, -1/2, 1/2}]  (* the area is the constant term 0.3635819 *)
```

### Notes

- `BlackmanNuttallWindow[x]` is `(3635819 + 4891775 Cos[2 Pi x] + 1365995 Cos[4 Pi x] + 106411 Cos[6 Pi x])/10^7` on `|x| <= 1/2`, `0` outside. It is the minimum-sidelobe four-term window of Nuttall (1981), about -98 dB.
- `scipy.signal.windows.nuttall` and MATLAB `nuttallwin` use these coefficients, so `WindowSequence["Nuttall", n]` samples this head. `NuttallWindow` is Nuttall's other four-term window, the one with a continuous first derivative.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact results.

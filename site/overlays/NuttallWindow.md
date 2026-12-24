### Worked examples

```mathematica
In[1]:= NuttallWindow[{-0.25, -0.125, 0., 0.125, 0.25}]  (* the central half of the window *)
```

```mathematica
In[1]:= NuttallWindow[1/2]  (* exactly 0 at the end: the coefficients sum to zero there, so the window and its first derivative are continuous *)
```

```mathematica
In[1]:= NuttallWindow[0.5]  (* a machine argument leaves a roundoff residue at the end *)
```

```mathematica
In[1]:= NuttallWindow[1/4]  (* exact rational at the quarter point *)
```

```mathematica
In[1]:= WindowSequence[NuttallWindow, 9]  (* nine symmetric samples *)
```

```mathematica
In[1]:= Max[Abs[WindowSequence[NuttallWindow, 9] - WindowSequence[{"GeneralCosine", {0.355768, 0.487396, 0.144232, 0.012604}}, 9]]]  (* the same samples as a general cosine window with Nuttall's coefficients *)
```

```mathematica
In[1]:= With[{w = WindowSequence[NuttallWindow, 256]}, 256 Total[w^2]/Total[w]^2]  (* about 2.03 bins of noise bandwidth *)
```

```mathematica
In[1]:= NuttallWindow[NDArray[{0., 0.25}]]  (* a visible NDArray stays an NDArray *)
```

### Notes

- `NuttallWindow[x]` is `(88942 + 121849 Cos[2 Pi x] + 36058 Cos[4 Pi x] + 3151 Cos[6 Pi x])/250000` on `|x| <= 1/2`, `0` outside. It is the four-term window of Nuttall (1981) whose value and first derivative vanish at the ends, so its sidelobes fall at 18 dB per octave.
- `scipy.signal.windows.nuttall` (and `WindowSequence["Nuttall", n]`) is the *other* Nuttall window, `BlackmanNuttallWindow`. Use `WindowSequence[NuttallWindow, n]` for this one.
- Machine evaluation leaves about `-2.4*^-17` at `x = ±1/2`; exact arguments give exactly `0`.
- Scalar, packed, `NDArray` and `Compile[]` share one helper.

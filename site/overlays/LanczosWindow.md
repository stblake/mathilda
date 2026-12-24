### Worked examples

```mathematica
In[1]:= LanczosWindow[{-0.5, -0.25, 0., 0.25, 0.5}]  (* the main lobe of a sinc, 2/Pi at the quarter points *)
```

```mathematica
In[1]:= LanczosWindow[1/4]  (* exact: 2/Pi *)
```

```mathematica
In[1]:= LanczosWindow[1/6]  (* exact radicals over Pi *)
```

```mathematica
In[1]:= LanczosWindow[0.]  (* the removable singularity at the centre is handled: exactly 1 *)
```

```mathematica
In[1]:= LanczosWindow[Range[-0.5, 0.5, 0.125]]  (* a packed list *)
```

```mathematica
In[1]:= Max[Abs[WindowSequence[LanczosWindow, 9] - WindowSequence["Lanczos", 9]]]  (* the same samples as scipy's lanczos, to roundoff *)
```

```mathematica
In[1]:= With[{w = WindowSequence[LanczosWindow, 256]}, 256 Total[w^2]/Total[w]^2]  (* about 1.30 bins of noise bandwidth *)
```

```mathematica
In[1]:= LanczosWindow[NDArray[{0., 0.3}]]  (* an NDArray stays an NDArray *)
```

### Notes

- `LanczosWindow[x]` is `Sin[2 Pi x]/(2 Pi x)` (and `1` at `x = 0`) on `|x| <= 1/2`, `0` outside: the central lobe of `Sinc`, Lanczos's sigma factor, also called the Riemann window.
- `WindowSequence[LanczosWindow, n]` equals `scipy.signal.windows.lanczos(n)` and `WindowSequence["Lanczos", n]`. The head's ends are exactly `0.`; scipy's carry a `4*^-17` residue from `sinc(±1)`.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact results in `Pi`.

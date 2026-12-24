### Worked examples

```mathematica
In[1]:= HannPoissonWindow[{-0.5, -0.25, 0., 0.25, 0.5}]  (* the Hann factor forces the ends to 0 *)
```

```mathematica
In[1]:= HannPoissonWindow[1/4]  (* exact: 1/(2 Sqrt[E]) with the default a = 1 *)
```

```mathematica
In[1]:= HannPoissonWindow[{-0.5, -0.25, 0., 0.25, 0.5}, 2]  (* the parameter 2 sharpens the peak *)
```

```mathematica
In[1]:= HannPoissonWindow[1/4, 2]  (* an exact parameter *)
```

```mathematica
In[1]:= HannPoissonWindow[Range[-0.5, 0.5, 0.125], 0] == HannWindow[Range[-0.5, 0.5, 0.125]]  (* the parameter 0 leaves the plain Hann window *)
```

```mathematica
In[1]:= HannPoissonWindow[Range[-0.5, 0.5, 0.25], 1] == HannWindow[Range[-0.5, 0.5, 0.25]] PoissonWindow[Range[-0.5, 0.5, 0.25], 1]  (* the product of HannWindow and PoissonWindow with the same a *)
```

```mathematica
In[1]:= WindowSequence[{HannPoissonWindow, 2}, 7]  (* the parameter form inside WindowSequence *)
```

```mathematica
In[1]:= With[{w = WindowSequence[HannPoissonWindow, 256]}, 256 Total[w^2]/Total[w]^2]  (* about 1.74 bins of noise bandwidth *)
```

### Notes

- `HannPoissonWindow[x, a]` is `(1 + Cos[2 Pi x])/2 Exp[-2 a Abs[x]]` on `|x| <= 1/2`, `0` outside, with default `a = 1`: the product of `HannWindow[x]` and `PoissonWindow[x, a]`. Any real `a` is accepted.
- For large enough `a` (about 2 and above) the transform has no sidelobes at all, only a monotone decay (Harris 1978), at the price of a wide main lobe.
- There is no scipy or MATLAB function for it; sample it with `WindowSequence[{HannPoissonWindow, a}, n]`.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact results.

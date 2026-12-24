### Worked examples

```mathematica
In[1]:= KaiserBesselWindow[{-0.5, -0.25, 0., 0.25, 0.5}]  (* the end value is 2/1000 *)
```

```mathematica
In[1]:= KaiserBesselWindow[1/4]  (* exactly 303/1000 *)
```

```mathematica
In[1]:= KaiserBesselWindow[1/8]  (* radicals at the eighth points *)
```

```mathematica
In[1]:= Round[KaiserBesselWindow[Range[-0.5, 0.5, 0.125]] - KaiserWindow[Range[-0.5, 0.5, 0.125], 3 Pi], 0.0001]  (* it approximates the Bessel-function Kaiser window with a = 3 Pi to a few parts in a thousand *)
```

```mathematica
In[1]:= Max[Abs[WindowSequence[KaiserBesselWindow, 9] - WindowSequence[{"GeneralCosine", {0.402, 0.498, 0.099, 0.001}}, 9]]]  (* as a general cosine window *)
```

```mathematica
In[1]:= With[{w = WindowSequence[KaiserBesselWindow, 256]}, 256 Total[w^2]/Total[w]^2]  (* about 1.8 bins of noise bandwidth *)
```

```mathematica
In[1]:= KaiserBesselWindow[NDArray[{-0.1, 0.2}]]  (* a visible NDArray stays an NDArray *)
```

### Notes

- `KaiserBesselWindow[x]` is `(402 + 498 Cos[2 Pi x] + 99 Cos[4 Pi x] + Cos[6 Pi x])/1000` on `|x| <= 1/2`, `0` outside. This is Harris's (1978) four-term cosine-sum approximation to the Kaiser–Bessel window, rounded to three digits.
- It is a cosine sum, not a Bessel function: for the true `I0` window use `KaiserWindow[x, a]`. It is close to `KaiserWindow[x, 3 Pi]`.
- No scipy name exists; `scipy.signal.windows.general_cosine(n, [0.402, 0.498, 0.099, 0.001])` gives the same samples.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact results.

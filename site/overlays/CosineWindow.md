### Worked examples

```mathematica
In[1]:= CosineWindow[{-0.5, -0.25, 0., 0.25, 0.5}]  (* the default a = 1 is a half-period of cosine, the sine window *)
```

```mathematica
In[1]:= CosineWindow[1/6]  (* exact arguments give exact values *)
```

```mathematica
In[1]:= CosineWindow[{-0.5, -0.25, 0., 0.25, 0.5}, 2]  (* the power 2 squares the cosine, which is the Hann window *)
```

```mathematica
In[1]:= CosineWindow[1/4, 3]  (* an exact power *)
```

```mathematica
In[1]:= CosineWindow[0.25, 0.5]  (* fractional powers are allowed *)
```

```mathematica
In[1]:= Max[Abs[WindowSequence[{CosineWindow, 2}, 33] - WindowSequence["Hann", 33]]]  (* the a = 2 samples agree with Hann to roundoff *)
```

```mathematica
In[1]:= {WindowSequence[CosineWindow, 5], WindowSequence["Cosine", 5]}  (* the head puts zeros on the end samples; scipy's cosine samples at offset points and does not *)
```

```mathematica
In[1]:= With[{w = WindowSequence[CosineWindow, 256]}, 256 Total[w^2]/Total[w]^2]  (* about 1.24 bins of noise bandwidth *)
```

### Notes

- `CosineWindow[x, a]` is `Cos[Pi x]^a` on `|x| <= 1/2`, `0` outside, with default `a = 1` (the sine window). `a = 2` is the Hann window; any real `a` is accepted.
- `scipy.signal.windows.cosine(n)` (and `WindowSequence["Cosine", n]`) is `Sin[Pi (k + 1/2)/n]`, sampled half a step in from the ends, so its first and last samples are not zero. `WindowSequence[CosineWindow, n]` puts the zeros on them.
- At `x = ±1/2` with `a = 0` the machine helper evaluates `0^0` as `1`.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact results.

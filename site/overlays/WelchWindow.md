### Worked examples

```mathematica
In[1]:= WelchWindow[{-0.5, -0.25, 0., 0.25, 0.5}]  (* a parabola, 3/4 at the quarter points *)
```

```mathematica
In[1]:= WelchWindow[1/8]  (* exact rationals *)
```

```mathematica
In[1]:= WelchWindow[0.6]  (* 0 outside *)
```

```mathematica
In[1]:= WelchWindow[Range[-0.5, 0.5, 0.125]]  (* a packed list of nine points *)
```

```mathematica
In[1]:= WindowSequence[WelchWindow, 7]  (* seven symmetric samples *)
```

```mathematica
In[1]:= With[{w = WindowSequence[WelchWindow, 256]}, 256 Total[w^2]/Total[w]^2]  (* about 1.2 bins of noise bandwidth *)
```

```mathematica
In[1]:= NIntegrate[WelchWindow[x], {x, -1/2, 1/2}]  (* the area is 2/3 *)
```

```mathematica
In[1]:= Compile[{{v, _Real, 1}}, WelchWindow[v]][{-0.25, 0.1}]  (* compiled over an array *)
```

### Notes

- `WelchWindow[x]` is the parabola `1 - 4 x^2` on `|x| <= 1/2`, `0` outside: the window Welch (1967) proposed for averaged periodograms (also called the Riesz window).
- Neither scipy nor MATLAB has a named function for it; sample it with `WindowSequence[WelchWindow, n]`. Note that `scipy.signal.welch` is the averaged-periodogram *method*, which uses a Hann window by default.
- `ConnesWindow` is its square.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact rationals.

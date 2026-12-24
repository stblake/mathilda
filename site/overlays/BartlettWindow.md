### Worked examples

```mathematica
In[1]:= BartlettWindow[{-0.5, -0.25, 0., 0.25, 0.5}]  (* a triangle from 0 at the ends to 1 at the centre *)
```

```mathematica
In[1]:= BartlettWindow[1/8]  (* exact arguments give exact rationals *)
```

```mathematica
In[1]:= BartlettWindow[0.7]  (* 0 outside the support *)
```

```mathematica
In[1]:= BartlettWindow[Range[-0.5, 0.5, 0.125]]  (* a packed list of nine points *)
```

```mathematica
In[1]:= {WindowSequence[BartlettWindow, 6], WindowSequence["Triangular", 6]}  (* the head samples to zero ends (scipy bartlett); scipy's triang keeps them nonzero *)
```

```mathematica
In[1]:= ListConvolve[{1, 1, 1}, {1, 1, 1}, {1, -1}, 0]/3  (* a box convolved with itself gives the interior samples of WindowSequence[BartlettWindow, 7] *)
```

```mathematica
In[1]:= With[{w = WindowSequence[BartlettWindow, 256]}, 256 Total[w^2]/Total[w]^2]  (* noise bandwidth about 4/3 bins *)
```

```mathematica
In[1]:= BartlettWindow[NDArray[{-0.4, 0., 0.4}]]  (* an NDArray stays an NDArray *)
```

### Notes

- `BartlettWindow[x]` is the triangle `1 - 2 Abs[x]` on `|x| <= 1/2`, `0` outside.
- `WindowSequence[BartlettWindow, n]` equals `scipy.signal.windows.bartlett(n)` and MATLAB `bartlett(n)` (zero end samples), and `WindowSequence["Bartlett", n]`. `WindowSequence["Triangular", n]` is scipy `triang` / MATLAB `triang`, whose end samples are nonzero.
- Its highest sidelobe is about -26.5 dB, falling at 12 dB per octave: the square of the rectangular window's transform.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact rationals.

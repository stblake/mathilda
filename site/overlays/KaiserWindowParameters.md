### Worked examples

```mathematica
In[1]:= KaiserWindowParameters[60, 0.1]  (* 60 dB of stopband attenuation and a transition 1/10 of the Nyquist band wide need 74 taps and beta 5.65 *)
```

```mathematica
In[1]:= KaiserWindowParameters[40, 0.05]  (* halving the transition width roughly doubles the length *)
```

```mathematica
In[1]:= KaiserWindowParameters[30, 0.2]  (* between 21 and 50 dB beta follows Kaiser's power-law fit *)
```

```mathematica
In[1]:= KaiserWindowParameters[20, 0.1]  (* below 21 dB beta is 0: the rectangular window already suffices *)
```

```mathematica
In[1]:= {n, b} = KaiserWindowParameters[60, 0.1];  (* keep the design *)
```

```mathematica
In[1]:= h = WindowedFilterKernel[{"Lowpass", 0.5 Pi}, n, {"Kaiser", b}];  (* a half-band lowpass FIR with that Kaiser window *)
```

```mathematica
In[1]:= H = Abs[Fourier[PadRight[h, 2048], FourierParameters -> {1, -1}]];  (* its magnitude response on a fine grid *)
```

```mathematica
In[1]:= Round[20 Log10[Max[H[[Round[0.55 1024] + 1 ;; 1025]]]], 0.1]  (* the stopband, from 0.55 of Nyquist upward, is down about 60 dB as asked *)
```

```mathematica
In[1]:= Take[WindowSequence[{KaiserWindow, b}, n], 3]  (* the window itself, through the KaiserWindow head *)
```

### Notes

- `KaiserWindowParameters[a, w]` gives `{n, beta}` for a Kaiser-windowed FIR filter with `a` dB of stopband attenuation (the sign of `a` is ignored) and transition width `w` as a fraction of the Nyquist frequency. It is `scipy.signal.kaiserord(a, w)`, which returns `(numtaps, beta)`.
- Kaiser's formulas: `beta = 0.1102 (a - 8.7)` for `a > 50`, `0.5842 (a - 21)^0.4 + 0.07886 (a - 21)` for `21 < a <= 50`, `0` otherwise; `n = Ceiling[(a - 7.95)/(2.285 Pi w) + 1]`.
- Use the result with `WindowSequence[{"Kaiser", beta}, n]` (or `{KaiserWindow, beta}`) and `WindowedFilterKernel`. For a highpass or bandstop design an even `n` must be increased by one, as with scipy's `firwin`.
- `a < 8` dB or a non-positive width emits `KaiserWindowParameters::args` and stays unevaluated. Machine precision; exact input is numericalised.

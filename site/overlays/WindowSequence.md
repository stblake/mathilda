### Worked examples

```mathematica
In[1]:= WindowSequence["Hann", 8]  (* eight symmetric samples, zero at both ends: the filter-design convention *)
```

```mathematica
In[1]:= WindowSequence["Hann", 8, "Periodic"]  (* the periodic convention for DFT segments: nine symmetric samples with the last dropped *)
```

```mathematica
In[1]:= WindowSequence[{TukeyWindow, 0.5}, 9]  (* a window function with its parameter, sampled at x = -1/2 + k/(n - 1) *)
```

```mathematica
In[1]:= {WindowSequence[HammingWindow, 5], WindowSequence["Hamming", 5]}  (* the head keeps its own 25/46 definition; the scipy name uses 0.54 *)
```

```mathematica
In[1]:= WindowSequence[{"Kaiser", 8.6}, 9]  (* a parameterised scipy name *)
```

```mathematica
In[1]:= WindowSequence[{"DolphChebyshev", 50}, 9]  (* the Dolph-Chebyshev window with 50 dB sidelobes, computed by an FFT as scipy's chebwin *)
```

```mathematica
In[1]:= WindowSequence[{"GeneralCosine", {0.5, 0.5}}, 5]  (* a general cosine sum with explicit coefficients *)
```

```mathematica
In[1]:= x = Sin[2 Pi 5.3 Range[0, 63]/64];  (* a tone between bins 5 and 6 *)
```

```mathematica
In[1]:= Round[Abs[Fourier[x WindowSequence["Hann", 64, "Periodic"]]][[1 ;; 10]], 0.001]  (* windowing confines the leakage to the bins next to the tone *)
```

```mathematica
In[1]:= Compile[{{n, _Integer}}, WindowSequence["Hann", n]][5]  (* inside Compile the length may be a register *)
```

### Notes

- `WindowSequence[wspec, n]` gives `n` samples, symmetric (MATLAB's and `scipy.signal.windows.*`'s default, for filter design). `WindowSequence[wspec, n, "Periodic"]` samples `n + 1` points and drops the last (scipy `fftbins=True`, MATLAB `'periodic'`), for spectral analysis of DFT segments. `"Symmetric"` names the default.
- `wspec` is either a window head (`HannWindow`, `{KaiserWindow, beta}`), sampled from its own definition, or a string name with scipy's formulas. The names are `"Boxcar"`, `"Triangular"`, `"Bartlett"`, `"Hann"`, `"Hamming"`, `"Blackman"`, `"BlackmanHarris"`, `"Nuttall"`, `"FlatTop"`, `"BartlettHann"`, `"Bohman"`, `"Parzen"`, `"Cosine"` and `"Lanczos"`. With parameters: `{"Kaiser", beta}`, `{"Gaussian", std}`, `{"Tukey", alpha}`, `{"Exponential", tau}`, `{"GeneralHamming", alpha}`, `{"GeneralCosine", {a0, a1, ...}}`, `{"DolphChebyshev", dB}`, `{"Taylor", nbar, sll}` and `{"DPSS", NW}`.
- Head and name can differ on purpose. `HammingWindow` is 25/46 against `"Hamming"`'s 0.54. `"Nuttall"` is scipy's `nuttall`, which is `BlackmanNuttallWindow`. `"Parzen"` and `"Cosine"` use scipy's offset grids. Every name matches scipy to about `1e-15` (`chebwin` to `1e-12`).
- The result is a packed machine-real list (an `NDArray` where the caller asks for one). An unknown name or a bad parameter emits `WindowSequence::wspec` and stays unevaluated; a non-positive length emits `WindowSequence::len`.
- `WindowSequence[spec, n]` and `WindowSequence[spec, n, conv]` compile with `n` a register and the spec a literal.

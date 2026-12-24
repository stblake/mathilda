### Worked examples

```mathematica
In[1]:= x = {0., 2., 1., 3., 0., 1., 7., 1., 0., 2., 2., 0., 4., 3.5, 5., 0.};  (* a 16-sample test signal *)
```

```mathematica
In[1]:= p = First /@ SignalPeaks[x]  (* the positions of its peaks *)
```

```mathematica
In[1]:= PeakProminences[x, p]  (* {prominences, left bases, right bases}, positions 1-based *)
```

```mathematica
In[1]:= PeakProminences[x, {7}]  (* the peak of height 7 stands 7 above its higher base *)
```

```mathematica
In[1]:= {PeakProminences[x, {15}], PeakProminences[x, {15}, 3]}  (* a window of 3 samples stops the base search at 3.5, so the prominence drops from 5 to 1.5 *)
```

```mathematica
In[1]:= Pick[p, UnitStep[First[PeakProminences[x, p]] - 2.5], 1]  (* selecting by prominence, as SignalPeaks[x, Prominence -> 2.5] does *)
```

```mathematica
In[1]:= PeakProminences[NDArray[x], {4, 7}]  (* an NDArray signal is read in place *)
```

### Notes

- `scipy.signal.peak_prominences` with 1-based positions: from each peak the search runs left and right until the signal rises above the peak (or the window or signal ends); the base on each side is the lowest point found, and the prominence is the peak height minus the higher of the two bases.
- `PeakProminences[x, peaks, wlen]` restricts the search to `wlen` samples centred on the peak (scipy `wlen`).
- The peaks must be integer positions inside the signal, otherwise `PeakProminences::pos` is issued and the call stays unevaluated. A position that is not a local maximum gives a prominence of 0 (scipy warns in that case).
- The answer is a list of three packed vectors (prominences real, bases integer); because the three differ in type the head is exempt from `Compile[]`.
- See also: `SignalPeaks` (whose `Prominence` and `WindowLength` options use this measure), `PeakWidths`, `FindPeaks`.

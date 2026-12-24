# Signal processing with Mathilda

Mathilda has a complete digital signal-processing toolkit: the routines you
would reach for in `scipy.signal` or MATLAB's Signal Processing Toolbox —
windows, spectra, filter design, filtering, resampling, peak finding, linear
prediction, LTI system models — as ordinary builtins that take lists and
return lists.

Three design decisions run through all of it:

- **Signals are packed arrays.** A list of machine numbers long enough to be
  worth it is stored as one dense buffer, and every signal routine reads and
  writes that buffer directly. You never convert anything: `Table`, `Range`,
  arithmetic and the signal heads all hand buffers to each other.
- **Machine precision.** Signal routines compute in double precision.
  Exact input is converted to machine numbers; symbolic input stays
  unevaluated.
- **The numbers match scipy.** Each routine reproduces its `scipy.signal`
  counterpart (named in every reference page) to rounding, including the
  conventions that are easy to get wrong: frequency units, normalisation, edge
  handling.

Every transcript below was produced by the Mathilda binary.

## 1. Signals

Sample a signal by computing it on a time grid. Here are four seconds at
1 kHz of two tones, 50 Hz and 120 Hz:

```mathematica
In[1]:= fs = 1000.; t = N[Range[0, 3999]]/fs;

In[2]:= x = Sin[2 Pi 50 t] + 0.5 Sin[2 Pi 120 t];

In[3]:= {Length[x], Developer`PackedArrayQ[x]}
Out[3]= {4000, True}

In[4]:= Round[Take[x, 6], 0.0001]
Out[4]= {0.0, 0.6513, 1.0868, 1.1943, 1.0137, 0.7061}
```

The arithmetic ran on the buffer: `x` is packed, and so is everything we
compute from it below.

The waveform generators are element-wise, like `Sin`. `SquareWave`,
`SawtoothWave` and `TriangleWave` have period 1; `ChirpSignal` sweeps a
cosine from one frequency to another (here 10 Hz at `t = 0` to 200 Hz at
`t = 1`), and `GaussianPulse` is a Gaussian-modulated sinusoid:

```mathematica
In[5]:= SquareWave[{0., 0.25, 0.5, 0.75}]
Out[5]= {1, 1, -1, -1}

In[6]:= SawtoothWave[{0., 0.25, 0.5, 0.75}]
Out[6]= {0.0, 0.25, 0.5, 0.75}

In[7]:= TriangleWave[{0., 0.25, 0.5, 0.75}]
Out[7]= {0.0, 1.0, 0.0, -1.0}

In[8]:= chirp = ChirpSignal[t, {10., 1., 200.}];

In[9]:= Round[Take[chirp, 5], 0.0001]
Out[9]= {1.0, 0.998, 0.9918, 0.9813, 0.9662}

In[10]:= Round[GaussianPulse[{-0.01, 0., 0.01}, 100., 0.5], 0.0001]
Out[10]= {0.4094, 1.0, 0.4094}
```

## 2. Spectra and windows

`Fourier` takes the discrete Fourier transform. With
`FourierParameters -> {1, -1}` it is the unnormalised transform of numpy and
MATLAB, so bin `k` is the frequency `k fs/n`. The two largest bins in the
positive half are the two tones:

```mathematica
In[11]:= X = Abs[Fourier[x, FourierParameters -> {1, -1}]];

In[12]:= (Ordering[Take[X, 2000], -2] - 1) fs/Length[x]
Out[12]= {120.0, 50.0}

In[13]:= Round[X[[{201, 481}]], 0.1]
Out[13]= {2000.0, 1000.0}
```

A tone that does not fall exactly on a bin leaks into its neighbours. A
*window* tapers the signal to zero at its ends and confines the leakage. The
window heads are functions on `[-1/2, 1/2]`:

```mathematica
In[14]:= HannWindow[{-0.5, -0.25, 0., 0.25, 0.5}]
Out[14]= {0.0, 0.5, 1.0, 0.5, 0.0}

In[15]:= Round[BlackmanHarrisWindow[{-0.5, -0.25, 0., 0.25, 0.5}], 0.0001]
Out[15]= {0.0001, 0.2175, 1.0, 0.2175, 0.0001}

In[16]:= Round[KaiserWindow[{-0.5, 0., 0.5}, 8.6], 0.0001]
Out[16]= {0.0013, 1.0, 0.0013}
```

`WindowSequence` samples a window at `n` points, symmetrically (the default,
for filter design) or periodically (for spectral analysis, where the window
repeats). It also knows the windows that exist only as sequences, such as
Dolph–Chebyshev and Slepian (DPSS) tapers:

```mathematica
In[17]:= WindowSequence["Hann", 8]
Out[17]= {0.0, 0.188255, 0.61126, 0.950484, 0.950484, 0.61126, 0.188255, 0.0}

In[18]:= WindowSequence["Hann", 8, "Periodic"]
Out[18]= {0.0, 0.146447, 0.5, 0.853553, 1.0, 0.853553, 0.5, 0.146447}

In[19]:= Round[WindowSequence[{"DolphChebyshev", 60}, 7], 0.0001]
Out[19]= {0.0871, 0.38, 0.7947, 1.0, 0.7947, 0.38, 0.0871}

In[20]:= KaiserWindowParameters[60., 0.1]
Out[20]= {74, 5.65326}
```

`KaiserWindowParameters[a, w]` is scipy's `kaiserord`: the length and `beta`
of a Kaiser window for `a` dB of attenuation and a transition width `w`
(as a fraction of the Nyquist band).

Here is the leakage, measured. A 52.3 Hz tone sits between bins; the largest
bin away from the tone (more than 20 Hz from it) is about 50 dB below the peak
with no window and about 128 dB below with a Blackman–Harris window:

```mathematica
In[21]:= y = Sin[2 Pi 52.3 t];

In[22]:= leak[s_] := Module[{a = Take[Abs[Fourier[s, FourierParameters -> {1, -1}]], 2000]}, Round[20 Log10[Max[Join[Take[a, 150], Drop[a, 290]]]/Max[a]]]]

In[23]:= leak[y]
Out[23]= -50

In[24]:= leak[y WindowSequence["BlackmanHarris", 4000, "Periodic"]]
Out[24]= -128
```

For a power spectral density, `WelchSpectrum` averages the periodograms of
overlapping windowed segments (scipy's `welch`). It returns frequencies and
densities; `SamplingFrequency` sets the units:

```mathematica
In[25]:= {f, p} = WelchSpectrum[x, SegmentLength -> 256, SamplingFrequency -> fs];

In[26]:= {Length[f], f[[2]]}
Out[26]= {129, 3.90625}

In[27]:= f[[Ordering[p, -2]]]
Out[27]= {46.875, 50.7812}
```

The two tones appear at the bins nearest 50 and 120 Hz (the resolution is
`fs/256`, about 3.9 Hz). `PeriodogramArray`, `CrossSpectralDensity`,
`SpectralCoherence`, `MultitaperSpectrum` and `LombScarglePeriodogram` (for
unevenly sampled data) complete the set.

## 3. Time and frequency together

The chirp's frequency changes with time, so a single spectrum smears it out.
`SpectrogramArray` takes the transforms of successive frames — here 256
samples every 128:

```mathematica
In[28]:= sg = Abs[SpectrogramArray[Take[chirp, 1000], 256, 128]];

In[29]:= Dimensions[sg]
Out[29]= {8, 256}

In[30]:= Table[(First[Ordering[Take[sg[[k]], 128], -1]] - 1) fs/256, {k, 1, 7}]
Out[30]= {23.4375, 70.3125, 70.3125, 121.094, 144.531, 167.969, 187.5}
```

The peak bin climbs with time, as the sweep does. (An eighth frame, mostly
padding, is left out.)

`ShortTimeFourier` keeps the frames together with their parameters in a
`ShortTimeFourierData` object, and `InverseShortTimeFourier` reassembles the
signal by overlap-add:

```mathematica
In[31]:= stft = ShortTimeFourier[x, 256, 64];

In[32]:= Dimensions[stft["Data"]]
Out[32]= {63, 256}

In[33]:= stft["PartitionOffset"]
Out[33]= 64
```

## 4. Filtering

### Recurrences

`RecurrenceFilter[{a, b}, x]` is the linear recurrence
`a[[1]] y[n] + a[[2]] y[n-1] + ... = b[[1]] x[n] + b[[2]] x[n-1] + ...`
(scipy's `lfilter(b, a, x)`; note the order: `a` comes first). A
three-point moving average and a first-order exponential smoother:

```mathematica
In[34]:= RecurrenceFilter[{{1}, {1/3, 1/3, 1/3}}, {3., 6., 9., 12., 15.}]
Out[34]= {1.0, 3.0, 6.0, 9.0, 12.0}

In[35]:= Round[RecurrenceFilter[{{1, -0.5}, {0.5}}, {1., 1., 1., 1., 1.}], 0.0001]
Out[35]= {0.5, 0.75, 0.875, 0.9375, 0.9688}
```

### Designing a filter

The classical IIR designs — `ButterworthFilterModel`,
`Chebyshev1FilterModel`, `Chebyshev2FilterModel`, `EllipticFilterModel`,
`BesselFilterModel` — produce continuous-time `TransferFunctionModel`s. A
fourth-order Butterworth low-pass with its corner at 80 Hz (in radians per
second):

```mathematica
In[36]:= wc = 2 Pi 80.;

In[37]:= analog = ButterworthFilterModel[{4, wc}];

In[38]:= Round[Abs[First[First[analog[I wc]]]], 0.0001]
Out[38]= 0.7071
```

The gain at the corner is `1/Sqrt[2]`, -3 dB. `ToDiscreteTimeModel` turns it
into a digital filter. The bilinear transform warps frequencies, so we ask it
to keep the corner where it is (`"CriticalFrequency"`), and
`ToSecondOrderSections` factors the result into biquads — the numerically
safe way to run an IIR filter, and exactly what scipy's
`butter(..., output='sos')` returns:

```mathematica
In[39]:= digital = ToDiscreteTimeModel[analog, 1/fs, Method -> {"BilinearTransform", "CriticalFrequency" -> wc}];

In[40]:= sos = ToSecondOrderSections[digital];

In[41]:= Round[First[sos], 0.0001]
Out[41]= {{0.0022, 0.0045, 0.0022, 1.0, -1.2128, 0.384}, {1.0, 2.0, 1.0, 1.0, -1.4798, 0.6887}}
```

The four zeros at `z = -1` come out exactly: the numerators of the later
sections are `{1, 2, 1}`. Apply the filter with `RecurrenceFilter`. The
50 Hz tone passes almost untouched; the 120 Hz tone is cut to about 0.17,
the fourth-order Butterworth gain one and a half times past the corner:

```mathematica
In[42]:= lp = RecurrenceFilter[sos, x];

In[43]:= LP = Abs[Fourier[lp, FourierParameters -> {1, -1}]];

In[44]:= Round[LP[[{201, 481}]]/X[[{201, 481}]], 0.001]
Out[44]= {0.988, 0.174}
```

`FrequencyResponse` evaluates a model (or sections) at given frequencies.
They are in radians per unit time: the sections carry `SamplingPeriod -> 1/fs`,
so these are radians per second:

```mathematica
In[45]:= Round[Abs[FrequencyResponse[sos, 2 Pi {50., 80., 120.}]], 0.0001]
Out[45]= {0.9897, 0.7071, 0.1742}
```

### Zero phase

A recursive filter delays the signal, and the delay depends on frequency
(`GroupDelay` measures it, in units of time; here multiplied by `fs` to give
samples). `ZeroPhaseFilter` runs the filter
forward and then backward, so the phase shifts cancel (scipy's `filtfilt` and
`sosfiltfilt`):

```mathematica
In[46]:= Round[fs GroupDelay[sos, 2 Pi {10., 50.}], 0.01]
Out[46]= {5.13, 6.5}

In[47]:= zp = ZeroPhaseFilter[sos, x];

In[48]:= pure = Sin[2 Pi 50 t];

In[49]:= Round[{Max[Abs[Take[lp - pure, {500, 3500}]]], Max[Abs[Take[zp - pure, {500, 3500}]]]}, 0.001]
Out[49]= {1.593, 0.035}
```

The one-way output is visibly shifted from the clean 50 Hz tone; the
zero-phase output lies on top of it.

## 5. FIR filters

Finite-impulse-response filters are linear-phase and always stable. There
are several ways to design the kernel, all returning a symmetric list of taps:

```mathematica
In[50]:= h1 = WindowedFilterKernel[{"Lowpass", 2 Pi 80./fs}, 61];

In[51]:= h2 = LeastSquaresFilterKernel[{{{0, 2 Pi 70/fs}, {2 Pi 100/fs, Pi}}, {1, 0}}, 61];

In[52]:= h3 = EquirippleFilterKernel[{{{0, 2 Pi 70/fs}, {2 Pi 100/fs, Pi}}, {1, 0}}, 61];

In[53]:= {Length[h1], h1 == Reverse[h1], Round[Total[h1], 0.0001]}
Out[53]= {61, True, 1.0}

In[54]:= Round[Abs[Table[h3 . Exp[-I w Range[0, 60]], {w, 2 Pi {50., 120.}/fs}]], 0.0001]
Out[54]= {0.9854, 0.0139}
```

`WindowedFilterKernel` is scipy's `firwin`, `LeastSquaresFilterKernel` is
`firls` and `EquirippleFilterKernel` is the Parks–McClellan algorithm
(`remez`). Filter with `ListConvolve`, which switches to an FFT method for
long kernels — or in one step with `LowpassFilter`, `HighpassFilter`,
`BandpassFilter` and `BandstopFilter`, which design a windowed-sinc kernel,
pad the ends and keep the output aligned with the input:

```mathematica
In[55]:= Length[ListConvolve[h1, x]]
Out[55]= 3940

In[56]:= l2 = LowpassFilter[x, 2 Pi 80./fs, 101];

In[57]:= Round[Max[Abs[Take[l2 - pure, {500, 3500}]]], 0.001]
Out[57]= 0.004
```

## 6. Changing the sampling rate

`Downsample` and `Upsample` are the bare operations; the useful ones filter
as well. `Decimate` low-pass filters before keeping every `q`-th sample;
`RationalResample` changes the rate by `p/q` through one polyphase filter
(scipy's `resample_poly`); `FourierResample` resamples in the frequency
domain (scipy's `resample`):

```mathematica
In[58]:= Downsample[{1, 2, 3, 4, 5, 6, 7}, 3]
Out[58]= {1, 4, 7}

In[59]:= Upsample[{1, 2, 3}, 2]
Out[59]= {1, 0, 2, 0, 3, 0}

In[60]:= Length /@ {Decimate[x, 4], RationalResample[x, {3, 2}], FourierResample[x, 1000]}
Out[60]= {1000, 6000, 1000}

In[61]:= d = Decimate[x, 4];

In[62]:= Round[Abs[Fourier[d, FourierParameters -> {1, -1}]][[{201, 481}]], 0.1]
Out[62]= {497.9, 2.6}
```

After decimation to 250 Hz (1000 samples, so bin `k` is `k/4` Hz) the 50 Hz
tone survives at its full height, 500, and the 120 Hz tone, past the
anti-aliasing filter's band edge of 100 Hz, is down from 250 to about 2.6.

## 7. Peaks

There are two peak finders, built for different jobs.

`FindPeaks` looks for peaks that survive Gaussian blurring (a scale-space
method): small wiggles disappear as the scale grows, and real peaks remain.
Its arguments are the scale, a minimum sharpness and a minimum value:

```mathematica
In[63]:= noisy = {0, 1, 0.8, 1.1, 0, 0, 3, 0, 0, 0.2, 0.1, 0.2, 0};

In[64]:= FindPeaks[noisy, 0]
Out[64]= {{2, 1}, {4, 1.1}, {7, 3}, {10, 0.2}, {12, 0.2}}

In[65]:= FindPeaks[noisy, 1]
Out[65]= {{4, 1.1}, {7, 3}, {12, 0.2}}
```

`SignalPeaks` is scipy's `find_peaks`: every interior local maximum, then
filtered by the options `Height`, `Threshold`, `Distance`, `Prominence`,
`Width` and `PlateauSize` (each a minimum or a `{min, max}` range):

```mathematica
In[66]:= SignalPeaks[noisy]
Out[66]= {{2, 1.0}, {4, 1.1}, {7, 3.0}, {10, 0.2}, {12, 0.2}}

In[67]:= SignalPeaks[noisy, Height -> 0.5]
Out[67]= {{2, 1.0}, {4, 1.1}, {7, 3.0}}

In[68]:= SignalPeaks[noisy, Prominence -> 1]
Out[68]= {{4, 1.1}, {7, 3.0}}

In[69]:= SignalPeaks[noisy, Distance -> 4]
Out[69]= {{2, 1.0}, {7, 3.0}, {12, 0.2}}
```

`PeakProminences` and `PeakWidths` measure given peaks — positions, as
`SignalPeaks` reports them, are 1-based:

```mathematica
In[70]:= PeakProminences[noisy, {2, 4, 7}]
Out[70]= {{0.2, 1.1, 3.0}, {1, 1, 6}, {3, 5, 8}}

In[71]:= Round[PeakWidths[noisy, {4, 7}], 0.01]
Out[71]= {{2.95, 1.0}, {0.55, 1.5}, {1.55, 6.5}, {4.5, 7.5}}
```

## 8. The analytic signal and envelopes

`AnalyticSignal[x]` is `x + I H[x]`, with `H` the Hilbert transform (scipy's
`hilbert`). Its magnitude is the envelope of a modulated signal and the
derivative of its unwrapped phase the instantaneous frequency:

```mathematica
In[72]:= am = (1 + 0.5 Cos[2 Pi 2 t]) Cos[2 Pi 100 t];

In[73]:= env = Abs[AnalyticSignal[am]];

In[74]:= Round[env[[{1001, 1126, 1251}]], 0.001]
Out[74]= {1.5, 1.0, 0.5}

In[75]:= ph = PhaseUnwrap[Arg[AnalyticSignal[chirp]]];

In[76]:= Round[(ph[[501]] - ph[[500]]) fs/(2 Pi), 0.1]
Out[76]= 105.0
```

The envelope follows `1 + 0.5 Cos[2 Pi 2 t]` (1.5, 1, 0.5 at `t = 1, 1.125,
1.25`), and the chirp's frequency half-way through its sweep is
`10 + 190/2`.

## 9. Smoothing

`SavitzkyGolayFilter` fits a polynomial in a sliding window (scipy's
`savgol_filter`); it smooths noise while keeping the shape of peaks.
`MedianFilter` removes impulsive outliers; `MeanFilter` is a moving average.
On data, both shrink their window at the ends:

```mathematica
In[77]:= spiky = {1., 1., 1., 9., 1., 1., 1., 1.};

In[78]:= MedianFilter[spiky, 1]
Out[78]= {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0}

In[79]:= MeanFilter[spiky, 1]
Out[79]= {1.0, 1.0, 3.66667, 3.66667, 3.66667, 1.0, 1.0, 1.0}

In[80]:= Round[SavitzkyGolayFilter[N[Range[10]^2], 2, 2], 0.0001]
Out[80]= {1.0, 4.0, 9.0, 16.0, 25.0, 36.0, 49.0, 64.0, 81.0, 100.0}
```

A quadratic is reproduced exactly by a degree-2 Savitzky–Golay filter.

## 10. LTI models

`TransferFunctionModel` and `StateSpaceModel` hold continuous- or
discrete-time systems. With exact coefficients the algebra is exact:

```mathematica
In[81]:= sys = TransferFunctionModel[(s + 2)/(s^2 + 3 s + 1), s];

In[82]:= TransferFunctionPoles[sys]
Out[82]= {{{1/2 (-3 - Sqrt[5]), 1/2 (-3 + Sqrt[5])}}}

In[83]:= StateSpaceModel[sys]
Out[83]= StateSpaceModel[{{{0, 1}, {-1, -3}}, {{0}, {1}}, {{2, 1}}, {{0}}}]

In[84]:= ZeroPoleGain[sys]
Out[84]= {{-2}, {1/2 (-3 - Sqrt[5]), 1/2 (-3 + Sqrt[5])}, 1}
```

`ToDiscreteTimeModel` discretises (bilinear by default; zero- and first-order
hold, impulse invariance and others by `Method`), and `OutputResponse` drives
a discrete model with a sequence — here the step response of a first-order
low-pass:

```mathematica
In[85]:= dsys = ToDiscreteTimeModel[TransferFunctionModel[1/(s + 1), s], 1/10, z];

In[86]:= Round[OutputResponse[dsys, ConstantArray[1., 6]], 0.0001]
Out[86]= {{0.0476, 0.1383, 0.2204, 0.2946, 0.3618, 0.4226}}
```

## 11. Linear prediction

`LinearPredictionCoefficients` fits an autoregressive model by the
autocorrelation (Yule–Walker), Burg or covariance method; `LevinsonDurbin`
solves the Toeplitz normal equations directly. A signal generated by a known
second-order recurrence, driven by a broadband excitation, gives its
coefficients back:

```mathematica
In[87]:= excitation = Sin[1.7 N[Range[4000]]^2];

In[88]:= ar = RecurrenceFilter[{{1, -1.5, 0.7}, {1}}, excitation];

In[89]:= Round[First[LinearPredictionCoefficients[ar, 2]], 0.01]
Out[89]= {1.0, -1.51, 0.71}

In[90]:= Round[First[LinearPredictionCoefficients[ar, 2, Method -> "Burg"]], 0.01]
Out[90]= {1.0, -1.51, 0.71}

In[91]:= Round[First[LevinsonDurbin[0.9^Range[0, 3], 3]], 0.0001]
Out[91]= {1.0, -0.9, 0.0, 0.0}
```

## 12. Speed

Everything above runs on packed buffers in C, so the signal routines are
fast. The weekly benchmark `benchmarks/279-signal-processing` times 101 cases
against scipy (and numpy, for the routines scipy does not have) on 10⁶
samples where the routine streams. A selection (milliseconds; Intel Core
i9-9880H, macOS, scipy 1.17.1 and numpy 2.4.4 under Python 3.11, minimum of
seven runs after a warm-up):

| Operation | Mathilda | scipy |
|---|---|---|
| `RecurrenceFilter`, order 6 (`lfilter`) | 3.4 | 7.2 |
| `ZeroPhaseFilter`, order 6 (`filtfilt`) | 8.4 | 15.8 |
| `ListConvolve`, 10⁶ × 1001 (`fftconvolve`) | 13.4 | 50.9 |
| `LowpassFilter`, 41 taps (`firwin` + `oaconvolve`) | 8.3 | 21.4 |
| `WelchSpectrum`, segments of 1024 (`welch`) | 25.1 | 86.6 |
| `ShortTimeFourier`, 256/128 (`ShortTimeFFT.stft`) | 43.5 | 218.3 |
| `InverseShortTimeFourier` (`ShortTimeFFT.istft`) | 18.8 | 239.6 |
| `RationalResample` 3/2 (`resample_poly`) | 22.1 | 28.6 |
| `SavitzkyGolayFilter` 11/3 (`savgol_filter`) | 6.5 | 9.4 |
| `AnalyticSignal` (`hilbert`) | 37.7 | 45.2 |
| Butterworth order 8 → sections (`butter(..., output='sos')`) | 0.033 | 0.76 |
| `ListConvolve` 2-D, 512² × 15² (`convolve`) | 5.6 | 7.3 |

The full table is in the benchmark's report. Of its 101 cases scipy is still
faster on a handful, most clearly `SignalPeaks`: its `{position, value}` pairs
cost more to build than scipy's bare index array.

Two things keep it that way when you write your own code:

- **Stay on the buffer.** Lists from `Table`, `Range`, arithmetic and the
  signal heads are packed; a signal head handed a packed list never unpacks
  it. `Developer`PackedArrayQ` tells you.
- **Compile the glue.** Signal heads lower inside `Compile[]` and
  auto-compiled loops (see the [compilation tutorial](16-compilation.md)), so
  a `Table` or `Do` loop that calls `RecurrenceFilter` or `WindowSequence`
  stays compiled.

Every head has its own reference page under
[Signal Processing](../documentation/signal-processing/index.md), with its
scipy and MATLAB counterpart, its conventions, and worked examples.

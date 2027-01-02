### Worked examples

```mathematica
In[1]:= NSum[1/n^2, {n, 1, Infinity}]  (* Close to Pi^2/6 *)
In[2]:= NSum[1/n^3, {n, 1, Infinity, 2}]  (* Only odd n: step 2 *)
In[3]:= NSum[1/(n^2 + 1), {n, -Infinity, Infinity}]  (* Both directions: Pi Coth[Pi] *)
In[4]:= NSum[1/(i + j)^4, {i, 1, Infinity}, {j, 1, Infinity}]  (* A double sum *)
In[5]:= NSum[1/k, {k, 1, 10^8}]  (* A long finite sum *)
```

```mathematica
In[1]:= NSum[Sin[n]/n, {n, 1, Infinity}]  (* An oscillating series: (Pi - 1)/2 *)
In[2]:= NSum[1/Prime[k]^2, {k, 1, Infinity}]  (* A sum over the primes *)
In[3]:= NSum[1/n, {n, 1, Infinity}]  (* A divergent series gives a message and ComplexInfinity *)
```

```mathematica
In[1]:= NSum[1/n!, {n, 0, Infinity}, WorkingPrecision -> 30]  (* The number E to 30 digits *)
In[2]:= NSum[(-1)^n/n, {n, 1, Infinity}, Method -> "AlternatingSigns"]  (* Equals -Log[2] *)
In[3]:= NSum[1/n^2, {n, 1, Infinity}, Method -> "EulerMaclaurin", NSumTerms -> 50]  (* Add 50 terms before the tail is estimated *)
In[4]:= NSum[(2/3)^n, {n, 0, Infinity}, Method -> "WynnEpsilon", NSumExtraTerms -> 20]  (* A geometric series *)
In[5]:= NSum[(-1)^n, {n, 0, Infinity}, VerifyConvergence -> False]  (* Without the test a divergent series can get a generalized value *)
In[6]:= N[Sum[1/n^2, {n, 1, Infinity}]]  (* The exact sum, for comparison *)
```

### Options

| Option | Default | Meaning |
|---|---|---|
| `AccuracyGoal` | `MachinePrecision` | Digits of absolute accuracy: a number, `MachinePrecision`, `Automatic` or `Infinity`. |
| `Compiled` | `Automatic` | Accepted. Terms are compiled when possible, whatever the value. |
| `EvaluationMonitor` | `None` | Accepted. It is not evaluated. |
| `Method` | `Automatic` | See below. |
| `NSumExtraTerms` | `Automatic` | A positive integer: how many partial sums `"WynnEpsilon"` uses. |
| `NSumTerms` | `15` | How many terms are added one by one before the rest is estimated. An integer from 0. |
| `PrecisionGoal` | `Automatic` | Digits of relative accuracy. |
| `VerifyConvergence` | `True` | `True` tests infinite sums for convergence first. `False` skips the test. |
| `WorkingPrecision` | `MachinePrecision` | The number of digits used in the computation. |
| `WynnDegree` | `1` | A positive integer: how often `"WynnEpsilon"` is applied. |

Values of `Method`. They matter for infinite sums only.

| Method | Algorithm and use |
|---|---|
| `Automatic` | Adds the terms directly if they fall fast. Otherwise looks at the signs and the decay and picks a method. Oscillating terms and sums over primes have their own methods. |
| `"EulerMaclaurin"`, `"Integrate"` | Replaces the tail by an integral with correction terms. For smooth terms of one sign. |
| `"AlternatingSigns"` | The Cohen-Villegas-Zagier weights. For terms with alternating signs, very fast. |
| `"WynnEpsilon"`, `"SequenceLimit"` | Extrapolates the partial sums with the epsilon algorithm. For geometric or alternating tails. Poor for `1/n^2`. |
| `"Levin"`, `"LevinU"`, `"LevinT"`, `"LevinV"` | Levin's transformation of the partial sums. The `U` form also works for slow series such as `1/n^2`. |

### Notes

- `{i, max}` starts at 1. `{n}` adds `n` copies.
- `NSum::accgl` means that the goals were not met. The message contains an error estimate.
- The terms must become numbers when the index is a number. Otherwise the sum stays unevaluated with `NSum::nnum`.
- A finite sum is added directly when it is short enough. The methods are not used.
- See also `Sum`, `NProduct`, `NIntegrate`, `SumConvergence`, `N`.

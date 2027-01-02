# RiemannR

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RiemannR[x]`**

Riemann's prime-counting function R(x) = Sum\_k MoebiusMu\[k\]/k LogIntegral\[x^(1/k)\], evaluated by the Gram series 1 + Sum\_k Log\[x\]^k/(k k! Zeta\[k+1\]).

**`RiemannR[1] = 1; other exact arguments stay unevaluated. Machine and arbitrary-`**

<details>
<summary>Notes</summary>

precision real and complex x evaluate numerically (complex x and x \< 0 through the principal Log); the working precision grows with the cancellation for 0 \< x \< 1, so R near its zeros (x ~ 10^-14828) is still correct to the precision asked for. Derivative\[1\]\[RiemannR\] evaluates at inexact points. Machine, packed, NDArray and Compile\[\] share one kernel. Listable, NumericFunction.

</details>

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

The only exact value

```mathematica
In[1]:= RiemannR[1]
Out[1]= 1
```

The estimate of PrimePi[10^6] = 78498

```mathematica
In[2]:= N[RiemannR[10^6], 30]
Out[2]= 78527.3994291277048588702921410
```

A machine-real list through the packed kernel

```mathematica
In[3]:= RiemannR[{10., 100., 1000., 10000.}]
Out[3]= {4.56458, 25.6616, 168.359, 1226.93}
```

The error of the estimate at 1000

```mathematica
In[4]:= RiemannR[1000.] - PrimePi[1000]
Out[4]= 0.359446
```

A complex argument

```mathematica
In[5]:= RiemannR[2.0 + 1.0 I]
Out[5]= 1.57444 + 0.485224*I
```

The derivative evaluates at an inexact point

```mathematica
In[6]:= RiemannR'[10.]
Out[6]= 0.323285
```

Inverting R with Newton steps on the analytic derivative

```mathematica
In[7]:= FindRoot[RiemannR[x] == 100, {x, 500}]
Out[7]= {x -> 536.479}
```

## Algorithm

Mathilda -- RiemannR[x], Riemann's prime-counting function.

```text
  R(x) = Sum_{k>=1} MoebiusMu[k]/k LogIntegral[x^(1/k)]
       = 1 + Sum_{k>=1} (Log x)^k / (k k! Zeta[k + 1])        (Gram series)
```

Every evaluation uses the Gram series in L = Log x: it is entire in L, so it converges for every x != 0 (complex x through the principal Log), where the

```text
Moebius sum converges only conditionally and very slowly.  Its derivative
```

comes out of the same pass,

```text
  R'(x) = 1/(x L) Sum_{k>=1} L^k / (k! Zeta[k + 1]),
```

and is what Derivative[1][RiemannR] evaluates to at an inexact point, so FindRoot can take Newton steps on R instead of finite differences.

```text
The difficulty is cancellation.  For L > 0 every term is positive and the
sum is as well-conditioned as its largest term.  For L < 0 (0 < x < 1) the
```

terms alternate, grow to about e^|L| / |L|^(3/2) near k = |L|, and cancel down to R(x), which is O(1) or smaller (R(e^-u) ~ 21.9/u^3): at the largest

```text
zero of R, u = 34142, the terms reach 10^14820 and the sum is 10^-13.  The
```

arbitrary-precision path therefore works with

```text
  W = p + g + log2(max term) + log2(terms) + 16     bits,
```

and is ADAPTIVE in g: an answer smaller than its error budget (the sum cancelled further than the guard bits allowed for) is recomputed with enough extra bits to give p correct bits relative to |R|.

```text
1/Zeta[k+1] costs nothing like a full-precision zeta per term.  Term k only
```

needs s_k = t_k / Zeta[k+1] to the ABSOLUTE accuracy of the sum, i.e. to q_k = log2|t_k| - (target exponent) bits, and

```text
  1/Zeta[s] = Sum_{n>=1} MoebiusMu[n] / n^s
```

reaches that after n^(k+1) > 2^q_k: for the large k that dominate the cost

```text
one or two corrections (n = 2 is an exact shift).  Only small k, where that
```

Dirichlet series would be long, call mpfr_zeta_ui -- at q_k bits, not W.

Evaluation by argument class:

```text
  RiemannR[1] = 1 exactly; any other exact argument stays unevaluated (as in
    the reference: RiemannR[2], RiemannR[0], RiemannR[x]).
  machine real x >= 1/e   ->  rr_machine_real: the Gram series in double-
    double (t_k and the partial sum), shared with the NDArray / packed map
    and Compile[]; 1/e is where the alternating series starts to cancel.
  machine complex x, |Log x| <= 3/2  ->  rr_machine_complex, the same.
  any other machine argument  ->  the MPFR path at 53 bits, rounded.
  MPFR real / complex     ->  the MPFR path at the argument's precision.
  0. -> 0. (the limit x -> 0+).
```

Attributes: Listable, NumericFunction, Protected.

## Implementation notes

**Algorithm.** All evaluation uses the Gram series in `L = Log x`, `R(x) = 1 + Sum_k L^k/(k k! Zeta[k+1])`. It is entire in `L`, so it converges for every `x != 0`, complex `x` included (through the principal `Log`). The derivative `R'(x)` comes out of the same pass. `builtin_riemannr` sends machine real `x >= 1/e` to `sf_riemannr_r` and machine complex `x` with `|Log x| <= 3/2` to `sf_riemannr_c`. Both run `rr_gram_dd`, the series in double-double arithmetic (`rr_dd_*`, `rr_two_prod`), which is the same kernel the NDArray/packed map and `Compile[]` use. Other machine arguments, and every MPFR argument, take `rr_numeric` → `rr_eval_mpfr`. For `L < 0` the terms alternate and cancel catastrophically (they reach `10^14820` at the largest zero of R). That path therefore sizes its working precision from the largest term, and recomputes with more guard bits when the answer comes out smaller than its error budget. In `rr_gram_mpfr`, the factor `1/Zeta[k+1]` comes from a short Möbius Dirichlet series, accurate only to the absolute accuracy each term needs (`rr_mu_sieve`). Small `k` instead call `mpfr_zeta_ui`. `RiemannR[1] = 1` and `RiemannR[Infinity] = Infinity`. Any other exact argument stays unevaluated. `Derivative[1][RiemannR]` at an inexact point evaluates through ``Internal`RiemannRPrime`` (`builtin_riemannr_prime`), which gives `FindRoot` an analytic Newton step.

**Data structures.** An `rr_dd` (hi/lo double pair) on the machine path, MPFR real/imaginary accumulators on the arbitrary-precision path, a Möbius sieve table, and a one-entry memo (`rr_memo_get`/`rr_memo_put`) holding the value and derivative at the last point.

**Complexity / limits.** About `|L| + p` terms. For `0 < x < 1` the working precision grows like `|L| log2 e` extra bits.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [NDArray](../../linear-algebra/NDArray/), [Compile](../../control-flow/Compile/), [Derivative](../../calculus/Derivative/), [FindRoot](../../calculus/FindRoot/)

- J. P. Gram, "Undersøgelser angaaende Mængden af Primtal under en given Grænse" (1884): the Gram series for R(x).
- Source: [`src/special_functions/riemannr.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/riemannr.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_riemannr.c`](https://github.com/stblake/mathilda/blob/main/tests/test_riemannr.c)

## Notes & additional examples

### Notes

- `RiemannR[x]` is Riemann's prime-counting approximation Σ μ(k)/k Li(x^(1/k)), evaluated through the Gram series 1 + Σ (log x)^k/(k k! ζ(k + 1)).
- `RiemannR[1] = 1`. Other exact arguments (`RiemannR[2]`, `RiemannR[x]`) stay unevaluated.
- For 0 < x < 1 the series cancels heavily. The arbitrary-precision path adds guard bits adaptively, so the result keeps full relative accuracy.
- Attributes: `Listable`, `NumericFunction`, `Protected`. The machine kernel is shared with packed arrays and `Compile[]`.

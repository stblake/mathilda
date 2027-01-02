# NSum

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`NSum[f, {i, imin, imax}]`**

gives a numerical approximation to the sum of f for i from imin to imax.

**`NSum[f, {i, imin, imax, di}]`**

uses step di. imax may be Infinity. NSum\[f, {i, ...}, {j, ...}, ...\] evaluates a multidimensional sum (an inner bound may depend on an outer index). The index is localised (HoldAll). Method -\> Automatic picks Euler-Maclaurin for a monotone series whose summand extends off the integers, the Cohen-Villegas-Zagier method for alternating series, and Wynn's epsilon (partial-sum acceleration) otherwise, with Levin's u-transform as a last resort; an integer-only summand such as 1/Prime\[n\], or a step function of the index such as t\[Round\[n\]\], cannot use Euler-Maclaurin (it has no smooth continuous tail): one that follows a smooth law is summed by Levin's u-transform, one smooth on geometric blocks b^(k-1) \<= n \< b^k (digit or bit lengths) block by block, and any other is extrapolated. Large finite sums use the difference of two infinite tails. Method -\> "Levin" forces Levin's transformation ("LevinU" | "LevinT" | "LevinV" select the u/t/v variant). Machine or arbitrary precision via WorkingPrecision.

<details>
<summary>Notes</summary>

Options: Method (Automatic | EulerMaclaurin | AlternatingSigns | WynnEpsilon | "Levin"), WorkingPrecision (default MachinePrecision), NSumTerms (head terms summed explicitly, default 15), NSumExtraTerms, WynnDegree, VerifyConvergence (default True; a divergent sum gives ComplexInfinity), AccuracyGoal, PrecisionGoal.

</details>

## Examples (24)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (6)

```mathematica
In[1]:= NSum[1/i^2, {i, 1, Infinity}] - Pi^2/6 // N
Out[1]= 2.22045*^-16

In[2]:= NSum[1/2^i, {i, 0, Infinity, 2}]
Out[2]= 1.33333

In[3]:= NSum[Log[x]/x^(2 + 2 I), {x, 1, Infinity}]
Out[3]= -0.182175 - 0.136618*I

In[4]:= NSum[1/i^2, {i, 100, 10^6}]
Out[4]= 0.0100492

In[5]:= NSum[(-1)^n (2/n)^k/k^2, {n, 2, Infinity}, {k, 1, n}]
Out[5]= 0.770188

In[6]:= NSum[2^i, {i, 0, Infinity}] NSum::div: the sum does not appear to converge
Out[6]= Optional[ComplexInfinity, appear converge does not sum the to]
```

### Options (4)

```mathematica
In[7]:= NSum[(-5)^i/i!, {i, 0, Infinity}, NSumTerms -> 25] - Exp[-5]
Out[7]= 1.43809*^-15

In[8]:= NSum[1/n^(11/10), {n, 1, Infinity}, WorkingPrecision -> 40] - Zeta[11/10]
Out[8]= 0.*^-38

In[9]:= NSum[(-1)^x/(1 + (x - 12)^2), {x, 0, Infinity}, Method -> "AlternatingSigns", WorkingPrecision -> 30]
Out[9]= 0.275193859413953039568971561590

In[10]:= NSum[1/n^2, {n, 1, Infinity}, Method -> "Levin", WorkingPrecision -> 30]
Out[10]= 1.64493406684822643647241516665
```

### Applications (14)

Close to Pi^2/6

```mathematica
In[11]:= NSum[1/n^2, {n, 1, Infinity}]
Out[11]= 1.64493
```

Only odd n: step 2

```mathematica
In[12]:= NSum[1/n^3, {n, 1, Infinity, 2}]
Out[12]= 1.0518
```

Both directions: Pi Coth[Pi]

```mathematica
In[13]:= NSum[1/(n^2 + 1), {n, -Infinity, Infinity}]
Out[13]= 3.15335
```

A double sum

```mathematica
In[14]:= NSum[1/(i + j)^4, {i, 1, Infinity}, {j, 1, Infinity}]
Out[14]= 0.119734
```

A long finite sum

```mathematica
In[15]:= NSum[1/k, {k, 1, 10^8}]
Out[15]= 18.9979
```

An oscillating series: (Pi - 1)/2

```mathematica
In[16]:= NSum[Sin[n]/n, {n, 1, Infinity}]
Out[16]= 1.0708
```

A sum over the primes

```mathematica
In[17]:= NSum[1/Prime[k]^2, {k, 1, Infinity}]
Out[17]= 0.452247
```

A divergent series gives a message and ComplexInfinity

```mathematica
In[18]:= NSum[1/n, {n, 1, Infinity}]
Out[18]= ComplexInfinity
```

The number E to 30 digits

```mathematica
In[19]:= NSum[1/n!, {n, 0, Infinity}, WorkingPrecision -> 30]
Out[19]= 2.71828182845904523536028747135
```

Equals -Log[2]

```mathematica
In[20]:= NSum[(-1)^n/n, {n, 1, Infinity}, Method -> "AlternatingSigns"]
Out[20]= -0.693147
```

Add 50 terms before the tail is estimated

```mathematica
In[21]:= NSum[1/n^2, {n, 1, Infinity}, Method -> "EulerMaclaurin", NSumTerms -> 50]
Out[21]= 1.64493
```

A geometric series

```mathematica
In[22]:= NSum[(2/3)^n, {n, 0, Infinity}, Method -> "WynnEpsilon", NSumExtraTerms -> 20]
Out[22]= 3.0
```

Without the test a divergent series can get a generalized value

```mathematica
In[23]:= NSum[(-1)^n, {n, 0, Infinity}, VerifyConvergence -> False]
Out[23]= 0.5
```

The exact sum, for comparison

```mathematica
In[24]:= N[Sum[1/n^2, {n, 1, Infinity}]]
Out[24]= 1.64493
```

## Algorithm

```text
nsum.c — NSum[f, {i, imin, imax (, di)}, opts]   (see nsum.h)
```

Strategy -------- NSum holds its arguments, evaluates the iterator bounds, then Block-localises

```text
the index and evaluates the summand once per term.  Terms are reindexed to
```

k = 0, 1, 2, … with the actual index value x_k = imin + k·di, so a step di is handled uniformly and multidimensional sums fall out by making the summand of the outer sum an inner NSum[...] (HoldAll + localisation lets a dependent inner bound such as {k,1,n} see the bound outer index).

Methods are layered on one term machinery, machine and MPFR, real and

```text
complex.  A finite range is never extrapolated (ns_finite: compensated direct
summation, then a verified finite Euler–Maclaurin estimate).  An infinite
```

range is dispatched to Euler–Maclaurin, Cohen–Villegas–Zagier, Wynn epsilon or Levin (shared seqaccel kernels), after the Dirichlet, fast-decay and phase-split front ends.

Memory: receives `res` owned by the evaluator; returns a fresh Expr* on

```text
success or NULL (unevaluated).  Never frees `res`.  Every temporary index
```

binding is removed on all return paths.

## Implementation notes

**Algorithm.** An infinite sum is first tested for convergence, with the tests of `Sum` and then from sampled terms. `Automatic` then tries these in turn: direct addition for terms that fall geometrically, a closed form for sums over primes and for arithmetic functions, and a split into oscillating parts that are summed by a rotated Abel-Plana integral. The rest goes to `ns_choose_method`. Alternating terms use the Cohen-Villegas-Zagier weights. Smooth monotone terms use the Euler-Maclaurin formula, with a double-exponential integral for the tail and derivatives from `D` or from samples on a circle. Everything else uses Wynn's epsilon algorithm, with Levin's transformation as the last resort. Terms that exist only at integers never use Euler-Maclaurin.

A finite sum is added directly with compensated summation. A very long one uses Euler-Maclaurin twice with different splits and is accepted only if both agree.

**Data structures.** Arrays of partial sums, in complex doubles or MPFR numbers. Terms are compiled when possible. Inner sums of a multiple sum are nested `NSum` calls.

**Complexity / limits.** Extrapolation costs the square of the number of partial sums, at most 64. A feature narrower than the sampling can be missed. The attribute is `Protected`.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [Gamma](../../special-functions/Gamma/), [Binomial](../../arithmetic/Binomial/), [Sum](../../calculus/Sum/), [Infinity](../../mathematical-constants/Infinity/), [Block](../../scoping-constructs/Block/), [Chop](../../elementary-functions/Chop/), [Integrate](../../calculus/Integrate/), [Pi](../../mathematical-constants/Pi/)

- H. Cohen, F. Rodriguez Villegas, D. Zagier, Convergence acceleration of alternating series, Experiment. Math. 9 (2000) 3-12.
- D. Levin, Development of non-linear transformations for improving convergence of sequences, Internat. J. Comput. Math. 3 (1973) 371-388.
- P. Wynn, On a device for computing the e_m(S_n) transformation, MTAC 10 (1956) 91-96.
- Source: [`src/numerical_calculus/nsum.c`](https://github.com/stblake/mathilda/blob/main/src/numerical_calculus/nsum.c)
- Specification: [`docs/spec/builtins/numerical-calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/numerical-calculus.md)
- Tests: [`tests/test_accuracygoal.c`](https://github.com/stblake/mathilda/blob/main/tests/test_accuracygoal.c)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_audit_numerical_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_numerical_calculus.c)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)

## Notes & additional examples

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

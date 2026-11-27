# Parallel integration over a mixed tower

`Method -> "ParallelMixedTower"` is Mathilda's **parallel Risch–Norman
integrator over a simple radical sitting anywhere in a tower of logarithms,
exponentials and tangents**. It writes the whole integrand in one differential
field, guesses the shape of the antiderivative from the denominator and the
kernels, and finds every unknown coefficient in **one linear solve**:

```mathematica
In[1]:= Integrate[Sqrt[Tan[x]], x, Method -> "ParallelMixedTower"]
Out[1]= -x/Sqrt[2] + Sqrt[2] ArcTan[-1 + Sqrt[2] Sqrt[Tan[x]]] + Log[1 - Sqrt[2] Sqrt[Tan[x]] + Tan[x]]/(2 Sqrt[2]) - Log[1 + Sqrt[2] Sqrt[Tan[x]] + Tan[x]]/(2 Sqrt[2])

In[2]:= Integrate[1/(x Log[x + Sqrt[x^2 + 1]]), x, Method -> "ParallelMixedTower"]
Out[2]= Integrate[1/(x Log[x + Sqrt[1 + x^2]]), x, Method -> "ParallelMixedTower"]
```

The second result is not a give-up. The method has **proved** that
\(1/(x \log(x + \sqrt{x^2+1}))\) has no elementary antiderivative. It found a
residue \(\sqrt{1+x^2}/x\) that is not a constant (§5), and it issues
`Integrate::nonelem`.

The two integrands fall outside the classical decision procedures. A radical of a
tangent is neither a purely algebraic function (Trager's setting) nor a radical
over a plain \(\log\)/\(\exp\) tower. In \(\log(x+\sqrt{x^2+1})\) the logarithm
sits *above* the radical, and its derivative \(1/\sqrt{x^2+1}\) lives in the
algebraic extension. Such towers, where the radical and the transcendental
generators are interleaved in either order, are **mixed towers**. The classical
Risch–Norman method (Norman and Moore; Bronstein's `pmint`) works over purely
transcendental towers and has no residue theory, so it can neither find the
logarithmic part reliably nor prove non-elementarity. This method extends it to
one simple radical \(y^m = q\) in the tower and adds the valuation and residue
theory. The result can then answer "not elementary" as a theorem, not as a
failure.

---

## 1. The mathematical idea

### Mixed towers

Let \(K = \mathbb{C}(x, t_1, \dots, t_n)\) be a tower in which each \(t_i\) is a
logarithm (\(Dt_i = Da/a\)), an exponential (\(Dt_i = t_i\,Da\)) or a tangent
(\(Dt_i = (1+t_i^2)\,Da\)) of an element of the field built so far. Over \(K\)
adjoin one **simple radical**

\[
L = K(y), \qquad y^m = q, \quad q \text{ squarefree (or } m\text{-th-power-free) in the generators.}
\]

"Mixed" means that a generator may be defined *after* \(y\), so its derivative
may involve \(y\): for \(t = \log(x + y)\) with \(y^2 = x^2+1\) one has
\(Dt = 1/y = y/(1+x^2)\). Elements of \(L\) are stored as pairs
\(a + b\,y\) (for \(m = 2\)) or as \(m\)-tuples on Trager's integral basis
\(w_i = y^i/E_i\) (for \(m \ge 3\)).

### Liouville's theorem over \(L\)

If \(f \in L\) has an elementary antiderivative, then

\[
\int f = v_0 + \sum_k c_k \log v_k,
\qquad v_0, v_k \in \bar{\mathbb{Q}}L,\; c_k \in \bar{\mathbb{Q}} .
\]

The *parallel* method treats all generators at once. It does not recurse down
the tower one generator at a time. It fixes a common denominator \(D_v\) for
\(v_0\), bounds the degree of its numerator in every generator, collects a finite
list of candidate logands \(v_k\), and reads
\(Dv_0 + \sum c_k Dv_k/v_k = f\) as a **linear system** in the unknown
numerator coefficients and the \(c_k\).

### Normal and special primes

The difficulty is in choosing \(D_v\) and the logands correctly. For a
height-one prime \(P\) over an irreducible polynomial \(p\), let \(\eta_P\) be the
pole order of the derivation at \(P\), and let \(\delta_P = 1 + \eta_P\). The prime
is **normal** when the uniformiser \(\pi\) satisfies \(v_P(D\pi) = -\eta_P\). At a
normal prime the *valuation lemma*

\[
v_P(Dg) = v_P(g) - \delta_P \qquad (v_P(g) \ne 0)
\]

holds. Two consequences follow from it.

- A pole of \(f\) of order \(k > \delta_P\) forces a pole of order
  \(k - \delta_P\) in \(v_0\). This is the **Hermite part** of \(D_v\), and it
  needs no guessing.
- A pole of order exactly \(\delta_P\) is **logarithmic**. Its residue
  \(\tau_P = e_P\,(f\,p/Dp)|_P\) must be a constant, and it becomes the
  coefficient of \(\log\) of a function vanishing at \(P\).

A **special** prime is one where \(D\pi\) vanishes too deeply: for example
\(t\) over an exponential, or \(1 + t^2\) over a tangent. There the lemma fails,
and the prime enters the ansatz twice: as a denominator factor with a *guessed*
exponent, and as a candidate logand with an unknown coefficient.

### The three certificates

The method proves non-elementarity in exactly three ways:

1. **Residue certificate** (Prop. 9.2(a)): a residue \(\tau_P\) at a normal prime
   is certified *not constant*. Liouville then forbids every elementary
   antiderivative.
2. **Holomorphic-remainder certificate** (Prop. 9.2(b)): the linear system is
   inconsistent *at proved degree bounds*, with a complete logand set and a
   residual that has been verified residue-free. On a curve, this says that a
   differential of the second kind is not exact.
3. **Non-torsion certificate** (Prop. 9.4): a residue divisor on the curve
   \(y^2 = q\) has orders in the Jacobians over two primes \(\mathbb{F}_p\)
   that no finite order is compatible with. So no multiple of it is principal,
   and the logarithmic part cannot be realised.

### References

1. S. Blake, *Parallel Integration over Simple Radical Extensions II: Mixed
   Towers* (preprint), Algorithm 4. The proposition numbers cited on this page
   and in the code refer to this paper. Part I covers the purely algebraic
   case: the Trager basis and the degree bounds of Prop. 9.2(b).
2. A. C. Norman, P. M. A. Moore, *Implementing the new Risch integration
   algorithm*, Proc. 4th Int. Colloquium on Advanced Computing Methods in
   Theoretical Physics, Marseille, 1977. This paper introduced the parallel
   ansatz.
3. J. H. Davenport, *On the parallel Risch algorithm (I)*, EUROCAM '82, LNCS 144
   (1982), 144–157.
4. M. Bronstein, *Structure theorems for parallel integration*, Journal of
   Symbolic Computation **42** (2007), 757–769. This paper describes the special
   polynomials and `pmint`.
5. B. M. Trager, *Integration of Algebraic Functions*, PhD thesis, MIT, 1984.
   It covers the integral basis, residues on curves and torsion.
6. M. Bronstein, *Symbolic Integration I: Transcendental Functions*, 2nd ed.,
   Springer, 2005. §2.8 gives Rioboo's real form of the logarithmic part.
7. R. H. Risch, *The problem of integration in finite terms*, Trans. AMS
   **139** (1969), 167–189.

---

## 2. Entry points and the C gate

The package is `src/internal/mixed/ParallelMixed.m` (context `ParallelMixed``).
It is loaded lazily the first time the method is reached. Its surface entry
point is `ParallelMixed`ParallelIntegrateMixed[f, x]`. It returns one of three
things: an antiderivative, `{"not elementary", ...}`, or
`{"failed", reason, ...}`. The C builtin `builtin_integrate_pmt`
(`src/calculus/integrate.c`) registers this as `Integrate`ParallelMixedTower`.
The qualified symbol shows the raw verdict:

```mathematica
In[3]:= Integrate`ParallelMixedTower[1/(x Log[x + Sqrt[x^2 + 1]]), x]
Out[3]= {"not elementary", Log[x + Sqrt[1 + x^2]], Sqrt[1 + x^2]/x}
```

This verdict reads: at the prime \(\log(x+\sqrt{1+x^2})\) the residue is
\(\sqrt{1+x^2}/x\), which is not a constant. `builtin_integrate_pmt` announces
`Integrate::nonelem` whenever the result is tagged `"not elementary"`. It
suppresses all other package messages, guards against re-entry
(`tc_async_region_active`), and runs the call under
`integrate_method_eval_guarded`. That guard converts a FLINT exception or a
`$RecursionLimit` overflow into a `{"failed", "internal error: ..."}` tuple, so
neither can pass for an answer.

The stage wrapper `try_parallelmixedtower` applies two structural gates before
it calls the package. Both apply to `Method -> "ParallelMixedTower"` as well as
to the cascade:

- `pmt_is_rational_structure`: a pure rational function is the job of
  `BronsteinRational`, so it is declined;
- `pmt_has_foreign_kernel`: any head outside the elementary set, such as
  `BesselJ` or an unknown `g[Cos[x]]`, is declined. The package once treated
  such a kernel as a constant and returned a wrong answer.

```mathematica
In[4]:= Integrate[x^2 + 1, x, Method -> "ParallelMixedTower"]
Out[4]= Integrate[1 + x^2, x, Method -> "ParallelMixedTower"]

In[5]:= Integrate`ParallelMixedTower[x^2 + 1, x]
Out[5]= 1/3 (3 x + x^3)
```

The wrapper also discards any `List` result, any result that mentions a symbol
absent from the input (`pmt_leaks_symbol`, which catches an escaped `Module`
local), and any result that still contains the worker's own head.

---

## 3. Stage one: preprocessing and `BuildTower`

`pmtSurfaceBody` tries several cheap exact reductions before it builds a tower:

1. **`XPowerReduce`**: if \(f = x^{k-1} g(x^k)\) with a radical, then
   \(\int f = G(x^k)/k\).
2. **Kernel substitutions**: `KernelSubstitution` handles \(u = e^x\),
   \(u = \sin x\), \(u = \cos x\), \(x = u^k\), \(x = e^u\) (a radical of
   \(\log\)) and \(x = \tan u\) (a radical of \(\arctan\)). Each is a
   differential-field isomorphism, so a certificate for the image is a
   certificate for \(f\). `ConicPowerSubstitution` and `MonomialSubstitution`
   are tried as well. The image goes to the `kummerIntegrators` (Trager first,
   then this method), or first to `BronsteinRational` when the image is rational.
3. **The Kummer split** (`KummerSplit`/`KummerIntegrate` in
   `KummerRadicals.m`): an integrand with several flat radicals is written as
   \(\sum g_j M_j\), where each \(M_j\) is a radical monomial. Each Kummer class
   is then integrated through one radical.

Only after these does `BuildTower` construct the field, working innermost-first.
`Log`, `Exp` and `Tan` become generators. A root whose base is linear in a
generator with a constant coefficient is **flattened** into a new generator
(Lemma 3.2). The one remaining root of a polynomial becomes the radical
\(y^m = q\). The result is `{T, {f0, f1}, back, Y}`: the tower, the integrand as
a pair \(f_0 + f_1 y\), the back-substitution rules, and the formal symbol for
\(y\). A radical over a logarithm:

```mathematica
In[6]:= ParallelMixed`BuildTower[Log[x]/(x Sqrt[1 + Log[x]^2]), x]
Out[6]= {<|"gens" -> {x, t47}, "derivs" -> {{1, 0}, {1/x, 0}}, "q" -> 1 + t47^2, "m" -> 2, "n" -> 2, "E" -> {1, 1}, "Dy" -> {0, t47/((1 + t47^2) x)}, "Dw" -> {{0, 0}, {0, t47/((1 + t47^2) x)}}|>, {0, t47/((1 + t47^2) x)}, {t47 -> Log[x], Y46 -> Sqrt[1 + t47^2]}, Y46}
```

Here the radical \(y^2 = 1 + t^2\) sits *over* \(t = \log x\). In the next
example the order is reversed: an arctangent sits above a radical, and its
derivative pair `{0, ...}` is a multiple of \(y\). This is the mixed case proper:

```mathematica
In[7]:= ParallelMixed`BuildTower[ArcTan[x Sqrt[1 - x^2]], x]
Out[7]= {<|"gens" -> {x, t51}, "derivs" -> {{1, 0}, {0, (1 - 2 x^2)/((-1 + x^2) (-1 - x^2 + x^4))}}, "q" -> 1 - x^2, "m" -> 2, "n" -> 2, "E" -> {1, 1}, "Dy" -> {0, x/(-1 + x^2)}, "Dw" -> {{0, 0}, {0, x/(-1 + x^2)}}|>, {t51, 0}, {t51 -> ArcTan[x Y49], Y49 -> Sqrt[1 - x^2]}, Y49}
```

A root of a generator is flattened rather than kept as a radical. For
\(\sqrt{\tan x}\), \(u = \sqrt{t}\) has \(Du = (1+u^4)/(2u)\), and the tower is
purely transcendental (`"q" -> None`). For \(\sqrt{x + \sqrt x}\), \(x\) itself
is replaced by \(u^2\), and the radical \(y^2 = u + u^2\) is a conic over
\(\mathbb{Q}(u)\):

```mathematica
In[8]:= ParallelMixed`BuildTower[Sqrt[Tan[x]], x]
Out[8]= {<|"gens" -> {x, u55}, "derivs" -> {{1, 0}, {(1 + u55^4)/(2 u55), 0}}, "q" -> None, "m" -> 1, "n" -> 2, "E" -> {1, 1}|>, {u55, 0}, {t53 -> Tan[x], u55 -> Sqrt[t53]}, Y52}

In[9]:= ParallelMixed`BuildTower[Sqrt[x + Sqrt[x]], x]
Out[9]= {<|"gens" -> {u58}, "derivs" -> {{1/(2 u58), 0}}, "q" -> u58 + u58^2, "m" -> 2, "n" -> 2, "E" -> {1, 1}, "Dy" -> {0, (1 + 2 u58)/(4 u58^2 (1 + u58))}, "Dw" -> {{0, 0}, {0, (1 + 2 u58)/(4 u58^2 (1 + u58))}}|>, {0, 1}, {u58 -> Sqrt[x], Y56 -> Sqrt[u58 + u58^2]}, Y56}
```

!!! note "The structure theorem is on by default"
    `ParallelIntegrateMixed` passes `"StructureTheorem" -> True` to
    `BuildTower`, so a generator that is algebraically dependent on earlier
    ones (\(e^{2x}\) beside \(e^x\), \(\log x^2\) beside \(\log x\)) is rewritten,
    not adjoined. Over a dependent tower every residue argument is vacuous. The
    source records four false certificates, all fixed by this default.

---

## 4. Stage two: the pair form and its retry ladder

`ParallelIntegrateMixed[{f0, f1}, T]` integrates over a tower you supply. You
can build one by hand with `Tower[gens, derivs, q, m]`:

```mathematica
In[10]:= T = ParallelMixed`Tower[{x, t}, {{1, 0}, {1/x, 0}}]
Out[10]= <|"gens" -> {x, t}, "derivs" -> {{1, 0}, {1/x, 0}}, "q" -> None, "m" -> 1, "n" -> 2, "E" -> {1, 1}|>

In[11]:= ParallelMixed`ParallelIntegrateMixed[{1/(x t), 0}, T]
Out[11]= Log[t]

In[12]:= ParallelMixed`ParallelIntegrateMixed[{1/(x t^2), 0}, T]
Out[12]= -1/t
```

In `In[11]` the prime \(t\) is normal with \(\delta = 1\). The pole is simple,
the residue is \(1\), and the logand is \(t\). In `In[12]` the double pole is
deeper than \(\delta\), so \(t\) goes into the Hermite denominator.

`iParallelIntegrateMixed` controls a **retry ladder** around the core
`iPIM`:

0. A single generator \(g\) with \(Dg = r(g) \ne 1\) is rescaled to \(d/dg\)
   (Lemma 3.4). A conic with an algebraic pole prime, or one over
   \(\mathbb{Q}(\text{params})\), is parametrised first (`ConicToLine`).
1. The base run, with the special primes over \(\mathbb{Q}\).
2. If the special exponents were guessed (`"guess"` in the failure), the run is
   retried with `"SpecialExponent"` 1 and 2.
3. A conic with a rational point is parametrised away.
4. **`"SplitSpecials"`**: every special prime of degree \(\ge 2\) is split into
   its linear factors over \(\bar{\mathbb{Q}}\), each with its own coefficient,
   and steps 1–2 are repeated.
5. A quartic radicand that blocks realisation is moved to its cubic model
   (`QuarticToCubic`).

The analysis of Steps 1–14 (`AnalyseSteps`) is memoised by `Hash[{f, T}]`, so
each rung of the ladder re-enters at the ansatz (Step 15).

---

## 5. Stage three: classification, residues, certificates

`AnalyseSteps` factors the denominator. For each prime it calls
`ClassifyPrime[T, p]`, which returns `{branch, eta, delta, special}`. Take the
tower of `In[2]`, and the radical's own derivative \(Dy = (x/(1+x^2))\,y\)
computed by `TowerD`:

```mathematica
In[13]:= T3 = First[ParallelMixed`BuildTower[1/(x Log[x + Sqrt[x^2 + 1]]), x]]
Out[13]= <|"gens" -> {x, t68}, "derivs" -> {{1, 0}, {0, 1/(1 + x^2)}}, "q" -> 1 + x^2, "m" -> 2, "n" -> 2, "E" -> {1, 1}, "Dy" -> {0, x/(1 + x^2)}, "Dw" -> {{0, 0}, {0, x/(1 + x^2)}}|>

In[14]:= ParallelMixed`TowerD[T3, {0, 1}]
Out[14]= {0, x/(1 + x^2)}

In[15]:= ParallelMixed`ClassifyPrime[T3, Last[T3["gens"]]]
Out[15]= {False, 0, 1, False}
```

The prime \(t\) is unramified, normal, and has \(\delta = 1\). The integrand
\(1/(x t)\) has a simple pole there, with residue
\(\tau = f\,t/Dt = (1/x)\cdot y = \sqrt{1+x^2}/x\).

On the \(\sqrt{\tan x}\) tower, the prime \(u\) is normal with \(\delta = 2\),
because \(Du\) has a pole at \(u\). The prime \(1 + u^4\) is **special**,
because \(D(1+u^4) = 2u^2(1+u^4)\) is divisible by it:

```mathematica
In[16]:= Ts = First[ParallelMixed`BuildTower[Sqrt[Tan[x]], x]]; u = Last[Ts["gens"]];

In[17]:= ParallelMixed`ClassifyPrime[Ts, u]
Out[17]= {False, 1, 2, False}

In[18]:= ParallelMixed`ClassifyPrime[Ts, 1 + u^4]
Out[18]= {False, 0, 1, True}
```

At each normal prime, residues are computed on every sheet (`PointsOver`,
`ReduceAt`). Primes of degree \(> 4\) are handled in the residue field
\(K[g]/(p)\) (`ResidueClasses`), and deeper poles through `CanonicalResidueField`
and `DeepResidues`. Each residue is then passed to **`CertifyNonconstant`**.
This decision is exact. It reduces \(\tau\) to \((a + b\sqrt A)/D_0\) and asks
whether \(b = 0\) and \(a/D_0\) is free of the generators. With algebraic-number
coefficients it decides by `RootReduce` of the partial derivatives. A constant
in disguise must never count as an obstruction:

```mathematica
In[19]:= ParallelMixed`CertifyNonconstant[Sqrt[1 + x^2]/x, {x}]
Out[19]= True

In[20]:= ParallelMixed`CertifyNonconstant[(x + Sqrt[x^2 + 1]) (x - Sqrt[x^2 + 1]), {x}]
Out[20]= False
```

`True` throws `{"not elementary", p, tau}`, which is the certificate of `In[3]`.
`Undecided` (for example, two different algebraic functions) throws a
`{"failed", "residue constancy undecided", ...}` tuple. Constant residues are
**realised** as logands. Equal residues on all sheets give \(\log p\). Unequal
residues give the quadratic *y-split* \(2a g + b \mp s y\) when
\(\operatorname{disc} = s^2 q\), or `RealisePoints`/`RealiseClassAny` by Hensel
lifting. A residue divisor that is not principal goes to the torsion machinery.
On an elliptic model the order is found by division polynomials
(`TorsionRealise`). Before that, `NontorsionDivisor` tries to prove by reduction
mod \(p\) that no order exists, which is certificate 3.

After the primes, the step adds three further kinds of candidate logand:

- the **tower specials** found in the derivations themselves (Theorem 6.1);
- the **fundamental unit** of an even-degree radicand, from the continued
  fraction of \(\sqrt q\) (`FundamentalUnit`). When that search is inconclusive,
  `NontorsionCertificate` may prove that no unit exists;
- the hypertangent place at infinity (`VinftyResidue`).

The residual \(f - \sum \tau\,Du/u\) is formed and passed to the ansatz.

---

## 6. Stage four: the ansatz and the linear solve

`PlaceBounds` implements Algorithm 6. It gives the special exponents and the
degree bound of the numerator in each generator. Each bound is *proved* where
Prop. 8.11 applies, and is otherwise the classical guess (maximal degree + 2,
raised on retry). The ansatz is

\[
v_0 = \frac{\sum_{\mathbf{k}} c_{\mathbf{k}}\, \mathbf{g}^{\mathbf{k}}}{D_v}
\ \text{(per coordinate on } \{1, y\}\text{)},
\qquad
\int f = v_0 + \sum \tau_i \log u_i + \sum \gamma_j \log \varepsilon_j + \sum \beta_k \log p_k ,
\]

with unknown \(c_{\mathbf k}\), unit coefficients \(\gamma_j\) and special-logand
coefficients \(\beta_k\). `AnsatzSystem` assembles the system over **one number
field**. `ToNumberField` maps all algebraic constants into
\(\mathbb{Q}(\theta)\), and the matrix is read off monomial by monomial and row
reduced exactly. No `Together` or `Solve` ever sees an unknown next to a `Root`
object.

An empty solution set at proved bounds, with a complete logand set and a
residual that `VerifiedResidueFree` (or `ResidueFree` on a single curve) shows to
be residue-free, is certificate 2. Without those conditions the step returns
`{"failed", "no solution within bounds", bounds}`. That tuple carries the tags
`"splittable"` and `"guess"` that select the next rung of §4. On
\(\sqrt{\tan x}\) the rung that matters is the split of \(1 + u^4\) over
\(\bar{\mathbb Q}\). Without it the ansatz has no solution:

```mathematica
In[21]:= ParallelMixed`ParallelIntegrateMixed[Sqrt[Tan[x]], x, "SplitSpecials" -> False]
Out[21]= {"failed", "no solution within bounds", {1, 0}}
```

---

## 7. Stage five: real form, back-substitution, verification

`LogToReal` (`logrewrite.m`) applies Rioboo's method. It collapses conjugate
pairs \((c, u), (\bar c, \bar u)\) into a real \(\log\) plus arctangents of
polynomials, and \(\sqrt p\)-conjugate pairs into `ArcTanh`. The rewrite runs
under `$RewriteBudget`, and if the budget runs out the complex logarithms are
kept. The back rules then restore the surface expressions.

The **verify-or-decline gate** `branchUnit` follows. The answer is accepted only
if `PossibleZeroQ[D[surf, x] - u f, Assumptions -> Element[x, Complexes]]` holds
for one global unit \(u \in \{1, -1, i, -i\}\). Such a unit absorbs the choice of
sheet for the formal \(y\). If no unit passes, the gate retries with the
integrand's own radicals in place of the principal \(\sqrt q\), and then with the
conjugate embedding \(i \mapsto -i\). The gate declines in three cases: a sign
that flips between regions, a verification that runs out of budget, and an answer
that contains `Hold` or an escaped `Temporary` symbol. Finally,
`pmtConfirmCertificate` keeps a certificate only when it is safe. It withholds
one over number-field constants. When the integrand has more than one
transcendental generator, it requires independent confirmation:
`Risch`ElementaryIntegralQ` for a radical-free integrand, or
`Bronstein`BronsteinIntegrate` when a radical is present.

---

## 8. Worked examples, easy to hard

Transcendental towers with no radical. These are the classical Risch–Norman
cases:

```mathematica
In[22]:= Integrate[x Log[x], x, Method -> "ParallelMixedTower"]
Out[22]= 1/4 (-x^2 + 2 x^2 Log[x])

In[23]:= Integrate[1/(x Log[x]), x, Method -> "ParallelMixedTower"]
Out[23]= Log[Log[x]]

In[24]:= Integrate[(Log[x] - 1)/Log[x]^2, x, Method -> "ParallelMixedTower"]
Out[24]= x/Log[x]
```

A radical over a transcendental generator, and a generator over a radical:

```mathematica
In[25]:= Integrate[Log[x]/(x Sqrt[1 + Log[x]^2]), x, Method -> "ParallelMixedTower"]
Out[25]= Sqrt[1 + Log[x]^2]

In[26]:= Integrate[Exp[x] Sqrt[1 + Exp[2 x]], x, Method -> "ParallelMixedTower"]
Out[26]= 1/2 E^x Sqrt[1 + E^(2 x)] + 1/2 Log[E^x + Sqrt[1 + E^(2 x)]]

In[27]:= Integrate[Log[x + Sqrt[x^2 + 1]], x, Method -> "ParallelMixedTower"]
Out[27]= -Sqrt[1 + x^2] + x Log[x + Sqrt[1 + x^2]]

In[28]:= Integrate[1/(x (Log[x]^2 + 1)), x, Method -> "ParallelMixedTower"]
Out[28]= ArcTan[Log[x]]
```

`In[28]` has the special prime \(1 + t^2\) over \(\mathbb{Q}\). Its two
conjugate logands over \(\mathbb{Q}(i)\) are collapsed by `LogToReal` to
`ArcTan[Log[x]]`.

A nested radical, with an explicit check:

```mathematica
In[29]:= F = Integrate[Sqrt[x + Sqrt[x]], x, Method -> "ParallelMixedTower"]
Out[29]= 1/12 Sqrt[Sqrt[x] + x] (-3 + 2 Sqrt[x] + 8 x) + 1/8 Log[1 + 2 Sqrt[x] + 2 Sqrt[Sqrt[x] + x]]

In[30]:= Simplify[D[F, x] - Sqrt[x + Sqrt[x]]]
Out[30]= 0
```

A trigonometric rational. The tower builder's parity rule (an integrand odd in
\(\sin\)) uses \(u = \cos x\), and the image \(1/(u^2-2)\) is rational:

```mathematica
In[31]:= F = Integrate[Sin[x]/(1 + Sin[x]^2), x, Method -> "ParallelMixedTower"]
Out[31]= -ArcTanh[Cos[x]/Sqrt[2]]/Sqrt[2]

In[32]:= Simplify[D[F, x] - Sin[x]/(1 + Sin[x]^2)]
Out[32]= 0
```

A radical nested over a conic radical, closed as a single `ArcTanh`:

```mathematica
In[33]:= F = Integrate[Sqrt[x^2 + x Sqrt[x^2 - 1]]/(x Sqrt[x^2 - 1]), x, Method -> "ParallelMixedTower"]
Out[33]= 2 Sqrt[2] ArcTanh[-Sqrt[2]/(-1 + x + Sqrt[-1 + x^2]) + Sqrt[2 + 2 (x + Sqrt[-1 + x^2])^2]/(Sqrt[2] (-1 + x + Sqrt[-1 + x^2]))]

In[34]:= Simplify[D[F, x] - Sqrt[x^2 + x Sqrt[x^2 - 1]]/(x Sqrt[x^2 - 1])]
Out[34]= 0
```

The hardest example here, at about 3 s, is an arctangent *above* the radical
(the tower of `In[7]`). The residues lie in \(\mathbb{Q}(\sqrt 5, \sqrt{2/5 -
1/\sqrt5}\,)\), and the answer runs to several lines of nested radicals, so here
we show only its structure and its verification. The polynomial part is
\(x \arctan(x\sqrt{1-x^2})\), as integration by parts predicts:

```mathematica
In[35]:= F = Integrate[ArcTan[x Sqrt[1 - x^2]], x, Method -> "ParallelMixedTower"];

In[36]:= F /. ArcTan[x Sqrt[1 - x^2]] -> A // Coefficient[#, A] &
Out[36]= x

In[37]:= PossibleZeroQ[D[F, x] - ArcTan[x Sqrt[1 - x^2]]]
Out[37]= True
```

The classical pseudo-elliptic integral \(\int x/\sqrt{x^4+10x^2-96x-71}\,dx\)
is elementary, with a single logarithm whose logand is a *unit* of degree 8:

```mathematica
In[38]:= Integrate[x/Sqrt[x^4 + 10 x^2 - 96 x - 71], x, Method -> "ParallelMixedTower"]
Out[38]= 1/8 Log[10001 + 3124 x^2 - 1408 x^3 + 54 x^4 - 128 x^5 + 20 x^6 + x^8 + 781 Sqrt[-71 - 96 x + 10 x^2 + x^4] - 528 x Sqrt[-71 - 96 x + 10 x^2 + x^4] + 27 x^2 Sqrt[-71 - 96 x + 10 x^2 + x^4] - 80 x^3 Sqrt[-71 - 96 x + 10 x^2 + x^4] + 15 x^4 Sqrt[-71 - 96 x + 10 x^2 + x^4] + x^6 Sqrt[-71 - 96 x + 10 x^2 + x^4]]
```

### Not elementary: the three certificates

**Residue certificates.** The method finds a non-constant residue at a normal
prime. For \(e^x/x\) the residue at \(x\) is \(e^x\), and for \(1/\log x\) the
residue at \(\log x\) is \(x\):

```mathematica
In[39]:= Integrate`ParallelMixedTower[Exp[x]/x, x]
Out[39]= {"not elementary", x, E^x}

In[40]:= Integrate`ParallelMixedTower[1/Log[x], x]
Out[40]= {"not elementary", Log[x], x}
```

**Prop. 9.2(b) on a curve-free tower.** The system has no solution at proved
bounds, which are listed per generator:

```mathematica
In[41]:= Integrate`ParallelMixedTower[Exp[x^2], x]
Out[41]= {"not elementary", "no solution at proved bounds with a complete logand set and a residue-free residual (Proposition 9.2(b))", {2, 1}}

In[42]:= Integrate`ParallelMixedTower[Sqrt[Log[x]], x]
Out[42]= {"not elementary", "no solution at proved bounds with a complete logand set and a residue-free residual (Proposition 9.2(b))", {3, 1}}
```

**The holomorphic remainder on a curve.** Changing \(-71\) to \(-72\) in
`In[38]` makes the integral non-elementary. The residual is a second-kind
differential that is not exact:

```mathematica
In[43]:= Integrate`ParallelMixedTower[Sqrt[1 + x^3], x]
Out[43]= {"not elementary", "holomorphic remainder: residual second-kind differential is not exact (every bound in force is proved)", {3}}

In[44]:= Integrate`ParallelMixedTower[x/Sqrt[x^4 + 10 x^2 - 96 x - 72], x]
Out[44]= {"not elementary", "holomorphic remainder: residual second-kind differential is not exact (every bound in force is proved)", {0}}
```

A certificate may also come from a preprocessing step. For \(\sqrt{\sin x}\),
`KernelSubstitution` sets \(u = \sin x\). The image has two radicals,
\(\sqrt u\) and \(\sqrt{1-u^2}\). It goes to Trager first, and Trager splits it
by Kummer class and certifies one piece:

```mathematica
In[45]:= Integrate`ParallelMixedTower[Sqrt[Sin[x]], x]
Out[45]= {"not elementary", "Kummer piece: the Hermite remainder has a pole at infinity"}
```

The non-torsion certificate (Prop. 9.4) is exercised in
`tests/test_parallelmixedtower.c` (`test_nontorsion_divisor_certificate`) on
\(y^2 = x^5 + 1\). There the divisor \((1,\sqrt2) - (1,-\sqrt2)\) has orders 25
and 29 over \(\mathbb{F}_7\) and \(\mathbb{F}_{17}\). That computation is
internal and takes a while, so this page does not show it.

### Honest failures

A `{"failed", ...}` tuple proves nothing, and the `Method` surface leaves the
integral unevaluated without a message. There is no partial answer: the method
returns either a complete, verified antiderivative or nothing.

```mathematica
In[46]:= Integrate`ParallelMixedTower[Exp[a x^2], x]
Out[46]= {"failed", "certificate withheld: transcendental constants in the coefficient field", {a}, {"not elementary", "no solution at proved bounds with a complete logand set and a residue-free residual (Proposition 9.2(b))", {2, 1}}}

In[47]:= Integrate`ParallelMixedTower[Exp[x] Log[x], x]
Out[47]= {"failed", "no solution within bounds", {2, 2, 1}}

In[48]:= Integrate`ParallelMixedTower[Log[Log[x]], x]
Out[48]= {"failed", "no solution within bounds", {4, 4, 2}}
```

In `In[46]` the certificate exists but is withheld. The unit and S'-unit
searches are complete only over a number field, and a parameter \(a\) puts the
problem over \(\mathbb{Q}(a)\). `In[47]` and `In[48]` are both non-elementary,
but each has two generators whose bounds are guesses, so neither Prop. 9.2(b)
nor a residue applies. They are honest declines.

---

## 9. Interaction with neighbouring methods

**Earlier stages often answer first.** With `Method -> Automatic`,
`DerivativeDivides` closes \(\sqrt{\tan x}\) by the substitution
\(u = \sqrt{\tan x}\), before this stage runs. Its form differs from `Out[1]`
by a locally constant amount:

```mathematica
In[49]:= Integrate[Sqrt[Tan[x]], x]
Out[49]= ArcTan[-1 + Sqrt[2] Sqrt[Tan[x]]]/Sqrt[2] + ArcTan[1 + Sqrt[2] Sqrt[Tan[x]]]/Sqrt[2] + Log[1 - Sqrt[2] Sqrt[Tan[x]] + Tan[x]]/(2 Sqrt[2]) - Log[1 + Sqrt[2] Sqrt[Tan[x]] + Tan[x]]/(2 Sqrt[2])
```

Weierstrass closes \(\sin x/(1+\sin^2 x)\), and Trager (08b) closes the
\(-71\) pseudo-elliptic integral. This stage is what closes
`ArcTan[x Sqrt[1 - x^2]]` and `In[33]` in the cascade
(`MATHILDA_INTEGRATE_PROFILE=1` shows the stage that closed each one).

**Trager and Bronstein** (08b, 08c) are the complete decision procedures for one
radical over \(\mathbb{C}(x)\) and over a \(\log\)/\(\exp\) tower. They run much
earlier. A certificate from either of them, or from `RischTranscendental`, sets
`cascade_nonelem` and **skips this stage**, because an elementary-only stage
cannot succeed after a proof. In the cascade,
\(1/(x\log(x+\sqrt{x^2+1}))\) is certified by Bronstein and never reaches stage
16. Inside this method, Trager is also the first integrator of each Kummer piece
and of each kernel-substitution image, and Bronstein is the independent
confirmation of a multi-generator certificate (§7).

**GeneralisedGoursat** (stage 17) owns pseudo-elliptic \(F/R^p\) with
\(\deg R \ge 3\). The cascade skips this stage on that shape
(`has_pseudoelliptic_radical`), because its tower search over a genus \(>0\)
curve only grinds there. A pinned `Method -> "ParallelMixedTower"` still runs on
it (`In[38]`, `In[44]`).

**ParallelMixedSpecial** (stage 18, `tasks/parallelmixedspecial.md`) is Part II's
ansatz extended with special-function kernels (Ei, erf, li, the elliptic family).
It shares this package, and it is the last stage of the cascade. The integrands
this method can only decline or certify non-elementary are what that stage
closes:

```mathematica
In[50]:= Integrate[Exp[x] Log[x], x, Method -> "ParallelMixedSpecial"]
Out[50]= -ExpIntegralEi[x] + E^x Log[x]

In[51]:= Integrate[Log[Log[x]], x, Method -> "ParallelMixedSpecial"]
Out[51]= x Log[Log[x]] - LogIntegral[x]

In[52]:= Integrate[Sqrt[x] Exp[x], x, Method -> "ParallelMixedSpecial"]
Out[52]= E^x Sqrt[x] - 1/2 Sqrt[Pi] Erfi[Sqrt[x]]
```

ParallelMixedSpecial is not gated on the pseudo-elliptic shape, so
\(\sqrt{1+x^3}\) (`In[43]`) closes there in `EllipticF` form.

---

## 10. Scope and how it fits the cascade

**Pinning.** `Integrate[f, x, Method -> "ParallelMixedTower"]` runs only this
method and returns the antiderivative or the unevaluated integral.
`Integrate`ParallelMixedTower[f, x]` returns the raw verdict list. Both raise
`Integrate::nonelem` on a certificate. Only the `Method` form applies the
rational/foreign-kernel gates of §2.

**Cascade position.** The stage is labelled `"16 ParallelMixedTower"` in the
profile table of `src/calculus/integrate.c`, where the neighbouring labels are
`08b Trager`, `08c Bronstein`, `17 GeneralisedGoursat`,
`17b Trager/Bronstein resumed` and `18 ParallelMixedSpecial`. It runs after the
CRC/GR tables, the polylog ladder, the holonomic and Bessel stages,
`LogByParts`, `SpecialByParts` and `ExpRewrite`, and before Goursat. It is
skipped when `g_integrate_no_special` is set (a speculative sub-integral of
`LogByParts`), after a non-elementary certificate in the same pass, and for a
pseudo-elliptic integrand.

**Budgets.** These are the three public globals:

| global | default | bounds |
|---|---|---|
| `ParallelMixed`$ParallelMixedTimeBudget` | 45 s | one whole `ParallelIntegrateMixed` solve; on expiry `{"failed", "time budget exceeded"}` |
| `ParallelMixed`$ParallelMixedVerifyBudget` | 15 s | the `PossibleZeroQ` verification; on expiry the answer is declined |
| `ParallelMixed`$RewriteBudget` | 30 s | the Rioboo real-form rewrite; on expiry the complex logarithms are kept |

An explicit request (the `Method` option or the qualified symbol) `Block`s all
three to `Infinity`, so it runs until it decides or the caller's own
`TimeConstrained` fires. Only the cascade uses the defaults. A timed-out
ParallelMixedTower stage is **not resumed**. Its timeout is a decline, and the
cascade continues with Goursat, the budget-free resumption of Trager/Bronstein
(17b, which applies only to *those* methods) and ParallelMixedSpecial. The
defaults are set when the package loads, so you can change them only after the
package has loaded.

!!! note "Two docstrings are out of date"
    The usage message of `$ParallelMixedVerifyBudget` says that an exhausted
    verification "accepts the antiderivative as the principal-branch answer".
    The code declines instead: `branchUnit` returns `0`, and the answer becomes
    `{"failed", "verification failed"}`. Likewise, the `"Verify"` option of
    `ParallelIntegrateMixed` is declared but never read, because verification
    always runs.

**What it declines.** The method declines:

- pure rational functions and foreign kernels (at the C gate);
- two unflattenable radicals that the Kummer split cannot separate
  (`BuildTower::radicals`);
- \(m \ge 3\) towers that need S'-units over special primes, partially ramified
  branch primes, or the non-torsion certificate. None of these is implemented
  for \(m \ge 3\);
- any certificate over \(\mathbb{Q}(\text{params})\), over number-field
  constants, or from a multi-generator tower that the independent decider does
  not confirm.

**Known limits.** When the degree bounds are guesses (two or more generators
outside Prop. 8.11), a non-elementary integrand ends in `{"failed", ...}`
instead of a certificate (`In[47]`, `In[48]`). GF(p) Jacobian arithmetic is
done at the expression level, so some genus-4 non-torsion certificates do not
fit the cascade budget. The test suite accepts
`{"failed", "time budget exceeded"}` for `Coth[x]/(1 + Sech[x]^5)^(3/2)`.
Answers over high-degree number fields (`In[35]`) are correct but large. The
stress record `tasks/parallelmixedtower_stress.md` dates from v0.167 and lists
defects that the code has since fixed: \(\sqrt{\log x}\) now certifies
(`In[42]`), and \(1/(x(\log^2 x+1))\) now integrates (`In[28]`). Read it as
history, not as current status.

---

Next: **[Cherry's special-function extensions](cherry-special-functions.md)** · [All integration methods](index.md)

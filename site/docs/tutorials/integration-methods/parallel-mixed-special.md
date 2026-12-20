# Special-function antiderivatives over a mixed tower

`Method -> "ParallelMixedSpecial"` extends the parallel Risch–Norman integrator of
[ParallelMixedTower](parallel-mixed-tower.md) from elementary antiderivatives to a
class that also contains the exponential, logarithmic, sine and cosine integrals,
the error functions, the incomplete gamma function at rational order, and the
incomplete elliptic integrals of a cubic or quartic radical:

```mathematica
In[1]:= Integrate[Exp[x] Log[x], x, Method -> "ParallelMixedSpecial"]
Out[1]= -ExpIntegralEi[x] + E^x Log[x]

In[2]:= Integrate[1/Sqrt[x^3 - x], x, Method -> "ParallelMixedSpecial"]
Out[2]= (2 Sqrt[1 - x] Sqrt[x] Sqrt[1 + x] EllipticF[ArcSin[Sqrt[x]], -1])/Sqrt[-x + x^3]
```

Neither integrand has an elementary antiderivative. The Risch algorithm, Trager,
Bronstein and the elementary ParallelMixedTower stage can only *prove* that, and a
proof is not an answer. The classical way past it is Cherry's: extend Liouville's
theorem to the error function and the logarithmic integral, then decide integrability
within the larger class. This method does the same thing in the parallel setting.
Each special function enters the ansatz as one more **kernel column**, a known
element of the tower with a known antiderivative and an unknown constant coefficient.
The one linear solve of ParallelMixedTower then finds the elementary part and the
special coefficients together. Strict mode returns a special answer only when the
integrand is also *certified* non-elementary, so the stage never trades an
elementary answer for a special one.

---

## 1. The mathematical idea

### The class

Let \(L = K(y)\), \(y^m = q\), be a mixed tower as in
[ParallelMixedTower §1](parallel-mixed-tower.md#1-the-mathematical-idea). The stage
works in the class \(\mathcal{S}\) of functions built from \(L\) by elementary
extensions and by antiderivatives of two kinds of kernel:

- **Gamma kernels.** For a rational \(s \in [0, 1)\) and \(v \in L\), let \(\omega\)
  solve
  \[
  \frac{D\omega}{\omega} = Dv + (s - 1)\frac{Dv}{v}, \qquad\text{so}\qquad \omega = c\,v^{s-1}e^{v}.
  \]
  The kernel is \(K = \omega\,Dv\), and
  \(\int K = c'\,\Gamma(s, -v)\), since \(\tfrac{d}{dv}\Gamma(s,-v) = (-v)^{s-1}e^{v}\).
  At \(s = 0\) the kernel is \(\xi\,Dv/v\) with \(\xi = e^{v + c}\), and
  \(\int K = e^{-c}\operatorname{Ei}(v)\). This one family covers
  \(\operatorname{Ei}\), \(\operatorname{li}(z) = \operatorname{Ei}(\log z)\),
  \(\operatorname{Si}\) and \(\operatorname{Ci}\) (from conjugate pairs
  \(\operatorname{Ei}(\pm i z)\)), the error functions
  (\(\Gamma(\tfrac12, h^2) = \sqrt{\pi}\operatorname{erfc} h\)) and
  \(\Gamma(1/k, \cdot)\).
- **Elliptic kernels.** When \(y^2 = q(g)\) has constant coefficients, degree
  \(d \ge 3\) in one generator \(g\), and \(Dg = r(g)\) (a *pencil*), the columns
  \(g^i\,Dg/y\) for \(0 \le i \le d-2\) are the first- and second-kind differentials.
  A *third-kind* column \(c(g)\,Dg/(p(g)\,y)\) removes an odd residue at a simple
  pole off the branch locus. Their integrals are Legendre's
  \(F(\varphi\,|\,m)\), \(E(\varphi\,|\,m)\) and \(\Pi(n;\varphi\,|\,m)\).

### Liouville's theorem for the class

Singer, Saunders and Caviness extended Liouville's theorem to error functions and
logarithmic integrals, and Cherry made it effective for each. In the kernel form
this stage uses, it states: if \(f \in L\) has an antiderivative in \(\mathcal{S}\),
then

\[
\int f = v_0 + \sum_k c_k \log v_k + \sum_j d_j \int K_j ,
\qquad v_0, v_k \in \bar{\mathbb{Q}}L,\; c_k, d_j \in \bar{\mathbb{Q}},
\]

where every \(K_j\) is a kernel over \(L\). The parallel method already handles the
\(v_0\) and \(\log\) parts. What remains is a finite list of candidate kernels.

### Residues decide the Ei kernels

A pole of order exactly \(\delta_P\) at a normal prime \(P\) is logarithmic, and in
the elementary method its residue \(\tau_P\) must be constant. In \(\mathcal{S}\) an
\(\operatorname{Ei}\) kernel can carry a non-constant residue. **Theorem 4.2** of the
paper below says that \(\tau_P\) must lie in

\[
\bar{\mathbb{Q}} + \operatorname{span}\{\,\tau_P(K_J) : \xi^J \text{ an exponential monomial whose } \lambda_J \text{ is constant at } P\,\},
\]

and the coefficients of the decomposition are the coefficients of the Ei kernels.
**Corollary 4.3** is the converse. If \(\tau_P\) is outside that span, then \(f\) has
no antiderivative in \(\mathcal{S}\) built on these exponential sources. The stage
reports that as `{"not in class", P, tau, reason}`.

### Necessity

A special answer is only worth having if no elementary answer exists. Two theorems
of the paper make that checkable. **Theorem 8.6:** if \(f\), or the special part of
the answer, is certified non-elementary by the elementary method (over the tower,
or over the pruned sub-tower of Lemma 8.5), then some special term is necessary.
**Theorem 8.7:** if in addition no non-trivial constant combination of the kernels
has an elementary integral, then every special term is necessary.

### References

1. S. Blake, *Parallel integration over mixed towers with special-function
   antiderivatives* (preprint, `rn-radicals-specfun`), boxes S1–S10. The theorem,
   section and algorithm numbers on this page and in
   `src/internal/ParallelMixedSpecial.m` refer to it.
2. S. Blake, *Parallel Integration over Simple Radical Extensions II: Mixed Towers*
   (preprint). This is "Part II", the elementary method this one extends.
3. M. F. Singer, B. D. Saunders, B. F. Caviness, *An extension of Liouville's
   theorem on integration in finite terms*, SIAM J. Comput. **14** (1985), 966–990.
4. G. W. Cherry, *Integration in finite terms with special functions: the error
   function*, J. Symbolic Comput. **1** (1985), 283–302.
5. G. W. Cherry, *Integration in finite terms with special functions: the
   logarithmic integral*, SIAM J. Comput. **15** (1986), 1–21.
6. M. Rosenlicht, *Liouville's theorem on functions with elementary integrals*,
   Pacific J. Math. **24** (1968), 153–161.
7. P. F. Byrd, M. D. Friedman, *Handbook of Elliptic Integrals for Engineers and
   Scientists*, 2nd ed., Springer, 1971. This is the source of the Legendre
   reductions of the cubic and quartic cases.

---

## 2. Entry points and the C gate

There are four surfaces, all in `src/calculus/integrate.c`:

- `Integrate[f, x, Method -> "ParallelMixedSpecial"]` calls
  `try_parallelmixedspecial(f, x, 0)`. The budget argument 0 means the package's own
  `$SpecialTimeBudget` applies.
- `` Integrate`ParallelMixedSpecial[f, x] `` is the builtin `builtin_integrate_pms`.
  It lazily loads `src/internal/ParallelMixedSpecial.m`, which loads Part II
  (`mixed/ParallelMixed.m`) and is evaluated *inside* `` ParallelMixed`Private` ``
  so that Part II's internals resolve by short name. The worker is
  `` ParallelMixed`Private`IntegrateSurfaceSpecial[f, x, opts] ``.
- The Automatic cascade calls the same function with a budget (§11).
- `` ParallelMixed`ParallelIntegrateSpecial[f, x, opts] `` is the public entry
  (`builtin_pm_integrate_special`). It loads the package on the first call, so it
  works in a fresh session, and returns the verified, complete antiderivative or a
  status List. `"Details" -> True` returns an Association: `"Answer"`,
  `"Elementary"`, `"Terms"`, `"Kernels"` (kind, coefficient, the kernel element, the
  special function, and its data: `s`, `v`, `omega` for a Gamma kernel; generator,
  radicand and pole for an elliptic one), `"Certificate"`, `"Independence"`,
  `"Necessity"`, `"Additive"`. `"Partial" -> True` returns
  `I + Inactive[Integrate][r, x]`.

The worker answers with the pair `{answer, verified}` or with a status List. The
builtin unwraps a *verified* pair to the bare antiderivative. An unverified pair and
an answer that still holds an `Inactive[Integrate]` become `{"failed", reason}`;
every other status List is returned unchanged:

```mathematica
In[3]:= Integrate`ParallelMixedSpecial[Exp[x]/x, x]
Out[3]= ExpIntegralEi[x]

In[4]:= Integrate`ParallelMixedSpecial[x^2/Sqrt[x^3 - x], x]
Out[4]= {"failed", "the candidate antiderivative did not differentiate back to the integrand"}

In[5]:= Integrate[x^2/Sqrt[x^3 - x], x, Method -> "ParallelMixedSpecial"]
Out[5]= Integrate[x^2/Sqrt[-x + x^3], x, Method -> "ParallelMixedSpecial"]

In[6]:= Integrate`ParallelMixedSpecial[Exp[x]/Log[x], x][[{1, 2}]]
Out[6]= {"not in class", Log[x]}
```

`Out[4]` is an answer the stage found but could not verify. The surface radicals
\(\sqrt{x}\sqrt{x^2-1}\) differ from \(\sqrt{x^3-x}\) on part of the line, and the
branch repairs of §8 did not reconcile them. The worker's pair says `False`, and an
unverified expression is not shown. The `Method` surface (`Out[5]`) takes verified
answers only and leaves the integral unevaluated.

`try_parallelmixedspecial` declines in all of these cases:

- the integrand is a pure rational function (`pmt_is_rational_structure`);
- the result is a List of any shape, `$Failed` or `$Aborted`;
- the call itself is left unevaluated;
- the result mentions a symbol that is not in the integrand (`pmt_leaks_symbol`,
  which catches an escaped `Module` local);
- the result contains `Inactive[Integrate]` (on every surface: the derivative of an
  inactive integral is its integrand, so such an answer verifies vacuously).

The builtin also returns `NULL` inside an active `TimeConstrained` async region
(`tc_async_region_active`), so the stage cannot re-enter itself. Unlike
ParallelMixedTower, it is **not** gated on `has_pseudoelliptic_radical`, because an
elliptic pencil is exactly what it closes.

---

## 3. Stage one: the tower and the additive split

`IntegrateSurfaceSpecial` first tries the **additive fast path**. `AdditiveBlocks`
groups the terms of the integrand into blocks whose generator families are pairwise
disjoint. `SplitIntegrateSpecial` then integrates each block on its own tower, with
`$SpecialTimeBudget` divided among the blocks. One ansatz over the product of
\(k\) families costs far more than \(k\) small ones; the test suite records a
three-family case going from 20.1 s to 0.29 s.

The split is not automatically complete. For two primitives \(t_A, t_B\) over a
shared base,
\(D(c\,t_A t_B) = c\,(Dt_A)\,t_B + c\,t_A\,(Dt_B)\) is a sum with disjoint supports,
so a sum can be elementary while each half is not even in the class. The guard (the
"coupling Lemma" in the source) falls back to the joint path whenever two or more
*coupling-capable* blocks (a `Log` or an inverse-tangent head at a rational argument,
`BasePrimitiveQ`) fail to close, or when any block returns a status:

```mathematica
In[7]:= Integrate[Exp[x^2] + Exp[x]/x + Sin[x]/x, x, Method -> "ParallelMixedSpecial"]
Out[7]= 1/2 Sqrt[Pi] Erfi[x] + ExpIntegralEi[x] + SinIntegral[x]

In[8]:= Integrate[Log[1 + x]/x + Log[x]/(1 + x), x, Method -> "ParallelMixedSpecial"]
Out[8]= Log[x] Log[1 + x]
```

Each half of `In[8]` is "not in class" on its own. The joint path finds
\(\log x\,\log(1+x)\).

The joint path calls Part II's `BuildTower[f, x, "StructureTheorem" -> True]`. The
Rothstein–Caviness structure step makes the generators algebraically independent;
dependent generators had produced false certificates (see
`docs/notes/MATHILDA_PARALLEL_MIXED_SPECIAL_PLAN.md` §2). A tower that cannot be built
(`BesselJ[0, x]`, say) gives `{"failed", "tower construction failed", ...}`.

---

## 4. Stage two: elementary first (E1, E2)

`ParallelIntegrateSpecial` (Algorithm S7, the internal `Pis`) never introduces a
special function when an elementary answer exists (§8.1 of the paper):

- **E1** runs Part II unchanged (`Part2[f, T]`). An elementary answer is returned at
  once.
- **E2**, if Part II did not certify non-elementarity, reruns Part II under
  `ExtendedBounds`. That is a `Block` over Part II's four bound hooks (`DecideBound`,
  `SpecialData`, `InfConsts`, `SpecialConsts`) that installs the criteria
  (K5)–(K8) and the branch places (B) of §5 of the paper: extra constants, a rational
  residue field with one attaining generator, two primitive layers, exponentials over
  primitives, and the ramified places of a square root.

`Part2` results are memoised per entry-point call (`$part2Memo`), because the pipeline
asks Part II about the same integrand several times.

```mathematica
In[9]:= Integrate[Exp[x]/x - Exp[x]/x^2, x, Method -> "ParallelMixedSpecial"]
Out[9]= E^x/x

In[10]:= Integrate[Exp[x] Sqrt[1 + Exp[x]], x, Method -> "ParallelMixedSpecial"]
Out[10]= 2/3 (1 + E^x)^(3/2)
```

Each term of `In[9]` needs \(\operatorname{Ei}\), but the sum is
\(D(e^x/x)\). E1 answers before any kernel exists.

---

## 5. Stage three: the kernels (S1–S4)

**S1, `ExpSources`.** The exponential sources are read off `BuildTower`'s back-rules
as triples \(\{\text{name}, \xi, \lambda\}\) with \(D\xi/\xi = D\lambda\). Each is
checked exactly by `VerifySource`. An `Exp` generator is its own source. A `Log`
generator contributes its argument. `Tan[u]` contributes \((1+it)/(1-it) = e^{2iu}\)
and `Tanh` the hyperbolic analogue. `ProductLog` is also covered. A bare `Tower`
infers its sources (`InferSources`).

**S2, `EiFromResidues`.** At each normal prime of the denominator, the residue is
computed at its places (`LinearPlaces`, `ResidueAt`), or by Part II's local Hermite
reduction when the pole is deeper. A non-constant residue is decomposed over the
candidates `EiCandidates`, the exponential monomials \(\prod \xi_i^{j_i}\) with
\(|j_i| \le 2\) (or the exponent read off \(\tau\)) whose \(\lambda\) is constant at
the place. The coefficients give **determined** Ei kernels, which are subtracted
before the system is assembled. A residue outside the span ends the call with the
Corollary 4.3 status:

```mathematica
In[11]:= Integrate[Exp[x^2]/x, x, Method -> "ParallelMixedSpecial"]
Out[11]= 1/2 ExpIntegralEi[x^2]

In[12]:= Integrate[Exp[x]/(x^2 - 1), x, Method -> "ParallelMixedSpecial"]
Out[12]= 1/2 E ExpIntegralEi[-1 + x] - ExpIntegralEi[1 + x]/(2 E)
```

In `In[11]` the residue of \(e^{x^2}/x\) at \(x = 0\) is \(e^{x^2}\) restricted to the
place, and the monomial \(\xi = e^{x^2}\) with \(v = x^2\) gives
\(\xi\,Dv/v = 2e^{x^2}/x\), hence the coefficient \(\tfrac12\).

**S3, `GammaCandidates`.** The undetermined \(s > 0\) kernels come from the Kummer
search of §6.4. For each source \(\lambda\) and multiple \(J\) supported by the
integrand (`Support`, plus products of hyperexponentials from `JointMonomials`), with
\(\Lambda = J\lambda\) a rational function of one generator \(g\), the shifts \(c\)
are the roots of \(\operatorname{res}_g(N + cD, (N + cD)')\) where
\(\Lambda = N/D\). They are the values that give \(v = \Lambda + c\) a multiple zero.
The orders are \(s = a/k\) with \(k \mid N_c\), the gcd of the zero multiplicities
(Cor. 3.2), \(\gcd(a,k) = 1\), and \(k = 2\) as a fallback on a radical tower.
\(\omega\) must be an exact \(k\)-th root (`ExactRoot`, which factors over
\(\mathbb{Q}(i)\) so that the Fresnel pair is found). The identity
\(D\omega/\omega = Dv + (s-1)Dv/v\) is checked exactly. "Silent" zeros (special
places and \(g \to \infty\)) add \(s = 0\) kernels.

```mathematica
In[13]:= Integrate[Exp[-x]/Sqrt[x], x, Method -> "ParallelMixedSpecial"]
Out[13]= -Sqrt[Pi] Erfc[Sqrt[x]]

In[14]:= Integrate[Exp[-x^4], x, Method -> "ParallelMixedSpecial"]
Out[14]= -((x^4)^(3/4) Gamma[1/4, x^4])/(4 x^3)
```

`In[13]` is a radical tower, \(y^2 = x\). The \(s = \tfrac12\) kernel has
\(-v = (\sqrt{x})^2\), and `KernelAntiderivative` writes \(\Gamma(\tfrac12, h^2)\) as
\(\sqrt{\pi}\operatorname{erfc} h\).

**S4, `EllipticColumns` and `ThirdKind`.** `Pencil[T]` detects the elliptic setting
(degree \(\ge 3\), constant coefficients, \(Dg = r(g)\) free of \(y\)) and adds the
\(d - 1\) columns \(g^i\,Dg/y\). Third-kind kernels are added only when Part II has
certified the residue divisor **non-torsion** (E3, `NotTorsionQ`), because a torsion
divisor has an elementary logarithm and needs no \(\Pi\). `EllInt`/`ThirdInt` give
the Legendre form (`CubicData`, `LegendreQuartic`, `FirstKindBack`):

```mathematica
In[15]:= Integrate[x^2/Sqrt[1 - x^4], x, Method -> "ParallelMixedSpecial"]
Out[15]= EllipticE[ArcSin[x], -1] - EllipticF[ArcSin[x], -1]
```

`ThirdInt` writes Legendre's \(\Pi\) on a cubic and on a Legendre quartic
\(c_0(1-g^2)(1-kg^2)\). On the quartic the kernel \(c(g)/(p(g)y)\) is split with
\(p(-g)\): the even half is \(\sum -\tfrac{w}{\tau}\,\Pi(1/\tau;\arcsin g\,|\,k)/\sqrt{c_0}\)
over the roots \(\tau\) of \(p(g)p(-g)\) in \(g^2\), the odd half an elementary
integral in \(t = g^2\). The structure theorem reads \(\sqrt{x^3-x}\) over
\(u = \sqrt{x}\) as \(\sqrt{u^4-1}\), so the cubic example of §11 answers:

```mathematica
In[15a]:= ParallelMixed`ParallelIntegrateSpecial[1/((x - 2) Sqrt[x^3 - x]), x]
Out[15a]= -((Sqrt[1 - x] Sqrt[x] Sqrt[1 + x] EllipticPi[1/2, ArcSin[Sqrt[x]], -1])/Sqrt[-x + x^3])
```

The factor \(\sqrt{1-x}\sqrt{x}\sqrt{1+x}/\sqrt{x^3-x}\) is the locally constant
branch factor of §8. Two CPU caps keep a decline prompt: Part II on a third-kind
pencil gets 5 s (`$ThirdKindPart2Budget`), and the Legendre presentation of one
kernel gets 3 s (`$EllipticPresentBudget`).

---

## 6. Stage four: the extended system and minimality (S6)

`SPAnalyse` runs Part II's analysis (Steps 1–14 of its Algorithm 4) on the remainder
\(f_1\) that S2 left. `SolveWithKernels` then solves Part II's linear system with the
kernel columns appended, each with an unknown constant coefficient. The retry ladder
has six configurations: `split` ∈ {False, True} × `retry` ∈ {0, 1, 2}. It stops early
once the bounds in force are *proved*, because raising a proved bound changes
nothing. The failure status says which case applies:
`"no solution with the special kernels (every bound in force proved)"` or
`"... (a guessed bound is in play)"`.

A solution is pruned twice (E4):

- `Minimal` drops kernel columns greedily while the system, at the same bounds, stays
  solvable.
- `ElementaryParts` asks Part II to integrate the special part as a whole, then term
  by term, and replaces whatever it closes. A single gamma kernel with \(s\) not a
  positive integer and a non-constant argument is provably non-elementary
  (`SingleKernelNonelementaryQ`), so its probe is skipped. The comment there records
  0 replacements in 344 such probes over the 312-case corpus.

`Finish` then re-verifies every kernel identity exactly and throws
`{"exception", "kernel identity"}` on a mismatch.

```mathematica
In[16]:= Integrate[Exp[x] Log[x] + Exp[x]/x, x, Method -> "ParallelMixedSpecial"]
Out[16]= E^x Log[x]

In[17]:= Integrate[x^2 Exp[x]/(x + 1)^2, x, Method -> "ParallelMixedSpecial"]
Out[17]= (E^x x)/(1 + x) - ExpIntegralEi[1 + x]/E
```

---

## 7. Stage five: necessity and strict mode (S7, S8)

`ParallelIntegrateSpecial` attaches a necessity record to every special result.
`CertifyNonelementary` asks Part II for a `{"not elementary", ...}` certificate, for
\(f\) and then for the special part, over \(T\) and over `PrunedTower[T, f]` (Lemma
8.5, the sub-tower that \(f\) needs, kept only when the removed generators are
logarithms or exponentials over it). It tries both the published and the extended
bounds. `IndependenceCertificate` (Theorem 8.7) adds the independence claim when there
are two or more terms.

With `$StrictSP = True`, the default, an uncertified special answer becomes a status
that still carries the answer:

```mathematica
In[18]:= Integrate`ParallelMixedSpecial[Exp[-Log[x]^2], x]
Out[18]= {"failed", "special answer found, but the integrand is not certified non-elementary", -1/2 E^(1/4) Sqrt[Pi] Erfc[1/2 (-1 + 2 Log[x])]}

In[19]:= ParallelMixed`Private`IntegrateSurfaceSpecial[Exp[-Log[x]^2], x, "Strict" -> False]
Out[19]= {-1/2 E^(1/4) Sqrt[Pi] Erfc[1/2 (-1 + 2 Log[x])], True}

In[20]:= Integrate`ParallelMixedSpecial[Exp[-x^2] Log[x], x][[{1, 2}]]
Out[20]= {"failed", "no solution with the special kernels (every bound in force proved)"}
```

The answer in `Out[18]` is correct (`Out[19]` verifies it). Part II cannot certify
\(e^{-\log^2 x}\) non-elementary over its tower, so strict mode withholds it. The
integrand of `In[20]` is outside the class: no kernel combination solves at the
proved bounds.

!!! note "Where the proofs show up"
    The special stage's own proofs are `"not in class"` statements (Corollary 4.3).
    Part II's `"not elementary"` certificates are used as necessity evidence and
    normally appear *inside* a status (`"part II" -> ...` in `Out[20]`'s full form).
    A `"not in class"` status prints no message. If a top-level
    `{"not elementary", ...}` does come back, the builtin issues `Integrate::nonelem`,
    as ParallelMixedTower does.

---

## 8. Stage six: surface form and verification (S9)

`PresentSpecial` turns a result Association into an expression:

1. `SubstituteBack` replaces the tower generators by their surface expressions.
2. `FixBranch` multiplies each special term by the root of unity
   (\(\pm1, \pm i\), or a \(k\)-th root for \(s = a/k\)) that makes its derivative
   match its kernel at the sample points.
3. `Present` rewrites \(\Gamma(\tfrac12, z) \to \sqrt\pi\operatorname{erfc}\sqrt z\),
   \(\operatorname{erfc}(iz) \to\) `Erfi`, \(\operatorname{Ei}(\log w) \to\)
   `LogIntegral[w]`, and a conjugate pair \(a\operatorname{Ei}(iz) +
   b\operatorname{Ei}(-iz)\) into `CosIntegral`/`SinIntegral`.
4. `HalfAngleFold` undoes the Weierstrass rational functions of `Tan[u/2]` that a
   tangent generator leaves, and is accepted only if it strictly shrinks the
   expression.
5. `ConjugateIfBetter` verifies the folded form. `VerifyAnswer` compares the
   derivative with the integrand at the samples (to \(10^{-15}\)) and at the spread
   points `$VerifySpread` = {3/10, 3/4, 7/5, 4, 11/2, −9/10, −5/2} wherever the
   integrand has a value (to \(10^{-12}\)). `ComplexSoundQ` then requires
   `PossibleZeroQ[D[e, x] - f]` with \(x\) complex. If this fails, the conjugate
   embedding \(i \to -i\) of the constant field is tried, then `LocalBranchFix`
   (multiplication by a locally constant ratio).

Elliptic atoms are read once at 30 digits (`Num`), because the cancellation in a
correct Legendre form would otherwise drive `N` to re-read every `EllipticPi` at
high precision.

```mathematica
In[21]:= Integrate[Cos[x]/x^2, x, Method -> "ParallelMixedSpecial"]
Out[21]= -Cos[x]/x - SinIntegral[x]

In[22]:= Integrate[Log[Log[x]], x, Method -> "ParallelMixedSpecial"]
Out[22]= x Log[Log[x]] - LogIntegral[x]

In[23]:= F1 = Integrate[Log[x] Sin[x], x, Method -> "ParallelMixedSpecial"]
Out[23]= CosIntegral[x] - Cos[x] Log[x]

In[24]:= Simplify[D[F1, x] - Log[x] Sin[x]]
Out[24]= 0
```

`In[23]` is built on a tangent tower. Without `HalfAngleFold` it would read
`CosIntegral[x] - Log[x]/(1 + Tan[x/2]^2) + ...`.

---

## 9. Worked examples, easy to hard

**Two conjugate Ei kernels.** The tower for \(\arctan x\) needs \(\mathbb{Q}(i)\),
and the answer keeps the complex pair:

```mathematica
In[25]:= F2 = Integrate[Exp[x] ArcTan[x], x, Method -> "ParallelMixedSpecial"]
Out[25]= E^x ArcTan[x] + (1/2*I) E^I ExpIntegralEi[-I + x] + (-1/2*I) E^(-I) ExpIntegralEi[I + x]

In[26]:= Simplify[D[F2, x] - Exp[x] ArcTan[x]]
Out[26]= 0
```

**Second kind on a cubic.** The radical \(\sqrt{x^3-x}\) is genus 1. The column
\(x\,Dx/y\) gives \(E - F\), and the verification is global:

```mathematica
In[27]:= F3 = Integrate[x/Sqrt[x^3 - x], x, Method -> "ParallelMixedSpecial"]
Out[27]= -(I Sqrt[1 - x] x^(3/2) Sqrt[1 + x] ((2*I) EllipticE[ArcSin[Sqrt[x]], -1] - (2*I) EllipticF[ArcSin[Sqrt[x]], -1]))/(-Sqrt[-x + x^3] + (1 + x) Sqrt[-x + x^3])

In[28]:= PossibleZeroQ[D[F3, x] - x/Sqrt[x^3 - x]]
Out[28]= True
```

**Partial answers (S10).** `IntegrateSurfacePartial` returns
`elementary + special + Inactive[Integrate][r, x]` with a reduced remainder \(r\)
when no complete answer exists. `ResidueSplits` moves the residues that no kernel can
carry into \(r\), `MoveCriticalTerms` moves terms with a critical pole there, and
`PartialSolve` tries both splittings and both column orders and keeps the simplest
remainder (`RemainderSize`). `"Special" -> False` gives the elementary partial
answer only:

```mathematica
In[29]:= ParallelMixed`Private`IntegrateSurfacePartial[1/(x + Exp[x]) + Cos[x]/x, x]
Out[29]= {CosIntegral[x] + Inactive[Integrate][1/(E^x + x), x], True}

In[30]:= ParallelMixed`Private`IntegrateSurfacePartial[Exp[x]/Log[x] + Exp[x]/x, x]
Out[30]= {ExpIntegralEi[x] + Inactive[Integrate][E^x/Log[x], x], True}

In[31]:= ParallelMixed`Private`IntegrateSurfacePartial[Exp[x]/Log[x] + Exp[x]/x, x, "Special" -> False]
Out[31]= {Inactive[Integrate][(E^x (x + Log[x]))/(x Log[x]), x], True}
```

The `True` says that \(D(\text{answer part}) + r = f\) at the samples. No cascade
surface calls this mode, so plain `Integrate` never returns an `Inactive` remainder.

**"Not in class" certificates.** In the tower of \(\arctan x / x\), the residue at
the prime \(x\) is the arctangent generator itself, which is not constant. The tower
has no exponential source at all, so the span of Theorem 4.2 is just the constants:

```mathematica
In[32]:= Integrate`ParallelMixedSpecial[ArcTan[x]/x, x][[{1, 2}]]
Out[32]= {"not in class", x}
```

Its antiderivative is a dilogarithm, which lies outside \(\mathcal{S}\). `Out[6]`
(\(e^x/\log x\)) is the same certificate with the source \(e^x\) present.

**An honest failure.** \(x^x\) builds a tower, but the bounds that matter are guesses,
so the failure is not a theorem:

```mathematica
In[33]:= Integrate`ParallelMixedSpecial[x^x, x][[{1, 2}]]
Out[33]= {"failed", "no solution with the special kernels (a guessed bound is in play)"}
```

---

## 10. Interaction with neighbouring methods

**Earlier stages own the shapes they recognise.** In the Automatic cascade,
`DerivativeDivides` substitutes \(u = \log x\) in \(e^{-\log^2 x}\) and the base-field
Cherry erf engine closes it. That is the integrand strict mode withheld in `Out[18]`:

```mathematica
In[34]:= Integrate[Exp[-Log[x]^2], x]
Out[34]= -1/2 E^(1/4) Sqrt[Pi] Erf[1/2 (1 - 2 Log[x])]

In[35]:= Integrate[Exp[-Log[x]^2], x, Method -> "ParallelMixedSpecial"]
Out[35]= Integrate[E^(-Log[x]^2), x, Method -> "ParallelMixedSpecial"]
```

In the same way, `RischTranscendental` (13) closes \(e^x/x^2\) and \(e^{x^2}/x^2\),
`GammaPower` (08) closes \(e^{-x^3}\), and `LogByParts` (15) closes
\(\log x \sin x\) before this stage is reached. `MATHILDA_INTEGRATE_PROFILE=1` names
the stage that closed each integrand. With that profile, \(e^x\log x\),
\(\sqrt{\log x}\), \(\log\log x\), \(e^{e^x}\), \(e^x\arctan x\) and the elliptic pencils
are closed by stage 18:

```mathematica
In[36]:= Integrate[Sqrt[Log[x]], x]
Out[36]= -1/2 Sqrt[Pi] Erfi[Sqrt[Log[x]]] + x Sqrt[Log[x]]
```

**Certificates from earlier stages do not skip it.** A non-elementarity proof from
RischTranscendental, Trager or Bronstein sets `cascade_nonelem`, which skips
ParallelMixedTower and Goursat but not this stage. A special answer is still
possible after such a proof. The cascade holds the `Integrate::nonelem` message and
prints it at exit only when nothing answered:

```mathematica
In[37]:= Integrate[Exp[x]/Log[x], x]
Out[37]= Integrate[E^x/Log[x], x]
```

Here an earlier stage proves non-elementarity, this stage says "not in class"
(`Out[6]`), and `Integrate::nonelem` is printed.

**ParallelMixedTower** (16) is Part II itself, the E1/E2 step of this stage. Its
pseudo-elliptic gate does not apply here, so \(1/\sqrt{x^3-x}\) closes at 18.
**GeneralisedGoursat** (17) and the resumed Trager/Bronstein (17b) run first, so a
pseudo-elliptic integrand gets its elementary answer before any \(F\) or \(\Pi\) is
tried. **Roach** (19) runs after this stage. It owns \(x^s F(c x^q)\) with a Meijer-G
\(F\), and leaves this stage's answer alone when this stage answers. On a binomial
Chebychev differential already proved non-elementary, the Roach slot is replaced by
`integrate_chebychev_hypergeometric`.

---

## 11. Scope and how it fits the cascade

**Pinning.** `Method -> "ParallelMixedSpecial"`, or the qualified symbol for the
status Lists. There are no synonyms.

**Stage label.** `18 ParallelMixedSpecial` in the cascade profile table
(`ip_stage_name` in `src/calculus/integrate.c`). It runs after `15 LogByParts`,
`15b SpecialByParts`, `15c ExpRewrite`, `16 ParallelMixedTower`,
`17 GeneralisedGoursat` and `17b Trager/Bronstein resumed`, and before
`19 RoachMeijerG` and `20 GRTable`. It is skipped under `g_integrate_no_special`
(a speculative sub-integral of `LogByParts`), and runs only on complete answers.

**Budgets.**

| knob | default | where it applies |
|---|---|---|
| `` ParallelMixed`$SpecialTimeBudget `` | 45 s | the whole `IntegrateSurfaceSpecial` call, via `TimeConstrained`; on expiry `{"failed", "time budget exceeded"}` |
| `PMS_CASCADE_BUDGET_SECONDS` | 10 s | the Automatic cascade `Block`s `$SpecialTimeBudget` to this |
| `PMS_BINOMIAL_BUDGET_SECONDS` | 1 s | the cascade on a binomial Chebychev differential already proved non-elementary |
| Part II's budgets | 45 / 15 / 30 s | Part II's solve, verification and real-form rewrite (see [ParallelMixedTower §10](parallel-mixed-tower.md#10-scope-and-how-it-fits-the-cascade)) |

The cascade budget is passed through `pms_in_cascade`, a flag that the builtin
*consumes*, so a `TimeConstrained` unwind cannot hand the tight budget to a later
explicit call. A timed-out stage is a decline and is **not resumed**. The 17b
resumption applies only to Trager and Bronstein. You can bound an explicit call
yourself:

```mathematica
In[38]:= ParallelMixed`$SpecialTimeBudget
Out[38]= 45

In[39]:= Block[{ParallelMixed`$SpecialTimeBudget = 2}, Integrate`ParallelMixedSpecial[Sin[x^2 + Log[x]] Cos[x], x]]
Out[39]= {"failed", "time budget exceeded"}
```

!!! note "Load the package before you `Block` its budget"
    The package assigns `$SpecialTimeBudget = 45` when it loads. A `Block` that
    encloses the *first* call of the method is overwritten by that load, so the
    budget is not applied. Worse, on exit the `Block` restores the pre-load state,
    in which the symbol has no value. After that, every explicit call stays
    unevaluated for the rest of the session. Call the method once first, as
    `In[1]` does here.

**What it declines.** Pure rational functions; towers `BuildTower` cannot build
(non-elementary kernels such as `BesselJ`); integrands outside the class
(`"not in class"`); special answers without a non-elementarity certificate (strict
mode); unverified answers (`Out[4]`); answers that leave an integral inactive (a
quartic radicand that is not in Legendre form, `1/((x-2) Sqrt[x^4+2])`);
third-kind kernels for a residue divisor that is not certified non-torsion,
or whose certificate does not finish in 5 s
(`1/((1+3x^2) Sqrt[(1-x^2)(1-2x^2)])`); anything over the budget.

**Known limits.**

- Gamma kernels exist only for arguments that are rational functions of a single
  generator (`GammaCandidates`). Elliptic kernels need a pencil with constant
  coefficients.
- The non-torsion certificate of a third-kind kernel uses GF(p) Jacobian arithmetic
  at the expression level. Corpus cases #109/#110 do not finish within 120 s for
  that reason.
- \(\sin(x^2 + \log x)\cos x\) exhausts any budget. Its kernel search escalates
  through all six configurations, and the ansatz grows until the linear solve
  dominates.
- On the paper's 312-case stress corpus (`tasks/parallelmixedspecial.md`, v0.244),
  the stage scores 303 PASS, 9 HONEST, 0 WEAK, 0 FAIL, with no false certificate.
  Seven of the nine HONEST cases are also declined by the paper's own reference
  implementation. The other two are #109/#110.

---

Next: **[Polylogarithm ladders](polylog-ladder.md)** · [All integration methods](index.md)

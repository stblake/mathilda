# Roach's Meijer G method

`Method -> "Roach"` integrates by **rewriting every factor of the integrand as a
Meijer G function**. A definite integral of one or two G functions over the half
line is again a G function (a Mellin transform, or a Mellin convolution), and that G
is reduced back to named functions:

```mathematica
In[1]:= Integrate[ArcCot[x]/(1 + x), {x, 0, Infinity}, Method -> "Roach"]
Out[1]= Catalan + 1/4 Pi Log[2]

In[2]:= Integrate[Exp[-a x] BesselJ[0, b x]^2, {x, 0, Infinity}, Method -> "Roach", Assumptions -> a > 0 && b > 0]
Out[2]= (2 EllipticK[-(4 b^2)/a^2])/(a Pi)
```

Neither integrand has a useful antiderivative. The first is Roach's test integral
#18. Its two G functions convolve to a \(G^{m,n}_{p,p}\) at the unit argument, and
that G is summed by residues. The second is a Bessel square against an exponential,
and the G result reduces to a complete elliptic integral. The method goes back to
Adamchik and Marichev (ISSAC '90), who turned the classical integration theorems for
G functions into an algorithm. Roach (ISSAC '96/'97, and a 2008 paper on the Quantum
system) made the representation step systematic and added the principal value. Before
it, definite integrals of special functions came from tables, one formula per
pattern. Here the table holds *representations of single functions*, and the theorems
do the combining.

---

## 1. The mathematical idea

### Meijer G functions

The G function is a Mellin–Barnes integral,

\[
G^{m,n}_{p,q}\!\left(z \,\middle|\, \begin{matrix} a_1,\dots,a_p \\ b_1,\dots,b_q \end{matrix}\right)
= \frac{1}{2\pi i}\int_L
\frac{\prod_{j=1}^{m}\Gamma(b_j + w)\prod_{j=1}^{n}\Gamma(1 - a_j - w)}
     {\prod_{j=m+1}^{q}\Gamma(1 - b_j - w)\prod_{j=n+1}^{p}\Gamma(a_j + w)}\, z^{-w}\,dw .
\]

The class is closed under \(z \to 1/z\) (\(a \leftrightarrow 1-b\)), under
multiplication by powers of \(z\) (a shift of every parameter), and under
\(z \to z^n\) (Gauss multiplication). Almost every special function of one argument
is a G function of \(c\,x^q\). The table in §3 lists the ones used here.

### The two theorems

**One G (the Mellin transform).** Reading the integrand of the definition as a Mellin
transform gives

\[
\int_0^\infty t^{w-1}\, G(\eta t)\, dt
= \eta^{-w}\,\frac{\prod\Gamma(b_j + w)\prod\Gamma(1 - a_j - w)}{\prod\Gamma(1 - b_j - w)\prod\Gamma(a_j + w)} .
\]

**Two G (the convolution).** Luke §5.6.2:

\[
\int_0^\infty G_1(\sigma t)\, G_2(\omega t)\, dt = \frac{1}{\sigma}\, G_3\!\left(\frac{\omega}{\sigma}\right),
\]

where \(G_3\) has the parameters of \(G_2\) interleaved with the reflected parameters
of \(G_1\). Both formulas hold only under **validity conditions**. For two G functions
these are Prudnikov–Brychkov–Marichev vol. 3 §2.24.1: 35 cases built from conditions
\(c_1\)–\(c_{15}\) on \(m,n,p,q\), on \(b^* = m+n-(p+q)/2\), and on the arguments
\(|\arg\sigma|\), \(|\arg\omega|\). There are also four of Luke's cases in which one
factor decays exponentially.

### Antiderivatives (Adamchik–Marichev eq. 26)

\[
\int_0^y t^{\alpha-1} G^{m,n}_{p,q}\!\left(w t \,\middle|\, \begin{matrix} a \\ b \end{matrix}\right) dt
= y^{\alpha}\, G^{m,n+1}_{p+1,q+1}\!\left(w y \,\middle|\, \begin{matrix} 1-\alpha,\, a \\ b_1..b_m,\, -\alpha,\, b_{m+1}..b_q \end{matrix}\right).
\]

Both sides are analytic in \(\alpha\), so the right side is an antiderivative wherever
it is defined, whether or not the integral converges at 0. This gives the indefinite
form of the method and the definite form with a symbolic endpoint.

### The principal value

For \(0 < \operatorname{Re} w < 1\),
\(\mathrm{PV}\!\int_0^\infty x^{w-1}/(1-x)\,dx = \pi\cot\pi w\), which is the Mellin
transform of \(\pi\,G^{1,1}_{2,2}(x \,|\, 0, \tfrac12; 0, \tfrac12)\). Under PV the
kernel \(1/(1-x)\) is that G function, and by Mellin–Parseval the two theorems apply
with it in place of an ordinary G (Roach, ISSAC '97 §5).

There is no Liouville theorem here. The method is not a decision procedure: it works
on the class of integrands whose factors have G forms and whose parameters meet the
conditions. Where the conditions are *decided False* the theorem does not apply. That
is a decline, not a proof that the integral diverges.

### References

1. V. S. Adamchik, O. I. Marichev, *The algorithm for calculating integrals of
   hypergeometric type functions and its realization in REDUCE system*, Proc.
   ISSAC '90, 212–224. Eq. (17) is the pFq form, (21) the two-G theorem and (26) the
   variable upper limit.
2. K. Roach, *Hypergeometric function representations*, Proc. ISSAC '96, 301–308.
3. K. Roach, *Meijer G function representations*, Proc. ISSAC '97, 205–211.
4. K. Roach, *Solving integrals with the Quantum computer algebra system* (2008).
5. A. P. Prudnikov, Yu. A. Brychkov, O. I. Marichev, *Integrals and Series*, vol. 3,
   Gordon and Breach, 1990, §2.24.1 (conditions) and §8.4 (representations).
6. Y. L. Luke, *The Special Functions and Their Approximations*, vol. 1, Academic
   Press, 1969, §5.6–5.7.

---

## 2. Entry points

The whole method is `src/internal/RoachIntegrate.m` (context `` Roach` ``, with
private symbols in `` Roach`Private` `` so that a pattern variable `a_` cannot
capture your `a`). It is loaded lazily by `src/calculus/integrate.c`, through five
entry points:

| C entry | `.m` entry | where it runs |
|---|---|---|
| `try_roach(..., early)` | `` Roach`RunEarly `` | Automatic definite cascade, before Newton–Leibniz, 10 s |
| `try_roach(...)` | `` Roach`Run `` | `Method -> "Roach"` (unbudgeted), and the last Automatic definite fallback (10 s) |
| `try_roach(..., pv)` | `` Roach`RunPV `` | `PrincipalValue -> True`, pinned or as the last PV stage |
| `try_roach_indefinite` | `` Roach`RunIndefinite `` | `Integrate[f, x, Method -> "Roach"]` (unbudgeted), and indefinite stage 19 (5 s) |
| `MeijerGReduce` | `` Roach`MeijerGReduce `` | the public face of the table (§3) |

The pinned definite method first runs `integrate_elliptic_try`
(`src/calculus/integrate_elliptic.c`, Carlson's reduction of \(R(x, \sqrt{P})\) with
\(P\) a cubic or quartic, checked against a 90-digit quadrature). Only then does it run
the G machinery.

`try_roach` declines on `$Failed`, `Indeterminate`, `ComplexInfinity`, a singular
value, a surviving `Integrate`, `Throw` or `Roach`Run*`. In the cascade it also
declines on a `ConditionalExpression` (see §6). Messages are suppressed, and the
`Check` counter is restored, while the package runs.

---

## 3. Stage one: the G table and the term split

`Roach`definite` maps the interval onto \((0, \infty)\):

- \(x \to x + a\) for \([a, \infty)\);
- \(x \to -x\) for \((-\infty, b]\);
- the whole line is split at 0;
- a finite \([a, b]\) becomes \(x \to a + (b-a)y\) on \(0 < y < 1\), with the inert
  indicator `Roach`Ind0[y]` \(= \theta(1-y)\).

`Roach`int0oo` tries each of up to four expanded forms of the integrand (as is,
`Expand`, `TrigExpand`, and `Csch`/`Sech` written as exponentials). For each form it
integrates term by term, and it takes the first form in which every term closes.

Each term goes through `Roach`split` into a constant \(C\), a power \(x^s\), and the
remaining factors. Binomials \(k_0 + k_1 x^q\) are normalised to
\(k_0(1 + (k_1/k_0)x^q)\) when \(k_0 > 0\) under the assumptions (`normBinom`).
Exponentials of a sum are split into one factor per power. Each factor is then looked
up in `Roach`GForm1`, the table of PBM §8.4. It covers:

- `Exp`, `Sin`, `Cos`, `Sinh` and `Cosh`;
- \((b+t)^{-a}\), and \((1-t)^{a-1}\theta(1-t)\);
- \(\log^n t\,\theta(1-t)\), and \(\log(1+t)\);
- `ArcTan`, `ArcCot`, `ExpIntegralEi` of a negative argument, `ExpIntegralE` and
  `SinIntegral`;
- `CosIntegral`, `Erf`, `Erfc`, `Gamma[a, t]`, `FresnelS` and `FresnelC`;
- `BesselJ`, `BesselY`, `BesselI`, `BesselK` and `StruveH`;
- `EllipticK` and `EllipticE`;
- `HypergeometricPFQ`/`0F1`/`1F1`/`2F1` (Adamchik–Marichev eq. 17), and
  `HypergeometricU`;
- \(J^2\), \(J_\mu J_\nu\), \(K_\mu K_\nu\) and \(K^2\) of one argument;
- `MeijerG` itself.

`MeijerGReduce` shows the representation that the table gives:

```mathematica
In[3]:= MeijerGReduce[x^2 Erf[x], x]
Out[3]= (x^2 Inactive[MeijerG][{{1}, {}}, {{1/2}, {0}}, x, 1/2])/Sqrt[Pi]

In[4]:= MeijerGReduce[Exp[-x] BesselJ[0, x], x]
Out[4]= Inactive[MeijerG][{{}, {}}, {{0}, {}}, x] Inactive[MeijerG][{{}, {}}, {{0}, {0}}, 1/2 x, 1/2]
```

The four-argument form `MeijerG[..., w x, 1/q]` stands for \(G(w^q x^q)\) with an exact
\(q\)-th root, so `Out[3]` is \(\operatorname{erf} x = \pi^{-1/2}G^{1,1}_{1,2}(x^2 \,|\,
1; \tfrac12, 0)\). A term may keep at most **two** G factors. `mergePairs` fuses two
factors of one argument that have a single-G entry of their own (\(J_0 J_1\)). A
square with no such entry (\(\operatorname{erfc}^2\)) is split into two equal factors.
The indicator is attached, by `attachInd`, to whichever factor has a
\(\theta(1-t)\) form.

---

## 4. Stage two: one G, and the validity conditions

`Roach`int1` integrates \(K x^s G(c x^q)\). It substitutes \(t = x^q\), flipping
\(G(z) \to G'(1/z)\) when \(q < 0\), and returns the Mellin transform at
\(w = (s+1)/q\), together with `Roach`cond1`. That is the existence condition
(PBM 2.24.2, Luke 5.6.1), as eight cases on \(m,n,p,q,\delta\), the argument, and the
\(c_3\) strip. `Roach`decide` refines each relational atom under the assumptions (1 s
each). `True` drops the condition, `False` makes the term decline, and anything else
is returned as a `ConditionalExpression`:

```mathematica
In[5]:= Integrate[x^(s - 1) Exp[-x], {x, 0, Infinity}, Method -> "Roach"]
Out[5]= ConditionalExpression[Gamma[s], Re[s] > 0]

In[6]:= Integrate[x^(a - 1) BesselK[0, x], {x, 0, Infinity}, Method -> "Roach"]
Out[6]= ConditionalExpression[2^(-2 + a) Gamma[1/2 a]^2, 1 - 1/2 Re[a] < 1]

In[7]:= Integrate[x^(a - 1) BesselK[0, x], {x, 0, Infinity}, Method -> "Roach", Assumptions -> a > 0]
Out[7]= 2^(-2 + a) Gamma[1/2 a]^2
```

**Powers of \(\log x\)** (`Roach`logPower`) are not given a second G. The term is
solved with \(x^{s+\varepsilon}\) and differentiated \(k\) times in \(\varepsilon\) at
0. The conditions are open in \(s\), so they hold at \(\varepsilon = 0\). If a Gamma
pole cancels there, the Gamma ratio is reduced by `FunctionExpand` first. A result
whose \(\varepsilon\)-derivative falls on a pFq parameter declines.

```mathematica
In[8]:= Integrate[Log[x]^2 Exp[-x], {x, 0, Infinity}, Method -> "Roach"]
Out[8]= EulerGamma^2 + 1/6 Pi^2

In[9]:= Integrate[Exp[-x^2] Log[x], {x, 0, Infinity}, Method -> "Roach"]
Out[9]= 1/4 Sqrt[Pi] (-EulerGamma - 2 Log[2])
```

---

## 5. Stage three: two G, inflation and the growing exponential

`Roach`int2` handles \(K x^s G_1(c_1 x^{q_1}) G_2(c_2 x^{q_2})\) with rational
\(q_1, q_2\). It brings both to a common power \(\tau\) by the Gauss multiplication
formula (`Roach`inflate`), absorbs \(t^e\) into \(G_1\), and applies the convolution.
The condition is `Roach`cond2`, all 35 PBM cases and Luke's four, with
\(c_1\)–\(c_{15}\) written out as in SymPy's `meijerint` (BSD).

```mathematica
In[10]:= Integrate[BesselK[0, x]^2, {x, 0, Infinity}, Method -> "Roach"]
Out[10]= 1/4 Pi^2

In[11]:= Integrate[Erfc[x]^2, {x, 0, Infinity}, Method -> "Roach"]
Out[11]= (2 - Sqrt[2])/Sqrt[Pi]

In[12]:= Integrate[BesselJ[0, x]^2 Exp[-x] x, {x, 0, Infinity}, Method -> "Roach"]
Out[12]= (2 EllipticE[-4])/(5 Pi)
```

**A growing exponential** \(e^{w x^q}\), \(w > 0\), is \(G^{1,0}_{0,1}\) at
\(\arg = \pi\), outside every PBM sector. `Roach`int2grow` accepts it against a factor
\(G^{q_1,0}_{p_1,q_1}(\sigma x^\beta)\) that decays like \(e^{-Dx^k}\), where
\(k = \beta/(q_1 - p_1)\) and \(D = (q_1-p_1)\sigma^{1/(q_1-p_1)}\) (Luke 5.7,
Theorem 5). The product converges when \(k > q\), or when \(k = q\) and \(w < D\). The
value is the convolution formula at \(\arg\pi\), the analytic continuation of the
decaying case through the upper half plane. The PBM conditions are checked on that
decaying case. This is Roach 2008 #24:

```mathematica
In[13]:= Integrate[ExpIntegralEi[-x^2] Exp[a^2 x^2], {x, 0, Infinity}, Method -> "Roach", Assumptions -> 0 < a < 1]
Out[13]= -(Sqrt[Pi] ArcSin[a])/a

In[14]:= Integrate[ExpIntegralEi[-x^2] Exp[a^2 x^2], {x, 0, Infinity}, Method -> "Roach", Assumptions -> a > 1]
Out[14]= Integrate[E^(a^2 x^2) ExpIntegralEi[-x^2], {x, 0, Infinity}, Method -> "Roach", Assumptions -> a > 1]
```

For \(a > 1\) the growth condition is decided False, and the integral does diverge.
At \(k = q\), \(w = D\), the power of \(x\) decides convergence, and that case declines.

---

## 6. Stage four: fallbacks, the finite interval, and the check

Two fallbacks act on a single term, inside `Roach`term`, when the G theorems do not
close it:

- **Powers of \(\log x\)**, by \(\varepsilon\)-differentiation (§4).
- **Lerch terms** (`lerchTerm`). On \((0,1)\), \(t^a(-\log t)^k/(1 \mp t^m)\) is a
  Lerch sum, \(k!\,m^{-k-1}\zeta(k+1, (a+1)/m)\), or its alternating form. A lone
  \(1/(1 - t^m)\) is not integrable at 1, so this is not two G functions.

Three act on the whole integral, in `Roach`definite`, in this order:

- On \((0,\infty)\): term-by-term first, then **\(t = e^{-x}\)** (`expSubst`) for
  exponential and hyperbolic integrands. That turns \(x^k\) into
  \(\log^k t\,\theta(1-t)\), and uses no `PowerExpand`, which is not valid on every
  branch. Then **integration by parts** (`ibp`), for one inverse-trigonometric factor
  times a remainder that `Integrate` closes (not under PV).
- On a finite \([a, b]\): first, for a symbolic endpoint, \(F(b) - F(a)\) by eq. 26
  (`upperDef`, §8, valid for \(0 \le a \le b\)). Then the rescale to \((0,1)\)
  with the indicator. Then, when \(a = 0\) and \(b \le \pi/2\), **\(t = \tan x\)**
  (`tanSubst`), where every base is positive and `PowerExpand` is exact. Then
  integration by parts.

```mathematica
In[15]:= Integrate[x Exp[-n x]/(Exp[x] + 1), {x, 0, Infinity}, Method -> "Roach", Assumptions -> n > 0]
Out[15]= 1/4 (-Zeta[2, 1 + 1/2 n] + Zeta[2, 1/2 (1 + n)])

In[16]:= Integrate[Log[x]/(1 - x), {x, 0, 1}, Method -> "Roach"]
Out[16]= -1/6 Pi^2

In[17]:= Integrate[Cos[x]^(-2 a - 2) Cos[2 x]^a, {x, 0, Pi/4}, Method -> "Roach", Assumptions -> a > 0]
Out[17]= (Sqrt[Pi] Gamma[1 + a])/(2 Gamma[3/2 + a])

In[18]:= Integrate[ArcSin[x] x^(2 n - 1), {x, 0, 1}, Method -> "Roach", Assumptions -> n > 0]
Out[18]= (Pi - (Sqrt[Pi] Gamma[1/2 + n])/Gamma[1 + n])/(4 n)
```

`In[17]` (Roach 2008 #9) goes by \(t = \tan x\), and `In[18]` (#7) by parts. The
finite interval of the Adamchik–Marichev demonstration integral is two G functions
after the rescale, one of them carrying the indicator:

```mathematica
In[19]:= Integrate[x^(p - 1) (1 - x^2)^(b - 1) BesselJ[v, c x], {x, 0, 1}, Method -> "Roach", Assumptions -> p > 0 && b > 0 && v > 0 && c > 0]
Out[19]= (2^(-1 - v) c^v Gamma[b] Gamma[1/2 (p + v)] HypergeometricPFQ[{1/2 (p + v)}, {1/2 (2 b + p + v), 1 + v}, -1/4 c^2])/(Gamma[1 + v] Gamma[1/2 (2 b + p + v)])

In[20]:= Integrate[1/Sqrt[(1 - x^2) (2 - x^2)], {x, 0, 1}, Method -> "Roach"]
Out[20]= (4 Sqrt[2] Pi^(3/2))/Gamma[-1/4]^2
```

`In[20]` is answered by the elliptic stage that the pinned method runs first. Its
value is \(K(\tfrac12)/\sqrt2\).

**Finishing.** `Roach`finish` applies `FunctionExpand`: the Slater expansion, then
Roach's Formula algorithm (`src/special_functions/hrep_core.c`). It also combines pFq
parameters with `Together`, refines under the assumptions (3 s), and simplifies with
every surviving `MeijerG`/pFq frozen as an opaque symbol. A G function that
`FunctionExpand` cannot reduce **stays in the answer**, which is the method's residual
output form:

```mathematica
In[21]:= Integrate[x^(3/2) Exp[-x] BesselJ[0, x], {x, 0, Infinity}, Method -> "Roach"]
Out[21]= (2 Sqrt[2] MeijerG[{{-3/4, -1/4}, {}}, {{0}, {0}}, 1])/Sqrt[Pi]

In[22]:= N[2 Sqrt[2] MeijerG[{{-3/4, -1/4}, {}}, {{0}, {0}}, 1]/Sqrt[Pi]] - NIntegrate[x^(3/2) Exp[-x] BesselJ[0, x], {x, 0, Infinity}] // Chop
Out[22]= 0
```

**The numeric check.** `Roach`verify` evaluates the answer at a *generic* point of the
assumptions (`genericPt`). The fractional parts lie in \((0.28, 0.36]\), and
integer-assumed variables get 3, 4, …, never 1, because a lost \(\log z\) or \(z^s\)
would not show at a special value. The answer passes if it agrees, to
\(10^{-8}\) relative, with *either* the default `NIntegrate` or a split-interval
quadrature (5 s each). An answer that is not numeric at the point is rejected. If
neither quadrature returns a number, the check is inconclusive and does not reject.

!!! note "Sufficient conditions are not the region of convergence"
    The PBM conditions are sufficient, not necessary. In the Automatic cascade a
    `ConditionalExpression` is therefore a decline: on
    \(x^n e^{-\mu x}/(\beta + x)\) the condition once came back as \(n < 1\) under
    \(n \ge 0\), cutting away a region where the integral is finite. The pinned method
    still returns conditions. On that integrand the current build proves them all
    (`Out[23]`). Read \(n\,\Gamma(n)\) as \(\Gamma(n+1)\), including its limit at
    \(n = 0\).

```mathematica
In[23]:= Integrate[x^n Exp[-mu x]/(beta + x), {x, 0, Infinity}, Method -> "Roach", Assumptions -> n >= 0 && mu > 0 && beta > 0]
Out[23]= beta^n E^(beta mu) n Gamma[n] Gamma[-n, beta mu]
```

---

## 7. Stage five: the Cauchy principal value

Under `PrincipalValue -> True`, `Roach`pvKernel` recognises a factor
\(1/(1 + c x^q)\) with \(c < 0\) as the Hilbert kernel
\(\pi G^{1,1}_{2,2}(|c|x^q \,|\, 0, \tfrac12; 0, \tfrac12)\), with its pole at
\(x_0 = |c|^{-1/q}\). The theorem needs two things:

- \(\int_0^\infty f(x)/(1 + |c|x^q)\,dx\) converges. This is decided by the ordinary
  conditions with the kernel replaced by \(G^{1,1}_{1,1}\), which gives a common
  Mellin strip.
- The other G is analytic at \(x_0\) (`pvSmooth`). A \(p = q\) G must not have its
  singular point \((-1)^{p-m-n}\) there.

The convolution then lands on the unit argument of a \(p = q\) G, often a log case
with no Slater sum. `Roach`gSum` sums it as Mellin–Barnes residues at the left poles
(the right ones when \(|z| > 1\)). It reflects every \(\Gamma(c + w)\) at
\(w = -\beta_0 - K + \varepsilon\), takes the \(\varepsilon^{-1}\) coefficient, and
closes the sum over \(K\) with `Sum`. Every PV answer is checked against a
symmetric-excision quadrature (`verifyPV`), \(\int_0^d (f(p+u) + f(p-u))\,du\) about
each real pole. An unknown pole set rejects.

```mathematica
In[24]:= Integrate[ArcTan[x]/(1 - x^2), {x, 0, Infinity}, PrincipalValue -> True, Method -> "Roach"]
Out[24]= -Catalan

In[25]:= Integrate[x^(s - 1)/(1 - x), {x, 0, Infinity}, PrincipalValue -> True, Method -> "Roach", Assumptions -> 0 < s < 1]
Out[25]= Pi Cot[Pi s]

In[26]:= Integrate[Log[x]/(1 - x^2), {x, 0, Infinity}, PrincipalValue -> True, Method -> "Roach"]
Out[26]= -1/4 Pi^2

In[27]:= Integrate[Exp[-x]/(1 - x), {x, 0, Infinity}, PrincipalValue -> True, Method -> "Roach"]
Out[27]= Pi MeijerG[{{0, 0}, {1/2}}, {{0}, {1/2}}, 1]
```

`Out[24]` is Roach 2008 #20. `Out[27]` is correct (it equals \(e^{-1}\operatorname{Ei}(1)\)),
but the residue sum did not reduce this \(G^{1,2}_{2,2}(1)\) to named functions.

---

## 8. Stage six: antiderivatives by eq. 26

`Roach`RunIndefinite[f, x, True]` expands \(f\) and requires each term to be a power of
\(x\) times **at most one** factor with a G form (`upperTerm`, after `mergePairs`).
`Roach`upper` applies eq. 26 with \(\alpha = (s+1)/q\). A pure power gives the power
rule, or `Log` at \(s = -1\). The result goes through `Roach`finish` and must be free
of `MeijerG`. It must also pass `Roach`verifyD`, which checks the following:

- `PossibleZeroQ[D[F, x] - f]` (5 s), or the residual at two generic points with
  \(x > 0\);
- the residual at the mirrored point \(x < 0\) when the integrand is real there. The
  table's forms are \(x > 0\) forms, and this rejects an answer such as
  \(\sqrt{x^2}\) for \(x\);
- the residual at every parameter candidate the assumptions allow (positive, negative,
  in \((0,1)\), in \((-1,0)\)), with \(x\) at its generic value and at three times it.

The C side then drops an additive constant from a top-level sum
(`roach_drop_additive_constant`), which appears when a G reduces through
\(\operatorname{erfc} = 1 - \operatorname{erf}\).

```mathematica
In[28]:= Integrate[x^2 Erf[x], {x, 0, z}, Method -> "Roach"]
Out[28]= ConditionalExpression[-(-1 + E^z^2 - z^2 + E^z^2 Sqrt[Pi] z^2 Sqrt[-z^2] Erfi[Sqrt[-z^2]])/(3 E^z^2 Sqrt[Pi]), z >= 0]

In[29]:= Integrate[x^a BesselJ[v, x], x, Method -> "Roach"]
Out[29]= (x^(1 + a + v) HypergeometricPFQ[{1/2 (1 + a + v)}, {1/2 (3 + a + v), 1 + v}, -1/4 x^2])/(2^v (1 + a + v) Gamma[1 + v])

In[30]:= Integrate[Erf[x]/x, x, Method -> "Roach"]
Out[30]= (2 x HypergeometricPFQ[{1/2, 1/2}, {3/2, 3/2}, -x^2])/Sqrt[Pi]

In[31]:= G1 = Integrate[SinIntegral[x]/x, x, Method -> "Roach"]
Out[31]= x HypergeometricPFQ[{1/2, 1/2}, {3/2, 3/2, 3/2}, -1/4 x^2]

In[32]:= PossibleZeroQ[D[G1, x] - SinIntegral[x]/x]
Out[32]= True

In[33]:= Integrate[EllipticK[x], x, Method -> "Roach"]
Out[33]= 2 (EllipticE[x] - EllipticK[x] + x EllipticK[x])

In[34]:= Integrate[Log[1 + x]/x, x, Method -> "Roach"]
Out[34]= -PolyLog[2, -x]
```

`Out[28]` is the definite form with a symbolic endpoint, and its condition \(z \ge 0\)
is the \(x > 0\) restriction of the table. For \(z > 0\) one has
\(\sqrt{-z^2}\operatorname{erfi}\sqrt{-z^2} = -z\operatorname{erf} z\), so `Out[28]` is
\(\tfrac13 z^3\operatorname{erf} z + ((1+z^2)e^{-z^2} - 1)/(3\sqrt\pi)\).

**Declines.** Eq. 26 is undefined when \(\alpha + b_j\) is a non-positive integer for
some \(j \le m\), a Gamma pole on both sides of the contour (\(\int dx/x\) is the
simplest case). Two transcendental factors are outside the indefinite form. The
parameter sweep of `verifyD` rejects an answer that is right only for some values of a
parameter:

```mathematica
In[35]:= Integrate[BesselJ[0, x]/x, x, Method -> "Roach"]
Out[35]= Integrate[BesselJ[0, x]/x, x, Method -> "Roach"]

In[36]:= Integrate[Exp[-x] BesselJ[0, x], x, Method -> "Roach"]
Out[36]= Integrate[BesselJ[0, x]/E^x, x, Method -> "Roach"]

In[37]:= Integrate[x^2 Sqrt[-1 + a + 2 x^4], x, Method -> "Roach"]
Out[37]= Integrate[x^2 Sqrt[-1 + a + 2 x^4], x, Method -> "Roach"]
```

For `In[37]`, the table's \((b+t)^{-a} = b^{-a}(1 + t/b)^{-a}\) holds only for
\(b \notin (-\infty, 0]\). The elliptic answer it produces is \(-f\) for \(a < 1\) once
\(2x^4 > 1 - a\), and the sweep finds that. Indefinite `Integrate` does not pass its
`Assumptions` to this stage (`try_roach_indefinite` sends `True`), so the answer is
rejected even under `Assumptions -> a > 1`.

---

## 9. Interaction with neighbouring methods

**Definite, Automatic.** `Roach`RunEarly` runs before Newton–Leibniz and
DiffUnderInt, but only on integrands that `Roach`coveredQ` admits: every term has at
most two G factors, and at least one of them is a higher transcendental function from
`$special` (Bessel, Struve, the error and exponential integrals, `Gamma`, Fresnel,
the complete elliptic integrals, pFq, `MeijerG`). Those two stages run a nested
cascade per attempt and grind on this class. The demonstration integral `In[19]` spent
over 60 s there. Elementary integrands keep the Newton–Leibniz route and its form.
After every other stage, the elliptic stage and then `Roach`Run` are the last
fallback, followed only by the G&R table. Where DiffUnderInt also closes an integral,
its form wins, being earlier. Under `PrincipalValue` only the PV entry runs, after
the residue, Mellin-PV and Newton–Leibniz stages. Newton–Leibniz's `Integrate::idiv`
is held until it has run.

```mathematica
In[38]:= Integrate[ArcCot[x]/(1 + x), {x, 0, Infinity}]
Out[38]= Catalan + 1/4 Pi Log[2]

In[39]:= Integrate[x^2 Erf[x], {x, 0, z}]
Out[39]= -1/(3 Sqrt[Pi]) + (1 + z^2 + E^z^2 Sqrt[Pi] z^3 Erf[z])/(3 E^z^2 Sqrt[Pi])
```

`In[39]` takes the Newton–Leibniz route (RischTranscendental's antiderivative), so it
carries no condition and no `Erfi[Sqrt[-z^2]]`.

**Indefinite, Automatic.** Stage 19 runs after ParallelMixedSpecial (18) and before
the G&R table (20), with a 5 s budget. Most of its class is closed earlier:
`14d BesselHypergeometric` closes \(x^a J_v(x)\), `12 DerivativeDivides` closes
\(\arctan x/x\) (in a longer polylogarithm form), and `13 RischTranscendental` closes
\(x^2\operatorname{erf} x\). What reaches stage 19 is mostly special functions over
\(x\), such as \(\operatorname{erf}(x)/x\):

```mathematica
In[40]:= Integrate[Erf[x]/x, x]
Out[40]= (2 x HypergeometricPFQ[{1/2, 1/2}, {3/2, 3/2}, -x^2])/Sqrt[Pi]

In[41]:= Integrate[ArcTan[x]/x, x, Method -> "Roach"]
Out[41]= (1/2*I) (PolyLog[2, -I x] - PolyLog[2, I x])
```

On a binomial Chebychev differential already proved non-elementary, the stage-19 slot
runs `integrate_chebychev_hypergeometric` instead. That gives the branch-safe 2F1
directly. Roach's route went through a slow `FunctionExpand` and the off-branch
rewrite \((b + ax^r)^q = b^q(1 + ax^r/b)^q\).

**Related definite methods.** `"MeijerConvolution"` handles products of Bessel,
exponential, trigonometric and \((a^2+x^2)^{-r}\) kernels at arbitrary scales on the
half line, and runs earlier. `"IntegralRepresentation"` recognises integrands that
*are* a representation (see [its page](integral-representation.md)). `"Ramanujan"`
(the Mellin method, [Mellin transforms](mellin.md)) owns the general half-line Mellin
moments, so many one-G integrals never reach Roach in the cascade.

```mathematica
In[42]:= Integrate[Exp[-x] BesselJ[0, x] BesselJ[1, x], {x, 0, Infinity}]
Out[42]= MeijerG[{{0, 0, 1/2}, {}}, {{1/2}, {-1/2, -1/2}}, 4]/Pi
```

`Out[42]` is a correct but unreduced answer (it is 0.178681…, which `NIntegrate`
confirms). Two factors of one argument were fused into one G by `mergePairs`, and the
result \(G^{1,3}_{3,3}(4)\) has no Slater sum that `FunctionExpand` reduces.

---

## 10. Scope and how it fits the cascade

**Pinning.** `Method -> "Roach"` on a definite integral (any real interval, with
`Assumptions` and `PrincipalValue`) or an indefinite one. There are no synonyms.

!!! note "A dispatch quirk on indefinite integrals"
    In the indefinite method switch of `src/calculus/integrate.c`, the case labels
    of the definite-only mechanisms (`"NewtonLeibniz"`, `"Residue"`,
    `"DiffUnderInt"`, `"Symmetry"`, `"Beta"`, `"IntegralRepresentation"`, ...) fall
    through to `case METHOD_ROACH`. So `Integrate[f, x, Method -> "NewtonLeibniz"]`
    runs this stage's eq. 26, although the comment there says those mechanisms leave
    an indefinite integral unevaluated.

**Stage labels.** Indefinite: `19 RoachMeijerG` in the cascade profile
(`ip_stage_name`). The definite cascade has no profile table. Its two slots are the
early one (before Newton–Leibniz) and the late one (after DiffUnderInt and the
elliptic stage, before the G&R table).

**Budgets.**

| constant | value | applies to |
|---|---|---|
| `ROACH_CASCADE_BUDGET_SECONDS` | 10 s | each definite cascade call (early, late, PV), as `TimeConstrained[..., $Failed]` |
| `ROACH_INDEFINITE_BUDGET_SECONDS` | 5 s | indefinite stage 19 |
| per atom in `Roach`decide` | 1 s `Refine` + 1 s `Simplify` | each relational condition; 2 s for the folded condition |
| `Roach`verify` | 5 s per quadrature | the numeric check (`verifyPV`: 10 s) |
| `Roach`finish` | 3 s `Refine`, 5 s `Simplify` | the reduction of the G result |

A pinned call is unbudgeted at the top level. A timed-out cascade call is a decline
and is not resumed.

**Measured.** `tests/RoachCorpus.m` collects the test integrals of Roach's 2008 paper
(30 definite integrals and 11 pFq values) and his ISSAC '96 and '97 galleries: 65
records in all, with references computed independently by mpmath. The runner
(`test_roach_corpus.c`, plain `Integrate`) holds 56 of them as CORRECT in
`tests/RoachCorpus.baseline`, including 29 of the 30 definite integrals, and treats
WRONG as assert-empty. R08-07 (`In[18]`) is not in the baseline under plain
`Integrate`, although the pinned method closes it.

**Known limits.**

- At most two G factors per term: no three-G theorem, no integral transforms and no
  fractional integrals.
- A G function that `FunctionExpand` leaves is returned in the definite form
  (`Out[21]`, `Out[27]`, `Out[42]`) but declines in the indefinite form.
- `x BesselK[0, x]` and `ExpIntegralEi[-x]` decline in the indefinite form: eq. 26
  gives \(G^{2,1}_{1,3}\) and \(G^{2,1}_{2,3}\) results that `FunctionExpand`
  leaves as `MeijerG`.
- The validity conditions are sufficient only. `Roach`decide` refines each atom
  independently, so a condition that follows only from several assumptions together
  can stay symbolic.
- Indefinite calls ignore `Assumptions`.

---

Next: **[The CRC integral table](crc-table.md)** · [All integration methods](index.md)

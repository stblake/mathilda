# Polylogarithm ladders

`Method -> "PolyLogLadder"` integrates a family of integrands whose
antiderivatives are **not elementary but are polylogarithmic**: a rational
function times powers of a logarithm, a rational function times a polylogarithm,
a polynomial times a trigonometric or hyperbolic rational function, and a
polynomial times the logarithm of a trigonometric rational function. Each answer
is assembled from exact identities, the polylogarithm *ladders*, and then checked
by differentiation.

```mathematica
In[1]:= Integrate[Log[x]/(1 + x^2), x, Method -> "PolyLogLadder"]
Out[1]= (-1/2*I) (Log[1 + I x] Log[x] + PolyLog[2, -I x]) + (1/2*I) (Log[1 - I x] Log[x] + PolyLog[2, I x])

In[2]:= Integrate[Log[x]/(1 + x^2), {x, 0, 1}]
Out[2]= -Catalan
```

The integrand \(\log x/(1+x^2)\) has no elementary antiderivative. The Risch
algorithm proves that (§7), and stops there, because Liouville's theorem allows
only logarithms with constant coefficients and a logarithm \(\log x\) multiplied
by another logarithm is not of that form. The antiderivative becomes expressible
once \(\mathrm{Li}_2\) is allowed. The definite value \(-G\) (Catalan's constant)
then comes from the endpoint values of that antiderivative. The stage was added
(v0.458) because this class was the largest single failure class in the Mathar
integral corpus: `Integrate[Log[x]/(1 + x^2), x]`, `Integrate[Log[x]^2/(1 + x),
x]` and `Integrate[x^2 Csc[x], x]` all came back unevaluated
(`docs/design/mathar_integrate_triage.md`).

---

## 1. The mathematical idea

### Polylogarithms and their derivative ladder

The polylogarithm of order \(s\) is

\[
\mathrm{Li}_s(z) = \sum_{k\ge 1} \frac{z^k}{k^s}, \qquad
\mathrm{Li}_1(z) = -\log(1-z),
\]

continued analytically to \(\mathbb{C}\setminus[1,\infty)\). The whole method
rests on one differentiation rule:

\[
\frac{d}{dz}\,\mathrm{Li}_{s+1}(z) = \frac{\mathrm{Li}_s(z)}{z}.
\]

Each \(\mathrm{Li}_{s+1}\) sits one rung above \(\mathrm{Li}_s\). Integrating
\(\mathrm{Li}_s(z)/z\) climbs one rung, and integration by parts against
\(\log z\) or a power of \(x\) moves down. A *ladder* is a closed formula that
combines both moves.

### The logarithmic ladder

Write \(W = ax+b\) for a linear log kernel and let \(c \ne 0\). Repeated
integration by parts gives, for every \(k\ge 1\),

\[
\int \frac{\log^k W}{W-c}\,dW = \log^k W\,\log\!\Big(1-\frac{W}{c}\Big)
 + k\sum_{t=0}^{k-1} (-1)^t \frac{(k-1)!}{(k-1-t)!}\,
   \log^{k-1-t} W\;\mathrm{Li}_{t+2}\!\Big(\frac{W}{c}\Big).
\]

Differentiating each term with the rule above telescopes to \(\log^k W/(W-c)\).
Together with three elementary identities,

\[
\int W^n\log^k W\,dW = \sum_{j=0}^{k} (-1)^j\frac{k!}{(k-j)!}
   \frac{W^{n+1}\log^{k-j}W}{(n+1)^{j+1}}\;(n\ne -1),\qquad
\int\frac{\log^k W}{W}\,dW = \frac{\log^{k+1}W}{k+1},
\]
\[
\int \frac{\log^k W}{(W-c)^m}\,dW = \frac{\log^k W\,(W-c)^{1-m}}{1-m}
 - \frac{k}{1-m}\int\frac{\log^{k-1}W\,(W-c)^{1-m}}{W}\,dW \quad (m\ge 2),
\]

this integrates \(R(W)\log^k W\) for every rational \(R\) whose denominator
splits into linear factors. The partial fraction expansion of \(R\) in \(W\)
reduces the problem to these four shapes.

### The exponential ladder

Let \(T = e^{\beta x}\). For a constant \(\rho \ne 0\),

\[
\int \frac{x^n}{T-\rho}\,dx = -\frac{1}{\rho}\sum_{k=0}^{n}
  \frac{n!}{(n-k)!}\,\frac{x^{n-k}}{\beta^{k+1}}\,
  \mathrm{Li}_{k+1}\!\Big(\frac{\rho}{T}\Big),
\]

because \(\frac{d}{dx}\mathrm{Li}_{k+1}(\rho e^{-\beta x}) = -\beta\,
\mathrm{Li}_k(\rho e^{-\beta x})\). A repeated root \((T-\rho)^{-m}\) is the
\((m-1)\)-th \(\rho\)-derivative of this formula divided by \((m-1)!\). With
\(\beta = i\omega\), every polynomial times a rational function of
\(\sin\omega x,\cos\omega x\) becomes a sum of these terms after `TrigToExp`.

### Liouville's theorem, one level up

Liouville's theorem says that an elementary antiderivative of \(f \in K\) has the
form \(v_0 + \sum c_k\log v_k\). Baddoura extended the theorem to
antiderivatives that may also use dilogarithms: they have the form
\(v_0 + \sum c_k \log v_k + \sum d_j\,\mathrm{Li}_2(u_j)\) with
\(u_j, v_k \in K\) and constant \(c_k, d_j\), up to some further explicit
products of logarithms. The ladders above produce exactly antiderivatives of that
shape, and the higher \(\mathrm{Li}_n\) the analogous shape one order higher.
`"PolyLogLadder"` is **not** a decision procedure for that wider class. It is a
set of exact constructions for a recognised family, and it declines on
everything else.

### References

1. L. Lewin, *Polylogarithms and Associated Functions*, North-Holland, 1981.
   This is the standard reference for the ladder and inversion identities.
2. J. Baddoura, *Integration in finite terms with elementary functions and
   dilogarithms*, Journal of Symbolic Computation **41** (2006), 909–942.
3. K. S. Kölbig, *Nielsen's generalized polylogarithms*, SIAM J. Math. Anal.
   **17** (1986), 1232–1258.
4. D. Zagier, *The dilogarithm function*, in *Frontiers in Number Theory,
   Physics, and Geometry II*, Springer, 2007, 3–65.
5. M. Bronstein, *Symbolic Integration I: Transcendental Functions*, 2nd ed.,
   Springer, 2005. Chapter 5 covers the elementary side that this stage extends.

---

## 2. The driver

The method is a lazily loaded package, `src/internal/PolyLogLadder.m`, and a C
stage, `try_polylogladder` in `src/calculus/integrate.c`. The entry point
`PolyLogLadder`Integrate[f, x]` tries four routes in order and accepts the first
that succeeds:

| Route | Function | Integrand class |
|---|---|---|
| log kernel | `PolyLogLadder`Run` | \(R_0(x) + \sum R_{ik}(x)\log^k w_i\), \(w_i\) linear or Möbius, or a split real polynomial |
| polylog kernel | `PolyLogLadder`PLRun` | \(R_0(x) + \sum R_i(x)\,\mathrm{Li}_{n_i}(a_i(x))\), \(n_i\ge 2\) |
| exponential | `PolyLogLadder`TrigRun` | polynomial \(\times\) rational function of trig/hyperbolic/exponential kernels of one frequency |
| log of a trig rational | `PolyLogLadder`LTRun` | \(P(x)\log G\), \(P\) a polynomial, \(G\) a trig/hyperbolic rational |

Each route returns `$Failed` outside its class. A candidate is then accepted
only if `PolyLogLadder`Check` passes. The check evaluates \(F' - f\) to 30
digits at five points, \(x \in \{0.37, 0.71, 2.3, -1.7, 3.9\}\), which lie on
both sides of the first poles of `Tan` and of a logarithm of a trig function. Any
other free symbols are first fixed at generic rationals. The residual must be
below \(10^{-12}(1+|f|)\). Inside a definite integral the points are three
interior points of the interval instead. The constructions are exact, so this
check guards only against an implementation slip.

The C stage adds three guards:

- **Lazy load.** The package is loaded on the first call
  (`mathilda_lazy_load_module`, messages suppressed). If the file cannot be
  found, the stage posts `Integrate`PolyLogLadder::nofile` and declines from then
  on.
- **Quiet call.** The package runs under `mth_msg_suppress_push`, so an internal
  `Solve` or `Simplify` message never reaches the user or `Check[]`.
- **Strict result filter.** Any atom (the package's `$Failed`, possibly with a
  context prefix), any result that still contains `Integrate`, `Return` or
  `Throw`, or an unchanged call is a decline.

The route that integrates a pure exponential integrand is skipped at
`g_integrate_depth > 1` (`pll_exponential_only`). Another stage's reduction can
turn an elementary integrand into a non-elementary piece such as
\(u e^{2u}/(1+e^u)^2\). A dilogarithm answer for that piece used to leave
cancelling, uncombined `PolyLog` terms in the final result, and it broke a
definite limit at 0. The exponential route therefore answers only the user's own
integrand.

---

## 3. The log-kernel route

### 3.1 Partial fractions in the kernel variable

`PolyLogLadder`Run` collects the logarithms \(\log w_i\) that depend on \(x\) and
replaces each with a fresh symbol \(L_i\). It requires the integrand to be
polynomial in the \(L_i\) and rational in \(x\), with no other transcendental
head of \(x\). It then integrates each coefficient \(R_{ik}(x)\,L_i^k\)
separately. For a linear kernel it substitutes \(x = (W-b)/a\), so that
\(\log w_i\) *is* \(\log W\). No logarithm is split into a sum and no branch
needs tracking. `PolyLogLadder`Ladder` then splits \(R\) into its polynomial part
(`PowLog`) and the partial fractions at each root (`PoleTerm`). A simple pole
uses `SimpleLog`, the ladder above. A higher-order pole uses the reduction
identity, which recurses on a lower log power.

```mathematica
In[3]:= F1 = Integrate[Log[x]^3/(1 - x), x, Method -> "PolyLogLadder"]
Out[3]= -Log[1 - x] Log[x]^3 - 3 (Log[x]^2 PolyLog[2, x] - 2 Log[x] PolyLog[3, x] + 2 PolyLog[4, x])

In[4]:= Simplify[D[F1, x] - Log[x]^3/(1 - x)]
Out[4]= 0

In[5]:= Integrate[x^2 Log[x]^2, x, Method -> "PolyLogLadder"]
Out[5]= 2/27 x^3 - 2/9 x^3 Log[x] + 1/3 x^3 Log[x]^2
```

`In[3]` uses all three rungs, up to \(\mathrm{Li}_4\). `In[5]` uses only the
polynomial part (`PowLog`). A double pole goes through the reduction identity,
whose \(k-1 = 0\) remainder is a rational integral passed back to `Integrate`:

```mathematica
In[6]:= F2 = Integrate[Log[x]/(x - 1)^2, x, Method -> "PolyLogLadder"]
Out[6]= -2 ArcTanh[-1 + 2 x] - Log[x]/(-1 + x)

In[7]:= Simplify[D[F2, x] - Log[x]/(x - 1)^2]
Out[7]= 0
```

### 3.2 Roots of the denominator

`PolyLogLadder`RootsMult` factors the denominator. Each irreducible factor of
degree at most `PolyLogLadder`$maxDenDegree` (4) is solved in radicals, and its
roots inherit the factor's multiplicity. Any `Root` object, a factor of degree 5
or more, or a root count that does not match the degree makes the route decline.
A quintic that factors is therefore fine, and an irreducible quintic is not:

```mathematica
In[8]:= Integrate[Log[x]/(1 + x^5), x, Method -> "PolyLogLadder"]
Out[8]= 1/5 (Log[x] Log[1 + x] + PolyLog[2, -x]) + 1/5 (-1)^(4/5) (Log[x] Log[1 - (-1)^(1/5) x] + PolyLog[2, (-1)^(1/5) x]) - 1/5 (-1)^(3/5) (Log[x] Log[1 + (-1)^(2/5) x] + PolyLog[2, -(-1)^(2/5) x]) + 1/5 (-1)^(2/5) (Log[x] Log[1 - (-1)^(3/5) x] + PolyLog[2, (-1)^(3/5) x]) - 1/5 (-1)^(1/5) (Log[x] Log[1 + (-1)^(4/5) x] + PolyLog[2, -(-1)^(4/5) x])

In[9]:= Integrate[Log[x]/(2 + x + x^5), x, Method -> "PolyLogLadder"]
Out[9]= Integrate[Log[x]/(2 + x + x^5), x, Method -> "PolyLogLadder"]
```

Symbolic parameters are allowed in the kernel and in \(R\):

```mathematica
In[10]:= Integrate[Log[a x + b]/(x - 1), x, Method -> "PolyLogLadder"]
Out[10]= Log[b + a x] Log[1 - (b + a x)/(a + b)] + PolyLog[2, (b + a x)/(a + b)]
```

!!! note "Parameter names"
    The first half of `PolyLogLadder.m` writes its summation indices and pattern
    names (`t`, `j`, `k`, `c`) in the user's context. A parameter with one of
    those names can collide with them; see §9.

### 3.3 Logarithms of quadratics and beyond: splitting

A kernel \(\log P(x)\), where \(P\) has degree at least 2, real numeric
coefficients and **no real root**, is split over its conjugate root pairs
(`SplitRoots`, `SplitAll`). For real \(x\) and any real point \(p\),

\[
\log P(x) = \log P(p) + \sum_{r} m_r \log\frac{x-r}{p-r}.
\]

This holds exactly, because conjugate factors have arguments that sum to zero
and \(P(x)/P(p) > 0\). The point \(p\) is chosen per partial-fraction term of
\(R\): the term's rational real pole if it has one, otherwise 0. Every kernel is
then 1 at the pole, so the ladder's \(\log W\log(1-W)\) vanishes there. Without
this choice, the endpoint value would be two divergent logarithms whose
cancellation becomes visible only after simplification.

```mathematica
In[11]:= Integrate[Log[1 + x^2]/x, x, Method -> "PolyLogLadder"]
Out[11]= Log[I (-I + x)] Log[1 - I (-I + x)] + Log[-I (I + x)] Log[1 + I (I + x)] + PolyLog[2, I (-I + x)] + PolyLog[2, -I (I + x)]

In[12]:= Integrate[Log[1 + x + x^2]/x, {x, 0, 1}]
Out[12]= 1/9 Pi^2

In[13]:= Integrate[Log[1 + x^2]/(1 + x^2), {x, 0, 1}]
Out[13]= -Catalan + 1/2 Pi Log[2]
```

A polynomial with a real root is not split. Across that root the identity would
need a branch term, so the route declines:

```mathematica
In[14]:= Integrate[Log[x^2 + x - 1]/x, x, Method -> "PolyLogLadder"]
Out[14]= Integrate[Log[-1 + x + x^2]/x, x, Method -> "PolyLogLadder"]
```

### 3.4 Möbius kernels and orientation

A kernel \(\log M\) with \(M = (\alpha x+\beta)/(\gamma x+\delta)\) and
\(\alpha\delta-\beta\gamma \ne 0\) (`PolyLogLadder`Moebius`) is integrated in
\(u = M\). The inverse \(x(u)\) is again Möbius, so \(R(x(u))\,x'(u)\) stays
rational and the ladder applies in \(u\) (`KernelPiece`). The pair
\((M,\log M)\) may be replaced by \((1/M, -\log M)\) with no change in
derivative. For a real kernel, `OrientedPiece` takes the orientation with
\(|u(0.37)| \le 1\). Then \(\mathrm{Li}_n(u/c)\) can meet its cut only at a
singularity of the integrand. That is why `Log[1 + x]/(x - 2)` comes out in the
kernel \(3/(1+x)\):

```mathematica
In[15]:= Integrate[Log[1 + x]/(x - 2), x, Method -> "PolyLogLadder"]
Out[15]= 1/2 Log[1 + x]^2 + Log[1 + x] Log[1 - 3/(1 + x)] - PolyLog[2, 3/(1 + x)]

In[16]:= F3 = Integrate[Log[(1 + x)/(1 - x)]/x, x, Method -> "PolyLogLadder"]
Out[16]= Log[(1 + x)/(1 - x)] Log[1 - (1 - x)/(1 + x)] - Log[(1 + x)/(1 - x)] Log[1 + (1 - x)/(1 + x)] + PolyLog[2, -(1 - x)/(1 + x)] - PolyLog[2, (1 - x)/(1 + x)]

In[17]:= Integrate[Log[(1 + x)/(1 - x)]/x, {x, 0, 1}]
Out[17]= 1/4 Pi^2
```

The value \(\pi^2/4 = 2\sum_{k\ge0}(2k+1)^{-2}\) is the classical one.

### 3.5 Products of two kernels: polarisation

A bilinear term \(R\,L_iL_j\) in two distinct linear kernels is polarised:

\[
L_iL_j = \tfrac12\big(L_i^2 + L_j^2 - (L_i-L_j)^2\big).
\]

The difference \(L_i - L_j = \log w_i - \log w_j\) differs from
\(\log(w_i/w_j)\) only by a piecewise constant \(2\pi i n\). The code handles it
as the Möbius kernel \(u = w_i/w_j\) and then replaces `Log[u]` in the ladder's
answer by \(L_i - L_j\) itself. This is exact because the ladder uses only
\(\frac{d}{du}\log u = 1/u\), which \(L_i - L_j\) satisfies everywhere. Mixed
terms of higher degree, or a product with a non-linear kernel, make the route
decline.

```mathematica
In[18]:= F4 = Integrate[Log[x] Log[1 + x]/x, x, Method -> "PolyLogLadder"]
Out[18]= 1/6 Log[x]^3 - 1/6 (Log[x] - Log[1 + x])^3 + 1/6 Log[1 + x]^3 + 1/2 (Log[1 + x]^2 Log[1 - 1/(1 + x)] + 2 (-Log[1 + x] PolyLog[2, 1/(1 + x)] - PolyLog[3, 1/(1 + x)])) + 1/2 ((Log[x] - Log[1 + x])^2 Log[1 - x/(1 + x)] + 2 ((Log[x] - Log[1 + x]) PolyLog[2, x/(1 + x)] - PolyLog[3, x/(1 + x)]))

In[19]:= PossibleZeroQ[D[F4, x] - Log[x] Log[1 + x]/x]
Out[19]= True

In[20]:= Integrate[Log[1 - x] Log[1 + x]/x, {x, 0, 1}]
Out[20]= -5/8 Zeta[3]
```

---

## 4. The polylogarithm-kernel route

`PolyLogLadder`PLRun` takes \(R_0 + \sum R_i(x)\,\mathrm{Li}_{n_i}(a_i(x))\), with
each \(n_i\) an integer \(\ge 2\) and each argument either Möbius or a monomial
\(c\,x^k\) with \(|k|\ge 2\). It requires the integrand to be linear in the
`PolyLog` kernels. It moves *down* the ladder by parts. For a Möbius argument,
`PLKernel` first substitutes \(u = a(x)\), so that \(w = u\) and
\(w'/w = 1/u\). A monomial keeps \(t = x\), with \(t\,w'/w = k\). With the
partial fractions \(Q = r/t + s/(t-1) + \tilde Q\) and
\(P = \int\tilde Q\,dt\), `PLCore` applies

\[
\int Q\,\mathrm{Li}_n(w)\,dt = \frac{r}{k}\mathrm{Li}_{n+1}(w) + P\,\mathrm{Li}_n(w)
 - k\int\frac{P}{t}\mathrm{Li}_{n-1}(w)\,dt + s\,U_n(t),
\]

and recurses until \(\mathrm{Li}_1(w) = -\log(1-w)\), which the log-kernel route
finishes. The construction needs \(P\) to be rational, so every pole of \(Q\)
other than \(t=0\) (and \(t=1\) when \(w=t\)) must have zero residue. That always
holds for a polynomial \(R\) with a Möbius argument. The unit pole
\(U_n = \int \mathrm{Li}_n(t)/(t-1)\,dt\) is closed only for \(n = 2, 3\)
(`PLUnitPole`, with \(U_3 = \log(1-t)\mathrm{Li}_3(t) + \mathrm{Li}_2(t)^2/2\)).
Finally `PLTidy` rewrites `ArcTanh` as logarithms, pulls positive rational content
out of logarithms, and collects the result over its kernels.

```mathematica
In[21]:= Integrate[x^3 PolyLog[3, -x^2], x, Method -> "PolyLogLadder"]
Out[21]= 1/32 x^2 (-2 + x^2) - 1/16 (-1 + x) (1 + x) (1 + x^2) Log[1 + x^2] - 1/8 x^4 PolyLog[2, -x^2] + 1/4 x^4 PolyLog[3, -x^2]

In[22]:= Integrate[x PolyLog[3, x], {x, 0, 1}]
Out[22]= 3/16 - 1/24 Pi^2 + 1/2 Zeta[3]

In[23]:= Integrate[x^2 PolyLog[3, 1/(x + 1)], {x, 0, 1}]
Out[23]= -17/108 - 1/36 Pi^2 + 35/27 Log[2] - 1/18 Pi^2 Log[2] - 4/9 Log[2]^2 + 1/9 Log[2]^3 + 1/4 Zeta[3]
```

`In[23]` is problem 8 of the ISSAC '97 integration challenge. The two declines
below are principled. \(\int\mathrm{Li}_2(t)/(t-2)\,dt\) is not a classical
polylogarithm (a nonzero residue away from 0 and 1), and the unit pole is not
closed above \(n=3\):

```mathematica
In[24]:= Integrate[PolyLog[2, x]/(x - 2), x, Method -> "PolyLogLadder"]
Out[24]= Integrate[PolyLog[2, x]/(-2 + x), x, Method -> "PolyLogLadder"]

In[25]:= Integrate[PolyLog[4, x]/(x - 1), x, Method -> "PolyLogLadder"]
Out[25]= Integrate[PolyLog[4, x]/(-1 + x), x, Method -> "PolyLogLadder"]
```

---

## 5. The exponential route

`PolyLogLadder`TrigRun` accepts a polynomial in \(x\) times a rational function
of kernels of **affine** argument: `Sin`…`Csc`, `Sinh`…`Csch`, or `E^(a x + b)`.
It checks five conditions:

1. **A polynomial weight.** Some \(x\) must remain once the kernels are set to
   1. A pure trig rational belongs to `"Weierstrass"`.
2. **No logarithm or polylogarithm** in the integrand.
3. **No mixing.** Circular kernels may not appear together with hyperbolic or
   exponential ones.
4. **One base frequency.** All linear coefficients must be rational multiples of
   one coefficient \(c_0\). Then \(T = e^{\beta x}\) with \(\beta = c_0/q\)
   (times \(i\) for circular kernels), and \(q\) is the LCM of the denominators.
5. **A common shift.** If every argument is a multiple of one \(x+s\), the
   integral is taken in \(y = x+s\). This keeps the roots in \(T\) clean.

After `TrigToExp` the integrand is \(\sum_n x^n N_n(T)/D(T)\). Partial fractions
in \(T\) give three kinds of term:

- exponential polynomials, which go back to `Integrate`;
- the exponential ladder `ExpLadder` at each root \(\rho \ne 0\), with
  \(\rho\)-derivatives at repeated roots;
- a pole at \(T=0\), which gives elementary \(x^n e^{-j\beta x}\) terms.

```mathematica
In[26]:= F5 = Integrate[x^2 Csc[x], x, Method -> "PolyLogLadder"]
Out[26]= I (I x^2 Log[1 + E^(-I x)] - 2 x PolyLog[2, -E^(-I x)] + (2*I) PolyLog[3, -E^(-I x)]) + I (-I x^2 Log[1 - E^(-I x)] + 2 x PolyLog[2, E^(-I x)] - (2*I) PolyLog[3, E^(-I x)])

In[27]:= Simplify[D[F5, x] - x^2 Csc[x]]
Out[27]= 0

In[28]:= Integrate[x Csc[x], {x, 0, Pi/2}]
Out[28]= 2 Catalan

In[29]:= F6 = Integrate[x E^(2 x)/(1 + E^x), x, Method -> "PolyLogLadder"]
Out[29]= E^x (-1 + x) - 1/2 x^2 - x Log[1 + E^(-x)] + PolyLog[2, -1/E^x]

In[30]:= Simplify[D[F6, x] - x E^(2 x)/(1 + E^x)]
Out[30]= 0
```

Each recognition condition corresponds to a decline: no polynomial weight,
incommensurable frequencies, and mixed circular and hyperbolic kernels:

```mathematica
In[31]:= Integrate[Sec[x]^2, x, Method -> "PolyLogLadder"]
Out[31]= Integrate[Sec[x]^2, x, Method -> "PolyLogLadder"]

In[32]:= Integrate[x/(2 + Sin[Sqrt[2] x] + Sin[x]), x, Method -> "PolyLogLadder"]
Out[32]= Integrate[x/(2 + Sin[x] + Sin[Sqrt[2] x]), x, Method -> "PolyLogLadder"]

In[33]:= Integrate[x Sin[x] Sinh[x]/(1 + Cos[x]), x, Method -> "PolyLogLadder"]
Out[33]= Integrate[(x Sin[x] Sinh[x])/(1 + Cos[x]), x, Method -> "PolyLogLadder"]
```

---

## 6. The log-of-a-trig-rational route

`PolyLogLadder`LTRun` takes \(P(x)\log G\). Here \(P\) is a polynomial and \(G\)
is a rational function of trig or hyperbolic functions of arguments \(c\,x\) with
no constant term and one base frequency. Only one logarithm is allowed. In
\(T = e^{\beta x}\) write \(G = K\,T^e\prod(T-\rho)^m\), where multiplicities are
negative for denominator roots. Then

\[
\frac{d}{dx}\log G = \frac{d}{dx}\Big[e\beta x + \sum m\log\big(1 - T/\rho\big)\Big]
\]

exactly. So \(\log G = D(x) + L(x)\), with
\(L = e\beta x + \sum m\log(1-T/\rho)\) and \(D = \log G - L\) **piecewise
constant**. \(D\) jumps by \(2\pi i\) wherever a factor crosses a branch cut.
Hence

\[
\int P\log G = D(x)\int P + \int P\,L,
\]

and \(\int x^n\log(1-T/\rho) = -\int x^n\mathrm{Li}_1(T/\rho)\) is the
exponential ladder (`LTLiLadder`). Outside a definite integral, \(D\) stays
**symbolic**. The answer below contains the factor
`(I x - Log[1 - E^(I x)] - Log[1 + E^(I x)] + Log[Sin[x]])`, which has derivative
0 wherever it is continuous. The answer is therefore an antiderivative on *every*
interval, not just near one sample point:

```mathematica
In[34]:= F7 = Integrate[Log[Sin[x]], x, Method -> "PolyLogLadder"]
Out[34]= (-1/2*I) x^2 + x (I x - Log[1 - E^(I x)] - Log[1 + E^(I x)] + Log[Sin[x]]) + I PolyLog[2, -E^(I x)] + I PolyLog[2, E^(I x)]

In[35]:= Simplify[D[F7, x] - Log[Sin[x]]]
Out[35]= 0
```

!!! note "Why D is kept symbolic"
    An earlier version replaced \(D\) by its value at \(x = 0.37\). That form is
    an antiderivative only on the interval around 0.37. Past the pole of
    \(\tan 2x\) at \(\pi/4\), `Integrate[Log[-I + Tan[2 x]], x]` was off by
    \(2\pi i\). A benchmark against FriCAS (benchmarks/259-transcendental-decision,
    case tani-rand-9) found it.

Inside a definite integral, Newton–Leibniz binds
``Integrate`$DefiniteInterval = {a, b}``, and `PolyLogLadder`IntervalD` replaces
\(D\) by \(\log\!\big(K\prod(-\rho)^m\big) + 2\pi i n\). The integer \(n\) is
read at the midpoint and must be the same at 31 points across \((a,b)\). This
form has finite endpoint values. If \(n\) changes inside the interval, the
stage **declines** rather than telescope across the jump:

```mathematica
In[36]:= Integrate[x Log[Sin[x]], {x, 0, Pi}]
Out[36]= -1/2 Pi^2 Log[2]

In[37]:= Integrate[x Log[2 Cos[x]], {x, 0, Pi/2}]
Out[37]= -7/16 Zeta[3]

In[38]:= Quiet[Integrate[Log[-I + Tan[x]], {x, 0, 3}, Method -> "NewtonLeibniz"]]
Out[38]= Integrate[Log[-I + Tan[x]], {x, 0, 3}, Method -> "NewtonLeibniz"]
```

As a second safeguard, Newton–Leibniz always runs its continuity cross-check
when the antiderivative contains a `Log` or `PolyLog` of an exponential of \(x\)
(`nl_has_exp_polylog` in `src/calculus/integrate_newton_leibniz.c`).

---

## 7. Graded worked examples

**A certificate of non-elementarity.** The stage never certifies anything itself.
The Risch decision procedure supplies the certificate that justifies the
polylogarithmic answer in `In[1]`:

```mathematica
In[39]:= Risch`ElementaryIntegralQ[Log[x]/(1 + x^2), x]
Out[39]= False
```

**Easy: one kernel, a rational weight.**

```mathematica
In[40]:= Integrate[x Log[1 + x^2]/(1 + x^2), {x, 0, 1}]
Out[40]= 1/4 Log[2]^2
```

**Medium: two kernels with no \(1/x\).** After polarisation, the regular parts
reduce to elementary pieces and a \(\pi^2\):

```mathematica
In[41]:= Integrate[Log[1 - x] Log[1 + x], {x, 0, 1}]
Out[41]= 2 - 1/6 Pi^2 - 2 Log[2] + Log[2]^2
```

**Hard: a squared log over an irrational quadratic.** The roots \(\pm\sqrt3\) are
shifted into the kernel \(W = 2x+1\), and the answer carries \(\mathrm{Li}_3\)
at \(W/(1\pm2\sqrt3)\). The output has 234 leaves, so only its check is shown:

```mathematica
In[42]:= F8 = Integrate[(1 + x^2) Log[2 x + 1]^2/(x^2 - 3), x, Method -> "PolyLogLadder"]; LeafCount[F8]
Out[42]= 234

In[43]:= Simplify[D[F8, x] - (1 + x^2) Log[2 x + 1]^2/(x^2 - 3)]
Out[43]= 0
```

**Hard: a fourth-order exponential ladder.**

```mathematica
In[44]:= Integrate[x^3 Csc[2 x], x, Method -> "PolyLogLadder"]
Out[44]= I ((1/2*I) x^3 Log[1 + E^(-(2*I) x)] - 3/4 x^2 PolyLog[2, -E^(-(2*I) x)] + (3/4*I) x PolyLog[3, -E^(-(2*I) x)] + 3/8 PolyLog[4, -E^(-(2*I) x)]) + I ((-1/2*I) x^3 Log[1 - E^(-(2*I) x)] + 3/4 x^2 PolyLog[2, E^(-(2*I) x)] + (-3/4*I) x PolyLog[3, E^(-(2*I) x)] - 3/8 PolyLog[4, E^(-(2*I) x)])
```

The method has **no partial or residual output form**. A route either closes the
whole integrand or returns `$Failed`, and one failed piece fails the route.
Splitting a sum is left to `"Linearity"`.

---

## 8. Interaction with neighbouring methods

- **`"RischTranscendental"` (stage 13) runs first.** It already returns a
  \(\mathrm{Li}_2\) for the simplest case, \(\log x/(1+x)\). It does not handle
  a squared log, which then reaches stage 14b:

```mathematica
In[45]:= Integrate[Log[x]/(1 + x), x, Method -> "RischTranscendental"]
Out[45]= Log[x] Log[1 + x] + PolyLog[2, -x]

In[46]:= Integrate[Log[x]^2/(1 + x), x, Method -> "RischTranscendental"]
Out[46]= Integrate[Log[x]^2/(1 + x), x, Method -> "RischTranscendental"]

In[47]:= Integrate[Log[x]^2/(1 + x), x]
Out[47]= Log[x]^2 Log[1 + x] + 2 (Log[x] PolyLog[2, -x] - PolyLog[3, -x])
```

  The cascade profile (`MATHILDA_INTEGRATE_PROFILE=1`) shows `14b PolyLogLadder`
  closing `In[47]`, `In[1]`, `Log[1 + x^2]/(1 + x^2)`, `x^2 Csc[x]`,
  `Log[Sin[x]]` and `x E^(2 x)/(1 + E^x)`.
- **`"DerivativeDivides"` (stage 12)** reaches some polylog-kernel integrands
  first. Under `Automatic`, `x^3 PolyLog[3, -x^2]` closes there through the
  substitution \(u = x^2\), and the pinned method gives the answer in `In[21]`.
- **`"Weierstrass"` (stage 11)** owns pure trig rationals. The exponential route
  requires a polynomial weight so that the two never compete (`In[31]`).
- **`"LogByParts"` (stage 15)** runs next and takes \(\log g\) times a trig
  kernel, which this stage does not accept because a log and a trig head are
  mixed in one term. Nested logarithms decline too:

```mathematica
In[48]:= Integrate[Log[x] Sin[x], x, Method -> "PolyLogLadder"]
Out[48]= Integrate[Log[x] Sin[x], x, Method -> "PolyLogLadder"]

In[49]:= Integrate[Log[Log[x]]/x, x, Method -> "PolyLogLadder"]
Out[49]= Integrate[Log[Log[x]]/x, x, Method -> "PolyLogLadder"]
```

  Under `Automatic`, `Log[x] Sin[x]` closes in stage 15 as
  `CosIntegral[x] - Cos[x] Log[x]`.
- **Recursion into the cascade.** Three kinds of piece are handed to a full
  `Integrate` call: the \(k=0\) remainder of the ladder, the log-free part
  \(R_0\), and the exponential-polynomial part of the trig route. Those calls
  usually close in `"BronsteinRational"` (stage 02). This is why the depth guard
  in §2 exists.
- **Definite integrals** reach the stage through Newton–Leibniz. The closed
  endpoint values depend on the definite-integral final pass: `FunctionExpand`'s
  anharmonic \(\mathrm{Li}_2\) rules, conjugate \(\mathrm{Li}_3\) pairs and
  `PolyLog[2, ±I] = ±I Catalan - Pi^2/48`.

---

## 9. Scope and how it fits the cascade

**Pinning.** `Method -> "PolyLogLadder"` (`METHOD_POLYLOG_LADDER`) calls
`try_polylogladder` directly. The method has no synonyms. The pinned surface and
the cascade use the same entry point, including the depth guard.

**Cascade position.** The stage label is `14b PolyLogLadder`. It runs after
`13 RischTranscendental` and `14 CRCTable`. It runs before `14c Holonomic`,
`14d BesselHypergeometric`, `15 LogByParts`, `15b SpecialByParts`,
`15c ExpRewrite`, and the tower tail: `16 ParallelMixedTower`,
`17 GeneralisedGoursat`, `17b Trager/Bronstein resumed` and
`18 ParallelMixedSpecial`. It sits ahead of the expensive stages because its gate
is structural and its constructions are cheap. Every example on this page takes
under 0.3 s.

**Budgets and gates.** The stage has **no time budget of its own**. Nothing
suspends it, so nothing resumes it, unlike Trager's or Bronstein's budgeted runs.
It is not gated by `g_integrate_no_special`. Its gates are structural:

- `pll_exponential_only` at `g_integrate_depth > 1`;
- `$maxDenDegree = 4`;
- the four route classes above;
- the differentiation check.

A one-time lazy load records failure in `pll_load`/`pll_load_succeeded`.
`TimeConstrained` around `Integrate` bounds it as usual.

**What it declines.**

- Denominator factors of degree above 4, or roots given only as `Root` objects.
- Log arguments that are neither linear, Möbius, nor a real polynomial without
  real roots.
- Products of two kernels unless both are linear and the product is bilinear.
- A log mixed with a trig or exponential head in one term.
- \(\mathrm{Li}_n\) with \(n < 2\) or a non-integer \(n\), or with a non-Möbius,
  non-monomial argument.
- A nonzero residue away from \(t\in\{0,1\}\), and the unit pole for \(n > 3\).
- Incommensurable frequencies, or mixed circular and hyperbolic kernels.
- More than one logarithm in the log-of-trig route, and a jump of \(D\) inside a
  definite interval.
- Any answer whose differentiation check fails.

**Known limits.** Answers are correct but not minimal. They are written in
complex kernels (`Log[1 + I x]`, `E^(-I x)`) and are not reduced to real form,
except at definite-integral endpoints. Two parameter names break the stage
(`PolyLogLadder.m` uses unqualified `t` and `c`):

- `Integrate[Log[1 + t x]/(1 + x^2), x]` declines. The answer is correct with
  any other parameter name, for example `s`.
- `Integrate[Log[x]/(x - c), x]` runs into `$RecursionLimit`.

`Integrate[PolyLog[2, x]/(x - 1), x, Method -> "PolyLogLadder"]` closes through
\(U_2\), but takes several seconds. In the Mathar corpus the stage raised the
symbolic definite score from 49 to 80 of 580 (`docs/spec/changelog/2026-10-12.md`).

---

Next: **[Holonomic integration of Bessel, Airy and trigonometric products](holonomic.md)** · [All integration methods](index.md)

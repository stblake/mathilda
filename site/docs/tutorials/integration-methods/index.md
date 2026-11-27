# Integration methods

The [Calculus tutorial](../08-calculus.md) introduces `Integrate` and lets it
choose an algorithm for you (`Method -> Automatic`). Underneath, Mathilda's
`Integrate` is a **cascade** of specialised, correct-by-construction methods:
each one recognises a particular class of integrand, and the cascade tries them
in a deterministic order, stopping at the first that succeeds.

These advanced tutorials open up that cascade. Each page covers **one method**:
the mathematics it implements, how Mathilda realises it, the exact convergence
conditions it enforces, and a graded set of worked examples — every transcript
reproduced from the current build. You can always pin a single method with the
`Method` option:

```mathematica
Integrate[expr, {x, a, b}, Method -> "Mellin"]
```

Pinning a method is useful for two reasons: to *understand* which engine solved
an integral, and to *force* a specific engine when you know the automatic
dispatch would reach for a slower or less appropriate one.

## Indefinite integrals: elementary answers

<div class="grid cards" markdown>

-   :material-division: __[Derivative-divides substitution](derivative-divides.md)__ · `"DerivativeDivides"`

    Recognises \(f = h(g(x))\,g'(x)\) by trying candidate kernels \(u = g(x)\) as a direct
    quotient, then an Eliminate/Solve search over branches. You can also pin the
    kernel with `"Substitution" -> u`.

-   :material-fraction-a: __[Rational functions](bronstein-rational.md)__ · `"BronsteinRational"`

    Bronstein Ch. 2 complete: Hermite reduction, the Lazard–Rioboo–Trager log
    part, Rioboo's conversion to real arctangents, and `RootSum` only when the field
    demands it.

-   :material-square-root-box: __[Radicals of a linear argument](linear-radicals.md)__ · `"LinearRadicals"`

    Rational functions of \(x\) and \((ax+b)^{p/q}\), rationalised by one substitution.
    A genus-0 class, so every integral in it is elementary.

-   :material-square-root: __[Euler substitutions](quadratic-radicals.md)__ · `"QuadraticRadicals"`

    \(R(x, \sqrt{ax^2+bx+c})\) in three tiers: an arcsine recogniser, closed forms,
    then one real Euler substitution chosen to keep the answer on the right
    branch.

-   :material-swap-horizontal: __[Radicals of a Möbius ratio](linear-ratio-radicals.md)__ · `"LinearRatioRadicals"`

    Radicals of \(((ax+b)/(cx+d))^{p/q}\): the Möbius map is inverted and the
    integrand rationalised. Linear radicals are its \(c = 0\) case.

-   :material-alpha-c-box: __[Chebyshev's binomial differentials](chebychev-algebraic.md)__ · `"ChebychevAlgebraic"`

    \(x^m(a+bx^n)^p\): Chebyshev's theorem decides elementarity exactly. The three
    substitution types handle the elementary cases, and a branch-safe
    \({}_2F_1\) handles the rest.

-   :material-angle-acute: __[The continuous Weierstrass substitution](weierstrass.md)__ · `"Weierstrass"`

    Rational functions of \(\sin\) and \(\cos\) via \(t = \tan(x/2)\), with Jeffrey's
    correction removing the spurious jumps every textbook answer has.

-   :material-sigma: __[The transcendental Risch algorithm](risch-transcendental.md)__ · `"RischTranscendental"`

    The complete *decision procedure* for transcendental elementary integration
    (Bronstein Ch. 5–6): differential towers, Liouville's theorem, and the Risch
    differential equation. Returns an elementary antiderivative or **proves none
    exists**.

-   :material-square-root: __[Trager's algorithm](trager.md)__ · `"Trager"`

    The decision procedure for integrands algebraic over \(\mathbb{C}(x)\): Hermite
    reduction on the curve \(y^m = G(x)\), residues, and the torsion test that
    decides whether a logarithmic part exists. Also `"TragerKauers"`.

-   :material-layers-triple: __[Bronstein's algorithm](bronstein.md)__ · `"Bronstein"`

    One radical \(y = P^{1/n}\) over a Log/Exp tower: Hermite reduction, the Risch
    differential equation on an algebraic curve, and a resultant test for the
    logarithmic part.

-   :material-sine-wave: __[Generalised Goursat](generalised-goursat.md)__ · `"GeneralisedGoursat"`

    Pseudo-elliptic integrals \(\int F/R^{p}\), \(p \in \{1/2, 1/3, 2/3, 1/4, 3/4\}\): symmetry
    reduction by involutions and covariants, with a three-way verdict.

-   :material-graph-outline: __[ParallelMixedTower](parallel-mixed-tower.md)__ · `"ParallelMixedTower"`

    The parallel Risch–Norman method over mixed towers: one simple radical anywhere
    in a Log/Exp/Tan tower, a prime-classified ansatz solved as one linear system,
    verified by differentiation.

</div>

## Indefinite integrals: special functions and tables

<div class="grid cards" markdown>

-   :material-function: __[Cherry's special-function extensions](cherry-special-functions.md)__ · `"RischTranscendental"`

    When Risch proves an integral is *not* elementary, Cherry's theory supplies
    the closed form anyway: `erf`, `Ei`, `li`, `Si`, `Ci`, Fresnel, `PolyLog[2, ·]`.

-   :material-graph: __[ParallelMixedSpecial](parallel-mixed-special.md)__ · `"ParallelMixedSpecial"`

    The special-function extension of ParallelMixedTower: elliptic, error-function
    and polylogarithm kernels join the ansatz, with a minimality search and
    "not in class" certificates.

-   :material-stairs: __[Polylogarithm ladders](polylog-ladder.md)__ · `"PolyLogLadder"`

    Antiderivatives of logarithm and polylogarithm integrands as ladders of
    \(\mathrm{Li}_n\), with the jump constants that keep them continuous.

-   :material-chart-bell-curve: __[Holonomic integration](holonomic.md)__ · `"Holonomic"`

    Bessel, Airy and trigonometric products integrated inside a fixed
    D-finite module by a linear system, plus a Wronskian route.

-   :material-waves: __[Bessel integrals in hypergeometric form](bessel-hypergeometric.md)__ · `"BesselHypergeometric"`

    Bessel-product integrands closed as \({}_pF_q\) or Meijer-G by term-by-term
    integration, reflection, Mellin–Barnes and recurrences.

-   :material-alpha-g-box: __[Roach's Meijer G method](roach.md)__ · `"Roach"`

    Every factor written as a Meijer G; the one-G and two-G integration theorems
    (Roach 1996/97), their validity conditions, and eq. 26 for antiderivatives.

-   :material-table-large: __[The CRC integral table](crc-table.md)__ · `"CRCTable"`

    612 conditioned rules from the CRC tables, matched structurally, with
    recursive reduction formulae and every answer checked.

-   :material-book-open-variant: __[The Gradshteyn & Ryzhik table](gr-table.md)__ · `"GRTable"`

    3745 records from Gradshteyn & Ryzhik, dispatched by shape and unified
    against the integrand, with a self-check and rules for known book errors.

-   :material-help-box: __[Undefined functions](undefined.md)__ · `"Undefined"`

    Integrands in undefined \(f[x]\), \(f'[x]\), …: exact derivatives, by-parts
    reductions and logarithmic generators, with partial answers that keep an
    `Integrate`.

</div>

## Definite integrals

<div class="grid cards" markdown>

-   :material-ray-start-end: __[Newton–Leibniz](newton-leibniz.md)__ · `"NewtonLeibniz"`

    The fundamental theorem done carefully: interior poles, branch cuts and jumps of
    the antiderivative, endpoint limits, divergence detection and principal values.

-   :material-chart-timeline-variant: __[Piecewise integrands](piecewise.md)__ · `"Piecewise"`

    `Piecewise`, `UnitStep`, `Abs`, `Min`/`Max`, `Floor`: breakpoints are collected,
    ordered under assumptions, and each piece integrated.

-   :material-mirror: __[Symmetry](symmetry.md)__ · `"Symmetry"`

    Odd integrands on symmetric intervals vanish; even ones halve, with the
    convergence of the half checked.

-   :material-crown: __[King's rule](king.md)__ · `"King"`

    \(\int_a^b f(x)\,dx = \int_a^b f(a+b-x)\,dx\) and the averaging trick (also
    `"Reflection"`).

-   :material-alpha-b-box: __[Euler Beta integrals](beta.md)__ · `"Beta"`

    \(\int_0^1 x^{a-1}(1-x)^{b-1}\) and its parameter derivatives, Hurwitz-zeta and
    \({}_2F_1\) edges, and substitutions onto the Beta form.

-   :material-sine-wave: __[Wallis integrals](trig-power.md)__ · `"TrigPower"`

    Powers and products of \(\sin\) and \(\cos\) over (half-)periods via the Beta function.

-   :material-waveform: __[Sine-power integrals](sin-power-monomial.md)__ · `"SinPowerMonomial"`

    \(\int_0^\infty \sin^k(x)/x^m\,dx\) as a finite harmonic sum.

-   :material-pulse: __[Fresnel-type integrals](oscillatory-power.md)__ · `"OscillatoryPower"`

    \(\int_0^\infty x^{s-1}\cos(ax^n)\) and its relatives through the Mellin engine, with
    their convergence strips.

-   :material-transfer: __[Mellin transforms](mellin.md)__ · `"Mellin"`

    Half-line integrals \(\int_0^\infty x^{s-1} f(x)\,dx\) via a table of base Mellin
    transforms and the Ramanujan Master Theorem (also
    `"RamanujanMasterTheorem"`).

-   :material-math-log: __[Rational × logarithm](rational-log.md)__ · `"RationalLog"`

    Rational functions times powers of \(\log x\) over \([0,1]\) and \([0,\infty)\), in zeta
    values and polylogarithms.

-   :material-sigma-lower: __[Term-by-term series integration](series-expansion.md)__ · `"SeriesExpansion"`

    \(R(x)\log^k x\) on \([0,1]\) expanded, integrated term by term and resummed
    (also `"SeriesTermByTerm"`).

-   :material-format-letter-case: __[Frullani logarithm integrals](feynman-parameter.md)__ · `"FeynmanParameter"`

    Despite the name, the Frullani family \(\int_0^1 (\sum c_i x^{e_i})/\log x\,dx\); the
    page explains exactly what it covers.

-   :material-function-variant: __[Integral representations](integral-representation.md)__ · `"IntegralRepresentation"`

    Six fixed half-line identities (Laplace transforms of Bessel functions and their
    kin) recognised and applied.

-   :material-alpha-g-circle: __[Meijer-G convolution](meijer-convolution.md)__ · `"MeijerConvolution"`

    Products of two special functions on \([0,\infty)\) by the convolution theorem
    (PBM 2.24.1.1), validity conditions included.

-   :material-vector-circle: __[Residue theorem](residue.md)__ · `"Residue"`

    Improper and periodic integrals via Cauchy's residue theorem (also
    `"ContourResidue"`): rational, Fourier/Jordan and trigonometric families, sector,
    keyhole and rectangular contours.

-   :material-vector-polyline: __[Contour / line integrals](lineintegral.md)__ · `"LineIntegral"`

    Complex integrals along piecewise-linear paths: winding numbers, branch-correct
    logarithms, and a numerical crosscheck on every segment.

-   :material-function-variant: __[Differentiation under the integral sign](diffunderint.md)__ · `"DiffUnderInt"`

    The Leibniz rule / "Feynman's trick" (also `"DifferentiationUnderIntegral"`):
    introduce a parameter, differentiate, integrate back, fix the constant.

</div>

!!! note "All method names"
    Every method has its own page above. The complete list of
    method names accepted by `Integrate[..., Method -> "..."]` is
    `"DerivativeDivides"`, `"BronsteinRational"`, `"LinearRadicals"`,
    `"QuadraticRadicals"`, `"LinearRatioRadicals"`, `"ChebychevAlgebraic"`,
    `"GeneralisedGoursat"`, `"Weierstrass"`, `"RischTranscendental"`,
    `"CRCTable"`, `"GRTable"`, `"PolyLogLadder"`, `"Holonomic"`,
    `"BesselHypergeometric"`, `"ParallelMixedTower"`, `"ParallelMixedSpecial"`,
    `"Trager"`, `"TragerKauers"`, `"Bronstein"`, `"Undefined"`,
    `"NewtonLeibniz"`, `"LineIntegral"`, `"Residue"` (also `"ContourResidue"`),
    `"DiffUnderInt"` (also `"DifferentiationUnderIntegral"`), `"Symmetry"`,
    `"Beta"`, `"TrigPower"`, `"SinPowerMonomial"`, `"OscillatoryPower"`,
    `"RationalLog"`, `"Mellin"` (a synonym for `"RamanujanMasterTheorem"`),
    `"IntegralRepresentation"`, `"MeijerConvolution"`, `"Roach"`, `"Piecewise"`,
    `"SeriesExpansion"` (also `"SeriesTermByTerm"`), `"King"`, `"Reflection"`,
    and `"FeynmanParameter"`.

## Following along

Start the REPL with `./Mathilda` and type each `In[...]` line yourself (without
the prompt). Press Return to evaluate. Every `Out[...]` shown in these pages was
produced by the actual binary; Mathilda's output form is sometimes arranged
differently from a textbook, but it is always mathematically correct.

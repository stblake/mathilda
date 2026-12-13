# Worked-example catalogue for *Symbolic Integration II*

Integrals chosen as worked examples for *Symbolic Integration II: The
Integration of Algebraic Functions*. Each entry records the integrand, why it
is instructive, what Mathilda does with it today, and where it belongs in the
book. Keep entries reproducible: give the exact Mathilda input, and the
version at which the stated behaviour was observed.

---

## E1. A genus-1 integral whose real ArcTan winds around the origin

$$\int \frac{x^4\,(x^2-1)^{1/4}}{3x^4-4}\,dx$$

**Input.** `Integrate[(x^4 (x^2 - 1)^(1/4))/(3 x^4 - 4), x, Method -> "Trager"]`

**Curve.** $y^4 = x^2 - 1$, genus 1 (`AlgebraicCurveGenus`). Real domain
$|x| \ge 1$. The integral is elementary.

**Why it is instructive.** It separates *computing* an elementary
antiderivative from *presenting* it as a real function that is continuous
wherever the integrand is.

- Trager's algorithm gives a correct antiderivative, verified by
  `PossibleZeroQ[D[F, x] - f]`. Its real form has 952 leaves and three
  ArcTans.
- That real form jumps at eight points: $x = \pm 1.0008, \pm 1.0066, \pm 1.946,
  \pm 8.750$, with jumps of 0.080 and 0.059. Each point is a place where an
  ArcTan argument passes through a pole. None of them is a singularity of the
  integrand.
- **The standard repairs fail, and the reasons are the lesson.**
  - *Rioboo's algorithm.* It turns $\arctan(P/Q)$ into ArcTans of polynomials
    for real rational functions, but it needs one variable. Here the
    arguments are not functions of any single monomial $x^i y^j$, and the
    curve has genus 1, so it has no rational parameter to pull back to. The
    cube-root cases of v0.7096 (see "Companion" below) work only because
    their curves are genus 0.
  - *The two-argument* $\operatorname{atan2}(p, q)$. It moves the cut to
    $\{p = 0, q < 0\}$. One of the three ArcTans winds all the way around 0
    on $x > 1.075$, so every direction of the cut is crossed.
  - *Searching for a combination.* With no time limit, a search over
    rotations and combinations reaches 2 remaining jumps in 14–36 s, and
    never reaches 0.
- **What would close it.** One of:
  - a decomposition of the winding ArcTan into pieces that do not wind;
  - an explicit piecewise-constant correction at the algebraic jump points.
    This is the Jeffrey–Rich "continuous antiderivative" approach, which
    gives a closed form that is not purely elementary.

**Status (v0.7097).** Still jumps. Mathilda's trace now always reports this,
as `JUMPS LEFT UNREPAIRED: 8 … at x = …`. Until v0.7096,
`docs/spec/builtins/calculus.md` cited this integral as an example of a
*successful* repair. The claim was false, and the adversarial review found it
(finding C04, 2026-12-13).

**Status (adversarial review R3, unreleased d01/d03).** The value at the pin
points was off by $2\pi c$ (the two-argument ArcTan read the sign of an
unsimplified radical zero off its machine value) and is right now; the one-sided
limits there are right; and each step carries an exact certificate
(`RootSumPresent\`StepCertificate`), since `PossibleZeroQ` cannot see a step.

**Status (after v0.7116, unreleased "pinned cuts").** Continuous on $|x| \ge 1$,
verified by `PossibleZeroQ`, with two steps at rational points (e.g.
`- 2 Pi c UnitStep[x - 2]`): 1973–2665 leaves, against 952 with eight jumps.
What was learned on the way, for the chapter:

- *The genus-0 route is closed for a reason one can state.* Trager's logand for
  the residues $c_1 i^k$ is $g = N(x, y)/N(x, -y)$ up to a constant, with
  $N(-x, y) = N(x, -y)$. So $g$ is anti-invariant under $y \mapsto -y$ and
  under $x \mapsto -x$, while the genus-0 subfields $\mathbb{Q}(x, y^2)$ (a
  conic) and $\mathbb{Q}(x^2, y)$ are fixed by them; the involutions
  $(x, y) \mapsto (\pm x/y^2, i^k/y)$ do not fix it either. No rational
  parameter carries $g$, so no parameter-Rioboo.
- *The norm moves the winding but does not remove it.*
  $\arg g = 2 \arg N(x, y) - \arg\bigl(N(x, y) N(x, -y)\bigr)$, and the second
  factor lies in $\mathbb{Q}[\sqrt{x^2 - 1}]$, where Rioboo applies. But on
  $x < -1$, $N(x, y) = N(|x|, -y)$, which winds 7.9 rad: the symmetry hands the
  winding from one factor to the other.
- *What closes it: the cut placed where we choose.* The continuous
  $\theta = \arg h$ of a summand $c \arctan(P/Q)$, $h = Q + iP$, is unwrapped on
  the real domain (exactly, between neighbouring critical points, where $h$
  stays in one quadrant). A rational point $q$ whose level $\theta(q)$ is taken
  only once (mod $2\pi$) gives the rotation $\rho = -\overline{h(q)}$; then
  $c \arctan_2(\operatorname{Re} \rho h, \operatorname{Im} \rho h) - 2\pi c\,
  \mathrm{UnitStep}(q - x)$ is continuous. This is the Jeffrey–Rich correction,
  with its step at a rational point rather than at an algebraic crossing point
  (a root of a norm of degree about 100 here).

The companion family $(\alpha x^2 + \beta)/((3x^4 - 4)(x^2 + 1)^{1/4})$, also
genus 1, went from twelve jumps to none the same way (steps at $0, \pm 3/4$).
The exercise for the piecewise correction stands, now with Mathilda's answer to
compare against.

**Companion (solved).** The genus-0 cube-root integrals of the same finding:

| integrand | jump before v0.7096 |
|---|---|
| $x^{1/3}/(1+x)$ | at 2.549, of size $\pi\sqrt3/2$ |
| $(x^3+1)^{1/3}/x^2$ | — |
| $2/(x^{2/3}(3+x^2))$ | — |
| $3/(x^{5/3}(1+x^2))$ | — |
| $(x-3x^2)/(x^{4/3}(1+x))$ | — |

All five are continuous since v0.7096. The repair:
1. find a rational parameter $t$ of the curve ($t = b^{1/n}$, or
   $t = x/b^{1/n}$ when $b = cx^n + d$);
2. write each ArcTan argument as a rational function of $t$;
3. apply Rioboo's algorithm in $t$.

Placed side by side, the two show exactly where genus enters the real
presentation problem.

**Book placement (E1).** The chapter on real and continuous presentation of the
logarithmic part (LogToArcTan, Rioboo, continuity), as its closing example:
first the solved genus-0 companion, then E1 as the open genus-1 case, with an
exercise asking for the piecewise correction.

---

## E2. Kauers' heuristic over Q(a): a correct answer the heuristic can't reach in time

Three logarithmic derivatives on general plane curves over $\mathbb{Q}(a)$,
built as $f = u'/u$ with $u' = u_x - u_y F_x/F_y$, so that $\int f\,dx = \log u$.

| curve $F(x, y) = 0$ | genus at $a = 2$ | $u$ | integrand $f$ |
|---|---|---|---|
| $(y^2 - a)^2 = x^3 + 1$ | 3 | $x + y$ | $\dfrac{-3x^2 + 4ay - 4y^3}{4y(x+y)(a-y^2)}$ |
| $y^3 = x^3 + a$ | 1 | $1 + x - y$ | $\dfrac{y^2 - x^2}{(1+x-y)\,y^2}$ |
| $y^3 + axy + x^3 + 1 = 0$ | 1 | $y + ax$ | $\dfrac{a^2x - 3x^2 - ay + 3ay^2}{(ax+y)(ax+3y^2)}$ |

The fourth case in the round-5 set is the nested radical
$\frac{d}{dx}\log\bigl(x + \sqrt{x + a\sqrt{x^3+1}}\bigr)$, run through
`Integrate[..., Method -> "TragerKauers"]`.

**Input.**
`Trager`TragerIntegrateCurve[f, {F, y}, x, "Kauers"]`. The Trager package must
be loaded first, for instance by any `Integrate[..., Method -> "Trager"]` call.

**Why it is instructive.** It is the cleanest example of the difference between
Kauers' heuristic and Trager's decision procedure. The two differ in **cost**,
not in correctness.

- **Where the heuristic gets stuck.** Kauers computes the logarithmic part by
  computing an ideal $\langle F,\ D,\ G - Z D',\ q\rangle$ and looking for the
  least power $k$ at which it becomes principal. Over $\mathbb{Q}$ this is fast.
  Over $\mathbb{Q}(a)$ it is not.
  - Specialise $a$ to a number and the screen finds $k_0 = 1$ in 0.02 s.
  - But the first Gröbner basis over $\mathbb{Q}(a)$ for $(y^2-a)^2 = x^3+1$
    does not finish in 100 s, because of coefficient growth in the parameter.
- **Why Trager still answers.** Trager's construction computes the residue
  divisor, tests whether a multiple of it is principal, and builds the
  generator. Every step stays within the integral basis, so it does not need
  that Gröbner basis. It answers in about 3 s.
- **How Mathilda combines them.**
  1. The heuristic runs within a budget (`tragerOption["KauersBudget"]`).
  2. If it declines or runs out of time, Trager's construction takes that
     component.

  This is the same arrangement radical curves have used since v0.7088. Under
  the `"Kauers"` method the three curves went from TIMEOUT (100 s) to answered
  and verified: `Log[x + y]`, `Log[1 + x - y]` and `Log[(a x + y)/a]`.
- **The lesson for the book.** A heuristic that is right whenever it finishes
  still needs a complete method behind it. The specialised screen ("there is a
  principal power, at $k_0 = 1$") is cheap and informative. The trouble is
  lifting that answer from a specialisation back to $\mathbb{Q}(a)$. A block
  order over $\mathbb{Q}[a]$ with interreduction over $\mathbb{Q}(a)$, or a
  modular lift from many specialisations, is the natural way to make the
  heuristic itself answer.

**Status (v0.7093, rechecked at v0.7097).** All three curves above answer
under `"Kauers"`. Times at load average 16: 10.8 s, 5.0 s and 5.6 s, against
4.5–7.7 s on a quieter machine. Each answer is verified on the curve. A
non-elementary companion keeps its certificate, through the trace certificate
that runs before the logarithmic part, in 0.7 s:
$\int dx/((x-2)y)$ on $y^4 - 2ay^2 + a^2 = x^3 + 1$.

**Status (v0.7118): the heuristic now answers by itself.** `GroebnerBasis` over
$\mathbb{Q}(a)$ now runs by evaluation and interpolation
(`src/poly/gb_ratfun.c`):
1. Compute the reduced lex basis at random points $a = a_i$ modulo 62-bit primes.
2. Discard unlucky points, whose leading monomials disagree with the majority.
3. Rebuild every coefficient as a rational function of $a$.
4. Lift by CRT and rational reconstruction.
5. Certify the candidate exactly over $\mathbb{Q}(a)$. Every S-pair and every
   input must reduce to 0, and the reverse inclusion comes from a dimension
   bound or a certified DRL basis of the homogenised ideal.

For $(y^2-a)^2 = x^3+1$ the first basis went from more than 90 s to 0.008 s:

$$\{Z - 1,\ y^4 + y^3 - 2ay^2 + a^2 - 1,\ x + y\}.$$

With Trager's fallback switched off, Kauers alone gives the three answers above
in 0.32 s, 0.06 s and 0.09 s. The book can therefore tell the story in two
stages:
- first the failure of naive coefficient arithmetic in $\mathbb{Q}(a)$;
- then the modular-interpolation fix, which is this entry's exercise carried
  out and certified.

Source: `docs/notes/TRAGER_PARAMETERS.md` §29; tests in
`tests/test_trager_param_round5.c` (group `kauers`).

**Book placement (E2).** The chapter on Kauers' Gröbner-basis method, as the
example that motivates pairing the heuristic with Trager's construction. Use it
again in the parameters chapter, to show why arithmetic over $\mathbb{Q}(a)$ is
the bottleneck. Exercise: run the heuristic at several specialisations of $a$,
then reconstruct the $\mathbb{Q}(a)$ generator by rational interpolation.

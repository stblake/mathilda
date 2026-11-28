# Definite integrals by the Meijer-G convolution theorem

`Method -> "MeijerConvolution"` evaluates half-line integrals

\[
\int_0^\infty C\,x^{\alpha}\,K_1(x)\,K_2(x)\,dx
\]

of a power of \(x\) times **two** kernels. Each kernel is one of
\(J_\nu(bx)\), \(Y_\nu(bx)\), \(K_\nu(bx)\), \(e^{-px}\), \(e^{-px^2}\),
\(\cos bx\), \(\sin bx\) or \((a^2+x^2)^{-r}\), at arbitrary symbolic scales.

```mathematica
In[1]:= Integrate[x^2 BesselK[0, x] BesselK[1, 2 x], {x, 0, Infinity}, Method -> "MeijerConvolution"]
Out[1]= -1/6 + 4/9 Log[2]

In[2]:= Integrate[BesselJ[1, x] BesselY[1, 3 x], {x, 0, Infinity}, Method -> "MeijerConvolution"]
Out[2]= 0
```

Products like these usually have no usable antiderivative, so
Newton–Leibniz cannot evaluate them. [Mellin transforms](mellin.md) handle one
transcendental kernel per term and stop at two. Integral tables list such
products case by case: one table for each pair of kernel families, each with
its own conditions. The convolution theorem treats all of these cases at once.
Every kernel is a Meijer \(G\)-function, and the Mellin transform of a product
of two \(G\)-functions is again a \(G\)-function. So for any pair from the list
above, the integral is a single `MeijerG`. Mathilda's `MeijerG` evaluator then
reduces that \(G\) to named functions where it can.

---

## 1. The mathematical idea

### Meijer G-functions

The Meijer \(G\)-function is a Mellin–Barnes integral

\[
G^{m,n}_{p,q}\!\left(z\,\middle|\,{\mathbf a\atop\mathbf b}\right)
= \frac{1}{2\pi i}\int_L
\frac{\prod_{j\le m}\Gamma(b_j-s)\prod_{j\le n}\Gamma(1-a_j+s)}
     {\prod_{j>m}\Gamma(1-b_j+s)\prod_{j>n}\Gamma(a_j-s)}\,z^{s}\,ds .
\]

By construction its Mellin transform is a ratio of Gamma products. Nearly every
classical special function is a \(G\)-function of a power of its argument. The
stage writes each kernel as a \(G\)-function of \(u=x^2\). In this variable,
\(e^{-px}\), \(\cos bx\) and \(\sin bx\) become \(G\)-functions through the
Gamma **duplication formula**:

| Kernel | \(G\)-representation in \(u = x^2\) |
|---|---|
| \(J_\nu(bx)\) | \(G^{1,0}_{0,2}\!\left(\tfrac{b^2u}{4}\,\middle|\,\tfrac\nu2;-\tfrac\nu2\right)\) |
| \(Y_\nu(bx)\) | \(G^{2,0}_{1,3}\!\left(\tfrac{b^2u}{4}\,\middle|\,{-\frac{\nu+1}{2}\atop -\frac\nu2,\frac\nu2;-\frac{\nu+1}{2}}\right)\) |
| \(K_\nu(bx)\) | \(\tfrac12\,G^{2,0}_{0,2}\!\left(\tfrac{b^2u}{4}\,\middle|\,\tfrac\nu2,-\tfrac\nu2\right)\) |
| \(e^{-px}\) | \(\pi^{-1/2}\,G^{2,0}_{0,2}\!\left(\tfrac{p^2u}{4}\,\middle|\,0,\tfrac12\right)\) |
| \(\cos bx\) | \(\pi^{1/2}\,G^{1,0}_{0,2}\!\left(\tfrac{b^2u}{4}\,\middle|\,0;\tfrac12\right)\) |
| \(\sin bx\) | \(\pi^{1/2}\,G^{1,0}_{0,2}\!\left(\tfrac{b^2u}{4}\,\middle|\,\tfrac12;0\right)\) |
| \(e^{-px^2}\) | \(G^{1,0}_{0,1}(pu\,\vert\,0)\) |
| \((a^2+x^2)^{-r}\) | \(\dfrac{a^{-2r}}{\Gamma(r)}\,G^{1,1}_{1,1}\!\left(\tfrac{u}{a^2}\,\middle|\,{1-r\atop 0}\right)\) |

### The convolution theorem

Shift the weight into the first factor with
\(z^\sigma G(z\,\vert\,\mathbf a;\mathbf b)=G(z\,\vert\,\mathbf a+\sigma;\mathbf b+\sigma)\).
Then Prudnikov–Brychkov–Marichev 2.24.1.1 gives

\[
\int_0^\infty G^{m,n}_{p,q}(w_1u)\,G^{\mu,\nu}_{\sigma,\tau}(w_2u)\,du
=\frac{1}{w_1}\,
G^{n+\mu,\;m+\nu}_{q+\sigma,\;p+\tau}\!\left(\frac{w_2}{w_1}\,\middle|\,
{-b_1..-b_m,\ c_1..c_\nu;\ -b_{m+1}..-b_q,\ c_{\nu+1}..c_\sigma
\atop -a_1..-a_n,\ d_1..d_\mu;\ -a_{n+1}..-a_p,\ d_{\mu+1}..d_\tau}\right),
\]

where \(\mathbf c,\mathbf d\) are the parameters of the second factor. This is
Parseval's formula for the Mellin transform. The Mellin transform of the
product is a contour integral of the product of the two Gamma ratios, and that
integral is again of \(G\) type. The \(x^\alpha\,dx\) weight becomes
\(\tfrac12u^{s-1}du\) with \(s=(\alpha+1)/2\).

### Validity

The identity holds only when the integral converges and its parameters satisfy
the PBM conditions. The stage checks convergence directly from the kernels'
asymptotics:

- **Near \(0\).** Each kernel contributes a power \(x^{e_0}\): \(\nu\) for
  \(J_\nu\), \(-|\nu|\) for \(Y_\nu\) and \(K_\nu\), \(1\) for \(\sin\), and
  \(0\) for the rest. The integral converges at \(0\) iff
  \(\alpha + e_0^{(1)} + e_0^{(2)} > -1\).
- **At infinity.** An exponential kernel needs a positive rate. With two
  oscillating kernels of different frequencies, the power must satisfy
  \(\alpha+e_\infty^{(1)}+e_\infty^{(2)}<0\). With equal frequencies, a
  non-oscillating part appears and the condition becomes \(<-1\). Otherwise
  the algebraic tail decides.

Two oscillating kernels of different frequency give an integral that is
**discontinuous** where the frequencies cross. This is the
Weber–Schafheitlin phenomenon, and the theorem's \(G\) is valid only on the
side where \(w_2/w_1<1\).

### References

1. A. P. Prudnikov, Yu. A. Brychkov, O. I. Marichev, *Integrals and Series*,
   Vol. 3: *More Special Functions*, Gordon & Breach, 1990. §2.24.1 (the
   convolution theorem) and §8.4 (functions as \(G\)).
2. C. S. Meijer, *On the G-function*, Proc. Kon. Ned. Akad. Wet. **49**
   (1946), 227–237, 344–356, 457–469, 632–641, 765–772, 936–943, 1063–1072,
   1165–1175.
3. V. S. Adamchik, O. I. Marichev, *The algorithm for calculating integrals of
   hypergeometric type functions and its realization in REDUCE system*, Proc.
   ISSAC '90, ACM, 212–224.
4. Y. L. Luke, *The Special Functions and Their Approximations*, Vol. I,
   Academic Press, 1969. Chapter 5.
5. G. N. Watson, *A Treatise on the Theory of Bessel Functions*, 2nd ed.,
   Cambridge, 1944. §13.4 (the Weber–Schafheitlin integral).

---

## 2. Stage 0: the C wrapper

`try_meijer_convolution` in `src/calculus/integrate.c` runs only when the
range is exactly `{x, 0, Infinity}`. It loads
`src/internal/MeijerConvolution.m` lazily (`Integrate`MeijerConvolution::nofile`
if the file is missing) and evaluates
`MeijerConvolution`Run[f, x, assumptions]` with messages suppressed. If there
are no assumptions it passes `True`. A **number** counts as an answer, because
the built \(G\) may evaluate all the way down (`Out[2]` is exactly \(0\)). The
wrapper declines on `$Failed`, `Indeterminate`, `ComplexInfinity`, a singular
value, a leftover `Integrate`, or a `Throw`.

---

## 3. Stage 1: splitting and the kernel table

`MeijerConvolution`Split` walks the factors of a `Times`. It puts factors free
of \(x\) into \(C\) and powers \(x^k\) into \(\alpha\), and collects every other
factor as a kernel. A single `E^(...)` whose exponent is a sum is split into
one exponential kernel per summand. That is how \(e^{-x}e^{-x^2}\), which the
evaluator merges into \(e^{-x-x^2}\), still yields two kernels. There must be
**exactly two** kernels.

`MeijerConvolution`Kernel2` turns each kernel into a record
`{coef, {{a_n},{a_p}}, {{b_m},{b_q}}, w, e0, einf, decay, freq}`. It accepts an
argument only if it passes `LinQ` (that is, \(bx\) with no constant term), or,
for the Gaussian, \(-px^2\) exactly. The \((a^2+x^2)^{-r}\) kernel carries a
ninth entry, the side condition \(\operatorname{Re}a^2>0\). It keeps the poles
\(\pm i\sqrt{a^2}\) off the real axis. With \(a^2=-b^2\) the integrand has real
poles, and the theorem does not apply.

```mathematica
In[3]:= Integrate[BesselJ[0, x] E^(-x), {x, 0, Infinity}, Method -> "MeijerConvolution"]
Out[3]= 1/Sqrt[2]

In[4]:= Integrate[BesselY[0, x] E^(-x), {x, 0, Infinity}, Method -> "MeijerConvolution"]
Out[4]= -(Sqrt[2] ArcSinh[1])/Pi

In[5]:= Integrate[x E^(-x^2) BesselJ[0, x], {x, 0, Infinity}, Method -> "MeijerConvolution"]
Out[5]= 1/(2 E^(1/4))

In[6]:= Integrate[E^(-x^2) Cos[x], {x, 0, Infinity}, Method -> "MeijerConvolution"]
Out[6]= Sqrt[Pi]/(2 E^(1/4))

In[7]:= Integrate[E^-x Sin[x]/x, {x, 0, Infinity}, Method -> "MeijerConvolution"]
Out[7]= 1/4 Pi

In[8]:= Integrate[E^(-x) E^(-x^2), {x, 0, Infinity}, Method -> "MeijerConvolution"]
Out[8]= -1/2 Sqrt[Pi] (-1 + Erf[1/2]) (Cosh[1/4] + Sinh[1/4])
```

`Out[4]` is the classical \(\int_0^\infty Y_0(x)e^{-px}dx
=-2\operatorname{arsinh}(p)/(\pi\sqrt{1+p^2})\) at \(p=1\). `Out[8]` is
\(\tfrac{\sqrt\pi}{2}e^{1/4}\operatorname{erfc}(\tfrac12\)), written with
\(\cosh+\sinh\) in place of \(e^{1/4}\). The rational kernel:

```mathematica
In[9]:= Integrate[x BesselJ[0, x]/(1 + x^2), {x, 0, Infinity}, Method -> "MeijerConvolution"]
Out[9]= BesselK[0, 1]

In[10]:= Integrate[Cos[a x]/(x^2 + b^2), {x, 0, Infinity}, Assumptions -> a > 0 && b > 0, Method -> "MeijerConvolution"]
Out[10]= Pi/(2 b E^(a b))
```

---

## 4. Stage 2: convergence and assumptions

`MeijerConvolution`Run` builds the condition \(c_0 \wedge c_\infty \wedge
c_{\text{side}}\) from the record entries `e0`, `einf`, `decay` and `freq`,
following §1. `MeijerConvolution`Prove` then tests it one conjunct at a time.
Each conjunct goes through `FixedPoint[Refine[#, assum] &, #, 4]` first, and
`Simplify` is used only when `Refine` does not reach a Boolean. (`Simplify`
alone leaves \(-b^2>0\) under \(b>0\) as \(b^2<0\) instead of refuting it.)
There are three outcomes:

- every conjunct is `True`: the answer is returned bare;
- some conjunct is `False`: the stage declines;
- otherwise: the remaining conjuncts wrap the answer in a
  `ConditionalExpression`.

```mathematica
In[11]:= Integrate[x^(s - 1) Exp[-x] Cos[x], {x, 0, Infinity}, Method -> "MeijerConvolution"]
Out[11]= ConditionalExpression[2^(-1 + s) MeijerG[{{1/2 - 1/2 s, 1 - 1/2 s}, {}}, {{0}, {1/2}}, 1], Re[s] > 0]

In[12]:= Integrate[x^(s - 1) Exp[-x] Cos[x], {x, 0, Infinity}, Assumptions -> s > 0, Method -> "MeijerConvolution"]
Out[12]= 2^(-1 + s) MeijerG[{{1/2 - 1/2 s, 1 - 1/2 s}, {}}, {{0}, {1/2}}, 1]
```

The [Mellin](mellin.md) method declines on this integrand, because a product
of two transcendental kernels is outside its table. Here the convolution is
the whole method. The \(G\) at unit argument stays unreduced. It equals
\(\Gamma(s)\cos(\pi s/4)\,2^{-s/2}\) on the strip, but the evaluator does not
reach that form for a symbolic \(s\).

No numeric quadrature is used at any point. Convergence is proved from the
asymptotics or not claimed at all.

!!! note "Signs and phases of the scales"
    For non-integer \(\nu\), \(J_\nu(-x)\neq\pm J_\nu(x)\), and the \(G\) form
    holds for \(b>0\). A kernel with a negative or complex scale is
    phase-corrected first (\(J_\nu(bx)=(b/|b|)^\nu J_\nu(|b|x)\) for a real
    \(b\)), and a complex scale's growth enters the shared convergence
    certificate. So `Integrate[BesselJ[1/3, -x] Exp[-x], {x, 0, Infinity}]`
    has the complex value \(0.26355 + 0.456482\,i\), which `NIntegrate`
    confirms. A symbolic scale of unknown sign still needs
    `Assumptions -> b > 0`.

---

## 5. Stage 3: the convolution and its reduction

`MeijerConvolution`Conv[K1, K2, C, s, assum]` adds \(s-1\) to the first
kernel's parameters. It then assembles the parameter lists in the order of
PBM 2.24.1.1 and returns

```
Simplify[(C/2) coef1 coef2 w1^(-s) MeijerG[{Join[-bm, cn], Join[-bq, cp]},
                                           {Join[-an, dm], Join[-ap, dq]}, w2/w1], assum]
```

The `MeijerG` builtin (`src/special_functions/meijer_g.c`) reduces the result
where it can: to Gamma products at a rational argument, to \({}_pF_q\), or to
Bessel, elliptic and logarithmic forms.

```mathematica
In[13]:= Integrate[BesselJ[0, 2 x] Cos[x], {x, 0, Infinity}, Method -> "MeijerConvolution"]
Out[13]= 1/Sqrt[3]

In[14]:= Integrate[BesselJ[1, x] BesselJ[2, x]/x, {x, 0, Infinity}, Method -> "MeijerConvolution"]
Out[14]= 2/(3 Pi)

In[15]:= Integrate[BesselJ[mu, x] BesselJ[nu, x]/x, {x, 0, Infinity}, Assumptions -> mu > 0 && nu > 0, Method -> "MeijerConvolution"]
Out[15]= (2 Sin[1/2 (mu - nu) Pi])/(mu^2 Pi - nu^2 Pi)

In[16]:= Integrate[x^2 E^(-x) BesselK[0, x], {x, 0, Infinity}, Method -> "MeijerConvolution"]
Out[16]= 4/15

In[17]:= Integrate[BesselK[0, x] BesselK[0, 2 x], {x, 0, Infinity}, Method -> "MeijerConvolution"]
Out[17]= 1/2 Pi EllipticK[-3]

In[18]:= Integrate[BesselJ[0, x] BesselJ[0, b x], {x, 0, Infinity}, Assumptions -> b > 1, Method -> "MeijerConvolution"]
Out[18]= (2 EllipticK[1/b^2])/(b Pi)
```

`Out[15]` is the classical Weber–Schafheitlin value
\(\tfrac{2}{\pi}\sin\!\bigl(\tfrac{\pi(\mu-\nu)}{2}\bigr)/(\mu^2-\nu^2)\).
`Out[17]` and `Out[18]` reduce to complete elliptic integrals.

---

## 6. Stage 4: two frequencies, and the crossing point

When both kernels oscillate and \(b_1^2\ne b_2^2\) cannot be ruled out, `Run`
computes \(q=w_2/w_1\) and tries to prove \(q<1\) or \(q>1\). If either is
proved, it uses the matching orientation, `Conv[K1, K2]` or `Conv[K2, K1]`.
The order of the factors in the input does not affect the answer. If neither
is proved, `MeijerConvolution`WithBoundary` builds a `Piecewise` over the two
orientations. It then evaluates the **crossing point** \(q=1\) on its own:

1. Solve \(q=1\) for a parameter.
2. Keep a solution only if the substituted assumptions are satisfiable. The
   check uses `Simplify`, then `FindInstance`. For example, \(a=-b\) solves
   \(q=1\), but \(0<-b\le b\) has no point.
3. Integrate the boundary integrand with a nested `Integrate`.
4. Use that value as the `Piecewise` default.

If the boundary integral does not close, the point is excluded with
`ConditionalExpression[..., q != 1]`.

```mathematica
In[19]:= Integrate[Sin[x] Cos[2 x]/x, {x, 0, Infinity}, Method -> "MeijerConvolution"]
Out[19]= 0

In[20]:= r1 = Integrate[BesselJ[0, a x] Sin[b x]/x, {x, 0, Infinity}, Assumptions -> a > 0 && b > 0, Method -> "MeijerConvolution"]
Out[20]= Piecewise[{{ArcSin[b/a], b^2/a^2 < 1}, {1/2 Pi, b^2/a^2 > 1}}, 1/2 Pi]

In[21]:= N[r1 /. {a -> 2, b -> 1}] - N[ArcSin[1/2]]
Out[21]= 0.0

In[22]:= Integrate[Sin[a x] Sin[b x]/x^2, {x, 0, Infinity}, Assumptions -> 0 < a <= b, Method -> "MeijerConvolution"]
Out[22]= Piecewise[{{1/2 a Pi, b^2/a^2 > 1}}, 1/2 b Pi]
```

In `In[20]` the two arms are \(\arcsin(b/a)\) and \(\pi/2\). The evaluator
reduces the first arm's \(G\) to \(\arcsin(b/a)\), and `In[21]` confirms it
numerically. The default
\(\pi/2\) is the separately integrated value at \(a=b\). In `In[22]` the
assumption \(a\le b\) already rules out \(q<1\), so only one arm survives. The
default \(\tfrac{b\pi}{2}\) is the boundary value, which equals
\(\tfrac{a\pi}{2}\) at \(a=b\). A `Piecewise` without a boundary default would
read \(0\) at \(a=b\). That wrong answer was found and fixed (G&R 3.741.3).

When the frequencies are equal, as for \(J_1(x)\sin x/x\), the
equal-frequency rule replaces the boundary machinery:

```mathematica
In[23]:= Integrate[BesselJ[1, x] Sin[x]/x, {x, 0, Infinity}, Method -> "MeijerConvolution"]
Out[23]= 1
```

---

## 7. Worked examples, graded, and the decline boundary

### 7.1 A non-trivial numeric case

```mathematica
In[24]:= Integrate[x^(3/5) E^(-13/10 x) BesselJ[7/10, 9/10 x], {x, 0, Infinity}, Method -> "MeijerConvolution"]
Out[24]= (60 2^(1/5) 3^(2/5) 5^(3/5) Gamma[23/20] Gamma[33/20] Hypergeometric2F1[23/20, 33/20, 17/10, -81/169])/(169 13^(3/10) Sqrt[Pi] Gamma[17/10])

In[25]:= Integrate[BesselJ[nu, a x] E^(-p x), {x, 0, Infinity}, Assumptions -> a > 0 && p > 0 && nu > 0, Method -> "MeijerConvolution"]
Out[25]= (a^nu p^(-1 - nu) Gamma[1 + 1/2 nu] Gamma[1/2 (1 + nu)] HypergeometricPFQ[{1 + 1/2 nu, 1/2 (1 + nu)}, {1 + nu}, -a^2/p^2])/(Sqrt[Pi] Gamma[1 + nu])
```

The theorem produces a \(G\) with \(p=q=2\), and the evaluator reduces it to a Gauss
\({}_2F_1\). In `Out[25]`, the duplication formula leaves it written as
\(\Gamma(1+\tfrac\nu2)\Gamma(\tfrac{1+\nu}{2})/\sqrt\pi=2^{-\nu}\Gamma(1+\nu)\).

### 7.2 Declines

```mathematica
In[26]:= Integrate[BesselJ[0, x]^2, {x, 0, Infinity}, Method -> "MeijerConvolution"]
Out[26]= Integrate[BesselJ[0, x]^2, {x, 0, Infinity}, Method -> "MeijerConvolution"]

In[27]:= Integrate[Sin[x] BesselJ[0, x], {x, 0, Infinity}, Method -> "MeijerConvolution"]
Out[27]= Integrate[BesselJ[0, x] Sin[x], {x, 0, Infinity}, Method -> "MeijerConvolution"]

In[28]:= Integrate[Sin[a x]/(x^2 - b^2), {x, 0, Infinity}, Assumptions -> a > 0 && b > 0, Method -> "MeijerConvolution"]
Out[28]= Integrate[Sin[a x]/(-b^2 + x^2), {x, 0, Infinity}, Assumptions -> a > 0 && b > 0, Method -> "MeijerConvolution"]

In[29]:= Integrate[BesselK[0, x]^2, {x, 0, Infinity}, Method -> "MeijerConvolution"]
Out[29]= 1/4 Pi^2

In[30]:= Integrate[BesselJ[0, x]^3, {x, 0, Infinity}, Method -> "MeijerConvolution"]
Out[30]= Integrate[BesselJ[0, x]^3, {x, 0, Infinity}, Method -> "MeijerConvolution"]

In[31]:= Integrate[BesselJ[0, x], {x, 0, Infinity}, Method -> "MeijerConvolution"]
Out[31]= Integrate[BesselJ[0, x], {x, 0, Infinity}, Method -> "MeijerConvolution"]

In[32]:= Integrate[BesselJ[0, x] E^(-x), {x, 0, 1}, Method -> "MeijerConvolution"]
Out[32]= Integrate[BesselJ[0, x]/E^x, {x, 0, 1}, Method -> "MeijerConvolution"]
```

The first two declines are **proofs of divergence**:

- \(J_0^2\sim\frac{2}{\pi x}\cos^2(x-\pi/4)\) has a \(1/x\) mean.
- \(J_0(x)\sin x\) at equal frequency has an \(x^{-1/2}\) non-oscillating
  part.

In both, the convergence condition reduces to `False`. `In[29]` closes: a
power of a kernel is split into equal factors, \(K_0(x)^2 = K_0(x)\,K_0(x)\),
the \(b_1=b_2\) case of `In[17]`, and the value is \(\pi^2/4\). The others are
outside the stage's scope:

- **Real poles.** For \((x^2-b^2)^{-1}\), the side condition
  \(\operatorname{Re}(-b^2)>0\) is refuted.
- **Three kernels**, or **one kernel**. \(J_0(x)^3\) is three kernels.
- **A finite range.**

!!! note "Squares of a kernel"
    \(\int_0^\infty K_0^2 = \pi^2/4\) and \(\int_0^\infty x^3K_0^2=\tfrac13\)
    are both within the theorem: they are the \(b_1=b_2\) case of `In[17]`.
    `Split` expands a kernel squared into two equal factors, so both close
    under the pinned method. A higher power is more than two kernels and
    declines.

---

## 8. Interaction with neighbouring methods

The definite cascade (`integrate_definite_scoped` and its helpers in
`src/calculus/integrate.c`) runs MeijerConvolution **after** the table-like
half-line stages and **before** the antiderivative methods. In order:

1. Piecewise, Residue, Symmetry, the Beta families, SeriesExpansion,
   FeynmanParameter, TrigPower, King, and several Automatic-only reductions.
2. **Ramanujan/Mellin.** A single transcendental kernel with a power goes
   here first. That covers `In[31]`, which `Integrate[BesselJ[0, x], {x, 0,
   Infinity}]` evaluates to `1` in the automatic cascade.
3. The principal-value Mellin case, then **IntegralRepresentation**. A
   half-line integrand that *is* a classical representation, such as a
   Laplace–Bessel or Airy representation, is recognised there.
4. **MeijerConvolution.**
5. **Roach** (early, budgeted by `ROACH_CASCADE_BUDGET_SECONDS` = 10 s). Its
   one- and two-\(G\) theorems cover any real interval and more kernel
   shapes. It checks its answers numerically.
6. **Newton–Leibniz**, which is skipped when this method is pinned.

Pinned, `"MeijerConvolution"` runs only its own stage, with no Newton–Leibniz
fallback. Under `Automatic`, an earlier stage can take the integral first, and
the result may then be in a different closed form:

```mathematica
In[33]:= Integrate[x^(3/5) E^(-13/10 x) BesselJ[7/10, 9/10 x], {x, 0, Infinity}]
Out[33]= (15 2^(9/10) 3^(2/5) 5^(3/5) Gamma[23/10] Hypergeometric2F1[23/20, 33/20, 17/10, -81/169])/(169 13^(3/10) Gamma[17/10])

In[34]:= Integrate[BesselK[0, x]^2, {x, 0, Infinity}]
Out[34]= 1/4 Pi^2
```

`Out[33]` equals `Out[24]`. An earlier stage answers it, and in its form
\(\Gamma(23/20)\Gamma(33/20)\) has been combined by the duplication
formula into \(2^{-13/10}\sqrt\pi\,\Gamma(23/10)\). For
indefinite Bessel products, see [Holonomic](holonomic.md) and
[BesselHypergeometric](bessel-hypergeometric.md). Those stages feed
Newton–Leibniz on finite ranges. This stage covers the half-line, where
Newton–Leibniz would need limits at infinity of \(G\)-functions.

---

## 9. Scope and how it fits the cascade

- **Pinning.** `Integrate[f, {x, 0, Infinity}, Method -> "MeijerConvolution"]`.
  The name has no synonyms, and the method is definite-only. On the
  indefinite form `Integrate[f, x, Method -> "MeijerConvolution"]` the
  dispatch switch has an empty case for it, so the input stays unevaluated.
  The stage is not in the indefinite stage table (01–20), which lists only
  indefinite stages such as 08b Trager, 16 ParallelMixedTower and
  17 GeneralisedGoursat. Its place in the definite cascade is fixed by code
  order, as in §8.
- **Budget.** The stage has no budget, no `TimeConstraint` hook and no
  resumption. Typical calls take milliseconds. When two frequencies need a
  case split, the nested `Solve`, `FindInstance` and boundary `Integrate`
  calls bring this to about a second.
- **Gate.** The range must be exactly \((0,\infty)\). The integrand must
  split as \(C\,x^\alpha K_1K_2\) with two kernels from the table, with linear
  arguments \(bx\) (or \(-px^2\) for the Gaussian, and \(x^2+a^2\) for the
  rational kernel).
- **Correctness.** The theorem is exact. Convergence is proved from the
  asymptotics, never by quadrature, and an unproved condition is returned as a
  `ConditionalExpression`. The tests are in
  `tests/test_integrate_meijerconv.c`. They check values against
  high-precision quadrature, verify the reduced \(G\) forms to 30 digits,
  check the Weber–Schafheitlin boundary case, and pin the real-pole and
  divergence declines.
- **Declines.**
    - other ranges;
    - not exactly two kernels (a kernel squared counts as two);
    - shifted arguments \(b x + c\);
    - a refuted convergence or side condition;
    - a \(G\) that evaluates to `Indeterminate` or `ComplexInfinity`.
- **Known limits.**
    - no \(I_\nu\) kernel and no Airy kernel;
    - some reduced forms stay as `MeijerG` (`In[11]`);
    - a symbolic Bessel scale of unknown sign (see the note in §4).

---

Next: **[Integration by the residue theorem](residue.md)** · [All integration methods](index.md)

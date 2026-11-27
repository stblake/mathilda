# Euler Beta integrals

`Method -> "Beta"` evaluates **definite integrals over \([0,1]\) whose integrand
is an Euler Beta kernel**, \(x^{a-1}(1-x)^{b-1}\), possibly weighted by powers of
\(\log x\) and \(\log(1-x)\), carrying one extra linear factor
\((\alpha+\beta x)^e\), or reached from such a kernel by a substitution
(\(t = x^2\), \(t=\tan x\), integration by parts against \(\arcsin\)/\(\arccos\)).
It is a group of six closely related definite-integral stages, all in
`src/calculus/integrate_beta.c`.

```mathematica
In[1]:= Integrate[x^(a - 1) (1 - x)^(b - 1), {x, 0, 1}, Method -> "Beta"]
Out[1]= ConditionalExpression[Beta[a, b], Re[a] > 0 && Re[b] > 0]

In[2]:= Integrate[Log[x] Log[1 - x]/x, {x, 0, 1}, Method -> "Beta"]
Out[2]= Zeta[3]
```

The first line is Euler's definition of \(B(a,b)\). It comes back with its exact
convergence strip, because nothing was assumed about \(a\) and \(b\). The second
is a *parameter derivative* of that same integral, taken at a point
\((a,b)=(0,1)\) where \(B\) itself has a pole. The integral still converges
there, and its value is the removable limit, \(\zeta(3)\).

The method exists because these integrands have **non-elementary
antiderivatives**. The antiderivative of \(x^{a-1}(1-x)^{b-1}\) is the
incomplete Beta function \(B_x(a,b)\), so the Newton–Leibniz route has to find a
hypergeometric antiderivative and then take limits at both endpoints. With a
symbolic exponent it does neither quickly. Over the whole interval, though, the
value is a ratio of Gamma functions, read directly off the exponents.

!!! note "What this method is *not*"
    Two classical Beta integrals live in *other* methods. The Beta integral of
    the second kind, \(\int_0^\infty x^{a-1}(1+x)^{-a-b}\,dx\), is a half-line
    Mellin transform and belongs to `"Mellin"` (and `"Residue"`). The
    Wallis–Beta integral \(\int_0^{\pi/2}\sin^p x\cos^q x\,dx\) belongs to
    `"TrigPower"`, whose code shares this file. Pinning `"Beta"` on either one
    returns it unevaluated (§7).

---

## 1. The mathematical idea

### Euler's integral and its strip

For \(\operatorname{Re}a>0\) and \(\operatorname{Re}b>0\),

\[
B(a,b) \;=\; \int_0^1 x^{a-1}(1-x)^{b-1}\,dx \;=\; \frac{\Gamma(a)\,\Gamma(b)}{\Gamma(a+b)} .
\]

The integral converges at \(x=0\) exactly when \(\operatorname{Re}a>0\), and at
\(x=1\) exactly when \(\operatorname{Re}b>0\). Off that strip, the right-hand side
is the meromorphic continuation and the integral itself diverges. A closed form
is therefore only valid together with its strip, and Mathilda always returns the
two together: as a bare value when the strip is proved, and as a
`ConditionalExpression` when it is not decided.

### Logarithmic weights are parameter derivatives

Because \(\partial_a x^{a-1} = x^{a-1}\log x\), and the integral converges
uniformly on compact subsets of the strip,

\[
\int_0^1 x^{a-1}(1-x)^{b-1}\log^i x\,\log^j(1-x)\,dx
  \;=\; \frac{\partial^{\,i+j}}{\partial a^i\,\partial b^j}\,B(a,b).
\]

The derivatives are polygamma polynomials times \(B\). The weights also **widen
the strip**. Near \(x=0\), \(\log^j(1-x)\sim(-x)^j\), so convergence there needs
only \(\operatorname{Re}a>-j\). Likewise \(\log^i x\sim(x-1)^i\) near \(x=1\)
relaxes the condition to \(\operatorname{Re}b>-i\). On the widened part,
\(\partial^{i+j}B\) has a pole cancelled by a zero, and the integral equals the
limit. This is why \(\int_0^1\log x\log(1-x)/x\,dx\) is finite (\(a=0\),
\(j=1\)) even though \(B(0,1)\) is not.

### The l = 0 edge: Hurwitz zeta

When the \((1-x)\) exponent is \(-1\) and the factor is \(1/(1-x^m)\), the base
integral diverges for every \(a\), so no derivative of a finite Beta value can
represent it. Expanding geometrically and integrating term by term gives the
Hurwitz zeta form instead:

\[
\int_0^1 \frac{x^{c-1}\log^n x}{1-x^m}\,dx \;=\; \frac{(-1)^n\,n!}{m^{n+1}}\,
\zeta\!\left(n+1,\tfrac{c}{m}\right), \qquad n\ge 1,\; c>0 .
\]

### Euler's integral for the Gauss function

With one extra linear factor,

\[
\int_0^1 x^{a-1}(1-x)^{b-1}(\alpha+\beta x)^{e}\,dx
 \;=\; \alpha^{e}\,B(a,b)\;{}_2F_1\!\left(-e,\,a;\,a+b;\,-\tfrac{\beta}{\alpha}\right),
\]

valid when \(\operatorname{Re}a,\operatorname{Re}b>0\) and the base
\(\alpha+\beta x\) stays positive on \([0,1]\) (that is, \(\alpha>0\) and
\(\alpha+\beta>0\)). The second condition keeps \(-\beta/\alpha\) off the branch
cut \([1,\infty)\) and keeps \((\alpha+\beta x)^e\) on its principal branch.

### Substitutions onto the kernel

- \(t=x^2\) maps \(x^{c-1}(1-x^2)^e\log^i x\) to
  \(2^{-(i+1)}\,t^{c/2-1}(1-t)^e\log^i t\): the **half-Beta**.
- \(t=\tan x\) maps a trigonometric integrand on \([0,b]\), \(b\le\pi/4\), to
  an algebraic one in \(t\) on \([0,\tan b]\subseteq[0,1]\).
- Integrating \(x^p\arcsin x\) by parts leaves
  \(\int_0^1 x^{p+1}(1-x^2)^{-1/2}\,dx\), which is a half-Beta.

### References

1. L. Euler, *De progressionibus transcendentibus, seu quarum termini generales
   algebraice dari nequeunt* (1738), E19 — the Beta integral.
2. E. T. Whittaker, G. N. Watson, *A Course of Modern Analysis*, 4th ed.,
   Cambridge, 1927 — §12.4 (the Beta function), §14.1 (Euler's integral for
   \({}_2F_1\)).
3. G. E. Andrews, R. Askey, R. Roy, *Special Functions*, Cambridge, 1999 —
   Ch. 1 (Beta and Gamma), Thm. 2.2.1 (Euler's integral representation).
4. NIST *Digital Library of Mathematical Functions*, §5.12 (Beta function),
   §15.6 (integral representations of \({}_2F_1\)), §25.11 (Hurwitz zeta).
5. I. S. Gradshteyn, I. M. Ryzhik, *Table of Integrals, Series, and Products*,
   7th ed., §3.19–3.25 and §4.25–4.27 (log-weighted Beta integrals).

---

## 2. The six stages

`Method -> "Beta"` is not one routine. It is a gate shared by six stages, and
the definite dispatcher in `src/calculus/integrate.c` tries them in this order:

| Order | C entry point | Owns |
|---|---|---|
| 1 | `integrate_ratlog01_try` | \(x^{c-1}\log^n x/(1-x^m)\) → `HurwitzZeta` |
| 2 | `integrate_beta_try` | \(C\,x^{a-1}(1-x)^{b-1}\log^i x\log^j(1-x)\) |
| 3 | `integrate_euler_2f1_try` | the same kernel times one \((\alpha+\beta x)^e\) |
| 4 | `integrate_halfbeta_try` | \(C\,x^{c-1}(1-x^2)^e\log^i x\) |
| 5 | `integrate_tanbeta_try` | trig integrand on \([0,b]\), \(b\le\pi/4\), symbolic exponent |
| 6 | `integrate_invtrig_beta_try` | \(C\,x^p\arcsin x\), \(C\,x^p\arccos x\) on \([0,1]\) |

Stages 1–4 and 6 require the interval to be exactly `{x, 0, 1}`, with integer
endpoints `0` and `1`. Stage 5 requires a lower limit of `0` and an upper limit
\(b\) with `TrueQ[0 < b <= Pi/4]`. Every stage first checks the shape and
declines in microseconds when it does not match.

Recognition is **structural**, done by walking the product. For example,
`beta_visit` folds each factor of a `Times` into one of: an \(x\)-free constant
\(C\), \(x\) or \(x^e\) (added to the \(x\) exponent), \(1-x\) or \((1-x)^e\)
(added to the \((1-x)\) exponent), \(\log x\) or \(\log(1-x)\) to a positive
integer power (added to \(i\) or \(j\)). Any other factor rejects the whole
integrand. The \(1-x\) test (`is_one_minus_x`) matches only the literal
`Plus[1, Times[-1, x]]`, so \(2-2x\) is not recognised. Exponents may be any
\(x\)-free expressions.

```mathematica
In[3]:= Integrate[Sqrt[x] (1 - x)^(1/3), {x, 0, 1}, Method -> "Beta"]
Out[3]= (Sqrt[Pi] Gamma[4/3])/(2 Gamma[17/6])

In[4]:= Integrate[Sqrt[x] (1 - x)^(1/3), x]
Out[4]= 2/3 x^(3/2) Hypergeometric2F1[-1/3, 3/2, 5/2, x]

In[5]:= FunctionExpand[Beta[a, b]]
Out[5]= (Gamma[a] Gamma[b])/Gamma[a + b]
```

`In[4]` shows why the method is needed: the antiderivative is a hypergeometric
function, not an elementary one. The Beta stage never builds it.

---

## 3. Stage 2: the Beta kernel and its parameter derivatives

### 3.1 The value

`integrate_beta_try` sets \(A = \text{(x-exponent)}+1\) and
\(B=\text{((1-x)-exponent)}+1\). With no logarithmic weight, the value is
\(C\cdot\)`Beta[A, B]` passed through `Simplify` under the caller's assumptions.
Numeric arguments evaluate `Beta` immediately:

```mathematica
In[6]:= Integrate[x^(-1/2) (1 - x)^(-1/2), {x, 0, 1}, Method -> "Beta"]
Out[6]= Pi

In[7]:= Integrate[x^2 (1 - x)^3, {x, 0, 1}, Method -> "Beta"]
Out[7]= 1/60
```

### 3.2 Logarithmic weights: `beta_param_deriv`

With weights \(\log^i x\,\log^j(1-x)\), `beta_param_deriv` differentiates
`Beta[P, Q]` \(i\) times in a private placeholder `` Integrate`Beta`P `` and
\(j\) times in `` Integrate`Beta`Q ``, then substitutes \(P\to A\), \(Q\to B\).
`Beta` carries its own `PolyGamma` derivative rule, so plain `D` is enough:

```mathematica
In[8]:= Integrate[x^(a - 1) (1 - x)^(b - 1) Log[x], {x, 0, 1}, Method -> "Beta", Assumptions -> a > 0 && b > 0]
Out[8]= Beta[a, b] (PolyGamma[0, a] - PolyGamma[0, a + b])

In[9]:= Integrate[x^(a - 1) (1 - x)^(b - 1) Log[1 - x], {x, 0, 1}, Method -> "Beta", Assumptions -> a > 0 && b > 0]
Out[9]= Beta[a, b] (PolyGamma[0, b] - PolyGamma[0, a + b])

In[10]:= Integrate[x^(a - 1) (1 - x)^(b - 1) Log[x]^2, {x, 0, 1}, Method -> "Beta", Assumptions -> a > 0 && b > 0]
Out[10]= Beta[a, b] ((PolyGamma[0, a] - PolyGamma[0, a + b])^2 + PolyGamma[1, a] - PolyGamma[1, a + b])

In[11]:= Integrate[x^(-1/2) (1 - x)^(-1/2) Log[x], {x, 0, 1}, Method -> "Beta"]
Out[11]= -2 Pi Log[2]
```

### 3.3 The widened strip and the removable limit

At a boundary point such as \((A,B)=(0,1)\), substituting into the derivative
gives \(0\cdot\infty\) (`Beta[0, 1] PolyGamma[...]`). The substitution is
therefore an **internal probe**. It runs between `arith_warnings_mute_push` and
`arith_warnings_mute_pop`, so its `Infinity::indet` neither prints nor trips an
enclosing `Check[]`. If the result is non-finite, the routine falls back to an
**iterated limit**: it substitutes the regular parameter, takes `Limit` in the
singular one, and tries both orders. Afterwards, `beta_polygamma_to_zeta`
rewrites `PolyGamma[n, k]` at positive integers \(k,n\le 64\) as
\((-1)^{n+1}n!\,(\zeta(n+1)-\sum_{m<k}m^{-n-1})\), and sends rational arguments
through `FunctionExpand`.

```mathematica
In[12]:= Integrate[Log[1 - x]/x, {x, 0, 1}, Method -> "Beta"]
Out[12]= -1/6 Pi^2

In[13]:= Integrate[Log[1 - x]^2/x^2, {x, 0, 1}, Method -> "Beta"]
Out[13]= 1/3 Pi^2

In[14]:= Integrate[Log[x]^2 Log[1 - x]/x, {x, 0, 1}, Method -> "Beta"]
Out[14]= -1/45 Pi^4

In[15]:= Integrate[Log[x] Log[1 - x], {x, 0, 1}, Method -> "Beta"]
Out[15]= 2 - 1/6 Pi^2

In[16]:= v16 = Integrate[Log[x]^2 Log[1 - x]^2, {x, 0, 1}, Method -> "Beta"]
Out[16]= 24 - 4/3 Pi^2 - 1/90 Pi^4 - 8 Zeta[3]

In[17]:= N[v16] - NIntegrate[Log[x]^2 Log[1 - x]^2, {x, 0, 1}]
Out[17]= 0.0
```

### 3.4 The convergence gate: `beta_gate`

The strip is tested on the shifted arguments \(A+j\) and \(B+i\). `beta_gate`
asks `Simplify` to prove `A + j > 0 && B + i > 0` under the assumptions. If
`Simplify` leaves it undecided and assumptions were given, it asks `Refine`.
That second prover discharges implications such as `n > 0 ⇒ 1/2 + n > 0`,
which `Simplify` returns unreduced. The outcome has three cases:

- **proved**: the bare value;
- **refuted**: `NULL`, so the stage declines and the next stage runs;
- **undecided**: `ConditionalExpression[value, Re[A] > 0 && Re[B] > 0]`, with
  the condition passed through `Simplify` under the assumptions.

The proof uses the *real* inequalities, which are a sufficient condition (for a
complex argument `Greater` stays undecided, never wrongly `True`). The
displayed condition uses the `Re` form.

```mathematica
In[18]:= Integrate[x^(a - 1) (1 - x)^(b - 1), {x, 0, 1}, Method -> "Beta", Assumptions -> b > 0]
Out[18]= ConditionalExpression[Beta[a, b], Re[a] > 0]

In[19]:= Integrate[x^(a - 1) (1 - x)^(b - 1), {x, 0, 1}, Method -> "Beta", Assumptions -> a > 0 && b > 0]
Out[19]= Beta[a, b]

In[20]:= Integrate[x^(a - 1) (1 - x)^(b - 1), {x, 0, 1}, Method -> "Beta", Assumptions -> a < 0]
Out[20]= Integrate[(1 - x)^(-1 + b) x^(-1 + a), {x, 0, 1}, Method -> "Beta", Assumptions -> a < 0]

In[21]:= Integrate[Sqrt[1 - x]/x, {x, 0, 1}, Method -> "Beta"]
Out[21]= Integrate[Sqrt[1 - x]/x, {x, 0, 1}, Method -> "Beta"]
```

`In[20]` and `In[21]` are the method's **divergence certificate**. A refuted
strip is a proof that the integral does not converge, so the stage declines
rather than return the analytic continuation \(B(a,b)\). There is no
"not elementary" verdict here, because a definite method answers a different
question. It does not ask whether an antiderivative exists, only whether the
integral has a Beta value. When it has none, the integral comes back
unevaluated.

---

## 4. Stage 1 and stages 3–4: the edges and the extensions

### 4.1 `integrate_ratlog01_try`: the l = 0 edge

This stage runs **first**, ahead of stage 2. It strips a \(\log^n x\) weight
(\(n\ge1\)) and puts the rest over a common denominator with `Together`. It then
requires the denominator to be exactly \(D_0(1-x^m)\) and the numerator to be
\(C\,x^p\) with \(p\ge0\). The answer is the Hurwitz-zeta formula of §1. Putting
it first keeps stage 2 from ever forming `Beta[c, 0]`, which is
`ComplexInfinity`.

```mathematica
In[22]:= Integrate[Log[x]^2/(1 - x), {x, 0, 1}, Method -> "Beta"]
Out[22]= 2 Zeta[3]

In[23]:= Integrate[Log[x]^3/(1 - x^2), {x, 0, 1}, Method -> "Beta"]
Out[23]= -1/16 Pi^4

In[24]:= Integrate[x Log[x]/(1 - x^3), {x, 0, 1}, Method -> "Beta"]
Out[24]= -1/9 HurwitzZeta[2, 2/3]
```

The alternating sibling, with \(1+x^d\) in the denominator, is a separate
method: [`"SeriesExpansion"`](series-expansion.md).

### 4.2 `integrate_euler_2f1_try`: one extra linear factor

The visitor accepts exactly one factor \((\text{base})^{e}\) whose base is not
\(x\) or \(1-x\). It then reads \(\alpha\) and \(\beta\) with `Coefficient`, and
checks by `Simplify` that the base equals \(\alpha+\beta x\) with \(\beta\ne0\).
All four gates, \(A>0\), \(B>0\), \(\alpha>0\) and \(\alpha+\beta>0\), must be
proved by `Refine`. This stage has **no** `ConditionalExpression` form: an
undecided gate means a decline.

```mathematica
In[25]:= Integrate[x^(a - 1) (1 - x)^(b - 1) (2 + x)^c, {x, 0, 1}, Method -> "Beta", Assumptions -> a > 0 && b > 0]
Out[25]= 2^c Beta[a, b] Hypergeometric2F1[-c, a, a + b, -1/2]

In[26]:= Integrate[x^(a - 1) (1 - x)^(b - 1) (1 + x)^(-a - b), {x, 0, 1}, Method -> "Beta", Assumptions -> a > 0 && b > 0]
Out[26]= Beta[a, b]/2^a

In[27]:= Integrate[x^(-1/2) (1 - x)^(-1/2) (1 + x)^(-1/2), {x, 0, 1}, Method -> "Beta"]
Out[27]= (4 Sqrt[2] Gamma[5/4]^2)/Sqrt[Pi]

In[28]:= Integrate[1/(1 + x), {x, 0, 1}, Method -> "Beta"]
Out[28]= Log[2]

In[29]:= Integrate[x^(a - 1) (1 - x)^(b - 1) (x - 2)^c, {x, 0, 1}, Method -> "Beta", Assumptions -> a > 0 && b > 0]
Out[29]= Integrate[(1 - x)^(-1 + b) (-2 + x)^c x^(-1 + a), {x, 0, 1}, Method -> "Beta", Assumptions -> a > 0 && b > 0]
```

`In[26]` is the classical reduction of the second-kind kernel to a first-kind
Beta value: \({}_2F_1(a+b,a;a+b;-1)=2^{-a}\). `In[28]` is the degenerate case
\(a=b=1\), \(e=-1\), where \({}_2F_1(1,1;2;-1)=\log 2\). `In[29]` declines
because \(x-2<0\) on \([0,1]\), so \(\alpha>0\) is refuted.

### 4.3 `integrate_halfbeta_try`: the quadratic radical

This stage needs a literal factor \(1-x^2\) (`is_one_minus_xsq`), allows only
\(\log x\) weights (no \(\log(1-x^2)\)), and returns
\(C\,2^{-(i+1)}\,\partial_A^{\,i}B(A,e+1)\) at \(A=c/2\). The same `beta_gate`
decides convergence.

```mathematica
In[30]:= Integrate[x^(c - 1) (1 - x^2)^e, {x, 0, 1}, Method -> "Beta", Assumptions -> c > 0 && e > -1]
Out[30]= 1/2 Beta[1/2 c, 1 + e]

In[31]:= Integrate[x^(2 n)/Sqrt[1 - x^2], {x, 0, 1}, Method -> "Beta", Assumptions -> n > 0]
Out[31]= 1/2 Beta[1/2 + n, 1/2]
```

---

## 5. Stages 5–6: substitutions into the family

Neither of these stages integrates anything itself. Each rewrites the integrand
and hands the result to `beta_family_01`, which tries stage 2, then stage 4,
then stage 3, on \([0,1]\). If none of them closes, the stage declines. The
answer is rewritten from `Beta` to Gamma form by `beta_to_gamma`, both outside
and inside a `ConditionalExpression`.

### 5.1 `integrate_tanbeta_try`: t = tan x

The gate requires a trig head, a **symbolic** exponent somewhere
(`has_symbolic_exponent`: a power whose exponent is free of \(x\) and not
`NumericQ`), and \(0<b\le\pi/4\). The stage then substitutes
\(\cos x\to(1+t^2)^{-1/2}\), \(\sin x\to t(1+t^2)^{-1/2}\),
\(\cos 2x\to(1-t^2)/(1+t^2)\) and so on, divides by \(1+t^2\), rescales
\(t\to\tan(b)\,t\), and applies `PowerExpand`. That last step is exact only
because every base it creates (\(t\), \(1+t^2\), \(1-t^2\)) is positive on
\(0<t<\tan b\le 1\). Past \(\pi/4\) the factor \(1-t^2\) changes sign, which is
why the gate stops there.

```mathematica
In[32]:= Integrate[Cos[x]^(-2 a - 2) Cos[2 x]^a, {x, 0, Pi/4}, Method -> "Beta", Assumptions -> a > 0]
Out[32]= (Sqrt[Pi] Gamma[1 + a])/(2 Gamma[3/2 + a])

In[33]:= Integrate[Cos[x]^(-2 a - 2) Cos[2 x]^a, {x, 0, Pi/3}, Method -> "Beta", Assumptions -> a > 0]
Out[33]= Integrate[Cos[x]^(-2 - 2 a) Cos[2 x]^a, {x, 0, 1/3 Pi}, Method -> "Beta", Assumptions -> a > 0]
```

### 5.2 `integrate_invtrig_beta_try`: by parts against arcsin and arccos

For \(C\,x^p u(x)\) with \(u=\arcsin x\) or \(\arccos x\),

\[
\int_0^1 x^p u\,dx \;=\; \frac{u(1)}{p+1} \;\mp\; \frac{1}{p+1}\int_0^1 \frac{x^{p+1}}{\sqrt{1-x^2}}\,dx ,
\]

where \(u(1)=\pi/2\) for \(\arcsin\) and \(0\) for \(\arccos\). The remainder is
a half-Beta. The boundary term at \(0\) vanishes, and the integral converges,
exactly when \(\operatorname{Re}p>-1\). A **numeric** \(p+1\) is declined on
purpose: its antiderivative is elementary, so Newton–Leibniz handles it. The
half-Beta remainder must come back bare (it is solved under the strengthened
assumption \(p+1>0\)). The \(p>-1\) gate is applied to the outer value: proved
gives the bare value, refuted declines, undecided gives a
`ConditionalExpression[..., Re[p + 1] > 0]`.

```mathematica
In[34]:= Integrate[ArcSin[x] x^(2 n - 1), {x, 0, 1}, Method -> "Beta", Assumptions -> n > 0]
Out[34]= (Pi - (Sqrt[Pi] Gamma[1/2 + n])/Gamma[1 + n])/(4 n)

In[35]:= Integrate[ArcSin[x] x^(2 n - 1), {x, 0, 1}, Method -> "Beta"]
Out[35]= ConditionalExpression[(Pi - (Sqrt[Pi] Gamma[1/2 + n])/Gamma[1 + n])/(4 n), Re[n] > 0]

In[36]:= v36 = Integrate[x^p ArcCos[x], {x, 0, 1}, Method -> "Beta", Assumptions -> p > 0]
Out[36]= (Sqrt[Pi] Gamma[1/2 (2 + p)])/((2 + 2 p) Gamma[1/2 (3 + p)])

In[37]:= N[v36 /. p -> 3/2] - NIntegrate[x^(3/2) ArcCos[x], {x, 0, 1}]
Out[37]= 1.11022*^-16
```

---

## 6. Interaction with neighbouring methods

Under `Automatic`, the definite dispatcher in `src/calculus/integrate.c` runs
the Beta stages in its block of **pre-Newton–Leibniz transform reductions**.
The order is: `Piecewise` → `Residue` → `Symmetry` → (half-line `Mellin` log
powers) → **Beta stage 1** → [`SeriesExpansion`](series-expansion.md) →
[`FeynmanParameter`](feynman-parameter.md) → **Beta stages 2–6** →
`TrigPower` → … → `Mellin` → `IntegralRepresentation` → … → Newton–Leibniz →
`DiffUnderInt` → Roach → G&R table.

They run early because, with a symbolic exponent, the Newton–Leibniz search is
expensive and fruitless. Pinned on the bare Beta kernel, it spends many seconds
and returns the integral unevaluated. Integer-power kernels have elementary
antiderivatives, and Newton–Leibniz closes those just as well. Each stage is
deterministic and correct by construction. None of them checks its answer
numerically, so the correctness argument rests on the exact recognition and the
proved gates.

- **Half-line Beta integrals** go to `"Mellin"` or `"Residue"`:

```mathematica
In[38]:= Integrate[x^(a - 1)/(1 + x)^(a + b), {x, 0, Infinity}, Method -> "Beta", Assumptions -> a > 0 && b > 0]
Out[38]= Integrate[x^(-1 + a) (1 + x)^(-a - b), {x, 0, Infinity}, Method -> "Beta", Assumptions -> a > 0 && b > 0]

In[39]:= Integrate[x^(a - 1)/(1 + x)^(a + b), {x, 0, Infinity}, Method -> "Mellin", Assumptions -> a > 0 && b > 0]
Out[39]= Beta[a, b]
```

- **Trigonometric Beta integrals** over \([0,\pi/2]\), \([0,\pi]\) and
  \([0,2\pi]\) go to `"TrigPower"` (`integrate_trigpower_try`, same file).
  Over \([0,\pi]\) and \([0,2\pi]\) the parity multipliers need integer
  exponents.

```mathematica
In[40]:= Integrate[Sin[x]^p Cos[x]^q, {x, 0, Pi/2}, Method -> "Beta"]
Out[40]= Integrate[Cos[x]^q Sin[x]^p, {x, 0, 1/2 Pi}, Method -> "Beta"]

In[41]:= Integrate[Sin[x]^p Cos[x]^q, {x, 0, Pi/2}, Method -> "TrigPower"]
Out[41]= ConditionalExpression[1/2 Beta[1/2 (1 + p), 1/2 (1 + q)], 1/2 (1 + Re[p]) > 0 && 1/2 (1 + Re[q]) > 0]
```

- **\(1/(1\pm x^d)\) with a log weight.** Stage 1 owns \(1-x^m\). The
  alternating \(1+x^d\) case falls through to
  [`"SeriesExpansion"`](series-expansion.md).

---

## 7. Scope and how it fits the cascade

- **Pinning.** `Method -> "Beta"` runs only the six stages, then stops. A pinned
  definite method has no Newton–Leibniz fallback, so a decline returns the
  integral unevaluated with no message. The explicit entry point
  `` Integrate`Beta[f, {x, 0, 1}] `` runs stage 2 alone.
- **Cascade label.** None. The stage table in `src/calculus/integrate.c`
  (`08b Trager` … `18 ParallelMixedSpecial`, the `MATHILDA_INTEGRATE_PROFILE`
  labels) numbers only the *indefinite* cascade. Beta is a definite-integral
  stage, called directly from the `{x, a, b}` fold, ahead of
  `integrate_newton_leibniz_try_pv`.
- **Budgets.** The stages have no time budget of their own. Each one
  recognises the integrand structurally and then makes a few `Simplify`,
  `Refine`, `D` and `Limit` calls on small expressions. The `Limit` fallback in
  `beta_param_deriv` and `beta_polygamma_to_zeta` (which needs
  \(n,k\le 64\)) are the costliest steps. A `TimeConstraint -> t` given on the
  definite form arms the shared integrate budget; these stages do not
  check it themselves.
- **Skipped when** the integrand contains an undefined function of \(x\)
  (`def_has_undefined_function`): `Automatic` and pinned runs both skip it.
- **Declines:** any other interval; any factor outside the recognised
  vocabulary (including \(2-2x\) in place of \(1-x\)); a refuted strip; in
  stage 3, an undecided gate or a base that is not linear; in stage 5, an upper
  limit above \(\pi/4\) or only numeric exponents; in stage 6, a numeric
  exponent.

!!! note "On the indefinite form"
    The source comments describe `"Beta"` as a definite-only name, and the
    calculus spec says it is a no-op on `Integrate[f, x, ...]`. The current
    dispatch switch in `integrate.c` does something else: it lets
    `METHOD_BETA` (along with the other definite names listed before
    `METHOD_ROACH`) fall through to `try_roach_indefinite`. So
    `Integrate[f, x, Method -> "Beta"]` currently runs Roach's indefinite
    Meijer-G method, with no budget. Use `"Beta"` only on definite integrals.

---

Next: **[Wallis integrals: the TrigPower method](trig-power.md)** · [All integration methods](index.md)

# The continuous Weierstrass substitution

`Method -> "Weierstrass"` integrates a **rational function of the trigonometric
kernels** \(\sin x, \cos x, \tan x, \cot x, \sec x, \csc x\), or of their hyperbolic
counterparts. It uses the tangent half-angle substitution \(u = \tan(x/2)\) together
with the continuity correction of Jeffrey and Rich. That correction removes the
spurious jumps the classical substitution puts into the answer.

```mathematica
In[1]:= F1 = Integrate[3/(5 - 4 Cos[x]), x, Method -> "Weierstrass"]
Out[1]= 2 ArcTan[3 Tan[1/2 x]] + 2 Pi Floor[(-Pi + x)/(2 Pi)]

In[2]:= (F1 /. x -> 2 Pi) - (F1 /. x -> 0)
Out[2]= 2 Pi

In[3]:= NIntegrate[3/(5 - 4 Cos[x]), {x, 0, 2 Pi}]
Out[3]= 6.28319
```

The integrand is positive and smooth on the whole real line, so every antiderivative
must be strictly increasing. The textbook answer \(2\arctan(3\tan\frac{x}{2})\) is
not: it falls by \(2\pi\) at every odd multiple of \(\pi\), where \(\tan(x/2)\) has a
pole. Evaluated between the limits, it gives a definite integral of zero:

```mathematica
In[4]:= naive = F1 /. Floor[_] -> 0
Out[4]= 2 ArcTan[3 Tan[1/2 x]]

In[5]:= (naive /. x -> 2 Pi) - (naive /. x -> 0)
Out[5]= 0
```

The Weierstrass substitution has turned every rational trigonometric integral into a
rational one since the eighteenth century. Its flaw, an antiderivative that is
correct only between the poles of \(\tan(x/2)\), was the subject of Jeffrey's
work in the early 1990s. The `Floor` term in `Out[1]` is the repair: a step function
that cancels each spurious jump exactly.

---

## 1. The mathematical idea

### Why every rational trigonometric integral is elementary

Let \(f = R(\sin x, \cos x)\) with \(R\) rational. Put \(u = \tan(x/2)\). Then

\[
\sin x = \frac{2u}{1+u^2}, \qquad
\cos x = \frac{1-u^2}{1+u^2}, \qquad
dx = \frac{2\,du}{1+u^2},
\]

and \(\tan, \cot, \sec, \csc\) follow as quotients. So \(f\,dx = g(u)\,du\) with
\(g \in \mathbb{Q}(\text{coefficients})(u)\). A rational function always has an
elementary integral, \(G(u) = \text{rational} + \sum c_k \log v_k(u)\). This is
Liouville's theorem in its simplest instance, and the Rothstein–Trager and
Lazard–Rioboo–Trager algorithms find the logarithmic part with no algebraic numbers
beyond those the answer needs. So the method can never meet a non-elementary
integrand within its class. A decline means the integrand is outside the class.

In the hyperbolic case \(u = \tanh(x/2)\) gives

\[
\sinh x = \frac{2u}{1-u^2}, \qquad
\cosh x = \frac{1+u^2}{1-u^2}, \qquad
dx = \frac{2\,du}{1-u^2}.
\]

### Where the jumps come from

\(\hat g(x) = G(\tan\frac{x}{2})\) satisfies \(\hat g'(x) = f(x)\) wherever
\(\tan(x/2)\) is finite. At \(x = (2k+1)\pi\), \(u\) runs off to \(+\infty\) from the
left and returns from \(-\infty\) on the right, so \(\hat g\) jumps by

\[
G(-\infty) - G(+\infty) \;=\; -K, \qquad
K = \lim_{u\to+\infty} G(u) - \lim_{u\to-\infty} G(u).
\]

When both limits are finite, the jump is spurious: \(f\) is regular there and the
discontinuity comes from the substitution alone. Then

\[
g(x) \;=\; \hat g(x) + K \left\lfloor \frac{x - \pi}{2\pi} \right\rfloor
\]

is continuous on \(\mathbb{R}\). The floor steps by 1 exactly at \(x = \pi + 2\pi k\),
and \(\lfloor\cdot\rfloor' = 0\) everywhere else. When a limit is infinite, \(f\)
itself has a pole at \(x = \pi\). There is then no continuous antiderivative across
that point to restore, and no correction is added.

The hyperbolic substitution needs no correction at all. \(\tanh(x/2)\) is a smooth,
strictly increasing bijection \(\mathbb{R} \to (-1, 1)\) with no poles.

### References

1. D. J. Jeffrey and A. D. Rich, *The evaluation of trigonometric integrals
   avoiding spurious discontinuities*, ACM Transactions on Mathematical Software
   **20** (1994), 124–135. This is the algorithm implemented here: §4 covers
   genuine singularities, §5 the procedure, and Table I the substitution choices.
2. D. J. Jeffrey, *Integration to obtain expressions valid on domains of maximum
   extent*, Proceedings of ISSAC '93, ACM, 1993.
3. D. J. Jeffrey, *The importance of being continuous*, Mathematics Magazine
   **67** (1994) — a short account of the problem.
4. M. Bronstein, *Symbolic Integration I: Transcendental Functions*, 2nd ed.,
   Springer, 2005 — Chapter 2, the rational integration of the reduced integral.

---

## 2. The algorithm, stage by stage

The implementation is `src/calculus/integrate_jeffrey.c`. `integrate_jeffrey_full`
is the pinned entry and `integrate_jeffrey_try` the cascade entry. Both call
`wj_core`.

### 2.1 Recognition (`wj_scan`)

The scan walks the integrand. A trig or hyperbolic kernel applied to **exactly**
\(x\) sets a flag and is not entered. Any \(x\) reached outside such a kernel marks
the integrand as unsuitable. The method declines if no kernel was found, or if trig
and hyperbolic kernels are mixed. In the Automatic cascade only,
`wj_has_kernel_in_denominator` must also find a `Power` with a negative exponent
whose base contains \(x\). Polynomial trigonometric integrands are left to the table
and Risch forms (§4).

If the verbatim integrand fails, `wj_core` retries once on `TrigExpand[f]`. That
rewrites multiple and sum angles, such as \(\cos 2x\), as kernels of the bare \(x\).

### 2.2 Substitution (`wj_build_rules`, `wj_substitute`)

Six replacement rules, one per kernel, and the Jacobian are applied with
`ReplaceAll`. `Cancel[Together[...]]` then reduces the result, and
`wj_is_rational_in` confirms that it is a rational function of the fresh symbol
`Integrate`Weierstrass`u$n`, free of \(x\). You can reproduce this step by hand:

```mathematica
In[6]:= g = Cancel[Together[(1/(2 + Sin[x]) /. Sin[x] -> 2 u/(1 + u^2)) 2/(1 + u^2)]]
Out[6]= 1/(1 + u + u^2)

In[7]:= Gu = Integrate[g, u]
Out[7]= (2 ArcTan[(1 + 2 u)/Sqrt[3]])/Sqrt[3]
```

### 2.3 The jump (`wj_jump`)

\(K\) is the difference of the limits of \(G\) at \(\pm\infty\):

```mathematica
In[8]:= K = Limit[Gu, u -> Infinity] - Limit[Gu, u -> -Infinity]
Out[8]= (2 Pi)/Sqrt[3]
```

The code does not take one `Limit` of the whole of \(G\). `total_limit` splits
\(G\) over `Plus`. `term_limit` pulls the \(u\)-free factors out of each term.
`core_limit` resolves an `ArcTan[w]` to \(\pm\pi/2\) or `ArcTan[L]` from the limit
\(L\) of its argument \(w\), and a `Log[w]` from a finite \(L\). Any other core must
converge. If any term fails to give a finite value, `wj_jump` returns nothing and
no correction is added. That is the "genuine singularity" branch. Finally `K` is
passed through `Simplify`, and a zero `K` adds nothing.

### 2.4 Back-substitution and correction

\(u \to \tan(x/2)\), and \(K\lfloor (x-\pi)/(2\pi)\rfloor\) is added:

```mathematica
In[9]:= F2 = Integrate[1/(2 + Sin[x]), x, Method -> "Weierstrass"]
Out[9]= (2 ArcTan[(1 + 2 Tan[1/2 x])/Sqrt[3]])/Sqrt[3] + (2 Pi Floor[(-Pi + x)/(2 Pi)])/Sqrt[3]

In[10]:= N[{F2 /. x -> Pi - 10^-6, F2 /. x -> Pi + 10^-6}]
Out[10]= {-1.8138, -1.8138}

In[11]:= PossibleZeroQ[D[F2 /. Floor[_] -> 0, x] - 1/(2 + Sin[x])]
Out[11]= True
```

`In[10]` shows continuity across \(x = \pi\). `In[11]` is the right way to verify
the derivative. Symbolic `D` of `Floor` gives `Derivative[1][Floor]` and not 0, so
the floor is dropped first. That is valid because it is locally constant.

!!! note "Correct by construction"
    The substitution is an exact identity, the rational integral is closed by an
    exact integrator, and the floor has zero derivative almost everywhere. So
    `wj_attempt` never differentiates its answer back. The tests verify it as
    `In[11]` does.

### 2.5 The second substitution choice

If the integral in \(u = \tan(x/2)\) does not close, `wj_run` retries with Jeffrey
and Rich's choice (c), \(u = \cot(x/2)\). Its rules are
\(\cos x = (u^2-1)/(1+u^2)\) and \(dx = -2\,du/(1+u^2)\). The poles are at
\(x = 2\pi k\), so the offset is \(b = 0\), and \(K\) is negated because
\(\cot(x/2)\) decreases. Since Mathilda's rational integrator closes every rational
function, this fallback is a safety net and is rarely reached.

---

## 3. Worked examples, graded

### 3.1 Genuine singularities and \(K = 0\)

\(1/(1+\cos x)\) has a real double pole at \(x = \pi\). Here \(G(u) = u\) diverges,
so no correction is added, which is correct:

```mathematica
In[12]:= Integrate[1/(1 + Cos[x]), x, Method -> "Weierstrass"]
Out[12]= Tan[1/2 x]
```

The pinned method has no denominator gate, so it also accepts polynomial trig. For
\(\sin x\), \(G = -2/(1+u^2)\) tends to 0 at both ends, so \(K = 0\). The answer
equals \(-1-\cos x\), and the singularity at \(x = \pi\) is removable:

```mathematica
In[13]:= Integrate[Sin[x], x, Method -> "Weierstrass"]
Out[13]= -2/(1 + Tan[1/2 x]^2)

In[14]:= Integrate[Tan[x], x, Method -> "Weierstrass"]
Out[14]= -Log[-1 + Tan[1/2 x]^2] + Log[1 + Tan[1/2 x]^2]
```

In `Out[14]` each logarithm diverges at \(u \to \pm\infty\), so the term-wise
limit gives up and no correction is added. Here the difference of the two logs
tends to 0 at both ends, so the answer is in fact continuous at \(\pi\). For
\(|\tan(x/2)| < 1\) the first logarithm carries a constant \(i\pi\).

### 3.2 Hyperbolic integrands

No `Floor` appears, by design:

```mathematica
In[15]:= Integrate[1/(2 + Cosh[x]), x, Method -> "Weierstrass"]
Out[15]= (2 ArcTanh[Tanh[1/2 x]/Sqrt[3]])/Sqrt[3]

In[16]:= Integrate[1/(2 - Cosh[x]), x, Method -> "Weierstrass"]
Out[16]= (2 ArcTanh[Sqrt[3] Tanh[1/2 x]])/Sqrt[3]

In[17]:= Integrate[Sinh[x]/(1 + Cosh[x])^2, x, Method -> "Weierstrass"]
Out[17]= 1/2 Tanh[1/2 x]^2
```

\(1/(2-\cosh x)\) has genuine poles at \(\cosh x = 2\), and they stay in the
answer. Beyond them \(\sqrt3\tanh(x/2) > 1\), and the `ArcTanh` picks up a constant
imaginary part. That is still an antiderivative, but not a real one.

### 3.3 The `TrigExpand` pre-pass

A double angle in the numerator is rewritten in kernels of \(x\) before the
substitution:

```mathematica
In[18]:= Integrate[Cos[2 x]/(2 + Sin[x]), x, Method -> "Weierstrass"]
Out[18]= 8 ArcTan[Tan[1/2 x]] - (14 ArcTan[(1 + 2 Tan[1/2 x])/Sqrt[3]])/Sqrt[3] + 2 (4 - 7/Sqrt[3]) Pi Floor[(-Pi + x)/(2 Pi)] + 4/(1 + Tan[1/2 x]^2)
```

Every `ArcTan` in the answer contributes to \(K\). Here
\(K = 8\pi - 14\pi/\sqrt3\).

### 3.4 Harder rational integrands

A linear form in both kernels, and a squared denominator, which Hermite reduction
turns into a rational part plus a logarithmic part:

```mathematica
In[19]:= Integrate[1/(3 + Sin[x] + Cos[x]), x, Method -> "Weierstrass"]
Out[19]= (2 ArcTan[(1 + 2 Tan[1/2 x])/Sqrt[7]])/Sqrt[7] + (2 Pi Floor[(-Pi + x)/(2 Pi)])/Sqrt[7]

In[20]:= F3 = Integrate[1/(2 + Sin[x])^2, x, Method -> "Weierstrass"]
Out[20]= (4 ArcTan[(1 + 2 Tan[1/2 x])/Sqrt[3]])/(3 Sqrt[3]) + (4 Pi Floor[(-Pi + x)/(2 Pi)])/(3 Sqrt[3]) + (2 + Tan[1/2 x])/(6 (1 + Tan[1/2 x] + Tan[1/2 x]^2))

In[21]:= PossibleZeroQ[D[F3 /. Floor[_] -> 0, x] - 1/(2 + Sin[x])^2]
Out[21]= True
```

A quartic in \(u\). The rational integrator returns a real `ArcTan` form, one term
with a cubic argument, and \(K\) collects \(2\pi\), \(-\pi/\sqrt2\) and
\(-\pi/\sqrt2\) from the three terms:

```mathematica
In[22]:= F4 = Integrate[Sin[x]^2/(1 + Sin[x]^2), x, Method -> "Weierstrass"]
Out[22]= 2 ArcTan[Tan[1/2 x]] - ArcTan[Tan[1/2 x]/(2 Sqrt[2])]/Sqrt[2] - ArcTan[(7 Tan[1/2 x] + Tan[1/2 x]^3)/(2 Sqrt[2])]/Sqrt[2] + (2 - Sqrt[2]) Pi Floor[(-Pi + x)/(2 Pi)]

In[23]:= N[{(F4 /. x -> 2 Pi) - (F4 /. x -> 0), NIntegrate[Sin[x]^2/(1 + Sin[x]^2), {x, 0, 2 Pi}]}]
Out[23]= {1.8403, 1.8403}
```

The period integral \(2\pi - \sqrt2\pi\) agrees with quadrature, which shows that
\(K\) is right.

### 3.5 No certificate: outside the class

Because every integrand in the class is elementary (§1), this method never proves
non-elementarity. A decline only means the integrand is not a rational function of
the kernels. \(x/(2+\cos x)\) has \(x\) outside a kernel. The method declines it,
and the cascade's 14b PolyLogLadder stage closes it in dilogarithms:

```mathematica
In[24]:= Integrate[x/(2 + Cos[x]), x, Method -> "Weierstrass"]
Out[24]= Integrate[x/(2 + Cos[x]), x, Method -> "Weierstrass"]

In[25]:= Integrate[x/(2 + Cos[x]), x]
Out[25]= (1 + 2/Sqrt[3]) (-((2*I) x Log[1 - 1/2 (-4 - 2 Sqrt[3]) E^(-I x)])/(-4 - 2 Sqrt[3]) + (2 PolyLog[2, 1/2 (-4 - 2 Sqrt[3]) E^(-I x)])/(-4 - 2 Sqrt[3])) + (1 - 2/Sqrt[3]) (-((2*I) x Log[1 - 1/2 (-4 + 2 Sqrt[3]) E^(-I x)])/(-4 + 2 Sqrt[3]) + (2 PolyLog[2, 1/2 (-4 + 2 Sqrt[3]) E^(-I x)])/(-4 + 2 Sqrt[3]))
```

---

## 4. Interaction with neighbouring methods

The cascade entry, `try_weierstrass` in `src/calculus/integrate.c`, is not just
`integrate_jeffrey_try`. It first tries `try_reciprocal_trig_power`, the reduction
formula

\[
\int \sec^n x\,dx = \frac{\sec^{n-2}x\tan x}{n-1} + \frac{n-2}{n-1}\int \sec^{n-2}x\,dx
\]

(and its \(\csc\) analogue) for a pure power \(c\sec^n x\) or \(c\csc^n x\) with
\(n \ge 3\). The pinned method does not have it, and the difference shows:

```mathematica
In[26]:= Integrate[Sec[x]^4, x, Method -> "Weierstrass"]
Out[26]= (-6 Tan[1/2 x] + 4 Tan[1/2 x]^3 - 6 Tan[1/2 x]^5)/(3 (-1 + Tan[1/2 x]^2)^3)

In[27]:= Integrate[Sec[x]^4, x]
Out[27]= 2/3 Tan[x] + 1/3 Sec[x]^2 Tan[x]
```

**10 LinearArgSubst runs just before.** Kernels that all share one linear argument
\(a x + b\) are substituted to the bare argument first. The \(\tan(x/2)\)
substitution would turn \(\sec^2 3x\) into a degree-12 rational function:

```mathematica
In[28]:= Integrate[Sec[3 x]^2, x]
Out[28]= 1/3 Tan[3 x]
```

**The denominator gate keeps polynomial trig away.** The Automatic cascade sends
\(\sin x\) and \(\tan x\) elsewhere. Compare `Out[13]` and `Out[14]`:

```mathematica
In[29]:= Integrate[Sin[x], x]
Out[29]= -Cos[x]

In[30]:= Integrate[Tan[x], x]
Out[30]= -Log[Cos[x]]
```

**09 Linearity splits sums first.** Each term then recurses into the cascade, so a
rational term still gets its continuous Weierstrass answer:

```mathematica
In[31]:= Integrate[1/(2 + Cos[x]) + Sin[x], x]
Out[31]= (2 ArcTan[Tan[1/2 x]/Sqrt[3]])/Sqrt[3] - Cos[x] + (2 Pi Floor[(-Pi + x)/(2 Pi)])/Sqrt[3]
```

**Ahead of DerivativeDivides and RischTranscendental.** Both of those would also
close many rational trig integrands. DerivativeDivides gets there through an
Eliminate/Solve substitution search, and the Risch engine through complex
exponentials and complex-logarithm forms. Weierstrass is deterministic and cheap,
and its answer is real and continuous, so it runs first.

---

## 5. Scope and how it fits the cascade

**Pinning.** `Integrate[f, x, Method -> "Weierstrass"]` runs
`integrate_jeffrey_full`, with no denominator gate and no reduction-formula front
end. The package head `Integrate`Weierstrass[f, x]` is the same:

```mathematica
In[32]:= Integrate`Weierstrass[3/(5 - 4 Cos[x]), x]
Out[32]= 2 ArcTan[3 Tan[1/2 x]] + 2 Pi Floor[(-Pi + x)/(2 Pi)]
```

**Cascade stage.** Profile label `11 Weierstrass`, after 09 Linearity and
10 LinearArgSubst, and before 12 DerivativeDivides and 13 RischTranscendental. It
also runs after 08b Trager and 08c Bronstein. Unlike those two, it is not
skipped under `g_integrate_no_special`, because it only ever produces elementary
answers.

**Budgets and gates.** There is no time budget. The stage is one substitution and
one rational integral, normally a few milliseconds. The guards are structural: the
kernel scan, the denominator gate (cascade only), `wj_is_rational_in`, a recursion
limit `WJ_MAX_DEPTH = 6` on nested calls, and rejection of a \(u\)-integral that
still contains `Integrate`. It has no timed-out state, so nothing is resumed at
stage 17b.

**What it declines.**

```mathematica
In[33]:= Integrate[1/(Sin[x] + Cosh[x]), x, Method -> "Weierstrass"]
Out[33]= Integrate[1/(Cosh[x] + Sin[x]), x, Method -> "Weierstrass"]

In[34]:= Integrate[Sqrt[Sin[x]], x, Method -> "Weierstrass"]
Out[34]= Integrate[Sqrt[Sin[x]], x, Method -> "Weierstrass"]
```

It declines mixed trig and hyperbolic kernels, a radical of a kernel (the
substitution leaves a non-rational \(g\)), \(x\) outside a kernel (`In[24]`), and a
kernel of a nonlinear argument such as \(\sin x^2\).

**Known limits.**

- **Multiple angles in a denominator.** The `TrigExpand` pre-pass does not reach
  inside a reciprocal sum. `TrigExpand[1/(2 + Cos[2 x])]` is returned unchanged, so
  the pinned method declines that integrand. In the cascade, 10 LinearArgSubst
  usually takes such integrands first.
- **Symbolic parameters.** The correction needs the sign of each `ArcTan`
  argument's limit, which `const_sign` decides numerically. With symbolic
  coefficients, as in \(1/(a + b\cos x)\), the sign cannot be decided and no
  `Floor` term is added. The answer is then the classical one, correct between
  the poles of \(\tan(x/2)\) only.
- **Term-wise limits.** When two logarithms diverge separately but their sum
  converges, `total_limit` treats \(K\) as undefined and adds no correction. If an
  `ArcTan` term in the same answer does jump, that jump is left in. For example,
  `Integrate[Tan[x]/(1 + Tan[x]), x]` keeps a jump of \(-\pi\) at \(x = \pi\),
  where the integrand is regular.
- **Size.** Every kernel goes through \(\tan(x/2)\), so the denominators have
  degree up to twice that of the original. The pure \(\sec^n\)/\(\csc^n\) powers
  and shared linear arguments are handled in front for this reason.

---

Next: **[The transcendental Risch algorithm](risch-transcendental.md)** · [All integration methods](index.md)

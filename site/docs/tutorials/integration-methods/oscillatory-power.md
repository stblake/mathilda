# Fresnel-type integrals: the OscillatoryPower method

`Method -> "OscillatoryPower"` evaluates oscillatory half-line integrals of the
generalised Fresnel type,

\[
\int_0^\infty x^{s-1}\cos(b x^n)\,dx, \qquad \int_0^\infty x^{s-1}\sin(b x^n)\,dx,
\qquad b > 0,\; n \ne 0,
\]

together with their convergence strips. The method is a **named entry point,
not a separate engine**. `builtin_integrate_oscpower` and the pinned
`METHOD_OSC_POWER` both call `integrate_ramanujan_try` in
`src/calculus/integrate_ramanujan.c`, which is the same function behind
`Method -> "Mellin"`. The Fresnel family is the part of that engine that
handles a trigonometric kernel through a monomial substitution. This page
documents that part and the convergence theory behind it.

```mathematica
In[1]:= Integrate[Cos[x^2], {x, 0, Infinity}, Method -> "OscillatoryPower"]
Out[1]= Sqrt[Pi]/(2 Sqrt[2])

In[2]:= Integrate[Cos[b x^n], {x, 0, Infinity}, Method -> "OscillatoryPower", Assumptions -> b > 0 && n > 1]
Out[2]= (Pi Csc[Pi/(2 n)])/(2 b^(1/n) n Gamma[1 - 1/n])
```

`In[1]` is Fresnel's integral. Its antiderivative is the Fresnel function
\(C\), which Liouville's theorem shows is not elementary, because
\(\int e^{ix^2}dx\) is not. `In[2]` is the general family, with symbolic
frequency and degree. The integrand does not decay. It converges only because
its oscillation speeds up, and no antiderivative in closed form is available
for symbolic \(n\). One change of variables reduces the family to the Mellin
transforms of \(\cos\) and \(\sin\).

---

## 1. The mathematical idea

### The monomial substitution

Put \(y = x^n\), so that \(x = y^{1/n}\) and \(dx = \tfrac{1}{|n|} y^{1/n - 1}\,dy\)
once the orientation of \((0,\infty)\) is accounted for. Then

\[
\int_0^\infty x^{s-1} g(x^n)\,dx = \frac{1}{|n|}\int_0^\infty y^{s/n - 1} g(y)\,dy
 = \frac{1}{|n|}\, M_g\!\left(\tfrac{s}{n}\right).
\]

This is an exact change of variables, so the strip carries over exactly:
\(x^{s-1}g(x^n)\) converges iff \(s/n\) lies in the strip of \(M_g\).

### The two kernels

For \(b > 0\) (see [mellin.md](mellin.md), §7):

\[
M_{\cos(b\,\cdot)}(\sigma) = \Gamma(\sigma)\cos\tfrac{\pi\sigma}{2}\,b^{-\sigma}
 = \frac{\pi\,b^{-\sigma}}{2\sin(\pi\sigma/2)\,\Gamma(1-\sigma)},
 \qquad 0 < \operatorname{Re}\sigma < 1,
\]
\[
M_{\sin(b\,\cdot)}(\sigma) = \Gamma(\sigma)\sin\tfrac{\pi\sigma}{2}\,b^{-\sigma}
 = \frac{\pi\,b^{-\sigma}}{2\cos(\pi\sigma/2)\,\Gamma(1-\sigma)},
 \qquad -1 < \operatorname{Re}\sigma < 1.
\]

The left edge comes from \(x \to 0\): \(\cos \to 1\) needs \(\sigma > 0\), but
\(\sin(by) \sim by\) allows \(\sigma > -1\). The right edge \(\sigma < 1\) is
Dirichlet's test at infinity, where the integral converges *conditionally*.
With \(s = 1\) and \(\sigma = 1/n\) this is the classical result

\[
\int_0^\infty \cos(b x^n)\,dx = \frac{\Gamma(1/n)}{n\,b^{1/n}}\cos\frac{\pi}{2n},
\qquad
\int_0^\infty \sin(b x^n)\,dx = \frac{\Gamma(1/n)}{n\,b^{1/n}}\sin\frac{\pi}{2n},
\qquad n > 1.
\]

The engine returns the reflection form on the right of the kernel formulas.
For example, `In[2]` is \(\Gamma(1/n)\cos(\pi/2n)\) rewritten with
\(\Gamma(1/n)\Gamma(1-1/n) = \pi/\sin(\pi/n)\). The reflection form has no
removable \(0\cdot\infty\) at \(\sigma = 0\), so \(\int_0^\infty \sin(x^2)/x\,dx\)
comes out directly as \(\pi/4\) (§4.3).

### References

1. A. J. Fresnel, "Mémoire sur la diffraction de la lumière," *Mém. Acad.
   Sci. Paris* **5** (1826), 339–475. The integrals
   \(\int\cos(\pi t^2/2)\), \(\int\sin(\pi t^2/2)\).
2. E. C. Titchmarsh, *Introduction to the Theory of Fourier Integrals*, 2nd
   ed., Oxford, 1948, Ch. VII (Mellin transforms and their strips).
3. NIST *DLMF* §5.9 (integral representations of \(\Gamma\)) and §7.7
   (Fresnel integrals), [dlmf.nist.gov](https://dlmf.nist.gov/).
4. F. Oberhettinger, *Tables of Mellin Transforms*, Springer, 1974.

---

## 2. How the engine realises it

For the Fresnel family, the relevant path through `integrate_ramanujan_try`
is:

1. **Range gate.** Only `{x, 0, Infinity}` is accepted.
2. **Pre-passes.** These are Frullani, Gaussian differences, the sine-power
   family ([sin-power-monomial.md](sin-power-monomial.md)) and \(R(x)\log^n x\).
   None of them matches a Fresnel integrand.
3. **Split.** `Expand` produces additive terms, and `split_term` writes each
   as \(C\,x^{\rho}\,K(x)\), which fixes \(s = \rho + 1\).
4. **Kernel dispatch.** `dispatch_kernel` first tries the base recognizers on
   \(K\) as it stands. `rec_trig` accepts `Cos`/`Sin` of a *linear* argument
   \(\lambda x\) with no constant phase. If no recognizer matches,
   `single_distinct_x_exponent` checks whether \(x\) occurs in \(K\) only as
   \(x^k\) for one constant \(k\). If so, it replaces \(x^k \to x\), retries
   the recognizers at \(\sigma = s/k\), and multiplies by
   \(1/|k|\). `Abs` is needed for negative \(k\), where \(y = x^k\) reverses
   the limits.
5. **Strip.** `rec_trig` returns the strip \(\lambda > 0 \wedge \sigma > 0
   \text{ (or } {-1}) \wedge \sigma < 1\). `discharge_strip` reduces it under
   the `Assumptions`, conjunct by conjunct with `Refine`. A proved strip gives
   a bare value, a refuted one declines, and an open one becomes a
   `ConditionalExpression`.
6. **Finiteness.** `mellin_term` evaluates the transform under the
   arithmetic-warning mute, takes a limit if the value has a removable
   singularity, and declines a non-finite value.

---

## 3. The strip in action

```mathematica
In[3]:= Integrate[Cos[b x^n], {x, 0, Infinity}, Method -> "OscillatoryPower"]
Out[3]= ConditionalExpression[(Pi Csc[Pi/(2 n)])/(2 b^(1/n) Abs[n] Gamma[1 - 1/n]), b > 0 && 1/n > 0 && 1/n < 1]

In[4]:= Integrate[x^(s - 1) Sin[x^2], {x, 0, Infinity}, Method -> "OscillatoryPower"]
Out[4]= ConditionalExpression[(Pi Sec[1/4 Pi s])/(4 Gamma[1 - 1/2 s]), -2 < s < 2]

In[5]:= Integrate[x^(s - 1) Cos[x^3], {x, 0, Infinity}, Method -> "OscillatoryPower"]
Out[5]= ConditionalExpression[(Pi Csc[1/6 Pi s])/(6 Gamma[1 - 1/3 s]), 0 < s < 3]
```

`In[3]` keeps \(1/|n|\) because the sign of \(n\) is not known, and its strip
\(0 < 1/n < 1\) is exactly \(n > 1\). In `In[4]` the strip is the sine strip
\(-1 < s/2 < 1\), and in `In[5]` it is the cosine strip \(0 < s/3 < 1\).

---

## 4. Worked examples

### 4.1 Classical Fresnel and higher degrees

```mathematica
In[6]:= Integrate[Sin[x^2], {x, 0, Infinity}, Method -> "OscillatoryPower"]
Out[6]= Sqrt[Pi]/(2 Sqrt[2])

In[7]:= Integrate[Cos[2 x^2], {x, 0, Infinity}, Method -> "OscillatoryPower"]
Out[7]= 1/4 Sqrt[Pi]

In[8]:= Integrate[Sin[x^(3/2)], {x, 0, Infinity}, Method -> "OscillatoryPower"]
Out[8]= (2 Pi)/(3 Gamma[1/3])

In[9]:= Integrate[x Sin[x^3], {x, 0, Infinity}, Method -> "OscillatoryPower"]
Out[9]= Pi/(3 Gamma[1/3])
```

`In[8]` has a non-integer degree \(n = 3/2\). `In[9]` has \(s = 2\),
\(\sigma = 2/3\), and the value is \(\tfrac13\Gamma(\tfrac23)\sin\tfrac{\pi}{3}\)
in reflection form.

### 4.2 Negative \(s\): only the sine strip allows it

```mathematica
In[10]:= Integrate[Sin[x^4]/x^2, {x, 0, Infinity}, Method -> "OscillatoryPower"]
Out[10]= (Pi Sec[1/8 Pi])/(8 Gamma[5/4])

In[11]:= N[Pi Sec[Pi/8]/(8 Gamma[5/4])]
Out[11]= 0.468947

In[12]:= NIntegrate[Sin[x^4]/x^2, {x, 0, Infinity}]
Out[12]= 0.468947
```

Here \(s = -1\) and \(\sigma = -1/4\), inside \((-1, 1)\). The same exponent
on a cosine would fail the left edge.

### 4.3 The \(\sigma = 0\) point and negative degrees

```mathematica
In[13]:= Integrate[Sin[x^2]/x, {x, 0, Infinity}, Method -> "OscillatoryPower"]
Out[13]= 1/4 Pi

In[14]:= Integrate[Sin[Sqrt[x]]/x, {x, 0, Infinity}, Method -> "OscillatoryPower"]
Out[14]= Pi

In[15]:= Integrate[Sin[1/x]/x, {x, 0, Infinity}, Method -> "OscillatoryPower"]
Out[15]= 1/2 Pi

In[16]:= Integrate[Sin[1/x^2], {x, 0, Infinity}, Method -> "OscillatoryPower"]
Out[16]= Sqrt[Pi]/Sqrt[2]
```

`In[13]`–`In[15]` are Dirichlet's \(\pi/2\) scaled by \(1/|k|\) for
\(k = 2, \tfrac12, -1\). `In[16]` has \(k = -2\), \(s = 1\),
\(\sigma = -\tfrac12\): the oscillation is now near the origin, and the decay
\(\sin(1/x^2) \sim x^{-2}\) at infinity is what makes it converge.

### 4.4 Powers of the oscillatory kernel

The monomial substitution composes with the engine's trigonometric-power
kernel `rec_trigpow`:

```mathematica
In[17]:= Integrate[Sin[x^2]^2/x^2, {x, 0, Infinity}, Method -> "OscillatoryPower"]
Out[17]= 1/2 Sqrt[Pi]

In[18]:= Integrate[Sin[x^3]^3/x^7, {x, 0, Infinity}, Method -> "OscillatoryPower"]
Out[18]= 1/8 Pi
```

`In[18]` becomes \(\tfrac13\int_0^\infty \sin^3 y/y^3\,dy = \tfrac13\cdot\tfrac{3\pi}{8}\)
under \(y = x^3\).

### 4.5 Declines

```mathematica
In[19]:= Integrate[Cos[Sqrt[x]], {x, 0, Infinity}, Method -> "OscillatoryPower"]
Out[19]= Integrate[Cos[Sqrt[x]], {x, 0, Infinity}, Method -> "OscillatoryPower"]

In[20]:= Integrate[Cos[x^2]/x, {x, 0, Infinity}, Method -> "OscillatoryPower"]
Out[20]= Integrate[Cos[x^2]/x, {x, 0, Infinity}, Method -> "OscillatoryPower"]

In[21]:= Integrate[Cos[b x^2], {x, 0, Infinity}, Method -> "OscillatoryPower", Assumptions -> b < 0]
Out[21]= Integrate[Cos[b x^2], {x, 0, Infinity}, Method -> "OscillatoryPower", Assumptions -> b < 0]

In[22]:= Integrate[Cos[x^2 + 1], {x, 0, Infinity}, Method -> "OscillatoryPower"]
Out[22]= Integrate[Cos[1 + x^2], {x, 0, Infinity}, Method -> "OscillatoryPower"]

In[23]:= Integrate[Exp[-x^2] Cos[x^2], {x, 0, Infinity}, Method -> "OscillatoryPower"]
Out[23]= Integrate[Cos[x^2]/E^x^2, {x, 0, Infinity}, Method -> "OscillatoryPower"]
```

- `In[19]`: \(\sigma = 2\), outside \((0,1)\). The integral diverges.
- `In[20]`: \(\sigma = 0\) is the boundary of the open cosine strip, and the
  integral diverges at \(0\).
- `In[21]`: the strip demands \(\lambda > 0\), and the assumption refutes it.
  Since \(\cos\) is even the value is the \(|b|\) one, but the method does not
  make that reflection.
- `In[22]`: `x^2 + 1` is not a pure monomial, so `rec_trig` rejects the
  constant phase.
- `In[23]`: two transcendental kernels form a Mellin convolution, which is out
  of scope (see [mellin.md](mellin.md), §8).

---

## 5. Interaction with neighbouring methods

**Mellin.** The two names select the same code:

```mathematica
In[24]:= Integrate[Cos[x^2], {x, 0, Infinity}, Method -> "OscillatoryPower"] === Integrate[Cos[x^2], {x, 0, Infinity}, Method -> "Mellin"]
Out[24]= True

In[25]:= Integrate[Exp[-x], {x, 0, Infinity}, Method -> "OscillatoryPower"]
Out[25]= 1
```

`In[25]` shows that `"OscillatoryPower"` does not restrict the engine to
oscillatory kernels. Every Mellin kernel answers under it.

**Residue.** Under `Automatic`, Residue runs before the Mellin engine.
`residue_family_mellin_power` closes \(x^{\mu-1}\{\cos,\sin,\exp\}(\kappa x^\nu)\)
by a sector (wedge) contour, so for a *numeric* Fresnel integrand the
`Automatic` answer usually comes from Residue, in the \(\Gamma\cdot\cos\) form
rather than the reflection form:

```mathematica
In[26]:= F1 = Integrate[Cos[x^3], {x, 0, Infinity}, Method -> "OscillatoryPower"]
Out[26]= Pi/(3 Gamma[2/3])

In[27]:= F2 = Integrate[Cos[x^3], {x, 0, Infinity}]
Out[27]= Gamma[1/3]/(2 Sqrt[3])

In[28]:= PossibleZeroQ[F1 - F2]
Out[28]= True
```

The residue family uses the narrower strip \(0 < \operatorname{Re}\sigma < 1\)
for both kernels. It declines the negative \(s\) of `In[29]`, the symbolic
family of `In[30]`, and powers of the kernel, and the Mellin engine picks those
up later in the same `Automatic` pass:

```mathematica
In[29]:= Integrate[Sin[x^4]/x^2, {x, 0, Infinity}, Method -> "Residue"]
Out[29]= Integrate[Sin[x^4]/x^2, {x, 0, Infinity}, Method -> "Residue"]

In[30]:= Integrate[Cos[b x^n], {x, 0, Infinity}, Method -> "Residue", Assumptions -> b > 0 && n > 1]
Out[30]= Integrate[Cos[b x^n], {x, 0, Infinity}, Method -> "Residue", Assumptions -> b > 0 && n > 1]

In[31]:= Integrate[Cos[b x^n], {x, 0, Infinity}, Assumptions -> b > 0 && n > 1]
Out[31]= (Pi Csc[Pi/(2 n)])/(2 b^(1/n) n Gamma[1 - 1/n])
```

**Symmetry.** \(\cos(x^2)\) is even, so on the whole line the Symmetry method
doubles the half-line value. The pinned method accepts only \([0,\infty)\):

```mathematica
In[32]:= Integrate[Cos[x^2], {x, -Infinity, Infinity}, Method -> "Symmetry"]
Out[32]= Sqrt[Pi]/Sqrt[2]

In[33]:= Integrate[Cos[x^2], {x, -Infinity, Infinity}, Method -> "OscillatoryPower"]
Out[33]= Integrate[Cos[x^2], {x, -Infinity, Infinity}, Method -> "OscillatoryPower"]
```

**Newton–Leibniz.** For \(n = 2\) the antiderivative is a Fresnel function,
and its limit at infinity is known, so the fundamental theorem also succeeds:

```mathematica
In[34]:= Integrate[Sin[x^2], {x, 0, Infinity}, Method -> "NewtonLeibniz"]
Out[34]= 1/2 Sqrt[1/2 Pi]
```

The Mellin route is needed for a general degree, a symbolic degree, and
integrands such as \((1-\cos x^2)/x^3\). The engine itself splits that one
into two divergent terms and declines it, but under `Automatic` a later stage
closes it:

```mathematica
In[35]:= Integrate[(1 - Cos[x^2])/x^3, {x, 0, Infinity}, Method -> "OscillatoryPower"]
Out[35]= Integrate[(1 - Cos[x^2])/x^3, {x, 0, Infinity}, Method -> "OscillatoryPower"]

In[36]:= Integrate[(1 - Cos[x^2])/x^3, {x, 0, Infinity}]
Out[36]= 1/4 Pi
```

---

## 6. Scope and how it fits the cascade

- **Pinning.** `Method -> "OscillatoryPower"` is a synonym, in effect, of
  `Method -> "Mellin"` (and of `"RamanujanMasterTheorem"`). All three call
  `integrate_ramanujan_try` once, skip Newton–Leibniz, and return the
  integral unevaluated on a decline. `` Integrate`OscillatoryPower `` is the
  builtin twin, and it accepts only `Assumptions`.
- **Cascade position.** This is a definite-integral method, so it has no label
  in the indefinite stage table. Under `Automatic` the Mellin engine runs
  after Residue, Symmetry and the Beta/TrigPower family, and before the
  integral-representation, Meijer-convolution and Roach stages, Newton–Leibniz
  and DiffUnderInt. A Fresnel integrand with numeric exponents is usually
  closed earlier by Residue's sector family.
- **Budgets.** None of its own. Each term costs a handful of `Simplify` and
  `Refine` calls, typically a few to 30 ms. The recursion of the
  integration-by-parts fallback is bounded by `g_mellin_ibp_depth`.
- **Declines.** Any range other than \([0,\infty)\), a kernel argument that is
  not a pure monomial \(b x^n\), a frequency not provably positive, an \(s/n\)
  outside the strip, a product of two transcendental kernels, and a sum whose
  terms diverge separately.

!!! note "Complex frequency"
    The Gaussian recognizer `rec_gauss` also reads `Exp[I x^2]`, with
    \(c = i\). The value it returns, \((1+i)\sqrt{\pi}/(2\sqrt2)\), is
    Fresnel's. But its decay condition \(-c > 0\) was written for
    \(\operatorname{Re} c < 0\), and here it becomes the meaningless `-I > 0`,
    carried as a `ConditionalExpression`. Use the real `Cos`/`Sin` forms for the
    oscillatory family.

!!! note "Pinning on an indefinite integral"
    Like the other definite-only methods, `METHOD_OSC_POWER` falls through, in
    the indefinite dispatch switch, to `try_roach_indefinite`. So
    `Integrate[f, x, Method -> "OscillatoryPower"]` runs the indefinite
    Meijer-G method.

---

Next: **[Integration by Mellin transforms](mellin.md)** · [All integration methods](index.md)

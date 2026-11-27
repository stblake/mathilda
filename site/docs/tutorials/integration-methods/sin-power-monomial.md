# Sine-power integrals: the SinPowerMonomial method

`Method -> "SinPowerMonomial"` evaluates the half-line integrals

\[
I(k, m; r) \;=\; \int_0^\infty \frac{\sin^k(r x)}{x^m}\,dx,
\qquad k, m \in \mathbb{Z}_{\ge 1},
\]

the **ssp family** in Wang's 1971 classification of definite integrals. The
entry point is `integrate_sinpowmono_try` in
`src/calculus/integrate_ramanujan.c`, and the explicit builtin is
`` Integrate`SinPowerMonomial[f, {x, 0, Infinity}] ``.

```mathematica
In[1]:= Integrate[Sin[x]^3/x^3, {x, 0, Infinity}, Method -> "SinPowerMonomial"]
Out[1]= 3/8 Pi

In[2]:= Integrate[Sin[x]^5/x^5, {x, 0, Infinity}, Method -> "SinPowerMonomial"]
Out[2]= 115/384 Pi
```

The antiderivatives are sine and cosine integrals, which are non-elementary.
For `In[1]`, Mathilda writes the antiderivative with incomplete Gamma
functions, and its limits at \(0\) and \(\infty\) are a \(0\cdot\infty\)
tangle. The definite value is still a rational multiple of \(\pi\). The method
gets it by sending every harmonic of \(\sin^k\) through the Mellin transform
of \(\cos\) or \(\sin\) at one point, so no antiderivative is needed.

---

## 1. The mathematical idea

### Linearising the power

The power-reduction formulas write \(\sin^k\) as a finite Fourier sum. For odd
\(k\) the harmonics are all sines; for even \(k\) they are cosines plus a
constant mean:

\[
\sin^k y = \frac{1}{2^{k-1}} \sum_{0 \le j < k/2} (-1)^{\lfloor k/2\rfloor - j}
\binom{k}{j}\,
\begin{cases} \sin((k-2j)y) & k \text{ odd}\\ \cos((k-2j)y) & k \text{ even}\end{cases}
\;+\; \Big[\,k \text{ even}\Big]\,\frac{1}{2^k}\binom{k}{k/2}.
\]

### One Mellin transform per harmonic

For \(c > 0\) the Mellin transforms of the two kernels are

\[
\int_0^\infty x^{s-1}\cos(cx)\,dx = \Gamma(s)\cos\tfrac{\pi s}{2}\,c^{-s}
 = \frac{\pi\, c^{-s}}{2\sin(\pi s/2)\,\Gamma(1-s)},
\qquad
\int_0^\infty x^{s-1}\sin(cx)\,dx = \frac{\pi\, c^{-s}}{2\cos(\pi s/2)\,\Gamma(1-s)}.
\]

The right-hand sides are reflection forms of \(\Gamma(s)\cos\) and
\(\Gamma(s)\sin\). The ssp integrand is \(x^{s-1}\sin^k\) at \(s = 1 - m\).
That is a non-positive integer, where \(\Gamma(s)\) has a pole, so each
harmonic's transform is evaluated *outside* its own strip of convergence
(\(0<s<1\) for \(\cos\), \(-1<s<1\) for \(\sin\)). The sum as a whole is
the analytic continuation of the Mellin transform of \(\sin^k\) itself. When
the integral converges, that transform's strip (§5) contains \(s = 1 - m\), so
the continued value is the integral. In reflection form the
pole is absent: \(\Gamma(1-s) = (m-1)!\) is finite, and the trigonometric
denominators are \(\pm 1\) or \(0\).

### The closed form and the parity rule

Carry out the sum and the result is the classical evaluation

\[
\int_0^\infty \frac{\sin^k x}{x^m}\,dx
= \frac{(-1)^{(k-m)/2}\,\pi}{2^k\,(m-1)!}
  \sum_{0 \le j < k/2} (-1)^j \binom{k}{j} (k-2j)^{m-1},
\qquad k \equiv m \pmod 2,
\]

and \(I(k,m;r) = r^{m-1} I(k,m;1)\) for \(r > 0\). The parity condition is
forced by the reflection denominators. An odd \(k\) gives sine harmonics,
whose denominator \(\cos(\pi(1-m)/2)\) is non-zero only for odd \(m\). An even
\(k\) gives cosine harmonics, which need even \(m\). When the parities
differ, every term is infinite on its own, and the true value contains
logarithms (for example \(\int_0^\infty \sin^3 x/x^2\,dx = \tfrac34\log 3\)).

### Convergence

At \(0\) the integrand behaves like \(x^{k-m}\), so convergence needs
\(m \le k\). At \(\infty\) it needs \(m \ge 2\), or \(m = 1\) with a zero mean
(\(k\) odd). The constant mean of an even power is a *scaleless* term
\(x^{-m}\), whose Mellin transform is zero in the sense of analytic
continuation. The method drops it.

### References

1. P. S. Wang, *Evaluation of Definite Integrals by Symbolic Manipulation*,
   PhD thesis, MIT, 1971 (MAC TR-92), pp. 86–87. The ssp family.
2. D. Borwein, J. M. Borwein, "Some remarkable properties of sinc and related
   integrals," *The Ramanujan Journal* **5** (2001) 73–89.
3. R. G. Medhurst, J. H. Roberts, "Evaluation of the integral
   \(I_n(b)=\frac{2}{\pi}\int_0^\infty (\sin x/x)^n\cos(bx)\,dx\)," *Math.
   Comp.* **19** (1965) 113–117.
4. NIST *DLMF* §5.5 (reflection formula) and §1.14(iv) (Mellin transform),
   [dlmf.nist.gov](https://dlmf.nist.gov/).

---

## 2. Recognition: what the code checks

`integrate_sinpowmono_try` accepts the range `{x, 0, Infinity}` only and
walks the factors of a `Times`:

- an \(x\)-free factor goes into the constant \(C\);
- one `Sin[arg]` or `Sin[arg]^k` with `k` a positive integer literal;
- one `x^e` with `e` a negative integer literal (\(m = -e\));
- **anything else rejects**, including a second trigonometric factor, a `Cos`,
  or a symbolic power.

`linear_coeff` then requires `arg` to be exactly `r x` with \(r\) free of
\(x\) and no constant phase. The frequency's sign must be *proved*:

- for \(r > 0\), the formula applies as is;
- for \(r < 0\), the oddness of \(\sin\) gives \(I(r) = (-1)^k I(|r|)\), and
  the harmonic scaling gives \(F(|r|) = (-1)^{m-1} F(r)\), so the code
  multiplies the formula by \((-1)^{k+m-1}\);
- an undecided sign declines.

## 3. The algorithm

1. **Linearise.** `Expand[TrigReduce[Sin[arg]^k]]`. `TrigReduce` returns a
   factored form such as \(\tfrac12(1-\cos 2x)\), and `Expand` splits it into
   harmonics.
2. **Transform each harmonic.** `sinpow_term` separates the coefficient from
   the kernel, reads the harmonic frequency \(c\), and builds the reflection
   bracket at \(s = 1-m\) times \(c^{-s}\). The constant term returns `0`, so
   it is dropped.
3. **Sum, sign, simplify.** The method multiplies the sum by \(C\) and the
   sign factor, and applies `FullSimplify` under the assumptions.
4. **Finiteness gate.** A value that is not finite, or that still contains
   \(x\), declines. This gate is the only divergence check the method has (see
   the note in §7).

```mathematica
In[3]:= Integrate[Sin[x]^4/x^2, {x, 0, Infinity}, Method -> "SinPowerMonomial"]
Out[3]= 1/4 Pi
```

Here \(\sin^4 x = \tfrac38 - \tfrac12\cos 2x + \tfrac18\cos 4x\). The mean
\(\tfrac38\) is dropped. At \(s = -1\) each cosine bracket is
\(\pi c/(2\sin(-\pi/2)\cdot 1!) = -\pi c/2\), so the value is
\(-\tfrac12(-\pi) + \tfrac18(-2\pi) = \pi/4\).

---

## 4. Worked examples

### 4.1 The basic table

```mathematica
In[4]:= Integrate[Sin[x]/x, {x, 0, Infinity}, Method -> "SinPowerMonomial"]
Out[4]= 1/2 Pi

In[5]:= Integrate[Sin[x]^4/x^4, {x, 0, Infinity}, Method -> "SinPowerMonomial"]
Out[5]= 1/3 Pi

In[6]:= Integrate[Sin[x]^5/x^3, {x, 0, Infinity}, Method -> "SinPowerMonomial"]
Out[6]= 5/32 Pi

In[7]:= Integrate[Sin[x]^7/x^3, {x, 0, Infinity}, Method -> "SinPowerMonomial"]
Out[7]= 7/64 Pi
```

A numerical check of `In[7]`:

```mathematica
In[8]:= N[7 Pi/64]
Out[8]= 0.343612

In[9]:= NIntegrate[Sin[x]^7/x^3, {x, 0, Infinity}]
Out[9]= 0.343612
```

### 4.2 Scaled and symbolic frequencies

```mathematica
In[10]:= Integrate[Sin[Pi x]^2/x^2, {x, 0, Infinity}, Method -> "SinPowerMonomial"]
Out[10]= 1/2 Pi^2

In[11]:= Integrate[Sin[x/2]^4/x^4, {x, 0, Infinity}, Method -> "SinPowerMonomial"]
Out[11]= 1/24 Pi

In[12]:= Integrate[Sin[a x]^3/x, {x, 0, Infinity}, Method -> "SinPowerMonomial", Assumptions -> a > 0]
Out[12]= 1/4 Pi

In[13]:= Integrate[Sin[a x]^2/x^2, {x, 0, Infinity}, Method -> "SinPowerMonomial", Assumptions -> a < 0]
Out[13]= -1/2 a Pi
```

`In[11]` is \(r^{m-1} I(4,4;1) = 2^{-3}\cdot\pi/3\). In `In[13]` the sign
factor is \((-1)^{2+2-1} = -1\), so the value is \(\pi|a|/2\), positive, as an
integral of a square must be. `In[12]` has \(m = 1\), so the frequency drops
out.

Without a sign for the frequency, the method declines rather than guess:

```mathematica
In[14]:= Integrate[Sin[a x]/x, {x, 0, Infinity}, Method -> "SinPowerMonomial"]
Out[14]= Integrate[Sin[a x]/x, {x, 0, Infinity}, Method -> "SinPowerMonomial"]
```

### 4.3 Divergence and the parity rule

```mathematica
In[15]:= Integrate[Sin[x]^2/x, {x, 0, Infinity}, Method -> "SinPowerMonomial"]
Out[15]= Integrate[Sin[x]^2/x, {x, 0, Infinity}, Method -> "SinPowerMonomial"]

In[16]:= Integrate[Sin[x]/x^2, {x, 0, Infinity}, Method -> "SinPowerMonomial"]
Out[16]= Integrate[Sin[x]/x^2, {x, 0, Infinity}, Method -> "SinPowerMonomial"]

In[17]:= Integrate[Sin[x]^3/x^2, {x, 0, Infinity}, Method -> "SinPowerMonomial"]
Out[17]= Integrate[Sin[x]^3/x^2, {x, 0, Infinity}, Method -> "SinPowerMonomial"]
```

- `In[15]` diverges at \(\infty\) (non-zero mean with \(m=1\)). The cosine
  bracket at \(s = 0\) contains \(1/\sin 0\), which the finiteness gate
  catches.
- `In[16]` diverges at \(0\), and its sine bracket at \(s=-1\) contains
  \(1/\cos(-\pi/2)\).
- `In[17]` converges, but \(k - m\) is odd: its value is logarithmic and
  lies outside the formula, so the method declines (see §5).

### 4.4 Out of scope

```mathematica
In[18]:= Integrate[Sin[x]^2 Cos[x]/x^2, {x, 0, Infinity}, Method -> "SinPowerMonomial"]
Out[18]= Integrate[(Cos[x] Sin[x]^2)/x^2, {x, 0, Infinity}, Method -> "SinPowerMonomial"]

In[19]:= Integrate[Sin[x]^k/x^k, {x, 0, Infinity}, Method -> "SinPowerMonomial"]
Out[19]= Integrate[Sin[x]^k/x^k, {x, 0, Infinity}, Method -> "SinPowerMonomial"]
```

The method reads one sine power and one integer power of \(x\), and the
exponents must be literals.

---

## 5. Interaction with neighbouring methods

**Mellin.** Under `Automatic`, SinPowerMonomial is not a separate stage. It is
a *pre-pass* inside `integrate_ramanujan_try` (the Mellin engine of
[mellin.md](mellin.md)), after the Frullani and Gaussian-difference pre-passes
and before the term-by-term Mellin loop. It has to run first. The constant
`TrigReduce` term and the individual harmonics straddle Gamma poles, so the
term loop, which expands and transforms one term at a time, would see
divergent pieces. Only the pinned method calls `integrate_sinpowmono_try`
directly.

The Mellin engine also has its own trigonometric-power kernel, `rec_trigpow`.
It linearises the power in the same way, at a *symbolic* \(s\), and attaches
the whole function's strip, with left edge \(-k\) and right edge \(0\) (even
\(k\)) or \(1\) (odd \(k\)):

```mathematica
In[20]:= Integrate[x^(s - 1) Sin[x]^3, {x, 0, Infinity}, Method -> "Mellin"]
Out[20]= ConditionalExpression[((-1 + 3^(1 + s)) Pi Sec[1/2 Pi s])/(8 3^s Gamma[1 - s]), -3 < s < 1]
```

When the closed form has a removable singularity at the evaluation point, the
term loop takes a limit in a fresh spectral variable, and that recovers the
logarithmic cases the pre-pass declines:

```mathematica
In[21]:= Integrate[Sin[x]^3/x^2, {x, 0, Infinity}, Method -> "Mellin"]
Out[21]= 3/4 Log[3]

In[22]:= Integrate[Sin[x]^4/x^3, {x, 0, Infinity}, Method -> "Mellin"]
Out[22]= Log[2]
```

On the cases they share, the two routes agree:

```mathematica
In[23]:= Integrate[Sin[x]^3/x^3, {x, 0, Infinity}, Method -> "SinPowerMonomial"] - Integrate[Sin[x]^3/x^3, {x, 0, Infinity}, Method -> "Mellin"]
Out[23]= 0
```

**Residue.** The Jordan-lemma family of [residue.md](residue.md) needs a
*rational* factor times a single \(\cos\), \(\sin\) or \(e^{i\cdot}\). It
closes \(\sin x/x\) but not a power of the sine:

```mathematica
In[24]:= Integrate[Sin[x]/x, {x, 0, Infinity}, Method -> "Residue"]
Out[24]= 1/2 Pi

In[25]:= Integrate[Sin[x]^3/x^3, {x, 0, Infinity}, Method -> "Residue"]
Out[25]= Integrate[Sin[x]^3/x^3, {x, 0, Infinity}, Method -> "Residue"]
```

**Symmetry.** \(\sin^k x/x^m\) is even when \(k \equiv m \pmod 2\), so on the
whole line the Symmetry method halves the range and hands the half-line
integral to the cascade. The pinned SinPowerMonomial method accepts only
\([0, \infty)\):

```mathematica
In[26]:= Integrate[Sin[x]^2/x^2, {x, -Infinity, Infinity}, Method -> "Symmetry"]
Out[26]= Pi

In[27]:= Integrate[Sin[x]^2/x^2, {x, -Infinity, Infinity}, Method -> "SinPowerMonomial"]
Out[27]= Integrate[Sin[x]^2/x^2, {x, -Infinity, Infinity}, Method -> "SinPowerMonomial"]
```

**Newton–Leibniz** cannot close the family. The antiderivative is a
combination of incomplete Gamma functions, which Mathilda finds, but its
endpoint limits do not resolve:

```mathematica
In[28]:= Integrate[Sin[x]^3/x^3, {x, 0, Infinity}, Method -> "NewtonLeibniz"]
Out[28]= Integrate[Sin[x]^3/x^3, {x, 0, Infinity}, Method -> "NewtonLeibniz"]
```

---

## 6. Scope and how it fits the cascade

- **Pinning.** `Method -> "SinPowerMonomial"` skips Newton–Leibniz and every
  table stage, and calls `integrate_sinpowmono_try` once, with no fallback.
  `` Integrate`SinPowerMonomial `` is the same function, and it accepts only
  `Assumptions`.
- **Cascade position.** This is a definite-integral method, so it has no label
  in the indefinite stage table. Under `Automatic` it runs as the third
  pre-pass of the Mellin engine, which sits after Residue, Symmetry, the
  Beta/TrigPower family and Kummer's log-Gamma series, and before the
  integral-representation, Meijer-convolution and Roach stages, Newton–Leibniz
  and DiffUnderInt. Residue and Symmetry decline these integrands, so on
  \([0,\infty)\) the pre-pass is usually what answers.
- **Budgets.** None of its own. The cost is one `TrigReduce`, one `Expand` and
  one `FullSimplify` of a short sum, a few milliseconds even for \(k = 8\).
- **Declines.** Any range other than \([0,\infty)\), a non-literal exponent, an
  extra factor, a non-linear or phase-shifted argument, a frequency of
  unproved sign, a parity mismatch (logarithmic value), and the divergent
  cases with a zero reflection denominator.

## 7. Known limits

!!! note "The finiteness gate does not detect every divergence"
    The method has no explicit check on the convergence condition
    \(m \le k\) at \(x = 0\). When \(m > k\) with \(k \equiv m \pmod 2\), the
    reflection brackets stay finite. The method then returns the analytic
    continuation of the Mellin transform at \(s = 1-m\), which is a finite
    value for an integral that diverges. Examples are \(\sin x/x^3\),
    \(\sin^2 x/x^4\) and \(\sin^3 x/x^5\). Because the pre-pass also runs
    inside the `"Mellin"` method and under `Automatic`, the same value appears
    there. The correct gate is the strip `rec_trigpow` already uses,
    \(1 - m > -k\). Until it is added, check \(m \le k\) before trusting a
    result in this family.

!!! note "Logarithmic values"
    The method never produces a logarithm. For \(k - m\) odd, pin `"Mellin"`
    (or use `Automatic`), whose limit step closes them, as in `In[21]`.

---

Next: **[Fresnel-type integrals: the OscillatoryPower method](oscillatory-power.md)** · [All integration methods](index.md)

# Integrating undefined functions

`Method -> "Undefined"` integrates expressions that contain **functions with no
definition**: \(f(x)\), \(g(x)\), their derivatives \(f'(x), f''(x), \dots\), and
logarithms of them. The integrand is treated as a rational function of those
unknown quantities, and the method looks for the total-derivative and
integration-by-parts structure that can be integrated without knowing what
\(f\) is.

```mathematica
In[1]:= Integrate[x f'[x] + f[x], x]
Out[1]= x f[x]

In[2]:= Integrate[(f[x] g'[x] - g[x] f'[x])/f[x]^2, x, Method -> "Undefined"]
Out[2]= g[x]/f[x]
```

Both are exact derivatives in disguise, \((x f)'\) and \((g/f)'\). No method
built for rational, algebraic or transcendental integrands can see that, because
the integrand contains a symbol, `f`, about which nothing is known. Such integrands
come up constantly as intermediate expressions: variation of parameters in
`DSolve`, an integrating factor applied to a general equation, or a user checking
an identity. Mathilda's method follows the "undefined functions" section of Kelly
Roach's 1992 integration notes (§1.7). It implements Roach's polynomial part as
a sequence of exact integration-by-parts steps, and it handles logarithms of
unknowns as further generators. It is stage **01** of the indefinite cascade,
the first stage tried, with a structural gate that costs nothing on ordinary
integrands.

---

## 1. The mathematical idea

### The differential field of an unknown function

Let \(f\) be **differentially transcendental** over \(\mathbb{C}(x)\), so it
satisfies no algebraic differential equation. Then

\[
K = \mathbb{C}(x)\bigl(f, f', f'', \dots\bigr)
\]

is a differential field in which \(f, f', f'', \dots\) are algebraically
independent, and \(D\) sends each one to the next. An integrand built from
undefined functions is an element of \(K\), with finitely many of the generators
\(\theta_k = f^{(k)}\) present.

### The key structural fact

Suppose \(F \in K\) has **order** \(m\), meaning \(f^{(m)}\) is the highest
derivative that occurs in it. By the chain rule,

\[
D F = \frac{\partial F}{\partial f^{(m)}}\, f^{(m+1)} + \bigl(\text{terms of order} \le m\bigr).
\]

So every derivative of order \(m+1\) is **linear** in its top generator
\(f^{(m+1)}\). Liouville's theorem says an elementary integral of an integrand in
\(K\) has the shape \(v_0 + \sum c_k \log v_k\) with \(v_k \in K\). The same
argument applies to \(D\log v_k = Dv_k/v_k\). It follows that:

> If \(I \in K\) has order \(n\) and an elementary integral over \(K\), then \(I\)
> is linear in \(f^{(n)}\): \(I = C\,f^{(n)} + R\), with \(C\) and \(R\) of
> order \(< n\). Moreover \(C = \partial F/\partial f^{(n-1)}\) for the
> antiderivative \(F\).

This is exactly the test the code applies.

### One reduction step

Write \(A = f^{(n)}\) for the top atom and \(B = f^{(n-1)}\) for its antiderivative
atom, so \(A = B'\). If \(I = C\,A + R\), let

\[
W = \int C \, dB
\]

be the antiderivative of \(C\) with respect to \(B\), with the other generators
and \(x\) held fixed. Then \(W' = C\,A + (\text{order} < n)\), and

\[
\int I\,dx \;=\; W \;-\; \int \bigl(W' - C\,A - R\bigr)\,dx .
\]

The new integrand \(W' - CA - R\) is free of \(A\), so its order is smaller. The
recursion therefore terminates. It either reaches \(0\) (an exact antiderivative)
or a residual that no step can lower. For a composite argument
\(A = f^{(n)}(g(x))\), \(dB/dx = A\,g'\), so the method integrates \(C/g'\) in
\(B\) instead.

Logarithms of unknowns, \(L = \log\eta\) with \(\eta\) containing \(f\), sit
*above* the derivative tower. They are reduced first, by the analogous step

\[
\int (C\,L + R)\,dx = G\,L - \int \bigl(G\,L' - R\bigr)\,dx,
\qquad G = \int C\,dx,\; L' = \eta'/\eta .
\]

### References

1. K. Roach, *Symbolic Integration* (course notes), 1992, §1.6 (logarithmic
   generators) and §1.7 (undefined functions).
2. J. F. Ritt, *Differential Algebra*, AMS Colloquium Publications 33, 1950
   (differentially transcendental extensions).
3. M. Rosenlicht, "Integration in finite terms", *Amer. Math. Monthly* 79 (1972)
   963–972 (Liouville's theorem in differential-field form).
4. M. Bronstein, *Symbolic Integration I: Transcendental Functions*, 2nd ed.,
   Springer, 2005, §5.5 (Liouville's theorem).

---

## 2. Recognising the generators

The implementation is `src/calculus/integrate_unknown.c`. `classify_atom`
accepts exactly two shapes:

- `f[g]`, which has **order 0**, and
- `Derivative[n][f][g]` with an integer \(n \ge 1\), which has **order \(n\)**.

In both, `f` must be a symbol with no builtin, no DownValues and no OwnValues
(`symbol_is_free`). The call must have **one** argument, and that argument must
depend on \(x\). So `f[x, y]` is not an atom, and once you define `f[x_] := x^2`
it stops being one too. `collect_atoms` treats atoms as opaque: it does not look
inside one. `map_complete_chains` then adds the whole chain below each atom
(for \(f''\) it adds \(f'\) and \(f\)), so that the antiderivative atom \(B\)
always has a ring symbol, even when it does not occur in the integrand.
`collect_log_gens` gathers every `Log[eta]` whose argument contains an atom.

The **gate** (`iu_integrate`) asks for at least one derivative atom of order
\(\ge 1\), or a logarithmic generator. Otherwise the method returns `NULL` at
once. This makes it free for ordinary integrands, and it explains why a bare
`f[x]` is left alone (§5).

---

## 3. The polynomial part: `try_byparts`

`iu_integrate_core` replaces each atom with a fresh symbol `Integrate`u$n`, so the
algebra happens in an ordinary polynomial ring. It then tries top atoms from the
highest order down. For each atom `try_byparts` does the following:

1. Splits \(I = C_1\,t_A + C_0\) with `Coefficient`, and checks linearity
   exactly: \(I - (C_1 t_A + C_0)\) must cancel to the literal `0` under
   `Expand`/`Together`/`Cancel`. If it does not, the atom is skipped.
2. Rejects a composite argument that itself contains an unknown
   (`f'[g[x]]`). Otherwise it forms \(C_1/g'\).
3. Computes \(W\) with the **full** `Integrate` in the ring symbol \(t_B\). Since
   \(t_B\) is an ordinary symbol, this lands in the rational integrator, which
   covers Roach's polynomial, fraction and logarithmic parts in one call:
   \(1/t_B \to \log t_B\), \(1/(1+t_B^2) \to \arctan t_B\), and so on.
4. Substitutes the atoms back, forms \(W' - C_1 A - C_0\) with the native `D`
   (which already differentiates undefined functions by the chain rule), and
   checks that it is free of \(A\).

```mathematica
In[3]:= Integrate[f'[x] f[x]^3, x, Method -> "Undefined"]
Out[3]= 1/4 f[x]^4

In[4]:= Integrate[f'[x]/f[x], x, Method -> "Undefined"]
Out[4]= Log[f[x]]

In[5]:= Integrate[f'[x]/(1 + f[x]^2), x, Method -> "Undefined"]
Out[5]= ArcTan[f[x]]

In[6]:= Integrate[f'[x]/Sqrt[1 - f[x]^2], x, Method -> "Undefined"]
Out[6]= ArcSin[f[x]]
```

In `In[2]`, the atom \(g'\) has coefficient \(C = 1/f\). Then \(W = g/f\), and
\(W' - g'/f + g f'/f^2 = 0\), so one step finishes the integral. Several unknowns,
higher orders and coefficients in \(x\) all work the same way:

```mathematica
In[7]:= Integrate[f'[x] g[x] + f[x] g'[x], x, Method -> "Undefined"]
Out[7]= f[x] g[x]

In[8]:= Integrate[f'[x] f''[x], x, Method -> "Undefined"]
Out[8]= 1/2 Derivative[1][f][x]^2

In[9]:= Integrate[f'[x]^2 + f[x] f''[x], x, Method -> "Undefined"]
Out[9]= f[x] Derivative[1][f][x]

In[10]:= Integrate[Sin[x] f'[x] + Cos[x] f[x], x, Method -> "Undefined"]
Out[10]= f[x] Sin[x]

In[11]:= Integrate[Exp[x] (f[x] + f'[x]), x, Method -> "Undefined"]
Out[11]= E^x f[x]
```

`In[9]` shows the linearity test at work. \(f'^2\) is not linear in \(f'\), but
the top atom is \(f''\), and the integrand *is* linear in \(f''\), with
\(C = f\). With a composite argument, the chain factor \(g'\) is divided out:

```mathematica
In[12]:= Integrate[2 x f'[x^2], x, Method -> "Undefined"]
Out[12]= f[x^2]
```

---

## 4. Logarithmic generators: `try_byparts_log`

A `Log[eta]` over an unknown is reduced before the derivative tower. The
coefficient \(G = \int C\,dx\) must close, and it may itself close by recursion
into this method. When the residual integrand is a constant multiple \(k\) of
the original, `finish_byparts` solves the equation
\(\int I = b - k\int I\) for \(\int I = b/(1+k)\), provided \(1 + k \ne 0\).
`In[13]` is the case \(k = 1\): \(G = \log f\), and the residual is \(I\) again.

```mathematica
In[13]:= Integrate[Log[f[x]] f'[x]/f[x], x, Method -> "Undefined"]
Out[13]= 1/2 Log[f[x]]^2

In[14]:= Integrate[Log[f[x]] f'[x], x, Method -> "Undefined"]
Out[14]= -f[x] + f[x] Log[f[x]]

In[15]:= Integrate[f'[x]/(f[x] Log[f[x]]), x, Method -> "Undefined"]
Out[15]= Log[Log[f[x]]]
```

---

## 5. Worked examples, graded

**A total derivative with rational and trigonometric coefficients.**
Differentiate something and integrate it back:

```mathematica
In[16]:= Integrate[D[f[x] Sin[x]^2/(1 + f[x]^2), x], x, Method -> "Undefined"]
Out[16]= (f[x] Sin[x]^2)/(1 + f[x]^2)
```

**Verifying an answer.** The method has no differentiation check of its own. It
does not need one, because each step is an identity. A check is still cheap.
Here \(-\arctan(f/g)\) differs from the textbook \(\arctan(g/f)\) by a locally
constant \(\pm\pi/2\):

```mathematica
In[17]:= F2 = Integrate[(f[x] g'[x] - g[x] f'[x])/(f[x]^2 + g[x]^2), x, Method -> "Undefined"]
Out[17]= -ArcTan[f[x]/g[x]]

In[18]:= Simplify[D[F2, x] - (f[x] g'[x] - g[x] f'[x])/(f[x]^2 + g[x]^2)]
Out[18]= 0
```

**Partial answers: the residual form.** This is the method's characteristic
output. A by-parts step lowers the order, but the residual integrand may have no
closed form. The method then returns \(W - \int(\dots)\), leaving the rest as an
ordinary unevaluated `Integrate`. That is the correct answer: \(\int f\,dx\)
genuinely cannot be written without `Integrate`. `residual_integral` pulls out
constant factors but deliberately does **not** split sums. A sum such as
\(f'g' + fg''\) integrates as a whole, while its separate terms send
integration by parts into a cycle.

```mathematica
In[19]:= Integrate[x f'[x], x, Method -> "Undefined"]
Out[19]= x f[x] - Integrate[f[x], x]

In[20]:= Integrate[x^2 f''[x], x, Method -> "Undefined"]
Out[20]= -2 (x f[x] - Integrate[f[x], x]) + x^2 Derivative[1][f][x]

In[21]:= Integrate[Exp[x] f'[x], x, Method -> "Undefined"]
Out[21]= E^x f[x] - Integrate[E^x f[x], x]

In[22]:= Integrate[Log[x] f'[x], x, Method -> "Undefined"]
Out[22]= -Integrate[f[x]/x, x] + f[x] Log[x]
```

**Not elementary.** \(f'^2\) has order 1 and is not linear in \(f'\). By the
structural fact in §1 it therefore has no elementary integral over \(K\): the
decline is in fact a proof. Mathilda does not report it as a certificate, though.
There is no `Integrate::nonelem` here, and the integral simply stays
unevaluated:

```mathematica
In[23]:= Integrate[f'[x]^2, x, Method -> "Undefined"]
Out[23]= Integrate[Derivative[1][f][x]^2, x, Method -> "Undefined"]
```

**The cycle guard.** \(\int f'g'\,dx\) is also non-elementary, but it is linear
in \(f'\). The step \(f g' - \int f g''\) leads to \(f g' - (f g' - \int f' g')\),
which is the original integral again. `iu_integrate` keeps a stack (`iu_stack`,
depth up to 64) of the canonicalised integrands in flight and refuses a repeat,
comparing integrands modulo constant factors. The two steps then cancel, and an
answer that contains a constant multiple of its own input integral is a
decline, not a close. So the input comes back unevaluated, with its `Method`
option:

```mathematica
In[24]:= Integrate[f'[x] g'[x], x, Method -> "Undefined"]
Out[24]= Integrate[Derivative[1][f][x] Derivative[1][g][x], x, Method -> "Undefined"]
```

**Declines.** The method declines when there is no derivative atom, when the
function is not a one-argument atom, or when there is an unknown inside the
argument of another unknown:

```mathematica
In[25]:= Integrate[f[x], x, Method -> "Undefined"]
Out[25]= Integrate[f[x], x, Method -> "Undefined"]

In[26]:= Integrate[f[x, y], x, Method -> "Undefined"]
Out[26]= Integrate[f[x, y], x, Method -> "Undefined"]

In[27]:= Integrate[f'[g[x]] g'[x], x, Method -> "Undefined"]
Out[27]= Integrate[Derivative[1][f][g[x]] Derivative[1][g][x], x, Method -> "Undefined"]
```

---

## 6. Interaction with neighbouring methods

- **DerivativeDivides closes the nested case.** `f'[g[x]] g'[x]` is outside this
  method, because `try_byparts` defers an unknown inside an argument. The
  Automatic cascade still answers it at stage 12: the kernel \(g(x)\) gives the
  quotient \(f'(u)\), and the sub-integral \(\int f'(u)\,du\) comes back to this
  method in the variable \(u\).

```mathematica
In[28]:= Integrate[f'[g[x]] g'[x], x]
Out[28]= f[g[x]]
```

- **The rational integrator does the inner work.** Each \(W = \int C\,dB\) is a
  call to `Integrate` in a plain symbol, which the cascade sends to
  `BronsteinRational` (stage 02). The method itself contains no rational
  integration code.
- **Definite integrals.** The definite path does not run this method directly.
  It integrates indefinitely and applies Newton–Leibniz. When the integrand
  carries an undefined function (`def_has_undefined_function`), the
  improper-integral and parametric methods (residues, symmetry, Beta, Mellin,
  ...) are skipped under Automatic, because they churn for seconds and cannot
  close such an integrand.

```mathematica
In[29]:= Integrate[x f'[x] + f[x], {x, 0, 1}]
Out[29]= f[1]
```

- **A closed residual ends the cascade.** The cascade treats any non-`NULL`
  value as a close, and that includes `x f[x] - Integrate[f[x], x]`. The
  profile counts `In[24]`'s round trip as a close too. Nothing later in the
  cascade could do better on these integrands, but this is why a residual answer
  is never improved by another stage.

---

## 7. Scope and how it fits the cascade

**Pinning.** `Method -> "Undefined"` calls `try_undefined`, which is
`integrate_unknown_try`. The package entry point is
`Integrate`Undefined[f, x]`:

```mathematica
In[30]:= Integrate`Undefined[x f'[x] + f[x], x]
Out[30]= x f[x]
```

**Cascade slot.** The profile label is **`01 Undefined`**. It is the first
`IP_STAGE` in the Automatic switch, ahead of the UnitStep stage and
`BronsteinRational`. It has no time budget and no gate globals: `has_deriv_atom`
and `has_log_gen` are structural walks, and the recursion is bounded by the
order of the integrand and the 64-entry cycle stack.

**Correctness.** Every step is an exact integration-by-parts identity. There is
no sampling and no differentiate-back gate. The only zero test is the exact
linearity check (`canon`: `Expand`, `Together`, `Cancel` to the literal `0`).

**Known limits.**

- Atoms are single-argument applications of a free symbol. Multivariate
  unknowns (`f[x, y]`) and partial derivatives (`Derivative[1, 0][f]`) are not
  recognised.
- An unknown inside another unknown's argument is deferred (§6).
- Unknowns that occur non-rationally (`Sin[f[x]] f'[x]`, `Exp[f[x]] f'[x]`) are
  outside the polynomial part. The atom is `f'`, and the substitution leaves
  \(\sin t_B\) or \(e^{t_B}\) for the inner `Integrate`. That still often closes
  through the rational and transcendental stages, but the method's guarantees
  are stated only for integrands rational in the atoms and their logarithms.
- Non-elementarity is detected, but it is never reported as a certificate (§5).

---

Next: **[Definite integration by the Newton–Leibniz rule](newton-leibniz.md)** · [All integration methods](index.md)

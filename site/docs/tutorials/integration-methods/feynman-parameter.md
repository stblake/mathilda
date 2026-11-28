# Frullani logarithm integrals ("FeynmanParameter")

`Method -> "FeynmanParameter"` evaluates one family of definite integrals on
\([0,1]\): a combination of powers of \(x\) divided by \(\log x\),

\[
\int_0^1 \frac{\sum_i c_i\,x^{e_i}}{\log x}\,dx \;=\; \sum_i c_i\,\log(e_i+1),
\qquad \sum_i c_i = 0,\;\; e_i>-1 .
\]

```mathematica
In[1]:= Integrate[(x^a - 1)/Log[x], {x, 0, 1}, Method -> "FeynmanParameter", Assumptions -> a > -1]
Out[1]= Log[1 + a]

In[2]:= Integrate[(x^a - x^b)/Log[x], {x, 0, 1}, Method -> "FeynmanParameter", Assumptions -> a > -1 && b > -1]
Out[2]= Log[(1 + a)/(1 + b)]
```

`In[1]` is the integral Feynman made famous as the showcase for
"differentiating under the integral sign". Differentiate in \(a\) and the
\(\log x\) cancels: \(\partial_a\) of the integrand is \(x^a\), whose integral
is \(1/(a+1)\). Integrating back from \(a=0\), where the integrand vanishes,
gives \(\log(a+1)\). The antiderivative in \(x\) involves the logarithmic
integral, \(\operatorname{li}(x^{a+1})-\operatorname{li}(x)\), so the
elementary Newton–Leibniz search has nothing to find. This stage reads the
answer straight off the exponents.

!!! note "About the name"
    Despite the method name, the code does **not** implement Feynman
    *parametrisation*, the identity
    \(1/(AB)=\int_0^1du/(uA+(1-u)B)^2\) used to combine propagator
    denominators. The `METHOD_FEYNMAN_PARAM` enum is commented "parameter /
    Frullani-log (Sum c x^e)/Log[x] on [0,1]", and that is all
    `src/calculus/integrate_feynparam.c` (219 lines) does. "Feynman" here
    refers to Feynman's *trick*: the parameter differentiation that derives
    the identity. A product of two linear denominators pinned to this method
    comes back unevaluated (§5).

---

## 1. The mathematical idea

### Frullani's theorem

Substitute \(x=e^{-t}\), so that \(dx/\log x = e^{-t}\,dt/t\) and the interval
becomes \(t\in[0,\infty)\):

\[
\int_0^1 \frac{x^{a}-x^{b}}{\log x}\,dx
  \;=\; \int_0^\infty \frac{e^{-(b+1)t}-e^{-(a+1)t}}{t}\,dt .
\]

This is a **Frullani integral**. For \(f\) continuous on \([0,\infty)\) with a
finite limit \(f(\infty)\), and \(\alpha,\beta>0\),

\[
\int_0^\infty\frac{f(\alpha t)-f(\beta t)}{t}\,dt \;=\; \bigl(f(0)-f(\infty)\bigr)\log\frac{\beta}{\alpha}.
\]

With \(f=e^{-t}\), \(\alpha=b+1\) and \(\beta=a+1\), the value is
\(\log\frac{a+1}{b+1}\).

### Linear combinations

By linearity, any combination \(\sum_ic_ix^{e_i}\) whose coefficients sum to
zero can be written as a sum of differences \(x^{e_i}-x^{e_0}\). The integral is
then \(\sum_ic_i\log(e_i+1)\), and the \(\log(e_0+1)\) terms cancel because
\(\sum c_i=0\).

### Convergence conditions, exactly

- **At \(x=1\):** \(\log x\sim x-1\), and the numerator tends to
  \(\sum_i c_i\). The integrand is bounded near \(1\) if
  \(\sum_ic_i=0\). Otherwise it behaves like
  \(\bigl(\sum c_i\bigr)/(x-1)\), which is not integrable. That is why
  \(\int_0^1dx/\log x\) diverges.
- **At \(x=0\):** \(x^{e}/\log x\) is integrable if and only if \(e>-1\). At
  \(e=-1\), the \(1/\log x\) factor slows the divergence to
  \(\log\lvert\log x\rvert\) but does not stop it.

### References

1. G. Frullani, *Sopra gli integrali definiti*, Memorie della Società
   Italiana delle Scienze **20** (1828), 448–467.
2. A. M. Ostrowski, *On some generalizations of the Cauchy–Frullani integral*,
   Proc. Nat. Acad. Sci. USA **35** (1949), 612–616.
3. J. Arias de Reyna, *On the theorem of Frullani*, Proc. AMS **109** (1990),
   165–175.
4. R. P. Feynman, R. B. Leighton, *"Surely You're Joking, Mr. Feynman!"*,
   Norton, 1985 — the "different box of tools" anecdote about
   differentiating under the integral sign.
5. I. S. Gradshteyn, I. M. Ryzhik, *Table of Integrals, Series, and Products*,
   7th ed., §3.434, §4.267.

---

## 2. The algorithm, stage by stage

The whole method is `integrate_feynparam_try`.

### Stage 1: gates

The interval must be literally `{x, 0, 1}`, \(f\) must depend on \(x\), and
\(f\) must contain the subexpression `Log[x]` (`contains_log_x`). These checks
are cheap, so every other integrand declines in microseconds.

### Stage 2: cancel the logarithm

The routine forms \(g=\) `Expand[f * Log[x]]`. \(g\) must be free of
`Log[x]`, which means the logarithm appeared exactly once, in the denominator.
The expansion puts \(g\) in its monomial basis \(\sum c_i x^{e_i}\): a factored
numerator such as \((1-x)^2\), \(x(x-1)\) or \(c(x-1)\) is the same family as its
expansion, and a symbolic exponent or coefficient expands as well
(\(x^a(x^b-1)\to x^{a+b}-x^a\)).
So \((x-1)/\log^2x\) is out of scope:

```mathematica
In[3]:= Integrate[(x - 1)/Log[x]^2, {x, 0, 1}, Method -> "FeynmanParameter"]
Out[3]= Integrate[(-1 + x)/Log[x]^2, {x, 0, 1}, Method -> "FeynmanParameter"]
```

### Stage 3: read off each monomial

The expanded \(g\) is split into its top-level `Plus` summands. There may be at most 64. For
each summand \(s\), \(e_i\) is `Exponent[s, x]` and
\(c_i=\) `Simplify[s x^(-e_i)]`, and both must be free of \(x\). Then
\(e_i+1>0\) must be **proved** by `Refine` under the assumptions. The routine
accumulates \(\sum c_i\) and \(\sum c_i\log(e_i+1)\) as it goes.

```mathematica
In[4]:= Integrate[(x - 1)/Log[x], {x, 0, 1}, Method -> "FeynmanParameter"]
Out[4]= Log[2]

In[5]:= Integrate[(x^3 - x)/Log[x], {x, 0, 1}, Method -> "FeynmanParameter"]
Out[5]= Log[2]

In[6]:= Integrate[(Sqrt[x] - 1)/Log[x], {x, 0, 1}, Method -> "FeynmanParameter"]
Out[6]= Log[3/2]

In[7]:= Integrate[(x^2 - 2 x + 1)/Log[x], {x, 0, 1}, Method -> "FeynmanParameter"]
Out[7]= Log[3/4]

In[8]:= Integrate[(x^(p - 1) - x^(q - 1))/Log[x], {x, 0, 1}, Method -> "FeynmanParameter", Assumptions -> p > 0 && q > 0]
Out[8]= Log[p] - Log[q]
```

`In[7]` is \(\log3-2\log2+\log1\). The constant term counts as \(x^0\), with
coefficient \(1\) and \(\log(0+1)=0\).

### Stage 4: the coefficient-sum test

`Simplify[Σ c_i]` must be exactly `0`. This is the \(x=1\) convergence
condition, and it is the method's **divergence certificate**:

```mathematica
In[9]:= Integrate[1/Log[x], {x, 0, 1}, Method -> "FeynmanParameter"]
Out[9]= Integrate[1/Log[x], {x, 0, 1}, Method -> "FeynmanParameter"]

In[10]:= Integrate[(x^a - 1)/Log[x], {x, 0, 1}, Method -> "FeynmanParameter", Assumptions -> a < -1]
Out[10]= Integrate[(-1 + x^a)/Log[x], {x, 0, 1}, Method -> "FeynmanParameter", Assumptions -> a < -1]
```

`In[10]` fails the \(x=0\) gate instead: \(a+1>0\) is refuted. The integral
really does diverge there. As with every definite method, there is no
"not elementary" verdict, only a value or a decline.

### Stage 5: the numeric backstop

The value is simplified under the assumptions and must be free of \(x\) and
finite. Then the shared helper `integrate_sample_numeric_agrees`
(`src/calculus/integrate_sample.c`, also used by
[`SeriesExpansion`](series-expansion.md)) draws sample values of up to 8 free
parameters **from the assumption region**. It first tries a fixed table of
generic, distinct, non-integer rationals at several scales and both signs,
keeping each tuple for which the assumptions evaluate to `True`. When none is
admissible (`a > 30`, say), it asks `FindInstance` on the assumptions, as a
silent internal probe. At up to two such points, `N` of the value must match
`NIntegrate` of the instantiated integrand over \([0,1]\) to a relative
tolerance of \(10^{-3}\): at least one agreement and no disagreement. If no
sample verifies, the stage declines.

That check costs at most two `NIntegrate` calls. Because the samples come
from the region the proof used, a narrow region such as \(-1<a<1\) or
\(a>30\) still has points to verify against (§4).

---

## 3. Without assumptions

The \(e_i+1>0\) gate is a proof obligation, not a `ConditionalExpression`
generator. A symbolic exponent with no assumptions is therefore a decline, not
a conditional answer:

```mathematica
In[11]:= Integrate[(x^a - 1)/Log[x], {x, 0, 1}, Method -> "FeynmanParameter"]
Out[11]= Integrate[(-1 + x^a)/Log[x], {x, 0, 1}, Method -> "FeynmanParameter"]
```

---

## 4. Factored numerators and narrow regions

Because stage 2 expands \(g\) before stage 3 splits it, a factored numerator
is read in its monomial basis, and a constant factor rides along on every
coefficient:

```mathematica
In[12]:= Integrate[(1 - x)^2/Log[x], {x, 0, 1}, Method -> "FeynmanParameter"]
Out[12]= Log[3/4]

In[13]:= Integrate[x (x - 1)/Log[x], {x, 0, 1}, Method -> "FeynmanParameter"]
Out[13]= Log[3/2]

In[14]:= Integrate[c (x - 1)/Log[x], {x, 0, 1}, Method -> "FeynmanParameter"]
Out[14]= c Log[2]
```

`In[12]` is the factored form of `In[7]`, \(\log\frac34\). The backstop's
samples come from the assumption region, so a region far from the small
integers still verifies:

```mathematica
In[15]:= Integrate[(x^a - 1)/Log[x], {x, 0, 1}, Method -> "FeynmanParameter", Assumptions -> -1 < a < 1]
Out[15]= Log[1 + a]

In[16]:= Integrate[(x^a - 1)/Log[x], {x, 0, 1}, Method -> "FeynmanParameter", Assumptions -> a > 30]
Out[16]= Log[1 + a]
```

The value \(\log(1+a)\) is the same on both regions, as the proof of
stage 3 says it must be.

---

## 5. Interaction with neighbouring methods

Under `Automatic`, the definite dispatcher in `src/calculus/integrate.c` runs
this stage in the pre-Newton–Leibniz block. It comes after Beta stage 1 and
[`SeriesExpansion`](series-expansion.md), and before the remaining
[Beta](beta.md) stages. Neither of those earlier stages claims a
\(1/\log x\) weight: both require \(\log^k x\) with \(k\ge1\) in the numerator.
So for this family `Automatic` reaches this stage first. When it declines, two
later methods can still answer some integrands:

- **[`"DiffUnderInt"`](diffunderint.md)** differentiates with respect to a
  *present* parameter. It closes `In[15]`'s integrand, but has nothing to
  differentiate in a parameter-free one.
- **Newton–Leibniz** can find an antiderivative for a product numerator such
  as `In[13]`'s and take its limits, though this stage now closes it first.

```mathematica
In[17]:= Integrate[(x^a - 1)/Log[x], {x, 0, 1}, Method -> "DiffUnderInt", Assumptions -> -1 < a < 1]
Out[17]= Log[1 + a]

In[18]:= Integrate[(x - 1)/Log[x], {x, 0, 1}, Method -> "DiffUnderInt"]
Out[18]= Integrate[(-1 + x)/Log[x], {x, 0, 1}, Method -> "DiffUnderInt"]

In[19]:= Integrate[x (x - 1)/Log[x], {x, 0, 1}]
Out[19]= Log[3/2]

In[20]:= Integrate[(1 - x)^2/Log[x], {x, 0, 1}]
Out[20]= Log[3/4]
```

`In[19]` and `In[20]` both close in this stage under `Automatic`, since it
expands the numerator itself.

The Feynman-parametrisation identity, by contrast, is not implemented anywhere
under this name:

```mathematica
In[21]:= Integrate[1/((x + a) (x + b)), {x, 0, Infinity}, Method -> "FeynmanParameter", Assumptions -> a > 0 && b > 0]
Out[21]= Integrate[1/((a + x) (b + x)), {x, 0, Infinity}, Method -> "FeynmanParameter", Assumptions -> a > 0 && b > 0]
```

---

## 6. Scope and how it fits the cascade

- **Pinning.** `Method -> "FeynmanParameter"` (no synonym) maps to
  `METHOD_FEYNMAN_PARAM`. The explicit entry point is
  `` Integrate`FeynmanParameter[f, {x, 0, 1}] ``, which accepts only
  `Assumptions`:

```mathematica
In[22]:= Integrate`FeynmanParameter[(x^a - 1)/Log[x], {x, 0, 1}, Assumptions -> a > -1]
Out[22]= Log[1 + a]
```

- **Pinned behaviour.** No Newton–Leibniz or `DiffUnderInt` fallback, so a
  decline returns the input unevaluated, without a message. On the indefinite
  form the name is in the dispatcher's definite-only `break` group, and the
  input stays unevaluated.
- **Cascade label.** None: it is a definite-integral stage. The stage table in
  `integrate.c` (`08b` … `18`) numbers only the indefinite cascade.
- **Budgets and caps.** There is no time budget. The caps are at most 64
  summands and 8 free parameters, at most two region-drawn samples, and a
  \(10^{-3}\) relative tolerance against `NIntegrate`. The cost is a few `Simplify` and
  `Refine` calls, plus at most two `NIntegrate` calls.
- **Skipped under `Automatic` when** the integrand contains an undefined
  function of \(x\). A pinned method still runs.
- **Declines:** any other interval; no `Log[x]`; a `Log[x]` that does not
  cancel to the first power; a summand of the expanded \(g\) that is not a
  monomial \(c\,x^e\); an unproved \(e_i>-1\); \(\sum c_i\ne0\); and a backstop that
  cannot run or does not match.

---

Next: **[Integral representations](integral-representation.md)** · [All integration methods](index.md)

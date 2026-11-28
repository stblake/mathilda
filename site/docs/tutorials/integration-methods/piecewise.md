# Definite integrals of piecewise integrands

`Method -> "Piecewise"` evaluates definite integrals whose integrand **switches
formula** inside the interval: `Abs`, `Sign`, `Ramp`, `HeavisideTheta`,
`UnitStep`, `Min`, `Max`, `Piecewise`, `Boole`, the integer-step heads
`Floor`, `Ceiling`, `IntegerPart`, `FractionalPart` and `Round`, and the
box family `UnitBox`, `HeavisidePi`, `UnitTriangle`, `HeavisideLambda` and
`Clip` (rewritten first into steps, `Ramp`, `Abs`, `Min` and `Max`). It splits the
interval at the points where a branch changes, works out which branch is active
on each piece, integrates each smooth piece with the ordinary cascade, and adds
the results.

```mathematica
In[1]:= Integrate[Abs[x^2 - 1], {x, -2, 2}]
Out[1]= 4

In[2]:= Integrate[Min[x, a], {x, 0, 2 a}, Assumptions -> a > 0, Method -> "Piecewise"]
Out[2]= 3/2 a^2
```

The integrands have no single antiderivative formula. `Integrate[Abs[x - 1], x]`
stays unevaluated (§8), so Newton–Leibniz, which needs an antiderivative that is
continuous on the whole interval, cannot start. The residue, Mellin and
symmetry methods all assume one analytic formula. This method supplies what
they lack: it decides *where* the formula changes and *which* formula holds on
each side. With symbolic parameters, both questions are proved under the
`Assumptions` with `Refine`. The method never guesses, so an undecidable
question leaves the integral unevaluated.

---

## 1. The mathematical idea

### Additivity over a partition

Let \(f\) be integrable on \([a, b]\), and let
\(a = c_0 < c_1 < \dots < c_{n+1} = b\) be a partition such that on each open
piece \((c_i, c_{i+1})\), \(f\) agrees with a function \(f_i\) that is continuous
on the closed piece. Then

\[
\int_a^b f(x)\,dx = \sum_{i=0}^{n} \int_{c_i}^{c_{i+1}} f_i(x)\,dx .
\]

The values of \(f\) at the finitely many \(c_i\) do not matter, because they
form a set of measure zero. This is why `UnitStep[0]` and `Sign[0]` play no role,
and why `Piecewise` conditions with `<` and `<=` integrate alike. For an
infinite end or an unbounded piece, each term must converge on its own as an
improper integral.

### Why one test point per piece suffices

On a piece that contains no zero of a continuous function \(g\), the
intermediate value theorem says that \(g\) has constant sign. So \(\lvert g\rvert\) is
either \(g\) or \(-g\) on the whole piece, and the sign can be read at **one**
interior point. The same holds for \(\operatorname{sign} g\), for the steps
\(\theta(g)\), and for \(\min(u, v)\) and \(\max(u, v)\) through the sign of
\(u - v\). For \(\lfloor g\rfloor\) with \(g\) monotone, the constant value is
the floor at the test point. The argument only works if **every** zero is a
partition point. One missed zero and the method would integrate the wrong
branch across it. That is why an incomplete breakpoint set is the method's most
important decline (§3).

### Periodic integrands on a half-line

If \(P(x + T) = P(x)\) and \(\operatorname{Re}\lambda < 0\), then
\(e^{\lambda x}P(x)\) on \([a, a + kT + T]\) is \(e^{\lambda kT}\) times its value
on the first period. Summing the geometric series gives

\[
\int_a^\infty e^{\lambda x}P(x)\,dx = \frac{1}{1 - e^{\lambda T}}
\int_a^{a+T} e^{\lambda x}P(x)\,dx .
\]

This needs only the finitely many breakpoints inside one period. It is how the
method handles \(\lvert\sin x\rvert e^{-x}\), whose breakpoints \(k\pi\) are
infinitely many.

### References

1. W. Rudin, *Principles of Mathematical Analysis*, 3rd ed., McGraw-Hill, 1976,
   Thm. 6.12 (additivity) and Thm. 6.10 (finitely many discontinuities).
2. I. S. Gradshteyn, I. M. Ryzhik, *Table of Integrals, Series, and Products*,
   7th ed., Academic Press, 2007. Its damped periodic-integrand entries are the
   source of the regression that motivated the incomplete-set guard (§3).
3. D. J. Jeffrey, "Integration to obtain expressions valid on domains of
   maximum extent", *Proc. ISSAC '93*, ACM, 1993, 34–41 (why antiderivatives
   with jumps break Newton–Leibniz).
4. D. J. Jeffrey, A. D. Rich, "The evaluation of trigonometric integrals
   avoiding spurious discontinuities", *ACM TOMS* 20 (1994) 124–135.

---

## 2. What it recognises

The implementation is `src/calculus/integrate_piecewise.c`, entry
`integrate_piecewise_try(f, x, a, b, assumptions)`. Two rewrites come before the
gate:

- **`Boole[c] → Piecewise[{{1, c}}, 0]`** (`boole_to_piecewise`), so a condition
  inside `Boole` gives its boundary points like any `Piecewise` condition.
- **Perfect-square radicals → `Abs`** (`normalize_radicals`). Each fractional
  power of an \(x\)-dependent radicand is simplified with `Element[x, Reals]`
  added to the assumptions. The node is replaced only when the result actually
  contains `Abs`, so \(\sqrt{1-\cos 2x}\) becomes \(\sqrt2\,\lvert\sin x\rvert\), while
  \(\sqrt{a^2-x^2}\) is left alone.

The gate `has_branch_head` then asks for one of `Abs`, `Sign`, `Ramp`,
`HeavisideTheta`, `UnitStep`, `Min`, `Max`, `Piecewise` or a step head that
depends on \(x\). Anything else is declined at once, which makes the method free
for ordinary integrands.

---

## 3. Collecting breakpoints

`collect_breakpoints` walks the integrand. The table shows what each head
contributes:

| Head | Breakpoints | Code |
|---|---|---|
| `Abs`, `Sign`, `Ramp`, `HeavisideTheta`, `UnitStep` of \(g\) | real roots of \(g = 0\) | `solve_roots` |
| `Min`/`Max` of \(u_1, \dots, u_k\) | real roots of \(u_i = u_j\), every pair | `solve_roots` |
| `Piecewise` clauses | boundaries of each condition, through `And`/`Or`/`Not`, chained `Less`, `Inequality` | `collect_condition_boundaries` |
| `Floor`, `Ceiling`, `IntegerPart`, `FractionalPart`, `Round` of linear \(c_1x + c_0\) | \(x = (k - c_0)/c_1\) for each integer \(k\) in range (\(k + \tfrac12\) for `Round`) | `step_breakpoints` |

`solve_roots` calls `Quiet[Solve[g == 0, x]]`. A root that contains `Complex` is
discarded, since it is not real. A periodic `ConditionalExpression` family such
as `2 Pi C[1]` is expanded by `enum_periodic_root` into its members strictly
inside \((a, b)\). That works for numeric ends, and also for symbolic ends that
are a whole number of periods apart. For \(\lvert\sin ax\rvert\) on
\([0, 2\pi/a]\), the ratios \((a - \text{base})/P\) are numbers, so the members
can still be placed.

```mathematica
In[3]:= Integrate[Max[x^2, x], {x, 0, 2}, Method -> "Piecewise"]
Out[3]= 17/6

In[4]:= Integrate[Max[x, 1 - x, 1/3], {x, 0, 1}, Method -> "Piecewise"]
Out[4]= 3/4

In[5]:= Integrate[Min[Sin[x], Cos[x]], {x, 0, Pi}, Method -> "Piecewise"]
Out[5]= 1 - Sqrt[2]

In[6]:= Integrate[Sign[Sin[x]], {x, 0, 3 Pi}, Method -> "Piecewise"]
Out[6]= Pi

In[7]:= Integrate[Abs[Sin[a x]], {x, 0, 2 Pi/a}, Assumptions -> a > 0, Method -> "Piecewise"]
Out[7]= 4/a
```

In `In[4]` the pairwise rule produces three candidate points: \(x = \tfrac12\)
from \(x = 1 - x\), \(x = \tfrac13\) from \(x = \tfrac13\), and
\(x = \tfrac23\) from \(1 - x = \tfrac13\). Some of these are not real switches;
the integrand is \(1-x\) on both sides of \(\tfrac13\), for example. An extra
point costs one more piece but never changes the value.

The step heads need a **linear** argument and a finite numeric interval, and
there can be at most `STEP_MAX_JUMPS` = 2048 jumps. On each piece the head is a
constant, and `FractionalPart[g]` becomes \(g - \lfloor g(m)\rfloor\):

```mathematica
In[8]:= Integrate[Floor[x]^2, {x, 0, 5}, Method -> "Piecewise"]
Out[8]= 30

In[9]:= Integrate[FractionalPart[3 x], {x, 0, 2}, Method -> "Piecewise"]
Out[9]= 1

In[10]:= Integrate[Round[x] x, {x, 0, 3}, Method -> "Piecewise"]
Out[10]= 73/8
```

`Piecewise` conditions, `Boole` and `Ramp` (which is \(g\,\theta(g)\)):

```mathematica
In[11]:= Integrate[Piecewise[{{x^2, x < 1}, {2 - x, x < 2}}, 0], {x, -1, 3}, Method -> "Piecewise"]
Out[11]= 7/6

In[12]:= Integrate[Piecewise[{{1, 0 <= x < 1}}], {x, -1, 2}, Method -> "Piecewise"]
Out[12]= 1

In[13]:= Integrate[Boole[x^2 < 2], {x, -3, 3}, Method -> "Piecewise"]
Out[13]= 2 Sqrt[2]

In[14]:= Integrate[Ramp[x - 1], {x, 0, 3}, Method -> "Piecewise"]
Out[14]= 2
```

!!! note "The incomplete flag"
    `BPSet.incomplete` is raised when a breakpoint cannot be placed. That
    happens when `Solve` does not answer, when a root still contains \(x\),
    when a periodic family meets an infinite or non-numeric range, or when a
    step head has a non-linear argument or too many jumps. With the flag up,
    the pieces are **not** branch-constant, and `integrate_piecewise_try`
    declines. The only exception is the periodic half-line rule (§6). The
    guard exists because of a real wrong answer: before it,
    `Integrate[Abs[Sin[x]] E^-x, {x, 0, Infinity}]` returned 1/2, which is
    the integral of `Sin[x] E^-x`.

---

## 4. Interior points, order and branch resolution

A candidate \(c\) is kept only when `Refine[a < c && c < b]` is proved
(`lt_bound`, with \(\pm\infty\) handled directly). The kept points are
insertion-sorted, and every comparison must be *proved* `Less`, `Less` the other
way, or `Equal`. An order that cannot be decided declines the whole integral.
Each piece \([p, q]\) gets a test point: \((p+q)/2\), or \(p + 1\) / \(q - 1\)
next to an infinite end, or \(0\) for the whole line. `resolve_at` then rewrites
the integrand to the branch that is active there:

- **`Abs`/`Sign`/`Ramp`/step of \(g\).** `Refine[g(m) > 0]` or `Refine[g(m) < 0]`
  must hold. `Abs` becomes \(\pm g\), `Ramp` becomes \(g\) or \(0\), and the others
  become constants.
- **`Min`/`Max`.** Every argument is compared at \(m\) (`cmp_at`). Any comparison
  that cannot be decided declines.
- **`Piecewise`.** Clauses are scanned in order. A condition must be proved
  `True` (that clause is taken) or proved `False` (move on). The default value
  is the fallback, and \(0\) when there is none.

Without assumptions, the position of a symbolic breakpoint is unknown. With
them, the method closes:

```mathematica
In[15]:= Integrate[Abs[x - a], {x, 0, 1}, Method -> "Piecewise"]
Out[15]= Integrate[Abs[-a + x], {x, 0, 1}, Method -> "Piecewise"]

In[16]:= Integrate[Abs[x - a], {x, 0, 1}, Assumptions -> 0 < a < 1, Method -> "Piecewise"]
Out[16]= 1/2 - a + a^2
```

With two symbolic roots, `0 < a < 1 && 0 < b < 1` places both inside the
interval but does not order them, so the sort declines. Saying `0 < a < b < 1`
settles the order:

```mathematica
In[17]:= Integrate[Abs[(x - a) (x - b)], {x, 0, 1}, Assumptions -> 0 < a < 1 && 0 < b < 1, Method -> "Piecewise"]
Out[17]= Integrate[Abs[(-a + x) (-b + x)], {x, 0, 1}, Assumptions -> 0 < a < 1 && 0 < b < 1, Method -> "Piecewise"]

In[18]:= P1 = Integrate[Abs[(x - a) (x - b)], {x, 0, 1}, Assumptions -> 0 < a < b < 1, Method -> "Piecewise"]
Out[18]= 1/6 (2 - 3 a - 2 a^3 - 3 b + 6 a b + 6 a^2 b - 6 a b^2 + 2 b^3)

In[19]:= {P1 /. {a -> 1/4, b -> 1/2}, NIntegrate[Abs[(x - 1/4) (x - 1/2)], {x, 0, 1}]}
Out[19]= {17/192, 0.0885417}
```

---

## 5. Integrating the pieces

`integrate_piece` calls the full `Integrate[piece, {x, p, q}, Assumptions -> as]`.
So each piece is a smooth definite integral, handled by whichever definite
method fits: Newton–Leibniz, Gamma/Beta, residues, and so on. The value must be
free of \(x\) and of `Integrate`, or the method declines. There is one
refinement. On a piece proved to lie in \(x \le 0\), the piece is reflected,
\(\int_p^q f(x)\,dx = \int_{-q}^{-p} f(-x)\,dx\). A resolved \(\lvert x\rvert^a\)
becomes \((-x)^a\), which the power rule would otherwise rewrite on the
principal branch as \(e^{i\pi a}x^a\), a complex number for a real integral.

```mathematica
In[20]:= Integrate[Sign[x] Abs[x]^a, {x, -1, 1}, Assumptions -> a > 0, Method -> "Piecewise"]
Out[20]= 0

In[21]:= Integrate[Abs[x]^a, {x, -1, 1}, Assumptions -> a > 0, Method -> "Piecewise"]
Out[21]= 2/(1 + a)

In[22]:= Integrate[Exp[-a Abs[x]], {x, -Infinity, Infinity}, Assumptions -> a > 0, Method -> "Piecewise"]
Out[22]= 2/a

In[23]:= Integrate[HeavisideTheta[x] Exp[-x^2], {x, -Infinity, Infinity}, Method -> "Piecewise"]
Out[23]= 1/2 Sqrt[Pi]
```

The pieces are added and `Quiet[Simplify[sum, as]]` tidies the result. A
breakpoint can be any algebraic number that `Solve` returns. For
\(\lvert x^5 - x - 1\rvert\) it is a `Root` object, and the value is an exact
algebraic number:

```mathematica
In[24]:= Integrate[x^2 Sign[x^2 - 2], {x, 0, 2}, Method -> "Piecewise"]
Out[24]= 4/3 (2 - Sqrt[2])

In[25]:= P2 = Integrate[Abs[x^5 - x - 1], {x, 0, 2}, Method -> "Piecewise"]
Out[25]= 20/3 + Root[-32 - 16 #1 + #1^5 &, 1] + Root[-1 - #1 + #1^5 &, 1]^2 - 1/3 Root[-1 - #1 + #1^5 &, 1]^6

In[26]:= {N[P2, 20], NIntegrate[Abs[x^5 - x - 1], {x, 0, 2}, WorkingPrecision -> 20]}
Out[26]= {9.5205723488789875565, 9.5205723488789875565}
```

A perfect-square radical goes through the `Abs` rewrite of §2:

```mathematica
In[27]:= Integrate[Sqrt[1 - Cos[2 x]], {x, 0, 2 Pi}, Method -> "Piecewise"]
Out[27]= 4 Sqrt[2]
```

---

## 6. Periodic integrands on a half-line

When the breakpoint set is incomplete only because a periodic family meets
\([a, \infty)\), `periodic_exponential_halfline` tries the geometric-series
identity of §1. It needs all of the following:

- a period \(T\) with `Refine[Abs[T] > 0]`;
- a rate \(\lambda\), collected from the exponential factors with exponents
  linear in \(x\), satisfying `Refine[Re[λ] < 0]`;
- a periodic remainder: `PossibleZeroQ` must confirm \(P(x+T) - P(x) = 0\) for
  \(P = f e^{-\lambda x}\);
- a one-period integral that closes, computed through the full `Integrate` on
  the finite \([a, a+T]\), where the breakpoints can be enumerated.

A parameter-free result containing `Complex` is passed through `ComplexExpand`,
and that form is kept only if it is the same number and no larger.

```mathematica
In[28]:= Integrate[Abs[Sin[x]] Exp[-x], {x, 0, Infinity}, Method -> "Piecewise"]
Out[28]= 1/2 + 1/(-1 + Cosh[Pi] + Sinh[Pi])

In[29]:= Integrate[Abs[Sin[a x]] Exp[-x], {x, 0, Infinity}, Assumptions -> a > 0, Method -> "Piecewise"]
Out[29]= (a (1 + E^(Pi/a)))/((1 + a^2) (-1 + E^(Pi/a)))
```

\(\cosh\pi + \sinh\pi = e^\pi\), so `In[28]` is
\(\tfrac12\coth\tfrac{\pi}{2}\), which is `In[29]` at \(a = 1\). Without the
exponential there is nothing to sum and the integral diverges. The method
declines, and the incomplete flag keeps it from integrating one branch over the
whole half-line:

```mathematica
In[30]:= Integrate[Abs[Sin[x]], {x, 0, Infinity}, Method -> "Piecewise"]
Out[30]= Integrate[Abs[Sin[x]], {x, 0, Infinity}, Method -> "Piecewise"]
```

On a finite interval the periodic family is simply enumerated, so the cost grows
with the number of pieces. Here there are 200 pieces, each integrated on its
own:

```mathematica
In[31]:= Integrate[Abs[Sin[x]], {x, 0, 100 Pi}, Method -> "Piecewise"]
Out[31]= 200
```

---

## 7. Edge cases, graded

Two of these close and two are left unevaluated deliberately. Each cause is
named, and none of the declines is a wrong answer.

```mathematica
In[32]:= Integrate[Abs[Abs[x] - 1], {x, -2, 2}, Method -> "Piecewise"]
Out[32]= 2

In[33]:= Integrate[Floor[x^2], {x, 0, 2}, Method -> "Piecewise"]
Out[33]= Integrate[Floor[x^2], {x, 0, 2}, Method -> "Piecewise"]

In[34]:= Integrate[Abs[x] Exp[x^3], {x, -1, 1}, Method -> "Piecewise"]
Out[34]= 1/3 ((1 - (-1)^(1/3)) Gamma[2/3] + (-1)^(1/3) Gamma[2/3, -1] - Gamma[2/3, 1])

In[35]:= Integrate[1/Abs[x], {x, -1, 1}, Method -> "Piecewise"]
Out[35]= Integrate[1/Abs[x], {x, -1, 1}, Method -> "Piecewise"]
```

- **`In[32]`** closes: the breakpoints of the outer `Abs` are the roots of
  \(\lvert x\rvert - 1 = 0\). `Solve` has no rule for an equation in `Abs`, so
  an argument that holds branch heads is solved piece by piece instead: its own
  breakpoints (here \(x=0\)) split the interval, on each piece every inner
  branch head is resolved to one smooth branch, that branch is solved, and only
  the roots inside its own piece are kept (\(x=\pm1\)). This recurses to any
  depth.
- **`In[33]`**: `Floor` of a non-linear argument. Its jumps are at
  \(\sqrt{k}\), but `step_breakpoints` handles linear arguments only.
- **`In[34]`** closes: the breakpoint is \(x=0\), and both pieces
  \(\int_0^1 x e^{x^3}dx\) and \(\int_{-1}^0 (-x) e^{x^3}dx\) close in incomplete
  gamma functions.
- **`In[35]`**: the pieces \(\int_0^1 dx/x\) diverge, so `integrate_piece`
  gets no finite value.

This method has no partial output. It returns a complete value or nothing, and
it never issues a "not elementary" verdict, because it does not integrate
anything itself.

---

## 8. Interaction with neighbouring methods

- **Newton–Leibniz cannot do these.** There is no indefinite integral of `Abs`
  with a general argument, so pinning Newton–Leibniz leaves the integral
  unevaluated. That is the gap this method fills:

```mathematica
In[36]:= Integrate[Abs[x - 1], {x, 0, 3}, Method -> "NewtonLeibniz"]
Out[36]= Integrate[Abs[-1 + x], {x, 0, 3}, Method -> "NewtonLeibniz"]

In[37]:= Integrate[Abs[x - 1], x]
Out[37]= Integrate[Abs[-1 + x], x]
```

- **The indefinite step stage is its sibling.** The same file provides
  `integrate_step_indefinite_try`, stage **01b UnitStep** of the indefinite
  cascade. For \(g(x)\,\theta(cx - d)\) with a linear argument, it returns the
  *continuous* antiderivative \((G(x) - G(x_0))\,\theta(\dots)\), and it sifts
  `DiracDelta`. It also rewrites `UnitBox` as a difference of steps, so `UnitBox`
  integrates under Automatic through Newton–Leibniz on that continuous
  antiderivative, and the pinned method reaches the same value through its own
  box-family rewrite:

```mathematica
In[38]:= Integrate[x UnitStep[x - 2], x]
Out[38]= (-2 + 1/2 x^2) UnitStep[-2 + x]

In[39]:= Integrate[UnitBox[x], {x, -1, 1}, Method -> "Piecewise"]
Out[39]= 1

In[40]:= Integrate[UnitBox[x], {x, -1, 1}]
Out[40]= 1
```

- **Order in the definite path** (the real-axis branch of the definite
  dispatcher in `src/calculus/integrate.c`):
  1. the empty interval \(a = b\);
  2. `integrate_dirac_try` (`DiracDelta` sifting);
  3. `integrate_logabs_quad_try`, a whole-line \(\log\lvert\text{affine}\rvert\)
     over a quadratic, which goes first because splitting at the `Abs` point
     would give two half-infinite pieces that grind;
  4. **this method**;
  5. then residues, symmetry, Beta, Mellin, ..., and Newton–Leibniz.

  Because it runs ahead of residue and FTC, a branch switch is never fed to a
  method that cannot model it.

---

## 9. Scope and how it fits the cascade

**Pinning.** `Integrate[f, {x, a, b}, Method -> "Piecewise"]` runs this mechanism
**alone**. When it declines, residues, symmetry, Newton–Leibniz and the others
are all skipped, and the integral stays unevaluated. The pieces themselves are
still integrated by the full Automatic definite cascade. The package entry point
is `Integrate`Piecewise[f, {x, a, b}]`, which also accepts `Assumptions -> as`:

```mathematica
In[41]:= Integrate`Piecewise[Abs[x - 1], {x, 0, 3}]
Out[41]= 5/2
```

On the indefinite form, `Method -> "Piecewise"` is meaningless, and the
integral is left unevaluated.

**Cascade slot.** This is a *definite-path* mechanism, so it has no label in the
indefinite stage table (`01 Undefined` … `18 ParallelMixedSpecial`). Under
Automatic it is the fourth step of the real-axis definite dispatcher (§8). The
gate is structural, so the cost on any integrand without a branch head is one
tree walk.

**Budgets.** The method has no budget of its own. The inner `Integrate` calls
inherit the cascade's `TimeConstraint` (default 3 s, `Infinity` to disable),
which is checked between stages rather than enforced as a hard stop. The
explicit limits are structural: `STEP_MAX_JUMPS` = 2048 integer-step jumps, and
at most \(10^5\) members of a periodic family on a finite range. Beyond those the
set is marked incomplete and the method declines.

**Correctness.** Every placement, order and branch choice is a `Refine` proof
under the assumptions. The periodicity test for §6 is `PossibleZeroQ`. The
pieces are only as correct as the definite cascade that integrates them.

**Known limits.**

- Breakpoints must come out of `Solve`, piece by piece for a nested branch head
  (`In[32]`), so an argument `Solve` cannot invert declines.
- Step heads need a linear argument.
- Symbolic breakpoints need assumptions strong enough to place and order them.
- An infinite periodic family is handled only when it is damped by an
  exponential.

---

Next: **[Integration by symmetry: odd and even integrands](symmetry.md)** · [All integration methods](index.md)

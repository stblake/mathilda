# The CRC integral table

`Method -> "CRCTable"` answers an indefinite integral by **looking it up** in a
transcription of the integral table of the *CRC Standard Mathematical Tables and
Formulae* (31st edition). The table is a file of rewrite rules,
`src/internal/CRCMathTablesIntegrals.m`. Each rule's left side is a pattern for
one integrand family and its right side is the book's antiderivative, a reduction
formula that calls the table again, or a corrected version of either.

```mathematica
In[1]:= Integrate[x^4/Sqrt[x^2 + 4], x, Method -> "CRCTable"]
Out[1]= 1/4 (x^3 Sqrt[4 + x^2] - 6 (x Sqrt[4 + x^2] - 4 Log[x + Sqrt[4 + x^2]]))

In[2]:= Integrate[ArcCsch[2 x], x, Method -> "CRCTable"]
Out[2]= x ArcCsch[2 x] + (Sqrt[1 + 1/(4 x^2)] x ArcSinh[2 x])/Sqrt[1 + 4 x^2]
```

The first answer comes from two steps of the reduction formula CRC 182, which
end at the table's elementary entry for \(1/\sqrt{x^2+a}\). The second is the table's entry for
\(\int \operatorname{arccsch}(ax)\,dx\), with a correction the book does not have.
The printed formula \(x\,\operatorname{arccsch}(ax) + \tfrac1a\operatorname{arcsinh}(ax)\)
is right only for \(ax > 0\). The factor
\(x\sqrt{1 + 1/(a^2x^2)}/\sqrt{1+a^2x^2}\) is \(\pm 1/a\) and is locally constant,
which makes the entry hold on both sides of 0.

A table is the oldest integration method. Before the Risch algorithm, it was the
only one a program had. It does not decide anything: a missing entry proves
nothing. What a table does well is return a compact, conventional answer for a
family it lists, with no search. In Mathilda's cascade the table sits after the
algorithmic stages that are cheap and complete (rational functions, the radical
substitutions, derivative-divides, the transcendental Risch decision procedure),
so it mostly catches trigonometric and radical integrands whose algorithmic answer
would be much larger, or whose branch behaviour the algorithms do not handle well.

---

## 1. The mathematical idea

### Antiderivatives, local and global

The table states identities \(F' = f\). The fundamental theorem of calculus makes
each identity checkable without trusting the source: differentiate \(F\) and
compare. That is the only correctness criterion an entry has, and it is how
Mathilda checks its entries (§5).

The subtle part is where \(F' = f\) holds. Classical tables print an antiderivative
valid on *one* interval, usually the one where the radicals are positive and the
principal branches agree. Take

\[
\int \sqrt{1 - \cos ax}\,dx .
\]

Since \(1 - \cos ax = 2\sin^2(ax/2)\), the integrand is
\(\sqrt2\,|\sin(ax/2)|\). The classical answer
\(-\tfrac{2\sqrt2}{a}\cos(ax/2)\) differentiates to \(\sqrt2\sin(ax/2)\). It
agrees with the integrand only where \(\sin(ax/2) \ge 0\), so it is wrong on half
the real line. An answer that is correct on every interval where the integrand is
continuous must carry the sign. Mathilda's entry keeps the integrand's radical:

\[
\int \sqrt{1 - \cos ax}\,dx = -\frac{2}{a}\cot\!\left(\frac{ax}{2}\right)\sqrt{1 - \cos ax},
\]

because \(\cot(ax/2)\sqrt{1-\cos ax} = \sqrt2\,\operatorname{sign}(\sin(ax/2))\cos(ax/2)\),
and the sign factor is locally constant between the zeros of the integrand. This
is Jeffrey's criterion of an antiderivative "valid on domains of maximum extent",
applied entry by entry.

### Reduction formulas

Most entries for powers are **reduction formulas**, which come from one
integration by parts. For example, CRC Formula 182 is

\[
\int \frac{x^m}{\sqrt{x^2 + a}}\,dx = \frac{x^{m-1}}{m}\sqrt{x^2 + a}
  - \frac{(m-1)\,a}{m}\int \frac{x^{m-2}}{\sqrt{x^2+a}}\,dx .
\]

Each step lowers \(m\) by 2. A recursive rule terminates only if the index moves
toward a base case that has its own entry. In the table each recursive rule
carries an integer guard on the index (`IntegerQ[m] && m > 1` above), and that
guard is what makes the recursion terminate.

### Where the table sits relative to Liouville's theorem

By Liouville's theorem an elementary antiderivative, if one exists, has the form
\(v_0 + \sum c_k \log v_k\) over the integrand's field. A table entry exhibits such
a form for a whole parametric family at once. It cannot show that no form exists,
so a decline from the table is never a non-elementarity certificate. Only the Risch
and Trager stages issue certificates.

### References

1. D. Zwillinger (ed.), *CRC Standard Mathematical Tables and Formulae*, 31st ed.,
   Chapman & Hall/CRC, 2003. The integral table, section 5.4.
2. D. J. Jeffrey, *Integration to obtain expressions valid on domains of maximum
   extent*, Proc. ISSAC 1993, 34–41.
3. D. J. Jeffrey, A. D. Rich, *The evaluation of trigonometric integrals avoiding
   spurious discontinuities*, ACM Trans. Math. Software **20** (1994), 124–135.
4. A. D. Rich, P. Scheibe, N. M. Abbasi, *Rule-based integration: an extensive
   system of symbolic integration rules*, J. Open Source Software **3** (2018),
   1073. A modern rule-based integrator built on the same idea.
5. M. Bronstein, *Symbolic Integration I: Transcendental Functions*, 2nd ed.,
   Springer, 2005, ch. 5 (Liouville's theorem), for what a table cannot decide.

---

## 2. The table: size, coverage and loading

The file has 2281 lines (114 KB) and holds **612 rules** on the internal head
`IntegrateTable`. They cite **433 distinct CRC formula numbers**, from the
elementary forms through Formula 581, and add a set of `427h`–`464h` entries. The
`h` entries are inverse-hyperbolic analogues of the inverse-trig Formulas 427–464.
Six blocks are marked "missing from CRC tables". These are the integer-power
reductions for \(\sec^n\), \(\csc^n\), \(\sinh^n\), \(\cosh^n\), \(\operatorname{sech}^n\) and
\(\operatorname{csch}^n\), which the book does not print.

| Family, by the head in a rule's left side | Rules |
|---|---|
| circular functions (`Sin`, `Cos`, `Tan`, `Cot`, `Sec`, `Csc`) | 186 |
| algebraic radicals (`Sqrt`, half-integer powers) | 144 |
| rational functions and powers of \(a + bx\), \(a + bx^2\), … | 108 |
| hyperbolic functions | 57 |
| inverse circular functions | 32 |
| inverse hyperbolic functions | 32 |
| logarithms | 27 |
| exponentials | 15 |
| Bessel \(J\), \(Y\), \(I\) | 10 |

(The rows are a classification of each rule's left side by its first matching
head, measured from the file. Of the 612 rules, 585 carry a `/;` condition and 167
call `IntegrateTable` again on their right side.)

**Loading.** The file is not read at startup. `crc_lazy_load` in
`src/calculus/integrate.c` resolves the path with `mathilda_resolve_internal`
(independent of the working directory) and runs it with `mathilda_run_file` on the
first call to the stage. The attempt is recorded only once the read finishes. A
read cut short by an abort is retried on the next call, and a complete read is
final. The file's last statement protects `IntegrateTable`, so a second read
would fail on every rule. The file ends with the public wrapper

```
Integrate`CRCTable[f_, x_] := IntegrateTable[f, x];
```

so `Integrate`CRCTable[f, x]` is the table with no C wrapper around it (§4).

---

## 3. Matching: patterns, conditions and dispatch

Each entry is an ordinary DownValue, so matching is Mathilda's pattern matcher
with nothing table-specific added. A typical entry:

```
IntegrateTable[1/((a_ + b_. x_) (c_ + d_. x_)), x_] /; FreeQ[{a, b, c, d}, x] :=
  With[{k = a d - b c, u = a + b x, v = c + d x}, 1/k Log[v/u]];
```

Three conventions run through the whole file.

**Linear coefficients, not squared ones.** A pattern constant written `c_^2`
never binds a number: the matcher does not take square roots. So the entries that
the book writes with \(a^2 \pm x^2\) bind the constant term linearly as `a_` and
recover \(\sqrt{a}\) on the right side. Formulas 43–51, 62, 66, 107 and 356 were
removed for exactly this reason, and every integrand they covered is reached by a
linear-coefficient form:

```mathematica
In[3]:= Integrate[1/(9 + x^2), x, Method -> "CRCTable"]
Out[3]= 1/3 ArcTan[1/3 x]

In[4]:= Integrate[1/(x^2 - 9), x, Method -> "CRCTable"]
Out[4]= -1/3 ArcCoth[1/3 x]
```

**Conditions are evaluated, not assumed.** A condition such as `a b > 0` must
evaluate to `True` with the bound values. A symbolic parameter with no sign
condition matches freely:

```mathematica
In[5]:= Integrate[1/(a + b x), x, Method -> "CRCTable"]
Out[5]= Log[a + b x]/b

In[6]:= Integrate[(a + b x)^n, x, Method -> "CRCTable"]
Out[6]= (a + b x)^(1 + n)/(b (1 + n))
```

When the entries for a family split on a sign (arctangent for \(a > 0\),
\(\operatorname{arccoth}\) for \(a < 0\)) and the parameter is symbolic, every
branch fails, and the table declines. The stage does not consult `Assumptions`,
so an assumption does not change this:

```mathematica
In[7]:= Integrate[1/(x^2 + a), x, Method -> "CRCTable"]
Out[7]= Integrate[1/(a + x^2), x, Method -> "CRCTable"]

In[8]:= Integrate[1/(x^2 + a), x, Method -> "CRCTable", Assumptions -> a > 0]
Out[8]= Integrate[1/(a + x^2), x, Method -> "CRCTable", Assumptions -> a > 0]
```

Where one formula is valid for both signs, the file uses the split
`Not[TrueQ[a < 0]]` / `TrueQ[a < 0]` instead of `a > 0` / `a < 0`, so a symbolic
parameter takes the first branch:

```mathematica
In[9]:= Integrate[Sqrt[x^2 + a], x, Method -> "CRCTable"]
Out[9]= 1/2 (x Sqrt[a + x^2] + a Log[x + Sqrt[a + x^2]])
```

**Dispatch.** There is no table-specific index. The speed comes from the symbol
table's DownValue machinery (`src/symtab.c`, §3.4–§3.6 of its comments):

- **Canonical patterns.** A stored pattern is put through the canonicalisation
  that the evaluator applies to inputs (`pattern_canonicalize`): Flat heads
  flattened, Orderless heads sorted, `Power[Times[..], k]` distributed. A left side
  written `1/(x_ Sqrt[...])` parses as `Power[Times[..], -1]`, but every input
  arrives as `Times[Power[x, -1], ...]`. Before this pass, about 80 CRC entries of
  that shape silently never matched.
- **A dispatch key.** Each rule stores its arity, the canonical head of its first
  argument, and per-slot shape keys. A call `IntegrateTable[Sec[x]^5, x]` skips,
  without running the matcher, every rule whose first argument cannot be a
  `Power`.
- **Specificity order.** Rules are kept most specific first: literal atoms score
  high, blanks low, and a condition adds a little. Ties keep file order. So the
  order in which rules are tried is not the order of the file.

---

## 4. Recursion: linearity and reduction formulas

The first entries of the file make the table closed under linearity:

```
IntegrateTable[a_ f_, x_] /; FreeQ[a, x] := a IntegrateTable[f, x];
IntegrateTable[f_ + g_, x_] := IntegrateTable[f, x] + IntegrateTable[g, x];
```

```mathematica
In[10]:= Integrate[3 x^2 + 5/(2 + 3 x), x, Method -> "CRCTable"]
Out[10]= x^3 + 5/3 Log[2 + 3 x]
```

The reduction formulas call the table on a smaller index. Calling the wrapper
directly shows the answer as the recursion leaves it, here one step of a
Formula 26 reduction followed by the closed form for the lower power:

```mathematica
In[11]:= Integrate`CRCTable[x^2/(2 + 3 x)^2, x]
Out[11]= 1/2 (x^3/(2 + 3 x) + 1/3 (-x^2 + 4/9 (2 + 3 x - 2 Log[2 + 3 x])))
```

When no entry matches, the bare wrapper returns the internal head:

```mathematica
In[12]:= Integrate`CRCTable[Exp[x^2], x]
Out[12]= IntegrateTable[E^x^2, x]
```

`try_crctable` treats that as a decline. It also treats as a decline an
`IntegrateTable` call *anywhere* in the result (`result_contains_head`). Linearity
can split an integrand into one part that closes and one that does not. Such a
half-answer is never returned:

```mathematica
In[13]:= Integrate[x^2 + Exp[x^2], x, Method -> "CRCTable"]
Out[13]= Integrate[E^x^2 + x^2, x, Method -> "CRCTable"]
```

Integer-power chains run until their base case:

```mathematica
In[14]:= Integrate[Sec[x]^5, x, Method -> "CRCTable"]
Out[14]= 1/4 Sec[x]^3 Tan[x] + 3/4 (1/2 Log[Sec[x] + Tan[x]] + 1/2 Sec[x] Tan[x])

In[15]:= Integrate[Sin[x]^7, x, Method -> "CRCTable"]
Out[15]= -1/7 Cos[x] Sin[x]^6 + 6/7 (-1/5 Cos[x] Sin[x]^4 - 4/15 Cos[x] (2 + Sin[x]^2))

In[16]:= Integrate[Tanh[x]^4, x, Method -> "CRCTable"]
Out[16]= x - Tanh[x] - 1/3 Tanh[x]^3
```

Termination rests on the integer guards on each reduction (`IntegerQ[n] && n > 1`
and similar). Without its guard, a reduction applied to a negative or
non-integer index moves away from its base case and never stops. The C side adds a counter, `MAX_CRC_DEPTH`
(256), with the message `Integrate`CRCTable::depth`.

!!! note "What the depth counter counts"
    `crc_depth` is incremented around each call to `try_crctable`, that is, each
    time `Integrate` re-enters the stage. The table's own recursion
    (`IntegrateTable` calling `IntegrateTable`) runs inside one evaluation and
    never passes through `try_crctable`, so the counter does not see it. That
    recursion is bounded by the integer guards, and after them only by the
    evaluator's `$RecursionLimit`.

---

## 5. How answers are verified

**At run time there is no check.** `try_crctable` returns whatever the rules
produce, minus the two decline sentinels above. It does not differentiate the
answer. That is a deliberate cost decision for a stage that must be cheap. The
other table, [`"GRTable"`](gr-table.md), does check every answer.

**Offline, every rule is checked by differentiation.** The corpus
`tests/CRCIntegralsCorpus.m` holds about 1500 `{integrand, x}` cases, at least one
per rule and usually three instantiations of its parameters.
`tests/test_crc_corpus.c` runs each case in a forked child with a time limit and
computes \(r\) = `Integrate[f, x, Method -> "CRCTable"]` and
\(d = r' - f\). A case passes when `Simplify[Cancel[Together[d]]]` is 0, or,
failing that, when \(d\) vanishes numerically at the sample points
\(0.3, 0.7, 1.3, 1.7, 2.6\) that lie in the integrand's real domain. A case
with no such point fails. The gate is the number of
*closed but wrong* cases (`DIFF NONZERO`), held at a baseline of 3: the three
`1/Sqrt[a + b Tan[c x]^2]` cases where `Simplify` cannot remove a
\(\cos\) versus \(|\cos|\) sign that is numerically zero on the principal domain.
Unevaluated cases and timeouts are counted, but they do not fail the test. The
run recorded in `tasks/crc_corpus_2026-05-15.md` had 1426 cases: 716 closed, 0
closed-but-wrong, 695 unevaluated and 15 timeouts. The corpus has grown since.

You can run the same check on any answer:

```mathematica
In[17]:= F1 = Integrate[ArcCsch[2 x], x, Method -> "CRCTable"]
Out[17]= x ArcCsch[2 x] + (Sqrt[1 + 1/(4 x^2)] x ArcSinh[2 x])/Sqrt[1 + 4 x^2]

In[18]:= D[F1, x] - ArcCsch[2 x] // Simplify
Out[18]= 0

In[19]:= (D[F1, x] - ArcCsch[2 x]) /. x -> -3/7 // N
Out[19]= 0.0
```

For a branch-sensitive entry the honest check is numeric, on several intervals
between the integrand's singular points, negative ones included:

```mathematica
In[20]:= S1 = Integrate[Sqrt[1 - Cos[3 x]], x, Method -> "CRCTable"]
Out[20]= -2/3 Sqrt[1 - Cos[3 x]] Cot[3/2 x]

In[21]:= Table[N[(D[S1, x] - Sqrt[1 - Cos[3 x]]) /. x -> t, 20], {t, {-5, -1, 1, 3, 5}}]
Out[21]= {0.*^-20, 0.*^-20, 0.*^-20, 0.*^-20, 0.*^-20}

In[22]:= S2 = Integrate[1/Sqrt[1 + Sin[x]], x, Method -> "CRCTable"]
Out[22]= ArcTanh[Sin[-1/4 Pi + 1/2 x]] Sec[-1/4 Pi + 1/2 x] Sqrt[1 + Sin[x]]

In[23]:= Table[N[(D[S2, x] - 1/Sqrt[1 + Sin[x]]) /. x -> t, 20], {t, {-5, -1, 1, 3, 5}}]
Out[23]= {0.*^-20, 0.*^-20, 0.*^-20, 0.*^-20, 0.*^-20}
```

The book's \(\sqrt2\log\tan(x/4 + \pi/8)\) for the second integrand is real on only
every other interval between poles. Mathilda's form multiplies an
\(\operatorname{arctanh}\) primitive by
\(\sec(x/2 - \pi/4)\sqrt{1+\sin x}\), which supplies the sign that the absolute
value in \(1/\sqrt{1+\sin x} = 1/(\sqrt2\,|\sin(x/2+\pi/4)|)\) needs.

---

## 6. Corrupted and incorrect entries

A table entry is either a transcription of the book or a bug report against it.
The project rule for both reference tables is that **an incorrect entry is
corrected from first principles or removed, never kept on the book's authority**.
"Incorrect" means a check fails anywhere in the stated domain, not only at the
sample points. The file records each correction next to the entry it changes. The
kinds found so far are:

| Kind | Entries | What was done |
|---|---|---|
| Book misprint | 181, 216 | re-derived. 181's first term is \(1/(2a^2x^2\sqrt{\cdot})\), not \(\sqrt{\cdot}/(2a^2x^2)\), found by mirroring sibling 180. 216's numerator, denominator and log argument were mis-transcribed. |
| Wrong sign | 306 (\(\cos^m\sin^n\) reduction) | surface term sign flipped, re-derived by parts |
| Principal-branch only | 260, 394–401 | rewritten in the integrand's own radical (§1, §5) |
| Valid for \(ax > 0\) only | 432h, 462h–464h (`ArcCsch` family) | multiplied by the locally constant sign factor (`In[2]`) |
| Pattern shadowing | the `1/(x Sqrt[b x^2 + a])` entry | `FreeQ[{a, b}, x]` guard added. Without it `a` bound to `2 + 3 x` and shadowed Formula 246. |
| Never matches | 43–51, 62, 66, 107, 356 (squared pattern constants) | removed, covered by linear-coefficient forms |
| Non-terminating | the recursive reductions | integer index guards |
| Undefined at a parameter value | 493 at \(m = -1\) | excluded by its condition (division by \(m+1\)) |

The 2026-05-15 campaign (`tasks/crc_corpus_2026-05-15.md`) found 11 closed-but-wrong
results in five root-cause buckets. These were the shadowing entry (4 cases), the
Formula 306 sign (2), Formulas 394/395 and 397 (4), and Formula 260 (1). All were
fixed, and the corpus has had no `DIFF NONZERO` case beyond the baseline since.

!!! note "The corpus samples positive x"
    The numeric fallback in `test_crc_corpus.c` uses positive sample points only,
    so the corpus cannot see an entry that is wrong only for negative \(x\).
    That is how the `ArcCsch` entries were missed until a separate audit, and it
    is the reason §5 checks branch-sensitive answers at negative points by hand.

---

## 7. Worked examples, graded

**Binomial and radical forms.** These are rules with no recursion:

```mathematica
In[24]:= Integrate[x Sqrt[2 + 3 x], x, Method -> "CRCTable"]
Out[24]= -4/27 (2 + 3 x)^(3/2) + 2/45 (2 + 3 x)^(5/2)
```

**Products of powers of trigonometric and hyperbolic functions.** These are
reductions in two indices:

```mathematica
In[25]:= Integrate[Cos[2 x]^3 Sin[2 x]^2, x, Method -> "CRCTable"]
Out[25]= 1/15 Sin[2 x]^3 + 1/10 Cos[2 x]^2 Sin[2 x]^3

In[26]:= Integrate[Sinh[x]^2 Cosh[x]^3, x, Method -> "CRCTable"]
Out[26]= 2/15 Sinh[x]^3 + 1/5 Cosh[x]^2 Sinh[x]^3
```

**Inverse functions.** Integration by parts, stored as a closed form:

```mathematica
In[27]:= Integrate[ArcTan[x]/x^2, x, Method -> "CRCTable"]
Out[27]= -ArcTan[x]/x + 1/2 Log[x^2/(1 + x^2)]
```

**A deep radical reduction, verified:**

```mathematica
In[28]:= F4 = Integrate[x^4/Sqrt[x^2 + 4], x, Method -> "CRCTable"]
Out[28]= 1/4 (x^3 Sqrt[4 + x^2] - 6 (x Sqrt[4 + x^2] - 4 Log[x + Sqrt[4 + x^2]]))

In[29]:= D[F4, x] - x^4/Sqrt[x^2 + 4] // Simplify
Out[29]= 0
```

**A three-term quadratic.** The `a_ + b_. x_ + c_. x_^2` patterns match once the
stored pattern is canonical:

```mathematica
In[30]:= Integrate[1/(x (2 + 3 x + 5 x^2)), x, Method -> "CRCTable"]
Out[30]= -(3 ArcTan[(3 + 10 x)/Sqrt[31]])/(2 Sqrt[31]) + 1/4 Log[x^2/(2 + 3 x + 5 x^2)]
```

**Special-function entries.** The table has a few non-elementary results: the base
case of Formula 387, and the Bessel recurrences \(\frac{d}{dx}[x^{p}J_p] = x^pJ_{p-1}\)
and their relatives:

```mathematica
In[31]:= Integrate[Sin[x]/x, x, Method -> "CRCTable"]
Out[31]= SinIntegral[x]

In[32]:= Integrate[x^(p + 1) BesselJ[p, x], x, Method -> "CRCTable"]
Out[32]= x^(1 + p) BesselJ[1 + p, x]
```

The Bessel entries are written with the exponent `p_ + 1`, so they match a
*symbolic* order only. With a numeric order the exponent is the literal 3, which
does not have the shape `p + 1`, and the entry is dead:

```mathematica
In[33]:= Integrate[x^3 BesselJ[2, x], x, Method -> "CRCTable"]
Out[33]= Integrate[x^3 BesselJ[2, x], x, Method -> "CRCTable"]
```

**Declines are not certificates.** The table returns the integral unevaluated, with
no message, both for an integral with no elementary antiderivative and for one
that simply has no entry. \(\int \log^3 x\,dx\) is elementary, but the logarithm
entries cover only \(\log^2 x\) and \(x^m\log^n x\) with an explicit \(x^m\):

```mathematica
In[34]:= Integrate[Exp[x^2], x, Method -> "CRCTable"]
Out[34]= Integrate[E^x^2, x, Method -> "CRCTable"]

In[35]:= Integrate[Log[x]^3, x, Method -> "CRCTable"]
Out[35]= Integrate[Log[x]^3, x, Method -> "CRCTable"]
```

---

## 8. Interaction with neighbouring methods

In the automatic cascade the table is stage `14 CRCTable`. It runs after
`13 RischTranscendental`, and before `14b PolyLogLadder`, `14c Holonomic`,
`14d BesselHypergeometric`, `15 LogByParts` and the tower and special-function
tail. Everything that reaches it has been declined by the rational, radical,
linearity, Weierstrass, derivative-divides and Risch stages. Three kinds of
integrand reach it in practice.

**Branch-sensitive trigonometric radicals.** These close here, in the table's form:

```mathematica
In[36]:= Integrate[1/Sqrt[1 + Sin[x]], x]
Out[36]= ArcTanh[Sin[-1/4 Pi + 1/2 x]] Sec[-1/4 Pi + 1/2 x] Sqrt[1 + Sin[x]]
```

**Inverse-hyperbolic products.** \(x^3\operatorname{arccsch}(2x)\) passes every
earlier stage and closes here. \(\operatorname{arccsch}(2x)\) alone is closed
earlier, by derivative-divides, in an equivalent unsimplified spelling:

```mathematica
In[37]:= Integrate[x^3 ArcCsch[2 x], x, Method -> "CRCTable"]
Out[37]= (-1 - 2 x^2 + 8 x^4 + 24 x^5 Sqrt[(1 + 4 x^2)/x^2] ArcCsch[2 x])/(96 x Sqrt[(1 + 4 x^2)/x^2])

In[38]:= Integrate[x^3 ArcCsch[2 x], x]
Out[38]= (-1 - 2 x^2 + 8 x^4 + 24 x^5 Sqrt[(1 + 4 x^2)/x^2] ArcCsch[2 x])/(96 x Sqrt[(1 + 4 x^2)/x^2])

In[39]:= Integrate[ArcCsch[2 x], x]
Out[39]= 1/2 (2 x ArcCsch[2 x] + (2 Sqrt[1 + 1/(4 x^2)] x ArcSinh[2 x])/Sqrt[1 + 4 x^2])
```

**Integrands the table misses and a later stage closes.** The numeric-order Bessel
product of `In[33]` is closed by `14c Holonomic`. The two declines of `In[34]`
and `In[35]` are closed by the Risch stage that ran before the table:

```mathematica
In[40]:= Integrate[x^3 BesselJ[2, x], x]
Out[40]= x^3 BesselJ[3, x]

In[41]:= Integrate[Exp[x^2], x]
Out[41]= 1/2 Sqrt[Pi] Erfi[x]

In[42]:= Integrate[Log[x]^3, x]
Out[42]= -6 x + 6 x Log[x] - 3 x Log[x]^2 + x Log[x]^3
```

**Weierstrass answers are continuous, table answers may not be.** For a rational
function of \(\cos x\) the table answer is the textbook half-angle form, which jumps
at every odd multiple of \(\pi\). The automatic cascade answers first, at
`11 Weierstrass`, with the continuous form (Jeffrey and Rich's correction term):

```mathematica
In[43]:= Integrate[1/(5 + 3 Cos[x]), x, Method -> "CRCTable"]
Out[43]= 1/2 ArcTan[1/2 Tan[1/2 x]]

In[44]:= Integrate[1/(5 + 3 Cos[x]), x]
Out[44]= 1/2 ArcTan[1/2 Tan[1/2 x]] + 1/2 Pi Floor[(-Pi + x)/(2 Pi)]
```

The pinned answer is a correct antiderivative on each interval
\((-\pi + 2k\pi, \pi + 2k\pi)\), but it cannot be used across \(x = \pi\) in a
definite integral. This is one reason the table runs after the algorithmic stages.

---

## 9. Scope and how it fits the cascade

**Pinning.** `Integrate[f, x, Method -> "CRCTable"]` runs `try_crctable` alone
(case `METHOD_CRCTABLE` of the indefinite dispatch) with no fallback.
`Integrate`CRCTable[f, x]` reaches the rules without the C wrapper, so it can return
the internal `IntegrateTable[...]` sentinel. A definite integral with
`Method -> "CRCTable"` goes through the Newton–Leibniz path, with the table as
its antiderivative method.

**Cascade position.** Stage label `14 CRCTable` in the profiler table of
`src/calculus/integrate.c` (`MATHILDA_INTEGRATE_PROFILE=1` prints per-stage calls
and closes). In the stage order it comes after `13 RischTranscendental` and before
`14b PolyLogLadder`. The table is not skipped when the Risch stage proves an
integrand non-elementary. Only the elementary-only tail stages are.

**Budgets and gates.** The stage has no time budget and no gate. A lookup is a
DownValue dispatch on a 612-rule head, so a decline costs well under a
millisecond after the first call. The first call pays the one-time read of the
file. The only guard is the re-entry counter `MAX_CRC_DEPTH = 256` (§4).
`Integrate`'s overall `TimeConstraint` applies as for every stage. Nothing is
resumed.

**What it declines.** It declines any integrand with no matching entry, any
answer that still contains `IntegrateTable` (a partial match), and every entry
whose sign condition is undecided for a symbolic parameter. `Assumptions` are not
read.

**Known limits.**

- No run-time verification. Correctness rests on the corpus, and the corpus
  samples positive \(x\) only. An entry valid only for \(x > 0\), such as
  an `ArcSec` form, can pass it.
- Coverage is patchy where the book's entries are specific: the logarithm entries
  require a literal `Log[x]`, the Bessel entries need a symbolic order, and many
  three-term `a + b x + c x^2` families have only some of their members.
- Answers are the book's forms, reduced recursively and not simplified, so a
  deep reduction returns nested partial results (`In[15]`).
- Some answers are only local antiderivatives (`In[43]`).

---

Next: **[The Gradshteyn & Ryzhik table](gr-table.md)** · [All integration methods](index.md)

# Expression Information

## Attributes
Returns the core evaluation attributes assigned to a symbol.
- `Attributes[symbol]`, `Attributes["name"]`
- `Attributes[{s1, s2, ...}]`: the list of their attribute lists (`FreeQ[Attributes[{x}], Constant]` is how old packages test for `Constant`). An element that is not a symbol or string stays `Attributes[el]`, with `Attributes::ssle`.

**Features**: 
- Common attributes include `Flat` (associativity), `Orderless` (commutativity), `Listable` (automatic threading over lists), `HoldFirst`, `HoldRest`, `HoldAll` (evaluation control), and `Protected`.

```mathematica
In[1]:= Attributes[Plus]
Out[1]= {Flat, Listable, NumericFunction, OneIdentity, Orderless}
```
- `Attributes[s] = {attr, ...}` sets exactly those attributes (audit Attributes#1, Set#2). `ClearAttributes` treats `HoldAll` as one attribute (audit ClearAttributes#1/#2).
- `Attributes[HoldPattern[s]]` is accepted; any other non-symbol argument gives `Attributes::ssle` and stays unevaluated.
- `SetAttributes` / `ClearAttributes` refuse (unevaluated) a non-symbol target (`::sym`) and an unknown attribute name (`::attnf`). `Stub` is accepted and not stored. `ClearAttributes["name", ...]` never creates the symbol.
- `ReadProtected` and `Locked` are stored and honoured (issue #170); see their own sections. The attribute list is sorted as the reference sorts it: `{Constant, Flat, HoldAll, HoldAllComplete, Listable, Locked, NHoldAll, NumericFunction, OneIdentity, Orderless, Protected, ReadProtected, SequenceHold, Temporary}`.
- On a `Locked` symbol, `SetAttributes`, `ClearAttributes` and `Attributes[s] = ...` change nothing and emit `Attributes::locked` ("Symbol s is locked."); setting `Locked` again is refused the same way. `Attributes[s] = spec` still returns `spec`. With a list of targets, `SetAttributes[{u, s, w}, Flat]` sets `u` and `w` and reports `s`.

## ClearAttributes
Removes attributes from symbols.
- `ClearAttributes[s, attr]`: Removes `attr` from the list of attributes of the symbol `s`.
- `ClearAttributes["s", attr]`: Removes `attr` from the attributes of the symbol named `"s"` if it exists.
- `ClearAttributes[s, {attr1, attr2, ...}]`: Removes several attributes at a time.
- `ClearAttributes[{s1, s2, ...}, attrs]`: Removes attributes from several symbols at a time.

**Features**:
- `HoldFirst`, `Protected`.
- `ClearAttributes` modifies `Attributes[s]`.
- Clearing an attribute that is not set is a no-op.

```mathematica
In[1]:= SetAttributes[f, Listable]
In[2]:= f[{1, 2, 3}]
Out[2]= {f[1], f[2], f[3]}
In[3]:= ClearAttributes[f, Listable]
In[4]:= f[{1, 2, 3}]
Out[4]= f[{1, 2, 3}]

In[5]:= SetAttributes[f, {Flat, Orderless, OneIdentity}]
In[6]:= ClearAttributes[f, OneIdentity]
In[7]:= Attributes[f]
Out[7]= {Flat, Orderless}

In[8]:= ClearAttributes[f, {Flat, Orderless}]
In[9]:= Attributes[f]
Out[9]= {}

In[10]:= SetAttributes[{g, h}, Protected]
In[11]:= ClearAttributes[{g, h}, Protected]
In[12]:= Attributes[g]
Out[12]= {}
```

## AtomQ, NumberQ, IntegerQ, StringQ, MachineNumberQ
Predicates for testing expression types.
- `AtomQ[expr]`: `True` if the expression has no parts. A well-formed
  association is an atom (`AtomQ[<|a -> 1|>]` is `True`); see
  [Association atomicity](data-structures.md#association-atomicity-structural-functions).
- `NumberQ[expr]`: `True` if the expression is a numeric type (Integer, Real, Rational, Complex).
- `IntegerQ[expr]`: `True` if the expression is an Integer or BigInt.
- `MachineIntegerQ[expr]`: `True` if `expr` is a machine-word (64-bit) integer;
  `False` for a BigInt, so `MachineIntegerQ[2^62]` is `True` but
  `MachineIntegerQ[2^100]` is `False`. Attributes: `Protected`.
- `RationalQ[expr]`: `True` if `expr` is an exact rational number — an Integer,
  BigInt, or `Rational[p, q]` (an integer is rational, so `RationalQ[3]` is
  `True`). Attributes: `Protected`.
- `ComplexQ[expr]`: `True` if `expr` has head `Complex`; a purely real number is
  not `Complex`. Attributes: `Protected`.
- `ExactNumberQ[expr]`: `True` if `expr` is an exact number — an Integer, BigInt,
  Rational, or a `Complex` whose parts are exact. `False` for machine and MPFR
  reals. Attributes: `Protected`.
- `InexactNumberQ[expr]`: `True` if `expr` is an inexact number — a machine real,
  an MPFR (arbitrary-precision) real, or a `Complex` with an inexact part. The
  complement of `ExactNumberQ` among numbers. Attributes: `Protected`.
- `StringQ[expr]`: `True` if the expression is a string, and `False` otherwise.
  The empty string `""` gives `True`. `StringQ` is not `Listable`, so
  `StringQ[{"a", "b"}]` is `False` (a list is not a string) rather than
  threading. Any arity other than one leaves the call unevaluated with a
  `StringQ::argx` message. Attributes: `Protected`.

```mathematica
In[1]:= StringQ["AbC"]
Out[1]= True

In[2]:= StringQ[""]
Out[2]= True

In[3]:= StringQ[123]
Out[3]= False

In[4]:= StringQ[]
StringQ::argx: StringQ called with 0 arguments; 1 argument is expected.
Out[4]= StringQ[]
```

- `MachineNumberQ[expr]`: `True` if `expr` is a machine-precision (IEEE
  double) real, or a `Complex` of two finite machine-precision reals.
  Returns `False` for exact numbers (Integer, BigInt, Rational), for
  arbitrary-precision reals (`MPFR` / `1.0`50`), and for non-finite
  doubles (`Infinity`, `Indeterminate`, or an `EXPR_REAL` carrying
  `inf`/`NaN`). Attributes: `Protected`.

```mathematica
In[1]:= MachineNumberQ[Sin[1000.]]
Out[1]= True

In[2]:= MachineNumberQ[Exp[1000.]]      (* overflows to +inf *)
Out[2]= False

In[3]:= MachineNumberQ[-29037945.290347]
Out[3]= True

In[4]:= MachineNumberQ[N[Pi, 30]]       (* MPFR, not machine *)
Out[4]= False

In[5]:= MachineNumberQ[1.0 + 2.0 I]
Out[5]= True

In[6]:= MachineNumberQ[1 + 2 I]         (* exact Gaussian integer *)
Out[6]= False
```

## ValueQ
`ValueQ[expr]` gives `True` if a value has been defined for `expr`, and
`False` otherwise. It has attribute `HoldAll`, so it inspects the symbol
itself rather than the value the symbol would evaluate to. A bare symbol is
valued iff it carries an OwnValue (immediate `x = 5` or delayed
`y := RandomReal[]`); an expression `f[...]` is valued iff its head `f` has
any DownValue — regardless of whether the argument actually matches a rule.
Everything else (numbers, strings, undefined symbols) gives `False`.
Attributes: `HoldAll`, `Protected`.

```mathematica
In[1]:= ValueQ[x]
Out[1]= False

In[2]:= x = 5; ValueQ[x]
Out[2]= True

In[3]:= f[x_] := x^2; {ValueQ[f[2]], ValueQ[f[a, b]]}   (* head has DownValues *)
Out[3]= {True, True}

In[4]:= ValueQ[f]                       (* bare symbol, only DownValues *)
Out[4]= False

In[5]:= ValueQ /@ Unevaluated[{x, y}]   (* HoldAll preserved via Unevaluated *)
Out[5]= {True, False}
```

## BooleanQ
`BooleanQ[expr]` gives `True` if `expr` is `True` or `False`, and `False`
otherwise. Unlike `TrueQ` it asks whether the value is a Boolean, so
`BooleanQ[False]` is `True`. Attributes: `Protected`.

```mathematica
In[1]:= {BooleanQ[True], BooleanQ[False], BooleanQ[x], BooleanQ[1 < 2]}
Out[1]= {True, True, False, True}
```

## SymbolName
`SymbolName[symbol]` gives the name of `symbol` as a string, with any context
prefix removed. Attributes: `Protected`.

```mathematica
In[1]:= {SymbolName[Global`foo], SymbolName[System`Plus]}
Out[1]= {"foo", "Plus"}
```

## UpValues

> Gated behind the `UP_VALUES` build flag (on by default).

`UpValues[s]` gives the list of up-value rules associated with the symbol `s` —
the rules set by `UpSet` (`^=`), `UpSetDelayed` (`^:=`), `TagSet` / `TagSetDelayed`
(`g /: …`), i.e. values for `g[…, s, …]` or `g[…, s[…], …]`. Like `DownValues`,
each rule is returned as an inert `HoldPattern[lhs] :> rhs`. `UpValues` has
attributes `{HoldAll, Protected}`, accepts a symbol or a string naming one (so
`UpValues /@ Names["s*"]` works), and returns `{}` for a symbol with no up-values.
A string naming a non-existent symbol issues `UpValues::sym`.

`UpValues[s] = list` replaces the whole up-value list from a list of
`Rule`/`RuleDelayed` rules; `DownValues[s] = list` and `OwnValues[s] = list`
do the same for the other two kinds.

```mathematica
In[1]:= g /: f[g[x_]] := h[x]; UpValues[g]
Out[1]= {HoldPattern[f[g[x_]]] :> h[x]}

In[2]:= UpValues[k] = {HoldPattern[w[k]] :> done}; w[k]   (* set the whole list *)
Out[2]= done

In[3]:= UpValues[neverdefined]
Out[3]= {}

In[4]:= area[sq[s_]] ^:= s^2 /; s > 0; UpValues[sq]   (* the moved condition *)
Out[4]= {HoldPattern[area[sq[s_]] /; s > 0] :> s^2}
```

## SubValues
`SubValues[f]` lists the rules `{HoldPattern[lhs] :> rhs, ...}` whose
left-hand side has a **compound head** with innermost symbol `f`, at any
depth. Examples: `f[x_][y_] := ...`, `f[a][b] = v`, `f[a_][b_][c_] := ...`.
- **Definition.** Rules come from `SetDelayed`/`Set`, from a guarded LHS
  (`f[a_][b_] /; c := ...`), from a right-hand-side guard, from a scoped
  guard, and from `TagSet` with `f` as the innermost head
  (`f /: f[a_][b_] := ...`). An immediate `Set` evaluates the arguments
  inside the head as well: `x = 5; f[x][1] = 3` defines `f[5][1]`.
- **Evaluation.** A call whose head is compound has its head evaluated first.
  The UpValues of its arguments are tried next, then the SubValues of the
  innermost head symbol. So a DownValue of `f[1]` wins, and `f[1][3]` becomes
  `"down"[3]`.
- **Clearing.** `Clear`, `ClearAll` and `Remove` clear them. `f[x_][y_] =.`
  removes one; a literal call that only a pattern rule covers gives
  `Unset::norep`.
- **Elsewhere.** `Definition` shows them. A `Protected` innermost symbol
  refuses with `Set::write`.
- `HoldAll`, `Protected`.

```mathematica
mem[h_][y_] := mem[h][y] = expensive[h, y]    (* memoised per (h, y) *)
SubValues[mem]
```
- `SubValues[f] = {rules}` replaces the SubValues (audit SubValues#1).

## Definition

> Gated behind the `UP_VALUES` build flag.

`Definition[s]` is an inert object that **displays** the own-, up- and
down-value rules associated with `s`, in that order (its `FullForm` is
`Definition[s]` itself, not the rendered body). Each rule records whether an
immediate or a delayed assignment made it and displays with the matching
operator (`=` / `:=`). An up-value displays as `lhs ^= rhs` / `lhs ^:= rhs` when
`UpSet` on `lhs` would have tagged `s` alone, and as `s /: lhs = rhs` /
`s /: lhs := rhs` when another operand also carries a tag (another symbol, or a
literal such as `2`, tag `Integer`). `?s` / `Information[s]` render through the
same printer, appending these definitions after the symbol's usage message.
(`DownValues[]` / `UpValues[]` read back every rule as `:>`, as in the
reference.)

```mathematica
In[1]:= g /: f[g[x_]] := h[x]; Definition[g]
Out[1]= f[g[x_]] ^:= h[x]

In[2]:= area[sq[s_]] ^= s^2; Definition[sq]
Out[2]= area[sq[s_]] ^= s^2

In[3]:= a /: b[a, c] = 7; Definition[a]
Out[3]= a /: b[a, c] = 7

In[4]:= c0 = 3; c0[x_] = x^2; Definition[c0]
Out[4]= c0 = 3
        c0[x_] = x^2

In[5]:= fd[x_] := x^2; FullForm[Definition[fd]]   (* display only *)
Out[5]= Definition[fd]
```
- Shows an `Attributes[f] = {...}` line first and an `Options[f] = {...}` line last (audit Definition#1); `Information` includes them (audit Information#1).
- For a `ReadProtected` symbol only the attributes, `Default[f]` values and options are shown; own-, up-, down-, sub-, N- and Format values are hidden, in `Definition`, `ToString[Definition[f]]`, `Information` and `?`/`??` alike (issue #170).

## NumericQ
`NumericQ[expr]` is `True` when `expr` is a numeric quantity: a number, a
named numeric constant (`Pi`, `E`, ...), or a `NumericFunction` head applied
to numeric quantities (`Sqrt[2] + Sin[1]`). Also numeric: `AlgebraicNumber`
objects, transcendental `Root[{f, x0}]`, and (since v0.6129) algebraic
`Root[f, k]` whose pure-function body is a polynomial with numeric
coefficients, as in the reference: `NumericQ[Root[-1 + 6 #1 + 22 #1^2 +
16 #1^3 &, 2]]` is `True`, `NumericQ[Root[#1^2 - a &, 1]]` is `False`.
- `NumericQ[s] = True` declares the symbol `s` a numeric quantity, as in the
  reference: then `NumericQ[s]` and `NumericQ[Sin[s]]` are `True`.
  `NumericQ[s] = False` and `ClearAll[s]` undo it; any other value is refused
  with `NumericQ::set`, and a `Protected` `s` with `Set::write`.
- `False` for `Infinity`, `ComplexInfinity` and `DirectedInfinity[...]`, and for `Rational`/`Complex` with non-numeric parts (audit NumericQ#1/#2). `NumberQ`, `AtomQ`, `ExactNumberQ` and `InexactNumberQ` likewise accept `Rational[p, q]`/`Complex[a, b]` only with number parts.

## PossibleZeroQ
Hybrid symbolic-numeric test for whether `expr` is identically zero.
The general problem is undecidable (Richardson 1968); `PossibleZeroQ`
is fast but not always exact — it may produce a small number of
one-sided false positives on identities that hold only on a measure-
zero subset of the complex plane.

**Values on a cut are read at the exact point.** A sample point where a cut
function's argument lies on its cut (exactly, not within rounding) is read at
the principal value: the argument is classified on the exact point, at rising
precision, and snapped onto the cut line when its normal component falls with
the precision. This runs at complex points and at real points whose cut
arguments are computed through complex arithmetic: a complex constant, or a
cut function inside another cut function's argument —
`Log[x + Sqrt[x - 1] Sqrt[x + 1]]` at x < −1, where the product of the two
imaginary square roots is real by value and its rounding residue chose the
side of the Log cut (v0.6919; the sign-split antiderivative of
`ArcCosh[x]/Sqrt[x^2 - 1]` read `False` for one sample stream in 30).

**Exact algebraic residuals climb past a short rung.** An MPFR rung whose value
comes back short of its precision is *pinned*; for a general expression that
is a head ignoring the precision. An algebraic expression at an exact point has
no such head: the shortfall is the numericalizer's own cancellation, so the
ladder keeps climbing and the top rung decides (v0.6921).

**A visibly non-zero polynomial is answered at once.** An expanded polynomial
over Q in free symbols whose terms are distinct monomials (`b c - a d`,
`-1 + m + 2 p`), a free symbol, an exact non-zero rational, and any product or
integer power of these is not the zero polynomial, so it is `False` without the
Together/Cancel/FLINT normalisation that would reach the same verdict (under
1 µs instead of 10-45 µs; `Refine[u == v]` with no assumptions shares it). Named
constants (`Degree`, `GoldenRatio`) are not free symbols and keep their own path.
A sum with an isolated variable is visibly non-zero too: a term `h v^q` (`v` a
free symbol, `q` a non-zero rational, `h` visibly non-zero and free of `v`) when
no other term mentions `v` (`Sqrt[b] + x`, `b + d^-2`, `-1/2 + 1/Sqrt[b]`): the
sum is not constant in `v`. These carried an algebraic power and went to the
sampler (~0.4 ms); the check runs before that routing.
The exact rational stage also covers Gaussian-rational coefficients (`I x + 1`,
`(I/2) (1 - I a) b`): Expand and Together are exact over Q(i), so those are no
longer sampled (40 µs instead of 0.5-0.8 ms).

**Profiling.** `MATHILDA_PZQ_PROFILE=<file>` appends one tab-separated line per
outermost zero-test decision (entry, calling builtin, leaf count, µs, verdict,
deciding stage); `MATHILDA_PZQ_PROFILE_EXPR=1` adds the input in InputForm
(≤ 20000 leaves) for calls of at least `MATHILDA_PZQ_PROFILE_EXPR_MIN_US` µs.

**Repeated questions are cheap; the sample points are fixed.** The sampler's
points are drawn from GMP's Mersenne Twister seeded with the expression's
structural hash, so a verdict is a function of the input and the user's
`SeedRandom`/`RandomInteger` stream is left untouched. Seeding that generator
is a 19937-bit modular exponentiation (~0.27 ms), so each seeded state is kept
(256 slots, keyed by seed) and a repeated seed copies it (~0.2 µs): the same
state, so the same points. A sampled verdict is also memoized (256 slots, keyed
by the expression and its assumption facts, confirmed by structural equality),
valid only while the evaluator clock is unchanged — any definition, value,
attribute, `$Assumptions` or `Block` change re-decides — and stored only for a
complete, silent `True`/`False`. A repeated sampled question costs ~2 µs instead
of 0.3–2 ms (issue #210). `MATHILDA_PZQ_NO_MEMO=1` turns the memo off.

**A symbol with no assumption is a complex number.** `PossibleZeroQ[e]`
asks whether `e` vanishes identically as a function of its free symbols
over the complex numbers, so the sampler draws a symbol that no assumption
mentions at generic complex points: half of its screening points on the
real line (in banded magnitudes, every sign orthant), half at points of
every quadrant of the plane. A principal-branch expression is only
piecewise analytic, and one that vanishes at every real point need not
vanish off the line: `PossibleZeroQ[(x^4)^(1/4) - Sqrt[x^2]]`,
`PossibleZeroQ[Log[E^x] - x]` and
`PossibleZeroQ[MeijerG[{{}, {}}, {{1/6}, {-1/6}}, x^4] - BesselJ[1/3, 2 x^2]]`
are `False` (they are nonzero at `x = 1/2 + I`, `x = 4 I`, `x = -1/2 + I`),
and so is `PossibleZeroQ[Sqrt[x^2] - x]`, which vanishes on the half plane
`Re x > 0` only. An assumption sets the domain: each of them is `True` under
`Element[x, Reals]`, and `PossibleZeroQ[(x^2)^(1/2) - x, Assumptions -> x > 0]`
is `True`. Until 2026-11-28 a symbol was sampled on the real line unless it
occurred under a non-holomorphic head (`Conjugate`, `Re`, `Im`, `Abs`, `Arg`,
`Sign`), and every one of these read `True`; PossibleZeroQ is the verifier of
Integrate's and DSolve's answers, so an antiderivative right on the real line
and wrong off it (a G form in `x^4` of a Bessel function) was accepted. The
internal entry `zero_test_decide` asks the same complex question;
`zero_test_decide_real` is the real-line one, for callers whose contract is
real values (Reduce over the reals).

A sample whose machine value is `-Infinity` (`ArcTanh[Tanh[x]]` at `x = -28.8`,
where `Tanh[x]` rounds to `-1.`) is evaluated again at higher precision, as one
that gives `Infinity` is. Until v0.7673 it ended the test, which then read
`True`: `PossibleZeroQ[ArcTanh[Tanh[x]] - x]` is `False` (`-I Pi` at
`x = 1 + 2 I`), and `True` under `Element[x, Reals]`.

**Inert calls are variables.** Before the pipeline runs, the builtin
replaces each distinct maximal subexpression whose head is not a symbol
(`Derivative[1][f][x]`) or names neither a builtin nor a `NumericFunction`
(`f[a]`, `C[1]`, a package's `Pair[...]`) with a fresh symbol, in the
expression and in the assumptions alike, and samples that symbol like any
other. So `PossibleZeroQ[f[a]]` and `PossibleZeroQ[C[1] - 1]` are `False`
and `PossibleZeroQ[f[a] - f[a]]` is `True`, as in the reference; until
v0.6127 such a call was never sampled and the test reported `True`. Two calls
share one symbol when they have the same head, the same arity, and arguments
that are *equal as values*, proved by the same procedure. Spelling is not the
key, so `PossibleZeroQ[f[2 (x + 1)] - f[2 x + 2]]` is `True`, while
`f[x] - f[y]` and `f[a] - g[a]` stay `False` (v0.6499).

**A malformed `Root` or `RootSum` is a variable too (pzqroot).** `Root` and
`RootSum` are builtins, so the sampler numericalises them. It can do that only
for a well-formed object: `Root[p &, k]` whose body `p` is a polynomial in `#1`
of degree `d >= 1` (the slot only under `Plus`, `Times` and non-negative integer
powers, with any slot-free coefficients) and an integer index `1 <= k <= d`, or
`RootSum[p, f]` with such a `p`. Any other one is abstracted to a fresh symbol
like an inert call. Before, it stayed symbolic at every sample point and the test
answered `True`. So `PossibleZeroQ[Root[-1 - s + s^3 &, 1] - 1]` is now `False`;
it has no slot, so it is the constant function. So are a `Root` whose slot sits
under a foreign head (`Root[pkg`tidyProducts[#^3 - # - 1] &, 1]`), one with an
out-of-range index, and `RootSum[g[#] &, f] - 3`. Equal objects share one symbol,
so `r - r` stays `True`. A parametric `Root[#^3 - a # - 1 &, 1]` is well formed
and is sampled through `a`.

**Inert integrals are linear (v0.6949).** Before that abstraction, every sum
has its inert definite integrals `Inactive[Integrate][g, {K, a, b}]` merged into
`Inactive[Integrate][Σ c_i g_i, {K, a, b}]`. Only integrals over the same
iterator are merged, and each coefficient `c_i` must be free of the dummy, which
may be `K` or an indexed `K[1]`. The merged integral is dropped when its
integrand is decided zero. Before the merge, a product over a sum that contains
such an integral is distributed one level.

So the Leibniz derivative of a characteristic quadrature,
`a (Cos[..] + Inactive[Integrate][f[K[1]], L]) + Inactive[Integrate][-a f[K[1]], L] - a Cos[..]`,
is `True`; before this change it was `False`, because each integral was read as
an independent atom. Integrals over different ranges stay independent.

The internal `zero_test_decide` used by the solvers is unchanged. A `List` is a
container, not such a call: its elements are abstracted one by one. (Read as
opaque, the clause list of a `Piecewise` -- `D[Floor[g], x]` is
`Piecewise[{{0, g > Floor[g]}}, Indeterminate]` -- became one sampled scalar,
and every sample printed `Piecewise::pairs` from inside a `PossibleZeroQ`,
tripping an enclosing `Check`; fixed 2026-11-28.) A `RootSum[p, fn]` whose
summand carries such a call is written out over its roots first,
`fn[Root[p, 1]] + ... + fn[Root[p, d]]`, because the call's argument runs over
the roots and no single symbol stands for it. Kept whole, the sum could not be
sampled and the test said `True` for `RootSum[1 + #^2 &, f[#] &] - 3`, and for
the residual of a "partial-fraction antiderivative" of `f[x]/(1 + x^2)` that
treated `f` as a constant. Now both are `False`, and
`RootSum[1 + #^2 &, f[#] &] - f[I] - f[-I]` is `True`. The same change means the
parameter lists of `HypergeometricPFQ` and `MeijerG` are sampled to numbers,
so their identities are actually tested; before, every sample of
`D[(2 x HypergeometricPFQ[{1/2, 1/2}, {3/2, 3/2}, -x^2])/Sqrt[Pi], x] - Erfc[x]/x`
was a non-numeric residue and the test said `True` for a wrong
antiderivative. A numeric head that declines at a large sample (its
parameter lists included, e.g. `HypergeometricPFQ[{0.5, 0.5}, {1.5, 1.5},
-4032.9]`) is a magnitude decline: the point is re-drawn from a smaller
shell, as for `PolyLog[2., -500.]`, instead of aborting the test. One honest
consequence: the Mellin-Barnes antiderivative of `BesselY[nu, x]^2` holds on
`Re x > 0` only, so its residual is `False` unrestricted and `True` under
`x > 0`.

**The exact rational stage runs only on rational functions (v0.6758).** The
`Together` ∘ `Cancel` normalisation decides an expression only when it is a
rational function over Q of its free symbols. On anything else (radicals, `I`,
transcendental atoms) both of its outcomes are downgraded to "unknown", so it
is now skipped there and the numeric ladder decides directly. A symbol-free
Cardano-root difference over `2^(1/3)`, `3^(1/6)`, `55^(1/3)` and `I` took
14 s in that stage before a 3 ms numeric verdict; it is now 3 ms end to end.
The cheap `Expand` attempt still runs first on every input.

**A residual that holds steady at a precision-honouring rung is a value
(v0.6584).** A residual below the machine "obviously non-zero" gate climbs the
precision ladder (200, 500 and 1000 bits). Until v0.6584, one that never
shrank was read as a cancellation zero unless the expression was algebraic,
which made `PossibleZeroQ[22/7 - Pi]` `True` (and with it `22/7 == Pi`).

The rule now distinguishes the two cases:
- **The rung honoured its precision**, meaning no machine real and no MPFR
  leaf far short of the rung. Then a plateau means either a genuine value or a
  cancellation deeper than that rung, so the ladder keeps climbing, and the
  top rung's noise floor decides. A plateau that only *lower* rungs agree on
  is no evidence: at |x| ~ 60, `1 - Tanh[x/2]^2` needs about 400 bits.
- **The rung was pinned**, meaning a head ignored the requested precision.
  Only this case keeps the old lenient verdict.

Two further fixes:
- **The deep-zero early exit** now requires the residual to sit below the
  floor of the rung that saw it shrink, not a fixed 2^-96 of scale. The machine
  residual of a constant within 2^-53 of zero is rounding noise, so
  `E^Pi - 239432496618343/10346816338556` (8.6 10^-29) had "shrunk" to its
  true value and was declared zero.
- **Constants with a tiny exact term.** A constant holding an exact term too
  small for the top rung to see against its scale (`I (Pi + 10^-400) - I Pi`)
  is read once at the precision that keeps every exact term.

**The magnitude of a logarithm is the logarithm of its argument's (v0.6577).**
The numeric stages compare a residual against an operand *scale*. `Log[a]`
used to be scored by the generic rule, as `|a|`, so `Log[43774]` (value about
2^3.4) sat 12 bits under a scale of 2^15.4. As a constant it never shrank up
the precision ladder, and it was read as a cancellation zero:
`PossibleZeroQ[Log[n]]` was `True` for every integer `n >= 43774`, and for
`Log[10^6]` and `Log[2^201]`. Solve's polynomial stage, which drops leading
coefficients that are hidden zeros, then turned `x Log[10^6] == 1` into "no
solution". The scale is now `log2(|ln|a|| + Pi)`, a bound on `|Log[a]|`.

**A non-zero reading must survive a doubling of the precision (v0.6744).** A
sample point that holds exponentials (`E^a`, or the hyperbolic and circular
functions, which are exponentials in other dress) can need far more precision
than the ladder's 1000-bit top rung. The antiderivative of
`2/(1 + E^(12 x))^(1/4)` contains `Log[g]` with
`g = 4 + 4 E^(12x) + E^(24x) - 4 Sqrt[1 + E^(12x)] - ...`. At x = -49.6, g is
`E^(24x) + ...`, about 2^-1720, built from operands of size 2^2. Every rung up
to 1000 bits read `D[F, x] - f` as `-f`, and their agreement is exactly the
evidence the ladder takes for a genuine value, so `PossibleZeroQ` rejected a
correct answer. This happened with Mathilda's, FriCAS's and Wolfram's answers
in the integration benchmarks. Now every FALSE at such a point is read again,
at a precision covering the point's exponential range and then at twice that,
doubling while the value still moves:
- if the residual falls by about the bits added, the point is a zero;
- if it holds, it is a genuine value;
- if the 8000-bit ceiling is reached first, the point is re-drawn, as an IEEE
  overflow is.

A FALSE decided this way costs two to four high-precision evaluations at one
point; a TRUE costs nothing extra.

**Uninformative sample points are re-drawn.** A sample whose value is
`Indeterminate` only through rounding (`Coth[63.9]` is exactly `1.0` in
doubles, so `(-1 + Coth[x])^(3/2)` in a denominator is `1/0`) is retried at the
higher rungs and, failing that, re-drawn from a smaller shell, like an IEEE
overflow; an `Overflow[]` / `Underflow[]` residue is re-drawn the same way.
Either used to abort the sampler to UNKNOWN on its first point, which the
builtin reports as `True` -- and the wrong-signed antiderivatives of
`Cosh[x] Coth[x]^2` and `Sinh[x]/Sqrt[Sinh[x]^2 - 49/16]` passed Integrate's
verifier. An expression with no informative point still ends UNKNOWN.

Pipeline (each stage exits early on a definite verdict):

0. **Exponential-combining normalisation** — when `expr` carries a
   constant-base exponential with a *non-linear* symbol-dependent
   exponent (`E^f` / `Exp[f]`, `f` super-linear in a free symbol), an
   `ExpandAll` pass distributes the sums so same-base exponentials become
   adjacent `Times` factors and collapse (`E^a · E^(-a) → 1`). This runs
   before the stages below and is value-preserving (the verdict is
   unchanged), but it removes the tiny·huge catastrophic cancellation that
   otherwise arises when a Gaussian `E^(-g)` and a compensating `E^(+g)`
   (e.g. from differentiating `Erf` of an imaginary argument) land in
   different summands — a shape that made the numeric ladder climb to 1000
   bits per sample and effectively hang. An *affine* exponent (`E^x`,
   `E^(I x)`) stays representable and is deliberately left untouched.
1. **Structural** — literal `0`, `Complex[0, 0]`, named non-zero
   constants like `Pi` are decided in O(1).
1a. **Generalized functions** (v0.6161, `src/zero_test_distrib.c`) — an
   expression in `DiracDelta`, `Derivative[k][DiracDelta]` and
   `HeavisideTheta` is decided as a **distribution**, before the inert-call
   abstraction (which would turn those atoms into free symbols). Pointwise
   sampling cannot decide one: `DiracDelta` vanishes at every sample point, and
   `HeavisideTheta` does not evaluate at a complex one.
   - Every atom's argument must be `c (t - a)` in one variable `t`, with `c` a
     non-zero real and `a` a real number; otherwise the stage declines.
   - Each `c(t) DiracDelta^(k)(t - a)` is **sifted** onto the basis
     `DiracDelta^(m)(t - a)`: `Sum[(-1)^j Binomial[k, j] c^(j)(a)
     DiracDelta^(k-j)(t - a), {j, 0, k}]`. Every basis coefficient must be zero.
   - The **regular part** is split at the `HeavisideTheta` breakpoints. On each
     interval every `Theta` is 0 or 1, and the analytic piece must be zero; an
     analytic piece that vanishes on an interval vanishes identically.
   - `False` if any coefficient or piece is non-zero; `True` if all are zero.
     So `Cos[t] DiracDelta[t - Pi] + DiracDelta[t - Pi]`, `t DiracDelta'[t] +
     DiracDelta[t]`, `HeavisideTheta[t - 1] - HeavisideTheta[t - 1]^2` and
     `HeavisideTheta[1 - t] + HeavisideTheta[t - 1] - 1` are `True` (all were
     `False`), and `DiracDelta[t - Pi]`, `t DiracDelta'[t]` stay `False`.
1b. **Structural non-zero certificate** — a sound, unconditional proof that
   `expr` is *not* identically zero, so it is decided `False` with no numeric
   sampling. The lever is that the exponential is entire and has no zeros
   (`E^z ≠ 0` for every complex `z`): a product of exponentials and finite
   non-zero constants is non-zero. Certified are a finite non-zero literal,
   a known non-zero constant, `Exp[_]` / `Power[E, _]`, `Power[b, _]` with `b`
   itself certified (`b ≠ 0 ⇒ b^e ≠ 0`), and `Times[…]` of certified factors.
   This closes a class the sampler cannot see — `c · E^f` with a symbol-
   dependent exponent (e.g. `-E^(-a x)`): `−a x` reaches `~10^3` at the
   sampler's moderate range, so `E` over/underflows at every point and the
   residual was mistaken for an identity (a `True` false positive). The
   certificate is unconditional, so its `False` also holds under any
   `Assumptions`.
2. **Rational normalisation** — `Together`, `Cancel`, `Expand` plus
   `is_zero_poly` decides every identity in `Q(x_1, …, x_n)` exactly.
   For a **pure rational function** of its free symbols (only exact
   rational coefficients, free symbols, and `Plus`/`Times`/integer
   `Power`), this normalisation is complete over `Q`, so a non-zero
   normalised numerator is a **rigorous** `False` — the exact realisation
   of the DeMillo–Lipton–Schwartz–Zippel guarantee, decided with no
   sampling and no probability of error (e.g. `x + y`, `(x + 1)/(x - 1)`).
   The `False` is trusted only under this pure-rational gate; a
   transcendental head treated as an opaque indeterminate (`Sin[2 x] -
   2 Sin[x] Cos[x]`) can look like a non-zero polynomial and so defers to
   the numeric sampler instead. `is_zero_poly` itself is FLINT-accelerated:
   the expanded expression is mapped to a packed `fmpq_mpoly` over its opaque
   generators (free symbols **and** maximal non-polynomial kernels such as
   `Log[x]`, `Sin[x]`, `x^x`) and settled with `fmpq_mpoly_is_zero`, replacing
   the classical `CoefficientList` recursion that re-expanded a large
   multivariate `Expr` at every level — an exponential fan-out on
   multi-generator inputs. The verdict is bit-for-bit the classical one (same
   generator set, exact rational arithmetic); FLINT declines back to the
   classical predicate only for coefficients it cannot model (an inexact real,
   an irrational constant such as `Pi`, or a `Complex` coefficient).
2b. **Exact trig/exp kernel** (`src/simp/simp_trigexp_zero.c`) — a rational
   function of one kernel `t = E^(I x)` (`Sin[k x]`, `Cos[k x]`, `Sec[k x]`,
   `E^(k I x)`, …; or `t = E^x` for the hyperbolic family), with parameters and
   opaque `x`-dependent subterms as further axes, is decided by exact rational
   point evaluation on a Nullstellensatz grid. A `True` is always sound. A
   `False` is trusted only when **no opaque `x`-dependent subterm** is present
   (v0.6161): the grid treats each one as an independent generator, but they
   can be algebraically dependent on each other or on the kernel. `E^(t/2)
   (E^((-1/2 - I) t) + E^((-1/2 + I) t)) - 2 Cos[t]` was reported non-zero that
   way; `Sqrt[Cos[t]]` is algebraic over the kernel field. With one present, a
   non-zero grid point defers to the sampler.
3. **Numeric precision ladder** — for closed-form numeric inputs,
   numericalize at machine precision. A residual that is a non-trivial
   fraction of the operand scale is a genuine non-zero (`False`); a
   smaller residual is ambiguous and the ladder is climbed (MPFR at
   200/500/1000 bits). The verdict is then read from the *shrinkage
   trend*: a true zero shrinks geometrically as bits are added, a
   genuine non-zero plateaus at its true value. A `False` from a high
   rung is trusted only once the residual has been observed to shrink —
   proof that the requested precision is honoured downstream — so a
   special function that silently stays at machine precision is not
   rejected by a high rung's tiny threshold. This is what lets deeply
   cancelling identities (e.g. `Gamma[x + 1] - x Gamma[x]`) survive.
   Once a residual has *both* shrunk geometrically and fallen far below
   any plausible cancellation floor, the identity is settled `True`
   without climbing the remaining (500/1000-bit) rungs — a decisive
   speed-up on large antiderivative round-trips (tens of thousands of
   leaves) that leaves every verdict unchanged.
   **A machine-precision "obvious non-zero" is confirmed up the ladder**
   (v0.6091). The gate measures the machine residual against the *top-level*
   operand scale, but cancellation can run deeper: in a Trager
   antiderivative's `Log[1 + 2x^4 + 2x^3 y + …]` the argument cancels at
   negative `x`, so an exact zero leaves a large machine residual, or a
   denominator rounds to exactly `0.0` and reads as a pole. Now:
   - **A machine non-zero is re-evaluated on the exact point** (v0.6161). A
     machine-real sample stays machine under `N`, so climbing on it made every
     MPFR rung a re-run of the machine one, and their agreement read as a
     stable non-zero. The point's reals are now made exact first.
   - **It stands only on the top two rungs.** A zero still falls by at least
     half the bits added between them; a genuine value holds. Agreement between
     lower rungs is no evidence: at `x^2 = 205`, `1/2 - Tanh[x^2]/2 ~ 1e-178`
     rounds to 0 at both 200 and 500 bits, so `Sech[x^2]^2 - 4 (1/2 -
     Tanh[x^2]/2)(1/2 + Tanh[x^2]/2)` sat at `1e-178` on both and was called
     non-zero (v0.6160 and earlier). The machine rung never vouches for itself.
   - **A point whose cancellation outruns the ladder is re-drawn.** If the top
     rung is still below its precision floor measured against the
     *structural* operand scale (which reaches inside every `Plus`), the point
     cannot tell a zero from a value: at `u ~ -355`, `1/2 + Tanh[u]/2 ~
     e^-710` is unchanged through 1000 bits. Such a point is treated like an
     IEEE overflow, an unrepresentable coordinate, and the sampler re-draws it
     from a smaller magnitude shell. A non-zero function is resolvably
     non-zero at the smaller-shell points, so this cannot hide one.
   - **A non-zero must read the same value twice.** A `False` off the top two
     rungs needs their values, not only their magnitudes, to agree to 2^-32.
     A cancellation the precision has not outrun reads as noise the size of
     the answer, which changes from rung to rung and can keep the same
     magnitude by accident. The residual of the ArcTan form of the antiderivative
     of `D[x + Log[-E^x + (1 + E^(3 x))^(1/3)], x]` is 0, and at `x = 63.7477`
     it reads 2.98 and 2.975 at 500 and 1000 bits (its terms are ratios of sums
     of size `2^560`). Such a point climbs on, doubling the precision up to
     8000 bits, and is decided there on the same evidence; one still unresolved
     at 8000 bits is re-drawn from a smaller shell (v0.6700).
   - **A residual that falls below the deep-zero floor**, or drops by 2^60
     over the ladder, is a zero.
   - **A machine-precision infinity** defers to the next rung. A genuine pole
     is infinite at every rung and stays `False`.
   - **Points on a real-axis branch cut are evidence** like any other. The
     principal values there count, so an identity that fails only on a cut,
     such as `Sqrt[(1 - x)/(1 + x)] (1 + x) - Sqrt[1 - x^2]` on `x < -1`, is
     `False`. A point is also evidence when the argument of a cut function is
     real (or, for `ArcTan`, `ArcCot`, `ArcSinh`, `ArcCsch`, purely imaginary) by
     value but computed through complex arithmetic, so that the component normal
     to the cut is rounding noise or a signed zero. The test reads that argument
     on the exact point at 200, 400 and 800 bits. Noise falls with the
     precision, by at least half the bits added at each step, and the argument
     is then projected onto the cut line (`b -> Re[b]`, or `b -> I Im[b]`) and
     the point is read at its principal value. A component that reads the same at
     two successive precisions is genuine, however small, and the computed value
     is kept: at `x = -1/3 + 178/10 I`, `-2 + E^x^2` has an imaginary part of
     `6.3*10^-139` (2^-458 of its size), and projecting it put the point on a
     removable singularity of the residual, so a correct antiderivative of
     `x (-2 + E^x^2)^(1/3) + ...` was `False`. A component that neither falls
     nor holds is ambiguous; a `False` there is re-drawn. Every cut
     function is projected, not only the radicals: a noisy `Sqrt[x]` moves
     `ArcTan[Sqrt[x]]` and `Log[1 + I Sqrt[x]]` across their cuts together, and
     projecting one of them alone read `D[F] - ArcTan[Sqrt[x]]` as `Pi` at every
     `x < -1`. With both radicands in exponential form, `Sqrt[Cot[x]]
     Sqrt[Tan[x]] - 1` is `-2` where `Tan < 0`, and is `False` (v0.6702; `True`
     before).
   - **Magnitudes are base-2 logarithms**, never doubles: the residual, the
     operand scale and every threshold. Read as a double, a value below
     `2^-1074` was 0 and a scale above `2^1024` was `Inf`, so
     `PossibleZeroQ[Pi/3^700]`, `PossibleZeroQ[Zeta[3] 10^400]`,
     `PossibleZeroQ[I Pi/10^20]` and `PossibleZeroQ[Exp[-10^4] - Exp[-10^4 -
     10^-20]]` were `True`. All are now `False`; `Exp[10^4] (Sin[Pi/7]^2 +
     Cos[Pi/7]^2 - 1)` and its tiny counterpart stay `True`.
   - **An exact machine zero is no baseline.** When the machine residual is
     exactly `0.` and the next rung (at full precision) is not, that rung is
     the baseline and the one above decides: `Exp[1 + 10^-20] - E` is `0.` at
     machine precision and `2.7 10^-20` at 200 bits, and was `True`.
   - **A constant still falling at the top rung** at a huge operand scale is
     read once more at `scale + 1030` bits (at most 65536), whose floor decides:
     `Exp[10^4] (Sin[Pi/7]^2 + Cos[Pi/7]^2 - 1) + 1`, which is 1, was `True`.
     A constant whose machine value overflowed to `Inf`/`NaN` is read on the
     MPFR rungs instead of returning undecided.
4. **Schwartz–Zippel** — for inputs with free symbols, substitute
   random **real** samples of moderate magnitude and recurse into the
   numeric stage, in two phases.
   **Sample distribution** (v0.6093):
   - **Magnitudes are log-uniform on [1/8, 64], both signs.**
   - **Why the old floor of 1 was wrong.** It rested on "an identity on
     [1, 64] holds everywhere", which is false for principal-branch
     expressions, since they are only piecewise analytic.
     `-Sqrt[x^4 - 1]/(x^3 + x^5)` differentiates to the integrand for
     |x| > 1 and to its negative for |x| < 1, and PossibleZeroQ called that
     zero.
   - **Why uniform draws were wrong.** They missed a failing interval like
     [-3.3, -0.4] half the time.
   - **Why the floor is 1/8 and not 0.** It keeps a genuine high-degree
     monomial out of the rounding band.
   **For all complex x:** `PossibleZeroQ[e, Assumptions -> Element[x,
   Complexes]]` samples `x` at complex points. This is the test the
   algebraic integrators (Trager, ParallelMixedTower) and the DDI stress
   harness apply: an antiderivative must hold off the real axis as well.
   The real axis is part of C and random complex draws never reach it, so
   such a test visits every sign orthant of the symbols at least 16 times,
   every other visit with the complex-domain symbols real (v0.6100; at most
   2048 machine-precision points): a failure on a real-axis branch cut that
   lives in one orthant, e.g. only where `a, b, c, d > 0` and on part of
   `x^2 < a`, is otherwise drawn about once per orthant and missed. The
   real visits cycle through four magnitude bands, `[1/8, 1/2)`, `[1/2, 1)`,
   `[1, 2)` and `[2, 2^b]` (v0.6104), so a failure on a short real segment
   such as `0 < x < 1` is always sampled. A
   real-domain test keeps its 24-per-symbol screen. A *screen* phase evaluates many points
   at machine precision only; any point that is *obviously* non-zero
   settles the test as `False` cheaply. This catches expressions that
   are identically zero on one real-analytic branch but non-zero on an
   adjacent one (e.g. `D[2 Sqrt[1 - Cos[x]], x] - Sqrt[1 + Cos[x]]`,
   zero on `(0, π)` but not `(π, 2π)`) — more sample *points*, spread
   across many periods of the moderate-magnitude range, defeat the
   coincidence. The machine rung evaluates in hardware doubles, without the
   working-precision raise that `N` applies to an expression with a
   non-dyadic rational coefficient such as `10/3`. That raise sent every
   screen point through ~119-bit MPFR, 85 ms a point on a 10k-leaf
   antiderivative residual. A doubtful point still climbs the MPFR rungs, so
   the screen loses nothing (v0.6111): 10 s -> 1 s, and with
   `Assumptions -> Element[x, Complexes]` (512 points) 60 s -> 7 s. A *confirm* phase then climbs the full precision ladder
   on a few points to reject cancellation-hidden small non-zeros before
   declaring an identity.

   At a huge operand scale (a cancellation of `1 - Tanh[x/2]^2` at `|x| ~ 34`
   loses ~100 bits) the machine verdict is not trusted and the point is
   re-evaluated up the ladder. The sample is drawn as a machine real, and a
   machine number stays one under `N`, so the climb uses the point's **exact**
   dyadic value. Otherwise every rung would recompute the same rounded point and
   read its noise as a plateaued non-zero. On the exact point every rung is
   climbed: a deep cancellation (about 400 bits at `|x| ~ 60`) can leave the first
   rungs at the same uncancelled value. The top two rungs decide: a residual still
   falling at least half as fast as the bits added is a zero (v0.593, v0.596). Half
   of a family of shifted `Tanh`-antiderivative round-trips
   (`D[F[x + k], x] - Cosh[x + k] Cosh[2 x + 2 k]`) came out `False` before.

   A sample point can land where the evaluator cannot reduce the expression to a
   number for a *magnitude* reason — either a symbol-dependent exponent overflows
   the numeric range (`E^(-100 t)` at a negative `t`, or `E^(x^2)` at a moderate
   `x`, evaluates to IEEE `±Inf`), or a numeric special function **declines** past
   its numeric window and returns its own unevaluated head on numeric arguments
   (`N[PolyLog[2, z]]` for `|z| >~ 300` → `PolyLog[2.0, z]`). Such a point carries
   no information, so it is **re-drawn from a successively smaller magnitude shell**
   (`|value|` capped at `2^6 → 2^4 → 2^2 → 2^1 → 2^0`, never below the
   `|value| >= 1` floor) until it falls back into the computable range; if every
   shell still fails it is skipped. This is what lets a nowhere-zero sum of
   widely-separated exponentials such as `E^(-10 t) + E^(-100 t)`, or a declining
   special-function residual such as `PolyLog[2, x^2] + 1`, decide `False` at a
   finite point. Previously the first such sample aborted the whole test to
   `UNKNOWN` (→ `True`), so the verdict was a wrong, draw-order-dependent `True`.
   The re-drawn classes are exactly these two — an IEEE overflow, and a residue
   built only from numeric-function (`NumericFunction`) heads on numeric arguments
   (a value a smaller argument can resolve); a symbolic residue from a genuinely
   *unimplemented* head still ends the test at `UNKNOWN` (→ `True`), and the draw
   stream for inputs that are neither out-of-range nor declined is unchanged.

   Sampling is on the real line by design: an analytic identity holding
   on a real interval holds on a complex neighbourhood (identity
   theorem), so real points confirm it, whereas complex samples cross
   branch cuts of `Log`/`Sqrt`/`ArcTan` (and blow up special functions
   like `Gamma`) where the symbolic identity legitimately fails,
   manufacturing false negatives. The draw stream is seeded
   deterministically from the input's structural hash, so the verdict
   is a **pure function of the input** — no run-to-run flakiness — and
   the user's `RandomInteger`/`SeedRandom` stream is left untouched.
   The trade-off is that an expression zero only on the reals but
   distinct on some complex branch (e.g. `Log[Exp[x]] - x` off the
   principal strip) reads `True` under these real-variable semantics.

   The identity theorem covers only *holomorphic* expressions, so a symbol
   that occurs inside a non-holomorphic head — `Conjugate`, `Re`, `Im`,
   `Abs`, `Arg`, `Sign` — is drawn at **complex** points instead (unless an
   assumption fact such as `Element[x, Reals]` or `x > 0` constrains it).
   `Conjugate[x] - x` and `Re[x] - x` vanish at every real `x`, and used to
   read `True`; they are now `False`, while genuine identities such as
   `Abs[x]^2 - x Conjugate[x]` stay `True`. Symbols that appear only in
   holomorphic positions keep the real draw, and an input with no such head
   draws exactly the same points as before.

   ```mathematica
   In[1]:= {PossibleZeroQ[Conjugate[x] - x], PossibleZeroQ[Re[x] - x]}
   Out[1]= {False, False}

   In[2]:= PossibleZeroQ[Conjugate[x] - x, Assumptions -> Element[x, Reals]]
   Out[2]= True
   ```

**Assumptions.** `PossibleZeroQ[expr, Assumptions -> assum]` tests `expr`
under `assum`, and an ambient `Assuming[...]` / `$Assumptions` scope is
honoured even for the one-argument form. Assumptions do **not** invoke
`Simplify` (`PossibleZeroQ` stays a self-contained numeric/structural test);
instead they **restrict the Schwartz–Zippel sampler to the assumed region**,
so an identity that holds only there is recognised. Per free symbol the
sampler reads a domain (`Element[n, Integers]` → integer draws,
`Element[z, Complexes]` or any `Re`/`Im` fact → complex draws, otherwise
real), a sign (`x > 0`, `x <= 0`), a finite range
(`-Pi/2 <= theta <= Pi/2`, which also lifts the usual `|value| >= 1` shell so
values near `0` are sampled), and real/imaginary-part constraints
(`Re[z] > 0`, `Im[z] == 0`). Facts it does not model (`!=`, `||`) are ignored
— a generic sample satisfies them almost surely. A fact that **couples two
symbols with an inequality** (`x > y`) cannot be folded into any per-symbol
region, so each drawn assignment is **rejection-sampled** into the feasible
region — re-drawn until it satisfies the coupling — before the point is tested.
This confines the sampler to the assumed half-space, so a piecewise identity
such as `Max[x, y] - x` under `x > y` is recognised (`True`) while a genuine
non-zero there (`Max[x, y] - y`, i.e. `x - y`) still reports `False`.
Correctness is soundness-only: the region may be under-sampled
(over-restriction is always safe) but never over-sampled, so a genuine non-zero
on the assumed region is still reported `False`
(`PossibleZeroQ[Sin[n Pi] + 1, Assumptions -> Element[n, Integers]]` is
`False`). Only a `True` verdict from the exact
`Q(x)` / trig-exp stages is trusted under assumptions — an unconditional
`False` can be wrong on the restricted region (`Exp[2 Pi I k] - 1` is
non-zero for continuous `k` yet zero for integer `k`), so constrained
sampling is the sole arbiter of `False`.

A sampled point that numericalizes to a pole (`Gamma` at a non-positive
integer → `ComplexInfinity`) is treated as a definite non-zero (`False`), not
`Unknown` — an infinite value is never zero. A *cancellation* of infinities
(`Gamma[x] - Gamma[x]` → `Indeterminate`) is not a pole and stays `True`.

*Assumption limitations.* Coupling *inequalities* between two symbols (`x > y`)
are honoured by rejection sampling (above), but the per-symbol sampler still
cannot express (i) a coupling *equality* (`x == y`, `a - b == 0`) — a
measure-zero variety the sampler can never draw, so such a fact conservatively
returns `True` (`Unknown`) rather than risking an unsound `False`, (ii) a
constraint on a *subexpression* rather than a bare symbol or its `Re`/`Im` part
(`Re[z^2] > 0`), or (iii) an identity in a special function whose value comes
from an integer-order *auto-evaluation the sampler does not trigger*
(`LegendreP`/`ChebyshevT`/`HermiteH` of a symbolic integer order — a
pre-existing sampler property, `True` even without assumptions). In cases (ii)
and (iii) the unmodelled fact is ignored, so the verdict falls back to the
unconstrained result.

Attributes: `Protected` (**not** `Listable`). The first argument is threaded
over a list manually, so `PossibleZeroQ[{a, b}, Assumptions -> assum]` maps
`assum` over each element while a *positional list* assumption
`PossibleZeroQ[expr, {x > 0, y > 0}]` is treated as a single conjunction
rather than being mis-threaded against the expression list.

```mathematica
In[1]:= PossibleZeroQ[E^(I Pi/4) - (-1)^(1/4)]
Out[1]= True

In[2]:= PossibleZeroQ[(x + 1)(x - 1) - x^2 + 1]
Out[2]= True

In[3]:= PossibleZeroQ[(E + Pi)^2 - E^2 - Pi^2 - 2 E Pi]
Out[3]= True

In[4]:= PossibleZeroQ[E^Pi - Pi^E]
Out[4]= False

In[5]:= PossibleZeroQ[2^(2 I) - 2^(-2 I) - 2 I Sin[Log[4]]]
Out[5]= True

In[6]:= PossibleZeroQ[Sqrt[x^2] - x]
Out[6]= False    (* fails for negative x or complex x off the cut *)

In[7]:= PossibleZeroQ[Sin[x]^2 + Cos[x]^2 - 1]
Out[7]= True

In[8]:= PossibleZeroQ[Sqrt[x^2] - x, Assumptions -> x >= 0]
Out[8]= True

In[9]:= PossibleZeroQ[Sin[n Pi], Assumptions -> Element[n, Integers]]
Out[9]= True

In[10]:= Assuming[Re[x] > 0, PossibleZeroQ[-x + Sqrt[x^2]]]
Out[10]= True

In[11]:= PossibleZeroQ[Log[Exp[z]] - z, Assumptions -> -Pi < Im[z] <= Pi]
Out[11]= True

In[12]:= PossibleZeroQ[Cos[n Pi], Assumptions -> Element[n, Integers]]
Out[12]= False    (* Cos[n Pi] == (-1)^n, never zero on the integers *)
```
- `False` for an equation, inequality or logical combination (audit PossibleZeroQ#3).

## $MachinePrecision, $MachineEpsilon, $MinMachineNumber, $MaxMachineNumber, $MaxNumber, $MinNumber
Read-only system constants describing the floating-point range and
granularity Mathilda was compiled against. Each is a `Protected` symbol
holding an `OwnValue`; attempts to redefine them emit
`Set::wrsym`.

- `$MachinePrecision`: number of decimal digits of precision in a
  machine-precision number. Derived from the platform's `DBL_MANT_DIG`
  (typically `53 Log[10, 2] ~ 15.9546` on IEEE 754).
- `$MachineEpsilon`: the gap between `1.0` and the next-larger
  machine-precision number. Equals `DBL_EPSILON`.
- `$MinMachineNumber`: the smallest normalized positive machine-precision
  number. Equals `DBL_MIN`.
- `$MaxMachineNumber`: the largest finite machine-precision number.
  Equals `DBL_MAX`.
- `$MaxNumber` / `$MinNumber`: the largest / smallest positive value
  representable at machine precision in the arbitrary-precision backend.
  In `USE_MPFR` builds these reflect MPFR's current emax/emin one step
  in from infinity / zero; without MPFR they collapse onto
  `$MaxMachineNumber` / `$MinMachineNumber`.

```mathematica
In[1]:= $MachinePrecision
Out[1]= 15.9546

In[2]:= $MachineEpsilon
Out[2]= 2.22045*^-16

In[3]:= {$MinMachineNumber, $MaxMachineNumber}
Out[3]= {2.22507*^-308, 1.79769*^308}

In[4]:= MachineNumberQ[$MaxNumber]   (* MPFR, not machine *)
Out[4]= False
```

**Machine numbers past the double range** (v0.6604; `docs/design/numeric_tower_review.md`).
A machine result that overflows or underflows a double is kept at machine precision
with MPFR's exponent range: a 53-bit MPFR. Such a value:
- reports `Precision` `MachinePrecision`, and prints like a machine real
  (`Exp[1000.]` is `1.97007*^434`; InputForm `1.970071114017047*^434` re-reads to the same
  value);
- is a machine Real again as soon as a numeric operation brings it back inside
  `[$MinMachineNumber, $MaxMachineNumber]`, so `MachineNumberQ[(1.*^308 10.)/1.*^10]` is `True`;
- past `$MaxNumber` is `Overflow[]` (`General::ovfl`), and below `$MinNumber` is
  `Underflow[]` (`General::unfl`; `-Underflow[]` for a negative value). An exact power
  past those bounds is the same (`2^(2^40 + 1/2)` is `Overflow[]`, `2^(-2^40)` is
  `Underflow[]`), as is `Gamma` past them (`N[Gamma[5000000000/3], 20]` is `Overflow[]`;
  only an integer <= 0 is a pole).

**Arithmetic on the surrogates** (the reference's rules, v0.6615 / v0.6617):
- `Underflow[]`: a machine factor makes the product that machine zero
  (`3. Underflow[]` is `0.`); an exact or arbitrary-precision factor leaves it, signed
  (`-3 Underflow[]` is `-Underflow[]`); an exact `0` gives `0`; an inexact term absorbs it
  (`1. + Underflow[]` is `1.`), an exact one does not; with `Overflow[]` the product is
  `Indeterminate`; `N[Underflow[]]` is `0.`. That holds for an `Underflow[]` the
  evaluation *produces* too (v0.6660): machine `N[Erfc[10^20]]`, `N[Sech[10^40]]` and
  `N[AiryAi[10^40]]` are all `0.`, whichever internal pass computed them, while
  `N[Erfc[10^20], 30]` keeps `Underflow[]` -- the reference's answers.
- `Overflow[]` (no sign): a numeric factor or term is absorbed (`2 Pi Overflow[]`,
  `Overflow[] + 1.` are `Overflow[]`), a symbolic one stays (`x Overflow[]`,
  `x + Overflow[]`); an exact `0` factor gives `0`; `Infinity`, `ComplexInfinity` and
  `Indeterminate` win (`Overflow[] - Infinity` is `-Infinity`).
- Powers: `Underflow[]^k` is `Underflow[]` and `Overflow[]^k` is `Overflow[]` for k > 0,
  each the other for k < 0; a machine exponent gives the machine `0.` where the value is
  below the range (`Underflow[]^0.5`, `Overflow[]^-0.5`).
- They are numbers (v0.6618): `NumericQ`, `NumberQ` and `InexactNumberQ` are `True`,
  and they sort by value among the numbers: `-Underflow[]` just below `0`,
  `Underflow[]` just above, and `Overflow[]` after every finite number (`x + Overflow[]`
  is `Overflow[] + x`).
- Comparisons: `+-Underflow[]` is nonzero and signed. `Underflow[] == 0` is `False`,
  `Underflow[] > 0` and `Positive[Underflow[]]` are `True`, and `Sign[-Underflow[]]` is `-1`.
  `Overflow[]` is unequal to every finite number but has no sign, so `Overflow[] > 1`
  and `Sign[Overflow[]]` stay unevaluated.
- `Abs[Overflow[]]` is `Overflow[]`, and `Chop[Underflow[]]` is `0`.
- `b^(+-Underflow[])` is `1 +- Underflow[]` by the sign of `Log[b]`, for an exact
  positive `b` (`E^Underflow[]` is `1 + Underflow[]`), and `1.` for a positive machine
  `b`. `b^Overflow[]` stays unevaluated.

Machine reals always print with a decimal point and the input syntax `*^`: `1.0*^15`,
`2.22045*^-16`, `100000.0`. Arbitrary-precision numbers print their exponent as `*^`
too (`N[10^50, 20]` is `1.0000000000000000000*^50`).

## $MinPrecision, $MaxPrecision

Bounds, in decimal digits, on the precision of every arbitrary-precision
number (v0.6597). Defaults: `$MinPrecision = 0` (no minimum), `$MaxPrecision =
Infinity` (no maximum). Both are user-settable, and work with `Block`.

**Features**:
- **One rule, everywhere.** Mathilda's arbitrary-precision numbers are fixed
  precision (the MPFR width is the precision), so the bounds bound that width.
  They are applied where every MPFR number is made (the constructors), so
  literals, arithmetic, functions, `N`, contagion, `SetPrecision` /
  `SetAccuracy` and `Compile`'s outputs all obey them.
- **Not machine numbers.** A machine double is not an arbitrary-precision
  number: `Block[{$MinPrecision = 30}, Precision[1.5 2.]]` is
  `MachinePrecision`. A 53-bit MPFR made by the machine-boundary policy (an
  overflowed machine result) is arbitrary precision and does obey them.
- **Requests are bounded** with a message: `N[x, p]` and `SetPrecision[x, p]`
  with `p > $MaxPrecision` use `$MaxPrecision` (`N::preclg`), with
  `p < $MinPrecision` use `$MinPrecision` (`N::precsm`).
- **Fixed-precision arithmetic.** `Block[{$MinPrecision = p, $MaxPrecision = p},
  ...]` makes every arbitrary-precision number exactly `p` digits.
- **N's extra precision** is bounded too: the adaptive re-evaluation never goes
  past `$MaxPrecision`.
- **Validation.** `$MinPrecision` must be a real `>= 0` and `<= $MaxPrecision`;
  `$MaxPrecision` a positive real or `Infinity` and `>= $MinPrecision`.
  Otherwise `::precset` is emitted and the old value kept. (`Block` sets the
  value without validation; an invalid value then acts as the default.)
- **When the bound applies.** A number is bounded when it is MADE. A literal is
  made when the input is parsed, so `Block[{$MaxPrecision = 20},
  Precision[1.5`40]]` is `40.` (the literal predates the Block), while
  `Block[{$MaxPrecision = 20}, Precision[1.5`40 + 0]]` is `20.`.
- An MPFR zero's width encodes its accuracy, so the bounds also bound a zero's
  accuracy.

```mathematica
In[1]:= Block[{$MaxPrecision = 20}, Precision[Sqrt[2.`30]]]
Out[1]= 20.

In[2]:= Block[{$MaxPrecision = 20}, N[Pi, 50]]
N::preclg: Requested precision 50 is larger than $MaxPrecision. Using current $MaxPrecision of 20 instead.
Out[2]= 3.1415926535897932385

In[3]:= $MaxPrecision = -3
$MaxPrecision::precset: Cannot set $MaxPrecision to -3; it must be a positive real number or Infinity, and >= $MinPrecision.
```

## $Version, $VersionNumber
Release identity of the running Mathilda. Both are read-only `Protected`
symbols holding an `OwnValue`; redefining them emits `Set::wrsym`.

- `$VersionNumber`: the Mathilda version as a `Real` (the single source of
  truth for the release; currently `0.019`).
- `$Version`: a string describing the running build. It is assembled
  **at compile time** and lists the Mathilda version followed by the
  versions of the libraries it was linked against — the C compiler, GMP,
  MPFR, FLINT, and any optional components that were compiled in (GMP-ECM,
  Raylib, the dense-LA backend, GNU Readline). Optional segments are guarded
  by the same build flags the makefile emits, so the string names only what
  is actually present.

```mathematica
In[1]:= $VersionNumber
Out[1]= 0.019

In[2]:= $Version
Out[2]= "Mathilda 0.019 (Apple LLVM 17.0.0, GMP 6.3.0, MPFR 4.2.2, FLINT 3.6.0, ECM 7.0.7, Raylib 5.5, Accelerate, Readline)"
```

## $System, $SystemID, $SystemWordLength
Platform identity of the running build. Both are read-only `Protected`
strings holding an `OwnValue`; redefining them emits `Set::wrsym`. They
describe the platform Mathilda was **compiled for** (detected by the
preprocessor), since binary compatibility is a property of the build.

- `$System`: a description in words separated by spaces.
- `$SystemID`: a short identifier of alphanumerics and dashes only. Systems
  with the same `$SystemID` are binary compatible, so the same external
  programs can be used. (Mathilda's `.mx` files do not depend on it: they can
  be read on any platform.)
- `$SystemWordLength`: the effective number of bits in raw machine words, that
  is, the length of a memory reference pointer (`CHAR_BIT * sizeof(void*)`):
  `64` on every current target, `32` on a 32-bit build.

| Build | `$System` | `$SystemID` |
|---|---|---|
| macOS, Apple silicon | `"Mac OS X ARM (64-bit)"` | `"MacOSX-ARM64"` |
| macOS, Intel | `"Mac OS X x86 (64-bit)"` | `"MacOSX-x86-64"` |
| Windows x64 | `"Microsoft Windows (64-bit)"` | `"Windows-x86-64"` |
| Windows ARM64 | `"Microsoft Windows ARM (64-bit)"` | `"Windows-ARM64"` |
| Windows 32-bit | `"Microsoft Windows"` | `"Windows"` |
| Linux x86-64 | `"Linux x86 (64-bit)"` | `"Linux-x86-64"` |
| Linux AArch64 | `"Linux ARM (64-bit)"` | `"Linux-ARM64"` |
| Linux 32-bit ARM | `"Linux ARM"` | `"Linux-ARM"` |
| other Linux | `"Linux"` | `"Linux"` |
| other | `"Unix"` | `"Unix"` |

```mathematica
In[1]:= {$System, $SystemID, $SystemWordLength}
Out[1]= {"Mac OS X x86 (64-bit)", "MacOSX-x86-64", 64}
```

Defined in `src/core.c`.

## $Notebooks, $FrontEnd, $CloudEvaluation, $KernelID, $KernelCount
Session-environment constants. Mathilda is a single kernel with no notebook
front end, no cloud and no parallel subkernels, so they hold the values a
standalone kernel reports. Packages test them to choose a code path; for
example, they evaluate in parallel only when `$KernelCount > 0`.

| Symbol | Value |
|---|---|
| `$Notebooks` | `False` |
| `$FrontEnd` | `Null` |
| `$CloudEvaluation` | `False` |
| `$KernelID` | `0` |
| `$KernelCount` | `0` |

All `Protected`. Defined in `src/core.c`.

## Inert front-end and box symbols
Mathilda has no notebook front end, so the following names have no
definitions. They are still `System`` symbols, so a package that mentions one
refers to the `System`` symbol rather than creating a private copy in its own
context. They stay inert: `RowBox[{"a"}]` evaluates to itself.

`Bold`, `Italic`, `FontSlant`, `BaseStyle`, `ButtonBox`, `ButtonData`,
`ButtonNote`, `ButtonFunction`, `URL`, `Evaluator`, `$FrontEndSession`,
`CurrentValue`, `CommonDefaultFormatTypes`, `FrontEndObject`, `CreateDialog`,
`ChoiceDialog`, `TextCell`, `DefaultButton`, `Modal`, `WindowTitle`,
`NotebookDirectory`, `SystemOpen`, `RowBox`, `SubscriptBox`, `SuperscriptBox`,
`SubsuperscriptBox`, `OverscriptBox`, `TagBox`, `SequenceForm`, `StyleForm`,
`DisplayForm`, `TableForm`, `Subscript`, `Superscript`, `Infix`, `LineBreak`,
`Labeled`, `Column`, `Grid`, `Spacings`, `Alignment`, `SpanFromLeft`,
`PageWidth`, `FormatType`, `Trig`, `Integral`.

The list is in `src/sym_names.c`, next to `Surd`.

Every head the parser can emit for a named operator character (`\[Wedge]` ->
`Wedge`, `\[CircleTimes]` -> `CircleTimes`, `\[Element]`, …, the class table in
`src/strings/named_char_class.inc`) is also interned as `System`` at startup.
Otherwise a package that defines `Wedge[x__] := ...` inside `BeginPackage` gets
a private ``Pkg`Wedge`` while `a \[Wedge] b` still parses to ``System`Wedge``,
and the infix form never reaches the package's rules (issue #125).

## $SystemMemory
The total physical memory of the machine, in bytes, as an integer (`sysctl
hw.memsize` on macOS, `sysconf` on Linux, `GlobalMemoryStatusEx` on Windows).
On a platform with no way to ask, it is left undefined rather than set to 0.
`Protected`. Defined in `src/meminfo.c`.

## $ProcessorCount
The number of processor cores available, as a positive integer: the logical
processors online (`sysctl hw.logicalcpu` on macOS,
`sysconf(_SC_NPROCESSORS_ONLN)` on Linux, `GetSystemInfo` on Windows). This
is the count the parallel kernels in the tree size their thread pools by, so
the two agree. It is read once at startup. A platform with no way to ask
reports `1`. `Parallelize` and the other parallel functions use it. `Protected`.
Defined in `src/meminfo.c`.

## ListQ, VectorQ, MatrixQ
Predicates for testing lists and their structures.
- `ListQ[expr]`: `True` if the head of `expr` is `List`.
- `VectorQ[expr]`: `True` if `expr` is a list, none of whose elements are themselves lists.
- `VectorQ[expr, test]`: `True` if `expr` is a list and `test` yields `True` for each element.
- `MatrixQ[expr]`: `True` if `expr` is a list of lists of the same length, with no deeper lists.
- `MatrixQ[expr, test]`: `True` if `expr` is a matrix and `test` yields `True` for each element.

## EvenQ, OddQ
- `EvenQ[n]`: `True` if `n` is an even integer.
- `OddQ[n]`: `True` if `n` is an odd integer.

## Positive
- `Positive[x]`: `True` if `x` is a positive real number; `False` if `x` is a
  manifestly negative real number, a non-real complex number, or zero.
- For non-numeric (`NumericQ`-false) arguments the expression is left
  unevaluated, so symbolic quantities flow through unchanged.
- Exact integers, rationals, and bigints are decided exactly; reals (machine and
  arbitrary-precision MPFR), and numeric expressions holding one, are
  classified by their numeric value.  An **exact** closed form (`Pi - 3`,
  `Zeta[3] - 1`, `Sqrt[2] + Sqrt[3] - Sqrt[5 + 2 Sqrt[6]]`) is never signed
  from a rounded value: its sign is certified by ball arithmetic, else by an
  MPFR-resolved comparison or the exact zero test, and left unevaluated when
  neither settles it.  A hidden zero is zero: `Positive[Sin[Pi/7]^2 +
  Cos[Pi/7]^2 - 1]` is `False` (Positive#1).  `Negative`, `NonNegative`,
  `NonPositive` and `UnitStep` share this certified sign.
- **Infinite quantities** are decided by their direction (v0.6144):
  `Positive[Infinity]`, `Positive[2 Infinity]` and `Negative[-Infinity]` are
  `True`; `Positive[-Infinity]` and `Positive[I Infinity]` are `False`;
  `Positive[ComplexInfinity]` stays unevaluated. `Negative`, `NonNegative` and
  `NonPositive` follow the same rule.
- Attributes: `Listable`, `Protected` — `Positive` threads element-wise over
  lists.

```mathematica
In[1]:= Positive[{1.6, 3/4, Pi, 0, -5, 1 + I, Sin[10^5]}]
Out[1]= {True, True, True, False, False, False, True}

In[2]:= Positive[{x, Sin[y]}]
Out[2]= {Positive[x], Positive[Sin[y]]}

In[3]:= Positive[Sqrt[-2]]
Out[3]= False
```

> **Packed arrays.** `Positive`, `Negative`, `NonNegative` and `NonPositive`
> read a packed list or an `NDArray` straight off the buffer. The answer is a
> list of `True`/`False`, which no buffer holds, so the result is an ordinary
> list. An `Indeterminate` element is unordered and takes the ordinary path,
> where it stays symbolic rather than answering `False`.

> **`Compile[]`.** All four lower for an `Integer` or `Real` operand as one
> comparison against zero (`x > 0`, `x < 0`, `x >= 0`, `x <= 0`), and over a
> rank-1 array as that comparison per element into a bool buffer — the same
> answer, element for element, as the interpreter's packed path. A complex
> operand declines to the interpreter (a complex register cannot promise the
> "genuinely non-real" that makes the interpreter answer `False`).

## Negative
- `Negative[x]`: `True` if `x` is a negative real number; `False` if `x` is a
  manifestly non-negative real number (including zero) or a non-real complex
  number.
- For non-numeric (`NumericQ`-false) arguments the expression is left
  unevaluated, so symbolic quantities flow through unchanged.
- Exact integers, rationals, and bigints are decided exactly; reals (machine and
  arbitrary-precision MPFR), symbolic constants, and numeric functions are
  classified by their machine-precision numeric value.
- Attributes: `Listable`, `Protected` — `Negative` threads element-wise over
  lists.

```mathematica
In[1]:= Negative[{1.6, 3/4, Pi, 0, -5, 1 + I, Sin[10^5]}]
Out[1]= {False, False, False, False, True, False, False}

In[2]:= Negative[{x, Sin[y]}]
Out[2]= {Negative[x], Negative[Sin[y]]}

In[3]:= Negative[1 - Pi]
Out[3]= True
```

## NonNegative
- `NonNegative[x]`: `True` if `x` is a real number that is positive or zero;
  `False` if `x` is a manifestly negative real number or a non-real complex
  number.
- For non-numeric (`NumericQ`-false) arguments the expression is left
  unevaluated, so symbolic quantities flow through unchanged.
- Exact integers, rationals, and bigints are decided exactly; reals (machine and
  arbitrary-precision MPFR), symbolic constants, and numeric functions are
  classified by their machine-precision numeric value.
- Attributes: `Listable`, `Protected` — `NonNegative` threads element-wise over
  lists.

```mathematica
In[1]:= NonNegative[{1.6, 3/4, Pi, 0, -5, 1 + I, Sin[10^5]}]
Out[1]= {True, True, True, True, False, False, True}

In[2]:= NonNegative[{x, Sin[y]}]
Out[2]= {NonNegative[x], NonNegative[Sin[y]]}

In[3]:= NonNegative[Pi - 3]
Out[3]= True
```

## NonPositive
- `NonPositive[x]`: `True` if `x` is a real number that is negative or zero;
  `False` if `x` is a manifestly positive real number or a non-real complex
  number.
- For non-numeric (`NumericQ`-false) arguments the expression is left
  unevaluated, so symbolic quantities flow through unchanged.
- Exact integers, rationals, and bigints are decided exactly; reals (machine and
  arbitrary-precision MPFR), symbolic constants, and numeric functions are
  classified by their machine-precision numeric value.
- Attributes: `Listable`, `Protected` — `NonPositive` threads element-wise over
  lists.

```mathematica
In[1]:= NonPositive[{1.6, 3/4, Pi, 0, -5, 1 + I, Sin[10^5]}]
Out[1]= {False, False, False, True, True, False, False}

In[2]:= NonPositive[{x, Sin[y]}]
Out[2]= {NonPositive[x], NonPositive[Sin[y]]}

In[3]:= NonPositive[1 - Pi]
Out[3]= True
```

## Identity
- `Identity[expr]` returns `expr` unchanged. Useful as a default callable in higher-order functions.
- Attributes: `Protected`.

```mathematica
In[1]:= Identity[x]
Out[1]= x

In[2]:= Identity[1 + 2]
Out[2]= 3

In[3]:= Map[Identity, {a, b, c}]
Out[3]= {a, b, c}
```

## InverseFunction
- `InverseFunction[f]` represents the inverse of `f`. `InverseFunction[Identity]`
  is `Identity`, `InverseFunction[InverseFunction[f]]` is `f`, and
  `InverseFunction[Composition[f, g]]` is `Composition[InverseFunction[g], InverseFunction[f]]`
  (audit Identity#2, Composition#1). Attributes `NHoldAll`, `Protected`.
- A named function with a principal inverse evaluates to it, from a table of
  inverse pairs read both ways: `Exp`/`Log`, the six trigonometric and six
  hyperbolic functions and their inverses (`InverseFunction[Sin]` is `ArcSin`,
  `InverseFunction[ArcCosh]` is `Cosh`), `Erf`/`InverseErf`, `Erfc`/`InverseErfc`;
  and one way, as pure functions, `Sqrt` (`#1^2 &`), `CubeRoot` (`#1^3 &`),
  `Log10` (`10^#1 &`), `ProductLog` (`#1 E^#1 &`). `InverseFunction[Exp][2]` is
  `Log[2]`.
- A one-variable pure function (`body &`, `Function[x, body]`,
  `Function[{x}, body]`) is inverted by `Solve[f[x] == y, x]`: with exactly one
  solution, the result is that pure function of `#1`
  (`InverseFunction[2 # + 1 &]` is `(-1 + #1)/2 &`). A solution valid on a
  condition of `y` alone (the range of `f`) or a periodic family `C[k]` is taken
  as the principal member, `C[k] -> 0` (`InverseFunction[Exp[#] + 1 &]` is
  `Log[-1 + #1] &`). Several solutions (`#^2 &`), none, or one that restates the
  question leaves `InverseFunction[f]` symbolic.
- A symbol whose whole definition is one unconditional rule `f[x_] := body`
  (or `f[x_] = body`) is inverted as `Function[x, body]` (issue #346):
  `f[x_] := 2 x + 1` gives `InverseFunction[f][7]` = `3`, `f[x_] := E^x` gives
  `Log[y]`. The rule is read from the symbol table. An inverse the user gave
  (`f /: InverseFunction[f] = g`) still wins; several rules, a condition, a
  restricted argument (`f[x_Real]`), more than one argument, a body that calls
  `f` itself, or a kernel (library) definition leave `InverseFunction[f]`
  symbolic.
- `f[InverseFunction[f][y]]` is `y` for any `f`, before `f`'s own rules run
  (`InverseFunction[f][f[y]]` is not simplified: `f` need not be one-to-one);
  a head that holds its argument is left alone.
- `InverseFunction[f][y]` with an inexact number `y` (machine, arbitrary
  precision, or complex) and no closed-form inverse is a numeric root of
  `f[x] == y` from `FindRoot` at the precision of `y`, starting at `y`, `0`,
  then `1`, accepted only when `f` at the root reproduces `y`; otherwise it
  stays unevaluated, quietly (`f[x_] := x + Sin[x]`:
  `InverseFunction[f][1.]` = `0.510973`).
- `D` uses the inverse-function rule on a symbolic inverse:
  `Derivative[n][InverseFunction[f]]` is `1/f'[InverseFunction[f][#1]] &`
  differentiated `n - 1` more times, so `D[InverseFunction[f][x], x]` is
  `1/f'[InverseFunction[f][x]]`.

## Composition
- `Composition[f1, f2, f3, ...]` represents the symbolic composition of the functions `f1, f2, f3, ...`. Applied to arguments, the composition acts innermost-first:
  `Composition[f, g, h][x, y]` -> `f[g[h[x, y]]]`.
- Attributes: `Flat`, `OneIdentity`, `Protected`.
- Algebraic simplifications applied automatically:
  - `Composition[]` -> `Identity`
  - `Composition[f]` -> `f`
  - `Identity` arguments are dropped: `Composition[f, Identity, g]` -> `Composition[f, g]`
  - Adjacent inverse pairs cancel: `Composition[f, InverseFunction[f]]` -> `Identity`, and similarly for the reverse order.
- Infix syntax: `f1 @* f2 @* ...` parses as `Composition[f1, f2, ...]` (precedence 625, left-associative). The `Flat` attribute then flattens any nested `Composition` calls produced by the parser.

```mathematica
In[1]:= Composition[f, g, h][x, y]
Out[1]= f[g[h[x, y]]]

In[2]:= f @* g @* h @ x
Out[2]= f[g[h[x]]]

In[3]:= Composition[f, Identity, g]
Out[3]= Composition[f, g]

In[4]:= Composition[f, InverseFunction[f]][x]
Out[4]= x

In[5]:= Composition[f, g] @* Composition[a, b]
Out[5]= Composition[f, g, a, b]
```

## RightComposition
- `RightComposition[f1, f2, f3, ...]` represents the composition of the functions applied
  left to right: `RightComposition[f, g, h][x, y]` -> `h[g[f[x, y]]]`.
- Attributes: `Flat`, `OneIdentity`, `Protected`.
- The same simplifications as `Composition`: `RightComposition[]` -> `Identity`,
  `RightComposition[f]` -> `f`, `Identity` arguments drop, adjacent `f` /
  `InverseFunction[f]` pairs cancel, and `InverseFunction[f /* g]` is
  `RightComposition[InverseFunction[g], InverseFunction[f]]`.
- Infix syntax: `f1 /* f2 /* ...` parses as `RightComposition[f1, f2, ...]`, n-ary even in a
  held expression. It binds one step looser than `@*` (ladder 7190 against 7200), so
  `f @* g /* h` is `RightComposition[Composition[f, g], h]`.
- `Compile[]` lowers an applied `RightComposition` wherever it lowers `Composition` (as the
  function argument of `Map`, `Nest`, `Fold`, ...), in the reversed order.

```mathematica
In[1]:= (f /* g /* h)[x]
Out[1]= h[g[f[x]]]

In[2]:= (f @* g /* h)[x]
Out[2]= h[f[g[x]]]
```

## ComposeList
- `ComposeList[{f1, f2, ..., fn}, x]` generates the list `{x, f1[x], f2[f1[x]], ..., fn[...f2[f1[x]]...]}`. The output has `n + 1` elements.
- Attributes: `Protected`.
- ComposeList builds the symbolic applications and lets the evaluator reduce them in the normal way, so it composes naturally with pure functions and explicit operator-style sequences.

```mathematica
In[1]:= ComposeList[{a, b, c, d}, x]
Out[1]= {x, a[x], b[a[x]], c[b[a[x]]], d[c[b[a[x]]]]}

In[2]:= ComposeList[{f, g}[[{1, 2, 1, 1, 2}]], x]
Out[2]= {x, f[x], g[f[x]], f[g[f[x]]], f[f[g[f[x]]]], g[f[f[g[f[x]]]]]}

In[3]:= ComposeList[{1 - # &, 1/# &}[[{2, 2, 1, 2, 2, 1}]], x]
Out[3]= {x, 1/x, x, 1 - x, 1/(1 - x), 1 - x, x}
```

## Print
- `Print[expr1, expr2, ...]` prints the expressions to stdout and returns `Null`.
- Supports `FullForm` and `InputForm` wrappers.

```mathematica
In[1]:= Print["Result: ", x + y]
Result: x + y
Out[1]= Null

In[2]:= Print[x + y // FullForm]
Plus[x, y]
Out[2]= Null
```


## Echo
Prints `>> expr` and returns `expr`.
- `Echo[expr]`
- `Echo[expr, label]` prints `>> label expr`.
- `Echo[expr, label, f]` prints `>> label f[expr]` and still returns `expr`.

**Features**:
- `Protected`.
- Printed through `Print`, so the rendering and per-line flush are `Print`'s.
- A call with 0 or more than 3 arguments emits `Echo::argb` and stays
  unevaluated.

```
In[1]:= Echo[{1, 2}, "sq:", #^2 &]
>> sq: {1, 4}
Out[1]= {1, 2}
```

## PrintTemporary
`PrintTemporary[expr1, ...]` prints like `Print` and returns `Null`. Mathilda
has no notebook front end that could remove the output afterwards, so it stays.
`Protected`.

## FullForm
- `FullForm[expr]` causes `expr` to be printed in its full internal form.
- `expr // FullForm` is a common shortcut.
- The directed infinities show as `DirectedInfinity`, as in the reference:
  `FullForm[{Infinity, -Infinity, ComplexInfinity}]` is
  `List[DirectedInfinity[1], DirectedInfinity[-1], DirectedInfinity[]]`, and
  `FullForm[I Infinity]` is `DirectedInfinity[Complex[0, 1]]` (internally they
  are the symbols and the products `Times[-1, Infinity]`; the text reads back
  to the same value). Other forms print `Infinity`.
- Not the reference's: a literal `1/2` is read as the number `Rational[1, 2]`,
  so `FullForm[Hold[1/2]]` is `Hold[Rational[1, 2]]` (the reference holds
  `Times[1, Power[2, -1]]`); and a chain of one comparison is read as
  `Inequality`, `FullForm[Hold[a < b < c]]` being `Hold[Inequality[a, Less, b,
  Less, c]]` (the reference's `Less[a, b, c]`), which every comparison
  consumer (`Reduce`, `NMinimize`, assumptions) reads.


## HoldForm
- `HoldForm[expr]` prints as the expression `expr`, with `expr` maintained in an unevaluated form.
- Has attribute `HoldAll` and `Protected`.
- It dissolves prior to printing but preserves the unevaluated `expr` it contains.

```mathematica
In[1]:= HoldForm[1 + 1]
Out[1]= 1 + 1
```
## Evaluate
Causes `expr` to be evaluated even if it appears as the argument of a function whose attributes specify that it should be held unevaluated.
- `Evaluate[expr]`

**Features**:
- `Protected`.
- `Evaluate` only overrides `HoldFirst`, `HoldRest`, and `HoldAll` attributes when it appears directly as the head of the function argument that would otherwise be held.
- `Evaluate` does not override `HoldAllComplete`.
- `Evaluate` works only on the first level, directly inside a held function. It does not penetrate into deeper subexpressions.
- Outside of held contexts, `Evaluate` acts as identity.
- `Evaluate` with any number of arguments other than one reduces to `Sequence`: `Evaluate[]` gives `Sequence[]` and `Evaluate[a, b]` gives `Sequence[a, b]`. The resulting `Sequence` then splices wherever it appears, so `Hold[Evaluate[]]` gives `Hold[]` and `Hold[Evaluate[1+1, 2+2]]` gives `Hold[2, 4]`.

```mathematica
In[1]:= Evaluate[1+1]
Out[1]= 2

In[2]:= Hold[Evaluate[1+1], 2+2]
Out[2]= Hold[2, 2 + 2]

In[3]:= Hold[Evaluate[1+1], Evaluate[2+2], Evaluate[3+3]]
Out[3]= Hold[2, 4, 6]

In[4]:= Hold[f[Evaluate[1+2]]]
Out[4]= Hold[f[Evaluate[1 + 2]]]

In[5]:= Hold[Evaluate[Sin[Pi/6]]]
Out[5]= Hold[1/2]

In[6]:= Hold[Evaluate[2^10]]
Out[6]= Hold[1024]

In[7]:= HoldForm[Evaluate[1+1]]
Out[7]= 2

In[8]:= Hold[Evaluate[Length[{a,b,c}]]]
Out[8]= Hold[3]

In[9]:= Evaluate[Head[{1,2,3}]]
Out[9]= List

In[10]:= Evaluate[]
Out[10]= Sequence[]

In[11]:= Hold[Evaluate[1+1, 2+2]]
Out[11]= Hold[2, 4]
```

## Trace
Records the expressions produced while evaluating `expr`, as a **nested** list
that mirrors the structure of the evaluation (as in the reference).
- `Trace[expr]`: Returns a `List` of the forms `expr` passes through. Each
  argument sub-evaluation that takes a step appears as a nested sublist, in the
  order it occurs, and the reassembled intermediate form (`f[evaluated_args]`,
  before the head's rule fires) appears as a step. Returns `{}` when `expr`
  needs no rewriting.
- `Trace[expr, form]`: The trace filtered to the steps whose expression
  matches the pattern `form` (structural match, as in `MatchQ`), keeping the
  nesting and dropping the sublists left empty: with `fac[n_] := n fac[n - 1];
  fac[1] = 1`, `Trace[fac[3], fac[_]]` is `{fac[3], {fac[2], {fac[1]}}}` and
  `Trace[2*3 + 1, _Integer]` is `{{6}, 7}`. `form` is held, so pattern
  literals such as `_Integer` or `f[_]` may be given directly. A step whose
  value is a list is a step, not nesting: `Trace[Range[3], _List]` is
  `{{1, 2, 3}}`. Returns `{}` when no step matches.
- `Trace[expr, s]` (a symbol): the evaluations that use rules for `s` -- each
  step whose head is `s`, with the form its rule rewrote it to:
  `Trace[fac[3], fac]` is `{fac[3], 3 fac[3 - 1], {fac[2], 2 fac[2 - 1],
  {fac[1], 1}}}`.
- `Trace[expr, form -> rhs]` (or `:>`): `rhs`, with `form`'s bindings, for each
  matching step: `Trace[fac[3], fac[n_] -> n]` is `{3, {2, {1}}}`.
- A step shows the call as its arguments evaluated, not as a builtin then
  rewrote it internally: `Trace[1.5 + 2]` is `{1.5 + 2, 3.5}` (it showed the
  coerced `1.5 + 2.0`).

**Features**:
- `HoldAll`, `Protected`. The argument is held so its rewrite sequence can be
  observed from the start.
- **Nested.** Evaluation semantics are unchanged — the collector merely observes
  the evaluator's own recursion. Argument and head sub-evaluations that take a
  step become sublists; a sub-evaluation that takes no step contributes nothing.
- **Automatic-rewrite steps are atomic.** A builtin's internal computation (e.g.
  `Range` folding) and `Listable` threading of the threaded elements are shown as
  a single rewrite, not decomposed — so `Range[10]` and `x^{1..10}` each appear
  as one step, matching the reference.
- Each step leaf is returned wrapped in `HoldForm` (printed transparently), so
  the result stays inert and does not re-evaluate.
- Not memoized: `Trace` bumps the evaluation clock once per call so an
  already-evaluated argument is still traced in full.
- Reentrant: `Trace` may appear inside a traced expression; the inner list is
  produced independently and appears to the outer trace as one reduced value.
- `TraceDepth` and arities other than 1 or 2 are not implemented; e.g.
  `Trace[expr, form, extra]` stays unevaluated.

```mathematica
In[1]:= Trace[1 + 1]
Out[1]= {1 + 1, 2}

In[2]:= Trace[5]
Out[2]= {}

In[3]:= Trace[2^3 + 4^2 + 1]
Out[3]= {{2^3, 8}, {4^2, 16}, 8 + 16 + 1, 25}

In[4]:= Trace[x^Range[10]]
Out[4]= {{Range[10], {1, 2, 3, 4, 5, 6, 7, 8, 9, 10}}, x^{1, 2, 3, 4, 5, 6, 7, 8, 9, 10}, {x, x^2, x^3, x^4, x^5, x^6, x^7, x^8, x^9, x^10}}

In[5]:= g[y_] := y^2; Trace[g[1 + 1]]
Out[5]= {{1 + 1, 2}, g[2], 2^2, 4}

In[6]:= Trace[1 + 2 + 3, _Integer]
Out[6]= {6}

In[7]:= Trace[Nest[f, x, 3], _f]
Out[7]= {f[f[f[x]]]}
```

## Inactive
Represents a head with evaluation of its own rules suppressed.
- `Inactive[f]` — an inert form of the head `f`.
- `Inactive[f][args...]` — evaluates `args` but does NOT fire `f`'s builtin/downvalues, so it stays symbolic.

**Features**:
- `Protected`.  Inertness is automatic: `Inactive[f][args]` is an unevaluated fixed point of a compound head (the head `Inactive[f]` carries no rule), analogous to `Derivative[n][f][x]`.
- Chief use: holding an integral inert.  `Inactive[Integrate][g, x]` never runs the integration cascade, so a non-elementary integrand (which would otherwise be expensive or non-terminating) is held instantly.
- **`D` applies the fundamental theorem of calculus** to an inactive integral WITHOUT evaluating it: `D[Inactive[Integrate][f, u], u]` = `f`.  (A different differentiation variable falls to the ordinary rules; an integrand free of it gives `0`.)  This lets an inert first integral verify by the implicit-function rule with no integration cost.
- `Activate` reverses it.

```mathematica
In[1]:= Inactive[Integrate][1/Sqrt[y Log[y] + 3], y]   (* held; no integration *)
Out[1]= Inactive[Integrate][1/Sqrt[3 + y Log[y]], y]

In[2]:= D[Inactive[Integrate][1/p[y], y], y]
Out[2]= 1/p[y]
```

## Activate
Reactivates inactive forms in `expr` (replaces `Inactive[h]` by `h`) and re-evaluates.
- `Activate[expr]`

**Features**:
- `Protected`.
- Reverses `Inactive`: `Activate[Inactive[Integrate][g, x]]` becomes `Integrate[g, x]` and evaluates.

```mathematica
In[1]:= Activate[Inactive[Integrate][2 y, y]]
Out[1]= y^2
```

## ReleaseHold
Removes `Hold`, `HoldForm`, `HoldPattern`, and `HoldComplete` in `expr`.
- `ReleaseHold[expr]`

**Features**:
- `Protected`.
- `ReleaseHold` removes only one layer of `Hold` etc.; it does not remove inner occurrences in nested `Hold` etc. functions.
- `ReleaseHold` traverses into subexpressions of `expr`, heads included, and strips any hold wrapper it finds, but does not recurse into the contents of the stripped wrapper: `ReleaseHold[Hold[f][x]]` is `f[x]` and `ReleaseHold[Hold[Hold[f]][x]]` is `Hold[f][x]`, as in the reference (v0.6014).
- When `expr` does not contain any hold wrappers, `ReleaseHold` acts as identity.
- `ReleaseHold` removes all standard unevaluated containers: `Hold`, `HoldForm`, `HoldComplete`, and `HoldPattern`.

```mathematica
In[1]:= Hold[1+1]
Out[1]= Hold[1 + 1]

In[2]:= ReleaseHold[Hold[1+1]]
Out[2]= 2

In[3]:= ReleaseHold /@ {Hold[1+2], HoldForm[2+3], HoldComplete[3+4]}
Out[3]= {3, 5, 7}

In[4]:= ReleaseHold[f[Hold[1+2]]]
Out[4]= f[3]

In[5]:= ReleaseHold[f[Hold[1+g[Hold[2+3]]]]]
Out[5]= f[1 + g[Hold[2 + 3]]]

In[6]:= ReleaseHold[Hold[Hold[1+1]]]
Out[6]= Hold[1 + 1]

In[7]:= ReleaseHold[Hold[Sin[Pi/6]]]
Out[7]= 1/2

In[8]:= ReleaseHold[{f[Hold[1+2]], g[HoldForm[3+4]]}]
Out[8]= {f[3], g[7]}
```

## HoldPattern
Keeps a pattern expression in unevaluated form while still allowing it to act as a pattern for matching.
- `HoldPattern[expr]`

**Features**:
- Attributes: `{HoldAll, Protected}`.
- `HoldPattern[p]` is equivalent to `p` in the pattern matcher; the matcher transparently unwraps a single-argument `HoldPattern` before matching, including for the width of an argument (v0.6137): `{HoldPattern[__]}` matches `{1, 2}` and `{HoldPattern[({1} | {-1})..]}` matches `{{1}, {1}}`, as in the reference.
- Useful on the left-hand side of rules and assignments, because those positions are normally evaluated before being used for matching. Wrapping in `HoldPattern` stops that evaluation and preserves the literal pattern shape.
- `HoldPattern` is removed by one layer of `ReleaseHold`.

```mathematica
In[1]:= HoldPattern[_+_] -> 0
Out[1]= HoldPattern[Blank[] + Blank[]] -> 0

In[2]:= a + b /. HoldPattern[_+_] -> 0
Out[2]= 0

In[3]:= Cases[{a -> b, c -> d}, HoldPattern[a -> _]]
Out[3]= {a -> b}

In[4]:= MatchQ[a + b, HoldPattern[_+_]]
Out[4]= True
```

## Unevaluated
Represents the unevaluated form of `expr` when it appears as the argument to a function.
- `Unevaluated[expr]`

**Features**:
- Attributes: `{HoldAllComplete, Protected}`.
- `f[Unevaluated[expr]]` passes `expr` to `f` as if `f` temporarily held that single argument; the `Unevaluated` wrapper is then stripped before `f`'s body runs, effectively yielding `f[expr]` with `expr` unevaluated.
- The wrapper is stripped **only in positions that would otherwise be evaluated** (non-held slots). Its purpose is to make an ordinary head hold an argument it would normally evaluate; stripping removes the wrapper but does **not** force evaluation of the exposed content for that one step, so `Length[Unevaluated[1+2+3]]` gives `3` (Length sees the held `Plus[1,2,3]`, not `6`).
- The wrapper is **not** stripped in a genuinely held slot — when `f` has `HoldAll`, or `HoldFirst`/`HoldRest` applies to that position — because the argument was never going to be evaluated: `Hold[Unevaluated[1+2]]` gives `Hold[Unevaluated[1+2]]`, and with `HoldAll` `f`, `f[Unevaluated[1+2]]` gives `f[Unevaluated[1+2]]`.
- The wrapper is likewise **not** stripped when the enclosing function has `HoldAllComplete` (e.g. `HoldComplete`, or `Unevaluated` itself).
- Stripping happens **after** `Sequence` flattening, so a `Sequence` directly inside `Unevaluated` survives into the argument slot (`Length[Unevaluated[Sequence[a, b]]]` gives `2`).
- Nested `Unevaluated` wrappers are stripped one layer per evaluation step.
- When no rule, builtin or attribute uses the call, the wrappers are put back,
  as in the reference: `f[Unevaluated[1 + 1]]` with `f` undefined stays
  `f[Unevaluated[1 + 1]]` (it evaluated to `f[2]` on the next pass),
  `Hold[Evaluate[f[Unevaluated[1 + 2]]]]` is `Hold[f[Unevaluated[1 + 2]]]`, and
  `FullForm[Unevaluated[1 + 1]]` shows `Unevaluated[Plus[1, 1]]`. A call that
  a rule or builtin does take gets the unevaluated argument
  (`g[x_] := x^2; g[Unevaluated[1 + 1]]` is `4`).
- As a top-level expression, `Unevaluated[expr]` evaluates to itself (because of `HoldAllComplete`).

```mathematica
In[1]:= Length[Unevaluated[Plus[5, 6, 7, 8]]]
Out[1]= 4

In[2]:= Length[Unevaluated[Sequence[a, b]]]
Out[2]= 2

In[3]:= Hold[Unevaluated[1+2]]
Out[3]= Hold[Unevaluated[1 + 2]]

In[4]:= SetAttributes[f, HoldAll]; f[Unevaluated[1+2]]
Out[4]= f[Unevaluated[1 + 2]]

In[5]:= HoldComplete[Unevaluated[1+2]]
Out[5]= HoldComplete[Unevaluated[1 + 2]]

In[6]:= Attributes[Unevaluated]
Out[6]= {HoldAllComplete, Protected}
```

## HoldComplete
Shields `expr` completely from the standard evaluation process.
- `HoldComplete[expr1, expr2, ...]`

**Features**:
- Attributes: `{HoldAllComplete, Protected}`.
- `HoldComplete` prevents argument evaluation, `Sequence` flattening inside its own arguments, `Unevaluated` wrapper stripping, and `Evaluate` from firing. `Evaluate` cannot override `HoldAllComplete`.
- Structural substitution (via `ReplaceAll`, `Replace`, `ReplacePart`, etc.) still descends into `HoldComplete` because substitution is not part of evaluation.
- `HoldComplete` is removed by one layer of `ReleaseHold`.
- `HoldComplete` is a milder form of `Unevaluated` at top level: `HoldComplete` always keeps the wrapper, while `Unevaluated` is typically stripped by the enclosing function.

```mathematica
In[1]:= Attributes[HoldComplete]
Out[1]= {HoldAllComplete, Protected}

In[2]:= HoldComplete[1+1, Evaluate[1+2], Sequence[3, 4]]
Out[2]= HoldComplete[1 + 1, Evaluate[1 + 2], Sequence[3, 4]]

In[3]:= HoldComplete[Sequence[a, b]]
Out[3]= HoldComplete[Sequence[a, b]]

In[4]:= HoldComplete[f[1+2]] /. f[x_] :> g[x]
Out[4]= HoldComplete[g[1 + 2]]

In[5]:= ReleaseHold[HoldComplete[Sequence[1, 2]]]
Out[5]= Sequence[1, 2]
```

## HoldAll (attribute)
An attribute that specifies that **all** arguments to a function are to be maintained in an unevaluated form.

A function with `HoldAll`:
- does not evaluate any argument,
- **still** flattens `Sequence[...]` appearing in its arguments (unless it also has `SequenceHold`),
- **leaves** `Unevaluated[...]` wrappers on its arguments intact — the position is held, so the wrapper has nothing to do and is not removed (unlike a non-Hold head, which strips it),
- can be overridden per-argument by an `Evaluate[...]` wrapper, which forces that argument to evaluate.

`HoldFirst` and `HoldRest` are the finer-grained variants (hold the first argument, or all but the first). `HoldAll` is the combination of both. `Hold`, `HoldForm`, `HoldPattern`, and pure `Function` are standard built-in heads that carry `HoldAll`.

```mathematica
In[1]:= Hold[1+1, 2+2]
Out[1]= Hold[1 + 1, 2 + 2]

In[2]:= Hold[Sequence[a, b], c]
Out[2]= Hold[a, b, c]

In[3]:= Hold[Unevaluated[1+2]]
Out[3]= Hold[Unevaluated[1 + 2]]

In[4]:= Hold[Evaluate[1+2], 3+4]
Out[4]= Hold[3, 3 + 4]
```

## HoldAllComplete (attribute)
An attribute that specifies that **all** arguments to a function are not to be modified or looked at in any way during evaluation. It is stricter than `HoldAll`.

A function with `HoldAllComplete`:
- does not evaluate any argument,
- does not flatten `Sequence[...]` that appears inside an argument,
- does not strip `Unevaluated[...]` wrappers inside its arguments,
- is not overridden by `Evaluate[...]` wrappers inside its arguments,
- does not apply any up-values associated with its arguments.

`HoldComplete` and `Unevaluated` are the two standard built-in heads that carry `HoldAllComplete`.

## Sequence
Represents a run of arguments that is automatically spliced into the argument
list of any enclosing function.
- `Sequence[e1, e2, ...]`

**Features**:
- Attributes: `{Protected}`.
- Splicing happens structurally during evaluation, before `Flat`/`Listable`/
  `Orderless`: `f[a, Sequence[b, c], d]` becomes `f[a, b, c, d]`.
- `Sequence[]` evaporates and `Sequence[e]` acts like the identity, so
  `{a, Sequence[b], c}` gives `{a, b, c}` and `{Sequence[], a}` gives `{a}`.
- A bare `Sequence[...]` with no enclosing function (including one stored in an
  `OwnValue`) is left as a `Sequence` object; it only splices at a call site.
- `Sequence` is the wrapper produced by `BlankSequence`/`BlankNullSequence`
  (`f[a, b, c] /. f[x__] -> x` gives `Sequence[a, b, c]`) and by `SlotSequence`
  (`##& [a, b, c]` gives `Sequence[a, b, c]`).
- Splicing is suppressed for heads carrying `SequenceHold` or `HoldAllComplete`.

```mathematica
In[1]:= f[a, Sequence[b, c], d]
Out[1]= f[a, b, c, d]

In[2]:= {a, Sequence[b], c, Identity[d]}
Out[2]= {a, b, c, d}

In[3]:= {a, b, g[x, y], h[w], g[z, y]} /. g -> Sequence
Out[3]= {a, b, x, y, h[w], z, y}
```

## SequenceHold (attribute)
An attribute specifying that `Sequence` objects appearing in the arguments of a
function are **not** automatically flattened out.

- `HoldAll` alone does *not* prevent splicing: `Hold[Sequence[a, b]]` gives
  `Hold[a, b]`.
- `SequenceHold` is what suppresses it: with
  `SetAttributes[h, {HoldAll, SequenceHold}]`, `h[a, Sequence[b, c]]` stays
  `h[a, Sequence[b, c]]`.
- `HoldAllComplete` implies `SequenceHold`.
- The assignment and replacement heads `Set`, `SetDelayed`, `Rule`, and
  `RuleDelayed` carry `SequenceHold`, so a definition can return a `Sequence`
  that splices only at the eventual call site — e.g.
  `splice[x_] := Sequence[x, x, x]; {a, splice[b], c}` gives `{a, b, b, b, c}`.

```mathematica
In[1]:= Hold[Sequence[a, b]]
Out[1]= Hold[a, b]

In[2]:= SetAttributes[h, {HoldAll, SequenceHold}]; h[a, Sequence[b, c]]
Out[2]= h[a, Sequence[b, c]]

In[3]:= splice[x_] := Sequence[x, x, x]; {a, splice[b], c}
Out[3]= {a, b, b, b, c}
```

## ReadProtected (attribute)
An attribute that hides a symbol's values from display. Since issue #170.

- `Definition[f]`, `ToString[Definition[f]]`, `Information[f]`, `?f` and `??f`
  show the usage message (if any), the attributes, the `Default[f]` values and
  `Options[f]`, never the own-, up-, down-, sub-, N- or Format values.
- Evaluation is unaffected, and so are `OwnValues[f]`, `DownValues[f]`,
  `UpValues[f]`, `SubValues[f]`, `NValues[f]`, `DefaultValues[f]` and
  `Options[f]`, which still read the rules back (as in the reference).
- `ClearAttributes[f, ReadProtected]` makes the values visible again; `Unprotect`
  does not touch it.
- **Documented difference.** No Mathilda builtin carries `ReadProtected`
  (the reference gives it to about 4100 System symbols, `I` and `Information`
  among them). Mathilda is open source, and `??Integrate` keeps showing every
  rule Mathilda has. `Attributes[ReadProtected]` is `{Protected}`.
- `FullDefinition` and `Save` do not exist in Mathilda. `DumpSave` saves the
  definitions of a `ReadProtected` symbol like any other.

```mathematica
In[1]:= g[x_] := x^2; Options[g] = {opt -> 1}; Default[g] = 7;
        SetAttributes[g, ReadProtected]; Definition[g]
Out[1]= Attributes[g] = {ReadProtected}

        Default[g] = 7

        Options[g] = {opt -> 1}

In[2]:= {g[3], DownValues[g]}
Out[2]= {9, {HoldPattern[g[x_]] :> x^2}}
```

## Locked (attribute)
An attribute that freezes a symbol's attributes. Since issue #170.

- `SetAttributes`, `ClearAttributes`, `Attributes[s] = ...`: refused with
  `Attributes::locked` ("Symbol s is locked."), setting `Locked` again too.
  `SetAttributes[s, {Locked, ...}]` on a symbol that is not yet Locked sets
  them all.
- `Protect[s]`, `Unprotect[s]`: return `{}` with `Protect::locked` (the
  reference uses the `Protect` tag for both).
- `ClearAll[s]`: `ClearAll::locked`, and nothing is cleared, values included
  (a Locked and Protected `s` gives `ClearAll::wrsym`). `Clear[s]` still
  clears the values of an unprotected `s`, keeping the attributes.
- `Remove[s]`: `Remove::rmlck` ("Symbol s is Locked and cannot be removed."),
  checked before `Protected`.
- `Block[{s}, ...]` / `Block[{s = v}, ...]`: stays unevaluated with
  `Block::lockv` / `Block::lockt`. `Table`, `Module` and `With` are unaffected.
- The values of an unprotected Locked symbol can still be assigned.
- Builtins carrying it, as in the reference (restricted to the ones Mathilda
  has): `False`, `I`, `List`, `Locked`, `Remove`, `Symbol`, `True`, `$Aborted`,
  `$System`, `$SystemID`, `$SystemMemory`, `$SystemWordLength`, `$TimeUnit`,
  `$Version`, `$VersionNumber`. `Unprotect[List]` is therefore `{}`, with
  `Protect::locked`.

```mathematica
In[1]:= SetAttributes[f, {Listable, Locked}]; SetAttributes[f, Orderless]
Attributes::locked: Symbol f is locked.
In[2]:= Attributes[f]
Out[2]= {Listable, Locked}
In[3]:= f[x_] := x + 1; f[2]
Out[3]= 3
In[4]:= Remove[f]
Remove::rmlck: Symbol f is Locked and cannot be removed.
```

## InputForm
- `InputForm[expr]` causes `expr` to be printed in a form suitable for input.
- **Layout of products** (v0.6133), as the reference writes it: factors are joined by an explicit
  `*` (`a*b`, `2*x`); a rational coefficient goes over the denominator (`x/2`, `(3*x)/4`,
  `(-3*x)/4`, `Pi/4`, `(a + b)/2`, `(a*b)/(c*d)`); a `-1/q` coefficient is written `-1/q*rest`
  (`-1/2*a`, `-1/2*(a*b)`); a lone reciprocal with an integer exponent is a power (`x^(-1)`,
  `-x^(-1)`, `x^(-2)`) while `2/x`, `a/b` and `1/Sqrt[x]` keep the quotient; a negated product is
  `-(a*b)`; a rational imaginary part is `I/2`, `(2*I)/3`, `-1/2*I`. `ToString[1/100 a + 5 x,
  InputForm]` is `"a/100 + 5*x"`. A machine real prints as its shortest round-trip digits
  with no precision mark (`-0.30102999566398114`), which reads back as a machine real (v0.6136).
  Until v0.6133 InputForm printed the standard layout
  (`1/100 a + 5 x`). The standard output form is unchanged.
- **Held nested products and sums keep their parentheses** (v0.6169), as in the reference:
  `HoldForm[a*b*(c*d)]`, `HoldForm[a + b + (c + d)]`, `HoldForm[a - (b - c)]`, `HoldForm[-(a*b)]`,
  `HoldForm[(25*NH)/27]`, `HoldForm[a*((b*c)/d)]`, while a lone quotient numerator stays bare,
  division being left-associative (`HoldForm[a/b/c]`). A complex coefficient is grouped with its
  numerator like a real one (`(I*x)/y`, `((2*I)*x)/y`, `I/y`). Before, `HoldForm[a - (b - c)]`
  printed as `a - b - c`, which reads back as a different value; FeynCalc's TeX-preview tests
  compare these strings. The standard form groups the same way (`a b (c d)`).
- **TeXForm writes a pure function in the language's own notation** (v0.6744): `Slot[n]` is `\#n`,
  a named slot `\#\text{name}`, `SlotSequence[n]` `\#\#n`, and `Function[body]` is `body\&`,
  parenthesised inside an operator. So `TeXForm[Root[#^3 + 2 &, 1]]` is `\text{Root}(\#1^{3}+2\&,1)`.
  A `Function` with named variables keeps its call form. Until v0.6744 these printed as calls,
  `\text{Function}(\text{Slot}(1)^{3}+2)`, and that is how every `Root` and `RootSum` in an
  `Integrate` answer read in the integration reports.
- **Derivatives are typeset in TeXForm and in the notebook's LaTeX alike** (v0.7371, issue #238).
  `Derivative[n][f]` is `f'` and `f''` for `n` = 1 and 2 and `f^{(n)}` from 3 on;
  `Derivative[n1, n2, ...][f]` is `f^{(n1,n2,...)}`; a call of one is followed by its arguments in
  the printer's own brackets. So `TeXForm[D[f[x, y], x]]` is `f^{(1,0)}(x,y)`,
  `TeXForm[Derivative[1][f]]` is `f'` and `TeXForm[Derivative[3][y][x]]` is `y^{(3)}(x)`; the
  notebook's TraditionalForm `latex` of `y''[x] + 3 y'[x]` is `3\,y'[x]+y''[x]` and its
  StandardForm `slatex` of `D[f[x, y], x, y]` is `\mathrm{f}^{(1,1)}{\left[\mathrm{x}, \mathrm{y}\right]}`.
  `Derivative[0][f]` is `f`. A function that is not a symbol is bracketed, `\left(\#1^{2}\&\right)'`,
  and so is a bare derivative raised to a power, `\left(f^{(3)}\right)^{2}`. A symbolic or negative
  order keeps the functional form. Both printers apply one rule (`latex_derivative_mark`,
  `src/print_latex.c`). Until v0.7371 the notebook LaTeX was the FullForm `Derivative[1][y][x]`, and
  TeXForm wrote partial derivatives as `\text{Derivative}(1,0)(f)(x,y)` and a third derivative as `y'''`.
- **TeXForm sets a solution set as an `aligned` block** (v0.7034, issue #147): a list whose
  every element is a non-empty list of rules, the shape `Solve` and `DSolve` return, is written
  one solution per line, aligned on the arrows, with no enclosing parentheses:
  `TeXForm[{{y[x] -> -x}, {y[x] -> x}}]` is
  `\begin{aligned}\n y(x)&\to -x \\\n y(x)&\to x \\\n\end{aligned}`. Several rules in one
  solution are separated by `, &`, so every arrow is an alignment point. Rows may differ in length.
  A matrix of anything else is still `\left(\begin{array}{c...}...\end{array}\right)`. Until v0.7034
  a solution set printed as a one-column matrix, centred and in parentheses.
- **TeXForm separates a factor that begins with a digit** by an explicit `\ `: math mode ignores
  spaces, so `2 3^x` is `2\ 3^{x}`, not `2 3^{x}` (which typesets as `23^x`; audit TeXForm#1).
- **A negative symbolic exponent goes in the denominator** (v0.6146), in InputForm, the standard
  form and TeXForm, as the reference writes it: `c x^(-n)` is `c/x^n`, `3^(x/2) 2^(-x)` is
  `3^(x/2)/2^x`, `a E^(-x)` is `a/E^x`, `a x^(-1.5 n)` is `a/x^(1.5*n)`. A lone negated power keeps
  the power: `-x^(-n)`. Until v0.6146 these printed with the power in the numerator
  (`c*x^(-n)`); the expression itself is unchanged.
- In the notebook front end, `InputForm` (and `FullForm`, `TeXForm`, `NumberForm`) suppresses
  typesetting and shows the printed text as code. Typesetting offers only the two typeset
  notations (`StandardForm`, `TraditionalForm`), so it has nothing to render these in; the kernel
  sends no LaTeX for a result carrying one of these heads, anywhere in the tree. `HoldForm` is the
  exception — it is transparent to both printers and its argument typesets as usual.
- Strings keep their quotes, with `"` and `\` escaped. An explicit `InputForm[...]` keeps them even
  inside `Print`, which otherwise prints strings as bare characters. `SeriesData` prints in its
  literal `SeriesData[...]` form.
- The wrapper is inert (`Head[InputForm[x]]` is `InputForm`); `ToString[expr, InputForm]` gives
  the same text as a `String`.

```mathematica
In[1]:= InputForm[{1, 1/2, "a", x}]
Out[1]= {1, 1/2, "a", x}

In[2]:= InputForm["say \"hi\""]
Out[2]= "say \"hi\""

In[3]:= InputForm[Series[Exp[x], {x, 0, 3}]]
Out[3]= SeriesData[x, 0, {1, 1, 1/2, 1/6}, 0, 4, 1]
```

## StandardForm
- `StandardForm[expr]` displays `expr` in Mathilda's own typeset notation: the language's names
  with brackets (`Sin[x]`, `Log[x]`, `Abs[x]`, `BesselJ[0, x]`), with fractions, powers, `Sqrt`
  radicals, sums and integrals still two-dimensional.
- It is the notebook's **default output form**, set in Arial. Every symbol is upright; `Pi` is
  π, `Infinity` ∞, and the constants `E` and `I` are the double-struck ⅇ and ⅈ (an integral's
  differential is ⅆ), so they stay distinct from variables named `e` and `i`. Other symbols print
  as their names: `Alpha` is the symbol Alpha, not α (that is `\[Alpha]`); `EulerGamma` and
  `C[1]` print as written.
- Operators are spelled as in the language: `x == 1`, `a && b`, `a || b`, `!a`, `a === b`,
  `a =!= b`, `a -> b`, `a :> b`, with ≠, ≤, ≥ for `!=`, `<=`, `>=`. A rational power stays a
  power: `x^(1/3)` is x with superscript 1/3, not a surd.
- **Fractions** (StandardForm and TraditionalForm alike) pull a negative coefficient's sign out
  in front and fold a rational coefficient's denominator into the fraction: `-4/(a + b)` is
  −4⁄(a+b), `-3/(2 (a + b))` is −3⁄(2 (a+b)). A sole factor in the numerator or denominator is
  grouped by the fraction bar and takes no brackets (`(a + b)/(c + d)`, `1/(1 + x)`); several
  factors side by side keep theirs (`a/(b (c + d))`).
- **Selectable output.** Part of a StandardForm result can be selected and reused as input:
  clicking selects the innermost subexpression under the pointer, clicking inside the selection
  widens it to the enclosing subexpression, and a drag selects the smallest subexpression covering
  it. Cmd/Ctrl+C (or *Copy Selection as Input* on the right-click menu) copies its InputForm —
  e.g. `Sqrt[2 + y]` out of `(1 + x)/Sqrt[2 + y]` — ready to paste into an input cell. The kernel
  makes this possible by tagging every subexpression of the StandardForm LaTeX with
  `\htmlData{mp=K}` and sending each one's InputForm alongside (`sparts` in the pipe protocol); a
  very large result (over 4096 subexpressions or 256 KB of part text) is sent untagged and is not
  selectable.
- `StandardForm` is a display wrapper (attributes `{Protected}`): inside `TraditionalForm[...]` it
  switches the notation back for its argument; as text it prints as `expr` itself (it is kept
  under `InputForm`, so the result still re-reads).

```mathematica
In[1]:= StandardForm[1 + 1]
Out[1]= 2

In[2]:= FullForm[StandardForm[Sin[x]]]
Out[2]= StandardForm[Sin[x]]

In[3]:= InputForm[StandardForm[x^2]]
Out[3]= StandardForm[x^2]
```

## TraditionalForm
- `TraditionalForm[expr]` displays `expr` in textbook notation: `sin(x)`, `ln(x)`, `e^x`,
  `x = 1`, `a ∧ b`, n-th roots as surds, `C[1]` as c₁ and Greek-named symbols as Greek letters.
  This is the notation the notebook used for every result before `StandardForm` became the
  default; it is set in KaTeX's math fonts.
- A display wrapper (attributes `{Protected}`): an outermost `TraditionalForm[...]` makes the
  notebook show the result in TraditionalForm; nested, it switches the notation for that
  subexpression only (`{Sin[x], TraditionalForm[Cos[x]]}`). As text it prints as `expr` itself,
  except under `InputForm`.
- Any typeset result can also be switched in place with the notebook's right-click *Convert To*
  menu (StandardForm, TraditionalForm, InputForm, FullForm, TeXForm, MathML).
- **View › Output Format** (InputForm, StandardForm, TraditionalForm) sets the form every result
  in the notebook is displayed in; StandardForm is the default. A result switched with its own
  *Convert To* keeps that choice. This is a display setting only: the kernel always sends all three
  forms, so changing it re-displays existing results without re-evaluating anything.

```mathematica
In[1]:= FullForm[TraditionalForm[x^2] + 1]   (* the wrapper survives arithmetic *)
Out[1]= Plus[1, TraditionalForm[Power[x, 2]]]

In[2]:= InputForm[TraditionalForm[Sin[x]]]
Out[2]= TraditionalForm[Sin[x]]

In[3]:= ToString[x^2, TraditionalForm]   (* not a ToString form *)
Out[3]= ToString[x^2, TraditionalForm]
```

## NumberForm
- `NumberForm[expr, n]` prints the approximate real numbers in `expr` to `n`-digit precision.
- `NumberForm[expr, {n, f}]` uses `n` significant digits with `f` digits to the right of the decimal point (the value is rounded to `n` significant figures, then shown with exactly `f` decimals).
- `NumberForm[expr]` uses the default options; machine reals show 6 significant digits.
- Works over integers, scalars, lists, matrices, and mixed symbolic expressions — every inexact real (and integer) inside `expr` is reformatted.
- It is an inert **print wrapper**: the head remains in the expression tree (`FullForm[NumberForm[1.23, 2]]` is `NumberForm[1.23, 2]`) and only changes how the wrapped expression is displayed. Because the head survives, an intervening `NumberForm` blocks evaluation of the surrounding expression (`10 NumberForm[1.23, 2]` stays `10 1.2`); assign a variable first if the result must remain computable.

**Options** (all except `ExponentFunction`/`ExponentStep` apply to integers too):

| Option | Default | Meaning |
|--------|---------|---------|
| `DefaultPrintPrecision` | `Automatic` (6) | significant digits for machine numbers when no `n` is given |
| `DigitBlock` | `Infinity` | number of digits between separators; a pair `{l, r}` sets the integer/fractional side independently |
| `ExponentFunction` | `Automatic` | function applied to the exponent; `Null` forces decimal form, an integer overrides the displayed exponent |
| `ExponentStep` | `1` | constrains exponents to multiples of this |
| `NumberFormat` | `Automatic` | function assembling `(mantissa, "10", exponent)` into the printed form |
| `NumberMultiplier` | `"*"` | string between mantissa and base in scientific form |
| `NumberPadding` | `{"", ""}` | left/right padding strings (alignment across the wrapped expression) |
| `NumberPoint` | `"."` | decimal-point string |
| `NumberSeparator` | `{",", " "}` | string inserted at `DigitBlock` breaks (`{integer, fractional}`) |
| `NumberSigns` | `{"-", ""}` | sign strings for negative/positive numbers |
| `ScientificNotationThreshold` | `{-5, 6}` | scientific form is used when the exponent is `< lo` or `>= hi` |
| `SignPadding` | `False` | whether padding is inserted after the sign rather than before it |

**Features**:
- `NHoldRest`, `Protected`. The first argument evaluates; the precision spec and options are held under numeric evaluation.
- A requested precision lower than the integer-digit count issues `NumberForm::reqsigz` and pads with zeros (`NumberForm[12345.6, 3]` is `12300.`).

```mathematica
In[1]:= NumberForm[N[Pi], 10]
Out[1]= 3.141592654

In[2]:= NumberForm[10^9, DigitBlock -> 3]
Out[2]= 1,000,000,000

In[3]:= NumberForm[{8.^5, 11.^7, 13.^9}, NumberFormat -> (Row[{#1, "e", #3}] &)]
Out[3]= {32768.e, 1.94872e7, 1.06045e10}
```
- A machine real shows at most 16 significant digits, its precision: `NumberForm[0.1, 20]` is `0.1` (audit NumberForm#1).

## Row
- `Row[{e1, e2, ...}]` displays the `ei` concatenated in a row; strings are shown without quotes.
- `Row[{e1, e2, ...}, s]` inserts the string `s` between successive elements.
- `Protected`. Used by `NumberForm`'s `NumberFormat` option to assemble a custom display.

```mathematica
In[1]:= Row[{"x", " = ", 5}]
Out[1]= x = 5

In[2]:= Row[{1, 2, 3}, ", "]
Out[2]= 1, 2, 3
```
- The separator may be any expression (audit Row#1). `OutputForm[e]` and `StringForm[...]` print as text (audit Print#1/#2).

## ToString
- `ToString[expr]`: returns a `String` containing the printed form of `expr` in `OutputForm`, as in the reference: strings appear as their characters, without quotes -- `ToString["hello"]` is `"hello"`, `ToString[{"a", 1}]` is `"{a, 1}"`. (Mathilda's `OutputForm` is linear: `ToString[1/2]` is `"1/2"`.)
- `ToString[expr, form]`: returns the printed form for the specified form. Supported forms are `OutputForm` (default), `InputForm` (strings quoted, with `\"` and `\\` escaped, so the result re-reads; `HoldForm` is kept, `ToString[HoldForm[1 + 1], InputForm]` is `"HoldForm[1 + 1]"`, and a held non-canonical product prints as written, `HoldForm[1*x]`; `Format[..., InputForm]` rules apply), `FullForm`, and `TeXForm` (strings as `\text{abc}`). `StandardForm` is accepted as an alias for `InputForm`.
- `ToString[expr, form, opts]` / `ToString[expr, opts]`: the options `FormatType -> form` (the same as the positional form) and `PageWidth -> n` (used by `FortranForm` and `CForm`: an expression wider than `n` is broken into continuation lines; the default is unbounded). `FortranForm`, `CForm` and `LeanForm` (Lean 4 syntax; see [formal-verification.md](formal-verification.md)) are accepted as forms.

**Features**:
- `Protected`.
- A machine real shows six significant digits, positionally down to `10^-5`
  and with `*^` beyond (the six-digit display form): `ToString[0.000012]` is
  `"0.000012"`, `ToString[0.0000012]` is `"1.2*^-6"`, `ToString[1.*^20]` is
  `"1.0*^20"`. A whole real keeps its `.0` (`"3.0"`): Mathilda's printed reals
  always carry a digit after the point (numeric-tower review C9a).
- `Not` and `Part` print in operator form, in every form but `FullForm`:
  `ToString[!a]` is `"!a"`, `ToString[Hold[a[[1]]]]` is `"Hold[a[[1]]]"`, and
  operands are parenthesised as the parser reads them back (`!(a && b)`,
  `(a + b)[[1, 2]]`, `!(!a)`).
- An unsupported form leaves the call unevaluated (e.g. `ToString[x, FooForm]` returns `ToString[x, FooForm]`), so a typo is visible at the call site rather than silently downgraded.
- `TeXForm` renders the generated constant `C[k]` (from `DSolve`, `Reduce`, `Integrate`) as the subscripted `c_k`, matching the reference: `ToString[C[1], TeXForm]` is `"c_1"`, and `ToString[C[10], TeXForm]` is `"c_{10}"` (single-character subscripts bare, longer ones braced). The same holds for the notebook LaTeX renderer.
- `TeXForm` sets the infix heads infix: `Rule` as `\to`, `RuleDelayed` as `:\to`, `Set` as `=`, `SetDelayed` as `:=`, `And`/`Or` as `\land`/`\lor`, the relations as `=`, `\neq`, `<`, `>`, `\leq`, `\geq`, `SameQ`/`UnsameQ` as `\equiv`/`\not\equiv`, `Not` as `\neg`, and a chained `Inequality` as the chain (`1<x<2`). `RuleDelayed` is deliberately distinguished from `Rule` — one glyph for both would make `a -> b` and `a :> b` indistinguishable once typeset, the same reason `SetDelayed` is `:=`. The notebook LaTeX renderer agrees, and additionally brackets a nested operator that binds looser than the one holding it (`(a || b) && c`, but not `a && b || c`).

```mathematica
In[1]:= ToString[x^2 + y^3]
Out[1]= "x^2 + y^3"

In[2]:= ToString[x^2 + y^3, FullForm]
Out[2]= "Plus[Power[x, 2], Power[y, 3]]"

In[3]:= ToString[x^2 + y^3, TeXForm]
Out[3]= "x^{2}+y^{3}"

In[4]:= ToString[{"a", 1}]
Out[4]= "{a, 1}"

In[5]:= ToString["a\"b", InputForm]
Out[5]= "\"a\\\"b\""
```

## FortranForm / CForm
- `FortranForm[expr]`: prints as Fortran source text for `expr`.
- `CForm[expr]`: prints as C source text for `expr`.

**Features**:
- `Protected`. Inert display wrappers: `FortranForm[x^2]` stays as it is and prints as `x**2`; `ToString[FortranForm[e]]` gives the text.
- Fortran: `x**2`, `f(x,y)`, `List(1,2)`, `(0,1)` for `I`, `a.eq.b`, `.ne.`, `.lt.`, `.le.`, `.gt.`, `.ge.`, `.and.`, `.or.`, `.not.`. C: `Power(x,2)`, `Complex(0,1)`, `==`, `!=`, `<`, `<=`, `>`, `>=`, `&&`, `||`, `!`, `a % b` for `Mod`, `a[i]` for `Part`. Both: `Sqrt(x)` for a square root, `1/x`, `1/Sqrt(x)`.
- Numbers as the reference writes them: a lone rational is its machine value (`2/3` is `0.6666666666666666`); a rational coefficient keeps its numerator and writes the denominator as a real (`a/100.`, `(-2*x)/3.`, `1/(2.*x)`), except `-1/q`, which is its value times the rest (`-0.5*x/y`); reals use the shortest round-trip digits with a trailing point when integral (`100.`) and scientific notation from `10^6` up and below `10^-5` (`1.e6`, `1.5e-7`); rational exponents are reals (`x**1.5`).
- A power with a negative exponent goes to the denominator inside a product (`y/x**2`, `(a*b)/(c*d**2)`) but keeps its exponent alone (`x**(-2)`).
- `Format[f[...], FortranForm] := rhs` (or `CForm`) display rules apply; plain `Format[f[...]] := rhs` rules do not.
- Written to a stream opened with `FormatType -> FortranForm` (see `OpenWrite`), or by `ToString[e, FormatType -> FortranForm, PageWidth -> n]`, an expression wider than the page is laid out as fixed-form Fortran: the first line starts in column 9 (8 spaces) and continuation lines start with `     -` and one more space than the nesting depth of the row being broken. Sums break after `+`/`-`, argument lists after `,`, and an over-long atom is split with `\`. `CForm` breaks the same way without the first-line prefix. Break points are chosen greedily: this matches the reference on sums at any depth (the shape generated code has), while at narrow widths the reference sometimes breaks before a parenthesised factor instead.

```mathematica
In[1]:= FortranForm[a/100 + 5 x + Sqrt[y]/z^2]
Out[1]= a/100. + 5*x + Sqrt(y)/z**2

In[2]:= CForm[x^2 + 2 I x == 0 && y >= 1]
Out[2]= Complex(0,2)*x + Power(x,2) == 0 && y >= 1

In[3]:= ToString[Sum[v[k], {k, 7}], FormatType -> FortranForm, PageWidth -> 40]
Out[3]= "        v(1) + v(2) + v(3) + v(4) + \n     -  v(5) + v(6) + v(7)"
```
- A rational becomes the nearest double (`1/10` is `0.1`), and an arbitrary-precision real shows the digits of its precision (`N[10^40, 20]` is `1.e40`) (audit FortranForm#1/#3).

## ToExpression
- `ToExpression[input]`: parses the string `input` as Mathilda input (`InputForm`) and returns the resulting expression after evaluation. Several statements on separate lines are evaluated in turn and the last result is returned.
- `ToExpression[input, form]`: uses interpretation rules corresponding to the specified form. `InputForm`, `FullForm`, and `StandardForm` are accepted.
- `ToExpression[input, form, h]`: wraps the head `h` around the parsed statements before they are returned to the evaluator. Using `h = Hold` produces an unevaluated `Hold[...]` wrapper, with one argument per statement.

**Features**:
- `Protected`, `Listable`. `ToExpression[{"1+1", "2+2"}]` evaluates to `{2, 4}`.
- **A non-string input** (v0.6015), as in the reference: an atom is its own
  value (`ToExpression[4]` is `4`, `ToExpression[x]` is `x`). Any other
  expression gives `ToExpression::notstrbox` and `$Failed`. With a format type,
  a non-string gives `ToExpression::notstr` and stays unevaluated.
- **Line breaks (InputForm, FullForm).** The input is a sequence of statements:
  - A line break after a complete expression ends that statement, whatever the next line starts with. `"a\n+b"` is `Hold[a, +b]`, and `"a\n// f"` is a syntax error.
  - An expression that is incomplete at the end of a line continues onto the next: `"1 +\n 2"` is `Hold[1 + 2]`. So does anything inside brackets: `"{a\n b}"` is `Hold[{a b}]`.
  - A `;` at the end of a line takes an implicit `Null`: `"a;\nb"` is `Hold[a;, b]`. A `;` chain on one line stays one `CompoundExpression`.
  - Each empty, blank or comment-only line between statements is a `Null` statement: `"a\n\nb"` is `Hold[a, Null, b]`. LF and CR each end a line, so a CRLF line break also yields a `Null`.
  - Input with no statement at all (`""`, `"\n"`) is `Null`.
- **StandardForm.** Line breaks are whitespace, and the whole string must be one expression: `"a\nb"` is `Hold[a b]`.
- Returns the symbol `$Failed`, with a `ToExpression::sntx` message, if the input has a syntax error.
- A non-string input or an unsupported `form` leaves the call unevaluated.

```mathematica
In[1]:= ToExpression["1+1"]
Out[1]= 2

In[2]:= ToExpression["1+1", InputForm, Hold]
Out[2]= Hold[1 + 1]

In[3]:= ToExpression["x+"]
ToExpression::sntx: Invalid syntax in or before "x+".
Out[3]= $Failed

In[4]:= ToExpression["a = 2\n b = 3", InputForm, Hold]
Out[4]= Hold[a = 2, b = 3]

In[5]:= ToExpression["x = 2\n y = x + 1"]
Out[5]= 3
```

- **Statement by statement.** Without a wrapper head, the statements of the
  string are parsed and evaluated one at a time. A `Begin["ctx`"]` or
  `BeginPackage` on one line therefore governs the symbols created by the
  lines after it. If a later statement has a syntax error, the result is
  `$Failed`, but the statements before it have already run. An abort or
  throw stops the read. `ToExpression[s, form, h]` only parses, wrapping
  every statement in `h`.
- Reading creates the statement's symbols (outside kernel module loads), so
  `ToExpression["v = Names[\"Global`*\"]"]` lists `v` itself.

## SyntaxQ
`SyntaxQ["string"]` gives `True` if the string reads as a sequence of complete,
syntactically valid statements, the way `ToExpression` reads it, and `False`
otherwise. Nothing is evaluated.
- `SyntaxQ[""]` is `False`. Whitespace alone, or a comment alone, is `True`.
- Newline-separated statements are accepted: `SyntaxQ["a=1\nb=2"]` is `True`.
- A non-string argument emits `SyntaxQ::string`. `Protected`.

```
{SyntaxQ["1+2"], SyntaxQ["1+"], SyntaxQ["f[x"]}    (* {True, False, False} *)
```
- `False` for an unterminated comment (audit SyntaxQ#1).

## Symbol
Refers to a symbol with the specified name, creating it if necessary.
- `Symbol["name"]`: returns the symbol named `"name"`.

**Features**:
- `Protected`.
- Every expression's `Head` matches `Symbol` for symbols; `x_Symbol` patterns therefore match any symbol.
- The string must satisfy the standard symbol-name syntax: each segment (separated by backticks) starts with a letter or `$`, followed by letters, digits, or `$`.
- A leading backtick (`Symbol["\`x"]`) makes the name relative to the current `$Context`. An embedded backtick (`Symbol["a\`x"]`) is treated as an absolutely-qualified name. A bare name is resolved through the standard `$Context` / `$ContextPath` rules.
- Invalid names emit `Symbol::symname` to `stderr` and leave the call unevaluated; non-string arguments also leave the call unevaluated.

```mathematica
In[1]:= Symbol["x"]
Out[1]= x

In[2]:= Head[%]
Out[2]= Symbol

In[3]:= {f[x], f["x"], f[2]} /. f[s_Symbol] :> g[s]
Out[3]= {g[x], f["x"], f[2]}

In[4]:= Symbol["a`x"]
Out[4]= a`x

In[5]:= Symbol["1x"]
Symbol::symname: The string "1x" cannot be used for a symbol name. A symbol name must start with a letter followed by letters and numbers.
Out[5]= Symbol["1x"]
```
- A name ending in a backtick is a context, not a symbol: `Symbol["`"]` issues `Symbol::symname` (audit Symbol#1).

## Context
Gives the current context, or the context of a symbol.
- `Context[]`: the current context (`$Context`).
- `Context[sym]` / `Context["name"]`: the context `sym` lives in.

**Features**:
- `Protected`, `HoldFirst`.
- A qualified symbol reports its prefix (`Context[a`b`x]` is `"a`b`"`).
- A bare symbol reports `"System`"` in four cases: builtins; kernel System
  symbols without a function definition (`Pi`, `Automatic`, `List`,
  `$Version`, `$Failed`, …); heads defined by the kernel's own `.m`
  modules, such as `DiracDelta`; and a new symbol first written with an
  explicit ``System` `` context. Otherwise it reports `"Global`"`.
  - **Explicit `System`` context** (issue #201). A name written with a context
    is created in that context: after ``System`MyTint = 1``, `Context[MyTint]`
    is `"System`"`, `Names["System`MyTint"]` lists it, and a package's private
    code that writes `MyTint` finds it (`System`` is on every `$ContextPath`).
    This holds for any spelling (``System`myTint`` too). Only a name that does
    not exist yet is created in `System``: a kernel symbol, or a `Global``
    symbol already written (even without a value), is not moved. Since
    `Global`` and `System`` symbols share bare names, ``System`x`` then refers
    to that existing symbol.
  - The module case is decided when the symbol is first defined inside a
    module load, and only for names spelled like System names (a leading
    capital or `$`). A module's lowercase pattern variables stay ordinary, and
    a scratch name the kernel interns (`x`, `t`) is `Global`` once you define it.
  - `Names` uses the same rule (`context_home`), so `Names["Global`*"]` in a
    fresh session lists no kernel symbols.
- New symbols, **including `$`-prefixed ones**, are created in `$Context`: inside
  `BeginPackage["P`"]` or `Begin["P`"]`, `$x = 1` creates ``P`$x`` (issue #104).
  System `$`-variables (`$RecursionLimit`, `$Assumptions`, …) still resolve to
  System. After `EndPackage[]` the short name `$x` finds ``P`$x`` via `$ContextPath`.
- `Context["name"]` resolves a bare name the way the parser does, through
  `$Context` and then `$ContextPath`: after `EndPackage[]`, `Context["f"]`
  reports the package context of an existing ``P`f``.
- **Search order for a bare name.** The contexts on `$ContextPath` are
  searched in order, and the first that already has the symbol wins; then
  `$Context`; otherwise the symbol is created in `$Context`. `Global`` takes
  part at its own position even though its symbols are stored under bare
  names: after `zz = 1`, appending `"Foo`Private`"` to the path and defining
  ``Foo`Private`zz`` leaves `zz` meaning `Global`zz`, while a context put
  *before* `Global`` (as `EndPackage` does) wins over it. So a symbol typed
  before a package loads does not hide the package's export of that name.
  Two deviations remain: a non-`Global`` `$Context` (inside `Begin`) is
  searched before the path, and `System``/`Mathilda`` names are found after
  the explicit path contexts. No `General::shdw` warning is emitted.
- `Context["name"]` for a name that does not exist emits `Context::notfound`
  and stays unevaluated.

**The `Mathilda`` context.** About 65 kernel builtins and variables have no
counterpart among the reference language's `System`` names. Examples are
`DataType`, `NDArray`, `ToNDArray`, `CompileDiagnostics`, `PDEClassify`, the
`Hypergraph*` family and `$SimplifyDebug`. They report `"Mathilda`"`.
- `Mathilda`` is on the default `$ContextPath`
  (`{"Global`", "Mathilda`", "System`"}`, after any loaded packages) and is
  listed in `$Packages`, so the names work bare at the top level.

**Kernel packages.** Some kernel functions are packages that the kernel reads
itself: `FullSimplify``, `SeparablePolynomialDecomposition`` and `Lean`` at
startup, and Integrate's method packages (`ParallelMixed``, `Trager``, ...)
when they are first needed. Their contexts are not put on `$ContextPath` or
`$Packages`, which list only what the user loaded. A fresh session's
`$ContextPath` is `{"Global`", "Mathilda`", "System`"}`.
- Their exported symbols still resolve by short name and print short:
  `Certify` is ``Lean`Certify``, and `Context[Certify]` is `"Lean`"`.
- A user's own `Global`` symbol of the same name comes first at the top level.
- Inside `BeginPackage` they are not visible, as before. A package that wants
  them asks for them, for example `BeginPackage["P`", {"Lean`"}]`.
- `Needs["Lean`"]` does not reload the package. It puts `Lean`` on
  `$ContextPath`, as asked.
- `Mathilda`Name` reaches the builtin from anywhere.
- `Needs["Mathilda`"]` is a no-op.

**Resolution inside a package.** `BeginPackage["P`"]` sets `$ContextPath` to
`{"P`", "System`"}`. A bare name then resolves to an existing symbol only if
its home context is visible, meaning it is current or on `$ContextPath`.
`System`` is always visible.
- Neither a `Global`` symbol (even one that has a value, or one the kernel's
  own `.m` code created) nor a Mathilda-only builtin is visible inside a
  package. A package's `x` or `DataType` is therefore a new ``P`x`` or
  ``P`DataType``, and defining it raises no `Set::wrsym`.
- After `EndPackage[]` the package symbol comes first on the path.
- `EndPackage[]` closes the innermost `BeginPackage` even when a
  `Begin["`Private`"]` inside it was never closed: the open `Begin` frames are
  unwound first, so `$Context` and `$ContextPath` return to their values before
  `BeginPackage` (EndPackage#1; it used to pop only the `Begin`). With no open
  package it issues `EndPackage::noctx`.
- A package that wants the kernel builtins asks for them:
  `BeginPackage["P`", {"Mathilda`"}]`.
- `BeginPackage["P`", {"need1`", ...}]` first calls `Needs` on each needed
  context not already loaded, as in the reference, so the package it names is
  read (or reported: `Get::noopen`, `Needs::nocont`), then sets the path to
  `{"P`", "need1`", ..., "System`"}`. A kernel package read by `LoadModule`
  orders its own loads and is left alone.
- `Begin["ctx`"]` without `BeginPackage` leaves the path unchanged, so
  `Global`` and `Mathilda`` stay visible.

```
In[1]:= BeginPackage["Test`"]; T1 = 137; $T2 = 42;
In[2]:= {Context[T1], Context[$T2]}
Out[2]= {"Test`", "Test`"}

In[3]:= EndPackage[]; {Context[$T2], Context[$Version], Context[Pi], Context[x]}
Out[3]= {"Test`", "System`", "System`", "Global`"}
```
- `Context["`x"]` resolves the relative name against `$Context` (audit Context#1). `Begin` rejects a context whose segments are not symbol names (`Begin::cxt`, audit Begin#1).

## $Context / $ContextPath
The current context, and the list of contexts searched for bare names (whose
symbols also print without their context).
- `$Context = "ctx`"`: new symbols are now created in `ctx``.
- `$ContextPath = {...}`, `AppendTo[$ContextPath, "ctx`"]`, and
  `Block[{$ContextPath = ...}, ...]` all take effect at once. So does
  `Begin`/`BeginPackage`/`End`/`EndPackage`.

**Features**:
- Ordinary, assignable symbols with no attributes, as in WL. Their OwnValues
  *are* the resolver's state; nothing is mirrored, so the symbols can never
  disagree with how names resolve and print.
- A `Set`/`SetDelayed` to anything other than a context string ending in
  `` ` `` emits `$Context::cxset`. Anything other than a list of such strings
  emits `$ContextPath::cxlist`. In both cases the old value is kept, and the
  assignment still returns its right-hand side. A `SetDelayed` is evaluated
  once and stored as a value.
- A value written some other way is read defensively: an invalid `$Context`
  reads as `"Global`"`, and invalid `$ContextPath` entries are skipped.
  `` System` `` is always visible.

```
In[1]:= Foo`bar = 1; AppendTo[$ContextPath, "Foo`"]; {Names["bar"], Hold[Foo`bar]}
Out[1]= {{"bar"}, Hold[bar]}
```

## Internal`ExceptionFreeQ
`Internal`ExceptionFreeQ[e1, e2, ...]` is `True` unless some `ei` contains
`Indeterminate`, an infinity (`Infinity`, `ComplexInfinity`, any
`DirectedInfinity`, or the bare symbol `DirectedInfinity`), `$Failed`, or an
`Overflow[]` / `Underflow[]` call (`src/internal_utils.c`, issue #127). The
search includes heads and held parts (`Hold[Infinity]` is not exception-free)
but not the atomic Association. Strings, `$Aborted`, `Missing[]` and a bare
`Overflow` symbol are not exceptions -- all as in the reference. `Protected`.

## Internal`PartitionRagged
`Internal`PartitionRagged[list, {n1, n2, ...}]` splits `list` into consecutive
sublists of lengths `ni` when those are non-negative integers adding up to
`Length[list]`, and otherwise stays unevaluated (`src/internal_utils.c`).
`Internal`PartitionRagged[{a, b, c, d, e, f}, {2, 3, 1}]` is
`{{a, b}, {c, d, e}, {f}}`. Each sublist is offered for packing. `Protected`.

## DeclarePackage
Declares that a package is to be loaded the first time one of its symbols is
used (`src/context.c`).
- `DeclarePackage["ctx`", {"name1", "name2", ...}]` (or a single name string):
  returns `"ctx`"`, puts `ctx`` at the front of `$ContextPath`, and creates the
  symbols `ctx`name1`, ... (a name that already carries a context is taken as
  given). The first evaluation of any of them -- alone or as the head of a call
  -- runs `Needs["ctx`"]` and then evaluates the symbol against what the
  package defined. When the package file is missing, `Get::noopen` and
  `Needs::nocont` are reported once and the symbols stay inert, as in the
  reference.
- Errors: `DeclarePackage::cxt` for an invalid context, `DeclarePackage::strs`
  for a second argument that is not a string or a non-empty list of strings;
  the call stays unevaluated.
- `Protected`.
- The trigger is a stub OwnValue,
  `ctx`name :> Internal`DeclarePackageLoad["ctx`", ctx`name]`, removed from
  every symbol of `ctx`` when any of them fires; it is visible in `OwnValues`
  (the reference uses a `Stub` attribute), and assigning to a symbol that is
  still stubbed replaces the stub without loading the package first (the
  reference loads, then assigns). A symbol that already has a definition gets
  no stub.

```mathematica
In[1]:= DeclarePackage["FreshTestPkg`", {"freshTestF"}]
Out[1]= "FreshTestPkg`"
In[2]:= freshTestF[1]
Get::noopen: Cannot open FreshTestPkg`.
Needs::nocont: Context FreshTestPkg` was not created when Needs was evaluated.
Out[2]= freshTestF[1]
```

## Needs
Loads a package once and makes its context available.
- `Needs["ctx`"]`: `Get["ctx`"]` unless `ctx`` is already in `$Packages`, then
  put `ctx`` at the front of `$ContextPath` (if it is not already on it).
- `Needs["ctx`", "file"]`: the same, but load `"file"` instead.
- `Needs["ctx`" -> "alias`"]`: load as above, keep `ctx`` **off**
  `$ContextPath`, and add `"alias`" -> "ctx`"` to `$ContextAliases`.
- `Needs["ctx`" -> None]`: load only; `$ContextPath` and `$ContextAliases` are
  left unchanged.

**Features**:
- `Protected`. Returns `Null`.
- Load-once: a context created by `BeginPackage` (from any file, or typed in)
  is listed in `$Packages`, and `Needs` does not read it again. `Get` always
  re-reads.
- `Get["ctx`"]` finds the file along `$Path` (see `Get`): ``"A`B`"`` is
  `A/B.m`, `A/B.wl`, `A/B/init.m`, `A/B/init.wl`, `A/B/Kernel/init.m` or
  `A/B/Kernel/init.wl`.
- The rule forms put back the `$ContextPath` the package's own `EndPackage`
  extended, so only the alias (if any) makes the context reachable.
- Messages, all through the Quiet/Check funnel:
  - `Needs::nocont` when the load does not create `ctx``. The value of the
    `Get` is returned (`$Failed`, after `Get::noopen`, when no file was found).
  - `Needs::cxt` for a string that is not a context name (`"NoTick"`,
    ``"`Rel`"``, ``"A``B`"``).
  - `Needs::cxru` for anything else at position 1, including a rule whose
    right side is neither a context string nor `None`.
  - `Needs::string` for a non-string file, `Needs::argt` for a wrong
    argument count. The call stays unevaluated.

```
In[1]:= Needs["MyPkg`"]; f[3]           (* MyPkg.m on $Path exports f *)
Out[1]= 9

In[2]:= Needs["Other`" -> "O`"]; O`g[2]  (* Other` is not on $ContextPath *)
Out[2]= 4

In[3]:= $ContextAliases
Out[3]= <|"O`" -> "Other`"|>
```

## $Packages / $ContextAliases
- `$Packages`: the contexts of the packages loaded in this session, most recent
  first. Starts as `{"System`", "Global`"}`. `BeginPackage["ctx`"]` moves
  `ctx`` to the front, so the bootstrap's `"FullSimplify`"` is listed too.
  `Needs` loads only contexts that are not listed.
- `$ContextAliases`: an `Association` of `"alias`" -> "ctx`"`, initially
  `<||>`. A name read as ``alias`rest`` resolves to ``ctx`rest``: the longest
  matching leading alias wins, ``alias`Private`x`` also maps, and an alias for
  ``System` `` canonicalises to the bare name. It is filled by
  `Needs["ctx`" -> "alias`"]` and is assignable (an `Association` or a `List`
  of rules; anything else reads as no aliases). Names without a backtick never
  consult it.

## Information
Returns a formatted string describing a symbol.
- `Information[symbol]` / `??symbol` &rarr; the usage message, then the
  attributes, every definition (OwnValues, UpValues, DownValues, SubValues,
  NValues, FormatValues, DefaultValues) and the options -- the lines
  `Definition[symbol]` displays. This is `LongForm -> True`, the default.
- `?symbol` &rarr; the quick help: the usage message alone. A symbol with no
  usage shows its definitions instead (as the long form), so no symbol loses
  sight of them. This is `LongForm -> False`.
- `?pattern` / `??pattern` (with `*` or `@`) &rarr; the list of matching names,
  as `Names["pattern"]`.

`?x` parses to `Information[x, LongForm -> False]` and `??x` to
`Information[x, LongForm -> True]`. A system constant's internal OwnValue
(`I` held as `Complex[0, 1]`) is not shown as a definition. A symbol with
nothing to show gives `No information available for symbol "x".`
For a `ReadProtected` symbol the definition lines are only the attributes,
`Default` values and options (issue #170); the usage message is still shown.
No builtin is ReadProtected, so `??Integrate` shows everything Mathilda has.

```mathematica
In[1]:= ?Range
Out[1]= Range[n]
	generates the list {1, 2, 3, ..., n}.
Range[n, m]
	generates the list {n, n + 1, ..., m - 1, m}.
Range[n, m, d]
	uses step d.

In[2]:= f[x_] := x^2; f::usage = "f[x] squares x."; SetAttributes[f, Listable];

In[3]:= ?f
Out[3]= f[x] squares x.

In[4]:= ??f
Out[4]= f[x] squares x.
Attributes[f] = {Listable}

f[x_] := x^2
```

At the REPL a help query prints its text verbatim (no quotes). The result is
the text as a string, so it can be tested structurally:

```mathematica
In[1]:= StringQ[Information[Sin]]
Out[1]= True

In[2]:= Head[Information[Plus]]
Out[2]= String
```

## Names
Gives a canonically sorted list of the names (as strings) of symbols in the
symbol table that match a pattern.
- `Names["string"]` &rarr; names matching the string pattern. Same list as
  `?string`.
- `Names[patt]` &rarr; names matching an arbitrary string pattern `patt`.
- `Names[{p1, p2, ...}]` &rarr; names matching any of the `p_i`.
- `Names[]` &rarr; every name in the symbol table.

A string pattern is matched against the **whole** name (anchored) and supports
two metacharacters:

| Metacharacter | Matches |
|---------------|---------|
| `*` | zero or more characters |
| `@` | one or more characters that are **not** uppercase letters |

Every other character (including the `` ` `` used in context prefixes) is
literal. A pattern element may instead be `RegularExpression["re"]`, matched
against the whole name via the PCRE2 engine; when Mathilda is built without
PCRE2 a `RegularExpression` pattern emits `Names::regavail` and stays
unevaluated. The result is always ordered so that `Names[patt]` is identical to
`Sort[Names[patt]]`.

**Context handling.** Each name is returned **the way it prints**: without its
context when that context is `$Context` or on `$ContextPath`, fully qualified
otherwise. So `Names["System`File*"]` gives `{"FileBaseName", …}`, not
`{"System`FileBaseName", …}`. What the pattern is matched against depends on
whether it names a context:

- A string pattern containing a `` ` `` (`"System`*"`, `"*`x"`) is split at
  its last backtick into a context part and a short-name part, matched
  separately against each symbol's context and short name. This is how
  `Names["System`*"]` enumerates every builtin. A `*` in the context part may
  span subcontexts (`"Tes*`f*"` and `"*`fun"` both find `Test`Private`fun`),
  but the short-name part never crosses a backtick, so `Names["Test`*"]` lists
  only the symbols of `Test`` itself, not those of `Test`Private``; use
  `"Test`*`*"` or `"Test`Private`*"` for those (issue #109).
- A `RegularExpression` that contains a `` ` `` (`"Foo`ba."`) is matched
  against the whole fully context-qualified name.
- A pattern without one (`"Sin"`, `"F*"`) names symbols the way they are typed.
  It is matched against the short name of symbols whose context is visible, so
  it never sees a symbol in a context that is off `$ContextPath`.

`Names["Foo`*"]` therefore gives `{"Foo`bar", …}` while `Foo`` is off the path,
and `{"bar", …}` inside `Begin["Foo`"]` or after `BeginPackage["Foo`"]`.
`Names["*"]` lists only the visible symbols; `Names[]` (or `Names["*`*"]`)
lists them all.

**Features**: `Protected`. All symbols are candidates. A symbol's home context
is `System`` when it is a builtin (or a kernel-interned System symbol) and
`Global`` otherwise, mirroring `Context[]`.

```mathematica
In[1]:= Names["List*"]
Out[1]= {"List", "ListPlot", "ListQ"}

In[2]:= Names["Ar@"]
Out[2]= {"Arg", "Array", "Arrow"}          (* @ stops at the uppercase in ArcSin *)

In[3]:= Names[RegularExpression["Si."]]
Out[3]= {"Sin"}

In[4]:= Names["System`FileS*"]
Out[4]= {"FileSize"}

In[5]:= Foo`bar = 1; {Names["Foo`*"], Names["bar"]}
Out[5]= {{"Foo`bar"}, {}}                    (* Foo` is not on $ContextPath *)
```
- Takes `IgnoreCase -> True` and any string pattern (`"Sin" | "Cos"`, `"ArcSin" ~~ __`) (audit Names#1/#2).

## MessageName
Associates a named text string (a "message") with a symbol, written with the
`::` operator.
- `symbol::tag` &rarr; `MessageName[symbol, "tag"]`; the tag is taken literally
  as a string.
- `symbol::tag = "text"` stores the message; later `symbol::tag` returns it.
- `symbol::usage = "text"` additionally registers `text` as the symbol's
  docstring, so `?symbol` / `Information[symbol]` display it. This is the
  idiomatic way to declare exported symbols in a `BeginPackage[...]` prologue.

- `symbol::usage` for a built-in function or a System symbol with no stored message is
  its docstring (v0.7397): `Sin::usage`, `MessageName::usage`. It was unevaluated, so
  `?Sin` printed the text while `Sin::usage` did not. A user symbol without a message
  stays unevaluated.

**Features**: `HoldFirst`, `Protected`. An unset message stays unevaluated and
prints in the `symbol::tag` form.

```mathematica
In[1]:= f::usage = "f[x] does a thing."; ?f
Out[1]= "f[x] does a thing."

In[2]:= f::adhoc = "custom note"; f::adhoc
Out[2]= "custom note"
```

## MemberQ

- `MemberQ[expr, form, -n]` searches levels 1 through `-n` (audit MemberQ#1).
- `MemberQ[list, form]`: Returns `True` if an element of list matches form, and `False` otherwise.
- `MemberQ[list, form, levelspec]`: Tests all parts of list specified by levelspec.
- `MemberQ[form]`: Represents an operator form of `MemberQ` that can be applied to an expression.

**Features**:
- `Protected`.
- Default option: `Heads -> False`.
- `form` can be a structural pattern.
- The first argument of `MemberQ` can have any head, not necessarily `List`.
- Returns immediately upon finding the first match.
- Standard level specifications are supported. The default value for `levelspec` in `MemberQ` is `{1}`.
- **Atomic literal forms scan directly** (2026-12-14). At the default level an Integer, String or Symbol form matches an element exactly when the two are identical, so the elements are compared without a match environment each (3.6x on a 10^4-element List). `MemberQ` is on the packed-array `AWARE`/`INT64_OK` lists: over a packed or visible rank-1 int64/float64 buffer such a form is answered on the machine words (an Integer equals an int64 element; a Real element never matches an exact or symbolic atom), and every other call materialises its packed arguments in the builtin. `MemberQ[Range[10^4], k]` for 10^4 values of `k`: 5.1 s -> 0.064 s (the reference: 9.5 s packed, 2.4 s unpacked). `Compile` lowers `MemberQ[v, k]` (int or real vector, Integer `k`) to a delegate of the same builtin (`ND_REDS`).

```mathematica
In[1]:= MemberQ[{1, 3, 4, 1, 2}, 2]
Out[1]= True

In[2]:= MemberQ[{x^2, y^2, x^3}, x^_]
Out[2]= True

In[3]:= MemberQ[{{1, 1, 3, 0}, {2, 1, 2, 2}}, 0, 2]
Out[3]= True

In[4]:= MemberQ[{{1, 1, 3, 0}, {2, 1, 2, 2}}, 0]
Out[4]= False
```

## FreeQ
Yields `True` if no subexpression in `expr` matches `form`, and yields `False` otherwise.
- `FreeQ[expr, form]`
- `FreeQ[expr, form, levelspec]`

**Features**:
- `Protected`.
- By default, explores levels `{0, Infinity}` and option `Heads -> True` is enabled (with an explicit level spec too).
- A level spec reads each bound on its own scale: a non-negative bound against the level, a negative one against minus the depth (v0.6139). `FreeQ[{f[0], 2}, 0, {0, 1}]` is `True`, as in the reference. Every node used to pass a `{0, n}` spec.
- `form` can be a structural pattern.
- A level spec takes `Infinity` in either slot (`{0, Infinity}`, `{2, Infinity}`), and a `Rule` in the third slot is an option, not a level spec: `FreeQ[f[g[a]], a, Heads -> False]` is `False` (v0.6081).
- A `Flat` call form is also found as a **subset** of a longer call on the same head, as `ReplaceAll` would rewrite it: `FreeQ[a f[1] f[2], x_f y_f]`, `FreeQ[a + b + c, a + b]` and `FreeQ[d ** a ** b ** c, a ** b]` are `False`; an ordered `Flat` head needs a contiguous run (`FreeQ[a && b && c, a && c]` is `True`). `MatchQ`, `MemberQ`, `Count`, `Cases` and `Position` stay whole-expression tests (v0.6081, issue #115).
- A `Rational` or `Complex` number is an atom whose head counts at the number's own level when heads are included, as in the reference: `FreeQ[I x, Complex]` and `FreeQ[f[1/2], Rational]` are `False`, `FreeQ[1/2, Rational, Heads -> False]` is `True`, and the number's parts are never visible (`FreeQ[f[1/2], 2]` is `True`). `MemberQ` with `Heads -> True` sees the head the same way. `Position`, `Count`, `Cases` and `DeleteCases` never see it (`Position[{I}, Complex]` is `{}`).
- A form that is an atom (a symbol, an integer or a string), a blank `_h` on a non-atomic head, or an `Alternatives` of those is searched at the default levels by a walk that compares interned names. No matcher call is made per node. `FreeQ[x, h1 | h2 | ...]` over a 300,000-node sum takes about 3 ms (50 ms before), and answers are unchanged. Every other form, and any level spec, uses the general walk (v0.6121).

```mathematica
In[1]:= FreeQ[{1, 2, 4, 1, 0}, 0]
Out[1]= False

In[2]:= FreeQ[{a, b, b, a, a, a}, _Integer]
Out[2]= True

In[3]:= f[c_ x_, x_] := c f[x, x] /; FreeQ[c, x]
In[4]:= {f[3 x, x], f[a x, x], f[(1 + x) x, x]}
Out[4]= {3 f[x, x], a f[x, x], f[x (1 + x), x]}
```

## LeafCount
Gives the total number of indivisible subexpressions in an expression.
- `LeafCount[expr]`

**Features**:
- `Protected`.
- Counts the number of subexpressions in `expr` that correspond to "leaves" on the expression tree.
- By default `Heads -> True` includes the head of expressions and their parts. With `Heads -> False`, it excludes them.
- Evaluates atoms like `Rational` and `Complex` based on their structural representation as functions.

```mathematica
In[1]:= LeafCount[1 + a + b^2]
Out[1]= 6

In[2]:= LeafCount[f[a, b][x, y]]
Out[2]= 5

In[3]:= LeafCount[{1/2, 1 + I}]
Out[3]= 7
```

## ByteCount
Gives the number of bytes used internally by Mathilda to store the expression.
- `ByteCount[expr]`

**Features**:
- `Protected`.
- Uses `sizeof()` in C and measures the internal AST memory allocation boundaries, dynamically capturing sizes of individual strings, symbols, allocated blocks, arrays, and expression structs.
- Counts the payload of leaf atoms that own out-of-node storage: `EXPR_BIGINT` (GMP limbs), `EXPR_NDARRAY` (the `dims[]` array plus the flat data buffer, sized by element count and dtype width), and `EXPR_MPFR` (significand storage, scaling with precision). For an `NDArray`, the buffer dominates, so `ByteCount` scales with the number of elements and the dtype's bytes-per-element.
- The walk is iterative, so an expression of any nesting depth is measured (`ByteCount[Nest[f, x, 200000]]` is an integer; audit ByteCount#1).
- A `SparseArray` counts its payload -- dims, the index pattern (row pointers
  and each stored entry's coordinates), the value buffer and the background --
  so the count grows with the stored entries (it was a flat 56).


## Hash
Gives an integer hash code for an expression.
- `Hash[expr]`
- `Hash[expr, type]`
- `Hash[expr, type, "format"]`

**Features**:
- `Protected` (not `Listable`: `Hash[{1, 2, 3}]` hashes the whole list, not element-wise).
- The argument is evaluated first, so `Hash[1 + 1]` equals `Hash[2]`.
- **The `"Expression"` type** (the default) is the 64-bit FNV-1a structural hash
  of `expr`'s internal representation. Like the reference's, this value is
  **implementation-defined**: it may differ between systems and between versions
  of Mathilda. Treat it as a stable key within one build, not a portable digest.
  The result is a non-negative integer, returned as a bigint when it exceeds
  `2^63 - 1`.
- **Digest types** (v0.7000, `src/hash_digest.c`, portable C99 with no library):
  - The types are `"MD5"`, `"SHA"` (SHA-1), `"SHA224"`, `"SHA256"`, `"SHA384"`,
    `"SHA512"`, `"SHA256SHA256"`, `"SHA3-224"`, `"SHA3-256"`, `"SHA3-384"`,
    `"SHA3-512"`, `"Keccak224"`, `"Keccak256"`, `"Keccak384"`, `"Keccak512"`,
    `"CRC32"` and `"Adler32"`.
  - A string hashes its UTF-8 bytes, and `ByteArray[{b1, …}]` hashes those
    bytes. Both give the reference's values exactly: `Hash["abc", "SHA256",
    "HexString"]` is `"ba7816bf…15ad"`.
  - Any other expression hashes the UTF-8 text of its `InputForm`. The reference
    hashes an undocumented internal serialisation instead, so those values
    differ from it.
  - `"MD2"`, `"MD4"`, `"RIPEMD160"` and `"RIPEMD160SHA256"` are valid in the
    reference but not built here. They stay unevaluated silently.
  - An unknown type is `Hash::invhash` and stays unevaluated.
- **Formats**, the third argument. A digest is read as a big-endian integer:
  - `"Integer"` (the default): that integer.
  - `"HexString"`: lowercase hex, two digits per byte.
  - `"HexStringLittleEndian"`: the bytes reversed.
  - `"DecimalString"`: base 10, zero-padded to the widest value of that size,
    which is 78 digits for 256 bits.
  - `"Base36String"`: minimal base 36.
  - `"Base64Encoding"`: standard base64 with padding.
  - `"ByteArray"`: `ByteArray[{b1, …}]`.
  - An unknown format is `Hash::uform` and stays unevaluated.

```mathematica
In[1]:= Hash[1 + 1] == Hash[2]
Out[1]= True

In[2]:= Head[Hash[{1, 2, 3}]]
Out[2]= Integer

In[3]:= StringLength[Hash["abc", "Expression", "HexString"]]
Out[3]= 16

In[4]:= FromDigits[Hash[5, "Expression", "HexString"], 16] == Hash[5]
Out[4]= True

In[5]:= Hash["abc", "SHA256", "HexString"]
Out[5]= "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"

In[6]:= Hash["abc", "CRC32"]
Out[6]= 891568578
```


## MemoryInUse
Gives the number of bytes of memory currently resident for the Mathilda process.
- `MemoryInUse[]`

**Features**:
- `Protected`.
- **This is the process resident set size, which is not the same quantity the reference
  reports.** The reference's `MemoryInUse[]` counts the bytes holding the current session's data —
  expressions, definitions, caches — and nothing else. Mathilda's also includes the binary,
  the shared libraries (GMP, MPFR, LAPACK, Readline, and Raylib on a graphics build), the
  stacks, and whatever the allocator is holding without having returned it to the system. On
  a freshly started kernel the reference's figure is small where this one is tens of megabytes of
  mapped libraries, so the two are **not interchangeable**.
- The difference is deliberate on both counts. Reporting session-data bytes exactly would
  mean routing every allocation in the tree through a counting wrapper — around 500 modules,
  all calling `malloc` directly today — and the result would still miss what the allocator
  retains. And RSS is the more useful number for the purpose that prompted this, a notebook
  status bar: it is what Activity Monitor and `top` show, so a user comparing them sees them
  agree.
- Reads `mach_task_basic_info` on macOS and `/proc/self/statm` on Linux, scaled by the actual
  page size rather than an assumed 4096.
- **Returns unevaluated** on a platform offering no way to ask, rather than reporting `0` — a
  zero would read as "no memory in use", which is false and looks entirely plausible in a
  status bar.
- `MemoryInUse[subkernel]` is not supported: there are no subkernels, so an argument returns
  unevaluated rather than being accepted and ignored.

```
In[1]:= MemoryInUse[]
Out[1]= 15335424

In[2]:= N[MemoryInUse[]/1024^2, 4]
Out[2]= 14.63
```

## MaxMemoryUsed
Gives the peak number of bytes resident for the Mathilda process over its lifetime.
- `MaxMemoryUsed[]`

**Features**:
- `Protected`.
- A genuine high-water mark from the operating system (`getrusage`'s `ru_maxrss`), not the
  largest value some earlier call to `MemoryInUse` happened to observe. That distinction is
  the point: a polled maximum misses any spike falling between two polls, and a status bar
  polling once a second would miss nearly every spike worth knowing about.
- The peak never decreases within a run, and `MaxMemoryUsed[] >= MemoryInUse[]` holds. The
  two are read from different OS counters (`getrusage` versus the per-task resident size), and
  Linux folds its high-water mark in lazily, so `ru_maxrss` can read a few pages below the
  live RSS. The peak is therefore clamped to the current resident size (v0.6039).
- **`ru_maxrss` is in different units on the two platforms** — bytes on Darwin, kilobytes on
  Linux — so it is scaled per platform. An unconverted use is wrong by a factor of 1024 on
  one of them while looking plausible on both.
- Its feature-test guard runs **opposite** to every other file in the tree. `ru_maxrss` is a
  BSD extension rather than POSIX (POSIX requires only `ru_utime` and `ru_stime`), so on
  Darwin defining `_XOPEN_SOURCE` selects the strict POSIX subset and *hides* the field —
  from the very macro every other module needs in order to see POSIX at all. So each platform
  gets the macro that widens *its* namespace: `_DARWIN_C_SOURCE` on macOS, `_DEFAULT_SOURCE`
  plus `_XOPEN_SOURCE` on glibc.

The returned value changes from run to run, so examples assert only structure:

```mathematica
In[1]:= Head[MaxMemoryUsed[]]
Out[1]= Integer

In[2]:= MaxMemoryUsed[] > 0
Out[2]= True
```

## TeXForm

- `HoldForm`, `TraditionalForm` and `StandardForm` are transparent (audit HoldForm#1, TraditionalForm#1).

**Wave 4 G8.** Strings and multi-letter symbols in `\text{}` escape the TeX special characters (`_ % & # $ { } ~ ^ \`); a Greek-letter symbol is its command (`\alpha`, `\Gamma`); a held (unevaluated) Integrate / Sum / Product / Limit is typeset as `\int_a^b f \, dx`, `\sum _{i=1}^n f`, `\lim_{x\to a} f`.

**Wave 5 G8.** Standard notations: `n!`, `\binom{n}{k}`, `\zeta (s)`, `J_n(x)` (and `Y`, `I`, `K`), `x_1` for `Subscript[x, 1]`, `f'(x)` for `Derivative[1][f][x]` (one or two primes, then `f^{(n)}`; see the derivative rule below), `a.b` for `Dot`. A rectangular list of lists is a matrix: `\left(\begin{array}{cc} 1 & 2 \\ 3 & 4 \\ \end{array}\right)`, one row per line.

## Out
`Out[n]`, written `%n`, is the value produced on output line `n`. `Out[]` and
`%` give the previous output. `Out[-k]`, written `%%…%` with `k` percent signs,
gives the output `k` lines back.
- The parser reads `%` as `Out[-1]`, `%%` as `Out[-2]` and `%n` as `Out[n]`. A
  negative argument is counted back from `$Line`.
- Values are stored in the interactive REPL and in notebook cells (pipe requests
  sent with `"cell": true`), one entry per statement. A result suppressed by `;`
  or equal to `Null` is still stored, so `%` finds it.
- A line with no stored value, or a non-integer argument, leaves `Out[n]`
  unevaluated. Batch evaluation keeps no history and sets no `$Line`: that
  covers `-file` scripts and plain pipe requests, such as the examples below.
  This keeps a long sweep from holding every result alive. In batch mode `%`
  and `Out[n]` stay symbolic.
- `Listable`, `NHoldFirst`, `Protected`.

```mathematica
In[1]:= FullForm[Hold[%]]
Out[1]= Hold[Out[-1]]

In[2]:= FullForm[Hold[%%%]]
Out[2]= Hold[Out[-3]]

In[3]:= Hold[%3] === Hold[Out[3]]
Out[3]= True

In[4]:= Attributes[Out]
Out[4]= {Listable, NHoldFirst, Protected}
```

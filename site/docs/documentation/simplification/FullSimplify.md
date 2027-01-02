# FullSimplify

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FullSimplify[expr]`**

tries a wide range of transformations on expr involving elementary and special functions and returns the simplest form it finds. FullSimplify\[expr, assum\] simplifies using the assumptions assum. It yields at least as simple a form as Simplify. Options: ComplexityFunction, TransformationFunctions, and TimeConstraint -\> {tLoc, tTot}.

## Examples (23)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (9)

```mathematica
In[1]:= FullSimplify[Gamma[x + 1]/Gamma[x]]
Out[1]= x

In[2]:= FullSimplify[LogGamma[x + 1] - LogGamma[x]]
Out[2]= Log[x]

In[3]:= FullSimplify[Erf[x] + Erfc[x]]
Out[3]= 1

In[4]:= FullSimplify[PolyLog[2, z] + PolyLog[2, -z]]
Out[4]= 1/2 PolyLog[2, z^2]

In[5]:= FullSimplify[Surd[x, 3]^3]
Out[5]= x

In[6]:= FullSimplify[Pochhammer[a, n]/Gamma[a + n]]
Out[6]= 1/Gamma[a]

In[7]:= FullSimplify[Log[Sec[x] + Tan[x]], -Pi/2 < x < Pi/2]
Out[7]= ArcTanh[Sin[x]]

In[8]:= FullSimplify[Log[Coth[x] - Csch[x]], x > 0]
Out[8]= -ArcCoth[Cosh[x]]

In[9]:= FullSimplify[a + Erf[x] + Erfc[x]]
Out[9]= 1 + a
```

### Scope (3)

```mathematica
In[10]:= FullSimplify[Log[Sec[x] + Tan[x]]]
Out[10]= Log[Sec[x] + Tan[x]]

In[11]:= FullSimplify[Log[Sec[x] + Tan[x]], Pi/2 < x < 3 Pi/2]
Out[11]= Log[Sec[x] + Tan[x]]

In[12]:= FullSimplify[Log[Tan[x/2]], 0 < x < Pi]
Out[12]= -ArcTanh[Cos[x]]
```

### Options (1)

```mathematica
In[13]:= FullSimplify[Gamma[x + 1]/Gamma[x], TimeConstraint -> {1, 5}]
Out[13]= x
```

### Applications (10)

The gamma recurrence, loaded only because Gamma appears

```mathematica
In[14]:= FullSimplify[Gamma[x + 1]/Gamma[x]]
Out[14]= x
```

An equal-complexity repackaging kept by the final consolidation sweep

```mathematica
In[15]:= FullSimplify[x Gamma[x]]
Out[15]= Gamma[1 + x]
```

Reflection pair Gamma[z] Gamma[1 - z] == Pi/Sin[Pi z]

```mathematica
In[16]:= FullSimplify[Gamma[1/3] Gamma[2/3]]
Out[16]= (2 Pi)/Sqrt[3]
```

Conjugate pair on the line Re z == 1

```mathematica
In[17]:= FullSimplify[Gamma[1 + I] Gamma[1 - I]]
Out[17]= Pi Csch[Pi]
```

The Beta function is rewritten through Gamma, then cancelled

```mathematica
In[18]:= FullSimplify[Beta[a, b] Gamma[a + b]]
Out[18]= Gamma[a] Gamma[b]
```

Complementary error functions inside a larger sum

```mathematica
In[19]:= FullSimplify[a + Erf[x] + Erfc[x]]
Out[19]= 1 + a
```

Dilogarithm duplication formula

```mathematica
In[20]:= FullSimplify[PolyLog[2, z] + PolyLog[2, -z]]
Out[20]= 1/2 PolyLog[2, z^2]
```

Real-log Gudermannian family with a positive coefficient split off

```mathematica
In[21]:= FullSimplify[Log[2 Sec[x] - 2 Tan[x]], -Pi/2 < x < Pi/2]
Out[21]= -ArcTanh[Sin[x]] + Log[2]
```

Assumptions reach the Simplify core

```mathematica
In[22]:= FullSimplify[(-1)^(2 n + 1) Gamma[n + 1]/Gamma[n], Element[n, Integers]]
Out[22]= -n
```

Limitation: only a literal +1 shift is matched

```mathematica
In[23]:= FullSimplify[Gamma[x + 2]/Gamma[x]]
Out[23]= x (1 + x)
```

## Implementation notes

**Algorithm.** `FullSimplify` is written in the Mathilda language as a
package (`BeginPackage["FullSimplify`"]`, helpers in
``FullSimplify`Private` ``), loaded eagerly at startup. It is a wrapper around
`Simplify`. `Core[expr, opts]` splits trailing `Rule` options from the single
positional assumption. A relevance engine, `Relevant[expr]`, then collects
every symbol that appears in `expr` as a head or atom
(`Cases[expr, _Symbol, {0, Infinity}, Heads -> True]`). For each one it calls
`Ensure[h]`, which consults the manifest `ModuleFile[h]` and `LoadModule`s
that family's identity library the first time the head is seen. It returns
the union of the unary transformation functions the libraries registered
through `RegisterTransforms[h, {f...}]`. The call that follows is
`Simplify[expr, assum, TransformationFunctions -> {Automatic, relevant...,
user...}, ComplexityFunction -> cf]`. Keeping `Automatic` preserves the
whole built-in Simplify pipeline, so the result is never more complex than
`Simplify`'s. A final `Consolidate` sweep applies each relevant identity
once more to the Simplify result and keeps the first rewrite whose score
(`SimplifyCount` or the user `ComplexityFunction`) does not rise. That is
how equal-complexity repackagings such as `x Gamma[x] -> Gamma[1 + x]`
survive the strict-improvement search.

**Identity libraries.** `gamma.m`, triggered by `Gamma`, `LogGamma`,
`PolyGamma`, `Pochhammer`, `Beta` and `Factorial`, holds the `+1`
recurrence, its raising form `z Gamma[z] -> Gamma[z+1]`, and three pair
rules that fire only when both gammas sit in one `Times`. Reflection
`Gamma[z] Gamma[1-z] -> Pi/Sin[Pi z]` is guarded by `!IntegerQ[z]`. The
conjugate pairs `Gamma[1±I b]` and `Gamma[1/2±I b]` are matched through
`PossibleZeroQ[u - Conjugate[v]]`. `Pochhammer`, `Beta` and `Factorial`
are rewritten to Gamma. `erf.m` gives `Erf + Erfc -> 1`; `polylog.m` gives
the dilogarithm duplication `PolyLog[2,z] + PolyLog[2,-z] -> PolyLog[2,z^2]/2`;
`powerradical.m` gives `Surd[x,n]^n -> x`. `logexp.m` (v0.340), triggered
by `Log`, is the real-log antiderivative (Gudermannian) family:
`Log[Sec ± Tan] -> ±ArcTanh[Sin]`, `Log[Csc ± Cot] -> ±ArcTanh[Cos]`,
`Log[Cosh ± Sinh] -> ±x`, `Log[Coth ± Csch] -> ±ArcCoth[Cosh]`, and the
half-angle forms. Each two-term rule comes in a factored version and a
distributed version, so a common coefficient is split off as `Log[a]`, and
each requires `TrueQ[Positive[a]]`.

**Options and limits.** `TimeConstraint -> {tLoc, tTot}` (a bare `t` means
`{t, t}`) wraps each transform in `TimeConstrained[f[e], tLoc, e]`. It also
wraps the whole Simplify call in `TimeConstrained`, whose fallback is the plain
`Simplify` result, so a timeout never returns something worse than
`Simplify`. Identities are Mathilda rewrite rules, not algorithms. The gamma
recurrence matches a literal `+1` shift only, so `Gamma[x+2]/Gamma[x]` stays
as it is. An expression with none of the manifest heads costs exactly one
`Simplify`.
The log rules check only the coefficient, not the sign of the log argument,
so they are valid where that argument is positive (for example
`Sec[x] + Tan[x] > 0` on `-Pi/2 < x < Pi/2`). FullSimplify is purely
symbolic, with no NDArray or `Compile[]` path.

**Attributes:** `Protected`.

## References

**See also:** [Simplify](../../simplification/Simplify/), [TransformationFunctions](../../simplification/TransformationFunctions/), [FunctionExpand](../../special-functions/FunctionExpand/), [Gamma](../../special-functions/Gamma/), [LogGamma](../../special-functions/LogGamma/), [PolyGamma](../../special-functions/PolyGamma/), [Pochhammer](../../special-functions/Pochhammer/), [Beta](../../special-functions/Beta/)

- Source: [`src/internal/simp/FullSimplify.m`](https://github.com/stblake/mathilda/blob/main/src/internal/simp/FullSimplify.m)
- Specification: [`docs/spec/builtins/simplification.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/simplification.md)
- Tests: [`tests/test_audit_simplification.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_simplification.c)
- Tests: [`tests/test_context.c`](https://github.com/stblake/mathilda/blob/main/tests/test_context.c)
- Tests: [`tests/test_fullsimplify.c`](https://github.com/stblake/mathilda/blob/main/tests/test_fullsimplify.c)
- Tests: [`tests/test_fullsimplify_corpus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_fullsimplify_corpus.c)

## Notes & additional examples

### Notes

- **A wrapper around `Simplify`.** `FullSimplify[expr, assum, opts]` loads
  the identity libraries for the heads that appear in `expr` and passes
  them to `Simplify` as `TransformationFunctions -> {Automatic, …}`.
  Because `Automatic` is always kept, the result is never more complex than
  `Simplify[expr, assum]`. An input that contains none of the library heads
  (`Gamma`, `LogGamma`, `PolyGamma`, `Pochhammer`, `Beta`, `Factorial`,
  `Erf`, `Erfc`, `PolyLog`, `Surd`, `Log`) costs the same as `Simplify`.
- **Options.** `ComplexityFunction` and `TransformationFunctions` (user
  transforms are merged with the relevant ones) are passed through.
  `TimeConstraint -> {tLoc, tTot}` caps each transform at `tLoc` seconds and
  the whole call at `tTot`; a bare `t` means `{t, t}`. On a total timeout
  the plain `Simplify` result comes back.
- **The log rules need a positive argument.** The `Log[Sec ± Tan]`,
  `Log[Csc ± Cot]`, `Log[Coth ± Csch]` and half-angle `Log[Tan[x/2]]` rules
  are identities only where the log argument is positive. The examples
  above therefore state a region such as `-Pi/2 < x < Pi/2`. At present the
  rules also fire without that assumption, and where the argument is
  negative they then drop an `I Pi` term.
- **Coverage is growing.** The gamma recurrence matches a literal `+1`
  shift only, and each family has its own file under
  `src/internal/simp/transforms/`.
- `Protected`. There is no numeric surface.
- See also: `Simplify`, `Refine`, `FunctionExpand`, `Gamma`, `PolyLog`.

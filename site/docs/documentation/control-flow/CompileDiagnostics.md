# CompileDiagnostics

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`CompileDiagnostics[argspec, expr]`**

reports whether expr compiles for the given Compile\[\] argument specification, and if not, the innermost subexpression that could not be lowered. Accepts the same WorkingPrecision -\> n / "BigIntegers" -\> True options as Compile\[\], so it also reports whether the arbitrary-precision subset lowers (ResultType MPFRReal/MPFRComplex/BigInteger). For a compiled body it also gives the result type and the instruction count with and without the optimiser.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

Zeta has a complex kernel

```mathematica
In[1]:= "Compiled" /. CompileDiagnostics[{{z, _Complex}}, Zeta[z]]
Out[1]= True
```

### Applications (10)

A body that compiles

```mathematica
In[2]:= CompileDiagnostics[{{x, _Real}}, Sin[x] + x^2]
Out[2]= {"Compiled" -> True, "ResultType" -> "Real", "Instructions" -> 4, "CommonSubexpressions" -> 0, "InstructionsUnoptimized" -> 4}
```

The name y is neither an argument nor a local variable

```mathematica
In[3]:= CompileDiagnostics[{{x, _Real}}, Sin[x] + y]
Out[3]= {"Compiled" -> False, "Reason" -> "symbol is not a declared argument or a local variable of the compiled code", "Subexpression" -> "y"}
```

The innermost part without a compiled form is named

```mathematica
In[4]:= CompileDiagnostics[{{x, _Real}}, Sin[x] + Integrate[x, x]]
Out[4]= {"Compiled" -> False, "Reason" -> "no machine lowering for this head at these argument types", "Subexpression" -> "Integrate[x, x]"}
```

The optimiser joins the constants: compare the two counts

```mathematica
In[5]:= CompileDiagnostics[{{x, _Real}}, x + 2 + 3]
Out[5]= {"Compiled" -> True, "ResultType" -> "Real", "Instructions" -> 3, "CommonSubexpressions" -> 0, "InstructionsUnoptimized" -> 7}
```

An argument that is a vector

```mathematica
In[6]:= "Compiled" /. CompileDiagnostics[{{v, _Real, 1}}, Total[v^2]]
Out[6]= True
```

A procedure with a local variable and a loop

```mathematica
In[7]:= "Compiled" /. CompileDiagnostics[{{n, _Integer}}, Module[{s = 0}, Do[s += i, {i, n}]; s]]
Out[7]= True
```

An argument without a type is real

```mathematica
In[8]:= "ResultType" /. {CompileDiagnostics[{{z, _Complex}}, z^2], CompileDiagnostics[{x}, x > 0]}
Out[8]= {"Complex", "Boolean"}
```

```mathematica
In[9]:= "ResultType" /. CompileDiagnostics[{{x, _Real}}, Exp[x], WorkingPrecision -> 30]
Out[9]= "MPFRReal"

In[10]:= "ResultType" /. CompileDiagnostics[{{n, _Integer}}, n^2, "BigIntegers" -> True]
Out[10]= "BigInteger"
```

Testing several bodies. They are evaluated first here, so the integral has already become -Cos[x]

```mathematica
In[11]:= compiles[body_] := "Compiled" /. CompileDiagnostics[{{x, _Real}}, body]; Map[compiles, {Gamma[x], Integrate[Sin[x], x], D[f[x], x]}]
Out[11]= {True, True, False}
```

## Implementation notes

**Algorithm.** `CompileDiagnostics[argspec, expr]` is `HoldAll, Protected` and
takes exactly what `Compile` takes. `builtin_compile_diagnostics` strips the same
trailing `WorkingPrecision`/`"BigIntegers"` options (so it can report whether the
*arbitrary-precision* subset lowers), parses the argspec, and calls the same
`compile_expr_prec` the compiler uses. On success it returns a rule list carrying
`"Compiled" -> True`, the `"ResultType"` (from `ct_name`: `Real`, `Integer`,
`Complex`, `Boolean`, or `MPFRReal`/`MPFRComplex`/`BigInteger` under the managed
options), the `"Instructions"` count, the `"CommonSubexpressions"` the optimiser
hoisted, and `"InstructionsUnoptimized"` — obtained by recompiling with
`COMPILE_NO_OPT`, because the optimiser rewrites in place and the pre-pass count
is otherwise gone. On failure it returns `"Compiled" -> False`, a `"Reason"`
(`compiled_bail_reason`) and the `"Subexpression"` (`compiled_bail_expr`) — the
*innermost* node that could not be lowered, not the construct that contains it.

**Data structures.** A small fixed `Expr*` array of `Rule[key, value]` pairs built
by the `diag_rule` helper and wrapped in a `List`; no compiled program survives
the call (both the optimised and unoptimised programs are freed after their counts
are read).

**Complexity / limits.** It exists because a bail is otherwise invisible: the
caller quietly interprets and the answer stays correct but an order of magnitude
slower, and the compilable subset is a *cliff* — one unsupported head costs the
whole body. A malformed argspec leaves the call unevaluated, exactly as `Compile`
does. `MATHILDA_COMPILE_DIAG=1` prints the same report to stderr whenever an
auto-compiled numeric builtin falls back.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [Compile](../../control-flow/Compile/), [HoldAll](../../expression-information/HoldAll/), [Protected](../../expression-information/Protected/), [Plot](../../graphics/Plot/), [NIntegrate](../../numerical-calculus/NIntegrate/), [NSum](../../numerical-calculus/NSum/), [ContourPlot](../../graphics/ContourPlot/)

- Source: [`src/compile/compiled_function.c`](https://github.com/stblake/mathilda/blob/main/src/compile/compiled_function.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_analytic_review.c`](https://github.com/stblake/mathilda/blob/main/tests/test_analytic_review.c)
- Tests: [`tests/test_appell.c`](https://github.com/stblake/mathilda/blob/main/tests/test_appell.c)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_autocompile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_autocompile.c)

## Notes & additional examples

### Options

| option | default | meaning |
|---|---|---|
| `WorkingPrecision` | `MachinePrecision` | with a number `n`, reports on the arbitrary-precision form of the program, whose result type is `"MPFRReal"` or `"MPFRComplex"` |
| `"BigIntegers"` | `False` | `True` reports on the form with integers of any size, whose result type is `"BigInteger"` |

These are the options of `Compile`, with the same meaning.

### Notes

- `CompileDiagnostics[args, body]` takes the same arguments as `Compile`, compiles the body, and returns a list of rules instead of the compiled function.
- On success: `"Compiled" -> True`, the `"ResultType"`, the number of `"Instructions"`, the number of `"CommonSubexpressions"` that are computed once and shared, and `"InstructionsUnoptimized"`.
- On failure: `"Compiled" -> False`, the `"Reason"`, and the innermost `"Subexpression"` that could not be compiled.
- It is worth asking when a compiled function is slower than expected. If one part of the body has no compiled form, the whole body is interpreted, and the result is still right.
- `CompilePrint` shows the instructions themselves.
- Attributes: `HoldAll`, `Protected`.

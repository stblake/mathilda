# CompiledFunction

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`CompiledFunction[{x, ...}, expr]`**

is the object Compile\[\] returns: a function of its parameters that runs expr as bytecode over machine numbers, and through the interpreter for other arguments. Head gives CompiledFunction and \_CompiledFunction matches it; it is an atom (AtomQ is True), so it has no parts beyond part 0.

## Examples (21)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (7)

```mathematica
In[1]:= f = Compile[{{x, _Real}}, x^2 + 1]
Out[1]= CompiledFunction[{x}, x^2 + 1]

In[2]:= f[3.0]
Out[2]= 10.0
```

Symbolic argument -> interpreter fallback

```mathematica
In[3]:= f[a]
Out[3]= 1 + a^2
```

```mathematica
In[4]:= g = Compile[{{n, _Integer}}, Module[{s = 0.}, Do[s = s + 1/i^2, {i, 1, n}]; s]]; g[100]
Out[4]= 1.63498

In[5]:= Compile[{{z, _Complex}}, z^2][1.0 + 2.0 I]
Out[5]= -3.0 + 4.0*I

In[6]:= Compile[{{m, _Real, 2}}, m[[All, 1]]][{{1., 2.}, {3., 4.}}]
Out[6]= {1.0, 3.0}
```

A 5-point stencil: read an argument grid, write a local copy

```mathematica
In[7]:= Compile[{{a, _Real, 2}}, Module[{n = Length[a], b = a}, Do[b[[i, j]] = (a[[i - 1, j]] + a[[i + 1, j]] + a[[i, j - 1]] + a[[i, j + 1]])/4, {i, 2, n - 1}, {j, 2, n - 1}]; b]][Table[1.0 (10 i + j), {i, 1, 3}, {j, 1, 3}]]
Out[7]= {{11.0, 12.0, 13.0}, {21.0, 22.0, 23.0}, {31.0, 32.0, 33.0}}
```

### Scope (1)

```mathematica
In[8]:= Compile[{{n, _Integer}}, n^20, "BigIntegers" -> True][99]
Out[8]= 8179069375972308708891986605443361898001
```

### Options (5)

RuntimeAttributes -> Listable: the object threads over lists

```mathematica
In[9]:= h = Compile[{{x, _Real}}, If[x > 0, 1., -1.], RuntimeAttributes -> Listable]; h[{1., -2., 3.}]
Out[9]= {1.0, -1.0, 1.0}
```

A rank-1 parameter consumes one level, so this maps over the rows

```mathematica
In[10]:= Compile[{{v, _Real, 1}}, Total[v], RuntimeAttributes -> Listable][ {{1., 2.}, {3., 4.}}]
Out[10]= {3.0, 7.0}
```

```mathematica
In[11]:= f = Compile[{{x, _Real}}, Sin[x] Cos[x] + x^3, WorkingPrecision -> 40]; f[N[7/5, 40]]
Out[11]= 2.911494075077952459771926876356211053015

In[12]:= Compile[{{z, _Complex}}, Exp[z] + z^2, WorkingPrecision -> 45][N[1/2 + I/3, 45]]
Out[12]= 1.69685950617383594631107154152996441049275065 + 0.872786189601428609186755541594246749439577445*I

In[13]:= Compile[{{x, _Real}}, Erf[x] + BesselK[2, x] Sin[x], WorkingPrecision -> 30][N[7/10, 30]]
Out[13]= 3.03649471340395693927736515763
```

### Applications (8)

Compile returns a CompiledFunction object

```mathematica
In[14]:= cf = Compile[{{x, _Real}}, x^2 + Sin[x]]
Out[14]= CompiledFunction[{x}, x^2 + Sin[x]]
```

The object is an atom with head CompiledFunction

```mathematica
In[15]:= {Head[cf], AtomQ[cf], MatchQ[cf, _CompiledFunction]}
Out[15]= {CompiledFunction, True, True}
```

A machine argument runs the bytecode

```mathematica
In[16]:= cf[2.]
Out[16]= 4.9093
```

A symbolic argument falls back to the interpreter

```mathematica
In[17]:= cf[y]
Out[17]= y^2 + Sin[y]
```

Machine-integer overflow also falls back, so the answer stays exact

```mathematica
In[18]:= sq = Compile[{{n, _Integer}}, n^2]; {sq[10^9], sq[10^10]}
Out[18]= {1000000000000000000, 100000000000000000000}
```

A Listable object threads over lists

```mathematica
In[19]:= cl = Compile[{{x, _Real}}, x^2, RuntimeAttributes -> Listable]; cl[{1., 2., 3.}]
Out[19]= {1.0, 4.0, 9.0}
```

```mathematica
In[20]:= Attributes[CompiledFunction]
Out[20]= {HoldAll, NHoldAll, Protected}
```

The printed form typed back in is an ordinary expression, not an object

```mathematica
In[21]:= AtomQ[CompiledFunction[{x}, x + 1]]
Out[21]= False
```

## Implementation notes

**Algorithm.** `CompiledFunction` is the head of the object `builtin_compile` returns. The object is an `EXPR_COMPILED` atom wrapping a `struct CompiledFunction`. When the evaluator sees it in head position (`src/eval.c`), it calls `compiled_function_apply`. That function checks the arity (`CompiledFunction::cfct` on a mismatch, leaving the call unevaluated) and threads over `List` arguments first when the object was built with `RuntimeAttributes -> Listable` (`cf_thread`). It then boxes each argument into a typed `CompileValue` (`cf_box`: machine integer, real, complex, or an `NDArray` for a rank-n argument) and runs the bytecode program. If boxing fails (a symbolic argument), the body did not compile, or the run reports overflow or underflow, `cf_fallback` substitutes the arguments into the original body (`replace_bindings`) and evaluates it in the interpreter, so the object always returns what the uncompiled expression would.

**Data structures.** A refcounted `struct CompiledFunction`, shared by every copy of the object: the parameter names (interned pointers, pinned by a `params` list), their `CompileType`s, the original body for fallback and printing, the `CompiledProgram*` (`NULL` when the body is outside the compilable subset), the runtime attributes, the compile flags, and the `WorkingPrecision` in bits. Small arities box onto the stack (`CF_APPLY_STACK_ARGS`).

**Complexity / limits.** A compiled call costs the boxing plus the bytecode run, with no `Expr` allocation for scalar work. A fallback call costs a full interpreted evaluation. The object prints as `CompiledFunction[{x, ...}, body]`, but that printed form is only a display: typing it creates an ordinary unevaluated expression, not a callable object. `AtomQ` is `True` for the object, so it has no parts beyond part 0. The `CompiledFunction` symbol is `HoldAll`, `NHoldAll` and `Protected` (set in `compiled_function_init`).

**Attributes:** `HoldAll`, `NHoldAll`, `Protected`.

## References

**See also:** [Compile](../../control-flow/Compile/), [HoldAll](../../expression-information/HoldAll/), [Protected](../../expression-information/Protected/), [Table](../../lists-and-iteration/Table/), [NIntegrate](../../numerical-calculus/NIntegrate/), [Plot](../../graphics/Plot/), [FindMinimum](../../numerical-calculus/FindMinimum/), [NDSolve](../../numerical-calculus/NDSolve/)

- Source: [`src/compile/compiled_function.c`](https://github.com/stblake/mathilda/blob/main/src/compile/compiled_function.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_compiledfunction.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compiledfunction.c)
- Tests: [`tests/test_modular.c`](https://github.com/stblake/mathilda/blob/main/tests/test_modular.c)

## Notes & additional examples

### Notes

- A `CompiledFunction` object is what `Compile` returns. Applied to arguments of the declared types, it runs typed bytecode. For symbolic arguments, a body outside the compilable subset, or a machine overflow or underflow, it evaluates the original body instead, so it always returns what the uncompiled expression would.
- The object is an atom: `AtomQ` is `True`, `Head` and part 0 give `CompiledFunction`, and `_CompiledFunction` matches it. It prints as `CompiledFunction[{x, ...}, body]`, but typing that form creates an inert expression that cannot be called.
- A call with the wrong number of arguments emits `CompiledFunction::cfct` and stays unevaluated.
- Attributes of the symbol: `HoldAll`, `NHoldAll`, `Protected`.
- See also: `Compile`, `CompileDiagnostics`, `CompilePrint`.

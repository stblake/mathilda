# CompilePrint

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`CompilePrint[cf]`**

prints the bytecode of the CompiledFunction cf: its argument and result registers with their types, the scalar/array/tile register banks, and one line per instruction giving both the raw operands and a readable rendering. For an object whose body did not compile it reports the bail reason instead. Returns Null.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= CompilePrint[Compile[{x}, Integrate[x, x]]] Signature   CompiledFunction[{x : Real}, Integrate[x, x]] Program     not compiled — every call runs the interpreter Reason      no machine lowering for this head at these argument types Bailed on   Integrate[x, x]
Out[1]= 1/2 argument at Bailed call compiled every for head interpreter lowering machine no not Null on Program Reason runs Signature the these this types x^2 — CompiledFunction[{x:Real}, Integrate[x, x]]
```

### Applications (8)

The listing goes to the terminal and the value is Null; the text is shown in the notes

```mathematica
In[2]:= f = Compile[{{x, _Real}}, x^2 + 2.5 x + 1]; CompilePrint[f]
```

The compiled function is not changed

```mathematica
In[3]:= {f[2.], CompilePrint[f] === Null}
Out[3]= {10.0, True}
```

The argument is evaluated, so Compile can be written inside

```mathematica
In[4]:= CompilePrint[Compile[{{v, _Real, 1}}, Total[v^2]]]
```

A body without a compiled form: the reason is printed

```mathematica
In[5]:= g = Compile[{{x, _Real}}, Integrate[x, x]]; CompilePrint[g]
```

The same reason as a value

```mathematica
In[6]:= "Reason" /. CompileDiagnostics[{{x, _Real}}, Integrate[x, x]]
Out[6]= "no machine lowering for this head at these argument types"
```

The number of lines that the listing of f has

```mathematica
In[7]:= "Instructions" /. CompileDiagnostics[{{x, _Real}}, x^2 + 2.5 x + 1]
Out[7]= 5
```

Anything that is not a compiled function stays unevaluated

```mathematica
In[8]:= CompilePrint[42]
Out[8]= CompilePrint[42]
```

No HoldAll here, unlike Compile

```mathematica
In[9]:= Attributes[CompilePrint]
Out[9]= {Protected}
```

## Implementation notes

**Algorithm.** `CompilePrint[cf]` is `Protected` but — deliberately — **not**
`HoldAll`, unlike `Compile` and `CompileDiagnostics`: the argument has to evaluate
down to the `EXPR_COMPILED` atom, so both `CompilePrint[Compile[…]]` and
`f = Compile[…]; CompilePrint[f]` work. `builtin_compile_print` requires one
argument that is an `EXPR_COMPILED`; anything else returns `NULL` and is left
unevaluated. For a compiled object it calls `compiled_function_disassemble`, prints
the returned text to stdout, frees it, and returns `Null`.

**Data structures.** The disassembler walks the `CompiledFunction`'s bytecode and
emits a header (signature, per-argument register and type, result register, the
three register-bank sizes, instruction/CSE/parallel-loop counts) followed by one
line per instruction with raw operands on the left and a readable rendering on the
right. Registers are named by bank (`R` scalar, `V` array, `T` tile); machine
kernels are resolved back to their symbol names and callee programs and parallel
loops are numbered, so no addresses appear and two versions of a body diff cleanly.

**Complexity / limits.** Linear in the program size. Where `CompileDiagnostics`
reports *how much* code there is, `CompilePrint` shows *which* — the only way to
confirm the optimiser folded constants (`ADD_RK`/`MUL_RK` rather than `CONST`),
that an array chain fused, or that a map fanned out. An object whose body did not
compile has no bytecode, so it instead prints the bail reason and offending
subexpression — the same answer `CompileDiagnostics` gives about a body, asked
about an object.

**Attributes:** `Protected`.

## References

**See also:** [CompiledFunction](../../control-flow/CompiledFunction/), [CompileDiagnostics](../../control-flow/CompileDiagnostics/), [Protected](../../expression-information/Protected/), [HoldAll](../../expression-information/HoldAll/), [Compile](../../control-flow/Compile/), [Null](../../control-flow/Null/), [Attributes](../../expression-information/Attributes/)

- Source: [`src/compile/compiled_function.c`](https://github.com/stblake/mathilda/blob/main/src/compile/compiled_function.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_compile_assoc.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_assoc.c)
- Tests: [`tests/test_compiledfunction.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compiledfunction.c)

## Notes & additional examples

### Notes

- `CompilePrint[cf]` prints the program of a compiled function: the signature, the register of each argument, the sizes of the register banks, and one line for each instruction with its operands and a readable form. It returns `Null`.
- The listing for `f` above:

```text
Signature   CompiledFunction[{x : Real}, x^2 + 2.5 x + 1]
Arguments   1
              R0   : Real         x
Result      R1 : Real
Registers   3 scalar, 0 array, 0 tile   (frame 3 slots)
Program     5 instructions, 0 CSE, all-Real fast path

    0  POWI_R     R1, R0, 2                       R1 = R0^2
    1  MUL_RK     R2, R0, 2.5                     R2 = R0 * 2.5
    2  ADD_R      R1, R1, R2                      R1 = R1 + R2
    3  ADD_RK     R1, R1, 1                       R1 = R1 + 1
    4  RET        R1                              return R1
```

- `CompileDiagnostics` says whether a body compiles and how many instructions it needs; `CompilePrint` shows which instructions those are.
- Attributes: `Protected`.

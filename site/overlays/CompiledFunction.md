### Worked examples

```mathematica
In[1]:= cf = Compile[{{x, _Real}}, x^2 + Sin[x]]  (* Compile returns a CompiledFunction object *)
```

```mathematica
In[1]:= {Head[cf], AtomQ[cf], MatchQ[cf, _CompiledFunction]}  (* the object is an atom with head CompiledFunction *)
```

```mathematica
In[1]:= cf[2.]  (* a machine argument runs the bytecode *)
```

```mathematica
In[1]:= cf[y]  (* a symbolic argument falls back to the interpreter *)
```

```mathematica
In[1]:= sq = Compile[{{n, _Integer}}, n^2]; {sq[10^9], sq[10^10]}  (* machine-integer overflow also falls back, so the answer stays exact *)
```

```mathematica
In[1]:= cl = Compile[{{x, _Real}}, x^2, RuntimeAttributes -> Listable]; cl[{1., 2., 3.}]  (* a Listable object threads over lists *)
```

```mathematica
In[1]:= Attributes[CompiledFunction]
```

```mathematica
In[1]:= AtomQ[CompiledFunction[{x}, x + 1]]  (* the printed form typed back in is an ordinary expression, not an object *)
```

### Notes

- A `CompiledFunction` object is what `Compile` returns. Applied to arguments of the declared types, it runs typed bytecode. For symbolic arguments, a body outside the compilable subset, or a machine overflow or underflow, it evaluates the original body instead, so it always returns what the uncompiled expression would.
- The object is an atom: `AtomQ` is `True`, `Head` and part 0 give `CompiledFunction`, and `_CompiledFunction` matches it. It prints as `CompiledFunction[{x, ...}, body]`, but typing that form creates an inert expression that cannot be called.
- A call with the wrong number of arguments emits `CompiledFunction::cfct` and stays unevaluated.
- Attributes of the symbol: `HoldAll`, `NHoldAll`, `Protected`.
- See also: `Compile`, `CompileDiagnostics`, `CompilePrint`.

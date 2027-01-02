### Worked examples

```mathematica
In[1]:= CompileDiagnostics[{{x, _Real}}, Sin[x] + x^2]  (* A body that compiles *)
In[2]:= CompileDiagnostics[{{x, _Real}}, Sin[x] + y]  (* The name y is neither an argument nor a local variable *)
In[3]:= CompileDiagnostics[{{x, _Real}}, Sin[x] + Integrate[x, x]]  (* The innermost part without a compiled form is named *)
In[4]:= CompileDiagnostics[{{x, _Real}}, x + 2 + 3]  (* The optimiser joins the constants: compare the two counts *)
In[5]:= "Compiled" /. CompileDiagnostics[{{v, _Real, 1}}, Total[v^2]]  (* An argument that is a vector *)
In[6]:= "Compiled" /. CompileDiagnostics[{{n, _Integer}}, Module[{s = 0}, Do[s += i, {i, n}]; s]]  (* A procedure with a local variable and a loop *)
In[7]:= "ResultType" /. {CompileDiagnostics[{{z, _Complex}}, z^2], CompileDiagnostics[{x}, x > 0]}  (* An argument without a type is real *)
In[8]:= "ResultType" /. CompileDiagnostics[{{x, _Real}}, Exp[x], WorkingPrecision -> 30]
In[9]:= "ResultType" /. CompileDiagnostics[{{n, _Integer}}, n^2, "BigIntegers" -> True]
In[10]:= compiles[body_] := "Compiled" /. CompileDiagnostics[{{x, _Real}}, body]; Map[compiles, {Gamma[x], Integrate[Sin[x], x], D[f[x], x]}]  (* Testing several bodies. They are evaluated first here, so the integral has already become -Cos[x] *)
```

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

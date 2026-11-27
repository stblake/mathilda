### Worked examples

```mathematica
In[1]:= CheckAbort[1 + Abort[], "aborted"]  (* the abort unwinds the Plus and reaches CheckAbort *)
```

```mathematica
In[1]:= CheckAbort[Table[If[k == 3, Abort[], k^2], {k, 5}], "stopped at k = 3"]  (* it leaves a loop at once *)
```

```mathematica
In[1]:= CheckAbort[Catch[Abort[]; 1], "Catch does not stop it"]
```

```mathematica
In[1]:= CheckAbort[Quiet[Check[Abort[], "check"]], "neither do Check and Quiet"]
```

```mathematica
In[1]:= y = 1; CheckAbort[Block[{y = 5}, Abort[]], y]  (* Block scoping is restored before the handler runs *)
```

```mathematica
In[1]:= CheckAbort[(Abort[])["E"], "head aborted"]  (* an aborting head unwinds the call too *)
```

```mathematica
In[1]:= CheckAbort[AbortProtect[Abort[]; "body finished"], "then the abort fired"]  (* inside AbortProtect it waits for the body to end *)
```

### Notes

- `Abort[]` unwinds every enclosing computation, including loops, `Map`, `Table`, user functions, `Block`/`Module` (whose scoping is restored), `Catch`, `Check`, `Quiet` and `TimeConstrained`, up to the nearest `CheckAbort`. At the top level the result is `$Aborted`, and a `-file` script prints `$Aborted` and stops.
- Inside `AbortProtect`, the call yields `Null` and the protected body runs to its end. The abort takes effect when the outermost `AbortProtect` returns.
- The abort is sticky: a callee that only inspects a value, such as a numeric solver given a non-numeric sample, cannot swallow it. In the interactive REPL, Ctrl-C raises the same abort.
- Attributes: `Protected`. `Interrupt[]` is not implemented.
- See also: `CheckAbort`, `AbortProtect`, `$Aborted`, `Throw`, `TimeConstrained`.

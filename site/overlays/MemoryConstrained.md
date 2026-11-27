### Worked examples

```mathematica
In[1]:= MemoryConstrained[Range[10^6], 10^4]  (* about 8 MB requested against a 10 kB budget *)
```

```mathematica
In[1]:= MemoryConstrained[Total[Range[100]], 10^5]  (* within budget: the ordinary value *)
```

```mathematica
In[1]:= MemoryConstrained[RandomReal[1, 10^10], 10^3, "refused"]  (* large producers ask first, so 80 GB is never allocated *)
```

```mathematica
In[1]:= MemoryConstrained[Do[Range[10^4], {1000}], 10^6]  (* net accounting: memory freed again is not charged *)
```

```mathematica
In[1]:= MemoryConstrained[MemoryConstrained[Range[10^5], 10^7, "inner"], 10^4, "outer"]  (* the frame whose budget broke answers *)
```

```mathematica
In[1]:= MemoryConstrained[MemoryConstrained[Range[10^5], 10^3, "inner"], 10^7, "outer"]
```

```mathematica
In[1]:= CheckAbort[MemoryConstrained[Abort[], 10^6, "constraint"], "a plain Abort passes through"]
```

```mathematica
In[1]:= f = Compile[{{n, _Integer}}, MemoryConstrained[Total[Range[n]], 10^4, -1]]; {f[10], f[10^6]}  (* it lowers natively in Compile *)
```

### Notes

- `MemoryConstrained[expr, b]` evaluates `expr` and gives `$Aborted` if more than `b` additional bytes are requested. `MemoryConstrained[expr, b, failexpr]` gives `failexpr` instead, evaluated after the constraint is gone. `b` must be a positive machine integer or `Infinity` (no constraint); anything else is `MemoryConstrained::ipnfm`, and the call stays unevaluated.
- The count is net, measured from entry. It covers expression nodes, strings, packed and `NDArray` buffers and GMP/MPFR limbs, but not FLINT's internal allocations or allocator overhead, so a budget close to an object's size may decide differently than byte counts elsewhere would suggest.
- An overrun becomes an ordinary abort, so enclosing constructs unwind cleanly, `CheckAbort` sees it, and an `AbortProtect` inside `expr` defers it. A plain `Abort[]`, Ctrl-C or `Throw` in the body is not caught.
- Attributes: `HoldAll`, `Protected`. The constraint shares its frame stack with `TimeConstrained`, and the two nest in either order.
- See also: `TimeConstrained`, `CheckAbort`, `AbortProtect`, `MemoryInUse`.

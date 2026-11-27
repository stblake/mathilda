### Worked examples

```mathematica
In[1]:= IntegerQ[$SystemMemory] && $SystemMemory > 0  (* total physical memory in bytes; the value depends on the machine *)
```

```mathematica
In[1]:= $SystemMemory > MemoryInUse[]  (* the session uses only part of it *)
```

```mathematica
In[1]:= Attributes[$SystemMemory]  (* fixed for the session *)
```

### Notes

- `$SystemMemory` is the total physical memory in bytes, read once at startup by `meminfo_physical` (`hw.memsize` on macOS, `_SC_PHYS_PAGES * _SC_PAGESIZE` on Linux, `GlobalMemoryStatusEx` on Windows).
- On a platform that cannot report it, the symbol has no value and stays unevaluated. It never reports `0`.
- It is `Protected`. Test it rather than printing it, because it differs between machines.

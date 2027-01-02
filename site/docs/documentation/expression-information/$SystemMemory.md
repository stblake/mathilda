# $SystemMemory

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`$SystemMemory`**

gives the total number of bytes of physical memory on the computer.

## Examples (3)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (3)

Total physical memory in bytes; the value depends on the machine

```mathematica
In[1]:= IntegerQ[$SystemMemory] && $SystemMemory > 0
Out[1]= True
```

The session uses only part of it

```mathematica
In[2]:= $SystemMemory > MemoryInUse[]
Out[2]= True
```

Fixed for the session

```mathematica
In[3]:= Attributes[$SystemMemory]
Out[3]= {Locked, Protected}
```

## Implementation notes

**Algorithm.** `meminfo_init` calls `meminfo_physical` once. It uses `sysctlbyname("hw.memsize")` on macOS, `sysconf(_SC_PHYS_PAGES) * sysconf(_SC_PAGESIZE)` on Linux and `GlobalMemoryStatusEx` on Windows. On success the byte count becomes an integer OwnValue. The symbol is `Protected` either way.

**Data structures.** One integer OwnValue, or none.

**Complexity / limits.** O(1). On a platform with no way to ask, no OwnValue is stored, so `$SystemMemory` stays an unevaluated symbol rather than claiming `0`. It counts total physical memory, not free memory. For the process's own use see `MemoryInUse` and `MaxMemoryUsed`.

**Attributes:** `Locked`, `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- Source: [`src/meminfo.c`](https://github.com/stblake/mathilda/blob/main/src/meminfo.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

- `$SystemMemory` is the total physical memory in bytes, read once at startup by `meminfo_physical` (`hw.memsize` on macOS, `_SC_PHYS_PAGES * _SC_PAGESIZE` on Linux, `GlobalMemoryStatusEx` on Windows).
- On a platform that cannot report it, the symbol has no value and stays unevaluated. It never reports `0`.
- It is `Protected`. Test it rather than printing it, because it differs between machines.

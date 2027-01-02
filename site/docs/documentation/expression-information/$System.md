# $System

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`$System`**

is a string describing the type of computer system on which Mathilda is being run, as words separated by spaces, e.g. "Mac OS X ARM (64-bit)", "Linux x86 (64-bit)" or "Microsoft Windows (64-bit)". $SystemID gives a more succinct version of the same information.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= {$System, $SystemID, $SystemWordLength}
Out[1]= {"Mac OS X x86 (64-bit)", "MacOSX-x86-64", 64}
```

### Applications (4)

A description string; its text depends on the build platform

```mathematica
In[2]:= StringQ[$System]
Out[2]= True
```

64-bit builds say so in the description

```mathematica
In[3]:= StringContainsQ[$System, "64-bit"]
Out[3]= True
```

Words are separated by spaces

```mathematica
In[4]:= StringContainsQ[$System, " "]
Out[4]= True
```

A read-only system constant

```mathematica
In[5]:= Attributes[$System]
Out[5]= {Locked, Protected}
```

## Implementation notes

**Algorithm.** `system_constants_init` registers `$System` as the string `MTH_SYSTEM_STRING` through `register_system_constant`. That macro is chosen at compile time by a preprocessor ladder near the top of `src/core.c`, which tests `__APPLE__`, `_WIN32`/`_WIN64`, `__linux__` and the architecture macros (`__aarch64__`, `__x86_64__`, …). It gives strings such as `"Mac OS X ARM (64-bit)"` or `"Linux x86 (64-bit)"`. So the value describes the platform the binary was **compiled** for, which is the platform that binary compatibility depends on.

**Data structures.** One `Protected` OwnValue holding a string literal.

**Complexity / limits.** Free at run time, because nothing is probed. A build for a platform outside the ladder gets the generic fallback string for its OS branch.

**Attributes:** `Locked`, `Protected`.

## References

**See also:** [$SystemID](../../expression-information/$SystemID/), [$SystemWordLength](../../expression-information/$SystemWordLength/), [Protected](../../expression-information/Protected/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

- `$System` describes the platform the binary was compiled for, for example `"Mac OS X ARM (64-bit)"`, `"Linux x86 (64-bit)"` or `"Microsoft Windows (64-bit)"`. It is fixed at compile time by preprocessor tests, not detected at run time.
- `$SystemID` gives the short, dash-separated form of the same information.
- It is `Protected`.

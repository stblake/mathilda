# $SystemWordLength

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`$SystemWordLength`**

gives the effective number of bits in raw machine words on the computer system where Mathilda is running -- the length of a memory reference pointer, 32 or 64 on current systems.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= {$System, $SystemID, $SystemWordLength}
Out[1]= {"Mac OS X x86 (64-bit)", "MacOSX-x86-64", 64}
```

### Applications (4)

The pointer width in bits

```mathematica
In[2]:= MemberQ[{32, 64}, $SystemWordLength]
Out[2]= True
```

An integer

```mathematica
In[3]:= IntegerQ[$SystemWordLength]
Out[3]= True
```

The pointer size in bytes

```mathematica
In[4]:= $SystemWordLength / 8
Out[4]= 8
```

A read-only system constant

```mathematica
In[5]:= Attributes[$SystemWordLength]
Out[5]= {Locked, Protected}
```

## Implementation notes

**Algorithm.** `system_constants_init` registers `expr_new_integer(CHAR_BIT * sizeof(void*))`, the width in bits of a memory reference pointer in this build. The value is exact and portable C99, and no run-time query is needed.

**Data structures.** One `Protected` integer OwnValue.

**Complexity / limits.** O(1). It is 64 on every current target and 32 only on a 32-bit build. It describes pointers, not Mathilda's machine integers, which are `int64_t` on every build.

**Attributes:** `Locked`, `Protected`.

## References

**See also:** [$System](../../expression-information/$System/), [$SystemID](../../expression-information/$SystemID/), [Protected](../../expression-information/Protected/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

- `$SystemWordLength` is `CHAR_BIT * sizeof(void*)` of the build: 64 on every current target, 32 on a 32-bit build.
- It describes pointers, not machine integers. Mathilda's machine integers are always 64-bit (`int64_t`), whatever the word length.
- It is `Protected`.

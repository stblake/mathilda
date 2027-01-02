# MaxMemoryUsed

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MaxMemoryUsed[]`**

gives the peak number of bytes resident for the Mathilda process over its lifetime. The high-water mark comes from the operating system, so it catches spikes that occurred between two calls to MemoryInUse rather than only the largest value previously observed.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= Head[MaxMemoryUsed[]]
Out[1]= Integer

In[2]:= MaxMemoryUsed[] > 0
Out[2]= True
```

### Applications (8)

A number of bytes

```mathematica
In[3]:= IntegerQ[MaxMemoryUsed[]]
Out[3]= True
```

The program itself needs some megabytes

```mathematica
In[4]:= MaxMemoryUsed[] > 10^6
Out[4]= True
```

Work that needs a large temporary list

```mathematica
In[5]:= m0 = MaxMemoryUsed[]; Total[N[Range[10^7]]]
Out[5]= 5.0*^13
```

The peak has risen, although the list is gone

```mathematica
In[6]:= MaxMemoryUsed[] > m0
Out[6]= True
```

It never goes down

```mathematica
In[7]:= m1 = MaxMemoryUsed[]; Total[Range[100]]; MaxMemoryUsed[] >= m1
Out[7]= True
```

Compared with the memory of the computer

```mathematica
In[8]:= MaxMemoryUsed[] < $SystemMemory
Out[8]= True
```

A function that reports megabytes

```mathematica
In[9]:= peak[] := Round[MaxMemoryUsed[]/2.^20]; Head[peak[]]
Out[9]= Integer
```

No argument is accepted, so this stays as it is, with the argument evaluated

```mathematica
In[10]:= MaxMemoryUsed[1 + 1]
Out[10]= MaxMemoryUsed[2]
```

## Options & behaviour

The returned value changes from run to run, so examples assert only structure:

## Algorithm

meminfo.c -- MemoryInUse, MaxMemoryUsed, $SystemMemory and $ProcessorCount.

WHAT THESE MEASURE, AND HOW IT DIFFERS FROM MATHEMATICA. Wolfram's MemoryInUse[] reports the bytes used to store the data of the current session -- expressions, definitions, caches -- and nothing else. Mathilda reports the process's RESIDENT SET SIZE, which also includes the binary, the shared libraries (GMP, MPFR, LAPACK, Readline, and on a graphics build Raylib), the stacks, and whatever the allocator is holding but has not returned to the OS.

That is a real difference and it is documented rather than papered over, because the numbers are not interchangeable: on a freshly started kernel Wolfram's figure is small while this one is tens of megabytes of mapped libraries. Reporting session-data bytes exactly would mean routing every allocation in the tree through a counting wrapper -- about 500 modules, all of them calling malloc directly today -- and the resulting number would still miss what the allocator retains.

RSS is also the more USEFUL quantity for the thing that prompted this: a notebook status bar. It is the number Activity Monitor and top show, so a user comparing the two sees them agree, where a smaller session-only figure would look like an under-report.

PORTABILITY, which has two traps in it.

```text
`getrusage` is POSIX, not C99, so the feature-test macro has to come BEFORE any include --
```

below the first one the header has already been parsed with the wrong namespace and the macro does nothing. glibc hides the symbol under -std=c99 while Darwin exposes it anyway, so getting this wrong compiles clean here and breaks only on Linux. Same pattern as src/ndkernels.c, src/core.c, src/repl.c.

```text
`ru_maxrss` IS NOT IN THE SAME UNIT ON BOTH PLATFORMS. Darwin reports BYTES; Linux
```

reports KILOBYTES. A single unconverted use is wrong by a factor of 1024 on one of the two and silently plausible on both -- exactly the class of bug the int64_t/long long note in CLAUDE.md is about. Hence the explicit per-platform scaling below.

AND THE FEATURE-TEST MACRO RUNS THE OPPOSITE WAY FROM EVERY OTHER FILE IN THE TREE, which is why the guard below is conditional rather than the usual unconditional _XOPEN_SOURCE.

```text
`ru_maxrss` is a BSD extension, not POSIX -- POSIX only requires ru_utime and ru_stime. So
```

on Darwin, defining _XOPEN_SOURCE selects the strict POSIX subset and HIDES the field:

```text
`no member named 'ru_maxrss' in 'struct rusage'`, from the very macro that every other
```

module needs in order to see POSIX at all. Meanwhile glibc needs a feature macro to expose

```text
`getrusage` itself. Each platform therefore gets the macro that widens ITS namespace --
```

_DARWIN_C_SOURCE for the BSD fields, _DEFAULT_SOURCE plus _XOPEN_SOURCE for glibc -- and both still come before any include, where a feature-test macro has to be to do anything.

## Implementation notes

**Algorithm.** `builtin_maxmemoryused` returns the peak resident set size of the process, which `meminfo_peak` reads from the field
`ru_maxrss` of `getrusage(RUSAGE_SELF)`. The operating system updates that field itself, so the value is a true maximum and not the
largest value that earlier calls happened to see.

**Platforms.** The unit of `ru_maxrss` is bytes on macOS and kilobytes on Linux; the Linux value is multiplied by 1024. The current value
reported by `MemoryInUse[]` comes from another counter, so the two need not agree to the byte.

**Complexity / limits.** Constant time, one system call. The peak covers the whole life of the process and cannot be reset. If the platform
offers no way to ask, the call stays unevaluated. Arguments are not accepted. Attribute: `Protected`.

- `Protected`.
- A genuine high-water mark from the operating system (`getrusage`'s `ru_maxrss`), not the
  largest value some earlier call to `MemoryInUse` happened to observe. That distinction is
  the point: a polled maximum misses any spike falling between two polls, and a status bar
  polling once a second would miss nearly every spike worth knowing about.
- The peak never decreases within a run, and `MaxMemoryUsed[] >= MemoryInUse[]` holds. The
  two are read from different OS counters (`getrusage` versus the per-task resident size), and
  Linux folds its high-water mark in lazily, so `ru_maxrss` can read a few pages below the
  live RSS. The peak is therefore clamped to the current resident size (v0.6039).
- **`ru_maxrss` is in different units on the two platforms** — bytes on Darwin, kilobytes on
  Linux — so it is scaled per platform. An unconverted use is wrong by a factor of 1024 on
  one of them while looking plausible on both.
- Its feature-test guard runs **opposite** to every other file in the tree. `ru_maxrss` is a
  BSD extension rather than POSIX (POSIX requires only `ru_utime` and `ru_stime`), so on
  Darwin defining `_XOPEN_SOURCE` selects the strict POSIX subset and *hides* the field —
  from the very macro every other module needs in order to see POSIX at all. So each platform
  gets the macro that widens *its* namespace: `_DARWIN_C_SOURCE` on macOS, `_DEFAULT_SOURCE`
  plus `_XOPEN_SOURCE` on glibc.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [MemoryInUse](../../expression-information/MemoryInUse/)

- Source: [`src/meminfo.c`](https://github.com/stblake/mathilda/blob/main/src/meminfo.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_meminfo.c`](https://github.com/stblake/mathilda/blob/main/tests/test_meminfo.c)

## Notes & additional examples

### Notes

`MaxMemoryUsed[]` gives the largest number of bytes of physical memory that the Mathilda process has occupied since it was started. The
operating system keeps this record, so short peaks between two calls are included. It cannot be reset. The value changes from run to
run, so the examples show comparisons and not the number.

To find out how much one computation adds, compare the value before and after it in a fresh session. `MemoryInUse[]` gives the
current value; the two come from different system counters and can differ slightly.

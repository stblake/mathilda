# Timing

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Timing[expr]`**

evaluates expr, and returns a list of the time in seconds used, together with the result obtained.

<details>
<summary>Notes</summary>

Timing reports CPU time summed over threads; use AbsoluteTiming to measure elapsed time.

</details>

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

A real number of seconds, and the result

```mathematica
In[1]:= Head /@ Timing[2 + 2]
Out[1]= {Real, Integer}
```

The second part is the result

```mathematica
In[2]:= Last[Timing[Sum[i, {i, 1, 1000000}]]]
Out[2]= 500000500000
```

```mathematica
In[3]:= Timing[D[Tan[x]^10, x]][[2]]
Out[3]= 10 Sec[x]^2 Tan[x]^9
```

Keep the time and the result in two variables

```mathematica
In[4]:= {t, r} = Timing[PrimeQ[2^521 - 1]]; r
Out[4]= True
```

```mathematica
In[5]:= t >= 0
Out[5]= True
```

Processor time: waiting is not counted

```mathematica
In[6]:= First[Timing[Pause[1/10]]] < 1/20
Out[6]= True
```

By the clock it is

```mathematica
In[7]:= First[AbsoluteTiming[Pause[1/10]]] >= 1/10
Out[7]= True
```

End with a semicolon to hide a large result

```mathematica
In[8]:= Last[Timing[a = 5; a^2;]] === Null
Out[8]= True
```

More work takes more time

```mathematica
In[9]:= First[Timing[Total[Range[10]]]] < First[Timing[Do[k^2, {k, 10^5}]]]
Out[9]= True
```

The argument is held, so that its evaluation can be measured

```mathematica
In[10]:= Attributes[Timing]
Out[10]= {HoldAll, Protected, SequenceHold}
```

## Implementation notes

**Algorithm.** `builtin_timing` reads the C function `clock`, evaluates its argument once with `evaluate`,
and reads `clock` again. The difference divided by `CLOCKS_PER_SEC` is the first element of the list
returned, the value the second. The argument arrives unevaluated because `Timing` has the
attribute `HoldAll`; without it the work would be done before the function is called. The
attribute is set in the table in `src/attr.c`.

`clock` counts the processor time of the process, summed over threads. `AbsoluteTiming`, in the same
file, does the same with a monotonic wall clock.

**Data structures.** The two-element result list.

**Complexity / limits.** The overhead is two clock readings. The resolution is normally a microsecond, and
an evaluation shorter than that can give `0.`. Printing the result is not included. With any number of
arguments other than one the call stays unevaluated. Attributes `HoldAll`, `Protected`, `SequenceHold`.

- `HoldAll`, `Protected`, `SequenceHold`.
- Returns `{timing, result}`.
- Includes only CPU time spent evaluating the expression, **summed over threads**.
  A threaded NDArray path or a BLAS call is therefore over-reported by roughly the
  core count — use `AbsoluteTiming` to measure how long something actually took.

**Attributes:** `HoldAll`, `Protected`, `SequenceHold`.

## References

**See also:** [HoldAll](../../expression-information/HoldAll/), [Protected](../../expression-information/Protected/), [SequenceHold](../../expression-information/SequenceHold/), [AbsoluteTiming](../../time-and-date/AbsoluteTiming/)

- Source: [`src/datetime.c`](https://github.com/stblake/mathilda/blob/main/src/datetime.c)
- Specification: [`docs/spec/builtins/time-and-date.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/time-and-date.md)
- Tests: [`tests/test_audit_time_and_date.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_time_and_date.c)
- Tests: [`tests/test_datetime.c`](https://github.com/stblake/mathilda/blob/main/tests/test_datetime.c)
- Tests: [`tests/test_dsolve.c`](https://github.com/stblake/mathilda/blob/main/tests/test_dsolve.c)
- Tests: [`tests/test_extension_auto_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_extension_auto_builtins.c)

## Notes & additional examples

### Notes

`Timing[expr]` evaluates `expr` once and returns `{time, result}`. The time is processor time in
seconds. It differs from run to run and from machine to machine, and for that reason the examples
here show only the result or a comparison.

- Work in several threads is added up, so for operations on large arrays the time can be longer
  than the wait. Use `AbsoluteTiming` to measure how long you wait.
- A very short evaluation is measured badly; use `RepeatedTiming`.
- A second evaluation can be faster, because intermediate results may be remembered.

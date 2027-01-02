# TimeUsed

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`TimeUsed[]`**

gives the total number of seconds of CPU time used so far in the current Mathilda session.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= TimeUsed[] >= 0
Out[1]= True

In[2]:= Head[TimeUsed[]]
Out[2]= Real
```

### Applications (8)

A real number of seconds

```mathematica
In[3]:= Head[TimeUsed[]]
Out[3]= Real
```

The startup of Mathilda has used some already

```mathematica
In[4]:= TimeUsed[] > 0
Out[4]= True
```

Computing moves it

```mathematica
In[5]:= t = TimeUsed[]; Do[Sin[1. k], {k, 10^5}]; TimeUsed[] > t
Out[5]= True
```

Waiting does not

```mathematica
In[6]:= t = TimeUsed[]; Pause[1/10]; TimeUsed[] - t < 1/20
Out[6]= True
```

The cost of a part of a program

```mathematica
In[7]:= t = TimeUsed[]; r = Total[Range[10^5]]; used = TimeUsed[] - t; {r, used >= 0}
Out[7]= {5000050000, True}
```

More work, more time

```mathematica
In[8]:= t = TimeUsed[]; Do[Sin[1. k], {k, 10^4}]; a = TimeUsed[] - t; Do[Sin[1. k], {k, 10^6}]; TimeUsed[] - t - a > a
Out[8]= True
```

Timing reads the same clock

```mathematica
In[9]:= t = TimeUsed[]; s = First[Timing[Do[k^2, {k, 10^5}]]]; TimeUsed[] - t >= s
Out[9]= True
```

Stop a loop after a fixed amount of processor time

```mathematica
In[10]:= k = 0; t = TimeUsed[]; While[TimeUsed[] - t < 1/20, k++]; k > 0
Out[10]= True
```

## Options & behaviour

The CPU-time value grows with the work done, so these examples report its sign
and head rather than a fixed number.

## Implementation notes

**Algorithm.** `builtin_time_used` returns `clock()/CLOCKS_PER_SEC` as a machine real. `clock` is the C
library function for the processor time of the process, and it is also the source that `Timing` and
`RepeatedTiming` read before and after an evaluation. The difference of two values of `TimeUsed[]` is
therefore comparable with the result of `Timing`.

**Data structures.** None.

**Complexity / limits.** One system call. On Unix systems the value is the sum over all threads of the
process, so work that runs in parallel, such as operations on large arrays, counts once for each
processor core in use. Child processes are not included. On Windows the C library function measures
time by the clock instead. With any argument the call stays unevaluated. `Protected`.

- `Protected`.
- CPU time via `clock()`; does not advance during `Pause` or other idle waits.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Pause](../../time-and-date/Pause/)

- Source: [`src/datetime.c`](https://github.com/stblake/mathilda/blob/main/src/datetime.c)
- Specification: [`docs/spec/builtins/time-and-date.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/time-and-date.md)
- Tests: [`tests/test_audit_protected.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_protected.c)
- Tests: [`tests/test_audit_time_and_date.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_time_and_date.c)
- Tests: [`tests/test_datetime.c`](https://github.com/stblake/mathilda/blob/main/tests/test_datetime.c)
- Tests: [`tests/test_goursat_presentation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_goursat_presentation.c)

## Notes & additional examples

### Notes

`TimeUsed[]` gives the seconds of processor time that the session has used so far, startup included.
It takes no arguments. Time in which Mathilda waits, for input, for a file or in `Pause`, is not
counted. Work done by several threads at once is added up, so it can grow faster than the clock.

Programs started with `Run` or `RunProcess` are not included. For one expression use `Timing`; for time
by the clock use `SessionTime` or `AbsoluteTiming`. The smallest step is `$TimeUnit`.

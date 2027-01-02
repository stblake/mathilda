# RepeatedTiming

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RepeatedTiming[expr]`**

evaluates expr repeatedly and returns a list of the average time in seconds used, together with the result obtained.

**`RepeatedTiming[expr, t]`**

does repeated evaluation for at least t seconds.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

The second part is the result of the expression

```mathematica
In[1]:= Last[RepeatedTiming[Sum[i, {i, 100}], 1/100]]
Out[1]= 5050
```

The first part is the average time, a real number

```mathematica
In[2]:= Head /@ RepeatedTiming[2^100, 1/100]
Out[2]= {Real, Integer}
```

The result kept is that of the first run

```mathematica
In[3]:= n = 0; RepeatedTiming[n++, 1/100][[2]]
Out[3]= 0
```

The expression was evaluated at least four times

```mathematica
In[4]:= n >= 4
Out[4]= True
```

Compare two computations

```mathematica
In[5]:= {fast, slow} = {First[RepeatedTiming[Total[Range[10]], 1/50]], First[RepeatedTiming[Total[Range[10^5] + 0.5], 1/50]]}; fast < slow
Out[5]= True
```

The second argument is the least time to spend

```mathematica
In[6]:= First[AbsoluteTiming[RepeatedTiming[1 + 1, 1/5]]] >= 1/5
Out[6]= True
```

Processor time is measured, so waiting does not count

```mathematica
In[7]:= First[RepeatedTiming[Pause[1/50], 1/1000]] < 1/50
Out[7]= True
```

```mathematica
In[8]:= Attributes[RepeatedTiming]
Out[8]= {HoldFirst, Protected, SequenceHold}
```

## Implementation notes

**Algorithm.** `builtin_repeated_timing` evaluates its held first argument in a loop. Each run is measured
with the C function `clock`, which counts processor time, and the value is stored. The loop ends when
there have been at least four runs and the processor time since the start has reached the target,
one second unless the second argument says otherwise. The value of the first run is kept and the others
are freed.

The times are then sorted, a quarter of them is dropped at each end, and the mean of the rest is the
result. Runs disturbed by other work on the machine therefore have little influence.

**Data structures.** A growing array with one double for each run.

**Complexity / limits.** The total time is the target plus at most one run, or four runs if that is
longer. The resolution is that of `clock`, normally a microsecond, so very short expressions have
a coarse time. Work in several threads is added up. An expression that only waits uses no
processor time; with one that does, the loop can go on far longer than the target. A second argument
that is not a real number leaves the call unevaluated. Attributes `HoldFirst`, `Protected`,
`SequenceHold`.

- `HoldFirst`, `Protected`, `SequenceHold`.
- Returns `{average_timing, result}`.
- Does repeated evaluation for at least `t` seconds. Default is 1 second.
- Gives a trimmed mean of the timings obtained, discarding lower and upper quartiles.
- Always evaluates `expr` at least four times.

**Attributes:** `HoldFirst`, `Protected`, `SequenceHold`.

## References

**See also:** [N](../../arithmetic/N/), [HoldFirst](../../expression-information/HoldFirst/), [Protected](../../expression-information/Protected/), [SequenceHold](../../expression-information/SequenceHold/)

- Source: [`src/datetime.c`](https://github.com/stblake/mathilda/blob/main/src/datetime.c)
- Specification: [`docs/spec/builtins/time-and-date.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/time-and-date.md)
- Tests: [`tests/test_audit_time_and_date.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_time_and_date.c)
- Tests: [`tests/test_datetime.c`](https://github.com/stblake/mathilda/blob/main/tests/test_datetime.c)

## Notes & additional examples

### Notes

`RepeatedTiming[expr]` evaluates `expr` again and again for about one second and returns
`{time, result}`, where the time is the average for one evaluation in seconds. `RepeatedTiming[expr, t]`
goes on for at least `t` seconds of processor time. There are always at least four evaluations, so
a slow expression takes at least four times its own time.

Use it for short computations, for which a single `Timing` is too coarse. Since `expr` is
evaluated many times, its side effects are repeated. A function that remembers its values is fast
from the second run on, and the average shows that, not the first run.

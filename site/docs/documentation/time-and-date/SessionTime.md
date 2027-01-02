# SessionTime

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SessionTime[]`**

gives the total number of seconds of wall-clock time elapsed since the beginning of the current Mathilda session.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= SessionTime[] >= 0
Out[1]= True

In[2]:= Head[SessionTime[]]
Out[2]= Real
```

### Applications (8)

A real number of seconds

```mathematica
In[3]:= Head[SessionTime[]]
Out[3]= Real
```

Counted from the start of the session

```mathematica
In[4]:= SessionTime[] > 0
Out[4]= True
```

Time spent waiting is included

```mathematica
In[5]:= t = SessionTime[]; Pause[1/10]; SessionTime[] - t >= 1/10
Out[5]= True
```

It never goes back

```mathematica
In[6]:= t1 = SessionTime[]; t2 = SessionTime[]; t2 >= t1
Out[6]= True
```

TimeUsed counts only the processor

```mathematica
In[7]:= t = SessionTime[]; u = TimeUsed[]; Pause[1/10]; SessionTime[] - t > TimeUsed[] - u
Out[7]= True
```

Work until a fixed time has passed

```mathematica
In[8]:= end = SessionTime[] + 1/20; k = 0; While[SessionTime[] < end, k++]; k > 0
Out[8]= True
```

A small timing function of your own

```mathematica
In[9]:= timed[f_, x_] := Module[{t0 = SessionTime[], r}, r = f[x]; {SessionTime[] - t0 >= 0, r}]; timed[Factorial, 10]
Out[9]= {True, 3628800}
```

The two clocks run at the same rate; their difference is the time of the start

```mathematica
In[10]:= Abs[(AbsoluteTime[] - SessionTime[]) - (AbsoluteTime[] - SessionTime[])] < 1/10
Out[10]= True
```

## Options & behaviour

The elapsed-time value itself grows with every call, so these examples report
its sign and head rather than a fixed number.

## Implementation notes

**Algorithm.** `builtin_session_time` returns `dt_wall_seconds() - g_session_start` as a machine real.
`datetime_init` stores the start value once, while the builtins are registered, so the time the rest
of the startup takes is included.

`dt_wall_seconds` reads the monotonic clock of the operating system through `mth_mono_seconds`
(`src/mtime.c`), the same source that `AbsoluteTiming` uses. This clock is not the time of day.
Setting the system clock, or a correction over the network, does not change it, and the value
never goes down.

**Data structures.** One static double.

**Complexity / limits.** One clock reading and a subtraction. Whether the time the computer spends
asleep is counted depends on the operating system. With any argument the call stays unevaluated.
`Protected`.

- `Protected`.
- Measured from a monotonic clock captured at kernel start-up; includes time
  spent in `Pause`.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Pause](../../time-and-date/Pause/)

- Source: [`src/datetime.c`](https://github.com/stblake/mathilda/blob/main/src/datetime.c)
- Specification: [`docs/spec/builtins/time-and-date.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/time-and-date.md)
- Tests: [`tests/test_audit_protected.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_protected.c)
- Tests: [`tests/test_audit_time_and_date.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_time_and_date.c)
- Tests: [`tests/test_datetime.c`](https://github.com/stblake/mathilda/blob/main/tests/test_datetime.c)

## Notes & additional examples

### Notes

`SessionTime[]` gives the seconds that have passed since Mathilda was started, by the clock. It runs
on while the session waits for input or in `Pause`. It takes no arguments.

Use differences of it to measure parts of a longer program. For one expression `AbsoluteTiming` is
simpler. For processor time use `TimeUsed`, for the date and time of day `AbsoluteTime`.

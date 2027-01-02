# Pause

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Pause[n]`**

pauses for at least n seconds.

<details>
<summary>Notes</summary>

Pause is accurate only down to a granularity of at least $TimeUnit seconds. The time elapsed during the execution of Pause is counted in SessionTime and AbsoluteTiming, but not in TimeUsed or Timing. An interactive interrupt ends the pause.

</details>

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= Pause[0] === Null
Out[1]= True

In[2]:= Pause[1/100] === Null
Out[2]= True
```

### Applications (10)

Pause returns Null; zero waits not at all

```mathematica
In[3]:= Pause[0] === Null
Out[3]= True
```

Any real number will do, also a fraction

```mathematica
In[4]:= Pause[1/100] === Null
Out[4]= True
```

It waits at least the time asked for

```mathematica
In[5]:= First[AbsoluteTiming[Pause[1/10]]] >= 1/10
Out[5]= True
```

Waiting uses almost no processor time

```mathematica
In[6]:= First[Timing[Pause[1/10]]] < 1/20
Out[6]= True
```

The session clock goes on

```mathematica
In[7]:= t = SessionTime[]; Pause[1/20]; SessionTime[] - t >= 1/20
Out[7]= True
```

A time limit ends the wait

```mathematica
In[8]:= TimeConstrained[Pause[10], 1/10]
Out[8]= $Aborted
```

```mathematica
In[9]:= TimeConstrained[Pause[10], 1/10, "gave up"]
Out[9]= "gave up"
```

Wait between the steps of a loop

```mathematica
In[10]:= n = 0; While[n < 3, n++; Pause[1/100]]; n
Out[10]= 3
```

A negative time does not wait

```mathematica
In[11]:= Pause[-1] === Null
Out[11]= True
```

Without a number the call stays as it is

```mathematica
In[12]:= Pause[later]
Out[12]= Pause[later]
```

## Implementation notes

**Algorithm.** `builtin_pause` turns its argument into a machine number with `pause_seconds`. Integers,
reals, rationals and arbitrary-precision numbers are converted directly; other expressions go
through `numericalize`, so `Pi` works. If that gives no number the call stays unevaluated.

`pause_sleep` notes the end time on the monotonic clock and sleeps in slices of at most 50 ms
(`mth_sleep_seconds`) until it is reached. Between slices it looks for an interrupt, so Ctrl-C
takes effect at once.

Inside `TimeConstrained` the time left is found first. When it is shorter than the pause, the
function sleeps only until the deadline and records the timeout, and the evaluator then aborts.
Inside `AbortProtect` the whole pause is carried out.

**Data structures.** None.

**Complexity / limits.** Sleeping takes no processor time. Zero, negative and infinite arguments
return at once. The accuracy is that of the timer of the system. `Protected`.

- `Protected`.
- Sleeps on a wall-clock timer (`nanosleep`) that consumes no CPU, so the elapsed
  time is counted by `AbsoluteTiming` and `SessionTime` but **not** by `Timing`
  or `TimeUsed`. `Timing[Pause[1]]` reports ≈ 0; `AbsoluteTiming[Pause[1]]`
  reports ≈ 1.
- Accurate down to a granularity of at least `$TimeUnit` seconds.
- The sleep resumes across signal interruptions, so the full duration is
  observed ("at least `n` seconds"), except an interactive interrupt (Ctrl-C),
  which ends it within 50 ms (not inside `AbortProtect`).
- `n` may be any non-negative number: an integer, real, rational (`Pause[1/4]`),
  or a `NumericQ` symbolic form (`Pause[Pi]`). Zero or negative `n` returns
  immediately. A non-numeric argument leaves `Pause[x]` unevaluated.

**Attributes:** `Protected`.

## References

**See also:** [Null](../../control-flow/Null/), [Protected](../../expression-information/Protected/), [AbsoluteTiming](../../time-and-date/AbsoluteTiming/), [SessionTime](../../time-and-date/SessionTime/), [Timing](../../time-and-date/Timing/), [TimeUsed](../../time-and-date/TimeUsed/), [$TimeUnit](../../time-and-date/$TimeUnit/), [AbortProtect](../../control-flow/AbortProtect/)

- Source: [`src/datetime.c`](https://github.com/stblake/mathilda/blob/main/src/datetime.c)
- Specification: [`docs/spec/builtins/time-and-date.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/time-and-date.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_audit_time_and_date.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_time_and_date.c)
- Tests: [`tests/test_datetime.c`](https://github.com/stblake/mathilda/blob/main/tests/test_datetime.c)
- Tests: [`tests/test_integrate_derivdivides.c`](https://github.com/stblake/mathilda/blob/main/tests/test_integrate_derivdivides.c)

## Notes & additional examples

### Notes

`Pause[n]` waits for at least `n` seconds and returns `Null`. The argument can be any real number,
including exact ones such as `1/4` or `Pi/10`.

The time counts for `AbsoluteTiming` and `SessionTime`, which follow the clock, and not for `Timing`
and `TimeUsed`, which follow the processor. How much longer than asked the wait lasts depends on
the operating system, normally a few milliseconds at most. Ctrl-C ends the wait and the
evaluation.

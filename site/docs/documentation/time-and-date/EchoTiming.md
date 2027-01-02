# EchoTiming

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`EchoTiming[expr]`**

evaluates expr, prints the elapsed wall-clock seconds as \>\> t, and returns the result.

**`EchoTiming[expr, label]`**

prints \>\> label t.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= EchoTiming[Pause[0.1]; 7, "slept:"]
Out[1]= 7
```

### Applications (4)

Prints the elapsed seconds and returns the value

```mathematica
In[2]:= EchoTiming[1 + 1]
Out[2]= 2
```

A label is printed before the time

```mathematica
In[3]:= EchoTiming[Total[Range[10^5]], "sum:"]
Out[3]= 5000050000
```

The result passes through, so EchoTiming can wrap part of a computation

```mathematica
In[4]:= EchoTiming[Pause[0.01]; 42] + 1
Out[4]= 43
```

The argument is held, so the clock starts before it is evaluated

```mathematica
In[5]:= Attributes[EchoTiming]
Out[5]= {HoldFirst, Protected, SequenceHold}
```

## Implementation notes

**Algorithm.** `builtin_echo_timing` (`src/datetime.c`) holds its first argument (`HoldFirst`). It reads `dt_wall_seconds()`, evaluates the argument, and reads the clock again. It prints the elapsed time as a machine real with `echo_print_line(label, t)` (`src/print.c`), the same `>> label value` printer `Echo` uses. It returns the evaluated result.

**Data structures.** None beyond the result and a temporary `Real`.

**Complexity / limits.** It adds two clock reads and one print to the cost of the argument. The time is wall-clock, the clock `AbsoluteTiming` uses, so it varies with machine load. `SequenceHold` means a `Sequence` result is not spliced.

- `HoldFirst`, `Protected`, `SequenceHold`.
- Uses the same monotonic clock as `AbsoluteTiming`. The line is printed
  through `Print` (see `Echo`).

**Attributes:** `HoldFirst`, `Protected`, `SequenceHold`.

## References

**See also:** [HoldFirst](../../expression-information/HoldFirst/), [Protected](../../expression-information/Protected/), [SequenceHold](../../expression-information/SequenceHold/), [AbsoluteTiming](../../time-and-date/AbsoluteTiming/), [Print](../../expression-information/Print/), [Echo](../../expression-information/Echo/)

- Source: [`src/datetime.c`](https://github.com/stblake/mathilda/blob/main/src/datetime.c)
- Specification: [`docs/spec/builtins/time-and-date.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/time-and-date.md)
- Tests: [`tests/test_datetime.c`](https://github.com/stblake/mathilda/blob/main/tests/test_datetime.c)

## Notes & additional examples

### Notes

- `EchoTiming[expr]` evaluates `expr`, prints `>> t` with the elapsed wall-clock seconds (the clock `AbsoluteTiming` uses), and returns the value of `expr`. `EchoTiming[expr, label]` prints `>> label t`.
- The printed time varies from run to run, but the returned value does not.
- Attributes: `HoldFirst`, `Protected`, `SequenceHold`.

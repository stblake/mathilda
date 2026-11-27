### Worked examples

```mathematica
In[1]:= EchoTiming[1 + 1]  (* prints the elapsed seconds and returns the value *)
```

```mathematica
In[1]:= EchoTiming[Total[Range[10^5]], "sum:"]  (* a label is printed before the time *)
```

```mathematica
In[1]:= EchoTiming[Pause[0.01]; 42] + 1  (* the result passes through, so EchoTiming can wrap part of a computation *)
```

```mathematica
In[1]:= Attributes[EchoTiming]  (* the argument is held, so the clock starts before it is evaluated *)
```

### Notes

- `EchoTiming[expr]` evaluates `expr`, prints `>> t` with the elapsed wall-clock seconds (the clock `AbsoluteTiming` uses), and returns the value of `expr`. `EchoTiming[expr, label]` prints `>> label t`.
- The printed time varies from run to run, but the returned value does not.
- Attributes: `HoldFirst`, `Protected`, `SequenceHold`.

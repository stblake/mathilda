### Worked examples

```mathematica
In[1]:= Pause[0] === Null  (* Pause returns Null; zero waits not at all *)
In[2]:= Pause[1/100] === Null  (* any real number will do, also a fraction *)
In[3]:= First[AbsoluteTiming[Pause[1/10]]] >= 1/10  (* it waits at least the time asked for *)
In[4]:= First[Timing[Pause[1/10]]] < 1/20  (* waiting uses almost no processor time *)
In[5]:= t = SessionTime[]; Pause[1/20]; SessionTime[] - t >= 1/20  (* the session clock goes on *)
In[6]:= TimeConstrained[Pause[10], 1/10]  (* a time limit ends the wait *)
In[7]:= TimeConstrained[Pause[10], 1/10, "gave up"]
In[8]:= n = 0; While[n < 3, n++; Pause[1/100]]; n  (* wait between the steps of a loop *)
In[9]:= Pause[-1] === Null  (* a negative time does not wait *)
In[10]:= Pause[later]  (* without a number the call stays as it is *)
```

### Notes

`Pause[n]` waits for at least `n` seconds and returns `Null`. The argument can be any real number,
including exact ones such as `1/4` or `Pi/10`.

The time counts for `AbsoluteTiming` and `SessionTime`, which follow the clock, and not for `Timing`
and `TimeUsed`, which follow the processor. How much longer than asked the wait lasts depends on
the operating system, normally a few milliseconds at most. Ctrl-C ends the wait and the
evaluation.

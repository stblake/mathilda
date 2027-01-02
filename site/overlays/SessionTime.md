### Worked examples

```mathematica
In[1]:= Head[SessionTime[]]  (* a real number of seconds *)
In[2]:= SessionTime[] > 0  (* counted from the start of the session *)
In[3]:= t = SessionTime[]; Pause[1/10]; SessionTime[] - t >= 1/10  (* time spent waiting is included *)
In[4]:= t1 = SessionTime[]; t2 = SessionTime[]; t2 >= t1  (* it never goes back *)
In[5]:= t = SessionTime[]; u = TimeUsed[]; Pause[1/10]; SessionTime[] - t > TimeUsed[] - u  (* TimeUsed counts only the processor *)
In[6]:= end = SessionTime[] + 1/20; k = 0; While[SessionTime[] < end, k++]; k > 0  (* work until a fixed time has passed *)
In[7]:= timed[f_, x_] := Module[{t0 = SessionTime[], r}, r = f[x]; {SessionTime[] - t0 >= 0, r}]; timed[Factorial, 10]  (* a small timing function of your own *)
In[8]:= Abs[(AbsoluteTime[] - SessionTime[]) - (AbsoluteTime[] - SessionTime[])] < 1/10  (* the two clocks run at the same rate; their difference is the time of the start *)
```

### Notes

`SessionTime[]` gives the seconds that have passed since Mathilda was started, by the clock. It runs
on while the session waits for input or in `Pause`. It takes no arguments.

Use differences of it to measure parts of a longer program. For one expression `AbsoluteTiming` is
simpler. For processor time use `TimeUsed`, for the date and time of day `AbsoluteTime`.

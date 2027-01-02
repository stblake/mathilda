### Worked examples

```mathematica
In[1]:= Head[TimeUsed[]]  (* a real number of seconds *)
In[2]:= TimeUsed[] > 0  (* the startup of Mathilda has used some already *)
In[3]:= t = TimeUsed[]; Do[Sin[1. k], {k, 10^5}]; TimeUsed[] > t  (* computing moves it *)
In[4]:= t = TimeUsed[]; Pause[1/10]; TimeUsed[] - t < 1/20  (* waiting does not *)
In[5]:= t = TimeUsed[]; r = Total[Range[10^5]]; used = TimeUsed[] - t; {r, used >= 0}  (* the cost of a part of a program *)
In[6]:= t = TimeUsed[]; Do[Sin[1. k], {k, 10^4}]; a = TimeUsed[] - t; Do[Sin[1. k], {k, 10^6}]; TimeUsed[] - t - a > a  (* more work, more time *)
In[7]:= t = TimeUsed[]; s = First[Timing[Do[k^2, {k, 10^5}]]]; TimeUsed[] - t >= s  (* Timing reads the same clock *)
In[8]:= k = 0; t = TimeUsed[]; While[TimeUsed[] - t < 1/20, k++]; k > 0  (* stop a loop after a fixed amount of processor time *)
```

### Notes

`TimeUsed[]` gives the seconds of processor time that the session has used so far, startup included.
It takes no arguments. Time in which Mathilda waits, for input, for a file or in `Pause`, is not
counted. Work done by several threads at once is added up, so it can grow faster than the clock.

Programs started with `Run` or `RunProcess` are not included. For one expression use `Timing`; for time
by the clock use `SessionTime` or `AbsoluteTiming`. The smallest step is `$TimeUnit`.

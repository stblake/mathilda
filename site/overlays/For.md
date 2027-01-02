### Worked examples

```mathematica
In[1]:= s = 0; For[i = 1, i <= 5, i++, s += i]; {s, i}  (* The loop variable is not local: it keeps the value that ended the loop *)
In[2]:= For[r = {}; i = 10, i > 0, i -= 3, AppendTo[r, i]]; r  (* The first part may hold several statements *)
In[3]:= For[r = {}; a = 0; b = 5, a < b, a++; b--, AppendTo[r, {a, b}]]; r  (* Two variables *)
In[4]:= For[n = 27; k = 0, n != 1, k++, n = If[EvenQ[n], n/2, 3 n + 1]]; k  (* The number of steps of the Collatz iteration from 27 *)
In[5]:= For[i = 1, 2^i < 1000, i++]; i  (* Without a body: the first power of 2 that is at least 1000 *)
In[6]:= r = {}; For[i = 1, i <= 10, i++, If[OddQ[i], Continue[]]; AppendTo[r, i]]; r  (* After Continue the step i++ is still made *)
In[7]:= For[i = 1, True, i++, If[i^2 > 50, Break[]]]; i
In[8]:= For[i = 1, i < 100, i++, If[i^2 > 150, Return[i, For]]]  (* Return with the head For gives the loop a value *)
In[9]:= firstPrimeAfter[m_] := Module[{k}, For[k = m + 1, True, k++, If[PrimeQ[k], Return[k, Module]]]]; firstPrimeAfter[100]
In[10]:= For[i = 1, i < lim, i++, "never"]; i  (* A test that stays undecided is not True, so the body does not run *)
In[11]:= Attributes[For]
```

### Notes

- `For[start, test, incr, body]` evaluates `start` once. Then, as long as `test` gives `True`, it evaluates `body` and after it `incr`. The test comes first, so the body may not run at all.
- The value is `Null`. A plain `Return[v]` in the body is passed on to the function that contains the loop; `Return[v, For]` ends only the loop.
- Variables used in the loop are ordinary variables. Put the loop into a `Module` to keep them local, or use `Do`.
- The parts are separated by commas and the statements inside one part by semicolons.
- Attributes: `HoldAll`, `Protected`.

### Worked examples

```mathematica
In[1]:= N[BesselJZero[0, 1]]
In[2]:= N[BesselJZero[0, 1], 40]
In[3]:= N[BesselJZero[1, {1, 2, 3}]]  (* The first three zeros of BesselJ[1, x] *)
In[4]:= BesselJ[1, N[BesselJZero[1, 2]]] // Chop  (* It is a zero *)
In[5]:= {N[BesselJZero[1/2, 3]], 3. Pi}  (* For order 1/2 the function is a sine *)
In[6]:= N[BesselJZero[0, 1, 10]]  (* The first zero greater than 10 *)
In[7]:= N[BesselJZero[0, 10^6]]
In[8]:= BesselJZero[2, 1]  (* Exact calls stay symbolic *)
In[9]:= N[BesselJZero[1, 1]/BesselJZero[0, 1]]  (* Ratio of the two lowest tones of a circular drum *)
In[10]:= Product[1 - x^2/BesselJZero[n, k]^2, {k, 1, Infinity}]  (* The product over all zeros gives the Bessel function back *)
In[11]:= {Sum[1/BesselJZero[0., k]^2, {k, 1, 1000}], 1/4.}  (* Rayleigh's sum over the zeros tends to 1/4 *)
```

### Notes

`BesselJZero[n, k]` is the `k`-th positive zero of `BesselJ[n, x]`. `BesselJZero[n, k, x0]` is the `k`-th zero greater than `x0`. A zero at the origin is not counted.

- An exact call stays symbolic; it is an exact name for the number. Use `N`, or an inexact argument, for the value.
- The order must be real and greater than -1, and `k` a positive integer.
- The three-argument form is evaluated at machine precision only.
- Zeros give the resonances of circular membranes and waveguides: a drum of radius `a` and wave speed `c` has the frequencies `c BesselJZero[n, k]/(2 Pi a)`.
- See also: `BesselJ`, `AiryAiZero`.

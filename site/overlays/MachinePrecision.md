### Worked examples

```mathematica
In[1]:= N[MachinePrecision]  (* As a number of decimal digits *)
In[2]:= N[53 Log10[2]]  (* From the 53 binary digits of a double *)
In[3]:= Precision[1.5]  (* The precision of a machine number *)
In[4]:= {N[Pi, MachinePrecision], N[Pi, 30]}
In[5]:= Map[Precision, {1, 1., N[1, 20]}]
In[6]:= Precision[N[Pi, 30] + 1.]  (* One machine number makes the result one *)
In[7]:= SetPrecision[1/3, MachinePrecision]
In[8]:= NIntegrate[Exp[-x^2], {x, 0, 1}, WorkingPrecision -> MachinePrecision]
In[9]:= Options[NIntegrate, WorkingPrecision]  (* The default setting of numerical functions *)
```

### Notes

`MachinePrecision` stands for the precision of ordinary floating-point numbers, about 15.95 decimal digits. It can be used wherever a precision is asked for: in `N`, `SetPrecision` and the option `WorkingPrecision`.

- With `MachinePrecision` the calculation uses the processor's double-precision arithmetic, which is fast. A number, such as `WorkingPrecision -> 16`, asks for software arithmetic with that many digits instead.
- `Precision` returns the symbol itself and not its value. That separates machine numbers from others with nearly the same number of digits.
- See also: `Precision`, `N`, `SetPrecision`, `WorkingPrecision`, `$MachinePrecision`.

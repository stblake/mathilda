### Worked examples

```mathematica
In[1]:= Head[3.14]  (* The head of approximate numbers *)
In[2]:= Head[N[Pi, 30]]  (* Arbitrary-precision numbers have the same head *)
In[3]:= Cases[{1, 2.5, x, 3/2, 1. + 2. I}, _Real]  (* Select the approximate real numbers *)
In[4]:= f[x_Real] := "approximate"; f[_] := "other"; {f[2.], f[2], f[Pi]}  (* A definition for approximate numbers only *)
In[5]:= c = Compile[{{x, _Real}}, x^2 + 1]; c[1.5]  (* The type of an argument of a compiled function *)
In[6]:= s = OpenWrite["/tmp/mathilda_real.txt"]; WriteString[s, "6.022e23 42"]; Close[s]; ReadList["/tmp/mathilda_real.txt", Real]  (* Read numbers from a file as approximate numbers *)
```

### Notes

`Real` is the head of approximate real numbers, both machine numbers and arbitrary-precision numbers. The pattern `_Real` matches them. It does
not match integers, fractions or exact constants such as `Pi`, although these are real numbers in the mathematical sense; the domain is
called `Reals`. A complex number has the head `Complex`.

In `Read` and `ReadList`, `Real` is a type: numbers are read as approximate numbers, even if they are written without a decimal
point, and the exponent notation `1.5e3` is accepted.

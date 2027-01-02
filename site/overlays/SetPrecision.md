### Worked examples

```mathematica
In[1]:= SetPrecision[1.5, 30]
Out[1]= 1.5

In[2]:= Precision[SetPrecision[1.5, 30]]
Out[2]= 30.103
```

Applied to an exact constant, `SetPrecision` produces a high-precision numeric
value — here 50 correct digits of `Pi`:

```mathematica
In[1]:= SetPrecision[Pi, 50]
Out[1]= 3.1415926535897932384626433832795028841971693993751
```

It also re-rounds an exact rational to a chosen precision:

```mathematica
In[1]:= SetPrecision[1/3, 40]
Out[1]= 0.33333333333333333333333333333333333333332
```

```mathematica
In[5]:= SetPrecision[0.1, 30]  (* the binary digits of the machine number 0.1, not those of 1/10 *)
In[6]:= SetPrecision[0.1, Infinity]  (* its exact value as a fraction *)
In[7]:= SetPrecision[N[Pi, 50], MachinePrecision]  (* back to a machine number *)
In[8]:= SetPrecision[{1/3, Sqrt[2]}, 20]  (* threads over lists *)
In[9]:= SetPrecision[x/3 + Pi, 10]  (* every number in a symbolic expression is converted *)
```

### Notes

`SetPrecision[x, n]` returns a value equal to `x` but carrying `n` digits of precision; the printed form may look unchanged while the internal precision is raised (confirm with `Precision`). Padding extra digits onto a machine-precision number introduces meaningless trailing bits, so only widen precision when the original value genuinely has them.

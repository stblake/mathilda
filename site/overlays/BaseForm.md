### Worked examples

```mathematica
In[1]:= BaseForm[10, 2]  (* ten in binary *)
In[2]:= BaseForm[{10, 255, 4096}, 16]  (* every number in an expression is shown in the base *)
In[3]:= 2^^1010 + 16^^ff  (* the printed form can be typed in again *)
In[4]:= BaseForm[0.75, 2]  (* machine reals work as well *)
In[5]:= BaseForm[0.1, 16]  (* the digits show that 0.1 is not exact in binary *)
In[6]:= BaseForm[1/3, 3]  (* numerator and denominator are converted separately *)
In[7]:= BaseForm[2^100, 36]  (* digits above nine are the letters a to z *)
In[8]:= BaseForm[10, 2] + 1  (* it is a wrapper, not a number, so arithmetic stops here *)
In[9]:= First[BaseForm[10, 2]] + 1  (* take the number out first *)
In[10]:= ToString[BaseForm[100, 7]]  (* the digits as a string, with the base in front *)
In[11]:= IntegerDigits[10, 2]  (* for digits to compute with, use IntegerDigits *)
In[12]:= Table[BaseForm[n, 2], {n, 0, 7}]  (* count in binary *)
```

### Notes

`BaseForm[expr, b]` changes only how `expr` is printed. Integers and machine reals appear as
`b^^digits`, for a base from 2 to 36. The value is unchanged.

- Exponents and coefficients are converted too: `BaseForm[x^2, 2]` prints `x^2^^10`.
- A real prints as many digits as its 53-bit mantissa holds in that base, without rounding.
- Arbitrary-precision reals are printed in base 10.
- With a base outside 2 to 36 or one that is not an integer, the call is printed as it is.
- `InputForm` and `FullForm` show the wrapper, `BaseForm[10, 2]`.

`IntegerString[n, b]` gives the digits alone, and `FromDigits["1010", 2]` reads them.

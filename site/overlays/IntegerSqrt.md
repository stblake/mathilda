### Worked examples

```mathematica
In[1]:= IntegerSqrt[17]  (* The integer part of the square root *)
In[2]:= IntegerSqrt[{15, 16, 24, 25}]  (* Threads over lists *)
In[3]:= IntegerSqrt[2 10^40]  (* The first 21 digits of Sqrt[2] *)
In[4]:= IntegerSqrt[10^30 - 1]  (* Exact, where rounding a machine square root would give 10^15 *)
In[5]:= IntegerSqrt[50/3]  (* A rational or real number is rounded down first *)
In[6]:= IntegerSqrt[10.7]
In[7]:= With[{n = 123456789}, IntegerSqrt[n]^2 <= n < (IntegerSqrt[n] + 1)^2]
In[8]:= Select[Range[50], IntegerSqrt[#]^2 == # &]  (* A test for perfect squares *)
In[9]:= With[{n = 8051, a = 90}, {a - IntegerSqrt[a^2 - n], a + IntegerSqrt[a^2 - n]}]  (* Fermat factorisation: 90 is IntegerSqrt[8051] + 1 *)
In[10]:= IntegerSqrt[0]
In[11]:= IntegerSqrt[-4]  (* Negative numbers are left alone *)
```

### Notes

- `IntegerSqrt[n]` is `Floor[Sqrt[n]]`, computed in integers, so it cannot be wrong by one.
- The argument may be a nonnegative integer, rational or machine real. Negative numbers, exact irrational numbers such as `Pi`, and symbols stay unevaluated.
- See also `Sqrt`, `Floor`, `IntegerExponent`.

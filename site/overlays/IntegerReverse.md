### Worked examples

```mathematica
In[1]:= IntegerReverse[1234]
In[2]:= IntegerReverse[1200]  (* Trailing zeros disappear *)
In[3]:= IntegerReverse[6, 2]  (* In base 2: 110 becomes 011 *)
In[4]:= IntegerReverse[12, 10, 5]  (* Read as 00012, so the result is 21000 *)
In[5]:= IntegerReverse[12345, 10, 3]  (* Only the last three digits, 345 *)
In[6]:= IntegerReverse[-123]  (* The sign is kept *)
In[7]:= IntegerReverse[{12, 345}]  (* Threads over lists *)
In[8]:= IntegerReverse[2^100]
In[9]:= Select[Range[100, 200], IntegerReverse[#] == # &]  (* Palindromes *)
In[10]:= Select[Range[13, 200], PrimeQ[#] && PrimeQ[IntegerReverse[#]] && IntegerReverse[#] != # &]  (* Primes that are still prime backwards *)
In[11]:= IntegerReverse[Range[0, 7], 2, 3]  (* The bit-reversal order of a fast Fourier transform *)
In[12]:= NestWhileList[# + IntegerReverse[#] &, 87, IntegerReverse[#] != # &]  (* Reverse and add until a palindrome appears *)
```

### Notes

- `IntegerReverse[n, b, len]` is `FromDigits[Reverse[IntegerDigits[n, b, len]], b]`, with the sign of `n` kept. The base `b` is 10 unless it is given.
- Reversing twice gives back `n` only when `n` does not end in a zero digit, or when `len` is given.
- The base must be a machine integer of at least 2. A symbolic `n` stays unevaluated.
- See also `IntegerDigits`, `FromDigits`, `Reverse`.

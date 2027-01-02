### Worked examples

```mathematica
In[1]:= Cos[x] + O[x]^5  (* Expands the rest to the same order *)
In[2]:= 1 + x + x^2 + x^3 + O[x]^3  (* Higher terms are dropped *)
In[3]:= (1 + x + O[x]^3)^2  (* Arithmetic keeps track of the order *)
In[4]:= (1 + x + O[x]^3) (1 - x + O[x]^2)  (* The result is as good as the worse factor *)
In[5]:= Exp[x + O[x]^4]
In[6]:= Log[x] + O[x, 1]^3  (* About the point 1 *)
In[7]:= O[x, Infinity]^2  (* Terms in 1/x, for large x *)
In[8]:= x^2 O[x]^3
In[9]:= D[Sin[x] + O[x]^5, x]  (* One order is lost *)
In[10]:= Integrate[1 + x + O[x]^3, x]  (* One order is gained *)
In[11]:= Normal[Cos[x] + O[x]^5]  (* Drop the order term *)
In[12]:= FullForm[O[x]^3]
In[13]:= (Sin[x] - x + O[x]^6)/x^3  (* The limit at 0 can be read off *)
```

### Notes

`O[x]^n` stands for omitted terms of order `x^n` and higher. `O[x, x0]^n` stands for terms of order `(x - x0)^n`. Adding it to an expression turns the sum into a power series truncated at that order.

- The result is a `SeriesData` object. Arithmetic, powers, elementary functions, `D` and `Integrate` work on it and keep the right order.
- Replacing `x` by a number in a series object does not work, because the omitted terms have no value. Apply `Normal` first.
- At `x0 = Infinity` the expansion variable is `1/x`.
- See also: `Series`, `SeriesData`, `Normal`, `ComposeSeries`, `InverseSeries`.

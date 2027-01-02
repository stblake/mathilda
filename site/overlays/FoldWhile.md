### Worked examples

```mathematica
In[1]:= FoldWhile[Plus, 0, Range[10], # < 20 &]  (* Adding 1, 2, 3, ... until the sum is no longer below 20 *)
In[2]:= FoldWhileList[Plus, 0, Range[10], # < 20 &]  (* All the values: the last one is the first that fails the test *)
In[3]:= FoldWhile[Times, 1, Prime[Range[100]], # < 1000 &]  (* The first product of consecutive primes that reaches 1000 *)
In[4]:= FoldWhile[Plus, 0, {1, 2, 3}, # < 100 &]  (* When the list runs out the result is that of Fold *)
In[5]:= FoldWhile[Plus, 50, {1, 2, 3}, # < 20 &]  (* The test is applied to the starting value first *)
In[6]:= FoldWhile[GCD, 0, {12, 18, 35, 70}, # != 1 &]  (* A greatest common divisor that stops at 1 *)
In[7]:= k = 0; FoldWhile[(k++; #1 + #2) &, 0, Range[1000], # < 10 &]; k  (* Only four steps were made *)
In[8]:= FoldWhile[f, x, {a, b}, True &]  (* A test that always holds *)
In[9]:= FoldWhile[f, x, {a, b}, test]  (* The value test[x] is not True, so nothing is done *)
In[10]:= FoldWhile[Plus, 0, {}, # < 20 &]
In[11]:= Attributes[FoldWhile]
```

### Notes

- `FoldWhile[f, x, list, test]` starts with `x`. As long as `test[value]` is `True` and elements are left, the value becomes `f[value, element]`.
- The result is the first value for which the test does not give `True`, or the last value if the list runs out.
- `NestWhile` does the same for a function of one argument without a list.
- Attributes: `Protected`.

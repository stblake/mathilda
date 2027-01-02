# FoldWhile

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FoldWhile[f, x, {a1, a2, ...}, test]`**

folds f from x, f\[f\[x, a1\], a2\] ..., while test of the current value gives True, and returns the first value for which it does not (or the last value when the list runs out).

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

Adding 1, 2, 3, ... until the sum is no longer below 20

```mathematica
In[1]:= FoldWhile[Plus, 0, Range[10], # < 20 &]
Out[1]= 21
```

All the values: the last one is the first that fails the test

```mathematica
In[2]:= FoldWhileList[Plus, 0, Range[10], # < 20 &]
Out[2]= {0, 1, 3, 6, 10, 15, 21}
```

The first product of consecutive primes that reaches 1000

```mathematica
In[3]:= FoldWhile[Times, 1, Prime[Range[100]], # < 1000 &]
Out[3]= 2310
```

When the list runs out the result is that of Fold

```mathematica
In[4]:= FoldWhile[Plus, 0, {1, 2, 3}, # < 100 &]
Out[4]= 6
```

The test is applied to the starting value first

```mathematica
In[5]:= FoldWhile[Plus, 50, {1, 2, 3}, # < 20 &]
Out[5]= 50
```

A greatest common divisor that stops at 1

```mathematica
In[6]:= FoldWhile[GCD, 0, {12, 18, 35, 70}, # != 1 &]
Out[6]= 1
```

Only four steps were made

```mathematica
In[7]:= k = 0; FoldWhile[(k++; #1 + #2) &, 0, Range[1000], # < 10 &]; k
Out[7]= 4
```

A test that always holds

```mathematica
In[8]:= FoldWhile[f, x, {a, b}, True &]
Out[8]= f[f[x, a], b]
```

The value test[x] is not True, so nothing is done

```mathematica
In[9]:= FoldWhile[f, x, {a, b}, test]
Out[9]= x
```

```mathematica
In[10]:= FoldWhile[Plus, 0, {}, # < 20 &]
Out[10]= 0

In[11]:= Attributes[FoldWhile]
Out[11]= {Protected}
```

## Implementation notes

**Algorithm.** `builtin_foldwhile` calls `foldwhile_core`, which it shares with `FoldWhileList`. It needs exactly four arguments, and the third one must be a list. The loop works on the current value, which is x at the beginning. It evaluates `test[value]` and stops unless the result is the symbol `True`, so an undecided test stops the loop as well. Then it takes the next element, evaluates `f[value, element]`, and continues with the result. It also stops when no element is left. This form returns the value at which the loop stopped.

The test is applied to each value exactly once, and never to the value that is reached with the last element, since there is nothing left to decide.

**Data structures.** Only the current value is kept.

**Complexity / limits.** At most one application of `f` and one of `test` per element. The whole list is an ordinary argument and is evaluated before the loop starts, so an early stop saves the applications of `f` and not the creation of the list. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [FoldWhileList](../../functional-programming/FoldWhileList/), [True](../../control-flow/True/), [Protected](../../expression-information/Protected/)

- Source: [`src/funcutil.c`](https://github.com/stblake/mathilda/blob/main/src/funcutil.c)
- Specification: [`docs/spec/builtins/functional-programming.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/functional-programming.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

- `FoldWhile[f, x, list, test]` starts with `x`. As long as `test[value]` is `True` and elements are left, the value becomes `f[value, element]`.
- The result is the first value for which the test does not give `True`, or the last value if the list runs out.
- `NestWhile` does the same for a function of one argument without a list.
- Attributes: `Protected`.

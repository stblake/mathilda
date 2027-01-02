# FixedPoint

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FixedPoint[f, expr]`**

starts with expr and applies f repeatedly until the result no longer changes, returning the final value.

**`FixedPoint[f, expr, n]`**

stops after at most n applications of f, returning the last value obtained even if a fixed point has not been reached.

**`FixedPoint[f, expr, SameTest -> s]`**

**`FixedPoint[f, expr, n, SameTest -> s]`**

uses the binary predicate s instead of SameQ to test successive pairs.

**`FixedPoint[f, expr]`**

gives the last element of FixedPointList\[f, expr\].

<details>
<summary>Notes</summary>

Throw can be used inside f to exit early.

</details>

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

The function is applied until the value no longer changes

```mathematica
In[1]:= FixedPoint[Floor[#/2] &, 100]
Out[1]= 0
```

All the values on the way

```mathematica
In[2]:= FixedPointList[Floor[#/2] &, 20]
Out[2]= {20, 10, 5, 2, 1, 0, 0}
```

The solution of cos x = x

```mathematica
In[3]:= FixedPoint[Cos, 1.0]
Out[3]= 0.739085
```

At most three steps

```mathematica
In[4]:= FixedPoint[Cos, 1.0, 3]
Out[4]= 0.65429
```

With exact input the steps stay exact, and without a limit they would never end

```mathematica
In[5]:= FixedPoint[Cos, 1, 3]
Out[5]= Cos[Cos[Cos[1]]]
```

Four Newton steps for the square root of 2

```mathematica
In[6]:= FixedPoint[(# + 2/#)/2 &, 1, 4]
Out[6]= 665857/470832
```

Stopping as soon as two values are close

```mathematica
In[7]:= FixedPoint[(# + 2/#)/2 &, 1., SameTest -> (Abs[#1 - #2] < 0.01 &)]
Out[7]= 1.41422
```

The set that is closed under doubling modulo 7

```mathematica
In[8]:= FixedPoint[Union[#, Mod[2 #, 7]] &, {1}]
Out[8]= {1, 2, 4}
```

Applying rules until nothing changes, as ReplaceRepeated does

```mathematica
In[9]:= FixedPoint[# /. {a -> b, b -> c} &, {a, b}]
Out[9]= {c, c}
```

Throw leaves the iteration

```mathematica
In[10]:= Catch[FixedPoint[If[# > 50, Throw[#], 2 #] &, 1]]
Out[10]= 64
```

No step at all

```mathematica
In[11]:= FixedPoint[f, x, 0]
Out[11]= x
```

```mathematica
In[12]:= Options[FixedPoint]
Out[12]= {SameTest -> Automatic}
```

## Implementation notes

**Algorithm.** `builtin_fixedpoint` and `builtin_fixedpointlist` share `fixedpoint_impl`; a flag says whether the last value or the whole list is returned. `parse_fp_opts` reads an optional step count (a non-negative integer or `Infinity`) and the option `SameTest`.

Without these two, `numloop_fixedpoint` is tried first. It runs the iteration on machine numbers if the start value is a machine real and the function is a pure function made of numeric operations, and declines otherwise.

The general iteration is `iter_run` with the callback `fixedpoint_step`: it applies `f` to the last value, evaluates, and compares the result with the value before it, either as `SameQ` does or by evaluating `g[old, new]` and testing for `True`. `Throw`, `Abort` and `Return` raised by `f` end the iteration and are passed on.

**Data structures.** An `ExprBuf`, a growing array of the values; `FixedPointCtx` carries the function and the test.

**Complexity / limits.** One application and one comparison per step. An iteration without a step count is given up after 1000000 applications (`ITER_SAFETY_CAP`) and the call then stays unevaluated. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/funcprog.c`](https://github.com/stblake/mathilda/blob/main/src/funcprog.c)
- Specification: [`docs/spec/builtins/functional-programming.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/functional-programming.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_audit_functional_programming.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_functional_programming.c)
- Tests: [`tests/test_catch_throw.c`](https://github.com/stblake/mathilda/blob/main/tests/test_catch_throw.c)

## Notes & additional examples

### Options

| option | default | meaning |
|---|---|---|
| `SameTest` | `Automatic` | the test that compares the last two values. `Automatic` stops when they are identical in the sense of `SameQ`, which ignores the last bit of inexact numbers. A function `g` stops when `g[old, new]` gives `True`. |

### Notes

- `FixedPoint[f, x]` computes `f[x]`, `f[f[x]]`, ... and gives the first value that equals the one before it. `FixedPoint[f, x, n]` makes at most `n` steps and gives the last value reached.
- An iteration may go around in a cycle, or grow for ever. Give a maximum number of steps if that is possible.
- A negative `n` issues `FixedPoint::intnm`.
- Attributes: `Protected`.

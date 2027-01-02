# The arithmetic model

This page specifies how Mathilda computes with inexact numbers: the formats, the
rounding, what `Precision` and `Accuracy` mean, how operands of different precision
combine, how inexact numbers compare, and what is guaranteed. It assumes you know
floating-point arithmetic. For a first tour of the number types, start with
[Arithmetic](04-arithmetic.md).

The central fact is this:

!!! warning "Mathilda does not use significance arithmetic"
    An arbitrary-precision number is a fixed-width binary floating-point number.
    Its precision is the **width of its significand**. It is not an estimate of how many
    digits are correct, no error bound is carried, and cancellation does not reduce
    it. Tracking error is up to you; [section 5](#5-fixed-precision-not-significance-arithmetic)
    shows what that means and [section 11](#11-controlling-the-error) what to do about it.

Every transcript below was produced by the Mathilda binary (version 0.7767, macOS,
x86-64). Results that depend on the platform are marked. Most results are shown
through `InputForm`, because the default display rounds machine numbers to six digits.

## 1. Number formats

| Kind | Representation | Significand | Exponent range | `Precision` |
|---|---|---|---|---|
| exact | GMP integers, rationals, and complex numbers with such parts | – | – | `Infinity` |
| machine | IEEE 754 binary64, normal numbers and zeros only | 53 bits | 2.2·10^−308 to 1.8·10^308 | `MachinePrecision` |
| extended-range machine | MPFR | 53 bits | that of the next row | `MachinePrecision` |
| arbitrary precision | MPFR, radix 2 | set by the digits requested, never 53 | about 10^±323228496 | the digits requested |

### Machine numbers and the ends of their range

Subnormal numbers, infinities and NaNs are not used as values. When a machine operation leaves
the normal range in either direction, the result is recomputed as a 53-bit MPFR number. Precision is
therefore not lost gradually below 2.2·10^−308, and 10^309 is an ordinary value:

```mathematica
In[1]:= big = 1.*^308 * 10.
Out[1]= 1.0*^309

In[2]:= {Precision[big], MachineNumberQ[big], MachineNumberQ[big/100.]}
Out[2]= {MachinePrecision, False, True}

In[3]:= {$MinMachineNumber/2, 1.*^-200 * 1.*^-200, Exp[1000.]} // InputForm
Out[3]= {1.1125369292536007*^-308, 1.0*^-400, 1.970071114017047*^434}

In[4]:= 1.*^-300 * 1.*^-300 * 1.*^300 * 1.*^300
Out[4]= 1.0
```

Such a number is machine precision to `Precision` and in every rule below, but
`MachineNumberQ` is `False` because it is not stored as a double. It becomes a double again as
soon as a result is back in range.

Past MPFR's own range the result is the symbol `Overflow[]` or `Underflow[]`, with the
message `General::ovfl` or `General::unfl`. `Overflow[]` has no sign and absorbs what it
meets; `Underflow[]` stands for a nonzero quantity:

```mathematica
In[5]:= {$MinNumber, $MaxNumber}
Out[5]= {2.38256*^-323228497, 2.09858*^323228496}

In[6]:= {Exp[10.^25], Exp[-10.^10], 1/Overflow[], Overflow[] - Overflow[], Underflow[] == 0}
Out[6]= {Overflow[], Underflow[], Underflow[], Overflow[], False}
```

### Arbitrary-precision numbers

A request for *d* decimal digits allocates ⌈*d* log₂ 10⌉ + 16 bits. The 16 extra are guard
bits: they take part in all arithmetic, but `Precision` does not count them. Because
a 53-bit width marks an extended-range machine number, a request that would give 53 bits
(*d* = 11) is stored with 54.

| Digits requested | 1 | 5 | 10 | 11 | 16 | 20 | 30 | 50 | 100 |
|---|---|---|---|---|---|---|---|---|---|
| Width in bits | 20 | 33 | 50 | 54 | 70 | 83 | 116 | 183 | 349 |

A precision of 10 digits or fewer is thus *narrower* than a double. It is still arbitrary
precision: 16 digits and machine precision are different things, even though they look alike.

```mathematica
In[7]:= {Precision[N[1/3, 16]], Precision[N[1/3]], MachineNumberQ[N[1/3, 16]]}
Out[7]= {16.0, MachinePrecision, False}

In[8]:= Precision[Sin[2.`10]]
Out[8]= 10.0

In[9]:= Log[2, Denominator[SetPrecision[N[1/3, 30], Infinity]]]
Out[9]= 117
```

The last line exposes the significand: 1/3 has binary exponent −1, so the denominator
2^117 means 116 bits. A fractional precision is rounded up to whole bits, so
`` Precision[0.5`30.3] `` is 30.404.

## 2. Rounding

Rounding is to nearest, ties to even, everywhere. There is no way to select another
mode, and no directed rounding outside [`Interval`](#interval). Nothing traps, and the
IEEE exception flags are not visible in the language.

### Basic operations

For two operands of the same kind, `+`, `-`, `*`, `/` and `Sqrt` are **correctly rounded**, in machine
and in arbitrary precision. A quotient `a/b` with an inexact divisor is one division, although it parses as
`a * b^-1`. An exact divisor is different: `x/3` is `x` times the rounded `1/3`, two roundings. Write `x/3.` for one. Mathilda's test suite runs a port of Kahan's PARANOIA in machine arithmetic, at 30, 50 and
100 digits, and with mixed operands. Every mode reports no failure, defect or flaw, and finds 53 bits for the
machine and 116, 183 and 349 for the others. That verdict is for *exact* comparisons. Run with the language's own `==`, which
is tolerant ([section 7](#7-comparison)), PARANOIA objects at once: "Comparison is fuzzy".

```mathematica
In[10]:= 0.1 + 0.2 // InputForm
Out[10]= 0.30000000000000004

In[11]:= exact[x_] := SetPrecision[x, Infinity]

In[12]:= {exact[0.1 + 0.2] - (exact[0.1] + exact[0.2]), 2^-55}
Out[12]= {1/36028797018963968, 1/36028797018963968}
```

`exact` converts a binary number to the rational it equals. The rounding error of
`0.1 + 0.2` is exactly 2^−55, half a unit in the last place of the sum: a tie, and it went to even.

### Other functions

| Operation | Machine | Arbitrary precision |
|---|---|---|
| `+ - * /`, `Sqrt` | correctly rounded | correctly rounded |
| `x^n`, integer *n* | correctly rounded in all tests for \|*n*\| ≤ 32 away from the range limits; otherwise libm `pow` | correctly rounded |
| `x^y`, other exponents | libm `pow` | `exp(y log x)` with guard bits: nearly always, but not guaranteed, correctly rounded |
| `Exp`, `Log`, `Sin`, `Cos`, `Tan`, inverse and hyperbolic functions | the platform's libm | correctly rounded |
| `Cot`, `Sec`, `Csc`, `Coth`, `Sech`, `Csch` | reciprocal of a libm value: two roundings | correctly rounded |
| special functions | varies by function | usually correctly rounded; not guaranteed |

Machine results of the elementary functions therefore depend on the platform. Mathilda's tests allow
2 ulp. Here are the largest errors seen on the build used for this page, in 300 random arguments per
function. They are measurements, not bounds:

| Function | Interval | Max error (ulp) | | Function | Interval | Max error (ulp) |
|---|---|---|---|---|---|---|
| `Exp` | [−10, 10] | 0.50 | | `Gamma` | [0.5, 20] | 0.82 |
| `Log` | [0.1, 10] | 0.50 | | `Erfc` | [−1, 6] | 1.9 |
| `Sin` | [−10, 10] | 0.81 | | `LogGamma` | [0.5, 20] | 2.0 |
| `Tan` | [−1.5, 1.5] | 1.7 | | `BesselJ[0, x]` | [0.1, 20] | 4.6 |
| `Cot` | [0.1, 3] | 2.1 | | `AiryAi` | [−5, 5] | 21 |
| `x^3`, `x^7` | [−2, 2] | 0.50 | | `LegendreP[5, x]` | [−1, 1] | 97 |

The large entries come from arguments close to a zero of the function, where the *relative* error is not
controlled. At 30 digits the same arguments gave at most 0.50 ulp of the
116-bit result for every function in the table. So when a machine value of a special function matters, evaluate
it at 20 or 30 digits. Documented figures for particular functions are on their reference pages.

An exact non-integer exponent is itself rounded before the power is taken. The error this
causes grows with |log *x*|: `1/3` is not a binary fraction, and

```mathematica
In[13]:= {(1.*^300)^(1/3), CubeRoot[1.*^300]} // InputForm
Out[13]= {9.999999999999872*^99, 1.0*^100}
```

### Sums and products: order, FMA, threads

`Plus` and `Times` are *n*-ary. Nested calls are flattened, and the numbers are then combined from **left to right
in the order written**. Mathilda sorts the terms of a symbolic sum, but not before adding
its numbers. Nothing is compensated or reassociated behind your back, so order matters as it does in C:

```mathematica
In[14]:= {10.^16 + 1. - 10.^16, 10.^16 - 10.^16 + 1.}
Out[14]= {0.0, 1.0}

In[15]:= {0.1 + 0.2 + 0.3, 0.3 + 0.2 + 0.1, 0.1 + (0.2 + 0.3)} // InputForm
Out[15]= {0.6000000000000001, 0.6, 0.6}
```

Adding up a list is different, because `Total` may use another algorithm:

| Expression | Algorithm |
|---|---|
| `a + b + c`, `Plus @@ list`, `Fold`, `Sum`, `Accumulate` | left to right |
| `Total` of an ordinary list | left to right |
| `Total` of a packed array or `NDArray` | pairwise, in blocks |
| the same with 200,000 elements or more | pairwise within each thread's share, then over the shares |
| `Total[list, Method -> "CompensatedSummation"]` | Kahan's compensated summation |

```mathematica
In[16]:= t = Table[1./k, {k, 10^5}];

In[17]:= {Plus @@ t, Total[t], Total[t, Method -> "CompensatedSummation"], N[HarmonicNumber[10^5]]} // InputForm
Out[17]= {12.090146129863335, 12.090146129863427, 12.090146129863427, 12.090146129863427}
```

The threaded case uses as many threads as there are online processors (up to 16, each with at least 100,000
elements), so the last bits of a very large `Total` can differ between computers.

The code is compiled with floating-point contraction and "fast math" disabled. Scalar arithmetic and `Compile`
never fuse `a*b + c`:

```mathematica
In[18]:= (1. + 2.^-30)(1. - 2.^-30) - 1.
Out[18]= 0.0

In[19]:= Compile[{{a, _Real}, {b, _Real}, {c, _Real}}, a b + c][1. + 2.^-30, 1. - 2.^-30, -1.]
Out[19]= 0.0
```

A fused operation would return −2^−60 ≈ −8.7·10^−19. Large matrix products go to the system's
BLAS, which is free to fuse and reorder, and on this build it does: a 64 × 64 `Dot` containing the
same operands returned −8.7·10^−19. Results of BLAS and LAPACK routines are not reproducible to the last bit across platforms.

## 3. Precision and Accuracy

For a nonzero arbitrary-precision number *x*:

- `Precision[x]` is the width of its significand without the guard bits, in decimal digits;
- `Accuracy[x]` is `Precision[x] - Log10[Abs[x]]`.

Both are computed from the stored format. Neither says anything about the history of the number.

| Number | `Precision` | `Accuracy` |
|---|---|---|
| exact | `Infinity` | `Infinity` |
| machine, nonzero | `MachinePrecision` | `$MachinePrecision - Log10[Abs[x]]` |
| machine zero `0.` | `MachinePrecision` | 323.607 |
| arbitrary precision, nonzero | its digits | digits − `Log10[Abs[x]]` |
| arbitrary-precision zero | `0.` | its own stored accuracy |

`$MachinePrecision` is 53 log₁₀ 2 ≈ 15.9546. For a list or any other expression, each function returns the
minimum over the numbers it contains.

```mathematica
In[20]:= {Precision[N[Pi, 30]], Accuracy[N[Pi, 30]], Accuracy[N[10^20 Pi, 30]]}
Out[20]= {30.0, 29.5029, 9.50285}

In[21]:= {Precision[{1, 2.5`20, N[1, 30]}], Precision[{1, 2.5, N[1, 30]}]}
Out[21]= {20.0, MachinePrecision}
```

### Zeros carry an accuracy

Zero has no significant digits, so a floating-point zero needs another measure. An arbitrary-precision zero stores an
accuracy. When a subtraction cancels exactly, the zero gets the accuracy of the operands:

```mathematica
In[22]:= {N[1, 30] - N[1, 30], Accuracy[N[1, 30] - N[1, 30]], Accuracy[N[10^20, 30] - N[10^20, 30]]}
Out[22]= {0.*^-30, 30.0, 9.93399}
```

In ordinary arithmetic this is the one place where the value of a result affects its precision, and it has a consequence. In
a later sum the zero takes part with its accuracy *as if it were its precision*. So a number can lose
precision by having a zero added to it:

```mathematica
In[23]:= y = N[10^10, 30];

In[24]:= {y - y, Precision[1.`30 + (y - y)]}
Out[24]= {0.*^-19, 19.868}
```

The accuracy of a zero never falls below one bit (0.30103 digits).

## 4. Combining numbers

For `+`, `-`, `*`, `/`:

1. If any operand is machine (a double or an extended-range machine number), the result is machine.
2. Otherwise the result has the **smallest** width among the inexact operands.
3. Every operand, exact ones included, is first rounded to the result's format. Then the operation is done.

```mathematica
In[25]:= {Precision[1.5`20 * 1.5`40], Precision[1.5`20 + 1.5], Precision[1/3 + 1.5`20]}
Out[25]= {20.0, MachinePrecision, 20.0}

In[26]:= 1. + N[Pi, 50] // InputForm
Out[26]= 4.141592653589793
```

!!! note "One machine number makes the whole result machine"
    A single `0.5` in a 50-digit calculation reduces it to 53 bits. Write `1/2` or `` 0.5`50 ``.

Rule 3 means that a mixed operation can round more than once. `x + 1/3` with machine `x` rounds `1/3`
and then the sum; in 1000 random trials, 284 results were not the correctly rounded value of the exact sum.
For exact operands that the format can hold, nothing is lost.

Two more details:

- An exact `0` times an arbitrary-precision number is the exact `0`, but `0 * 1.5` is `0.`.
- Only numbers combine. `1.5 + Sqrt[2]` is a number, but `1. + 2 x` keeps its exact `2`.

The smallest-width rule holds for functions of several arguments too, such as `x^y`, `Mod`, `ArcTan[x, y]`, `Log[b, x]`, `BesselJ`
and `Beta`. Extra digits in one argument cannot make up for digits missing in another:

```mathematica
In[27]:= N[Pi, 10]^N[E, 30]
Out[27]= 22.45915772

In[28]:= N[Pi^E, 30]
Out[28]= 22.4591577183610454734271522045
```

Some functions of linear algebra do not follow it yet; see [section 13](#13-known-deviations).

## 5. Fixed precision, not significance arithmetic

*Significance arithmetic* (Metropolis and Ashenhurst, 1958) attaches an uncertainty to each number
and propagates it, usually to first order, so that the number of digits reported shrinks as they
become uncertain. Mathilda does not do this. If the operands have 30 digits, the result has 30 digits, whether or not any
of them are right.

### Cancellation

Take 1 + 10^−25 to 30 digits and subtract 1:

```mathematica
In[29]:= a = N[1 + 10^-25, 30];

In[30]:= d = a - 1
Out[30]= 1.00000000004144069134179308592*^-25

In[31]:= {Precision[d], Accuracy[d]}
Out[31]= {30.0, 55.0}

In[32]:= {a == 1 + 10^-25, d == 10^-25}
Out[32]= {True, False}
```

The subtraction itself is exact, as it is in any binary arithmetic when the operands are close. What it does is
promote the rounding error already in `a` from the 36th digit to the 11th. Only the first ten or so
digits of `d` are meaningful, yet `d` is displayed with 30 and reports a precision of 30. Under significance
arithmetic `d` would report about 5 digits. Here the evidence is gone, and `==`, which trusts the
stated precision, says that `d` is not 10^−25.

With machine numbers the same thing happens in the familiar form:

```mathematica
In[33]:= {(1. + 1.*^-10) - 1., (1 + 10^-10) - 1} // InputForm
Out[33]= {1.000000082740371*^-10, 1/10000000000}
```

The precision can also be entirely fictitious. (1 − cos *t*)/*t*² tends to 1/2 as *t* → 0:

```mathematica
In[34]:= f[t_] := (1 - Cos[t])/t^2

In[35]:= {f[N[10^-12, 30]], f[N[10^-14, 30]], f[1.*^-8]}
Out[35]= {0.499999999996646221366056094796, 0.499999941400227663384405265568, 0.0}

In[36]:= N[f[10^-14], 30]
Out[36]= 0.499999999999999999999999999996
```

At 10^−14 and 30 digits only about seven digits are right, and the machine value is 0. The exact argument with `N` gives all of
them, for the reason explained in [section 6](#6-what-n-guarantees).

### Chaotic and unstable iterations

The logistic map at 4 roughly doubles an error at each step, so 30 digits plus guard bits are
used up after about 116 steps. The result still claims 30:

```mathematica
In[37]:= logistic[d_, n_] := Nest[4 # (1 - #) &, N[3/10, d], n]

In[38]:= {logistic[30, 200], Precision[logistic[30, 200]]}
Out[38]= {0.940541906219291395770103075374, 30.0}

In[39]:= {N[logistic[100, 200], 30], N[logistic[150, 200], 30]}
Out[39]= {0.876275708903350164762826197087, 0.876275708903350164762826197087}
```

Not one digit of the first result is correct.

Muller's recurrence *x*ₙ₊₁ = 111 − 1130/*x*ₙ + 3000/(*x*ₙ *x*ₙ₋₁) from 2, −4 is worse, because it gives
a wrong answer that looks settled. Its exact limit is 6, but 100 is the attracting fixed point, and the smallest
rounding error leads there:

```mathematica
In[40]:= muller[{x_, y_}] := {y, 111 - 1130/y + 3000/(x y)}

In[41]:= Last[Nest[muller, {2., -4.}, 100]]
Out[41]= 100.0

In[42]:= Last[Nest[muller, N[{2, -4}, 30], 60]]
Out[42]= 100.000000000000000000000000000

In[43]:= N[Last[Nest[muller, {2, -4}, 60]], 30]
Out[43]= 6.00001971929080083328265013866
```

With 30-digit numbers the iteration reports 100, to 30 digits. Exact rational arithmetic, which costs little here, gives
the correct 6.00002.

### Where fixed precision does better

An error estimate propagated operation by operation does not know that errors can be correlated, or that an
algorithm corrects itself. Newton's iteration for √2 is the standard case. Intervals make the same assumption of independence,
so they can show the effect. Start from 1.4 to 1.5:

```mathematica
In[44]:= newton[x_] := (x + 2/x)/2

In[45]:= Nest[newton, Interval[{1.4, 1.5}], 50]
Out[45]= Interval[{1.36626, 1.46385}]

In[46]:= Nest[newton, 1.4`30, 50]
Out[46]= 1.41421356237309504880168872421

In[47]:= Nest[newton, 1.4`30, 50]^2 - 2
Out[47]= 0.*^-29
```

The propagated uncertainty never improves on the starting guess; the iterates themselves are right to the last digit.
In fixed precision the number you get is the number the algorithm computed, at the width you chose. In an iteration that
starts from a crude value, raise the width yourself with `SetPrecision`: the digits it adds are zeros, and the iteration replaces them.

### Why it was designed this way

The project's [design review](https://github.com/stblake/mathilda/blob/main/docs/design/numeric_tower_review.md)
records it as deliberate: the MPFR width *is* the precision, and no error bound is carried. The
[article on Mathilda's arithmetic](https://github.com/stblake/mathilda/blob/main/docs/blog/Mathilda_arithmetic_blog.md)
gives the reasons. The choice is for simplicity; significance arithmetic is delicate to implement correctly, and it
interacts awkwardly with symbolic evaluation. The article's view is that its absence is rarely a problem for
computations written in a stable form.

| | You gain | You pay |
|---|---|---|
| Precision | predictable: known before the calculation starts, apart from zeros | says nothing about correctness |
| Stable and self-correcting algorithms | keep all their digits | – |
| Unstable algorithms | – | fail silently, with full stated precision |
| Comparison | simple rule based on width | too strict after cancellation |
| Responsibility | – | the error analysis is yours |

## 6. What `N` guarantees

`N` starts from the expression, not from a number, so it can do more than arithmetic can.

**`N[expr]`** evaluates in machine arithmetic. It does not detect cancellation and gives no warning:

```mathematica
In[48]:= N[Sqrt[10^40 + 1] - 10^20]
Out[48]= 0.0
```

**`N[expr, p]`** adapts when `expr` is exact. It measures the cancellation in every addition, and estimates how much each
function magnifies the rounding error of its argument. If more bits were lost than
the guard can cover, it evaluates again with more, until two evaluations of different width agree to *p* digits and
the cancellation that remains has left *p* digits standing:

```mathematica
In[49]:= N[Sqrt[10^40 + 1] - 10^20, 30]
Out[49]= 5.00000000000000000000000000000*^-21

In[50]:= N[Exp[Pi Sqrt[163]] - 262537412640768744, 20]
Out[50]= -7.4992740280181431112*^-13
```

The extra precision is limited to `$MaxExtraPrecision`, 50 digits by default. At the limit `N` issues the message
`N::meprec` and returns what it has. If the value is still indistinguishable from zero, that is a zero:

```mathematica
In[51]:= N[Sin[1]^2 + Cos[1]^2 - 1, 30]
Out[51]= 0.*^-30

In[52]:= Check[N[Sin[1]^2 + Cos[1]^2 - 1, 30], "not certified"]
Out[52]= "not certified"

In[53]:= N[10^100 (Sqrt[10^200 + 1] - 10^100), 20]
Out[53]= 0.*^-20

In[54]:= Block[{$MaxExtraPrecision = 250}, N[10^100 (Sqrt[10^200 + 1] - 10^100), 20]]
Out[54]= 0.50000000000000000000
```

The first expression is zero; no finite precision can prove it, so the message is correct. The third is 1/2, and its
"zero to 20 places" is **wrong**. Only the message tells the two apart, so do not suppress `N::meprec`.

Digits can be lost without any cancellation. Adding e^−100 to 1 cancels nothing; it discards most of the small term, and the
logarithm near 1 magnifies that. `N` sees that the argument of `Log` lies close to 1 and raises the precision:

```mathematica
In[55]:= N[Log[1 + Exp[-100]], 20]
Out[55]= 3.7200759760208359630*^-44

In[56]:= Check[N[Log[1 + Exp[-1000]], 20], "not certified"]
Out[56]= "not certified"
```

The second would need more than 400 extra digits, so the default limit stops it, with the message.

!!! warning "`N[expr, p]` is a strong heuristic, not a proof"
    Agreement between two evaluations is not an error bound, and the magnification is estimated from the size of the argument and of the
    result, and from the distance to the nearest integer, where many functions have their singularities. A function that is ill-conditioned somewhere else can escape it.
    If a result matters, compare it with a run at twice the digits.

`N` never adds digits to a number that is already inexact: `N[0.1, 30]` is the machine number `0.1`. And adaptation applies only
inside `N[expr, p]`. Once you hold numbers, the rules of section 4 apply.

**`SetPrecision[x, p]`** changes the width. Going up, it appends *binary* zeros, which shows
what a machine number really is; going down, it rounds. With `Infinity` it returns the exact value:

```mathematica
In[57]:= {N[0.1, 30], SetPrecision[0.1, 30], SetPrecision[0.1, Infinity]}
Out[57]= {0.1, 0.100000000000000005551115123126, 3602879701896397/36028797018963968}
```

## 7. Comparison

### `Equal` and the ordering relations

`==` has a tolerance as soon as one side is inexact.

- **Two machine numbers** are equal when |*x* − *y*| ≤ 2^−46 max(|*x*|, |*y*|). That ignores about the last 7 bits, or 2.1 digits.
- **With an arbitrary-precision number**, the operand with the lowest accuracy decides, and again about its last 7 bits are ignored (fewer, in
  proportion, for numbers narrower than 53 bits). Precision here means *stated* precision.
- **An exact operand** is exact; the tolerance comes from the other side.
- **Two exact quantities** are never compared with a tolerance.
- **Complex numbers** are compared part by part.

`<`, `<=`, `>`, `>=` and `!=` use the same tolerance and are consistent with `==`: inside it, `<` is `False` and `<=` is `True`.

```mathematica
In[58]:= {0.1 + 0.2 == 0.3, 0.1 + 0.2 <= 0.3, 0.1 + 0.2 > 0.3}
Out[58]= {True, True, False}

In[59]:= {1. == 1. + 2.^-46, 1. == 1. + 2.^-45}
Out[59]= {True, False}

In[60]:= {1.5 == 3/2, N[Pi, 30] == N[Pi, 20], 1 == 1 + 10^-50}
Out[60]= {True, True, False}
```

There are four traps:

**The tolerance is relative.** Next to an exact or machine zero it does not help, so a residual should be tested against a
scale, not against 0:

```mathematica
In[61]:= {0.1 + 0.2 == 0.3, 0.1 + 0.2 - 0.3 == 0}
Out[61]= {True, False}

In[62]:= Exp[I Pi 1.] == -1
Out[62]= False
```

The second is `False` because the imaginary part, 1.2·10^−16, is compared with 0 on its own.

**`Equal` is not transitive**, as no tolerance can be. A chain `a == b == c` checks every pair:

```mathematica
In[63]:= {u, v, w} = {1., 1. + 2.^-46, 1. + 2.^-45};

In[64]:= {u == v, v == w, u == w, u == v == w}
Out[64]= {True, True, False, False}
```

**Large integers** meet the same tolerance when compared with a float:

```mathematica
In[65]:= {2^53 + 1 == 2.^53, 2^53 + 1 > 2.^53}
Out[65]= {True, False}
```

**Cancellation makes `==` too strict**, as `d == 10^-25` showed in section 5.

### `SameQ`, and matching

`===` allows a difference of one unit in the last place, at the lower of the two precisions. An exact and an inexact
number are never the same. Pattern matching has no tolerance:

```mathematica
In[66]:= {0.1 + 0.2 === 0.3, 1. === 1. + 2.^-52, 1. === 1. + 2.^-51}
Out[66]= {True, True, False}

In[67]:= {1.5 === 3/2, 1.5 === 1.5`20}
Out[67]= {False, True}

In[68]:= {MatchQ[0.1 + 0.2, 0.3], Union[{0.1 + 0.2, 0.3}]} // InputForm
Out[68]= {False, {0.3, 0.30000000000000004}}
```

For a bit-for-bit test, compare the exact values: `exact[x] === exact[y]`. Both tolerances, in decimal
digits, can also be changed locally:

```mathematica
In[69]:= Block[{Internal`$EqualTolerance = 0, Internal`$SameQTolerance = 0}, {0.1 + 0.2 == 0.3, 0.1 + 0.2 === 0.3}]
Out[69]= {False, False}
```

`Max`, `Min`, `Sort` and `Floor` use the exact stored values.

## 8. Special values

IEEE infinities and NaNs do not appear in the language. What would produce one becomes a symbol, usually with a message:

| Input | Result | | Input | Result |
|---|---|---|---|---|
| `1/0`, `1/0.`, `1/(-0.)` | `ComplexInfinity` | | `Infinity - Infinity` | `Indeterminate` |
| `0/0`, `0./0.` | `Indeterminate` | | `0. Infinity` | `Indeterminate` |
| `0^0`, `0.^0`, `0^0.` | `Indeterminate` | | `1./Infinity` | `0.` |
| `Log[0]` | `-Infinity` | | `1.^Infinity` | `Indeterminate` |
| `Log[0.]` | `Indeterminate` | | `Gamma[-1.]` | `ComplexInfinity` |

`Infinity` has a sign, `ComplexInfinity` has none, and the result of dividing by zero is the unsigned one whatever
the sign of the zero. `Indeterminate` spreads through arithmetic as a NaN does, and `Indeterminate == Indeterminate` is
`False`. But `Indeterminate === Indeterminate` is `True`, since that compares expressions.

```mathematica
In[70]:= {1/(-0.), 0./0., Indeterminate == Indeterminate, Indeterminate === Indeterminate}
Out[70]= {ComplexInfinity, Indeterminate, False, True}
```

### Signed zero

Floating-point zeros have a sign. It is not displayed, not even by `InputForm`, and `-0. == 0.` is `True`.
Functions that are discontinuous at zero see it:

```mathematica
In[71]:= {ArcTan[-1., 0.], ArcTan[-1., -0.], ArcCot[0.], ArcCot[-0.]}
Out[71]= {3.14159, -3.14159, 1.5708, -1.5708}
```

Since `InputForm` writes `-0.` as `0.0`, writing a number out and reading it back loses the sign of zero.

## 9. Complex arithmetic

A complex number has two real parts of the same kind: if one is machine, both are. Parts of different
arbitrary precision may be stored together, and the smaller precision is the one reported.

- **Multiplication** uses the textbook formula in parts. Each part can suffer cancellation, so only the error relative to the modulus is small.
- **Machine division** scales its operands, so it does not overflow when the quotient is representable. Parts are not
  correctly rounded: `(1 + 2. I)/(3 + 4 I)` has imaginary part 0.07999999999999999.
- **`Abs`** does not overflow or underflow internally, but is not correctly rounded.
- **`Sqrt`** of a machine number uses C's `csqrt`.

```mathematica
In[72]:= (1.*^300 (1 + I))/(1.*^300 (1 + I))
Out[72]= 1.0

In[73]:= {(1. + I)^2, Abs[3.*^-200 + 4.*^-200 I], Sqrt[-1.]} // InputForm
Out[73]= {0.0 + 2.0*I, 5.0*^-200, 0.0 + 1.0*I}
```

### Branch cuts

`Log`, `Sqrt` and non-integer powers are cut along the negative real axis, and the cut belongs to the upper side: `Arg` lies in (−π, π].

A machine complex number whose imaginary part is zero, of either sign, **becomes real**. The sign of a zero imaginary part is
therefore lost in machine arithmetic and cannot select a side of the cut, in contrast to C99's rules and to Kahan's recommendation (1987).
Arbitrary-precision numbers keep the zero and its sign:

```mathematica
In[74]:= {Head[Complex[-1., -0.]], Log[Complex[-1., -0.]]}
Out[74]= {Real, 0.0 + 3.14159*I}

In[75]:= Im[Log[Complex[-1.`20, -0.`20]]]
Out[75]= -3.1415926535897932385

In[76]:= Im[Log[-1. - 1.*^-300 I]]
Out[76]= -3.14159
```

On the cuts of the inverse functions, a real argument is given one fixed side: `ArcSin[2.]` is
`1.5708 - 1.31696*I`.

If an *exact* argument lies on a cut, rounding could push its approximation to the wrong side. `N` decides the side from the exact
value, so that `N[Log[z]]` is right even where `Log[N[z]]` would be at the mercy of a rounding error.

## 10. Input and output

### Reading

| Form | Meaning |
|---|---|
| `1.5` | machine, if it has 17 significant digits or fewer |
| `1.23456789012345678` (18 or more) | arbitrary precision, about as many digits as were written |
| `` 1.5` `` | machine, however many digits |
| `` 1.5`30 `` | precision 30 |
| ``` 1.5``30 ``` | accuracy 30, so precision 30.2 (stored as 31 digits) |
| `1.5*^10` | 1.5·10^10 |
| `16^^1.8` | digits in base 16 |
| `3/2` | exact |

Conversion from decimal is correctly rounded. Note that typing an 18th digit changes the kind of number:

```mathematica
In[77]:= {Precision[1.2345678901234567], Precision[1.23456789012345678]}
Out[77]= {MachinePrecision, 17.0}
```

And `` 0.1`30 `` is the 116-bit number nearest to 1/10, while `SetPrecision[0.1, 30]` is the 53-bit one, padded.

### Printing

The default form shows six significant digits of a machine number, and all digits of an arbitrary-precision number. So
`1.` on the screen can hide a difference from 1. `InputForm` shows a machine number with the fewest digits, from 15 to 17, that read back
as the same double. An arbitrary-precision number gets enough digits to recover the guard bits, and a precision mark:

```mathematica
In[78]:= {1. + 2.^-40, 0.1, N[1/3, 20]}
Out[78]= {1.0, 0.1, 0.33333333333333333333}

In[79]:= {1. + 2.^-40, 0.1, N[1/3, 20]} // InputForm
Out[79]= {1.0000000000009095, 0.1, 0.33333333333333333333333332`20.}
```

`InputForm` output reads back as the identical number, with the same precision. This was checked for this page with 2000 random machine numbers and
2000 of random precision from 1 to 60 digits. The exception is the sign of a zero.

## 11. Controlling the error

### Stay exact, and round last

Exact rationals, roots and constants have no rounding error, and `N[expr, p]` adapts only if it is given an exact
expression. This is the simplest defence. Rump's polynomial (1988) shows why it matters:

```mathematica
In[80]:= rump[a_, b_] := (33375/100) b^6 + a^2 (11 a^2 b^2 - b^6 - 121 b^4 - 2) + (55/10) b^8 + a/(2 b)

In[81]:= {rump[77617, 33096], N[rump[77617, 33096], 20]}
Out[81]= {-54767/66192, -0.82739605994682136814}

In[82]:= rump[77617., 33096.]
Out[82]= -1.18059*^21
```

### Rerun at higher precision and compare

Run the whole calculation at two widths. The digits that agree are *probably* right:

```mathematica
In[83]:= {N[logistic[60, 100], 20], N[logistic[90, 100], 20]}
Out[83]= {0.92577738352569378308, 0.92577738352569378308}
```

Choose widths that are far apart. Agreement is evidence, not proof, and Rump's example was built to make the point:

```mathematica
In[84]:= Table[N[rump[N[77617, d], N[33096, d]], 10], {d, {20, 25, 30, 40, 50}}]
Out[84]= {1.172603940, 1.172603940, 1.172603940, -0.8273960599, -0.8273960599}
```

At 20, 25 and 30 digits the results agree to every digit, and even the sign is wrong.

### Rewrite the formula

More precision postpones cancellation; a better formula removes it. For the small root of *x*² + 10^8 *x* + 1:

```mathematica
In[85]:= {naive, stable} = {(-b + Sqrt[b^2 - 4])/2, 2/(-b - Sqrt[b^2 - 4])};

In[86]:= {naive, stable} /. b -> 1.*^8
Out[86]= {-7.45058*^-9, -1.0*^-8}

In[87]:= {naive, stable} /. b -> N[10^8, 30]
Out[87]= {-1.00000000000000010000555103417*^-8, -1.00000000000000010000000000000*^-8}

In[88]:= N[naive /. b -> 10^8, 30]
Out[88]= -1.00000000000000010000000000000*^-8
```

The naive machine result is 25% off. At 30 digits the naive form is right to about 20, and the stable form to all 30.

### Interval

[`Interval`](15-interval-arithmetic.md) is the tool that carries a bound. Each inexact endpoint is computed
and rounded outward, guard bits included:

```mathematica
In[89]:= 10.^16 + 1 - 10.^16
Out[89]= 0.0

In[90]:= Interval[10.^16] + 1 - Interval[10.^16]
Out[90]= Interval[{0.0, 2.0}]

In[91]:= rump[Interval[N[77617, 30]], Interval[N[33096, 30]]]
Out[91]= Interval[{-126.827396059946821368141165095, 1.17260394005317863185883490452}]

In[92]:= rump[Interval[N[77617, 50]], Interval[N[33096, 50]]]
Out[92]= Interval[{-0.82739605994682136814116509547981629199903311578438, -0.82739605994682136814116509547981629199903311578438}]
```

The 30-digit interval is honest about knowing nothing; the 50-digit one settles the sign. Three points matter:

- **An inexact number is taken as exact.** `Interval[0.1]` is the single point 0.1000000000000000055…, which does not contain
  1/10. State the uncertainty yourself, or start from exact values: `Interval[1/10]`.
- **How the bound is obtained.** For `+ - * /`, integer and inexact powers, and the elementary functions, `Erf`, `Gamma`, `LogGamma` and `Zeta`,
  the endpoint is rounded in the right direction by MPFR, whose directed rounding is proved correct; an exactly representable endpoint
  does not move. Any other function, and a rational power such as `x^(1/3)`, is evaluated with more than twice the bits and moved
  outward by a margin. That holds as long as the function does not lose more than about 140 of the
  234 bits it is given for a machine endpoint. This is a safe assumption, not a theorem.
- **Monotone pieces only.** A function is applied to an interval on which Mathilda can establish that it is monotone, or knows its extrema.
  Otherwise the expression stays symbolic; it never returns a wrong bound.

### Hold the width fixed

`$MinPrecision` and `$MaxPrecision` clamp the precision of every arbitrary-precision result. Setting both pins it, also against the
effect of zeros described in section 3:

```mathematica
In[93]:= Block[{$MinPrecision = 40, $MaxPrecision = 40}, Precision[1.`20 + 1/3]]
Out[93]= 40.0
```

The clamp pads with binary zeros. It does not create correct digits.

### A checklist

| Question | Tool |
|---|---|
| Can the input be exact? | rationals, `N[expr, p]` at the end |
| How many digits can I trust? | two runs at well-separated precisions |
| Did `N` succeed? | `Check[N[expr, p], ...]`, which sees `N::meprec` |
| I need a bound | `Interval` |
| Is a long sum accurate? | `Method -> "CompensatedSummation"` |
| What number is stored? | `SetPrecision[x, Infinity]` |
| Is this value really zero? | `PossibleZeroQ`, or `Simplify` on the exact expression |

## 12. The same number on every surface

A machine function gives the same bits whether it is called on a number, mapped over a list, applied to a packed array or an
`NDArray`, or compiled; all of them call the same routine. For this page that was checked on 300 random arguments for, among others, `Sin`,
`Exp`, `Gamma`, `BesselJ[0, x]`, `x^3` and `x^(1/3)`.

The agreement holds for each *operation*. It does not extend to expressions whose operations are grouped differently:

- In `list + 0.1 + 0.2` on an array, the two scalars are added first; `x + 0.1 + 0.2` on a number, and the same expression in `Compile`, go from left to right.
  The last bit can differ. Write the grouping you want with separate steps.
- `Total` of a packed array is pairwise, and a loop is not (section 2).
- BLAS and LAPACK choose their own order.

```mathematica
In[94]:= {1/7. + 0.1 + 0.2, First[NDArray[{1/7.}] + 0.1 + 0.2]} // InputForm
Out[94]= {0.44285714285714284, 0.4428571428571429}
```

## 13. Known deviations

Mathilda 0.7767 departs from the model on this page in the following case. It is a defect, not a
feature to rely on:

| Input | Result | By the model |
|---|---|---|
| `Det`, `Inverse`, `LinearSolve`, `Eigenvalues`, `SingularValueDecomposition`, `MatrixExp`, `ListConvolve`, `Interpolation`, `Fit` and related functions of numbers with *fewer* digits than a machine number, such as `` 1.`10 `` | a machine number | precision 10 |

Input of 16 digits or more keeps its precision there.

What remains **unspecified**: a bound on the error of machine special functions in general; the
last bits of BLAS and LAPACK results and of `Total` on very large arrays; and correct rounding of arbitrary-precision special functions and
non-integer powers.

## References

- N. Metropolis and R. L. Ashenhurst, "Significant digit computer arithmetic", *IRE Transactions on Electronic Computers* EC-7 (1958).
- W. Kahan, "Branch cuts for complex elementary functions, or much ado about nothing's sign bit", in *The State of the Art in Numerical Analysis* (1987).
- S. M. Rump, "Algorithms for verified inclusions: theory and practice", in *Reliability in Computing* (1988).
- D. Goldberg, "What every computer scientist should know about floating-point arithmetic", *ACM Computing Surveys* 23 (1991).

Reference pages: [`Precision`](../documentation/arithmetic/Precision.md),
[`Accuracy`](../documentation/arithmetic/Accuracy.md),
[`N`](../documentation/arithmetic/N.md),
[`SetPrecision`](../documentation/arithmetic/SetPrecision.md),
[`Interval`](../documentation/arithmetic/Interval.md),
[`Equal`](../documentation/comparisons/Equal.md),
[`SameQ`](../documentation/comparisons/SameQ.md),
[`$MinPrecision`](../documentation/expression-information/$MinPrecision.md).

# MathieuCharacteristicExponent

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MathieuCharacteristicExponent[a, q]`**

The characteristic exponent nu of Mathieu's equation y'' + (a - 2 q cos 2z) y = 0: the Floquet solutions are e^(i nu z) P(z), P of period Pi, and Cos\[Pi nu\] = y(Pi) for the even solution with y(0) = 1. q = 0 gives Sqrt\[a\]. For real a, q: real nu in (r, r+1) in a stability band, with MathieuCharacteristicA\[nu, q\] == a; r + I t in an instability band, Sign\[t\] = Sign\[q\]. Complex a or q: the equivalent exponent nearest Sqrt\[a\], with Re \>= 0. Machine or arbitrary precision.

## Examples (16)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (5)

```mathematica
In[1]:= MathieuCharacteristicExponent[2., 1.]
Out[1]= 1.21658

In[2]:= MathieuCharacteristicExponent[1., 1.]
Out[2]= 1.0 + 0.453454*I

In[3]:= MathieuCharacteristicExponent[-1., -1.]
Out[3]= 0.0 - 0.844246*I

In[4]:= N[MathieuCharacteristicExponent[2, 1], 30]
Out[4]= 1.21657625654787725170779212017

In[5]:= MathieuCharacteristicExponent[2. + I, 1.]
Out[5]= 1.41003 + 0.434455*I
```

### Applications (11)

```mathematica
In[6]:= nu = MathieuCharacteristicExponent[2., 1.]
Out[6]= 1.21658
```

The inverse: the characteristic value with this exponent

```mathematica
In[7]:= MathieuCharacteristicA[nu, 1.]
Out[7]= 2.0
```

Without the periodic term

```mathematica
In[8]:= {MathieuCharacteristicExponent[a, 0], MathieuCharacteristicExponent[-4, 0]}
Out[8]= {Sqrt[a], 2*I}
```

Complex: the solutions grow

```mathematica
In[9]:= MathieuCharacteristicExponent[1., 1.]
Out[9]= 1.0 + 0.453454*I
```

```mathematica
In[10]:= N[MathieuCharacteristicExponent[2, 1], 30]
Out[10]= 1.21657625654787725170779212017

In[11]:= MathieuCharacteristicExponent[{2., 3., 5.}, 1.]
Out[11]= {1.21658, 1.67158, 2.203}

In[12]:= MathieuCharacteristicExponent[2. + I, 1.]
Out[12]= 1.41003 + 0.434455*I

In[13]:= Cos[Pi MathieuCharacteristicExponent[2., 1.]]
Out[13]= -0.777325
```

The even solution after one period has this value

```mathematica
In[14]:= NDSolveValue[{y''[z] + (2 - 2 Cos[2 z]) y[z] == 0, y[0] == 1, y'[0] == 0}, y[Pi], {z, 0, Pi}]
Out[14]= -0.777325
```

An ion trap with no constant voltage loses stability between these two values of q

```mathematica
In[15]:= {MathieuCharacteristicExponent[0., 0.908], MathieuCharacteristicExponent[0., 0.909]}
Out[15]= {0.993624, 1.0 + 0.0289219*I}
```

Exact calls stay symbolic

```mathematica
In[16]:= MathieuCharacteristicExponent[2, 1]
Out[16]= MathieuCharacteristicExponent[2, 1]
```

## Algorithm

Mathilda -- MathieuCharacteristicExponent[a, q], the characteristic exponent nu (also written r) of Mathieu's equation

```text
    y'' + (a - 2 q cos 2z) y = 0:
```

the Floquet solutions are e^{i nu z} P(z) with P of period pi, and cos(pi nu) = y1(pi) for the even solution y1 (y1(0) = 1, y1'(0) = 0). The multiplier fixes nu only up to nu -> -nu and nu -> nu + 2k; the convention below picks one representative.

CONVENTION (checked against the reference at 120+ points; see the tests).

```text
  q == 0           Sqrt[a] (principal), exactly: MathieuCharacteristicExponent
                   [x^2, 0] is Sqrt[x^2], [-4, 0] is 2 I.
  real a, real q   the BAND rule. With N the number of characteristic values
                   a_r(q), b_r(q) below a (the band of a in the stability
                   chart, mathieu_char.c):
                     N = 2r + 1   stability band (a_r, b_{r+1}): nu real in
                                  (r, r + 1), and MathieuCharacteristicA[nu,
                                  q] == a -- nu is the rotation number,
                                  continuous and increasing in a;
                     N = 2r       instability band: nu = r + i t, t > 0 for
                                  q > 0 and t < 0 for q < 0 (the reference's
                                  sign: (1, 1) -> 1 + 0.4535 I, (1, -1) ->
                                  1 - 0.4535 I);
                   at a band edge (a a characteristic value to rounding) nu is
                   the integer r, up to the square-root conditioning there.
                   The reference agrees on most points but not all: its
                   representative is not monotone inside one stability band
                   ((2, 5) -> 0.4295 where nu = 1.5705 = 2 - 0.4295 lies in
                   the band (1, 2); (3, 3) -> 2.3623 between 1.4195 at 2.75
                   and 1.8995 at 3.25), and at a large q its real part in an
                   instability band sometimes trails the band index by 2
                   ((1, 100) -> 3 + 5.104 I in band 5). Those values are
                   equivalent exponents (+-nu + 2k), and they fail
                   MathieuCharacteristicA[nu, q] == a; the band rule passes it.
  complex a or q   the representative (+-nu + 2k) nearest Sqrt[a], negated
                   when its real part is negative; a tie (Sqrt[a] an integer)
                   goes to the larger real part. This is the reference's
                   choice wherever its value is correct. (The reference is
                   WRONG for some complex arguments with Re q < 0: at
                   (-3 + I, -1) it returns 0.2995 - 1.7230 I, whose
                   cos(pi nu) is the conjugate of y1(pi); cos(pi nu) is even
                   in q, so the answer must be that of (-3 + I, 1),
                   0.2995 + 1.7230 I, which is what this returns.)
```

METHOD. Both precisions integrate the equation over a half period with a high-order Taylor method: y'' = f(z) y with f(z) = 2 q cos 2z - a entire, so at each step the Taylor coefficients of y follow from those of f by the convolution (n+1)(n+2) y_{n+2} = sum_j f_j y_{n-j}, with steps of h sqrt(|a| + 2|q|) <= 1.5 and as many terms as the precision needs. With y1, y2 the solutions (y, y')(0) = (1, 0), (0, 1), the potential even and pi-periodic, and the Wronskian 1,

```text
    P1 = y1(pi/2) y2'(pi/2) = cos^2(pi nu / 2) = (1 + cos pi nu) / 2,
    P2 = -y1'(pi/2) y2(pi/2) = sin^2(pi nu / 2) = (1 - cos pi nu) / 2.
```

Both are PRODUCTS, so nu is read off without the cancellation of acos(y1(pi)) near cos(pi nu) = +-1 (which put t = 4.66e-4 at (4, 0.1) to only ten digits): in a stability band (P1, P2 >= 0) the half-angle is atan2(sqrt P2, sqrt P1); in an instability band sinh^2(pi t / 2) is -P2 (an even band, cos pi nu > 1) or -P1 (an odd one). The relative error of a small P is then that of y1' or y2 near its zero -- the conditioning of the problem itself, not of the formula. The solutions are jointly rescaled by 2^-500 when they grow, so a large q overflows nothing.

```text
  machine    sf_mathieu_exponent, complex doubles; the ONE helper behind the
             scalar path, the NDArray / packed map and Compile[].
  arbitrary  mathieu_exponent_acb: the same steps in arb (midpoint
             arithmetic, the radius dropped each step), run at two working
             precisions; their difference is the radius the precision ladder
             of flint_num_bridge.c reads.
```

Memory contract: the builtin takes ownership of res but never frees it; it returns NULL (unevaluated) or an owned result.

## Implementation notes

**Algorithm.** `builtin_mathieucharacteristicexponent` gives `Sqrt[a]` for an exact `q = 0` and leaves other exact calls symbolic.

Machine arguments go to `sf_mathieu_exponent`. It integrates the even solution `y1` and the odd solution `y2` over half a period by Taylor steps and forms the products `y1(Pi/2) y2'(Pi/2) = cos^2(Pi nu/2)` and `-y1'(Pi/2) y2(Pi/2) = sin^2(Pi nu/2)`. Using both avoids the loss of digits near integer `nu`. For real `a` and `q` the region is found by counting the characteristic values below `a`, which fixes the integer part of `nu`. In an unstable region the real part is an integer and only the imaginary part is computed. For complex arguments the representative nearest to `Sqrt[a]` is taken.

Arbitrary precision uses `me_fast_acb`, Newton's method from the machine value, and `me_eval_acb`, which computes at two working precisions and compares.

**Data structures.** Doubles in (re, im) pairs; Arb balls above machine precision. Scalar calls compile in `Compile[]`.

**Complexity / limits.** The number of Taylor steps grows with `Sqrt[|a| + |q|]`. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [N](../../arithmetic/N/), [NDSolve](../../numerical-calculus/NDSolve/), [MathieuCharacteristicA](../../special-functions/MathieuCharacteristicA/), [NDArray](../../linear-algebra/NDArray/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/)

- NIST DLMF, §28.2 (Mathieu's equation; the characteristic exponent is in §28.2(iii)).
- Source: [`src/special_functions/mathieu_exponent.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/mathieu_exponent.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_mathieu.c`](https://github.com/stblake/mathilda/blob/main/tests/test_mathieu.c)
- Tests: [`tests/test_mathieu_exponent.c`](https://github.com/stblake/mathilda/blob/main/tests/test_mathieu_exponent.c)

## Notes & additional examples

### Notes

`MathieuCharacteristicExponent[a, q]` is the characteristic exponent `nu` of Mathieu's equation in the normalisation `y'' + (a - 2 q Cos[2 z]) y = 0`. The equation has a solution `Exp[I nu z] P(z)` where `P` has period `Pi`.

- A real `nu` means that all solutions stay bounded. A `nu` with an imaginary part means that one grows: the pair `(a, q)` lies in an instability region.
- `nu` is fixed only up to sign and even integers. For real `a` and `q` in a stable region the value lies in `(r, r + 1)`, where `r` is the number of the region, so that `q -> 0` gives `Sqrt[a]`.
- Some books write the exponent as `mu` with `Exp[mu z]`; then `mu = I nu`.
- See also: `MathieuCharacteristicA`, `MathieuCharacteristicB`, `MathieuC`, `MathieuS`.

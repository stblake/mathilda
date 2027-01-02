# Cyclotomic

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Cyclotomic[n, x]`**

The n-th cyclotomic polynomial Phi\_n(x): the monic integer polynomial of degree EulerPhi\[n\] whose roots are the primitive n-th roots of unity, so x^n - 1 = Product\[Cyclotomic\[d, x\], {d, Divisors\[n\]}\]. Cyclotomic\[0, x\] = 1. n must be a non-negative machine integer (otherwise Cyclotomic::intnm); a symbolic n stays unevaluated. A symbolic x gives the expanded polynomial (Phi\_n(x) = Phi\_rad(n)(x^(n/rad(n))), so Cyclotomic\[2^62, x\] = 1 + x^2^61); an exact x the exact value; a machine or arbitrary-precision x a number. Listable; runs on packed arrays and in Compile\[\].

## Examples (17)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= Cyclotomic[30, x]
Out[1]= 1 + x - x^3 - x^4 - x^5 + x^7 + x^8

In[2]:= Coefficient[Cyclotomic[105, x], x, 7]
Out[2]= -2

In[3]:= Cyclotomic[6, {x + y, 2, 1/3, 2.}]
Out[3]= {1 - x - y + (x + y)^2, 3, 7/9, 3.0}

In[4]:= Expand[Product[Cyclotomic[d, x], {d, Divisors[12]}]]
Out[4]= -1 + x^12
```

### Applications (13)

```mathematica
In[5]:= Cyclotomic[12, x]
Out[5]= 1 - x^2 + x^4

In[6]:= Table[Cyclotomic[n, x], {n, 1, 6}]
Out[6]= {-1 + x, 1 + x, 1 + x + x^2, 1 + x^2, 1 + x + x^2 + x^3 + x^4, 1 - x + x^2}
```

The product over the divisors of n is x^n - 1

```mathematica
In[7]:= Times @@ Table[Cyclotomic[d, x], {d, Divisors[6]}] // Expand
Out[7]= -1 + x^6
```

They are the irreducible factors

```mathematica
In[8]:= Factor[x^6 - 1]
Out[8]= (-1 + x) (1 + x) (1 - x + x^2) (1 + x + x^2)
```

```mathematica
In[9]:= Exponent[Cyclotomic[105, x], x] == EulerPhi[105]
Out[9]= True
```

The first n with a coefficient other than 0, 1 and -1

```mathematica
In[10]:= Min[CoefficientList[Cyclotomic[105, x], x]]
Out[10]= -2
```

An exact number gives an exact value

```mathematica
In[11]:= Cyclotomic[7, 10]
Out[11]= 1111111
```

At 1: the prime p for a prime power, otherwise 1

```mathematica
In[12]:= Table[Cyclotomic[n, 1], {n, 2, 10}]
Out[12]= {2, 3, 2, 5, 1, 7, 2, 3, 1}
```

```mathematica
In[13]:= Cyclotomic[9, 1.5]
Out[13]= 15.7656

In[14]:= N[Cyclotomic[30, 1/3], 25]
Out[14]= 1.280445054107605547934766
```

Sparse, so a very large index is no problem

```mathematica
In[15]:= Cyclotomic[2^40, x]
Out[15]= 1 + x^549755813888
```

The primitive roots of unity are the zeros

```mathematica
In[16]:= Chop[Cyclotomic[5, Exp[2. Pi I/5]]]
Out[16]= 0
```

Threads over lists

```mathematica
In[17]:= Cyclotomic[{3, 4}, x]
Out[17]= {1 + x + x^2, 1 + x^2}
```

## Algorithm

Mathilda -- Cyclotomic[n, x], the n-th cyclotomic polynomial Phi_n(x).

```text
  Phi_n(x) = Prod_{1 <= k <= n, gcd(k, n) = 1} (x - e^(2 Pi i k/n)),
```

the monic integer polynomial of degree EulerPhi[n] whose roots are the primitive n-th roots of unity. Phi_0 = 1, as in the reference.

Every evaluation rests on two identities. With m = rad(n) the squarefree kernel of n (the product of its distinct primes) and e = n/m,

```text
  (1)  Phi_n(x) = Phi_m(x^e),
  (2)  Phi_m(y) = Prod_{d | m} (y^d - 1)^mu(m/d)     (Moebius inversion of
                                                      y^m - 1 = Prod Phi_d).
```

(1) means only Phi_m is ever expanded: Cyclotomic[2^62, x] is 1 + x^(2^61) from the two coefficients of Phi_2. (2) has only 2^k factors for m with k prime factors, so it evaluates Phi_n at a NUMBER without expanding anything.

The argument shapes:

```text
  symbolic x       the expanded polynomial, as Sum c_i x^(e i). The dense
                   coefficients of Phi_m come from (2) as a truncated power
                   series: for m > 1, Prod (1 - x^d)^mu(m/d) is the same
                   product (the signs cancel since Sum_{d|m} mu(d) = 0), and
                   each factor is one O(deg) sweep -- multiplying by 1 - x^d
                   or dividing by it. Only half the coefficients are swept
                   (Phi_m is palindromic for m > 1). The sweeps run in Gray-
                   code order of the divisors, so a multiplication and a
                   division alternate and the intermediate coefficients stay
                   small; they run in int64 with overflow checks and redo in
                   GMP only if one overflows. The polynomial in x is returned
                   for the evaluator to canonicalise, so a compound x (x + y,
                   Sin[y], an Interval) evaluates exactly as substitution
                   into the polynomial does in the reference.
  exact rational   (2) homogenised: with x^e = A/B, Phi_n(x) = H / B^phi(m)
  or integer x     where H = Prod (A^d - B^d)^mu(m/d) is an exact GMP
                   product and quotient. 2^k big multiplications instead of
                   a degree-phi(n) Horner pass.
  machine x        (2) in scaled doubles (a mantissa and a separate binary
  (real/complex)   exponent), so no intermediate overflows; each factor
                   y^d - 1 is computed by exact-tracking repeated squaring,
                   and through expm1(d log y) where y^d is inexact and close
                   to 1 (no cancellation). Small integer-valued inputs are
                   therefore exact (Cyclotomic[6, 2.] is 3.). Shared with the
                   packed/NDArray kernel and Compile[] (cyclotomic.h), so the
                   surfaces agree bit for bit. A real value outside the
                   normal double range is the same product in 53-bit MPFR
                   (the machine-number policy: Cyclotomic[7, 1.*^100] is an
                   MPFR 1.*^600). A complex one, or a complex root of unity
                   (a 0/0 factor), declines to the Horner pass below.
  MPFR real x      (2) in MPFR at x's precision plus guard bits, every
                   factor through expm1/log1p: 2^k operations at any degree.
  other numbers    (an exact complex, an MPFR complex): Horner over the
                   dense coefficients in the evaluator's arithmetic.
```

Messages: an n that is a numeric quantity but not a non-negative machine integer (-1, 1/2, 2., I, Pi, 10^20) draws Cyclotomic::intnm and stays unevaluated; a symbolic n stays unevaluated silently. The argument count is checked by the arity table (Cyclotomic::argr / ::argrx).

Attributes: Listable, Protected (the reference's; no NumericFunction).

## Implementation notes

**Algorithm.** Two identities are used. With `m` the product of the distinct primes of `n`, `Phi_n(x) = Phi_m(x^(n/m))`; and `Phi_m(y)` is the product over the divisors `d` of `m` of `(y^d - 1)^mu(m/d)`. `builtin_cyclotomic` factors `n` and then chooses by the type of `x`.

- Symbolic `x`: `cyc_poly_build` multiplies the factors `(1 - x^d)^±1` as truncated power series, one linear sweep for each. Only the lower half of the coefficients is computed, because the polynomial is palindromic. The sweeps run in 64-bit integers and are repeated in GMP if one overflows. `cyc_symbolic` writes out the sum.
- Exact integer or rational `x`: `cyc_exact` evaluates the product in GMP integers, without expanding the polynomial. The values at 0, 1 and -1 come from closed forms.
- Machine real or complex `x`: `cyc_eval_r` and `cyc_eval_c` evaluate the product with a separate binary exponent, so that nothing overflows. A real value outside the range of a double is returned as an arbitrary-precision number.
- Arbitrary-precision real `x`: the product at the precision of `x` plus guard bits. Other numbers, such as exact complex ones, use Horner's rule in `cyc_horner`.

**Data structures.** A dense array of half the coefficients of `Phi_m`. The machine code is shared with packed arrays and `Compile[]`.

**Complexity / limits.** With `k` distinct primes, `2^k` sweeps of length `EulerPhi[m]/2`, or `2^k` factors at a number. A polynomial that would not fit in memory is refused with `General::nomem`. Attributes: `Listable`, `Protected`.

- `Listable`, `Protected` (the reference's attributes; no `NumericFunction`).
- `n` must be a non-negative machine integer. A numeric `n` that is not one
  (`-1`, `1/2`, `2.`, `I`, `Pi`, `10^20`) draws `Cyclotomic::intnm` and stays
  unevaluated; a symbolic `n` stays unevaluated silently; a wrong argument count
  draws `Cyclotomic::argr` / `Cyclotomic::argrx`.
- A symbolic `x` gives the expanded polynomial. Only the squarefree kernel
  `m = rad(n)` is expanded, since `Phi_n(x) = Phi_m(x^(n/m))`
  (`Cyclotomic[2^62, x]` is `1 + x^2305843009213693952`). The coefficients of
  `Phi_m` come from the Moebius product `Prod_{d|m} (1 - x^d)^mu(m/d)` as a
  truncated power series: one O(deg) sweep per squarefree divisor, half the
  coefficients (the polynomial is palindromic), divisors in Gray-code order so
  multiplications and divisions alternate. int64 arithmetic with an overflow
  check, redone in GMP only if an intermediate overflows. `Cyclotomic[15015, x]`
  (degree 5760) takes 6 ms, `Cyclotomic[1000003, x]` 0.8 s.
- A compound `x` (`x + y`, `Sin[y]`, `Sqrt[2]`, an `Interval`) is substituted
  into the polynomial and evaluated, as in the reference:
  `Cyclotomic[6, x + y]` is `1 - x - y + (x + y)^2`.
- An exact integer or rational `x` gives the exact value from the same product
  in homogeneous form, `Prod (A^d - B^d)^mu / B^EulerPhi[n]` with
  `x^(n/m) = A/B`: 2^k GMP products for `k` prime factors, no Horner pass. An
  arbitrary-precision real `x` takes the same product in MPFR at its precision
  (with guard bits, every factor through `expm1`/`log1p`, so nothing cancels
  near `x = +-1`); an exact or arbitrary-precision complex `x` is evaluated by
  Horner over the coefficients in the evaluator's arithmetic.
- A machine real or complex `x` evaluates the Moebius product in scaled doubles
  (a mantissa with a separate exponent, so no intermediate overflows). Each
  factor `x^D - 1` comes from exact-tracking repeated squaring, or from
  `expm1(D log x)` when `x^D` is inexact and near 1, so there is no
  cancellation and small integer-valued inputs come out exact
  (`Cyclotomic[6, 2.]` is `3.`). A real result outside the normal double range
  is the same product in MPFR, returned as a 53-bit MPFR number
  (`Cyclotomic[7, 1.*^100]` is about `1.*^600`, and
  `Cyclotomic[2^40 + 15, 1.0000001]` needs no expansion of its degree
  ~10^12 polynomial). A complex one, or a complex root of unity (a `0/0`
  factor), falls back to Horner in the evaluator's arithmetic.
- Packed arrays and `NDArray`: `NDKB_Cyclotomic` runs the same helper over a
  real or complex buffer of `x`, so scalar, `List`, packed `List`, `NDArray` and
  `Compile[]` agree bit for bit. An `int64` buffer takes an exact arm and stays
  exact (`Cyclotomic[6, {1, 2, 3}]` packed is `{1, 3, 7}`); an element whose
  value does not fit an int64 sends the buffer to the exact `List` path. A
  buffer of `n` takes the `List` path.
- `Compile[]` lowers it at scalar and array shapes, with an `_Integer` literal
  or variable `n`, and at `WorkingPrecision -> n` (the arbitrary-precision
  special-function registry, real and complex `x`).
- Differences from the reference: a zero imaginary part collapses
  (`Cyclotomic[6, 0.5 + I]` is `-0.25`, the reference `-0.25 + 0.*I`), as it
  does for every Mathilda complex result; machine values may differ from the
  reference's in the last bit or two (`Cyclotomic[105, 1.5]` is
  `4.902928530994021*^8`, the reference `4.9029285309940195*^8`), and a packed
  input gives a packed result.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [Protected](../../expression-information/Protected/), [NumericFunction](../../expression-information/NumericFunction/), [I](../../mathematical-constants/I/), [Pi](../../mathematical-constants/Pi/), [Interval](../../arithmetic/Interval/), [NDArray](../../linear-algebra/NDArray/), [List](../../lists-and-iteration/List/)

- Source: [`src/numbertheory/cyclotomic.c`](https://github.com/stblake/mathilda/blob/main/src/numbertheory/cyclotomic.c)
- Specification: [`docs/spec/builtins/number-theory.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/number-theory.md)
- Tests: [`tests/test_cyclotomic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_cyclotomic.c)

## Notes & additional examples

### Notes

- `Cyclotomic[n, x]` is the monic polynomial whose roots are the primitive `n`-th roots of unity. Its degree is `EulerPhi[n]`, its coefficients are integers, and it is irreducible over the rationals.
- `Cyclotomic[0, x]` is 1.
- `n` must be a nonnegative machine integer. Another number gives the message `Cyclotomic::intnm`; a symbol is left alone.
- See also `EulerPhi`, `MoebiusMu`, `Factor`, `Divisors`.

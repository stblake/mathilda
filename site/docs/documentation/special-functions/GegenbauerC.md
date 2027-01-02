# GegenbauerC

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`GegenbauerC[n, lambda, z]`**

gives the Gegenbauer (ultraspherical) polynomial C\_n^lambda(z), and its continuation Gamma\[n+2lambda\]/(Gamma\[2lambda\] Gamma\[n+1\]) \* Hypergeometric2F1\[-n, n+2lambda, lambda+1/2, (1-z)/2\] for any n.

**`GegenbauerC[n, z]`**

gives 2 ChebyshevT\[n, z\]/n, the lambda -\> 0 limit of C\_n^lambda/lambda.

**`GegenbauerC[n, 0, z] = 0, GegenbauerC[n, 1, z] = ChebyshevU[n, z],`**

**`GegenbauerC[n, 1/2, z] = LegendreP[n, z]. Numeric at machine and arbitrary`**

**`D[GegenbauerC[n, l, z], z] = 2 l GegenbauerC[n-1, l+1, z].`**

<details>
<summary>Notes</summary>

An integer n \>= 0 expands to the explicit polynomial (for every lambda); precision, real and complex; threads over packed arrays and compiles.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= GegenbauerC[3, a, x]
Out[1]= -2 a (1 + a) x + 4/3 a (1 + a) (2 + a) x^3

In[2]:= GegenbauerC[2.5, 1.5, 0.3]
Out[2]= -1.58217

In[3]:= D[GegenbauerC[n, a, x], x]
Out[3]= 2 a GegenbauerC[-1 + n, 1 + a, x]
```

### Applications (8)

An explicit polynomial for a symbolic lambda

```mathematica
In[4]:= GegenbauerC[3, lambda, x]
Out[4]= -2 lambda (1 + lambda) x + 4/3 lambda (1 + lambda) (2 + lambda) x^3
```

The case lambda = 1 is ChebyshevU

```mathematica
In[5]:= GegenbauerC[n, 1, x]
Out[5]= ChebyshevU[n, x]
```

The case lambda = 1/2 is LegendreP

```mathematica
In[6]:= GegenbauerC[n, 1/2, x]
Out[6]= LegendreP[n, x]
```

The explicit sum stays finite at lambda = -1/2

```mathematica
In[7]:= GegenbauerC[2, -1/2, x]
Out[7]= 1/2 - 1/2 x^2
```

The two-argument form is 2 ChebyshevT[n, x]/n

```mathematica
In[8]:= GegenbauerC[4, x]
Out[8]= 1/2 (1 - 8 x^2 + 8 x^4)
```

A non-integer degree, through 2F1

```mathematica
In[9]:= N[GegenbauerC[5/2, 3/4, 1/3], 30]
Out[9]= -0.712126978904906837472477155828
```

A machine-real list, by the three-term recurrence

```mathematica
In[10]:= GegenbauerC[10, 1.5, {-0.5, 0., 0.5}]
Out[10]= {-3.22908, -2.70703, -3.22908}
```

A complex argument

```mathematica
In[11]:= GegenbauerC[3, 2, 0.5 + 0.5 I]
Out[11]= -14.0 + 2.0*I
```

## Algorithm

Mathilda -- GegenbauerC, the Gegenbauer (ultraspherical) polynomials and their analytic continuation in the degree.

```text
  GegenbauerC[n, lambda, z] = C_n^lambda(z)
      = Gamma(n + 2 lambda) / (Gamma(2 lambda) Gamma(n + 1))
          * 2F1(-n, n + 2 lambda; lambda + 1/2; (1 - z)/2)          (DLMF 18.5.9)
  GegenbauerC[n, z]         = 2 ChebyshevT[n, z] / n   (the lambda -> 0 limit
                              of C_n^lambda / lambda, the reference convention)
```

For a non-negative integer n the polynomial is the explicit sum

```text
  C_n^lambda(z) = sum_k (-1)^k (lambda)_{n-k} (2z)^{n-2k} / (k! (n-2k)!)
```

for EVERY lambda (finite where the 2F1 form is 0 * infinity: lambda = -1/2, ...), and C_n^0 = 0 -- the reference system's conventions (GegenbauerC[2, -1/2, x] = 1/2 - x^2/2, GegenbauerC[n, 0, x] = 0).

Exact rules (three arguments):

```text
  lambda = 0 -> 0;  n = 0 -> 1;  lambda = 1 -> ChebyshevU[n, z];
  lambda = 1/2 -> LegendreP[n, z];  integer 0 <= n <= GEG_EXPAND_MAX -> the
  explicit polynomial (any lambda, z);  anything else exact stays unevaluated.
```

The two-argument form always rewrites to 2 ChebyshevT[n, z]/n (n = 0 gives ComplexInfinity, with Power::infy, as in the reference system).

Numerics (any inexact argument):

```text
  machine -> sf_machine_gegenbauer[_c] / sf_machine_gegenbauer2_c, shared with
             the NDArray / packed map and Compile[]: the three-term recurrence
             for an integer degree (real or complex z), the machine 2F1 kernel
             with the Gamma prefactor otherwise, and arb at 53 bits for what
             the double algorithms decline (a cancelling last step, complex
             parameters, a pole of a Gamma factor, a huge degree).
  MPFR    -> flint_num_gegenbauer (arb), at the arguments' precision.
```

D[GegenbauerC[n, l, z], z] = 2 l GegenbauerC[n - 1, l + 1, z] (DLMF 18.9.19); the n- and l-derivatives stay inert.

Attributes: Listable, NumericFunction, Protected.

## Implementation notes

**Algorithm.** `builtin_gegenbauer_c` dispatches on the argument count. `geg_two` rewrites `GegenbauerC[n, z]` to `2 ChebyshevT[n, z]/n`, the `lambda → 0` limit of `C_n^lambda/lambda`. `geg_three` handles the full form. With any inexact argument it uses the machine kernels: `sf_machine_gegenbauer` for real input and `sf_machine_gegenbauer_c` for complex. An integer degree runs the three-term recurrence (`geg_rec_r` / `geg_rec_c`). A non-integer degree uses the machine 2F1 series with a Gamma prefactor (`geg_2f1_series`, `geg_prefactor`, and `geg_rgamma`, a reflected `1/Gamma` that is exactly 0 at the poles). arb at 53 bits answers what the double algorithms decline. MPFR input goes to `flint_num_gegenbauer`. The exact rules are: `lambda = 0` gives 0, `n = 0` gives 1, `lambda = 1` gives `ChebyshevU`, and `lambda = 1/2` gives `LegendreP`. An integer `0 <= n <= 400` is expanded by `geg_expand` into the explicit sum `Sum_k (-1)^k (lambda)_{n-k} (2z)^{n-2k}/(k!(n-2k)!)`, which is finite for every `lambda`.

**Data structures.** `Expr` trees for the symbolic polynomial, and raw `double` re/im pairs for the kernels. The kernels are shared with the NDArray map and the `Compile[]` lowering.

**Complexity / limits.** The recurrence is `O(n)` and runs up to `n = 10^7` (`GEG_REC_MAX`). Symbolic expansion is capped at degree 400 (`GEG_EXPAND_MAX`), and larger exact degrees stay unevaluated.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [NDArray](../../linear-algebra/NDArray/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/)

- NIST Digital Library of Mathematical Functions, §18.5.9, §18.9.19 (Gegenbauer polynomials).
- Source: [`src/special_functions/gegenbauer.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/gegenbauer.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_gegenbauer.c`](https://github.com/stblake/mathilda/blob/main/tests/test_gegenbauer.c)
- Tests: [`tests/test_time_constrained.c`](https://github.com/stblake/mathilda/blob/main/tests/test_time_constrained.c)

## Notes & additional examples

### Notes

- `GegenbauerC[n, λ, z]` is the ultraspherical polynomial Cₙ^λ(z), continued to non-integer n through 2F1.
- `GegenbauerC[n, 0, z] = 0`. The two-argument form is the λ → 0 limit of Cₙ^λ/λ, namely `2 ChebyshevT[n, z]/n`.
- Exact integer degrees up to 400 expand to explicit polynomials. Larger exact degrees stay unevaluated.
- `D[GegenbauerC[n, l, z], z] = 2 l GegenbauerC[n - 1, l + 1, z]`. Attributes: `Listable`, `NumericFunction`, `Protected`.

# MathieuCharacteristicA

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MathieuCharacteristicA[r, q]`**

The characteristic value a\_r(q) of Mathieu's equation y'' + (a - 2 q cos 2z) y = 0: for integer r the value with an even periodic solution, for non-integer r the value with Floquet exponent r. Real r and q; machine or arbitrary precision.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= MathieuCharacteristicA[0, 25.]
Out[1]= -40.2568

In[2]:= N[MathieuCharacteristicA[0, 25], 30]
Out[2]= -40.2567795465667872758017193249

In[3]:= MathieuCharacteristicB[2, 1.]
Out[3]= 3.91702

In[4]:= MathieuCharacteristicA[1.5, 2.] == MathieuCharacteristicB[1.5, 2.]
Out[4]= True
```

### Applications (8)

A machine-precision value

```mathematica
In[5]:= MathieuCharacteristicA[0, 25.]
Out[5]= -40.2568
```

NHoldFirst keeps the integer order exact under N

```mathematica
In[6]:= N[MathieuCharacteristicA[0, 25], 30]
Out[6]= -40.2567795465667872758017193249
```

At q = 0 the value is r^2

```mathematica
In[7]:= MathieuCharacteristicA[3, 0]
Out[7]= 9
```

Threads over a list of orders

```mathematica
In[8]:= MathieuCharacteristicA[Range[0, 4], 1.]
Out[8]= {-0.455139, 1.85911, 4.3713, 9.07837, 16.0338}
```

A list of q runs through the packed kernel

```mathematica
In[9]:= MathieuCharacteristicA[2, {0., 1., 2., 5.}]
Out[9]= {4.0, 4.3713, 5.17267, 7.44911}
```

For a non-integer order the A and B values coincide

```mathematica
In[10]:= MathieuCharacteristicA[1.5, 2.] == MathieuCharacteristicB[1.5, 2.]
Out[10]= True
```

Odd orders swap A and B under q -> -q

```mathematica
In[11]:= {MathieuCharacteristicA[1, -1.], MathieuCharacteristicB[1, 1.]}
Out[11]= {-0.110249, -0.110249}
```

Feeding the value to MathieuC gives the periodic function ce_2

```mathematica
In[12]:= MathieuC[MathieuCharacteristicA[2, 1.], 1., 0.5]
Out[12]= 0.760768
```

## Algorithm

Mathilda -- MathieuCharacteristicA[r, q] and MathieuCharacteristicB[r, q], the characteristic values a_r(q) and b_r(q) of Mathieu's equation

```text
    y'' + (a - 2 q cos 2z) y = 0.
```

For an integer r, a_r is the value with an even periodic solution ce_r (period pi for even r, 2 pi for odd r) and b_r (r >= 1) the value with an odd one se_r (DLMF 28.2(vi)); a_{-r} = a_r, b_{-r} = b_r, and there is no b_0 (MathieuCharacteristicB::zord). For a non-integer r = nu, a_nu(q) = b_nu(q) is the value whose Floquet exponent is nu (DLMF 28.12): continuous in q from a_nu(0) = nu^2, even in nu and in q.

METHOD. Each class is the eigenvalue problem of a symmetric tridiagonal matrix in the Fourier coefficients of the solution (DLMF 28.4):

```text
  a_{2m}     cos 2kz, k >= 0:      diag (2k)^2,        off-diagonal q,
                                   sqrt(2) q in the first row (symmetrised)
  a_{2m+1}   cos (2k+1)z, k >= 0:  diag (2k+1)^2, (0,0) entry 1 + q
  b_{2m+1}   sin (2k+1)z, k >= 0:  diag (2k+1)^2, (0,0) entry 1 - q
  b_{2m+2}   sin (2k+2)z, k >= 0:  diag (2k+2)^2
  a_nu       e^{i (nu+2k) z}, k in Z: diag (nu+2k)^2, nu = |r| mod 2
```

and the wanted value is the m-th smallest eigenvalue of its class (for a_nu, the (2m + [nu > 1])-th, m = floor(|r|/2): the rank of nu^2 among the diagonal at q = 0). For real q the off-diagonals are nonzero and the eigenvalues of an unreduced symmetric tridiagonal matrix are simple, so the rank is preserved from q = 0 for every real q -- the ordering argument is exact, not a tracking heuristic. The matrix is truncated at K where the eigenvalue's truncation error, ~ q c_K c_{K+1} / |c|^2 (the dropped coupling, to first order), is below 2^-(bits + 30): beyond the point where the diagonal exceeds the eigenvalue, |c_{k+1}/c_k| <= q/((2k)^2 - a - q), so the product P of those ratios needs q P^2 < 2^-(bits + 30).

```text
  machine    Sturm-sequence bisection in doubles (sf_mathieu_char_r): the
             ONE machine helper behind the scalar REPL path, the NDArray /
             packed map and Compile[], so they agree bit for bit.
  arbitrary  the machine value refined by Newton on the characteristic
             polynomial det(T - x) (its logarithmic derivative is a sum
             over the LDL^T pivots) in MPFR with the precision doubling,
             then CERTIFIED by two Sturm counts that put exactly the right
             number of eigenvalues below x - d and x + d; bisection when the
             certificate fails.
```

Complex q (whose eigenvalue curves meet at branch points, so the rank argument above no longer holds) and complex r stay unevaluated.

Attributes: Listable, NHoldFirst, NumericFunction, Protected. NHoldFirst keeps N from turning an integer order into a Real: N[MathieuCharacteristicA [0, 25], 30] numericalizes q alone.

Memory contract: builtins take ownership of res but never free it; they return NULL (unevaluated) or an owned result.

## Implementation notes

**Algorithm.** `builtin_mathieucharacteristica` is `mc_builtin(res, 0)`. Real `r` and `q` are required. Exact input evaluates only at `q = 0`, giving `r^2`; `mc_classify_d` maps the order onto one of five symmetric tridiagonal Fourier-coefficient matrices (`MC_A_EVEN`, `MC_A_ODD`, `MC_B_ODD`, `MC_B_EVEN` for integer `r`, through `mc_int_class`; `MC_NONINT` with the exponent `|r| mod 2` otherwise). `mc_size` picks the truncation where the eigenvalue's error falls below `2^-(bits+30)`, and `mc_build_d` fills the matrix. At machine precision `sf_mathieu_char_r` returns the eigenvalue of fixed rank (the rank `r^2` has on the diagonal at `q = 0`) by Sturm-sequence bisection (`mc_count_d`, `mc_bisect_d`). Above 53 bits, `mc_char_mpfr` refines that double by precision-doubling Newton on `det(T - x)` in MPFR (`mc_newton_m`, the logarithmic derivative a sum over `LDL^T` pivots), certifies it with two Sturm counts (`mc_count_m`), and falls back to bisection when the certificate fails.

**Data structures.** The matrix is kept as two `double` (or `mpfr_t`) arrays: the diagonal `d` and the squared off-diagonal `e2`. That is all a Sturm count needs, and it costs `O(n)` memory.

**Complexity / limits.** Each Sturm count is `O(n)`, with `n` growing like `sqrt(|q| + r^2)` plus a precision term. Machine bisection starts from the Gershgorin interval and halves it until the midpoint stops moving, one Sturm count per halving; above 53 bits, Newton converges quadratically from that seed. The truncation is capped at `MC_MAX_N = 20000` (`|q|` or `|r|` near `10^7`), past which the call declines. Complex `r` or `q` stays unevaluated, because the rank argument fails where the eigenvalue curves meet off the real axis. The machine helper is registered as a binary ND kernel (`REG_B`) and lowered by `Compile[]`, so scalar, packed and compiled values agree.

**Attributes:** `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.

## References

**See also:** [MathieuCharacteristicB](../../special-functions/MathieuCharacteristicB/), [N](../../arithmetic/N/), [NDArray](../../linear-algebra/NDArray/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/)

- NIST Digital Library of Mathematical Functions, ch. 28 (Mathieu functions and Hill's equation).
- Source: [`src/special_functions/mathieu_char.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/mathieu_char.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_mathieu.c`](https://github.com/stblake/mathilda/blob/main/tests/test_mathieu.c)
- Tests: [`tests/test_mathieu_exponent.c`](https://github.com/stblake/mathilda/blob/main/tests/test_mathieu_exponent.c)
- Tests: [`tests/test_special_zeros.c`](https://github.com/stblake/mathilda/blob/main/tests/test_special_zeros.c)

## Notes & additional examples

### Notes

- `MathieuCharacteristicA[r, q]` is `a_r(q)`. For an integer `r` it is the value with an even periodic solution (period `Pi` for even `r`, `2 Pi` for odd `r`). For a non-integer `r` it is the value whose Floquet exponent is `r`, which equals `MathieuCharacteristicB[r, q]`.
- It is even in `r`. For even `r` it is also even in `q`; for odd `r`, `a_r(-q) = b_r(q)`.
- Exact input stays symbolic except at `q = 0`. Complex `r` or `q` stays unevaluated.
- The machine value comes from Sturm bisection on the tridiagonal Fourier matrix. Higher precision refines it by Newton in MPFR and certifies the result with Sturm counts.
- Attributes: `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.

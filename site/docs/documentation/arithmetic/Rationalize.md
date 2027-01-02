# Rationalize

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Rationalize[x]`**

converts an approximate number x to a nearby rational with small denominator.

**`Rationalize[x, dx]`**

yields the rational number with smallest denominator that lies within dx of x.

**`Rationalize[x]`**

yields x unchanged if there is no rational number close enough to x to satisfy |p/q - x| \< c/q^2, with c = 10^-4.

**`Rationalize[x, dx]`**

works with exact numbers x: the value is first numericalised, then rationalised.

**`Rationalize[x, 0]`**

forces conversion of any inexact number x to rational form, using a tolerance derived from the precision of x.

<details>
<summary>Notes</summary>

Rationalize threads over compound expressions and Complex\[re, im\], so e.g. Rationalize\[1.2 + 6.7 x\] gives 6/5 + (67 x)/10.

</details>

## Examples (14)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (8)

```mathematica
In[1]:= Rationalize[6.75]
Out[1]= 27/4

In[2]:= Rationalize[N[Pi]]
Out[2]= 3.14159

In[3]:= Rationalize[N[Pi], 0]
Out[3]= 245850922/78256779

In[4]:= Rationalize[Pi, 1/100]
Out[4]= 22/7

In[5]:= Rationalize[1.2 + 6.7 x]
Out[5]= 6/5 + 67/10 x

In[6]:= N[Pi - Rationalize[N[Pi, 30], 0], 5]
Out[6]= -2.3328*^-31

In[7]:= Rationalize[1.*^20, 0]
Out[7]= 100000000000000000000

In[8]:= {Rationalize[1.23456789], Rationalize[0.142857], Rationalize[1.000000001, 0]}
Out[8]= {1.23457, 142857/1000000, 999999918/999999917}
```

### Applications (6)

```mathematica
In[9]:= Rationalize[0.5]
Out[9]= 1/2

In[10]:= Rationalize[N[Pi], 10^-4]
Out[10]= 333/106

In[11]:= Rationalize[1.2 + 6.7 x]
Out[11]= 6/5 + 67/10 x

In[12]:= Rationalize[N[GoldenRatio], 10^-6]
Out[12]= 1597/987

In[13]:= Rationalize[N[Pi, 40], 10^-10]
Out[13]= 312689/99532

In[14]:= Rationalize[N[E], 0]
Out[14]= 325368125/119696244
```

## Algorithm

Mathilda — Rationalize implementation.

Algorithm sketch ---------------- The core of Rationalize is the classical "best rational approximation" problem. Two flavours are needed:

```text
  (A) Rationalize[x, dx] — given a tolerance dx ≥ 0, find the rational
      p/q with the smallest q satisfying |p/q − x| ≤ dx.

      This is solved by the Stern–Brocot / continued-fraction "simplest
      rational in interval" algorithm. We compute the continued fraction
      of x by repeatedly extracting integer parts of the lower and
      upper bound, descending until the integer parts diverge — at which
      point the smallest integer in the lower interval is the simplest
      rational. We use GMP throughout so denominators that exceed
      int64_t (achievable for very small dx, e.g. dx = 0) are handled.

  (B) Rationalize[x] — no tolerance: walk the convergents of the
      continued-fraction expansion of x, returning the first p/q whose
      error satisfies |p/q − x| < 10^-4 / q^2 and agrees with x to all
      but its last 12 bits, below a noise bound on q (rz_default). If
      none qualifies, the caller is told (returns false) and leaves x.
```

dx = 0 takes the first convergent within 2^-prec |x| (rz_zero_convergent) — so `Rationalize[N[Pi], 0]` is 245850922/78256779 rather than the bit-exact 884279719003555/281474976710656.

Threading --------- Rationalize maps over expression structure. The descent picks one of two strategies per node:

```text
  - Compound expressions that are themselves a NumericQ (e.g. Sqrt[2],
    Pi, Exp[Sqrt[2]]) are first numericalised via the existing N
    pipeline, then rationalised end-to-end. This is what makes
    `Rationalize[Exp[Sqrt[2]], 2^-12]` collapse to 218/53.
  - Otherwise the head and arguments are recursively rationalised
    and then re-evaluated, so e.g. `Rationalize[1.2 + 6.7 x]` becomes
    `6/5 + (67 x)/10` after Plus/Times re-canonicalise.
```

In default mode (no dx) only inexact leaves (EXPR_REAL / EXPR_MPFR) get converted. Exact numbers and symbolic atoms pass through. This matches Mathematica: Rationalize[Pi] = Pi, Rationalize[3.14] = 157/50, ...

Memory ------ The core algorithm allocates / clears its own mpz_t scratch. The caller owns the returned Expr from internal_rationalize_expr / builtin_*. The builtin returns NULL when its input is malformed (caller retains the res Expr); on a successful conversion it returns a fresh Expr and the evaluator releases res itself — the builtin must not free res.

## Implementation notes

**Algorithm.** `builtin_rationalize` dispatches on arity into `internal_rationalize_expr` with one of three modes. `Rationalize[x]` (`RATIONALIZE_DEFAULT`) walks the convergents of the continued-fraction expansion of `x` and returns the first `p/q` whose error satisfies `|p/q − x| < 10^-4 / q^2` (the standard threshold); if none qualify it returns the value unchanged. `Rationalize[x, dx]` with `dx > 0` (`RATIONALIZE_TOLERANCE`) solves the "simplest rational in an interval" problem by the Stern–Brocot / continued-fraction descent: it extracts integer parts of the lower and upper bounds until they diverge, at which point the smallest integer in the lower interval gives the minimal-denominator `p/q` with `|p/q − x| ≤ dx`. `dx == 0` (`RATIONALIZE_ZERO`) is treated as a thin ulp-derived tolerance so e.g. `Rationalize[N[Pi], 0]` yields `245850922/78256779` rather than the bit-exact dyadic. GMP is used throughout so denominators exceeding `int64_t` are handled. A negative or non-numeric `dx` returns `NULL` (left unevaluated).

**Threading.** Rationalize descends through expression structure: a compound subexpression that is itself `NumericQ` (e.g. `Sqrt[2]`, `Exp[Sqrt[2]]`) is numericalised via the `N` pipeline and then rationalised end-to-end; otherwise the head and arguments are recursively rationalised and re-evaluated so `Rationalize[1.2 + 6.7 x]` becomes `6/5 + (67 x)/10`.

- `Protected`. Threads over the structure of `x` (`Plus`, `Times`, `Complex`,
  lists, ...); held forms are not entered. In the tolerance and zero forms a
  numeric quantity (`Pi`, `Sqrt[2]`, `Exp[Sqrt[2]]`) is numericalised and
  converted as a unit.
- **Exact arithmetic throughout** (v0.6178). A machine or arbitrary-precision
  number is a dyadic rational `m 2^e`, and every mode works on that exact value
  in GMP rationals, so nothing rounds:
  - every magnitude is handled, from subnormals to `1.*^308`; in the tolerance
    and zero forms a number whose unit in the last place is at least 1 is an
    integer and is returned exactly;
  - an arbitrary-precision number keeps its own precision:
    `Rationalize[N[Pi, 30], 0]` is within `2 10^-30` of `Pi`;
  - the tolerance may be any exact or approximate number, bignum denominators
    included (`Rationalize[N[Pi, 30], 10^-20]`). When it is finer than a machine
    number resolves, a numeric quantity is numericalised at enough precision to
    meet it (`Rationalize[Sqrt[2], 10^-30]`);
  - exact numbers are converted exactly in the tolerance form
    (`Rationalize[10^30 + 1, 1/2]`) and unchanged otherwise.
- **No tolerance** (2026-12, measured on the reference kernel: it agrees on all
  962 probes, machine numbers with 1 to 9 decimals, random doubles, magnitudes
  `1e-20` to `1e12`, and 20, 30 and 50 digit numbers). The convergents `p/q`
  of the exact value are walked and the first one that passes all three tests
  is taken, with `prec` the precision in bits (53, or `d log2 10` for `d`
  digits):
  1. `|p/q - x| < 10^-4 / q^2`;
  2. `|p/q - x| < 2^(12 - prec) |x|`: `p/q` agrees with `x` to all but its
     last 12 bits. A rational that is merely close is not what the digits of
     `x` say: `Rationalize[1.23456789]` stays (the convergent `100/81` passes
     test 1 only), as do `Rationalize[1.0000001]` and `Rationalize[0.333333]`,
     and `Rationalize[0.142857]` is `142857/1000000`, not `1/7`;
  3. `q^2 |x| <= 2^(prec - 15)`, the noise threshold: past it a "match" is an
     artefact of the last bits. So `N[Pi]` and `1.*^12` are left alone,
     `1.*^11` and `2.^38` become integers, and `N[1234567/7654321, 40]` is
     recovered while its machine value is not.
  Before 2026-12 only test 1 applied, with a looser threshold and the integer
  convergent always eligible (`Rationalize[1.23456789]` was `100/81`,
  `Rationalize[1.*^12]` was `1000000000000`).
- **`dx = 0`.** The first convergent of the exact value within `2^-prec |x|`:
  `Rationalize[1.000000001, 0]` is `999999918/999999917`,
  `Rationalize[N[E], 0]` is `325368125/119696244`. The reference always answers
  a convergent; this bound reproduces 96% of its machine answers and 94 of 98
  arbitrary-precision ones, the rest differing in which of two neighbouring
  convergents, both within an ulp, is taken. (Before 2026-12 the answer was the
  simplest rational inside the rounding interval, often an intermediate
  fraction such as `999999808/999999807`.)
- **Known difference, `dx > 0` with negative `x`.** The reference's answer for
  a negative `x` is not the negative of its answer for `-x`
  (`Rationalize[-0.3231, 1/100]` is `-8/25`, `Rationalize[0.3231, 1/100]` is
  `6/19`), and for some small tolerances it returns the `dx = 0` answer rather
  than the smallest denominator. No rule reproducing this was found, so
  Mathilda keeps the smallest denominator, symmetric in the sign.
- A non-numeric or negative tolerance leaves the call unevaluated.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Plus](../../arithmetic/Plus/), [Times](../../arithmetic/Times/), [Complex](../../arithmetic/Complex/), [Pi](../../mathematical-constants/Pi/)

- Source: [`src/rationalize.c`](https://github.com/stblake/mathilda/blob/main/src/rationalize.c)
- Specification: [`docs/spec/builtins/elementary-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/elementary-functions.md)
- Tests: [`tests/test_audit_elementary_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_elementary_functions.c)
- Tests: [`tests/test_chop.c`](https://github.com/stblake/mathilda/blob/main/tests/test_chop.c)
- Tests: [`tests/test_elliptic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_elliptic.c)
- Tests: [`tests/test_factor_regressions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_factor_regressions.c)

## Notes & additional examples

### Notes

`Rationalize[x]` finds a nearby rational with small denominator (within `c/q^2`, `c = 10^-4`); the two-argument form `Rationalize[x, dx]` returns the smallest-denominator rational within `dx` of `x`. It threads over compound expressions.

# NextPrime

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`NextPrime[x]`**

gives the smallest prime above x.

**`NextPrime[x, k]`**

gives the k-th prime above x (k \> 0) or below x (k \< 0). Negative primes count: NextPrime\[-10\] is -7, NextPrime\[3, -2\] is -2. x may be any real number; NextPrime\[x, 0\] is x for a (signed) prime and stays unevaluated otherwise. Lists are threaded (NextPrime is not Listable).

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Worked examples (8)

```mathematica
In[1]:= NextPrime[{4, 10}, 2]
Out[1]= {7, 13}

In[2]:= NextPrime[4, {1, 2}]
Out[2]= {5, 7}

In[3]:= NextPrime[-10]
Out[3]= -7

In[4]:= NextPrime[2, -1]
Out[4]= -2

In[5]:= NextPrime[3, -2]
Out[5]= -2

In[6]:= NextPrime[2.5, -1]
Out[6]= 2

In[7]:= NextPrime[Pi]
Out[7]= 5

In[8]:= NextPrime[Sqrt[2]]
Out[8]= 2
```

### Applications (4)

```mathematica
In[9]:= NextPrime[100]
Out[9]= 101

In[10]:= NextPrime[10, 3]
Out[10]= 17

In[11]:= NextPrime[10^20]
Out[11]= 100000000000000000039

In[12]:= NextPrime[2^31, 5]
Out[12]= 2147483777
```

## Options & behaviour

**Large k (review 2, H1).** For `|k| > 10^5` the answer is indexed directly: with
`P = PrimePi`, `NextPrime[x, k]` is `Prime[P[x] + k]` for `x >= 0` (and the signed
analogues for negative `x` or `k`), one prime count and one gap sieve instead of `k`
steps. When the start or the answer lies past the prime counter's range (`5*10^13`)
the call stays unevaluated -- `NextPrime[2, 10^18]` used to step `10^18` times. A
walk of up to `10^5` steps over large numbers polls `TimeConstrained` and interrupts.

## Implementation notes

`builtin_nextprime` computes `NextPrime[x]` / `NextPrime[x, k]`. The start point is taken as `⌊x⌋` for Real/Rational and exactly for Integer/BigInt, into a GMP `mpz_t`. `k = 0` returns x unchanged. For `k > 0` it iterates GMP's `mpz_nextprime` k times (the next probable prime strictly greater than the current value). For `k < 0` it iterates `mpz_prevprime` |k| times, returning unevaluated (NULL) if it would step at or below 2 or no previous prime exists. The result is normalised via `expr_bigint_normalize`.

- `Protected`, **not** `Listable` (as in the reference), but a list in either argument is threaded explicitly: `NextPrime[{4, 10}, 2]` → `{7, 13}`, `NextPrime[4, {1, 2}]` → `{5, 7}`.
- **Negative primes count**, as in the reference (v0.472). The primes are ordered …, −7, −5, −3, −2, 2, 3, 5, 7, …, so `NextPrime[-10]` → `-7`, `NextPrime[2, -1]` → `-2` and `NextPrime[3, -2]` → `-2`. Before v0.472, `NextPrime[-10]` was `2` and `NextPrime[2, -1]` stayed unevaluated.
- `NextPrime[x, 0]` is `x` when `x` is a (signed) prime, and unevaluated otherwise.
- A real or rational `x` starts from `Floor[x]` going up and `Ceiling[x]` going down: `NextPrime[2.5, -1]` → `2`. Rationals of any size are exact (`NextPrime[(355/113)^720 + 123948304759283749084]` needs no `Floor`), and any other real numeric quantity is rounded by `Floor`/`Ceiling` itself: `NextPrime[Pi]` → `5`, `NextPrime[Sqrt[2]]` → `2` (v0.525). A symbolic, complex or infinite `x` stays unevaluated.
- A non-integer `k` leaves the call unevaluated. A wrong argument count draws `NextPrime::argt`.
- Checked against the reference on the full grid $x \in [-15, 15]$, $k \in [-3, 3]$, plus non-integer starts.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Listable](../../expression-information/Listable/), [Floor](../../arithmetic/Floor/), [Ceiling](../../arithmetic/Ceiling/), [TimeConstrained](../../time-and-date/TimeConstrained/)

- Source: [`src/facint.c`](https://github.com/stblake/mathilda/blob/main/src/facint.c)
- Specification: [`docs/spec/builtins/number-theory.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/number-theory.md)
- Tests: [`tests/test_audit_number_theory.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_number_theory.c)
- Tests: [`tests/test_core.c`](https://github.com/stblake/mathilda/blob/main/tests/test_core.c)
- Tests: [`tests/test_dirichletcharacter.c`](https://github.com/stblake/mathilda/blob/main/tests/test_dirichletcharacter.c)
- Tests: [`tests/test_eval_fused.c`](https://github.com/stblake/mathilda/blob/main/tests/test_eval_fused.c)

## Notes & additional examples

### Notes

`NextPrime[x]` gives the smallest prime greater than `x`. The two-argument form
`NextPrime[x, k]` gives the k-th prime after `x`, so `NextPrime[10, 3]` steps past
11 and 13 to reach 17. Arguments may be arbitrarily large integers.

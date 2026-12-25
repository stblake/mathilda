# Convergents

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Convergents[{a0, a1, ..., an}]`**

gives the convergents p\_k/q\_k of the continued fraction with those terms, from p\_k = a\_k p\_(k-1) + p\_(k-2) and q\_k = a\_k q\_(k-1) + q\_(k-2) with numerator and denominator expanded; the terms may be symbolic.

**`Convergents[x]`**

gives the convergents of ContinuedFraction\[x\] for a rational or inexact x.

**`Convergents[x, n]`**

gives the first n (of the first n terms of a list).

<details>
<summary>Notes</summary>

A periodic expansion has no finite list and stays unevaluated.

</details>

## Examples

_No verified examples yet for this function._

## Implementation notes

- `Protected`. A wrong argument count draws `Convergents::argt`.
- From the recurrences p_k = a_k p_(k-1) + p_(k-2) and q_k = a_k q_(k-1) + q_(k-2),
  with (p_(-1), q_(-1)) = (1, 0) and (p_(-2), q_(-2)) = (0, 1).
- Integer terms run in GMP. Since p_k q_(k-1) − p_(k-1) q_k = ±1, each p_k/q_k is
  already in lowest terms and no gcd is taken: the 629 convergents of a 1024-bit
  rational (Wiener's attack) take 2.6 ms.
- Other terms (rationals, symbols) run the same recurrences in the evaluator, with
  numerator and denominator expanded: `Convergents[{a, b, c}]` is
  `{a, (1 + a b)/b, (a + c + a b c)/(1 + b c)}`.
- A zero denominator gives `ComplexInfinity`, with `Power::infy`.
- A periodic expansion (`Convergents[Sqrt[2]]`) has no finite list and stays
  unevaluated. `Convergents[Sqrt[2], 6]` is `{1, 3/2, 7/5, 17/12, 41/29, 99/70}`.

**Attributes:** `Protected`.

## References

- Source: [`src/info.c`](https://github.com/stblake/mathilda/blob/main/src/info.c)
- Specification: [`docs/spec/builtins/number-theory.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/number-theory.md)
- Tests: [`tests/test_contfrac.c`](https://github.com/stblake/mathilda/blob/main/tests/test_contfrac.c)

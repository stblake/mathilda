# Roots

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Roots[lhs == rhs, var]`**

yields a disjunction of equations var == r1 || var == r2 || ... giving the roots of the polynomial equation, each repeated by its multiplicity. Radicals through degree four, Root objects beyond (the roots are Solve's). An identity gives True and an inconsistent equation False; a non-polynomial equation draws Roots::poly.

## Examples

_No verified examples yet for this function._

## Algorithm

roots.c -- Roots[lhs == rhs, var]: the roots of a polynomial equation as a disjunction of equations, var == r1 || var == r2 || ..., each root repeated by its multiplicity (Roots[(x - 1)^2 == 0, x] is x == 1 || x == 1).

The root set is Solve's: Solve already returns a polynomial's roots with multiplicity, in radicals through degree four and as Root objects beyond, so Roots is a thin restatement of its answer rather than a second solver. Two degenerate equations: an identity (0 == 0) is True and an inconsistent

```text
one (1 == 0) is False.  A non-polynomial equation draws Roots::poly and
```

stays unevaluated.

## Implementation notes

**Attributes:** `Protected`.

## References

**See also:** [Solve](../../solutions-of-equations/Solve/), [Root](../../solutions-of-equations/Root/)

- Source: [`src/solve/roots.c`](https://github.com/stblake/mathilda/blob/main/src/solve/roots.c)
- Specification: [`docs/spec/builtins/solutions-of-equations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/solutions-of-equations.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
- Tests: [`tests/test_setoptions_isolation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_setoptions_isolation.c)

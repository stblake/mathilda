# FLINT`PolynomialPowerPrincipalRow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

FLINT\`PolynomialPowerPrincipalRow\[m, x, {nmin, nmax}, shifts, den, table, opts\] is {n, v}: the least n in nmin..nmax for which the ideal I^n, I = rows(m)/den in the algebra with structure constants table (as for "Products"), has an element regular at infinity, and the row v of the weak Popov form of its Hermite form that is one (the element v/den^n), computed from images modulo primes and NOT certified; None when two primes show no such n; unevaluated otherwise. Over Q and Q(theta) (Extension -\> {t, mu}).

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Protected`.

## References

- Source: [`src/poly/flint_polymat.c`](https://github.com/stblake/mathilda/blob/main/src/poly/flint_polymat.c)
- Specification: [`docs/spec/builtins/flint.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/flint.md)

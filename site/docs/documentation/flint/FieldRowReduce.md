# FLINT`FieldRowReduce

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

FLINT\`FieldRowReduce\[a, x, opts\] gives {r, pivots}: r the reduced row echelon form of the scalar matrix a over the field K (zero rows last) and pivots its 1-based pivot columns. K and opts as for FLINT\`PolynomialHermiteForm, including "Parameters" -\> {p1, ...} for Q(p1, ...)\[t\]/(mu); x names no variable of a. Computed via FLINT gr\_mat\_rref\_fflu. Returns unevaluated if out of scope.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Protected`.

## References

- Source: [`src/poly/flint_polymat.c`](https://github.com/stblake/mathilda/blob/main/src/poly/flint_polymat.c)
- Specification: [`docs/spec/builtins/flint.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/flint.md)

# ParametricNDSolveValue

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ParametricNDSolveValue[eqns, expr, {t, tmin, tmax}, pars]`**

gives a ParametricFunction pf with pf\[v1, ...\] the value of expr for the solution of eqns with the parameters pars = {p1, ...} (or {{p1, lo, hi}, ...}) set to the numbers v1, ....  Derivative\[..., 1, ...\]\[pf\] is the sensitivity d expr / d pj, from the forward variational equations. PDE ranges and every NDSolve option are accepted.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Protected`.

## References

- Source: [`src/numerical_calculus/ndsolve.c`](https://github.com/stblake/mathilda/blob/main/src/numerical_calculus/ndsolve.c)
- Specification index: [`Mathilda_spec.md`](https://github.com/stblake/mathilda/blob/main/Mathilda_spec.md)
- Tests: [`tests/test_ndsolve_core.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ndsolve_core.c)
- Tests: [`tests/test_ndsolve_discont.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ndsolve_discont.c)

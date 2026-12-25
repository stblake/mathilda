# ParametricNDSolve

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ParametricNDSolve[eqns, u, {t, tmin, tmax}, pars]`**

gives {u -\> pf} with pf\[v1, ...\] the InterpolatingFunction solving eqns with the parameters pars set to v1, ...; a list of functions gives one rule each.  See ParametricNDSolveValue.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Protected`.

## References

- Source: [`src/numerical_calculus/ndsolve.c`](https://github.com/stblake/mathilda/blob/main/src/numerical_calculus/ndsolve.c)
- Specification index: [`Mathilda_spec.md`](https://github.com/stblake/mathilda/blob/main/Mathilda_spec.md)
- Tests: [`tests/test_ndsolve_core.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ndsolve_core.c)

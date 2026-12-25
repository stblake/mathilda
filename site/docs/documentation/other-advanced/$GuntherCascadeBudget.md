# $GuntherCascadeBudget

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

$GuntherCascadeBudget is the CPU-time budget in seconds (default 2) of the GeneralisedGunther stage of the Automatic Integrate cascade, which runs just before Trager on integrands with one radicand. Past it, or on a decline, Trager runs as before; a found answer is then presented under a budget of its own. Infinity removes the budget. An explicit Method -\> "GeneralisedGunther" uses Integrate\`$GeneralisedGuntherBudget.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** none registered.

## References

- Source: [`src/calculus/integrate.c`](https://github.com/stblake/mathilda/blob/main/src/calculus/integrate.c)
- Specification index: [`Mathilda_spec.md`](https://github.com/stblake/mathilda/blob/main/Mathilda_spec.md)

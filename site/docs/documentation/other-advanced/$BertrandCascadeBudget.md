# $BertrandCascadeBudget

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

$BertrandCascadeBudget is the CPU-time budget in seconds (default 10) of the Bertrand stage of the Automatic Integrate cascade, which runs just before Trager on integrands with one square root. Past it, or on a decline, Trager runs as before. Infinity removes the budget. An explicit Method -\> "Bertrand" is unbudgeted.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** none registered.

## References

- Source: [`src/calculus/integrate.c`](https://github.com/stblake/mathilda/blob/main/src/calculus/integrate.c)
- Specification index: [`Mathilda_spec.md`](https://github.com/stblake/mathilda/blob/main/Mathilda_spec.md)

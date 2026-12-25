# $IterationLimit

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`$IterationLimit`**

gives the maximum number of times an expression is re-evaluated before a $IterationLimit::itlim message is issued (4096).

<details>
<summary>Notes</summary>

The value is fixed; assigning to it does not change the limit.

</details>

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** none registered.

## References

**See also:** [$RecursionLimit](../../control-flow/$RecursionLimit/), [Hold](../../expression-information/Hold/), [Throw](../../control-flow/Throw/), [Catch](../../control-flow/Catch/), [Check](../../control-flow/Check/), [FindRoot](../../calculus/FindRoot/), [Do](../../control-flow/Do/), [Quiet](../../control-flow/Quiet/)

- Source: [`src/eval.c`](https://github.com/stblake/mathilda/blob/main/src/eval.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)

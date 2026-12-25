# Indexed

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Indexed[expr, i]`**

or Indexed\[expr, {i, j, ...}\] represents the component of expr with

<details>
<summary>Notes</summary>

indices i, j, ...; it stays symbolic until expr is a List, and then gives that part.

</details>

## Examples

_No verified examples yet for this function._

## Algorithm

indexed.c -- Indexed[expr, {i, j, ...}], an indexed object.

```text
Indexed[x, {i, j}] stands for the component x_(i,j) of x.  It stays symbolic
```

while x is not a List, so it can be differentiated, solved for and replaced like a variable (D[Indexed[x, 1]^2, Indexed[x, 1]] is 2 Indexed[x, {1}]); once x is a List it becomes the part (Indexed[x, {2}] /. x -> {a, b} is b).

Evaluation, as measured against the reference:

```text
  Indexed[expr, i]          a single index is the list {i}
  Indexed[expr, {}]         expr
  Indexed[list, {i, ...}]   takes Part one integer index at a time while the
                            value is a List (packed or not); the first index
                            that is not an integer (a symbol, All) ends the
                            walk and the rest stays indexed:
                            Indexed[{{a, b}, {c, d}}, {1, All}] is
                            Indexed[{a, b}, {All}]
  a zero / non-integer numeric index emits Indexed::ind, an index past the
  end Indexed::partw; the call then stays as entered.
```

An Association (atomic in the reference) is left alone.

```text
Attributes NHoldRest | Protected: N does not touch the indices.  Purely
```

structural, so the packed/NDArray kernel and Compile[] surfaces do not apply; a packed List is indexed straight off its buffer (ndarray_part).

## Implementation notes

**Attributes:** `NHoldRest`, `Protected`.

## References

**See also:** [TeXForm](../../expression-information/TeXForm/), [ReadProtected](../../expression-information/ReadProtected/), [Compile](../../control-flow/Compile/)

- Source: [`src/indexed.c`](https://github.com/stblake/mathilda/blob/main/src/indexed.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_part.c`](https://github.com/stblake/mathilda/blob/main/tests/test_part.c)

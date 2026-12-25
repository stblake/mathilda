# MessageName

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MessageName[sym, "tag"]`**

or sym::tag is the name of a message of the symbol sym; its value is the message text, when one is defined.  sym::usage is the description that ?sym prints.

## Examples (1)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= f::adhoc = "custom note"; f::adhoc
Out[1]= "custom note"
```

## Implementation notes

**Attributes:** `HoldFirst`, `Protected`.

## References

**See also:** [HoldFirst](../../other-advanced/HoldFirst/)

- Source: [`src/message.c`](https://github.com/stblake/mathilda/blob/main/src/message.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_message.c`](https://github.com/stblake/mathilda/blob/main/tests/test_message.c)
- Tests: [`tests/test_nint_battery.c`](https://github.com/stblake/mathilda/blob/main/tests/test_nint_battery.c)
- Tests: [`tests/test_parse.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parse.c)

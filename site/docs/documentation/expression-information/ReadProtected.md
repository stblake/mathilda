# ReadProtected

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ReadProtected`**

is an attribute that prevents values associated with a symbol from being seen: Definition, Information, ?s and ??s show only its attributes, defaults and options. Evaluation, DownValues\[s\] and the other \*Values are unaffected. No Mathilda builtin carries it.

## Examples (2)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= g[x_] := x^2; Options[g] = {opt -> 1}; Default[g] = 7; SetAttributes[g, ReadProtected]; Definition[g] Default[g] = 7 Options[g] = {opt -> 1}
Out[1]= {opt -> 1}

In[2]:= {g[3], DownValues[g]}
Out[2]= {9, {HoldPattern[g[x_]] :> x^2}}
```

## Implementation notes

**Attributes:** `Protected`.

## References

**See also:** [Unprotect](../../assignment-and-rules/Unprotect/), [I](../../mathematical-constants/I/), [Information](../../expression-information/Information/)

- Source: [`src/info.c`](https://github.com/stblake/mathilda/blob/main/src/info.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

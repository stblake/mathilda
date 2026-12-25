# Locked

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Locked`**

is an attribute that prevents the attributes of a symbol from being modified: SetAttributes, ClearAttributes, Attributes\[s\] = ..., Protect, Unprotect, ClearAll, Remove and Block all refuse a Locked symbol. Its values can still be assigned when it is not Protected.

## Examples (3)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= SetAttributes[f, {Listable, Locked}]; SetAttributes[f, Orderless] Attributes::locked: Symbol f is locked.

In[2]:= Attributes[f]
Out[2]= {Listable, Locked}

In[3]:= f[x_] := x + 1; f[2]
Out[3]= 3
```

## Implementation notes

**Attributes:** `Locked`, `Protected`.

## References

**See also:** [SetAttributes](../../expression-information/SetAttributes/), [ClearAttributes](../../expression-information/ClearAttributes/), [Protect](../../assignment-and-rules/Protect/), [Table](../../lists-and-iteration/Table/), [Module](../../scoping-constructs/Module/), [With](../../scoping-constructs/With/), [I](../../mathematical-constants/I/), [List](../../other-advanced/List/)

- Source: [`src/info.c`](https://github.com/stblake/mathilda/blob/main/src/info.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

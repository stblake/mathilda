# NValues

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`NValues[s]`**

gives the list of values N gives s or calls of s, defined by N\[s\] = v, s /: N\[s\] = v or N\[s\[...\], p\_\] := .... NValues\[s\] = {...} replaces them; an N\[s\] rule is listed as N\[s, {MachinePrecision, MachinePrecision}\].

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= N[c0] = 1.25; N[c0, p_] := N[5/4, p]; NValues[c0]
Out[1]= {HoldPattern[N[c0, {MachinePrecision, MachinePrecision}]] :> 1.25, HoldPattern[N[c0, p_]] :> N[5/4, p]}

In[2]:= {N[c0], N[c0, 20]}
Out[2]= {1.25, 1.2500000000000000000}
```

### Applications (7)

A one-argument N value is stored at machine precision

```mathematica
In[3]:= N[c0] = 1.25; N[c0, p_] := N[5/4, p]; NValues[c0]
Out[3]= {HoldPattern[N[c0, {MachinePrecision, MachinePrecision}]] :> 1.25, HoldPattern[N[c0, p_]] :> N[5/4, p]}
```

The precision-pattern rule answers at 20 digits

```mathematica
In[4]:= {N[c0], N[c0, 20]}
Out[4]= {1.25, 1.2500000000000000000}
```

Only N consults the rules

```mathematica
In[5]:= c0 + 1
Out[5]= 1 + c0
```

A rule for calls of a symbol

```mathematica
In[6]:= N[nf[x_], p_] := x/2; NValues[nf]
Out[6]= {HoldPattern[N[nf[x_], p_]] :> x/2}
```

The rule fires through N

```mathematica
In[7]:= N[nf[3]]
Out[7]= 1.5
```

Assigning the list replaces the rules

```mathematica
In[8]:= NValues[c0] = {HoldPattern[N[c0, {MachinePrecision, MachinePrecision}]] :> 9.}; N[c0 + 1]
Out[8]= 10.0
```

Clear removes them

```mathematica
In[9]:= Clear[c0]; NValues[c0]
Out[9]= {}
```

## Implementation notes

**Algorithm.** `builtin_n_values` reads `symtab_get_n_values(name)` for a symbol (or the `SymbolDef` of a string naming one) and lists the chain through `rules_to_list`. The rules are installed by `install_n_value` in `eval.c` when an assignment has an `N[...]` left-hand side (directly, or tagged with `/:`): a one-argument `N[x]` is stored as `N[x, {MachinePrecision, MachinePrecision}]`, the form `N` asks for at machine precision; an explicit precision argument is stored as written.

**Data structures.** A `Rule` linked list in `SymbolDef.n_values`, consulted only by the numericaliser.

**Complexity / limits.** O(number of rules) to list. Ordinary evaluation never consults these rules; only `N` does.

- Set by `N[s] = v`, `s /: N[s] = v`, `N[s, p_] := v` or `N[s[...], p_] := v`.
- A one-argument `N[s] = v` is stored, and listed, as
  `N[s, {MachinePrecision, MachinePrecision}]`, the form `N` asks for at machine
  precision; a rule with an explicit precision pattern is used at every other
  precision.
- Only `N` consults the rules: `s + 1` stays symbolic, `N[s + 1]` uses the value.
- Accepts a symbol or a string naming one; `{}` when there are none.
  Attributes `HoldAll`, `Protected`.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [N](../../arithmetic/N/), [HoldAll](../../expression-information/HoldAll/), [Protected](../../expression-information/Protected/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/assignment-and-rules.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/assignment-and-rules.md)
- Tests: [`tests/test_audit_arithmetic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_arithmetic.c)
- Tests: [`tests/test_upvalues.c`](https://github.com/stblake/mathilda/blob/main/tests/test_upvalues.c)

## Notes & additional examples

### Notes

- `NValues[s]` lists the rules `N` uses for `s` or calls of `s`, set by `N[s] = v`, `s /: N[s] = v`, `N[s, p_] := v` or `N[s[...], p_] := v`.
- A one-argument `N[s] = v` is stored as `N[s, {MachinePrecision, MachinePrecision}]`, so it answers only at machine precision; give a precision-pattern rule to cover other precisions.
- `NValues[s] = {...}` replaces the list and `Clear[s]` removes it. Ordinary evaluation never consults them.
- Attributes: `HoldAll`, `Protected`.

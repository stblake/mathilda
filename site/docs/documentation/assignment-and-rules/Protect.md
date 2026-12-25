# Protect

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Protect[s1, s2, ...]`**

sets the attribute Protected for the named symbols and returns the list of their names. Protect\[{s1, s2, ...}\] accepts a list of specs.

<details>
<summary>Notes</summary>

Protect has attribute HoldAll.

</details>

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (5)

```mathematica
In[1]:= f[x_] := x^2; Protect[f]
Out[1]= {"f"}

In[2]:= f[x_, y_] := x + y
Out[2]= $Failed

In[3]:= Unprotect[f]
Out[3]= {"f"}

In[4]:= Protect[f]; Protect[f]
Out[4]= {}

In[5]:= Check[f[x_] := 0, "refused"]
Out[5]= "refused"
```

### Applications (7)

Returns the names whose Protected attribute was newly set

```mathematica
In[6]:= Protect[foo, bar]
Out[6]= {"foo", "bar"}
```

```mathematica
In[7]:= MemberQ[Attributes[foo], Protected]
Out[7]= True
```

Already protected: nothing changed

```mathematica
In[8]:= Protect[foo]
Out[8]= {}
```

Assignment to a protected symbol emits Set::wrsym

```mathematica
In[9]:= Check[foo = 6, "refused"]
Out[9]= "refused"
```

The value was not assigned

```mathematica
In[10]:= foo
Out[10]= foo
```

A list of specs; strings name symbols

```mathematica
In[11]:= Protect[{"k1", k2}]
Out[11]= {"k2"}
```

```mathematica
In[12]:= Attributes[Protect]
Out[12]= {HoldAll, Protected}
```

## Options & behaviour

**Protected, everywhere it can be written (builtin audit S7, v0.6709).** Every
System symbol that is not a user-settable variable is `Protected` -- `List`,
`Head`, `First`, `Length`, `Append`, `Blank`, `Integer`, `String`, `True`,
`Null`, `Infinity`, the attribute names and the option names among them (an
unprotected `List = 5` turned every list into `5[...]`). Deliberately settable:
the `$`-variables, `MakeBoxes`, `Derivative` and `Default`. Every writer honours
the attribute: `f[] = v` (`Set::write`; a zero-argument left side used to find
no target), `Options[f] = ...` and `Default[f] = ...` (`Set::write`, tag `f`),
`Clear[f]` (`Clear::wrsym`, values kept), `ClearAll[f]` (`ClearAll::wrsym` for a
named symbol; a string pattern skips Protected symbols silently), `f =.`
(`Unset::wrsym`, `$Failed`), and `AppendTo`/`PrependTo` (`Set::wrsym`, the
variable unchanged). `N[x] =.` removes the NValue `N[x] = v` installed.
- A string argument is a `Names` pattern: `Protect["xa*"]` protects every matching symbol and creates none (audit Protect#1, Unprotect#1).

## Implementation notes

**Algorithm.** `builtin_protect` (`src/core.c`) calls the shared driver
`core_protect_unprotect(res, protecting = true)`. That driver walks the argument
list — each spec being a symbol, a string, or a flat `List` of them — and applies
`core_protect_one` to every name. `core_protect_one` does nothing if the symbol
is already `Protected`; otherwise it
sets the `ATTR_PROTECTED` bit and bumps the rule epoch (invalidating the
evaluation cache), returning `true` only when the bit was *newly* set.

The driver collects the names whose state actually changed into a growable
`Expr**` buffer and returns them as a `List` of strings — matching the Wolfram
convention where `Protect` reports exactly what it altered, so re-protecting an
already-protected symbol yields `{}`. The `Protected` attribute is what the
evaluator and `Set` consult to refuse redefinition of a symbol.

**Attributes & limits.** `Protect` carries `HoldAll | Protected`, so its
arguments reach the handler as unevaluated symbol names. Assigning to a protected
symbol emits `Set::wrsym` / `SetDelayed::wrsym` through the message funnel, so
`Check` sees the refusal. `Protected` is the only sealing attribute (since
v0.301), and `Unprotect` always lifts it.

- Both have attributes `{HoldAll, Protected}` and hold their arguments.
- A `Locked` symbol's protection cannot change: `Protect[s]` and `Unprotect[s]`
  return `{}` with `Protect::locked` (the tag is `Protect` for both, as in the
  reference). `Unprotect[List]`, `Unprotect[True]` and the other Locked
  builtins are refused this way (issue #170).
- The typical sequence for adding rules to an existing symbol is
  `Unprotect[f]; definition; Protect[f]`.
- This applies to builtins too: `Unprotect[Sin]` really removes `Protected`, so
  `Attributes[Sin]` is `{Listable, NumericFunction}` and `Sin[x] = ...` is
  accepted until `Protect[Sin]`. `SetAttributes`/`ClearAttributes` change a
  builtin's attributes in the same way (issue #103).

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [Unprotect](../../assignment-and-rules/Unprotect/), [Names](../../expression-information/Names/), [Locked](../../expression-information/Locked/), [SetAttributes](../../expression-information/SetAttributes/), [ClearAttributes](../../expression-information/ClearAttributes/), [List](../../other-advanced/List/), [Head](../../structural-manipulation/Head/), [First](../../data-structures/First/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/assignment-and-rules.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/assignment-and-rules.md)
- Tests: [`tests/test_audit_assignment_and_rules.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_assignment_and_rules.c)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_audit_protected.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_protected.c)
- Tests: [`tests/test_clearall_remove_protect.c`](https://github.com/stblake/mathilda/blob/main/tests/test_clearall_remove_protect.c)

## Notes & additional examples

### Notes

- `Protect[s1, s2, ...]` sets the `Protected` attribute on each symbol. That is
  what `Set`, `SetDelayed`, `Unset`, `ClearAll`, `Remove` and `SetAttributes`
  consult before changing a symbol.
- It returns the names, as strings, whose state actually changed, so protecting
  an already-protected symbol gives `{}`.
- Arguments may be symbols, strings, or a flat list of them. `HoldAll | Protected`.
- Every built-in carries `Protected`, and `Unprotect` always lifts it. No
  attribute seals a symbol permanently (since v0.301).
- See also: `Unprotect`, `Attributes`, `SetAttributes`.

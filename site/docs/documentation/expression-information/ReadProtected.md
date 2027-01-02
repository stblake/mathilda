# ReadProtected

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ReadProtected`**

is an attribute that prevents values associated with a symbol from being seen: Definition, Information, ?s and ??s show only its attributes, defaults and options. Evaluation, DownValues\[s\] and the other \*Values are unaffected. No Mathilda builtin carries it.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= g[x_] := x^2; Options[g] = {opt -> 1}; Default[g] = 7; SetAttributes[g, ReadProtected]; Definition[g] Default[g] = 7 Options[g] = {opt -> 1}
Out[1]= {opt -> 1}

In[2]:= {g[3], DownValues[g]}
Out[2]= {9, {HoldPattern[g[x_]] :> x^2}}
```

### Applications (5)

The rule is not shown

```mathematica
In[3]:= g[x_] := x^2; SetAttributes[g, ReadProtected]; Definition[g]
Out[3]= Attributes[g] = {ReadProtected}
```

Evaluation is not affected

```mathematica
In[4]:= g[3]
Out[4]= 9
```

The rules can still be read as an expression

```mathematica
In[5]:= DownValues[g]
Out[5]= {HoldPattern[g[x_]] :> x^2}
```

Visible again

```mathematica
In[6]:= ClearAttributes[g, ReadProtected]; Definition[g]
Out[6]= g[x_] := x^2
```

Typical for a finished package function

```mathematica
In[7]:= h[x_] := x + 1; SetAttributes[h, {Protected, ReadProtected}]; Definition[h]
Out[7]= Attributes[h] = {Protected, ReadProtected}
```

## Implementation notes

**What it is.** An attribute name that `string_to_attribute` in `src/attr.c` maps to the flag
`ATTR_READPROTECTED`.

**Where it is read.** In one place: `print_definition_body` in `src/print.c`, which writes the text of
`Definition[s]` and the long form of `Information[s]`. If the flag is set, the own-, down-, up-,
sub-, N- and format values are left out. Attributes, default values and options are
printed as usual.

The evaluator and the functions that return rules as expressions, such as `DownValues` and
`OwnValues`, do not test the flag. `DumpSave` saves the definitions of such a symbol like any
other.

**Attributes:** `Protected`.

## References

**See also:** [Unprotect](../../assignment-and-rules/Unprotect/), [I](../../mathematical-constants/I/), [Information](../../expression-information/Information/), [DumpSave](../../file-io/DumpSave/)

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

`ReadProtected` is an attribute. `Definition[s]`, `?s` and `??s` then show the usage message, the
attributes, the default values and the options of `s`, but not its rules. It keeps long
definitions off the screen. It is not a security measure: `DownValues[s]` and the related
functions still return the rules. No builtin Mathilda symbol has it.

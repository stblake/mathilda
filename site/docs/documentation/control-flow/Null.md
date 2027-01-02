# Null

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Null`**

is the value of an expression that has no result to show, such as a; or Do\[...\]. It is not displayed when it is the whole result.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

A trailing semicolon and a loop both give Null

```mathematica
In[1]:= {x = 3;, Do[x++, {2}], x}
Out[1]= {Null, Null, 5}
```

So do an If without a matching branch, and Print

```mathematica
In[2]:= {If[1 > 2, "yes"], Print["side effect"]}
Out[2]= {Null, Null}
```

The semicolon adds it

```mathematica
In[3]:= FullForm[Hold[a;]]
Out[3]= Hold[CompoundExpression[a, Null]]
```

An empty place in a list is read as Null

```mathematica
In[4]:= {1, , 2}
Out[4]= {1, Null, 2}
```

It is an ordinary symbol

```mathematica
In[5]:= Head[Null]
Out[5]= Symbol
```

```mathematica
In[6]:= DeleteCases[{1, Null, 2, Null}, Null]
Out[6]= {1, 2}
```

A forgotten last branch shows up in the result

```mathematica
In[7]:= f[n_] := If[n > 0, n]; Map[f, {3, -1, 4}]
Out[7]= {3, Null, 4}
```

Testing for it

```mathematica
In[8]:= f[-1] === Null
Out[8]= True
```

```mathematica
In[9]:= Attributes[Null]
Out[9]= {Protected}
```

## Implementation notes

**What it is.** `Null` is an ordinary symbol with no value and no C handler, interned as `SYM_Null`. The table in `attr.c` gives it `Protected`.

**Who produces it.** The parser puts it after a trailing `;` and into empty places between commas. Builtins that work by side effect return `expr_new_symbol(SYM_Null)`: `Do`, `For` and `While` in `iter.c`, `Print`, `Clear`, `Label`, `If` without a matching branch, and an empty `CompoundExpression`. Inside the C code a returned `NULL` pointer is something else: it means that the builtin could not evaluate the call.

**Who reads it.** The session loop in `repl.c` stores the value in `Out[n]` and then checks for the symbol; if it is there, nothing is printed. `Function[Null, body, attributes]` uses it in the place of the parameter list to say that the body uses slots.

**Attributes:** `Protected`.

## References

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)

## Notes & additional examples

### Notes

- `Null` is the value of an expression that is evaluated for its effect. An interactive session does not display a result that is `Null`, but `Out[n]` still holds it.
- Inside another expression it is shown like any symbol.
- It is not an empty list and not zero: `Length[{Null}]` is 1 and `Null + 1` stays as it is.
- Attributes: `Protected`.

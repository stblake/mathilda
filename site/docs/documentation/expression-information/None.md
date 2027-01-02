# None

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`None`**

is a setting that turns an option off or says that there is nothing of the kind, as in PlotLegends -\> None.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

Options that are off unless you set them

```mathematica
In[1]:= Options[Plot, {PlotLegends, Filling}]
Out[1]= {PlotLegends -> None, Filling -> None}
```

Drop no rows and one column

```mathematica
In[2]:= Drop[{{a, b, c}, {d, e, f}}, None, 1]
Out[2]= {{b, c}, {e, f}}
```

Take no rows

```mathematica
In[3]:= Take[{{a, b, c}, {d, e, f}}, None, 1]
Out[3]= {}
```

As a default in your own function

```mathematica
In[4]:= f[x_, OptionsPattern[{Label -> None}]] := If[OptionValue[Label] === None, x, OptionValue[Label] -> x]; {f[3], f[3, Label -> "n"]}
Out[4]= {3, "n" -> 3}
```

Here None means that no message is suppressed

```mathematica
In[5]:= Check[Quiet[1/0, None], "message seen"]
Out[5]= "message seen"
```

## Implementation notes

**What it is.** A plain symbol with the attribute `Protected`, from the table `builtin_attrs` in
`src/attr.c`. It has no value; functions compare their arguments and option values with the
interned name `SYM_None`.

**Who reads it.** `src/list/take_drop.c` takes or drops nothing at a level given as `None`. The quiet
frames in `src/message.c` treat it as an empty set of messages. In
`src/graphics/plot_common.c` it switches off legends, fillings and scaling functions. In
`src/numerical_calculus/nint_options.c` it turns off the handler for singular endpoints. The
option table in `src/options_builtin.c` uses it as the default of the monitor options and of most
graphics decorations.

**Attributes:** `Protected`.

## References

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

`None` is a symbol without a value. As an option setting it turns a feature off, as in
`PlotLegends -> None` or `EvaluationMonitor -> None`. In specifications it means "nothing", the
opposite of `All`. It is different from `Null`, which is the result of an expression that returns
nothing, and from `False`, which is used for options that are either on or off.

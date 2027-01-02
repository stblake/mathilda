# OptionsPattern

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`OptionsPattern[]`**

is a pattern for a sequence of options (zero or more rules), whose values OptionValue gives in the right-hand side.

**`OptionsPattern[f]`**

takes the defaults from Options\[f\].

**`OptionsPattern[{opt1 -> val1, ...}]`**

takes them from an explicit list.

## Examples (13)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= Options[g] = {a -> 1, b -> 2}; g[OptionsPattern[]] := {OptionValue[a], OptionValue[b]} {g[], g[a -> 17], g[{a -> 3, b -> 4}]}
```

### Applications (12)

No option given: the defaults are used

```mathematica
In[2]:= Options[draw] = {"Size" -> 10, "Color" -> "black"}; draw[x_, OptionsPattern[]] := {x, OptionValue["Size"], OptionValue["Color"]}; draw[a]
Out[2]= {a, 10, "black"}
```

```mathematica
In[3]:= draw[a, "Size" -> 20]
Out[3]= {a, 20, "black"}
```

In any order

```mathematica
In[4]:= draw[a, "Color" -> "red", "Size" -> 5]
Out[4]= {a, 5, "red"}
```

A list of options works as well

```mathematica
In[5]:= draw[a, {"Size" -> 7}]
Out[5]= {a, 7, "black"}
```

Of two equal options the first counts

```mathematica
In[6]:= draw[a, "Size" -> 1, "Size" -> 2]
Out[6]= {a, 1, "black"}
```

An argument that is not an option does not match, so the call stays

```mathematica
In[7]:= draw[a, b]
Out[7]= draw[a, b]
```

Changing a default

```mathematica
In[8]:= SetOptions[draw, "Size" -> 12]; draw[a]
Out[8]= {a, 12, "black"}
```

Defaults written in the pattern itself

```mathematica
In[9]:= power[x_, OptionsPattern[{"Exponent" -> 2}]] := x^OptionValue["Exponent"]; {power[3], power[3, "Exponent" -> 4]}
Out[9]= {9, 81}
```

With a name the options can be passed on

```mathematica
In[10]:= frame[x_, opts : OptionsPattern[]] := {"frame", draw[x, opts]}; frame[a, "Color" -> "blue"]
Out[10]= {"frame", {a, 12, "blue"}}
```

```mathematica
In[11]:= MatchQ[{"a" -> 1, "b" :> 2}, {OptionsPattern[]}]
Out[11]= True

In[12]:= MatchQ[{}, {OptionsPattern[]}]
Out[12]= True

In[13]:= Attributes[OptionsPattern]
Out[13]= {Protected}
```

## Implementation notes

**What it is.** `OptionsPattern` is a pattern object without a C handler. It matches any number of neighbouring arguments that are options.

**What reads it.** `mai_options_seq` in `match.c` counts how many arguments, starting from the current one, are rules, delayed rules or lists of them. It tries to take them all first and then fewer, down to none, until the rest of the pattern matches. The matched options are stored in the bindings together with the source of the defaults: the head of the call, or the argument of `OptionsPattern`.

When a rule is applied, each `OptionValue[name]` on its right-hand side, or in a condition, is completed with this information (`optionvalue_inject_context`). It then looks for the name among the matched options and after that among the defaults. Names are compared as strings, so the option `Size` and `"Size"` are the same.

**Limits.** `OptionValue` works only where the right-hand side of the rule contains it; a function called from there has to be given the options. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [OptionQ](../../assignment-and-rules/OptionQ/), [List](../../lists-and-iteration/List/), [Options](../../assignment-and-rules/Options/), [OptionValue](../../assignment-and-rules/OptionValue/), [True](../../control-flow/True/), [Orderless](../../expression-information/Orderless/), [SetAttributes](../../expression-information/SetAttributes/)

- Source: [`src/match.c`](https://github.com/stblake/mathilda/blob/main/src/match.c)
- Specification: [`docs/spec/builtins/pattern-matching.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/pattern-matching.md)
- Tests: [`tests/test_condition_downvalue.c`](https://github.com/stblake/mathilda/blob/main/tests/test_condition_downvalue.c)
- Tests: [`tests/test_dispatch_slot_keys.c`](https://github.com/stblake/mathilda/blob/main/tests/test_dispatch_slot_keys.c)
- Tests: [`tests/test_eval.c`](https://github.com/stblake/mathilda/blob/main/tests/test_eval.c)
- Tests: [`tests/test_feyncalc_round12.c`](https://github.com/stblake/mathilda/blob/main/tests/test_feyncalc_round12.c)

## Notes & additional examples

### Notes

- `OptionsPattern[]` matches a sequence of options: rules, delayed rules, or lists of them. The sequence may be empty.
- On the right-hand side `OptionValue["name"]` gives the value from the call, or else the default from `Options[f]`.
- `OptionsPattern[{name -> default, ...}]` and `OptionsPattern[g]` take the defaults from the list or from `Options[g]`.
- The names are not checked: an unknown option is matched and ignored.
- Attributes: `Protected`.

# Automatic

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Automatic`**

is the setting of an option that is to be chosen by the function itself.

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (4)

Many options are Automatic unless you set them

```mathematica
In[1]:= Options[FindRoot, {Method, Jacobian}]
Out[1]= {Method -> Automatic, Jacobian -> Automatic}
```

The same as leaving the option out

```mathematica
In[2]:= FindRoot[Cos[x] - x, {x, 1}, Method -> Automatic]
Out[2]= {x -> 0.739085}
```

Other options keep the setting Automatic

```mathematica
In[3]:= SetOptions[Simplify, TimeConstraint -> 20]; Options[Simplify, ComplexityFunction]
Out[3]= {ComplexityFunction -> Automatic}
```

A computed default in your own function

```mathematica
In[4]:= grid[n_, OptionsPattern[{Spacing -> Automatic}]] := With[{s = OptionValue[Spacing]}, Range[0, 1, If[s === Automatic, 1/n, s]]]; {grid[4], grid[4, Spacing -> 1/2]}
Out[4]= {{0, 1/4, 1/2, 3/4, 1}, {0, 1/2, 1}}
```

## Implementation notes

**What it is.** A plain symbol with the attribute `Protected`, from the table `builtin_attrs` in
`src/attr.c`. It has no value and no builtin function. There is no common mechanism behind it:
each option parser compares the setting with the interned name `SYM_Automatic` and then makes its
own choice.

**Examples.** `src/linalg/linsolve.c` selects the solver from the kind of matrix when `Method` is
`Automatic`. `src/nc_accuracy.c` turns an `Automatic` accuracy or precision goal into a number of digits
that depends on the working precision. The graphics code computes a plot range from the
sampled points. The defaults themselves are listed in `src/options_builtin.c`, which is what
`Options[f]` shows.

**Attributes:** `Protected`.

## References

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_limit.c`](https://github.com/stblake/mathilda/blob/main/tests/test_limit.c)
- Tests: [`tests/test_nlimit.c`](https://github.com/stblake/mathilda/blob/main/tests/test_nlimit.c)
- Tests: [`tests/test_option_defaults.c`](https://github.com/stblake/mathilda/blob/main/tests/test_option_defaults.c)

## Notes & additional examples

### Notes

`Automatic` is a symbol without a value. As an option setting it asks the function to choose: a
method suited to the input, a plot range that fits the data, or an accuracy goal derived from the
working precision. What it stands for is described on the page of each function. Giving
`opt -> Automatic` explicitly is useful to undo a default that was changed with `SetOptions`.

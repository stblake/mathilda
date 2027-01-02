# Method

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Method`**

is an option that names the algorithm a function is to use, as in Integrate\[f, x, Method -\> "RischNorman"\] or NIntegrate\[..., Method -\> "MonteCarlo"\]. The usual default is Automatic. The page of each function lists its methods.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

A rule suited to a singular endpoint

```mathematica
In[1]:= NIntegrate[1/Sqrt[x], {x, 0, 1}, Method -> "DoubleExponential"]
Out[1]= 2.0
```

Find a root without derivatives

```mathematica
In[2]:= FindRoot[x^2 - 2, {x, 1}, Method -> "Secant"]
Out[2]= {x -> 1.41421}
```

For a symmetric positive definite matrix

```mathematica
In[3]:= LinearSolve[{{2., 1.}, {1., 3.}}, {3., 5.}, Method -> "Cholesky"]
Out[3]= {0.8, 1.4}
```

Use only the algorithm for rational functions

```mathematica
In[4]:= Integrate[1/(x^3 + 1), x, Method -> "BronsteinRational"]
Out[4]= ArcTan[(-1 + 2 x)/Sqrt[3]]/Sqrt[3] + 1/3 Log[1 + x] - 1/6 Log[1 - x + x^2]
```

A direct search

```mathematica
In[5]:= NMinimize[(x - 1)^2, x, Method -> "NelderMead"]
Out[5]= {0.0, {x -> 1.0}}
```

In your own function

```mathematica
In[6]:= mean[v_, OptionsPattern[{Method -> Automatic}]] := If[OptionValue[Method] === "Geometric", Times @@ v^(1/Length[v]), Total[v]/Length[v]]; {mean[{2, 8}], mean[{2, 8}, Method -> "Geometric"]}
Out[6]= {5, 4}
```

## Implementation notes

**What it is.** An option name: a plain symbol with the attribute `Protected`. It has no value and no
function of its own, and there is no table of all methods. Each function parses the setting
itself and compares it with its own list of names.

**Examples.** `method_from_string` in `src/calculus/integrate.c` maps about fifty names to the
algorithms of `Integrate`. `src/numerical_calculus/nint_options.c` reads the rules and suboptions of
`NIntegrate`, and `src/linalg/linsolve.c` the solvers of `LinearSolve`. `src/common.c` has small
helpers that recognise a `Method` rule among the arguments.

**Defaults.** `src/options_builtin.c` registers `Method -> Automatic` for most of these functions, so
that `Options[f]` shows it.

**Attributes:** `Protected`.

## References

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

`Method` is the option that selects an algorithm. Its value is `Automatic`, the usual default, or
the name of a method as a string. Some functions also accept a list
`{"name", subopt -> value, ...}` with settings for that method. The names are different for
each function and are listed on its page. With a name that the function does not know, the call
stays unevaluated.

`Automatic` is the right choice in most cases. Choose a method to use a known property of the
problem, to compare algorithms, or to check a result by independent means.

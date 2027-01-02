### Worked examples

```mathematica
In[1]:= NIntegrate[1/Sqrt[x], {x, 0, 1}, Method -> "DoubleExponential"]  (* A rule suited to a singular endpoint *)
In[2]:= FindRoot[x^2 - 2, {x, 1}, Method -> "Secant"]  (* Find a root without derivatives *)
In[3]:= LinearSolve[{{2., 1.}, {1., 3.}}, {3., 5.}, Method -> "Cholesky"]  (* For a symmetric positive definite matrix *)
In[4]:= Integrate[1/(x^3 + 1), x, Method -> "BronsteinRational"]  (* Use only the algorithm for rational functions *)
In[5]:= NMinimize[(x - 1)^2, x, Method -> "NelderMead"]  (* A direct search *)
In[6]:= mean[v_, OptionsPattern[{Method -> Automatic}]] := If[OptionValue[Method] === "Geometric", Times @@ v^(1/Length[v]), Total[v]/Length[v]]; {mean[{2, 8}], mean[{2, 8}, Method -> "Geometric"]}  (* In your own function *)
```

### Notes

`Method` is the option that selects an algorithm. Its value is `Automatic`, the usual default, or
the name of a method as a string. Some functions also accept a list
`{"name", subopt -> value, ...}` with settings for that method. The names are different for
each function and are listed on its page. With a name that the function does not know, the call
stays unevaluated.

`Automatic` is the right choice in most cases. Choose a method to use a known property of the
problem, to compare algorithms, or to check a result by independent means.

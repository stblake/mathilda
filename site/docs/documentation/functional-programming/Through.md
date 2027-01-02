# Through

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Through[p[f1, f2, ...][x1, x2, ...]]`**

distributes the trailing argument list across the inner functions, giving p\[f1\[x1, x2, ...\], f2\[x1, x2, ...\], ...\].

**`Through[expr, h]`**

distributes only when the outer head equals h.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= Through[{f, g, h}[x]]
Out[1]= {f[x], g[x], h[x]}

In[2]:= Through[(f + g)[x, y]]
Out[2]= f[x, y] + g[x, y]
```

### Applications (3)

```mathematica
In[3]:= Through[(f + g)[x]]
Out[3]= f[x] + g[x]

In[4]:= Through[{Sin, Cos, Tan}[Pi/4]]
Out[4]= {1/Sqrt[2], 1/Sqrt[2], 1}

In[5]:= f[x_] := x^2; g[x_] := x + 1; Through[(f + g)[3]]
Out[5]= 13
```

## Options & behaviour

- `Through[expr, h]` applies only when the head of `expr` is `h[...]`; otherwise `expr` is returned unchanged (audit Through#2).

## Implementation notes

**Algorithm.** `builtin_through` implements `Through[p[f1,f2,...][x,y,...]] ->
p[f1[x,y,...], f2[x,y,...], ...]`: it threads the argument tuple of the outer
call through each operator sitting in the (compound) head. For the one-argument
form it requires the head itself to be a function `p[f1,...]`; it builds each
`fi[args...]`, evaluates it, and reassembles under `p`. The optional second
argument `h` restricts the rewrite to heads equal to `h`: `transform_head`
recurses through the head structure, applying the threading only at sub-heads
whose head matches `h` (via `expr_eq`) and copying everything else.

Whenever a transformation actually happened the rebuilt expression is passed
through `evaluate()` so the inner `fi[...]` calls take effect; if nothing matched
the original expression is returned unchanged (`transformed` flag). Atoms are
returned by `expr_copy`.

**Data structures.** `Expr`-tree manipulation only; each inner call is built with
`expr_new_function` over copied argument arrays.

- `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- Source: [`src/funcprog.c`](https://github.com/stblake/mathilda/blob/main/src/funcprog.c)
- Specification: [`docs/spec/builtins/functional-programming.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/functional-programming.md)
- Tests: [`tests/test_audit_functional_programming.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_functional_programming.c)
- Tests: [`tests/test_cyclotomic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_cyclotomic.c)
- Tests: [`tests/test_funcprog_through.c`](https://github.com/stblake/mathilda/blob/main/tests/test_funcprog_through.c)
- Tests: [`tests/test_ndsolve_rk.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ndsolve_rk.c)

## Notes & additional examples

### Notes

`Through[p[f1, f2, ...][x]]` distributes the trailing arguments across each inner
operator, producing `p[f1[x], f2[x], ...]`. With `p = Plus` it turns a sum of
functions into a function of a point — so once `f` and `g` are defined,
`Through[(f + g)[3]]` evaluates `f[3] + g[3]`. Applying it to a list of heads
(`{Sin, Cos, Tan}`) evaluates all of them at the same argument at once.
`Through[expr, h]` distributes only when the outer head equals `h`.

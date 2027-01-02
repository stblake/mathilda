# Head

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Head[expr]`**

gives the head of expr.

**`Head[expr, h]`**

wraps the result with h, i.e. returns h\[Head\[expr\]\].

<details>
<summary>Notes</summary>

For atoms, Head returns Integer, Real, Rational, Complex, Symbol, or String (an integer of any size is an Integer); for a compound expression f\[...\], Head returns f.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= Head[f[x]]
Out[1]= f

In[2]:= Head[3/4]
Out[2]= Rational

In[3]:= Head[a + b, f]
Out[3]= f[Plus]
```

### Applications (8)

The symbol applied as the head

```mathematica
In[4]:= Head[f[x]]
Out[4]= f
```

A list is List[...] internally

```mathematica
In[5]:= Head[{1, 2, 3}]
Out[5]= List
```

An atom reports its type name

```mathematica
In[6]:= Head[3/4]
Out[6]= Rational
```

The two-argument form wraps the result in f

```mathematica
In[7]:= Head[a + b, f]
Out[7]= f[Plus]
```

A head can itself be an expression

```mathematica
In[8]:= Head[f[x][y]]
Out[8]= f[x]
```

Heads of the basic kinds of object

```mathematica
In[9]:= Map[Head, {1, 2.5, 3/4, 1 + I, "text", x, a -> b}]
Out[9]= {Integer, Real, Rational, Complex, String, Symbol, Rule}
```

Quotients are products and differences are sums internally

```mathematica
In[10]:= {Head[a/b], Head[a - b]}
Out[10]= {Times, Plus}
```

The pattern _h matches expressions with head h

```mathematica
In[11]:= Cases[{1, 2.5, x, "text", 3}, _Integer]
Out[11]= {1, 3}
```

## Implementation notes

**Algorithm.** `builtin_head` calls `expr_head`, which returns the head of a compound expression (itself any expression, as `f[x]` is for `f[x][y]`) and a type symbol for an atom: `Integer` for integers of any size, `Real` for machine and arbitrary-precision numbers, `Rational`, `Complex`, `String`, `Symbol`, and `List` or `NDArray` for an array stored in a buffer, depending on how the array presents itself. `Head[expr, h]` wraps the answer as `h[Head[expr]]` and leaves the evaluator to apply `h`.

**Complexity / limits.** Constant time; a packed array is not unpacked. The argument is evaluated first, so `Head[1 + 1]` is `Integer`; use `Head[Unevaluated[1 + 1]]` for the head before evaluation. Calls with no argument or more than two stay unevaluated. Attribute: `Protected`.

- For functions, returns the symbol or expression acting as the head.
- For atoms, returns the symbolic type name: `Integer`, `Real`, `Rational`, `Complex`, `Symbol`, or `String`.
- The raw objects return their own heads: `SparseArray`, `NDArray` (`List` for
  a packed list), and `CompiledFunction` for the object `Compile` returns
  (v0.6060; before, `Head` stayed unevaluated on it).

**Attributes:** `Protected`.

## References

**See also:** [Integer](../../expression-information/Integer/), [Real](../../expression-information/Real/), [Rational](../../arithmetic/Rational/), [Complex](../../arithmetic/Complex/), [Symbol](../../expression-information/Symbol/), [String](../../string-operations/String/), [SparseArray](../../data-structures/SparseArray/), [NDArray](../../linear-algebra/NDArray/)

- Source: [`src/part.c`](https://github.com/stblake/mathilda/blob/main/src/part.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_adversarial_regressions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_adversarial_regressions.c)
- Tests: [`tests/test_airybi.c`](https://github.com/stblake/mathilda/blob/main/tests/test_airybi.c)
- Tests: [`tests/test_alg_curves_modp.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_modp.c)

## Notes & additional examples

### Notes

`Head[expr]` returns the top-level wrapper via `expr_head`: the applied symbol or
expression for a function (`f` for `f[x]`, `Plus` for `a + b`, `List` for a
list), and the type symbol for an atom — `Integer`, `Real`, `Rational`,
`Complex`, `Symbol`, or `String`. The two-argument form `Head[expr, h]` returns
`h[Head[expr]]`, leaving the outer application for the evaluator to reduce. Head
extraction is also what `expr[[0]]` and `Extract[expr, {0}]` perform.

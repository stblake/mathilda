# NonCommutativeMultiply

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

a \*\* b \*\* c or NonCommutativeMultiply\[a, b, c\] is a general associative, but non-commutative, form of multiplication. Instances are automatically flattened (it has attribute Flat), but no other simplification is performed: a\*\*b is not reordered to b\*\*a, 0\*\*a and 1\*\*a stay as given, and Expand / Simplify do not operate on it. Use it as a generalization of ordinary multiplication for special mathematical objects (e.g. composition in an algebra of differential operators).

## Examples (16)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (6)

```mathematica
In[1]:= a ** b ** c
Out[1]= a ** b ** c

In[2]:= a ** (b ** c) == (a ** b) ** c
Out[2]= True

In[3]:= {a*b == b*a, a**b == b**a}
Out[3]= {True, a ** b == b ** a}

In[4]:= {0 ** a, 1 ** a}
Out[4]= {0 ** a, 1 ** a}
```

A rule fires on any contiguous run

```mathematica
In[5]:= x ** y ** z /. y ** z -> w
Out[5]= x ** w
```

```mathematica
In[6]:= op /: op[i_] ** op[j_] := op[i + j]; x ** op[1] ** op[2]
Out[6]= x ** op[3]
```

### Applications (10)

Associative: nested products are flattened

```mathematica
In[7]:= a ** (b ** c)
Out[7]= a ** b ** c
```

Into one flat call

```mathematica
In[8]:= FullForm[(a ** b) ** c]
Out[8]= NonCommutativeMultiply[a, b, c]
```

Not commutative

```mathematica
In[9]:= a ** b === b ** a
Out[9]= False
```

No other simplification: zeros, ones, numbers and a single argument are all kept

```mathematica
In[10]:= {0 ** a, 1 ** a, 2 ** 3, NonCommutativeMultiply[a]}
Out[10]= {0 ** a, 1 ** a, 2 ** 3, NonCommutativeMultiply[a]}
```

Binds tighter than Times and looser than Power

```mathematica
In[11]:= FullForm[a b ** c^2]
Out[11]= Times[a, NonCommutativeMultiply[b, Power[c, 2]]]
```

A rule for two operands rewrites a leading pair inside a longer product

```mathematica
In[12]:= u ** u ** u ** v /. u ** u -> 1
Out[12]= 1 ** u ** v
```

The product is Protected, so new rules go on the operands as UpValues; this one folds the whole product

```mathematica
In[13]:= op /: op[i_] ** op[j_] := op[i + j]; op[1] ** op[2] ** op[3]
Out[13]= op[6]
```

The leading pair is merged and x is kept

```mathematica
In[14]:= op[1] ** op[2] ** x
Out[14]= op[3] ** x
```

Limitation: a matching pair that is not at the start is not rewritten

```mathematica
In[15]:= x ** op[1] ** op[2]
Out[15]= x ** op[3]
```

Replace the head to get an ordinary product

```mathematica
In[16]:= x ** y ** z /. NonCommutativeMultiply -> Times
Out[16]= x y z
```

## Options & behaviour

Behaviour is added with rules (UpValues on the operands are the usual way). Being
`Flat`, a rule on `**` matches a contiguous, in-order run of operands anywhere in a
longer product, leftmost first; see *Rules on Flat heads* in
[assignment-and-rules.md](../assignment-and-rules/index.md).

## Implementation notes

**Semantics.** `NonCommutativeMultiply` is a purely structural head with no C builtin. Its behaviour comes from its attributes, `Flat`, `OneIdentity` and `Protected`, set in the static table in `src/attr.c`. `Flat` makes the evaluator splice nested `**` calls into one flat call. No other rewriting is done: arguments are not reordered (it is not `Orderless`), numbers are not combined, and identities such as `0 ** a` or `1 ** a` are not applied. A one-argument `NonCommutativeMultiply[a]` stays as it is, because `OneIdentity` only affects pattern matching.

**Parsing and printing.** `src/parse.c` lexes `**` as `OP_NONCOMMULT` at precedence 5900. That is tighter than `.` (`Dot`) and `*` (`Times`) and looser than `^`, so `a b ** c^2` is `Times[a, NonCommutativeMultiply[b, Power[c, 2]]]`. Runs of `**` are flattened when the expression is parsed. `print_standard` prints two or more arguments as infix `a ** b ** c`, and other arities in `FullForm` style.

**Rules and limits.** Since the head is `Flat`, `match_flat_leftover` (`src/match.c`) lets a rule written for two operands rewrite part of a longer product and keep the rest. The head is not `Orderless`, so the matched operands must form a leading run (`op[1] ** op[2] ** x` is rewritten, `x ** op[1] ** op[2]` is not). Its `Protected` bit comes from the static attribute table, which `Unprotect` does not override, so new behaviour is attached through UpValues on the operands (`op /: op[i_] ** op[j_] := ...`) rather than DownValues on `**`. It has no packed-array, NDArray or `Compile[]` path; `**` is symbolic only.

- Attributes `Flat`, `OneIdentity`, `Protected`.
- Instances are automatically flattened (`a ** (b ** c)` and `(a ** b) ** c`
  both become `NonCommutativeMultiply[a, b, c]`), **but no other simplification
  is performed**: arguments are not reordered (`a ** b` stays distinct from
  `b ** a`), `0 ** a` and `1 ** a` are left as given, and `Expand` / `Simplify`
  / `FullSimplify` do not operate on expressions containing it.
- `NonCommutativeMultiply[a]` (one argument) stays unevaluated — unlike
  `Times[a]`, which reduces to `a`.
- Precedence binds tighter than `*` (`Times`) and `.` (`Dot`), and looser than
  `^` (`Power`): `a ** b ^ c` is `a ** (b^c)`, `a b ** c` is `a (b ** c)`.
- No new numeric fast path: `**` is a purely symbolic/structural head, so it has
  no packed/NDArray or `Compile[]` lowering.

**Attributes:** `Flat`, `OneIdentity`, `Protected`.

## References

**See also:** [Flat](../../expression-information/Flat/), [OneIdentity](../../expression-information/OneIdentity/), [Protected](../../expression-information/Protected/), [Expand](../../algebra/Expand/), [Simplify](../../simplification/Simplify/), [FullSimplify](../../simplification/FullSimplify/), [Times](../../arithmetic/Times/), [Dot](../../linear-algebra/Dot/)

- Source: [`src/parse.c`](https://github.com/stblake/mathilda/blob/main/src/parse.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_noncommutativemultiply.c`](https://github.com/stblake/mathilda/blob/main/tests/test_noncommutativemultiply.c)
- Tests: [`tests/test_parse.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parse.c)

## Notes & additional examples

### Notes

- A general associative, non-commutative product with no built-in rules. Attributes `{Flat, OneIdentity, Protected}`: only flattening happens automatically, and `NonCommutativeMultiply[a]` is not reduced to `a` (unlike `Times[a]`).
- `Expand`, `Simplify` and `D` do not distribute over it. `Expand[(a + b) ** c]` is unchanged. Write the algebra's rules (linearity, commutation relations) yourself.
- Differences from Mathematica: `Unprotect[NonCommutativeMultiply]` has no effect, because the Protected bit comes from the static attribute table, so DownValues on `**` are refused with `SetDelayed::wrsym`. Attach rules to the operands with `/:` or `^:=` instead. Also, because the head is not `Orderless`, a rule matches only a leading run of operands, so an interior pair is not rewritten.
- Precedence: `^` > `**` > `.` > `*`. So `a ** b^c` is `a ** (b^c)` and `a b ** c` is `a (b ** c)`.
- It is symbolic only, with no packed-array, NDArray or `Compile[]` path.
- See also: `Times`, `Dot`, `Flat`, `OneIdentity`, `TagSetDelayed`.

# BooleanTable

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BooleanTable[expr, {a1, ..., an}]`**

gives the list of values of expr for the 2^n assignments of True/False to the ai, in the order of Tuples\[{True, False}, n\].

**`BooleanTable[expr]`**

uses the Boolean variables of expr in canonical order. HoldAll.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

The values for True True, True False, False True, False False

```mathematica
In[1]:= BooleanTable[a && b, {a, b}]
Out[1]= {True, False, False, False}
```

Without a list, the variables of the expression are used in sorted order

```mathematica
In[2]:= BooleanTable[a && b]
Out[2]= {True, False, False, False}
```

The order of the variables sets the order of the rows

```mathematica
In[3]:= {BooleanTable[Implies[a, b], {a, b}], BooleanTable[Implies[a, b], {b, a}]}
Out[3]= {{True, False, True, True}, {True, True, False, True}}
```

Each assignment next to its value

```mathematica
In[4]:= Transpose[{Tuples[{True, False}, 2], BooleanTable[Xor[a, b], {a, b}]}]
Out[4]= {{{True, True}, False}, {{True, False}, True}, {{False, True}, True}, {{False, False}, False}}
```

With a list as the expression every row can show the inputs too

```mathematica
In[5]:= BooleanTable[{a, b, a && b, a || b}, {a, b}]
Out[5]= {{True, True, True, True}, {True, False, False, True}, {False, True, False, True}, {False, False, False, False}}
```

```mathematica
In[6]:= Boole[BooleanTable[Xor[a, b, c], {a, b, c}]]
Out[6]= {1, 0, 0, 1, 0, 1, 1, 0}
```

The expression need not be a logical one

```mathematica
In[7]:= BooleanTable[If[a, 1, x^2], {a}]
Out[7]= {1, x^2}
```

A stored expression needs the explicit variable list, because the argument is held

```mathematica
In[8]:= e = p && !q; BooleanTable[e, {p, q}]
Out[8]= {False, True, False, False}
```

The assignments that make an expression True

```mathematica
In[9]:= Pick[Tuples[{True, False}, 3], BooleanTable[p && (q || r), {p, q, r}]]
Out[9]= {{True, True, True}, {True, True, False}, {True, False, True}}
```

The number of satisfying assignments

```mathematica
In[10]:= Count[BooleanTable[(p || q) && (q || r), {p, q, r}], True]
Out[10]= 5
```

```mathematica
In[11]:= BooleanTable[True, {}]
Out[11]= {True}
```

## Implementation notes

**Algorithm.** `builtin_booleantable` finds the variables first. With a second argument it evaluates that argument and reads a list of variables, or a single one (`read_vars`). Without it, `collect_vars` walks the held expression and takes every largest subexpression that is neither a connective (`And`, `Or`, `Not`, `Xor`, `Nand`, `Nor`, `Xnor`, `Implies`, `Equivalent`) nor a truth value, and the result is sorted canonically. If a variable is not a symbol, or there are more than 20, the call stays unevaluated.

For row t of the 2^n rows it builds `Block[{a1 = v1, ..., an = vn}, expr]` and evaluates it; variable i is `True` when bit n-1-i of t is 0. The ordinary evaluator does the work, so `expr` may contain anything. The bit-parallel evaluator of `TautologyQ` is not used here.

**Data structures.** An array of 2^n result expressions.

**Complexity / limits.** 2^n evaluations of the expression. Attributes: `HoldAll`, `Protected`.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [True](../../control-flow/True/), [False](../../control-flow/False/), [And](../../control-flow/And/), [Or](../../control-flow/Or/), [Not](../../control-flow/Not/), [Xor](../../control-flow/Xor/), [Nand](../../control-flow/Nand/), [Nor](../../control-flow/Nor/)

- Source: [`src/logic.c`](https://github.com/stblake/mathilda/blob/main/src/logic.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

- `BooleanTable[expr, {a1, ..., an}]` gives the 2^n values of `expr`, in the order of `Tuples[{True, False}, n]`: all variables `True` first, the last one changing fastest.
- `BooleanTable[expr]` takes the variables from the expression as written. They must be symbols; an expression such as `x > 0 && p` needs an explicit list, with `x > 0` replaced by a symbol.
- At most 20 variables are accepted; the result then has about a million elements.
- Attributes: `HoldAll`, `Protected`.

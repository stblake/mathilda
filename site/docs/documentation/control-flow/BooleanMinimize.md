# BooleanMinimize

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BooleanMinimize[expr]`**

gives a minimal disjunctive normal form of the Boolean expression expr (fewest terms, then fewest literals): True or False for a constant function.

**`BooleanMinimize[expr, "DNF"]`**

is the same. Up to 16 Boolean variables.

## Examples (14)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= BooleanMinimize[(a && b) || (a && !b)]
Out[1]= a

In[2]:= BooleanMinimize[(a && b && c) || (a && b && !c) || (a && !b && c)]
Out[2]= a && b || a && c
```

### Applications (12)

Two cases of b merge into one

```mathematica
In[3]:= BooleanMinimize[(a && b) || (a && !b)]
Out[3]= a
```

The third term is implied by the other two

```mathematica
In[4]:= BooleanMinimize[(a && b) || (!a && c) || (b && c)]
Out[4]= a && b || !a && c
```

The result is always a disjunction of conjunctions

```mathematica
In[5]:= BooleanMinimize[a && (b || c)]
Out[5]= a && b || a && c
```

```mathematica
In[6]:= BooleanMinimize[Implies[p, q]]
Out[6]= !p || q
```

Nothing can be merged here

```mathematica
In[7]:= BooleanMinimize[Xor[a, b]]
Out[7]= a && !b || !a && b
```

Constant functions

```mathematica
In[8]:= {BooleanMinimize[a && !a], BooleanMinimize[a || !a]}
Out[8]= {False, True}
```

A comparison counts as a variable

```mathematica
In[9]:= BooleanMinimize[(x > 0 && y) || (x > 0 && !y)]
Out[9]= x > 0
```

The majority of three

```mathematica
In[10]:= majority = (a && b && c) || (a && b && !c) || (a && !b && c) || (!a && b && c); BooleanMinimize[majority]
Out[10]= a && b || a && c || b && c
```

Checking the result

```mathematica
In[11]:= TautologyQ[Equivalent[majority, BooleanMinimize[majority]]]
Out[11]= True
```

The form can be named; DNF is the only one

```mathematica
In[12]:= BooleanMinimize[!(p || q), "DNF"]
Out[12]= !p && !q
```

```mathematica
In[13]:= Simplify[(a && b) || (a && !b)]
Out[13]= a

In[14]:= Attributes[BooleanMinimize]
Out[14]= {Protected}
```

## Implementation notes

**Algorithm.** `builtin_booleanminimize` uses the Quine-McCluskey method followed by a set cover.

1. `collect_vars` finds the variables and `bp_table` computes the truth table, 64 rows at a time. All rows false gives `False`, all true gives `True`.
2. The true rows (minterms) are the first implicants. Two implicants that mention the same variables and differ in the value of one are merged, and the merging is repeated until nothing merges. The implicants that were never merged are the prime implicants.
3. A greedy cover, always taking the prime that covers most of the open minterms, gives a first solution. `cover_search`, a branch and bound search, then looks for a cover with fewer terms, or with equally many terms and fewer literals.

**Data structures.** An implicant is a pair of 32-bit masks: which variables it mentions and their values. The truth table is a byte array of 2^n entries.

**Complexity / limits.** Exponential in the number of variables, which is limited to 16. The exact search stops after 200000 nodes; past that the best cover found so far is returned, which may not be minimal. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [True](../../control-flow/True/), [False](../../control-flow/False/), [Protected](../../expression-information/Protected/)

- Source: [`src/logic.c`](https://github.com/stblake/mathilda/blob/main/src/logic.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

- The result is a disjunctive normal form with the fewest terms and, among those, the fewest literals.
- Each part that is not built from logical connectives counts as an independent variable. The relation between `x > 0` and `x < 1`, for example, is not used.
- At most 16 variables are accepted; with more, or with a form other than `"DNF"`, the call stays unevaluated.
- Attributes: `Protected`.

# Or

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

e1 || e2 || ... (Or\[e1, e2, ...\]) is the logical OR function.  It evaluates its arguments in order, giving True immediately if any of them are True, and False if they are all False.  Other arguments are kept (False ones dropped): Or\[\] is False and Or\[e\] is e.  HoldAll, Flat, OneIdentity.

## Examples (14)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (6)

```mathematica
In[1]:= x > 0 && True && y
Out[1]= x > 0 && y

In[2]:= i = 0; (i++; False) && (i++; True); i
Out[2]= 1

In[3]:= a || False || b
Out[3]= a || b

In[4]:= {And[], Or[], And[a]}
Out[4]= {True, False, a}

In[5]:= FullForm[a && (b && c)]
Out[5]= And[a, b, c]

In[6]:= Select[Range[20], # < 4 || Divisible[#, 5] &]
Out[6]= {1, 2, 3, 5, 10, 15, 20}
```

### Applications (8)

False arguments are dropped

```mathematica
In[7]:= a || False || b
Out[7]= a || b
```

Any True argument makes the whole disjunction True

```mathematica
In[8]:= x == 1 || True
Out[8]= True
```

Evaluation stops at the first True

```mathematica
In[9]:= j = 0; (j++; True) || (j++; False); j
Out[9]= 1
```

The empty disjunction is False

```mathematica
In[10]:= {Or[], Or[a]}
Out[10]= {False, a}
```

Either condition selects

```mathematica
In[11]:= Select[Range[20], # < 4 || Divisible[#, 5] &]
Out[11]= {1, 2, 3, 5, 10, 15, 20}
```

Is any element prime?

```mathematica
In[12]:= Or @@ (PrimeQ /@ {4, 6, 7})
Out[12]= True
```

The disjunctive normal form

```mathematica
In[13]:= LogicalExpand[(a || b) && c]
Out[13]= a && c || b && c
```

Evaluation keeps a tautology as written; Simplify reduces it

```mathematica
In[14]:= Simplify[!a || a]
Out[14]= True
```

## Implementation notes

**Algorithm.** `builtin_or` mirrors `builtin_and` with the roles of `True` and `False` swapped. Under `HoldAll` it evaluates the arguments left to right and returns `True` at the first argument that evaluates to `True`, without evaluating the rest. Arguments that evaluate to `False` are dropped, and the others are kept evaluated. `Or[]` and an all-`False` call give `False`, `Or[e]` is `e`, and a lone survivor is returned bare. When no argument changed, the builtin returns `NULL`.

**Data structures.** A heap array of surviving evaluated arguments, rebuilt into a new `Or` node. `Flat` and `OneIdentity` (from `src/attr.c`) flatten nested `Or`s first.

**Complexity / limits.** O(n) evaluations up to the first `True`. Only literal Booleans are folded: `a || b || a` keeps the repeat, and `!a || a` is not reduced to `True` at evaluation time (`Simplify` does that). `Compile[]` lowers `Or` over Boolean operands to `OP_OR` (`src/compile/compile_emit_logic.c`), evaluating every operand.

- `Flat`, `HoldAll`, `OneIdentity`, `Protected`. The arguments are evaluated in order, and evaluation stops at the first deciding value (`False` for `And`, `True` for `Or`), so later arguments never run.
- The neutral value is dropped (`True` from `And`, `False` from `Or`), and other arguments are kept in evaluated form. `And[]` is `True`, `Or[]` is `False`, and `And[e]` and `Or[e]` are `e`.
- Only literal Booleans fold: `a && a`, `a && !a` and `a || !a` stay as written until `Simplify` or `LogicalExpand`.
- `Compile[]` lowers both over Boolean operands, evaluating every operand.

**Attributes:** `Flat`, `HoldAll`, `OneIdentity`, `Protected`.

## References

**See also:** [And](../../control-flow/And/), [False](../../control-flow/False/), [True](../../control-flow/True/), [Flat](../../expression-information/Flat/), [HoldAll](../../expression-information/HoldAll/), [OneIdentity](../../expression-information/OneIdentity/), [Protected](../../expression-information/Protected/), [Simplify](../../simplification/Simplify/)

- Source: [`src/boolean.c`](https://github.com/stblake/mathilda/blob/main/src/boolean.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_compile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile.c)
- Tests: [`tests/test_deriv.c`](https://github.com/stblake/mathilda/blob/main/tests/test_deriv.c)
- Tests: [`tests/test_parse.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parse.c)
- Tests: [`tests/test_reduce.c`](https://github.com/stblake/mathilda/blob/main/tests/test_reduce.c)

## Notes & additional examples

### Notes

- `Or` is `HoldAll` and evaluates its arguments left to right, returning `True` at the first one that evaluates to `True` without evaluating the rest.
- Arguments that evaluate to `False` are dropped, and other values are kept evaluated. `Or[]` is `False`, and `Or[e]` is `e`.
- Only literal Booleans are folded: `a || b || a` keeps the repeat, and `!a || a` stays until `Simplify`.
- Attributes: `Flat`, `HoldAll`, `OneIdentity`, `Protected`. `Or` over Boolean operands compiles in `Compile[]`.
- See also: `And`, `Not`, `Xor`, `LogicalExpand`.

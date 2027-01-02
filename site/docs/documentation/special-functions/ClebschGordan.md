# ClebschGordan

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ClebschGordan[{j1, m1}, {j2, m2}, {j, m}]`**

gives the Clebsch-Gordan coefficient \<j1 m1 j2 m2 | j m\> (exact; integer or half-integer arguments; 0 when the selection rules fail).

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

Two spins 1/2 in the triplet state

```mathematica
In[1]:= ClebschGordan[{1/2, 1/2}, {1/2, -1/2}, {1, 0}]
Out[1]= 1/Sqrt[2]
```

The singlet is antisymmetric

```mathematica
In[2]:= {ClebschGordan[{1/2, 1/2}, {1/2, -1/2}, {0, 0}], ClebschGordan[{1/2, -1/2}, {1/2, 1/2}, {0, 0}]}
Out[2]= {1/Sqrt[2], -1/Sqrt[2]}
```

```mathematica
In[3]:= ClebschGordan[{1, 0}, {1, 0}, {2, 0}]
Out[3]= Sqrt[2/3]

In[4]:= ClebschGordan[{3/2, 1/2}, {1, 0}, {5/2, 1/2}]
Out[4]= Sqrt[3/5]
```

Zero, since m is not m1 + m2

```mathematica
In[5]:= ClebschGordan[{1, 1}, {1, 1}, {2, 1}]
Out[5]= 0
```

Zero by symmetry, though the selection rules hold

```mathematica
In[6]:= ClebschGordan[{1, 0}, {1, 0}, {1, 0}]
Out[6]= 0
```

```mathematica
In[7]:= c = Table[ClebschGordan[{1, m}, {1, -m}, {j, 0}], {j, 0, 2}, {m, -1, 1}]
Out[7]= {{1/Sqrt[3], -1/Sqrt[3], 1/Sqrt[3]}, {-1/Sqrt[2], 0, 1/Sqrt[2]}, {1/Sqrt[6], Sqrt[2/3], 1/Sqrt[6]}}
```

The change of basis is orthogonal

```mathematica
In[8]:= c . Transpose[c]
Out[8]= {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}
```

Probabilities add to 1

```mathematica
In[9]:= Sum[ClebschGordan[{1, m}, {1/2, 1/2 - m}, {3/2, 1/2}]^2, {m, 0, 1}]
Out[9]= 1
```

```mathematica
In[10]:= N[ClebschGordan[{10, 3}, {8, -2}, {12, 1}], 20]
Out[10]= 0.16917111895850758009
```

Symbolic entries stay

```mathematica
In[11]:= ClebschGordan[{j, m}, {1/2, 1/2}, {1, 1}]
Out[11]= ClebschGordan[{j, m}, {1/2, 1/2}, {1, 1}]
```

## Implementation notes

**Algorithm.** `builtin_clebschgordan` checks that it has three two-element lists and that all six entries are integers or rational numbers; otherwise the call stays unevaluated. It then evaluates a template that does three things:

1. Tests the selection rules: `m = m1 + m2`, `2 j` an integer for each `j`, each `j - m` and `j1 + j2 - j` an integer, `|m| <= j` for each pair, and the triangle condition. If a test fails the result is 0.
2. Forms the two square-root prefactors of Racah's formula from factorials.
3. Sums `(-1)^t/(t! (j1+j2-j-t)! (j1-m1-t)! (j2+m2-t)! (j-j2+m1+t)! (j-j1-m2+t)!)` over the `t` for which every factorial argument is non-negative.

**Data structures.** Ordinary expressions. All factorials are exact integers, so there is no rounding, and the alternating sum cannot lose digits.

**Complexity / limits.** The sum has at most `1 + Min[j1 + j2 - j, j1 - m1, j2 + m2]` terms, and the integers grow with the size of the factorials. The head is exact only, so it has no numeric kernel. It is `Protected` but not `Listable`, because its arguments are lists.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- NIST DLMF, §34.2 (definition of the 3j symbol and its finite sum).
- Source: [`src/special_functions/sf_extra.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/sf_extra.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

`ClebschGordan[{j1, m1}, {j2, m2}, {j, m}]` is the coefficient `<j1 m1 j2 m2 | j m>` that expresses a state of total angular momentum `j` in the product basis. The phases follow Condon and Shortley, so all coefficients are real and `<j1 j1 j2 (j - j1) | j j>` is not negative.

- All six numbers must be exact integers or half-integers. The result is an exact square root of a rational number.
- The value is 0 when `m != m1 + m2`, when `j` is outside `Abs[j1 - j2] <= j <= j1 + j2`, when some `Abs[m]` exceeds its `j`, or when a number is not an integer or half-integer of the right kind. No message is given.
- Inexact numbers such as `0.5` are not accepted and leave the call unevaluated.
- See also: `SphericalHarmonicY`.

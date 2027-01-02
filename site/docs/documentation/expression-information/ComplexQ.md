# ComplexQ

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`ComplexQ[expr]`**

gives True if expr is a Complex number, False otherwise.

<details>
<summary>Notes</summary>

Tests for the Complex\[re, im\] head; a purely real number is not Complex.

</details>

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

A complex number has the head Complex

```mathematica
In[1]:= ComplexQ[2 + 3 I]
Out[1]= True
```

The parts may be approximate

```mathematica
In[2]:= ComplexQ[2. + 3. I]
Out[2]= True
```

An integer is not stored as a complex number

```mathematica
In[3]:= ComplexQ[5]
Out[3]= False
```

A real number is not either

```mathematica
In[4]:= ComplexQ[2.]
Out[4]= False
```

The argument is evaluated first, here to -1

```mathematica
In[5]:= ComplexQ[I^2]
Out[5]= False
```

A symbolic sum is not a number

```mathematica
In[6]:= ComplexQ[a + b I]
Out[6]= False
```

The non-real fourth roots of unity

```mathematica
In[7]:= Select[x /. Solve[x^4 == 1, x], ComplexQ]
Out[7]= {-I, I}
```

Representation and mathematical membership are different questions

```mathematica
In[8]:= {ComplexQ[7], Element[7, Complexes]}
Out[8]= {False, True}
```

## Implementation notes

**Algorithm.** `builtin_complexq` takes one argument and tests, with `core_head_is`, whether
it is a two-argument node with the head `Complex`. The comparison is between interned name
pointers. It gives `True` or `False` and never stays symbolic for one argument. The parts are
not examined, so an unevaluated `Complex[x, 1]` also passes.

**Representation.** Mathilda stores `2 + 3 I` as `Complex[2, 3]`, and arithmetic turns a
complex number whose imaginary part is the exact integer 0 back into a real number. That is
why `I^2` is not complex here.

**Complexity / limits.** Constant time. Any other number of arguments leaves the call
unevaluated. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

`ComplexQ[expr]` gives `True` if the value of `expr` has the head `Complex`, that is, if it is
a number stored with a real and an imaginary part. It says how a number is stored. To ask
whether something is a member of the complex numbers use `Element[expr, Complexes]`.
Quantities such as `Sqrt[-2]`, which are complex but symbolic, give `False`.

# BaseForm

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BaseForm[expr, b]`**

prints expr with every integer and machine real in base b (2 to 36), written b^^digits so that it reads back: BaseForm\[10, 2\] prints 2^^1010.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

Ten in binary

```mathematica
In[1]:= BaseForm[10, 2]
Out[1]= 2^^1010
```

Every number in an expression is shown in the base

```mathematica
In[2]:= BaseForm[{10, 255, 4096}, 16]
Out[2]= {16^^a, 16^^ff, 16^^1000}
```

The printed form can be typed in again

```mathematica
In[3]:= 2^^1010 + 16^^ff
Out[3]= 265
```

Machine reals work as well

```mathematica
In[4]:= BaseForm[0.75, 2]
Out[4]= 2^^0.11
```

The digits show that 0.1 is not exact in binary

```mathematica
In[5]:= BaseForm[0.1, 16]
Out[5]= 16^^0.1999999999999a
```

Numerator and denominator are converted separately

```mathematica
In[6]:= BaseForm[1/3, 3]
Out[6]= 3^^1/3^^10
```

Digits above nine are the letters a to z

```mathematica
In[7]:= BaseForm[2^100, 36]
Out[7]= 36^^3ewfdnca0n6ld1ggvfgg
```

It is a wrapper, not a number, so arithmetic stops here

```mathematica
In[8]:= BaseForm[10, 2] + 1
Out[8]= 1 + 2^^1010
```

Take the number out first

```mathematica
In[9]:= First[BaseForm[10, 2]] + 1
Out[9]= 11
```

The digits as a string, with the base in front

```mathematica
In[10]:= ToString[BaseForm[100, 7]]
Out[10]= "7^^202"
```

For digits to compute with, use IntegerDigits

```mathematica
In[11]:= IntegerDigits[10, 2]
Out[11]= {1, 0, 1, 0}
```

Count in binary

```mathematica
In[12]:= Table[BaseForm[n, 2], {n, 0, 7}]
Out[12]= {2^^0, 2^^1, 2^^10, 2^^11, 2^^100, 2^^101, 2^^110, 2^^111}
```

## Implementation notes

**Algorithm.** `BaseForm` has no builtin; it is an inert, `Protected` head. All the work is done when
it is printed. `print_standard` recognises `BaseForm[expr, b]` with an integer `b` from 2 to 36,
sets the variable `g_baseform_base` and prints `expr`; the old value is put back afterwards, so
wrappers can be nested. While the variable is set, each numeric leaf goes to `baseform_render`.

An integer is converted by GMP (`mpz_get_str`) and written after `b^^`, with a minus sign in front
of the whole. For a machine real the integer part is converted in the same way. The fraction is
multiplied by `b` again and again and the integer parts are the digits, at most
`Ceiling[53/Log[2, b]]` of them, with zeros at the end removed.

**Data structures.** One static integer for the base and a small buffer for the digits.

**Complexity / limits.** The conversion of large integers is that of GMP. Infinite values and
arbitrary-precision reals are not handled by `baseform_render` and print as usual. Under `InputForm`
the wrapper itself is printed, so that the text reads back as the same expression.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- Source: [`src/print.c`](https://github.com/stblake/mathilda/blob/main/src/print.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

`BaseForm[expr, b]` changes only how `expr` is printed. Integers and machine reals appear as
`b^^digits`, for a base from 2 to 36. The value is unchanged.

- Exponents and coefficients are converted too: `BaseForm[x^2, 2]` prints `x^2^^10`.
- A real prints as many digits as its 53-bit mantissa holds in that base, without rounding.
- Arbitrary-precision reals are printed in base 10.
- With a base outside 2 to 36 or one that is not an integer, the call is printed as it is.
- `InputForm` and `FullForm` show the wrapper, `BaseForm[10, 2]`.

`IntegerString[n, b]` gives the digits alone, and `FromDigits["1010", 2]` reads them.

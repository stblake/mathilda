# FortranForm

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FortranForm[expr]`**

prints as a Fortran language version of expr: x\*\*2, f(x,y), (0,1) for I, a.eq.b, .and./.or./.not.; rationals as reals (a/100.), Sqrt(x).

**`Format[f[...], FortranForm] := rhs rules apply.`**

<details>
<summary>Notes</summary>

Written to a stream opened with FormatType -\> FortranForm (or ToString\[expr, FormatType -\> FortranForm, PageWidth -\> n\]), an expression wider than the page

```text
is laid out as fixed-form Fortran with "     -" continuation lines.
```

</details>

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= FortranForm[a/100 + 5 x + Sqrt[y]/z^2]
Out[1]= a/100. + 5*x + Sqrt(y)/z**2

In[2]:= CForm[x^2 + 2 I x == 0 && y >= 1]
Out[2]= Complex(0,2)*x + Power(x,2) == 0 && y >= 1
```

### Options (1)

```mathematica
In[3]:= ToString[Sum[v[k], {k, 7}], FormatType -> FortranForm, PageWidth -> 40]
Out[3]= "        v(1) + v(2) + v(3) + v(4) + \n     -  v(5) + v(6) + v(7)"
```

### Applications (7)

Fortran ** for powers; a rational coefficient keeps a real denominator

```mathematica
In[4]:= FortranForm[x^2 + Sin[y]/3]
Out[4]= x**2 + Sin(y)/3.
```

Dotted relational and logical operators

```mathematica
In[5]:= FortranForm[x == y && z < 2]
Out[5]= x.eq.y.and.z.lt.2
```

Complex constants as (re,im)

```mathematica
In[6]:= FortranForm[1 + 2 I]
Out[6]= (1,2)
```

Scientific notation from 10^6 up

```mathematica
In[7]:= FortranForm[10.^6 x]
Out[7]= 1.e6*x
```

Square roots and their reciprocals use Sqrt

```mathematica
In[8]:= FortranForm[x^(1/2) + x^(-1/2)]
Out[8]= 1/Sqrt(x) + Sqrt(x)
```

A typical mixed expression

```mathematica
In[9]:= FortranForm[a/100 + 5 x + Sqrt[y]/z^2]
Out[9]= a/100. + 5*x + Sqrt(y)/z**2
```

With a page width, long output becomes fixed-form continuation lines

```mathematica
In[10]:= ToString[Sum[v[k], {k, 7}], FormatType -> FortranForm, PageWidth -> 40]
Out[10]= "        v(1) + v(2) + v(3) + v(4) + \n     -  v(5) + v(6) + v(7)"
```

## Options & behaviour

- A rational becomes the nearest double (`1/10` is `0.1`), and an arbitrary-precision real shows the digits of its precision (`N[10^40, 20]` is `1.e40`) (audit FortranForm#1/#3).

## Implementation notes

**Algorithm.** An inert wrapper (`builtin_texform`). `print_standard` renders it through `fortran_form_string(arg, FORM_LANG_FORTRAN, width)` (`src/print_fortran.c`). `build` produces a layout tree with the Fortran conventions: `**` powers, `(re,im)` complex constants, dotted operators (`.eq.`, `.and.`, …), `Sqrt(x)` for square roots, rational coefficients over a real denominator (`a/100.`), and shortest round-trip reals (`1.e6`). `Format[..., FortranForm]` rules are applied through `print_form_format_rewrite`. `layout` prints flat text, or, when a page width is set, fixed-form Fortran: an 8-space first-line prefix and `     -` continuation lines, breaking sums after `+`/`-` and argument lists after `,`.

**Data structures.** The `FNode` token/row layout tree shared with `CForm`, and an `SBuf` output buffer.

**Complexity / limits.** Linear time. Breaking is greedy, and an atom too long for the line is split with `\`. Other heads print as `head(args)` (`List(1,2)`), which is not compilable Fortran unless you define the matching functions.

- `Protected`. Inert display wrappers: `FortranForm[x^2]` stays as it is and prints as `x**2`; `ToString[FortranForm[e]]` gives the text.
- Fortran: `x**2`, `f(x,y)`, `List(1,2)`, `(0,1)` for `I`, `a.eq.b`, `.ne.`, `.lt.`, `.le.`, `.gt.`, `.ge.`, `.and.`, `.or.`, `.not.`. C: `Power(x,2)`, `Complex(0,1)`, `==`, `!=`, `<`, `<=`, `>`, `>=`, `&&`, `||`, `!`, `a % b` for `Mod`, `a[i]` for `Part`. Both: `Sqrt(x)` for a square root, `1/x`, `1/Sqrt(x)`.
- Numbers as the reference writes them: a lone rational is its machine value (`2/3` is `0.6666666666666666`); a rational coefficient keeps its numerator and writes the denominator as a real (`a/100.`, `(-2*x)/3.`, `1/(2.*x)`), except `-1/q`, which is its value times the rest (`-0.5*x/y`); reals use the shortest round-trip digits with a trailing point when integral (`100.`) and scientific notation from `10^6` up and below `10^-5` (`1.e6`, `1.5e-7`); rational exponents are reals (`x**1.5`).
- A power with a negative exponent goes to the denominator inside a product (`y/x**2`, `(a*b)/(c*d**2)`) but keeps its exponent alone (`x**(-2)`).
- `Format[f[...], FortranForm] := rhs` (or `CForm`) display rules apply; plain `Format[f[...]] := rhs` rules do not.
- Written to a stream opened with `FormatType -> FortranForm` (see `OpenWrite`), or by `ToString[e, FormatType -> FortranForm, PageWidth -> n]`, an expression wider than the page is laid out as fixed-form Fortran: the first line starts in column 9 (8 spaces) and continuation lines start with `     -` and one more space than the nesting depth of the row being broken. Sums break after `+`/`-`, argument lists after `,`, and an over-long atom is split with `\`. `CForm` breaks the same way without the first-line prefix. Break points are chosen greedily: this matches the reference on sums at any depth (the shape generated code has), while at narrow widths the reference sometimes breaks before a parenthesised factor instead.

**Attributes:** `Protected`.

## References

**See also:** [CForm](../../expression-information/CForm/), [Protected](../../expression-information/Protected/), [I](../../mathematical-constants/I/), [Mod](../../arithmetic/Mod/), [Part](../../data-structures/Part/), [OpenWrite](../../file-io/OpenWrite/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_fortran_form.c`](https://github.com/stblake/mathilda/blob/main/tests/test_fortran_form.c)

## Notes & additional examples

### Notes

- `FortranForm` is an inert display wrapper rendered by `fortran_form_string` (`src/print_fortran.c`) in Fortran mode. `ToString[FortranForm[e]]` gives the text.
- Fortran conventions: `x**2`, `(re,im)` for complex numbers, `.eq.` `.ne.` `.lt.` `.le.` `.gt.` `.ge.` `.and.` `.or.` `.not.`. Other heads print as `head(arg,...)`, including `List(1,2)`.
- With `PageWidth` set (through `ToString`, or a stream opened with `FormatType -> FortranForm`), the first line starts in column 9 and continuation lines start with `     -`. Sums break after `+` or `-` and argument lists after `,`.
- Attributes: `Protected`.

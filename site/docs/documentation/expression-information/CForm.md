# CForm

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`CForm[expr]`**

prints as a C language version of expr: Power(x,2), f(x,y), Complex(0,1), a == b, &&, ||, !, a % b for Mod, a\[i\] for Part; rationals as reals.

**`Format[f[...], CForm] := rhs rules apply.`**

## Examples (11)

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

### Applications (8)

Powers become Power(b,e); a rational coefficient keeps a real denominator

```mathematica
In[4]:= CForm[x^2 + Sin[y]/3]
Out[4]= Power(x,2) + Sin(y)/3.
```

Division and Sqrt

```mathematica
In[5]:= CForm[a/b + Sqrt[c]]
Out[5]= a/b + Sqrt(c)
```

C relational and logical operators

```mathematica
In[6]:= CForm[x == y && z != 2]
Out[6]= x == y && z != 2
```

Complex numbers as Complex(re,im)

```mathematica
In[7]:= CForm[1 + 2 I]
Out[7]= Complex(1,2)
```

A negative exponent moves to the denominator

```mathematica
In[8]:= CForm[Exp[-x^2] Cos[2 Pi t]]
Out[8]= Cos(2*Pi*t)/Power(E,Power(x,2))
```

A lone rational is its machine value; other heads print as calls

```mathematica
In[9]:= CForm[{1, 2.5, 3/4}]
Out[9]= List(1,2.5,0.75)
```

Converting with ToString gives the C text as a string

```mathematica
In[10]:= ToString[CForm[x^3]]
Out[10]= "Power(x,3)"
```

An inert wrapper: the head stays

```mathematica
In[11]:= Head[CForm[x]]
Out[11]= CForm
```

## Options & behaviour

- A rational becomes the nearest double (`1/10` is `0.1`), and an arbitrary-precision real shows the digits of its precision (`N[10^40, 20]` is `1.e40`) (audit FortranForm#1/#3).

## Implementation notes

**Algorithm.** `CForm` is registered with the no-op wrapper `builtin_texform`, so `CForm[e]` stays as written. When it is printed, `print_standard` (`src/print.c`) calls `fortran_form_string(arg, FORM_LANG_C, 0)` (`src/print_fortran.c`). That works in two stages. `build` turns the `Expr` into a layout tree of tokens and rows, applying the C conventions: `Power(b,e)`, `Complex(re,im)`, C relational and logical operators, `%` for `Mod`, `a[i]` for `Part`, and rational and real formatting rules. `Format[..., CForm]` display rules are applied through `print_form_format_rewrite`. Then `layout` emits the tree flat, or line-broken when a page width is given (from `ToString[..., PageWidth -> n]` or a stream's `FormatType`).

**Data structures.** An `FNode` layout tree: tokens that are never split, and rows whose nesting depth sets the continuation indent. The text is collected in an `SBuf`.

**Complexity / limits.** Linear in the expression size, and in the output length for layout. Line breaks are chosen greedily, so the break points at narrow widths can differ from an optimal layout. Heads with no C counterpart print as plain `head(args)` calls.

- `Protected`. Inert display wrappers: `FortranForm[x^2]` stays as it is and prints as `x**2`; `ToString[FortranForm[e]]` gives the text.
- Fortran: `x**2`, `f(x,y)`, `List(1,2)`, `(0,1)` for `I`, `a.eq.b`, `.ne.`, `.lt.`, `.le.`, `.gt.`, `.ge.`, `.and.`, `.or.`, `.not.`. C: `Power(x,2)`, `Complex(0,1)`, `==`, `!=`, `<`, `<=`, `>`, `>=`, `&&`, `||`, `!`, `a % b` for `Mod`, `a[i]` for `Part`. Both: `Sqrt(x)` for a square root, `1/x`, `1/Sqrt(x)`.
- Numbers as the reference writes them: a lone rational is its machine value (`2/3` is `0.6666666666666666`); a rational coefficient keeps its numerator and writes the denominator as a real (`a/100.`, `(-2*x)/3.`, `1/(2.*x)`), except `-1/q`, which is its value times the rest (`-0.5*x/y`); reals use the shortest round-trip digits with a trailing point when integral (`100.`) and scientific notation from `10^6` up and below `10^-5` (`1.e6`, `1.5e-7`); rational exponents are reals (`x**1.5`).
- A power with a negative exponent goes to the denominator inside a product (`y/x**2`, `(a*b)/(c*d**2)`) but keeps its exponent alone (`x**(-2)`).
- `Format[f[...], FortranForm] := rhs` (or `CForm`) display rules apply; plain `Format[f[...]] := rhs` rules do not.
- Written to a stream opened with `FormatType -> FortranForm` (see `OpenWrite`), or by `ToString[e, FormatType -> FortranForm, PageWidth -> n]`, an expression wider than the page is laid out as fixed-form Fortran: the first line starts in column 9 (8 spaces) and continuation lines start with `     -` and one more space than the nesting depth of the row being broken. Sums break after `+`/`-`, argument lists after `,`, and an over-long atom is split with `\`. `CForm` breaks the same way without the first-line prefix. Break points are chosen greedily: this matches the reference on sums at any depth (the shape generated code has), while at narrow widths the reference sometimes breaks before a parenthesised factor instead.

**Attributes:** `Protected`.

## References

**See also:** [FortranForm](../../expression-information/FortranForm/), [Protected](../../expression-information/Protected/), [I](../../mathematical-constants/I/), [Mod](../../arithmetic/Mod/), [Part](../../data-structures/Part/), [OpenWrite](../../file-io/OpenWrite/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_fortran_form.c`](https://github.com/stblake/mathilda/blob/main/tests/test_fortran_form.c)

## Notes & additional examples

### Notes

- `CForm` is an inert display wrapper. The expression is kept and the printer renders it through `fortran_form_string` (`src/print_fortran.c`) in C mode.
- C conventions: `Power(x,2)`, `Complex(re,im)`, `==` `!=` `<` `<=` `>` `>=` `&&` `||` `!`, `a % b` for `Mod` and `a[i]` for `Part`. Every other head prints as `head(arg,...)`.
- Numbers: a lone rational is the nearest double, and a rational coefficient keeps its numerator over a real denominator (`Sin(y)/3.`). Reals use the shortest round-trip digits, with scientific notation from `10^6` up and below `10^-5`.
- `Format[f[...], CForm] := rhs` display rules are honoured. `ToString[e, FormatType -> CForm, PageWidth -> n]` breaks long output into lines.
- Attributes: `Protected`.

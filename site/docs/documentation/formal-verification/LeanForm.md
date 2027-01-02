# LeanForm

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`LeanForm[expr]`**

prints as Lean 4 syntax for expr: x ^ 2, a \* b, (3 / 4) for rationals, = ≠ \< ≤ ∧ ∨ ¬ → ↔, ∀ x y, body for ForAll, fun x =\> b for Function, \[a, b\] for lists, Real.log x for Log\[x\], f x y for f\[x, y\]; other symbols as «name». ToString\[expr, LeanForm\] gives the text as a string.

**`Format[f[...], LeanForm] := rhs rules apply.`**

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= LeanForm[(x + y)^2 == x^2 + 2 x y + y^2]
Out[1]= (x + y) ^ 2 = x ^ 2 + 2 * x * y + y ^ 2

In[2]:= LeanForm[ForAll[{x, y}, x^2 + y^2 >= 2 x y]]
Out[2]= ∀ x y, x ^ 2 + y ^ 2 ≥ 2 * x * y

In[3]:= ToString[{Function[{x}, x + 1], 3/4 a, Log[b], f[-3]}, LeanForm]
Out[3]= "[fun x => x + 1, (3 / 4) * a, Real.log b, f (-3)]"
```

### Applications (8)

Lean 4 operators with their usual spacing

```mathematica
In[4]:= LeanForm[x^2 + 2 x + 1]
Out[4]= 1 + 2 * x + x ^ 2
```

Negative terms are written as subtraction

```mathematica
In[5]:= LeanForm[a/b - 3 c]
Out[5]= a / b - 3 * c
```

A rational coefficient is kept as a parenthesised factor

```mathematica
In[6]:= LeanForm[3/4 x]
Out[6]= (3 / 4) * x
```

A negative power becomes a reciprocal

```mathematica
In[7]:= LeanForm[x^-2]
Out[7]= 1 / x ^ 2
```

Quantifiers become Lean binders

```mathematica
In[8]:= LeanForm[ForAll[x, x^2 >= 0]]
Out[8]= ∀ x, x ^ 2 ≥ 0
```

Relations and connectives use Lean's symbols

```mathematica
In[9]:= LeanForm[x == y && z != 2]
Out[9]= x = y ∧ z ≠ 2
```

Elementary functions map to Mathlib names

```mathematica
In[10]:= LeanForm[Sqrt[x] + Sin[y]]
Out[10]= Real.sqrt x + Real.sin y
```

A pure function becomes a lambda

```mathematica
In[11]:= LeanForm[Function[x, x + 1]]
Out[11]= fun x => x + 1
```

## Options & behaviour

### `` Lean`Internal`ToLean ``
`` Lean`Internal`ToLean[expr, type, coreOnly, {heads...}, closed] `` (`closed` optional, default `False`) is the **strict** translator that the certificate generators use. It is internal to the package: the C pieces (`` Lean`Internal`ToLean ``, `` Lean`Internal`RunProcess ``, `` Lean`Internal`VerifySource ``) live in a context that is not on `$ContextPath`, so their short names never capture another package's symbols. `type` is `"Int"`, `"Rat"`, `"Real"` or `None`: it types the binders (`∀ x : Rat, …`), ascribes rational literals (`(3 / 4 : Rat)`), and ascribes the left side of a relation between numbers (`(2 + 2 : Int) = 4`) so that numerals do not default to `Nat`. `heads` lists the Lean names that may appear as applied functions. Unlike the display form, it **refuses** every node whose Lean text would not mean the same thing as the Mathilda expression, giving `$Failed` and `LeanForm::untrans`:

| Refused | Reason |
|---|---|
| `1.5`, any inexact number | `inexact number; Rationalize it first` |
| `x/2`, `x^-1` with `type` `"Int"` | `division over Int` (Int `/` is floor division) |
| `Log`, `Sqrt`, `Pi`, `I`, … with `coreOnly` `True` | needs Mathlib (Tier 1) |
| `x^(1/3)`, `x^n` | `non-integer exponent` |
| `Infinity`, `Indeterminate`, `ComplexInfinity` | `infinite or indeterminate quantity` |
| `f[x]` with `f` not in `heads` | `no Lean counterpart for this head` |
| `#^2 &` | `pure function with Slot` |
| a symbol whose name contains `«`, `»` or a control character | it could close the `«…»` escape early |
| two distinct symbols with the same Lean text | they would become one Lean variable |
| with `closed` `True`: a symbol not bound by an enclosing `ForAll` / `Exists` / `Function` and not in `heads` | `free variable (not bound by a quantifier)`; a free `default` or `id` would silently mean Lean's global |

Every theorem statement a generator emits is translated with `closed -> True`; open pieces (the `have` steps of a proof, after `intro`) are not.

`Format` rules do not apply in the strict form, so a display rule can never change the statement handed to Lean.

## Implementation notes

**Algorithm.** An inert wrapper (`builtin_texform`). `print_standard` calls `lean_form_string` (`src/print_lean.c`). The recursive `build` writes Lean 4 text for each node and returns its Lean precedence, and `put` parenthesises when the context needs it. `build_plus` writes negative terms as subtraction. The product printer moves negative powers into a denominator and keeps rational coefficients as `(p / q)`. `build_quantifier` emits `∀`/`∃` binders, `build_function` emits `fun x => b`, and `transcendental_name` maps `Sin`, `Log`, `Sqrt`, `Pi`, `I` and similar to `Real.*`/`Complex.I`. Symbols that are not plain identifiers are escaped as `«name»` by `put_ident`. `Format[..., LeanForm]` rules apply in display mode. `lean_form_string_ex` runs the same printer in strict mode for ``Lean`Internal`ToLean``. There, an untranslatable node records a refusal instead of producing text.

**Data structures.** A growable `LBuf` text buffer and an `LCtx` context: strict flag, options, the bound-variable stack used by quantifiers and `Function`, and the first refusal.

**Complexity / limits.** Linear in the expression size. The display form never fails. Heads with no Lean counterpart print as the application `f x y`, which only type-checks if such a Lean function exists. NDArrays are converted to nested lists first.

- `Protected`. An inert display wrapper, like `FortranForm`.
- Lean 4 precedences: `↔` 20, `→` 25, `∨` 30, `∧` 35, `¬` 40, relations 50, `+ -` 65, `* /` 70, `^` 75, application 1024. There is no line breaking.
- Arithmetic: `x ^ 2`, `a * b`, `x / (y * z)` for negative powers, `1 / x` for `x^-1`, `Real.sqrt x` for `Sqrt[x]`. A rational prints as `(3 / 4)`, so `3/4 x` is `(3 / 4) * x`. `Plus` prints negative terms as subtraction (`x - 3`, `a - 2 * b`), and leads with a non-negative term when the canonical order puts a negative one first. Unary negation is `-(…)` unless its operand is an atom (`-x`, `-(x ^ 2)`, `-(2 * x)`), and a negative literal as an operand is parenthesised (`f (-3)`).
- Relations and logic: `= ≠ < ≤ > ≥`; chains such as `a < b <= c` and `Inequality[...]` become conjunctions (`a < b ∧ b ≤ c`); `And Or Not Implies Equivalent` are `∧ ∨ ¬ → ↔`.
- Binders: `ForAll[{x, y}, body]` is `∀ x y, body`, `ForAll[x, cond, body]` is `∀ x, cond → body`, `Exists[x, cond, body]` is `∃ x, cond ∧ body`, and `Function[{x, y}, b]` is `fun x y => b`. A binder is parenthesised unless it is the whole expression.
- `List` is `[a, b]`. `f[x, y]` is the application `f x y`, with compound arguments parenthesised (`f (g x) (1 / 2)`).
- Mathlib names: `Log`, `Exp`, `Sin`, `Cos`, `Tan`, `ArcTan`, `Sinh`, `Cosh` are `Real.log` … `Real.cosh`, and `Log[b, x]` is `Real.logb b x`. `Pi` is `Real.pi`, `E` is `Real.exp 1`, `I` is `Complex.I`.
- Symbols: a plain identifier passes through. Anything else, such as a context mark, a `$`, or a Lean keyword like `fun`, is escaped as `«name»` (`` a`b `` is `` «a`b» ``).
- Strings are Lean string literals. Machine reals print as decimal literals.
- `Format[f[...], LeanForm] := rhs` display rules apply.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [FortranForm](../../expression-information/FortranForm/), [Plus](../../arithmetic/Plus/), [List](../../lists-and-iteration/List/), [Log](../../elementary-functions/Log/), [Exp](../../elementary-functions/Exp/), [Sin](../../elementary-functions/Sin/), [Cos](../../elementary-functions/Cos/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/formal-verification.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/formal-verification.md)
- Tests: [`tests/test_lean_form.c`](https://github.com/stblake/mathilda/blob/main/tests/test_lean_form.c)

## Notes & additional examples

### Notes

- `LeanForm` is an inert display wrapper. The printer renders its argument as Lean 4 text through `lean_form_string` (`src/print_lean.c`), and `ToString[LeanForm[e]]` gives the text.
- `=` `≠` `<` `≤` `>` `≥`, `∧` `∨` `¬` `→` `↔`, `∀`/`∃` binders, `fun x => b`, `[a, b]` lists. `Log`, `Exp`, `Sin`, `Cos`, `Tan`, `ArcTan`, `Sinh`, `Cosh`, `Pi`, `E`, `I` and `Sqrt` map to `Real.*` and `Complex.I`. Any other `f[x, y]` prints as the application `f x y`.
- A symbol that is not a plain Lean identifier (one with `$` or a context mark, or a Lean keyword) is escaped in French quotes, e.g. `«$x»`.
- The display form never refuses. The strict translator behind ``Lean`Internal`ToLean`` (`lean_form_string_ex`) shares the printer but rejects anything with no faithful Lean counterpart.
- Attributes: `Protected`.

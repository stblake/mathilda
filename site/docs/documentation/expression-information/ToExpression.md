# ToExpression

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ToExpression[input]`**

parses input (a String) as Mathilda input and returns the resulting expression after evaluation. Statements on separate lines are evaluated in turn and the last result is returned.

**`ToExpression[input, form]`**

uses interpretation rules for the specified form: InputForm or FullForm (a line break ends a statement) or StandardForm (line breaks are whitespace).

**`ToExpression[boxes]`**

or ToExpression\[boxes, form\] reads and evaluates StandardForm (the default) or TraditionalForm boxes; boxes that do not parse give ToExpression::esntx and $Failed.

**`ToExpression[input, form, h]`**

wraps the head h around the parsed statements before evaluation: ToExpression\["a = 2\n b = 3", InputForm, Hold\] is Hold\[a = 2, b = 3\].

<details>
<summary>Notes</summary>

Returns $Failed, with ToExpression::sntx, on a syntax error.

</details>

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= ToExpression["1+1"]
Out[1]= 2

In[2]:= ToExpression["1+1", InputForm, Hold]
Out[2]= Hold[1 + 1]

In[3]:= ToExpression["a = 2\n b = 3", InputForm, Hold]
Out[3]= Hold[a = 2, b = 3]

In[4]:= ToExpression["x = 2\n y = x + 1"]
Out[4]= 3
```

### Applications (5)

```mathematica
In[5]:= ToExpression["1 + 2*3"]
Out[5]= 7

In[6]:= ToExpression["D[ArcTan[x], x]"]
Out[6]= 1/(1 + x^2)

In[7]:= ToExpression["Series[Exp[x], {x, 0, 4}]"]
Out[7]= 1 + x + 1/2 x^2 + 1/6 x^3 + 1/24 x^4 + O[x]^5

In[8]:= ToExpression["x^2 + 1", InputForm, Hold]
Out[8]= Hold[x^2 + 1]

In[9]:= ToExpression["bad syntax ]["]
Out[9]= $Failed
```

## Options & behaviour

- **Statement by statement.** Without a wrapper head, the statements of the
  string are parsed and evaluated one at a time. A `Begin["ctx`"]` or
  `BeginPackage` on one line therefore governs the symbols created by the
  lines after it. If a later statement has a syntax error, the result is
  `$Failed`, but the statements before it have already run. An abort or
  throw stops the read. `ToExpression[s, form, h]` only parses, wrapping
  every statement in `h`.
- Reading creates the statement's symbols (outside kernel module loads), so
  `ToExpression["v = Names[\"Global`*\"]"]` lists `v` itself.

## Implementation notes

`builtin_toexpression` (`src/core.c`) feeds a string argument to `parse_expression` (the Pratt parser, `src/parse.c`) and returns the parsed tree for the evaluator to reduce. An optional second argument (`InputForm`/`FullForm`/`StandardForm`) is accepted but ignored, since the parser is form-agnostic; an optional third argument is a head `h` wrapped around the result (commonly `Hold`). A parse failure returns `$Failed`; non-string input returns `NULL`. The symbol is `Listable`.

- `Protected`, `Listable`. `ToExpression[{"1+1", "2+2"}]` evaluates to `{2, 4}`.
- **A non-string input** (v0.6015), as in the reference: an atom is its own
  value (`ToExpression[4]` is `4`, `ToExpression[x]` is `x`). Any other
  expression gives `ToExpression::notstrbox` and `$Failed`. With a format type,
  a non-string gives `ToExpression::notstr` and stays unevaluated.
- **Line breaks (InputForm, FullForm).** The input is a sequence of statements:
  - A line break after a complete expression ends that statement, whatever the next line starts with. `"a\n+b"` is `Hold[a, +b]`, and `"a\n// f"` is a syntax error.
  - An expression that is incomplete at the end of a line continues onto the next: `"1 +\n 2"` is `Hold[1 + 2]`. So does anything inside brackets: `"{a\n b}"` is `Hold[{a b}]`.
  - A `;` at the end of a line takes an implicit `Null`: `"a;\nb"` is `Hold[a;, b]`. A `;` chain on one line stays one `CompoundExpression`.
  - Each empty, blank or comment-only line between statements is a `Null` statement: `"a\n\nb"` is `Hold[a, Null, b]`. LF and CR each end a line, so a CRLF line break also yields a `Null`.
  - Input with no statement at all (`""`, `"\n"`) is `Null`.
- **StandardForm.** Line breaks are whitespace, and the whole string must be one expression: `"a\nb"` is `Hold[a b]`.
- Returns the symbol `$Failed`, with a `ToExpression::sntx` message, if the input has a syntax error.
- A non-string input or an unsupported `form` leaves the call unevaluated.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [InputForm](../../expression-information/InputForm/), [FullForm](../../expression-information/FullForm/), [StandardForm](../../expression-information/StandardForm/), [Protected](../../expression-information/Protected/), [Listable](../../expression-information/Listable/), [$Failed](../../control-flow/$Failed/), [Null](../../control-flow/Null/), [CompoundExpression](../../assignment-and-rules/CompoundExpression/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_alg_curves_modp.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_modp.c)
- Tests: [`tests/test_assoc_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_forms.c)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)

## Notes & additional examples

### Notes

`ToExpression[input]` parses a string as Mathilda input and evaluates the result
— so the full symbolic engine is reachable from text, including `D`, `Series`,
`Solve`, and friends. The three-argument form wraps a head around the parsed tree
before evaluation; `ToExpression[s, InputForm, Hold]` is the standard way to get
the *unevaluated* parsed form. A syntax error yields `$Failed` rather than an
abort, making `ToExpression` safe to use on untrusted input or in `Map`.

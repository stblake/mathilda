---
source:
  - src/core.c
  - src/print.c
  - src/print_lean.c
---
**Algorithm.** An inert wrapper (`builtin_texform`). `print_standard` calls `lean_form_string` (`src/print_lean.c`). The recursive `build` writes Lean 4 text for each node and returns its Lean precedence, and `put` parenthesises when the context needs it. `build_plus` writes negative terms as subtraction. The product printer moves negative powers into a denominator and keeps rational coefficients as `(p / q)`. `build_quantifier` emits `∀`/`∃` binders, `build_function` emits `fun x => b`, and `transcendental_name` maps `Sin`, `Log`, `Sqrt`, `Pi`, `I` and similar to `Real.*`/`Complex.I`. Symbols that are not plain identifiers are escaped as `«name»` by `put_ident`. `Format[..., LeanForm]` rules apply in display mode. `lean_form_string_ex` runs the same printer in strict mode for ``Lean`Internal`ToLean``. There, an untranslatable node records a refusal instead of producing text.

**Data structures.** A growable `LBuf` text buffer and an `LCtx` context: strict flag, options, the bound-variable stack used by quantifiers and `Function`, and the first refusal.

**Complexity / limits.** Linear in the expression size. The display form never fails. Heads with no Lean counterpart print as the application `f x y`, which only type-checks if such a Lean function exists. NDArrays are converted to nested lists first.

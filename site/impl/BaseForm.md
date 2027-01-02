---
source: src/print.c
---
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

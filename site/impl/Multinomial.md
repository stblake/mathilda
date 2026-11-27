---
source: src/numbertheory/multinomial.c
---
**Algorithm.** `builtin_multinomial` (`src/numbertheory/multinomial.c`) first drops every exact zero (`multinomial_is_exact_zero`) and counts the arguments that are not explicit numbers. Then:

- **Zero or one argument left.** The answer is `1`.
- **Exactly two.** It returns `Binomial[n1 + n2, n2]`, evaluated, so `Multinomial[a, 2]` expands to `(1 + a)(2 + a)/2`.
- **Three or more, more than one non-numeric.** The call stays. Only the dropped zeros change it, rebuilt by `multinomial_rebuild`.
- **Three or more otherwise.** It builds the binomial factors over the partial sums, `Binomial[n1 + n2, n2] Binomial[n1 + n2 + n3, n3] ...`, keeping a running `Plus`. The product is returned only when at most one factor stays an unevaluated `Binomial` (`multinomial_has_head`).

The arguments arrive sorted, because `Multinomial` is `Orderless`. Every closed form and pole convention therefore comes from `Binomial`: `Multinomial[1/2, -1/2] = 2/Pi`, and a machine argument gives a machine value through `Binomial`.

**Data structures.** Two small `Expr*` arrays: the live arguments and the binomial factors. There is no dedicated buffer kernel. `Multinomial` is `Listable`, so a list argument threads element by element. `Compile[]` lowers it to the same product of binomials at scalar and array shapes. The compiled body sums in the written order, while the interpreter sums in the sorted order, so a machine-real answer can differ in the last bit.

**Complexity / limits.** `k - 1` `Binomial` evaluations for `k` arguments. Exact integers use GMP, so the answer for large arguments is exact (`Multinomial[100, 100, 100]` has 141 digits). Attributes: `Listable`, `NumericFunction`, `Orderless`, `Protected`.

---
references:
  - "M. van Hoeij, An algorithm for computing an integral basis in an algebraic function field, J. Symbolic Comput. 18(4) (1994) 353-363."
  - "D. Duval, Rational Puiseux expansions, Compositio Math. 70(2) (1989) 119-154."
  - "J. Böhm, W. Decker, S. Laplagne, G. Pfister, Computing integral bases via localization and Hensel lifting, arXiv:1505.05054."
source: src/alg_curves/ac_intbasis.c
---
**Algorithm.** van Hoeij's method in the monic model. `monic_model` forms g(x, w) = a^(n−1) f(x, w/a), with a = lc_y(f), which is monic in w with integer coefficients. `prop_integral_basis` computes disc_w(g) (`ac_bpoly_disc_y`) and factors it over Q. Only the primes p with p² | disc can appear in a denominator. The basis is built triangular, one element at a time:

1. b_d starts as w·b_{d−1}, with numerator w·N_{d−1} and denominator D_{d−1}.
2. For each prime p with exponent ≥ 2 in the discriminant, `try_divide` asks whether some (b_d + Σ_{i<d} c_i(x) b_i)/p with deg c_i < deg p is still integral at every place over the roots of p. It repeats while the answer is yes, at most v_p(disc)/2 times.
3. Integrality is an exact linear condition. `ac_fibre_branches` enumerates the Duval branches x = α + γT^e, w = w(T) of g over the roots of p, one per Galois class. At each branch `step_branch` expands, as power series in T, the numerator N_d and the products x^t (D_d/D_i) N_i (the columns of the unknown rational coefficients of the c_i). It requires the combination to vanish to order e·k, where k = v_p(D_d) + 1. `acq_add_field_equation` writes each number-field equation as [F : Q] rational ones, so one branch per class suffices because the unknowns are rational. `acq_nullspace` solves the system. A null vector with a nonzero constant column gives the improved element, and its denominator becomes D_d·p.
4. Certificate (the Dedekind relation): deg disc_w(g) = 2 Σ deg D_i + Σ_{finite places}(e − 1). The right-hand ramification comes independently from `ac_finite_ramification`, the genus walk restricted to the finite x-line. A mismatch gives `::intern`.
5. The basis is reported in y by substituting w → a·y and dividing by D_d. The result is cached in `AC_SLOT_INTEGRAL_BASIS`.

**Data structures.** The basis is an `IBasis`: n numerators as `fmpq_mpoly` in (x, w) and n denominators as `fmpz_poly` in x, with D_0 | D_1 | …. Branch data arrive as `AcBranchData` over an `AcNF` number field. Series are `gr_poly` truncated at T^(e·k), and the linear conditions accumulate in an `AcQRows` (a dense row-major `fmpq` matrix with one column per unknown coefficient plus a constant column).

**Complexity / limits.** The cost is concentrated at the primes with p² | disc. Each division step costs one branch enumeration over p's residue fields and one rational nullspace of size (d·deg p + 1). A squarefree discriminant gives the power basis immediately. The basis is the maximal order over Q[x] only (integral over the finite x-line). Behaviour at x = ∞ is not normalised. Only a basis up to triangular unimodular change is determined, so other systems may print different but module-equal bases. The method uses no Hensel lifting or localisation in the style of Böhm–Decker–Laplagne–Pfister, and the Puiseux expansions are exact, not modular.

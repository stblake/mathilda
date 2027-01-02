---
source: src/numerical_calculus/nsum.c
references:
  - "H. Cohen, F. Rodriguez Villegas, D. Zagier, Convergence acceleration of alternating series, Experiment. Math. 9 (2000) 3-12."
  - "D. Levin, Development of non-linear transformations for improving convergence of sequences, Internat. J. Comput. Math. 3 (1973) 371-388."
  - "P. Wynn, On a device for computing the e_m(S_n) transformation, MTAC 10 (1956) 91-96."
---
**Algorithm.** An infinite sum is first tested for convergence, with the tests of `Sum` and then from sampled terms. `Automatic` then tries these in turn: direct addition for terms that fall geometrically, a closed form for sums over primes and for arithmetic functions, and a split into oscillating parts that are summed by a rotated Abel-Plana integral. The rest goes to `ns_choose_method`. Alternating terms use the Cohen-Villegas-Zagier weights. Smooth monotone terms use the Euler-Maclaurin formula, with a double-exponential integral for the tail and derivatives from `D` or from samples on a circle. Everything else uses Wynn's epsilon algorithm, with Levin's transformation as the last resort. Terms that exist only at integers never use Euler-Maclaurin.

A finite sum is added directly with compensated summation. A very long one uses Euler-Maclaurin twice with different splits and is accepted only if both agree.

**Data structures.** Arrays of partial sums, in complex doubles or MPFR numbers. Terms are compiled when possible. Inner sums of a multiple sum are nested `NSum` calls.

**Complexity / limits.** Extrapolation costs the square of the number of partial sums, at most 64. A feature narrower than the sampling can be missed. The attribute is `Protected`.

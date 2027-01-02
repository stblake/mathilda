---
source: src/numerical_calculus/ndsolve.c
references:
  - "E. Hairer, S. P. Norsett, G. Wanner, *Solving Ordinary Differential Equations I*, 2nd ed. (Springer, 1993)."
  - "E. Hairer, G. Wanner, *Solving Ordinary Differential Equations II*, 2nd ed. (Springer, 1996)."
  - "B. Fornberg, Generation of finite difference formulas on arbitrarily spaced grids, Math. Comp. 51 (1988) 699-706."
---
**Algorithm.** `builtin_ndsolve` reduces the equations to a first-order system and recognizes the problem class. Initial-value problems go to a time-stepping method. `Automatic` is an explicit Runge-Kutta pair: Verner 6(5) below a precision goal of 4, and Verner 9(8) from there on. A power iteration estimates the largest eigenvalue, and a stiff problem moves to BDF, or to Radau if it oscillates. Switches such as `Sign` are located as events, and the solution may slide along them. Two-point problems use collocation with a fallback to shooting. Equations without a derivative use implicit BDF. Delay equations use the method of steps. Equations with a second range use finite differences in space, and regions use finite elements.

**Data structures.** An `NdProblem` holds the system, an `NdStepper` the method. The right-hand side is compiled when possible. Jacobians are stored dense, banded or sparse. The result stores values and derivatives at each step and interpolates with Hermite polynomials.

**Complexity / limits.** An explicit step costs a fixed number of evaluations. An implicit step also solves linear systems. Above machine precision the time stepping uses MPFR numbers, with a Taylor series method by default. Finite elements and delay equations run at machine precision only. The attribute is `Protected`.

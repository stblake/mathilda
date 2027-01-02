---
source: src/find_fit.c
references:
  - "K. Madsen, H. B. Nielsen, O. Tingleff, *Methods for Non-Linear Least Squares Problems*, 2nd ed. (Technical University of Denmark, 2004)."
  - "J. Nocedal, S. J. Wright, *Numerical Optimization*, 2nd ed. (Springer, 2006), chapter 10."
---
**Algorithm.** The first route that applies is taken. If every derivative with respect to a parameter is free of the parameters, the model is linear: the design matrix is built and solved by the code of `Fit`. A least-squares fit, with at most bounds on single parameters, uses Levenberg-Marquardt with Nielsen's damping rule and projection onto the bounds. An ill-conditioned step uses a QR factorization of the Jacobian. The 1-norm, Huber, deadzone and LASSO problems without constraints use iteratively reweighted least squares and an exact final step (`fit_convex`). Everything else goes to `FindMinimum` or `NMinimize`. Derivatives come from `D`, from `Gradient`, or from central differences.

**Data structures.** The data are columns of doubles. The model and its derivatives are compiled over whole columns when possible, and otherwise evaluated point by point.

**Complexity / limits.** An iteration costs `O(n k^2)` for `n` points and `k` parameters. Above machine precision a machine fit is refined at the working precision. The fit is local unless the model is linear or the method is `NMinimize`. The attribute is `Protected`.

---
references:
  - "NIST Digital Library of Mathematical Functions, §12.4.1, §12.7.12, §12.7.14 (parabolic cylinder functions)."
source: src/special_functions/parabolic_cylinder.c
---
**Algorithm.** `builtin_parabolic_cylinder_d` first tries the machine kernels: `sf_machine_pcfd` for real `nu, z`, `sf_machine_pcfd_c` for complex `z`, and `sf_machine_pcfd_cc` for complex `nu` too. The real kernel chooses between representations so that it never cancels. Where `Re z > 0` it uses the Tricomi `U` form, `2^(nu/2) e^(-z^2/4) U(-nu/2, 1/2, z^2/2)`, with large-`z` asymptotics (`pcfd_asym_pos`) and an ODE integration (`pcfd_integrate`). Elsewhere it uses the two-term Kummer `M` form (`pcfd_m_series`), with negative-axis asymptotics in `pcfd_neg_asym`. The complex kernels ride the 1F1/U kernels. Every decline is answered in-kernel by arb at 53 bits (`pcfd_arb`). Other inexact calls go to `flint_num_pcfd` at the arguments' precision. That result is lowered to machine numbers for a machine call, so a value outside the double range returns as an extended-range real. An exact `z = 0` gives `2^(nu/2) Sqrt[Pi]/Gamma[(1-nu)/2]` (`pcfd_at_zero`). An exact integer order stays unevaluated, and `FunctionExpand` gives the Hermite form.

**Data structures.** `double`, double-double (`pcfd_mquarter_sq`) and scaled-exponent values in the kernels, and `acb_t` on the arb path. The kernels are shared with the packed map and the Compile VM.

**Complexity / limits.** A fixed amount of work per machine call when `|nu| <= 150` (`PCFD_NU_MAX`). Above that bound, arb takes over.

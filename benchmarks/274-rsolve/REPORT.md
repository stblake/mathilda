# 274: RSolve against the reference

Run 2026-12-14, 192 cases, load average at the end 24.3. Times are the in-process `AbsoluteTiming` of the call, in seconds; the reference's were recorded once by reference_run.wl.
Verdicts are computed by Mathilda (`classify.m`) from the stored reference outputs.

| category | cases | SAME | EQUIVALENT | DIFFERENT-BUT-CORRECT | WRONG | UNEVALUATED | REF-FAIL |
|---|---|---|---|---|---|---|---|
| issue | 3 | 3 | 0 | 0 | 0 | 0 | 0 |
| cc-hom | 38 | 33 | 5 | 0 | 0 | 0 | 0 |
| cc-inh | 34 | 12 | 21 | 0 | 0 | 0 | 1 |
| classic | 30 | 21 | 9 | 0 | 0 | 0 | 0 |
| var1 | 26 | 7 | 19 | 0 | 0 | 0 | 0 |
| poly | 22 | 4 | 14 | 1 | 0 | 1 | 2 |
| sys | 15 | 9 | 6 | 0 | 0 | 0 | 0 |
| nonlin | 14 | 7 | 7 | 0 | 0 | 0 | 0 |
| other | 10 | 4 | 2 | 0 | 0 | 4 | 0 |
| **all** | 192 | 100 | 83 | 1 | 0 | 5 | 3 |

## Timing (cases both systems answered)

- 183 cases; median Mathilda 0.031 s, median reference 0.016 s; total Mathilda 17.26 s, total reference 18.10 s.
- Mathilda is as fast or faster on 47 of 183.

## Cases

| id | category | verdict | Mathilda s | reference s | note | input |
|---|---|---|---|---|---|---|
| I01 | issue | SAME | 0.019 | 0.114 |  | `RSolve[{a[n] == 3 a[n - 1], a[0] == 2}, a[n], n]` |
| I02 | issue | SAME | 0.023 | 0.006 |  | `RSolve[a[n] == a[n - 1] + 2 a[n - 2], a[n], n]` |
| I03 | issue | SAME | 0.018 | 0.004 |  | `RSolve[{a[n] == a[n - 1] + 2 a[n - 2], a[0] == a[1] == 1}, a[n], n]` |
| H01 | cc-hom | SAME | 0.012 | 0.007 |  | `RSolve[a[n + 1] == 2 a[n], a[n], n]` |
| H02 | cc-hom | SAME | 0.012 | 0.009 |  | `RSolve[a[n + 1] == -a[n], a[n], n]` |
| H03 | cc-hom | SAME | 0.012 | 0.018 |  | `RSolve[a[n + 1] == k a[n], a[n], n]` |
| H04 | cc-hom | SAME | 0.016 | 0.008 |  | `RSolve[{a[n + 1] == 5 a[n], a[0] == 3}, a[n], n]` |
| H05 | cc-hom | SAME | 0.017 | 0.008 |  | `RSolve[{a[n + 1] == 5 a[n], a[2] == 3}, a, n]` |
| H06 | cc-hom | SAME | 0.016 | 0.004 |  | `RSolve[a[n + 2] - 5 a[n + 1] + 6 a[n] == 0, a[n], n]` |
| H07 | cc-hom | SAME | 0.015 | 0.006 |  | `RSolve[a[n + 2] - 5 a[n + 1] + 6 a[n] == 0, a, n]` |
| H08 | cc-hom | SAME | 0.016 | 0.006 |  | `RSolve[{a[n + 2] - 5 a[n + 1] + 6 a[n] == 0, a[0] == 1, a[1] == 4}, a[n], n]` |
| H09 | cc-hom | SAME | 0.012 | 0.003 |  | `RSolve[a[n + 2] == a[n], a[n], n]` |
| H10 | cc-hom | SAME | 0.013 | 0.003 |  | `RSolve[a[n + 2] + a[n] == 0, a[n], n]` |
| H11 | cc-hom | SAME | 0.015 | 0.003 |  | `RSolve[a[n + 2] == -4 a[n], a[n], n]` |
| H12 | cc-hom | SAME | 0.017 | 0.003 |  | `RSolve[a[n + 2] - 2 a[n + 1] + 2 a[n] == 0, a[n], n]` |
| H13 | cc-hom | SAME | 0.013 | 0.003 |  | `RSolve[a[n + 2] - 4 a[n + 1] + 4 a[n] == 0, a[n], n]` |
| H14 | cc-hom | SAME | 0.021 | 0.005 |  | `RSolve[{a[n + 2] - 4 a[n + 1] + 4 a[n] == 0, a[0] == 1, a[1] == 3}, a[n], n]` |
| H15 | cc-hom | SAME | 0.009 | 0.005 |  | `RSolve[a[n + 3] - 3 a[n + 2] + 3 a[n + 1] - a[n] == 0, a[n], n]` |
| H16 | cc-hom | SAME | 0.013 | 0.006 |  | `RSolve[a[n + 3] - 6 a[n + 2] + 11 a[n + 1] - 6 a[n] == 0, a[n], n]` |
| H17 | cc-hom | SAME | 0.014 | 0.006 |  | `RSolve[{a[n + 3] - 6 a[n + 2] + 11 a[n + 1] - 6 a[n] == 0, a[0] == 0, a[1] == 1, a[2] == 5}, a[n], n]` |
| H18 | cc-hom | SAME | 0.081 | 0.005 |  | `RSolve[a[n + 3] == a[n], a[n], n]` |
| H19 | cc-hom | SAME | 0.012 | 0.003 |  | `RSolve[a[n + 4] == a[n], a[n], n]` |
| H20 | cc-hom | EQUIVALENT | 0.012 | 0.007 |  | `RSolve[a[n + 4] == -a[n], a[n], n]` |
| H21 | cc-hom | SAME | 0.093 | 0.007 |  | `RSolve[a[n + 2] - a[n + 1] - 3 a[n] == 0, a[n], n]` |
| H22 | cc-hom | SAME | 0.020 | 0.004 |  | `RSolve[a[n + 2] == 2 a[n + 1] + a[n], a[n], n]` |
| H23 | cc-hom | EQUIVALENT | 0.164 | 0.005 |  | `RSolve[a[n + 3] - a[n + 1] - a[n] == 0, a[n], n]` |
| H24 | cc-hom | SAME | 0.091 | 0.005 |  | `RSolve[a[n + 2] == x a[n + 1] - a[n], a[n], n]` |
| H25 | cc-hom | EQUIVALENT | 0.015 | 0.004 |  | `RSolve[a[n + 2] - (p + q) a[n + 1] + p q a[n] == 0, a[n], n]` |
| H26 | cc-hom | SAME | 0.015 | 0.004 |  | `RSolve[a[n] == 6 a[n - 1] - 9 a[n - 2], a[n], n]` |
| H27 | cc-hom | SAME | 0.018 | 0.004 |  | `RSolve[{a[n] == 6 a[n - 1] - 9 a[n - 2], a[0] == 1, a[1] == 6}, a[n], n]` |
| H28 | cc-hom | SAME | 0.013 | 0.004 |  | `RSolve[a[n + 4] - 2 a[n + 2] + a[n] == 0, a[n], n]` |
| H29 | cc-hom | EQUIVALENT | 0.087 | 0.004 |  | `RSolve[a[n + 2] + a[n + 1] + a[n] == 0, a[n], n]` |
| H30 | cc-hom | SAME | 0.014 | 0.003 |  | `RSolve[a[n + 3] - 7 a[n + 1] + 6 a[n] == 0, a[n], n]` |
| H31 | cc-hom | SAME | 0.023 | 0.004 |  | `RSolve[{a[n + 2] == a[n + 1] + 6 a[n], a[0] == a[1] == 1}, a[n], n]` |
| H32 | cc-hom | SAME | 0.017 | 0.003 |  | `RSolve[2 a[n + 2] - 3 a[n + 1] + a[n] == 0, a[n], n]` |
| H33 | cc-hom | SAME | 0.025 | 0.004 |  | `RSolve[{4 a[n + 2] - 4 a[n + 1] + a[n] == 0, a[0] == 1, a[1] == 1}, a[n], n]` |
| H34 | cc-hom | SAME | 0.015 | 0.004 |  | `RSolve[a[n + 2] - 2 c a[n + 1] + c^2 a[n] == 0, a[n], n]` |
| H35 | cc-hom | SAME | 0.015 | 0.003 |  | `RSolve[a[n + 3] - 2 a[n + 2] - a[n + 1] + 2 a[n] == 0, a[n], n]` |
| H36 | cc-hom | EQUIVALENT | 0.025 | 0.004 |  | `RSolve[a[n + 2] == 2 a[n], a[n], n]` |
| H37 | cc-hom | SAME | 0.018 | 0.004 |  | `RSolve[{a[n + 2] + 9 a[n] == 0, a[0] == 1, a[1] == 0}, a[n], n]` |
| H38 | cc-hom | SAME | 0.015 | 0.004 |  | `RSolve[a[n + 4] - 5 a[n + 2] + 4 a[n] == 0, a[n], n]` |
| N01 | cc-inh | SAME | 0.034 | 0.089 |  | `RSolve[a[n + 1] == 2 a[n] + 1, a[n], n]` |
| N02 | cc-inh | SAME | 0.036 | 0.033 |  | `RSolve[a[n + 1] - 2 a[n] == n, a[n], n]` |
| N03 | cc-inh | EQUIVALENT | 0.028 | 0.010 |  | `RSolve[a[n + 1] - 2 a[n] == 2^n, a[n], n]` |
| N04 | cc-inh | SAME | 0.013 | 0.011 |  | `RSolve[a[n + 1] - a[n] == n, a[n], n]` |
| N05 | cc-inh | EQUIVALENT | 0.013 | 0.015 |  | `RSolve[a[n + 1] - a[n] == n^3, a[n], n]` |
| N06 | cc-inh | EQUIVALENT | 0.023 | 0.033 |  | `RSolve[a[n + 1] - a[n] == n 2^n, a[n], n]` |
| N07 | cc-inh | SAME | 0.013 | 0.015 |  | `RSolve[{a[n + 1] - a[n] == 2 n + 1, a[0] == 0}, a[n], n]` |
| N08 | cc-inh | EQUIVALENT | 0.049 | 0.033 |  | `RSolve[a[n + 1] - 3 a[n] == 5^n, a[n], n]` |
| N09 | cc-inh | EQUIVALENT | 0.017 | 0.005 |  | `RSolve[a[n + 2] - 5 a[n + 1] + 6 a[n] == n^2, a[n], n]` |
| N10 | cc-inh | EQUIVALENT | 0.015 | 0.059 |  | `RSolve[a[n + 2] - 5 a[n + 1] + 6 a[n] == 3^n, a[n], n]` |
| N11 | cc-inh | SAME | 0.045 | 0.008 |  | `RSolve[a[n + 2] - 5 a[n + 1] + 6 a[n] == 4^n, a[n], n]` |
| N12 | cc-inh | EQUIVALENT | 0.017 | 0.027 |  | `RSolve[a[n + 2] - 4 a[n + 1] + 4 a[n] == 2^n, a[n], n]` |
| N13 | cc-inh | SAME | 0.015 | 0.003 |  | `RSolve[a[n + 2] - 2 a[n + 1] + a[n] == 1, a[n], n]` |
| N14 | cc-inh | EQUIVALENT | 0.014 | 0.004 |  | `RSolve[a[n + 2] - 2 a[n + 1] + a[n] == n, a[n], n]` |
| N15 | cc-inh | EQUIVALENT | 0.178 | 0.029 |  | `RSolve[a[n + 2] + a[n] == Cos[n], a[n], n]` |
| N16 | cc-inh | EQUIVALENT | 1.349 | 0.082 |  | `RSolve[a[n + 1] - a[n] == Sin[n], a[n], n]` |
| N17 | cc-inh | EQUIVALENT | 0.011 | 0.003 |  | `RSolve[a[n + 2] - a[n] == n, a[n], n]` |
| N18 | cc-inh | EQUIVALENT | 0.024 | 0.076 |  | `RSolve[a[n + 2] - a[n + 1] - 2 a[n] == 2^n n, a[n], n]` |
| N19 | cc-inh | SAME | 0.016 | 0.005 |  | `RSolve[{a[n + 2] - 3 a[n + 1] + 2 a[n] == 1, a[0] == 0, a[1] == 0}, a[n], n]` |
| N20 | cc-inh | EQUIVALENT | 0.039 | 0.035 |  | `RSolve[a[n] == 2 a[n - 1] + 3^n, a[n], n]` |
| N21 | cc-inh | EQUIVALENT | 0.035 | 0.034 |  | `RSolve[{a[n] == 4 a[n - 1] - 4 a[n - 2] + n 2^n, a[0] == 0, a[1] == 0}, a[n], n]` |
| N22 | cc-inh | EQUIVALENT | 0.026 | 0.019 |  | `RSolve[a[n + 1] == a[n] + (-1)^n, a[n], n]` |
| N23 | cc-inh | SAME | 0.030 | 0.003 |  | `RSolve[a[n + 2] + a[n + 1] - 6 a[n] == 5, a[n], n]` |
| N24 | cc-inh | EQUIVALENT | 0.018 | 0.721 |  | `RSolve[a[n + 2] - 3 a[n + 1] + 2 a[n] == 3^n + n, a[n], n]` |
| N25 | cc-inh | SAME | 0.061 | 0.098 |  | `RSolve[a[n + 1] - 2 a[n] == Cos[Pi n], a[n], n]` |
| N26 | cc-inh | EQUIVALENT | 0.029 | 0.016 |  | `RSolve[a[n + 1] + a[n] == n (-1)^n, a[n], n]` |
| N27 | cc-inh | SAME | 0.138 | 0.005 |  | `RSolve[a[n + 3] - a[n] == 1, a[n], n]` |
| N28 | cc-inh | EQUIVALENT | 0.350 | 0.033 |  | `RSolve[a[n + 2] + 4 a[n] == Sin[n], a[n], n]` |
| N29 | cc-inh | EQUIVALENT | 0.024 | 0.123 |  | `RSolve[a[n + 1] - a[n] == n^2 + 2^n, a[n], n]` |
| N30 | cc-inh | SAME | 0.044 | 0.026 |  | `RSolve[{a[n + 1] == 3 a[n] - 2, a[0] == 5}, a[n], n]` |
| N31 | cc-inh | EQUIVALENT | 0.043 | 0.032 |  | `RSolve[a[n + 1] - b a[n] == c, a[n], n]` |
| N32 | cc-inh | SAME | 0.055 | 0.003 |  | `RSolve[a[n + 2] - a[n + 1] - a[n] == 1, a[n], n]` |
| N33 | cc-inh | EQUIVALENT | 0.089 | 0.049 |  | `RSolve[a[n + 1] - 2 a[n] == n^2 3^n, a[n], n]` |
| N34 | cc-inh | REF-FAIL | 0.067 | 3.353 | differenceroot | `RSolve[a[n + 2] + a[n] == Cos[Pi n/2], a[n], n]` |
| C01 | classic | SAME | 0.030 | 0.003 |  | `RSolve[{f[n + 2] == f[n + 1] + f[n], f[0] == 0, f[1] == 1}, f[n], n]` |
| C02 | classic | SAME | 0.029 | 0.003 |  | `RSolve[{f[n + 2] == f[n + 1] + f[n], f[1] == 1, f[2] == 1}, f[n], n]` |
| C03 | classic | SAME | 0.076 | 0.002 |  | `RSolve[f[n + 2] == f[n + 1] + f[n], f, n]` |
| C04 | classic | SAME | 0.022 | 0.003 |  | `RSolve[{l[n + 2] == l[n + 1] + l[n], l[0] == 2, l[1] == 1}, l[n], n]` |
| C05 | classic | EQUIVALENT | 0.041 | 0.006 |  | `RSolve[{p[n + 2] == 2 p[n + 1] + p[n], p[0] == 0, p[1] == 1}, p[n], n]` |
| C06 | classic | SAME | 0.027 | 0.004 |  | `RSolve[{j[n + 2] == j[n + 1] + 2 j[n], j[0] == 0, j[1] == 1}, j[n], n]` |
| C07 | classic | SAME | 0.036 | 0.025 |  | `RSolve[{t[n] == 2 t[n - 1] + 1, t[0] == 0}, t[n], n]` |
| C08 | classic | EQUIVALENT | 0.214 | 1.260 |  | `RSolve[{t[n + 3] == t[n + 2] + t[n + 1] + t[n], t[0] == 0, t[1] == 0, t[2] == 1}, t[n], n]` |
| C09 | classic | EQUIVALENT | 0.160 | 1.554 |  | `RSolve[{p[n + 3] == p[n + 1] + p[n], p[0] == p[1] == p[2] == 1}, p[n], n]` |
| C10 | classic | EQUIVALENT | 0.130 | 0.038 |  | `RSolve[{p[n + 3] == p[n + 1] + p[n], p[0] == 3, p[1] == 0, p[2] == 2}, p[n], n]` |
| C11 | classic | EQUIVALENT | 0.112 | 0.044 |  | `RSolve[{c[n + 1] == (4 n + 2)/(n + 2) c[n], c[0] == 1}, c[n], n]` |
| C12 | classic | SAME | 0.099 | 0.336 |  | `RSolve[{d[n] == n d[n - 1] + (-1)^n, d[0] == 1}, d[n], n]` |
| C13 | classic | SAME | 0.094 | 0.405 |  | `RSolve[{d[n] == (n - 1) (d[n - 1] + d[n - 2]), d[0] == 1, d[1] == 0}, d[n], n]` |
| C14 | classic | SAME | 0.016 | 0.015 |  | `RSolve[{l[n] == l[n - 1] + n, l[0] == 1}, l[n], n]` |
| C15 | classic | SAME | 0.018 | 0.017 |  | `RSolve[{q[n] == q[n - 1] + 2 n - 1, q[0] == 0}, q[n], n]` |
| C16 | classic | EQUIVALENT | 0.021 | 0.017 |  | `RSolve[{s[n] == s[n - 1] + n^2, s[0] == 0}, s[n], n]` |
| C17 | classic | EQUIVALENT | 0.022 | 0.012 |  | `RSolve[{f[n] == n f[n - 1], f[0] == 1}, f[n], n]` |
| C18 | classic | EQUIVALENT | 0.026 | 0.020 |  | `RSolve[{h[n] == h[n - 1] + 1/n, h[1] == 1}, h[n], n]` |
| C19 | classic | SAME | 0.015 | 0.006 |  | `RSolve[{a[n + 2] == 3 a[n + 1] - 2 a[n], a[0] == 0, a[1] == 1}, a[n], n]` |
| C20 | classic | SAME | 0.030 | 0.028 |  | `RSolve[{a[n] == 2 a[n - 1] + 1, a[1] == 1}, a[n], n]` |
| C21 | classic | SAME | 0.012 | 0.005 |  | `RSolve[{y[n + 2] - y[n + 1] - 2 y[n] == 0, y[0] == 1, y[1] == 2}, y[n], n]` |
| C22 | classic | SAME | 0.034 | 0.006 |  | `RSolve[{u[n + 2] == 4 u[n + 1] - u[n], u[0] == 1, u[1] == 2}, u[n], n]` |
| C23 | classic | SAME | 0.033 | 0.036 |  | `RSolve[{w[n + 1] == 2 w[n] + n, w[0] == 1}, w[n], n]` |
| C24 | classic | SAME | 0.015 | 0.011 |  | `RSolve[{x[n + 1] == x[n]/(1 + x[n]), x[0] == 1}, x[n], n]` |
| C25 | classic | SAME | 0.048 | 0.038 |  | `RSolve[{g[n] == 3 g[n - 1] + 2^n, g[0] == 1}, g[n], n]` |
| C26 | classic | SAME | 0.074 | 0.127 |  | `RSolve[{a[n + 1] == (n + 1) a[n] + 1, a[0] == 1}, a[n], n]` |
| C27 | classic | SAME | 0.015 | 0.006 |  | `RSolve[{a[n + 2] == 6 a[n + 1] - 9 a[n], a[0] == 1, a[1] == 3}, a[n], n]` |
| C28 | classic | EQUIVALENT | 0.036 | 0.011 |  | `RSolve[{y[n + 1] == 1.5 y[n], y[0] == 2}, y[n], n]` |
| C29 | classic | SAME | 0.034 | 0.026 |  | `RSolve[{m[n + 1] == 2 m[n] + 1, m[1] == 1}, m, n]` |
| C30 | classic | SAME | 0.029 | 0.018 |  | `RSolveValue[{f[n + 2] == f[n + 1] + f[n], f[0] == 0, f[1] == 1}, f[n], n]` |
| V01 | var1 | EQUIVALENT | 0.051 | 0.009 |  | `RSolve[a[n + 1] == (n + 1) a[n], a[n], n]` |
| V02 | var1 | EQUIVALENT | 0.043 | 0.009 |  | `RSolve[a[n + 1] == n a[n], a[n], n]` |
| V03 | var1 | EQUIVALENT | 0.013 | 0.012 |  | `RSolve[a[n + 1] == (n + 2)/(n + 1) a[n], a[n], n]` |
| V04 | var1 | SAME | 0.113 | 0.029 |  | `RSolve[(n + 1) a[n + 1] == 2 (2 n + 1) a[n], a[n], n]` |
| V05 | var1 | EQUIVALENT | 0.090 | 0.016 |  | `RSolve[a[n + 1] == a[n] + 1/(n + 1), a[n], n]` |
| V06 | var1 | SAME | 0.097 | 0.112 |  | `RSolve[a[n + 1] == a[n] + 1/(n + 1)!, a[n], n]` |
| V07 | var1 | SAME | 0.014 | 0.027 |  | `RSolve[a[n + 1] == a[n] + 1/((n + 1) (n + 2)), a[n], n]` |
| V08 | var1 | SAME | 0.052 | 0.098 |  | `RSolve[{a[n + 1] == (n + 1) a[n] + 1, a[0] == 1}, a[n], n]` |
| V09 | var1 | EQUIVALENT | 0.048 | 0.014 |  | `RSolve[a[n + 1] == 2 (n + 1) a[n], a[n], n]` |
| V10 | var1 | EQUIVALENT | 0.177 | 0.010 |  | `RSolve[a[n + 1] == (n + 1)^2 a[n], a[n], n]` |
| V11 | var1 | EQUIVALENT | 0.209 | 0.016 |  | `RSolve[a[n + 1] == a[n]/(n + 1), a[n], n]` |
| V12 | var1 | EQUIVALENT | 0.068 | 0.012 |  | `RSolve[{a[n + 1] == (n + 1) a[n] + (n + 1)!, a[0] == 0}, a[n], n]` |
| V13 | var1 | EQUIVALENT | 0.044 | 0.107 |  | `RSolve[a[n + 1] == a[n] + n!, a[n], n]` |
| V14 | var1 | EQUIVALENT | 0.048 | 0.008 |  | `RSolve[a[n + 1] == (n + 3) a[n], a[n], n]` |
| V15 | var1 | SAME | 0.031 | 0.022 |  | `RSolve[n a[n] == (n - 2) a[n - 1] + 2, a[n], n]` |
| V16 | var1 | SAME | 0.075 | 0.011 |  | `RSolve[a[n + 1] == (2 n + 1) a[n], a[n], n]` |
| V17 | var1 | EQUIVALENT | 0.386 | 0.032 |  | `RSolve[a[n + 1] == a[n] + 1/(n^2 + 1), a[n], n]` |
| V18 | var1 | EQUIVALENT | 0.017 | 0.011 |  | `RSolve[{a[n + 1] == (n + 1)/(n + 3) a[n], a[0] == 1}, a[n], n]` |
| V19 | var1 | SAME | 0.033 | 0.034 |  | `RSolve[a[n + 1] == 2^n a[n], a[n], n]` |
| V20 | var1 | EQUIVALENT | 0.381 | 0.018 |  | `RSolve[a[n + 1] == a[n] + 1/(n + 1)^2, a[n], n]` |
| V21 | var1 | EQUIVALENT | 0.040 | 0.038 |  | `RSolve[{a[n] == a[n - 1] + n 2^n, a[0] == 0}, a[n], n]` |
| V22 | var1 | EQUIVALENT | 0.097 | 0.059 |  | `RSolve[a[n + 1] == (n + 1) a[n] + n, a[n], n]` |
| V23 | var1 | EQUIVALENT | 0.015 | 0.014 |  | `RSolve[(n + 1) a[n + 1] - n a[n] == 1, a[n], n]` |
| V24 | var1 | EQUIVALENT | 0.071 | 0.023 |  | `RSolve[a[n + 1] == x/(n + 1) a[n], a[n], n]` |
| V25 | var1 | EQUIVALENT | 0.016 | 0.011 |  | `RSolve[{(n + 2) a[n + 1] == n a[n], a[1] == 1}, a[n], n]` |
| V26 | var1 | EQUIVALENT | 0.014 | 0.018 |  | `RSolve[a[n + 1] == a[n] + Binomial[n, 2], a[n], n]` |
| P01 | poly | EQUIVALENT | 0.044 | 0.023 |  | `RSolve[(n + 2) a[n + 2] - (2 n + 3) a[n + 1] + (n + 1) a[n] == 0, a[n], n]` |
| P02 | poly | EQUIVALENT | 0.165 | 0.373 |  | `RSolve[a[n + 2] - (n + 1) (a[n + 1] + a[n]) == 0, a[n], n]` |
| P03 | poly | EQUIVALENT | 0.181 | 0.399 |  | `RSolve[a[n] == (n - 1) (a[n - 1] + a[n - 2]), a[n], n]` |
| P04 | poly | EQUIVALENT | 0.072 | 0.106 |  | `RSolve[a[n + 2] - (n + 2) a[n + 1] + (n + 1) a[n] == 0, a[n], n]` |
| P05 | poly | DIFFERENT-BUT-CORRECT | 0.302 | 0.016 | another family | `RSolve[a[n + 2] - 3 (n + 1) a[n + 1] + 2 n (n + 1) a[n] == 0, a[n], n]` |
| P06 | poly | UNEVALUATED | 0.062 | 0.150 |  | `RSolve[(n + 1) a[n + 2] - (3 n + 4) a[n + 1] + 2 (n + 1) a[n] == 0, a[n], n]` |
| P07 | poly | REF-FAIL | 0.010 | 0.045 | both decline a closed form (reference: DifferenceRoot) | `RSolve[a[n + 2] - 2 n a[n + 1] + (n^2 - 1) a[n] == 0, a[n], n]` |
| P08 | poly | EQUIVALENT | 0.047 | 0.024 |  | `RSolve[(n + 3) a[n + 2] - (2 n + 5) a[n + 1] + (n + 2) a[n] == 0, a[n], n]` |
| P09 | poly | EQUIVALENT | 0.392 | 0.127 |  | `RSolve[a[n + 2] - (2 n + 3) a[n + 1] + (n + 1)^2 a[n] == 0, a[n], n]` |
| P10 | poly | SAME | 0.378 | 0.126 |  | `RSolve[n a[n + 2] - (n + 1) a[n + 1] + a[n] == 0, a[n], n]` |
| P11 | poly | EQUIVALENT | 0.728 | 0.190 |  | `RSolve[(n + 2) a[n + 2] - (n + 3) a[n + 1] + a[n] == 0, a[n], n]` |
| P12 | poly | EQUIVALENT | 0.049 | 0.128 |  | `RSolve[a[n + 2] - (n + 3) a[n + 1] + (n + 2) a[n] == 0, a[n], n]` |
| P13 | poly | EQUIVALENT | 0.443 | 0.092 |  | `RSolve[(n + 1) (n + 2) a[n + 2] - 3 (n + 1) a[n + 1] + 2 a[n] == 0, a[n], n]` |
| P14 | poly | EQUIVALENT | 0.040 | 0.029 |  | `RSolve[{(n + 2) a[n + 2] - (2 n + 3) a[n + 1] + (n + 1) a[n] == 0, a[0] == 0, a[1] == 1}, a[n], n]` |
| P15 | poly | EQUIVALENT | 1.392 | 0.359 |  | `RSolve[a[n + 2] - (n + 1) a[n + 1] - (n + 1) a[n] == 0, a[n], n]` |
| P16 | poly | SAME | 0.079 | 0.031 |  | `RSolve[2 (n + 1) a[n + 1] - (n + 2) a[n + 2] == 0, a[n], n]` |
| P17 | poly | SAME | 0.171 | 0.059 |  | `RSolve[(n + 2) a[n + 2] - (n + 1) a[n] == 0, a[n], n]` |
| P18 | poly | EQUIVALENT | 0.108 | 0.030 |  | `RSolve[a[n + 2] - 4 a[n + 1] + 4 a[n] == 2^n/(n + 1), a[n], n]` |
| P19 | poly | EQUIVALENT | 0.107 | 0.161 |  | `RSolve[a[n + 2] - (n + 2) a[n + 1] + n a[n] == 0, a[n], n]` |
| P20 | poly | EQUIVALENT | 0.026 | 0.025 |  | `RSolve[(n + 1) a[n + 2] - (2 n + 3) a[n + 1] + (n + 2) a[n] == 0, a[n], n]` |
| P21 | poly | SAME | 0.416 | 0.013 |  | `RSolve[a[n + 2] == (n + 1) a[n], a[n], n]` |
| P22 | poly | REF-FAIL | 0.009 | 0.019 | both decline a closed form (reference: DifferenceRoot) | `RSolve[a[n + 2] - a[n + 1] - (n + 1) a[n] == 0, a[n], n]` |
| S01 | sys | EQUIVALENT | 0.481 | 1.366 |  | `RSolve[{a[n + 1] == a[n] + b[n], b[n + 1] == a[n]}, {a, b}, n]` |
| S02 | sys | SAME | 0.029 | 0.110 |  | `RSolve[{a[n + 1] == 2 a[n] + b[n], b[n + 1] == a[n] + 2 b[n], a[0] == 1, b[0] == 0}, {a[n], b[n]}, n]` |
| S03 | sys | EQUIVALENT | 0.057 | 0.207 |  | `RSolve[{x[n + 1] == y[n], y[n + 1] == -x[n]}, {x, y}, n]` |
| S04 | sys | SAME | 0.050 | 0.125 |  | `RSolve[{x[n + 1] == 3 x[n] - y[n], y[n + 1] == x[n] + y[n], x[0] == 1, y[0] == 1}, {x[n], y[n]}, n]` |
| S05 | sys | EQUIVALENT | 0.038 | 0.159 |  | `RSolve[{a[n + 1] == 4 a[n] - 2 b[n], b[n + 1] == a[n] + b[n]}, {a[n], b[n]}, n]` |
| S06 | sys | SAME | 0.059 | 0.206 |  | `RSolve[{a[n + 1] == a[n] + 2 b[n], b[n + 1] == 3 a[n] + 2 b[n], a[0] == 1, b[0] == 2}, {a[n], b[n]}, n]` |
| S07 | sys | EQUIVALENT | 2.228 | 2.008 |  | `RSolve[{a[n + 1] == b[n], b[n + 1] == c[n], c[n + 1] == a[n]}, {a[n], b[n], c[n]}, n]` |
| S08 | sys | SAME | 0.030 | 0.174 |  | `RSolve[{a[n + 1] == a[n] + b[n] + 1, b[n + 1] == b[n], a[0] == 0, b[0] == 1}, {a[n], b[n]}, n]` |
| S09 | sys | SAME | 0.045 | 0.135 |  | `RSolve[{a[n + 1] == 2 a[n] + n, b[n + 1] == a[n] - b[n], a[0] == 0, b[0] == 0}, {a[n], b[n]}, n]` |
| S10 | sys | SAME | 0.028 | 0.119 |  | `RSolve[{u[n + 1] == 2 u[n] - v[n], v[n + 1] == -u[n] + 2 v[n], u[0] == 2, v[0] == 0}, {u[n], v[n]}, n]` |
| S11 | sys | EQUIVALENT | 0.258 | 0.993 |  | `RSolve[{a[n + 1] == 5 a[n] + 3 b[n], b[n + 1] == -2 a[n] - b[n]}, {a[n], b[n]}, n]` |
| S12 | sys | SAME | 0.018 | 0.041 |  | `RSolve[{x[n + 1] == x[n] + y[n], y[n + 1] == y[n], x[0] == 0, y[0] == 1}, {x[n], y[n]}, n]` |
| S13 | sys | EQUIVALENT | 0.040 | 2.375 |  | `RSolve[{a[n + 1] == b[n] + 2^n, b[n + 1] == a[n], a[0] == 0, b[0] == 0}, {a[n], b[n]}, n]` |
| S14 | sys | SAME | 0.029 | 0.187 |  | `RSolveValue[{a[n + 1] == 2 a[n] + b[n], b[n + 1] == a[n] + 2 b[n], a[0] == 1, b[0] == 0}, {a[n], b[n]}, n]` |
| S15 | sys | SAME | 0.043 | 0.110 |  | `RSolve[{a[n + 1] == 3 a[n] + b[n], b[n + 1] == -a[n] + b[n], a[0] == 1, b[0] == 0}, {a[n], b[n]}, n]` |
| L01 | nonlin | SAME | 0.010 | 0.010 |  | `RSolve[a[n + 1] == a[n]^2, a[n], n]` |
| L02 | nonlin | SAME | 0.015 | 0.097 |  | `RSolve[{a[n + 1] == a[n]^2, a[0] == 2}, a[n], n]` |
| L03 | nonlin | SAME | 0.009 | 0.007 |  | `RSolve[a[n + 1] == 3 a[n]^2, a[n], n]` |
| L04 | nonlin | SAME | 0.016 | 0.007 |  | `RSolve[a[n + 1] == a[n]/(1 + a[n]), a[n], n]` |
| L05 | nonlin | EQUIVALENT | 0.033 | 0.007 |  | `RSolve[a[n + 1] == (2 a[n] + 1)/(a[n] + 2), a[n], n]` |
| L06 | nonlin | EQUIVALENT | 0.080 | 0.004 |  | `RSolve[a[n + 1] == 1/(1 + a[n]), a[n], n]` |
| L07 | nonlin | EQUIVALENT | 0.013 | 0.010 |  | `RSolve[{a[n + 1] == a[n]^3, a[0] == 2}, a[n], n]` |
| L08 | nonlin | EQUIVALENT | 0.040 | 0.025 |  | `RSolve[a[n + 1] == a[n]/(2 + a[n]), a[n], n]` |
| L09 | nonlin | SAME | 0.040 | 0.025 |  | `RSolve[{a[n + 1] == 2 a[n]/(1 + a[n]), a[0] == 1/3}, a[n], n]` |
| L10 | nonlin | EQUIVALENT | 0.201 | 0.019 |  | `RSolve[a[n + 1] == Sqrt[a[n]], a[n], n]` |
| L11 | nonlin | EQUIVALENT | 0.010 | 0.006 |  | `RSolve[a[n + 1] == 1/a[n], a[n], n]` |
| L12 | nonlin | SAME | 0.044 | 0.013 |  | `RSolve[a[n + 1] == 2 a[n]^2 - 1, a[n], n]` |
| L13 | nonlin | EQUIVALENT | 0.010 | 0.005 |  | `RSolve[a[n + 1] a[n] == 1, a[n], n]` |
| L14 | nonlin | SAME | 0.014 | 0.011 |  | `RSolve[{a[n + 1] == a[n]^2/2, a[0] == 4}, a[n], n]` |
| O01 | other | UNEVALUATED | 0.008 | 0.024 |  | `RSolve[a[q n] == 2 a[n], a[n], n]` |
| O02 | other | UNEVALUATED | 0.005 | 0.126 |  | `RSolve[a[2 n] == a[n] + 1, a[n], n]` |
| O03 | other | EQUIVALENT | 0.215 | 0.004 |  | `RSolve[a[n + 1] == a[n] + a[n - 1] + a[n - 2], a[n], n]` |
| O04 | other | SAME | 0.017 | 0.151 |  | `RSolve[a[n + 1] == a[n] + 1/Log[n + 2], a[n], n]` |
| O05 | other | UNEVALUATED | 0.009 | 0.006 |  | `RSolve[a[n + 2] == n a[n + 1] + a[n], a[n], n]` |
| O06 | other | SAME | 0.013 | 0.113 | no solution | `RSolve[{a[n + 1] - a[n] == 0, a[0] == 1, a[0] == 2}, a[n], n]` |
| O07 | other | SAME | 0.009 | 0.096 | both unevaluated | `RSolve[a[n + 1] == a[n] + n, a[n], m]` |
| O08 | other | UNEVALUATED | 0.010 | 0.090 |  | `RSolve[a[n + 1]^2 == a[n], a[n], n]` |
| O09 | other | SAME | 0.043 | 0.047 |  | `RSolve[{a[n + 1] == 2 a[n] + b, a[0] == 0}, a[n], n]` |
| O10 | other | EQUIVALENT | 0.091 | 0.016 |  | `RSolve[a[n + 2] - 2 Cos[t] a[n + 1] + a[n] == 0, a[n], n]` |

## Outputs

**I01** `RSolve[{a[n] == 3 a[n - 1], a[0] == 2}, a[n], n]`

- Mathilda: `{{a[n] -> 2*3^n}}`
- reference: `{{a[n] -> 2*3^n}}`

**I02** `RSolve[a[n] == a[n - 1] + 2 a[n - 2], a[n], n]`

- Mathilda: `{{a[n] -> (-1)^n*C[1] + 2^n*C[2]}}`
- reference: `{{a[n] -> (-1)^n*C[1] + 2^n*C[2]}}`

**I03** `RSolve[{a[n] == a[n - 1] + 2 a[n - 2], a[0] == a[1] == 1}, a[n], n]`

- Mathilda: `{{a[n] -> ((-1)^n + 2^(1 + n))/3}}`
- reference: `{{a[n] -> ((-1)^n + 2^(1 + n))/3}}`

**H01** `RSolve[a[n + 1] == 2 a[n], a[n], n]`

- Mathilda: `{{a[n] -> 2^(-1 + n)*C[1]}}`
- reference: `{{a[n] -> 2^(-1 + n)*C[1]}}`

**H02** `RSolve[a[n + 1] == -a[n], a[n], n]`

- Mathilda: `{{a[n] -> (-1)^(-1 + n)*C[1]}}`
- reference: `{{a[n] -> (-1)^(-1 + n)*C[1]}}`

**H03** `RSolve[a[n + 1] == k a[n], a[n], n]`

- Mathilda: `{{a[n] -> k^(-1 + n)*C[1]}}`
- reference: `{{a[n] -> k^(-1 + n)*C[1]}}`

**H04** `RSolve[{a[n + 1] == 5 a[n], a[0] == 3}, a[n], n]`

- Mathilda: `{{a[n] -> 3*5^n}}`
- reference: `{{a[n] -> 3*5^n}}`

**H05** `RSolve[{a[n + 1] == 5 a[n], a[2] == 3}, a, n]`

- Mathilda: `{{a -> Function[{n}, 3*5^(-2 + n)]}}`
- reference: `{{a -> Function[{n}, 3*5^(-2 + n)]}}`

**H06** `RSolve[a[n + 2] - 5 a[n + 1] + 6 a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> 2^n*C[1] + 3^n*C[2]}}`
- reference: `{{a[n] -> 2^n*C[1] + 3^n*C[2]}}`

**H07** `RSolve[a[n + 2] - 5 a[n + 1] + 6 a[n] == 0, a, n]`

- Mathilda: `{{a -> Function[{n}, 2^n*C[1] + 3^n*C[2]]}}`
- reference: `{{a -> Function[{n}, 2^n*C[1] + 3^n*C[2]]}}`

**H08** `RSolve[{a[n + 2] - 5 a[n + 1] + 6 a[n] == 0, a[0] == 1, a[1] == 4}, a[n], n]`

- Mathilda: `{{a[n] -> -2^n + 2*3^n}}`
- reference: `{{a[n] -> -2^n + 2*3^n}}`

**H09** `RSolve[a[n + 2] == a[n], a[n], n]`

- Mathilda: `{{a[n] -> C[1] + (-1)^n*C[2]}}`
- reference: `{{a[n] -> C[1] + (-1)^n*C[2]}}`

**H10** `RSolve[a[n + 2] + a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> I^n*C[1] + (-I)^n*C[2]}}`
- reference: `{{a[n] -> I^n*C[1] + (-I)^n*C[2]}}`

**H11** `RSolve[a[n + 2] == -4 a[n], a[n], n]`

- Mathilda: `{{a[n] -> (2*I)^n*C[1] + (-2*I)^n*C[2]}}`
- reference: `{{a[n] -> (2*I)^n*C[1] + (-2*I)^n*C[2]}}`

**H12** `RSolve[a[n + 2] - 2 a[n + 1] + 2 a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> (1 - I)^n*C[1] + (1 + I)^n*C[2]}}`
- reference: `{{a[n] -> (1 - I)^n*C[1] + (1 + I)^n*C[2]}}`

**H13** `RSolve[a[n + 2] - 4 a[n + 1] + 4 a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> 2^n*C[1] + 2^n*n*C[2]}}`
- reference: `{{a[n] -> 2^n*C[1] + 2^n*n*C[2]}}`

**H14** `RSolve[{a[n + 2] - 4 a[n + 1] + 4 a[n] == 0, a[0] == 1, a[1] == 3}, a[n], n]`

- Mathilda: `{{a[n] -> 2^(-1 + n)*(2 + n)}}`
- reference: `{{a[n] -> 2^(-1 + n)*(2 + n)}}`

**H15** `RSolve[a[n + 3] - 3 a[n + 2] + 3 a[n + 1] - a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> C[1] + n*C[2] + n^2*C[3]}}`
- reference: `{{a[n] -> C[1] + n*C[2] + n^2*C[3]}}`

**H16** `RSolve[a[n + 3] - 6 a[n + 2] + 11 a[n + 1] - 6 a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> C[1] + 2^n*C[2] + 3^n*C[3]}}`
- reference: `{{a[n] -> C[1] + 2^n*C[2] + 3^n*C[3]}}`

**H17** `RSolve[{a[n + 3] - 6 a[n + 2] + 11 a[n + 1] - 6 a[n] == 0, a[0] == 0, a[1] == 1, a[2] == 5}, a[n], n]`

- Mathilda: `{{a[n] -> -2^n + 3^n}}`
- reference: `{{a[n] -> -2^n + 3^n}}`

**H18** `RSolve[a[n + 3] == a[n], a[n], n]`

- Mathilda: `{{a[n] -> C[1] + (-1/2 + (I/2)*Sqrt[3])^n*C[2] + (-1/2 + (-1/2*I)*Sqrt[3])^n*C[3]}}`
- reference: `{{a[n] -> C[1] + (-1/2 + (I/2)*Sqrt[3])^n*C[2] + (-1/2 - (I/2)*Sqrt[3])^n*C[3]}}`

**H19** `RSolve[a[n + 4] == a[n], a[n], n]`

- Mathilda: `{{a[n] -> C[1] + I^n*C[2] + (-1)^n*C[3] + (-I)^n*C[4]}}`
- reference: `{{a[n] -> C[1] + I^n*C[2] + (-1)^n*C[3] + (-I)^n*C[4]}}`

**H20** `RSolve[a[n + 4] == -a[n], a[n], n]`

- Mathilda: `{{a[n] -> ((1 + I)/Sqrt[2])^n*C[1] + ((-1 + I)/Sqrt[2])^n*C[2] + ((-1 - I)/Sqrt[2])^n*C[3] + ((1 - I)/Sqrt[2])^n*C[4]}}`
- reference: `{{a[n] -> ((1 + I)^n*C[1])/2^(n/2) + ((-1 + I)^n*C[2])/2^(n/2) + ((-1 - I)^n*C[3])/2^(n/2) + ((1 - I)^n*C[4])/2^(n/2)}}`

**H21** `RSolve[a[n + 2] - a[n + 1] - 3 a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> (1/2 - Sqrt[13]/2)^n*C[1] + (1/2 + Sqrt[13]/2)^n*C[2]}}`
- reference: `{{a[n] -> (1/2 - Sqrt[13]/2)^n*C[1] + (1/2 + Sqrt[13]/2)^n*C[2]}}`

**H22** `RSolve[a[n + 2] == 2 a[n + 1] + a[n], a[n], n]`

- Mathilda: `{{a[n] -> (1 - Sqrt[2])^n*C[1] + (1 + Sqrt[2])^n*C[2]}}`
- reference: `{{a[n] -> (1 - Sqrt[2])^n*C[1] + (1 + Sqrt[2])^n*C[2]}}`

**H23** `RSolve[a[n + 3] - a[n + 1] - a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> C[1]*Root[-1 - #1 + #1^3 &, 1]^n + C[2]*Root[-1 - #1 + #1^3 &, 2]^n + C[3]*Root[-1 - #1 + #1^3 &, 3]^n}}`
- reference: `{{a[n] -> C[1]*Root[-1 - #1 + #1^3 & , 1, 0]^n + C[2]*Root[-1 - #1 + #1^3 & , 2, 0]^n + C[3]*Root[-1 - #1 + #1^3 & , 3, 0]^n}}`

**H24** `RSolve[a[n + 2] == x a[n + 1] - a[n], a[n], n]`

- Mathilda: `{{a[n] -> ((x - Sqrt[-4 + x^2])^n*C[1])/2^n + ((x + Sqrt[-4 + x^2])^n*C[2])/2^n}}`
- reference: `{{a[n] -> ((x - Sqrt[-4 + x^2])^n*C[1])/2^n + ((x + Sqrt[-4 + x^2])^n*C[2])/2^n}}`

**H25** `RSolve[a[n + 2] - (p + q) a[n + 1] + p q a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> p^n*C[1] + q^n*C[2]}}`
- reference: `{{a[n] -> q^n*C[1] + p^n*C[2]}}`

**H26** `RSolve[a[n] == 6 a[n - 1] - 9 a[n - 2], a[n], n]`

- Mathilda: `{{a[n] -> 3^n*C[1] + 3^n*n*C[2]}}`
- reference: `{{a[n] -> 3^n*C[1] + 3^n*n*C[2]}}`

**H27** `RSolve[{a[n] == 6 a[n - 1] - 9 a[n - 2], a[0] == 1, a[1] == 6}, a[n], n]`

- Mathilda: `{{a[n] -> 3^n*(1 + n)}}`
- reference: `{{a[n] -> 3^n*(1 + n)}}`

**H28** `RSolve[a[n + 4] - 2 a[n + 2] + a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> (-1)^n*C[1] + (-1)^n*n*C[2] + C[3] + n*C[4]}}`
- reference: `{{a[n] -> (-1)^n*C[1] + (-1)^n*n*C[2] + C[3] + n*C[4]}}`

**H29** `RSolve[a[n + 2] + a[n + 1] + a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> (-(-1)^(1/3))^n*C[1] + (-1)^((2*n)/3)*C[2]}}`
- reference: `{{a[n] -> (-1/2 - (I/2)*Sqrt[3])^n*C[1] + (-1/2 + (I/2)*Sqrt[3])^n*C[2]}}`

**H30** `RSolve[a[n + 3] - 7 a[n + 1] + 6 a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> (-3)^n*C[1] + C[2] + 2^n*C[3]}}`
- reference: `{{a[n] -> (-3)^n*C[1] + C[2] + 2^n*C[3]}}`

**H31** `RSolve[{a[n + 2] == a[n + 1] + 6 a[n], a[0] == a[1] == 1}, a[n], n]`

- Mathilda: `{{a[n] -> ((-1)^n*2^(1 + n) + 3^(1 + n))/5}}`
- reference: `{{a[n] -> ((-1)^n*2^(1 + n) + 3^(1 + n))/5}}`

**H32** `RSolve[2 a[n + 2] - 3 a[n + 1] + a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> C[1]/2^n + C[2]}}`
- reference: `{{a[n] -> C[1]/2^n + C[2]}}`

**H33** `RSolve[{4 a[n + 2] - 4 a[n + 1] + a[n] == 0, a[0] == 1, a[1] == 1}, a[n], n]`

- Mathilda: `{{a[n] -> (1 + n)/2^n}}`
- reference: `{{a[n] -> (1 + n)/2^n}}`

**H34** `RSolve[a[n + 2] - 2 c a[n + 1] + c^2 a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> c^n*C[1] + c^n*n*C[2]}}`
- reference: `{{a[n] -> c^n*C[1] + c^n*n*C[2]}}`

**H35** `RSolve[a[n + 3] - 2 a[n + 2] - a[n + 1] + 2 a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> (-1)^n*C[1] + C[2] + 2^n*C[3]}}`
- reference: `{{a[n] -> (-1)^n*C[1] + C[2] + 2^n*C[3]}}`

**H36** `RSolve[a[n + 2] == 2 a[n], a[n], n]`

- Mathilda: `{{a[n] -> 2^(n/2)*C[1] + (-Sqrt[2])^n*C[2]}}`
- reference: `{{a[n] -> 2^(n/2)*C[1] + (-1)^n*2^(n/2)*C[2]}}`

**H37** `RSolve[{a[n + 2] + 9 a[n] == 0, a[0] == 1, a[1] == 0}, a[n], n]`

- Mathilda: `{{a[n] -> ((-3*I)^n + (3*I)^n)/2}}`
- reference: `{{a[n] -> ((-3*I)^n + (3*I)^n)/2}}`

**H38** `RSolve[a[n + 4] - 5 a[n + 2] + 4 a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> (-2)^n*C[1] + (-1)^n*C[2] + C[3] + 2^n*C[4]}}`
- reference: `{{a[n] -> (-2)^n*C[1] + (-1)^n*C[2] + C[3] + 2^n*C[4]}}`

**N01** `RSolve[a[n + 1] == 2 a[n] + 1, a[n], n]`

- Mathilda: `{{a[n] -> -1 + 2^n + 2^(-1 + n)*C[1]}}`
- reference: `{{a[n] -> -1 + 2^n + 2^(-1 + n)*C[1]}}`

**N02** `RSolve[a[n + 1] - 2 a[n] == n, a[n], n]`

- Mathilda: `{{a[n] -> -1 + 2^n - n + 2^(-1 + n)*C[1]}}`
- reference: `{{a[n] -> -1 + 2^n - n + 2^(-1 + n)*C[1]}}`

**N03** `RSolve[a[n + 1] - 2 a[n] == 2^n, a[n], n]`

- Mathilda: `{{a[n] -> 2^(-1 + n)*(n + C[1])}}`
- reference: `{{a[n] -> 2^(-1 + n)*n + 2^(-1 + n)*C[1]}}`

**N04** `RSolve[a[n + 1] - a[n] == n, a[n], n]`

- Mathilda: `{{a[n] -> ((-1 + n)*n)/2 + C[1]}}`
- reference: `{{a[n] -> ((-1 + n)*n)/2 + C[1]}}`

**N05** `RSolve[a[n + 1] - a[n] == n^3, a[n], n]`

- Mathilda: `{{a[n] -> ((-1 + n)^2*n^2)/4 + C[1]}}`
- reference: `{{a[n] -> ((-1 + n)*n*(-n + n^2))/4 + C[1]}}`

**N06** `RSolve[a[n + 1] - a[n] == n 2^n, a[n], n]`

- Mathilda: `{{a[n] -> 2 + 2^n*(-2 + n) + C[1]}}`
- reference: `{{a[n] -> 2 - 2^(1 + n) + 2^n*n + C[1]}}`

**N07** `RSolve[{a[n + 1] - a[n] == 2 n + 1, a[0] == 0}, a[n], n]`

- Mathilda: `{{a[n] -> n^2}}`
- reference: `{{a[n] -> n^2}}`

**N08** `RSolve[a[n + 1] - 3 a[n] == 5^n, a[n], n]`

- Mathilda: `{{a[n] -> 5^n/2 + 3^n*(-1/2 + C[1]/3)}}`
- reference: `{{a[n] -> (-3^n + 5^n)/2 + 3^(-1 + n)*C[1]}}`

**N09** `RSolve[a[n + 2] - 5 a[n + 1] + 6 a[n] == n^2, a[n], n]`

- Mathilda: `{{a[n] -> 5/2 + (3*n)/2 + n^2/2 + 2^n*C[1] + 3^n*C[2]}}`
- reference: `{{a[n] -> (5 + 3*n + n^2)/2 + 2^n*C[1] + 3^n*C[2]}}`

**N10** `RSolve[a[n + 2] - 5 a[n + 1] + 6 a[n] == 3^n, a[n], n]`

- Mathilda: `{{a[n] -> 3^(-1 + n)*n + 2^n*C[1] + 3^n*C[2]}}`
- reference: `{{a[n] -> 3^(-1 + n)*(-3 + n) + 2^n*C[1] + 3^n*C[2]}}`

**N11** `RSolve[a[n + 2] - 5 a[n + 1] + 6 a[n] == 4^n, a[n], n]`

- Mathilda: `{{a[n] -> 2^(-1 + 2*n) + 2^n*C[1] + 3^n*C[2]}}`
- reference: `{{a[n] -> 2^(-1 + 2*n) + 2^n*C[1] + 3^n*C[2]}}`

**N12** `RSolve[a[n + 2] - 4 a[n + 1] + 4 a[n] == 2^n, a[n], n]`

- Mathilda: `{{a[n] -> 2^(-3 + n)*n^2 + 2^n*C[1] + 2^n*n*C[2]}}`
- reference: `{{a[n] -> 2^(-3 + n)*(-1 + n)*n + 2^n*C[1] + 2^n*n*C[2]}}`

**N13** `RSolve[a[n + 2] - 2 a[n + 1] + a[n] == 1, a[n], n]`

- Mathilda: `{{a[n] -> n^2/2 + C[1] + n*C[2]}}`
- reference: `{{a[n] -> n^2/2 + C[1] + n*C[2]}}`

**N14** `RSolve[a[n + 2] - 2 a[n + 1] + a[n] == n, a[n], n]`

- Mathilda: `{{a[n] -> -1/2*n^2 + n^3/6 + C[1] + n*C[2]}}`
- reference: `{{a[n] -> ((-3 + n)*n^2)/6 + C[1] + n*C[2]}}`

**N15** `RSolve[a[n + 2] + a[n] == Cos[n], a[n], n]`

- Mathilda: `{{a[n] -> I^n*C[1] + (-I)^n*C[2] + (Cos[2 - n] + Cos[n])/(2 + 2*Cos[2])}}`
- reference: `{{a[n] -> I^n*C[1] + (-I)^n*C[2] + (Cos[n] + Sin[n]*Tan[1])/2}}`

**N16** `RSolve[a[n + 1] - a[n] == Sin[n], a[n], n]`

- Mathilda: `{{a[n] -> C[1] + (-Sin[1] + Sin[1 - n] + Sin[n])/(-2 + 2*Cos[1])}}`
- reference: `{{a[n] -> C[1] + (Cot[1/2] - Cos[n]*Cot[1/2] - Sin[n])/2}}`

**N17** `RSolve[a[n + 2] - a[n] == n, a[n], n]`

- Mathilda: `{{a[n] -> -1/2*n + n^2/4 + C[1] + (-1)^n*C[2]}}`
- reference: `{{a[n] -> ((-2 + n)*n)/4 + C[1] + (-1)^n*C[2]}}`

**N18** `RSolve[a[n + 2] - a[n + 1] - 2 a[n] == 2^n n, a[n], n]`

- Mathilda: `{{a[n] -> 2^n*((-7*n)/36 + n^2/12) + (-1)^n*C[1] + 2^n*C[2]}}`
- reference: `{{a[n] -> (2^(-2 + n)*(8*(-1)^n - 21*(-1)^n*n + 9*(-1)^n*n^2))/(27*(-1)^n) + (-1)^n*C[1] + 2^n*C[2]}}`

**N19** `RSolve[{a[n + 2] - 3 a[n + 1] + 2 a[n] == 1, a[0] == 0, a[1] == 0}, a[n], n]`

- Mathilda: `{{a[n] -> -1 + 2^n - n}}`
- reference: `{{a[n] -> -1 + 2^n - n}}`

**N20** `RSolve[a[n] == 2 a[n - 1] + 3^n, a[n], n]`

- Mathilda: `{{a[n] -> 3^(1 + n) + 2^n*(-3 + C[1]/2)}}`
- reference: `{{a[n] -> 3*(-2^n + 3^n) + 2^(-1 + n)*C[1]}}`

**N21** `RSolve[{a[n] == 4 a[n - 1] - 4 a[n - 2] + n 2^n, a[0] == 0, a[1] == 0}, a[n], n]`

- Mathilda: `{{a[n] -> (2^(-1 + n)*(-1 + n)*n*(4 + n))/3}}`
- reference: `{{a[n] -> (2^(-1 + n)*n*(-4 + 3*n + n^2))/3}}`

**N22** `RSolve[a[n + 1] == a[n] + (-1)^n, a[n], n]`

- Mathilda: `{{a[n] -> 1/2 - (-1)^n/2 + C[1]}}`
- reference: `{{a[n] -> (1 - (-1)^n)/2 + C[1]}}`

**N23** `RSolve[a[n + 2] + a[n + 1] - 6 a[n] == 5, a[n], n]`

- Mathilda: `{{a[n] -> -5/4 + (-3)^n*C[1] + 2^n*C[2]}}`
- reference: `{{a[n] -> -5/4 + (-3)^n*C[1] + 2^n*C[2]}}`

**N24** `RSolve[a[n + 2] - 3 a[n + 1] + 2 a[n] == 3^n + n, a[n], n]`

- Mathilda: `{{a[n] -> 3^n/2 - n/2 - n^2/2 + C[1] + 2^n*C[2]}}`
- reference: `{{a[n] -> (-2 + 3^n - n - n^2)/2 + C[1] + 2^n*C[2]}}`

**N25** `RSolve[a[n + 1] - 2 a[n] == Cos[Pi n], a[n], n]`

- Mathilda: `{{a[n] -> (-(-1)^n + 2^n)/3 + 2^(-1 + n)*C[1]}}`
- reference: `{{a[n] -> (-(-1)^n + 2^n)/3 + 2^(-1 + n)*C[1]}}`

**N26** `RSolve[a[n + 1] + a[n] == n (-1)^n, a[n], n]`

- Mathilda: `{{a[n] -> ((-1)^n*(-((-1 + n)*n) - 2*C[1]))/2}}`
- reference: `{{a[n] -> ((-1)^(-1 + n)*(-1 + n)*n)/2 + (-1)^(-1 + n)*C[1]}}`

**N27** `RSolve[a[n + 3] - a[n] == 1, a[n], n]`

- Mathilda: `{{a[n] -> n/3 + C[1] + (-1/2 + (I/2)*Sqrt[3])^n*C[2] + (-1/2 + (-1/2*I)*Sqrt[3])^n*C[3]}}`
- reference: `{{a[n] -> n/3 + C[1] + (-1/2 + (I/2)*Sqrt[3])^n*C[2] + (-1/2 - (I/2)*Sqrt[3])^n*C[3]}}`

**N28** `RSolve[a[n + 2] + 4 a[n] == Sin[n], a[n], n]`

- Mathilda: `{{a[n] -> (2*I)^n*C[1] + (-2*I)^n*C[2] + (Sin[-2 + n] + 4*Sin[n])/(17 + 8*Cos[2])}}`
- reference: `{{a[n] -> (2*I)^n*C[1] + (-2*I)^n*C[2] - (Sin[2 - n] - 4*Sin[n])/(17 + 8*Cos[2])}}`

**N29** `RSolve[a[n + 1] - a[n] == n^2 + 2^n, a[n], n]`

- Mathilda: `{{a[n] -> -1 + 2^n + ((-1 + n)*n*(-1 + 2*n))/6 + C[1]}}`
- reference: `{{a[n] -> (-6 + 3*2^(1 + n) + n - 3*n^2 + 2*n^3)/6 + C[1]}}`

**N30** `RSolve[{a[n + 1] == 3 a[n] - 2, a[0] == 5}, a[n], n]`

- Mathilda: `{{a[n] -> 1 + 4*3^n}}`
- reference: `{{a[n] -> 1 + 4*3^n}}`

**N31** `RSolve[a[n + 1] - b a[n] == c, a[n], n]`

- Mathilda: `{{a[n] -> ((-1 + b^n)*c)/(-1 + b) + b^(-1 + n)*C[1]}}`
- reference: `{{a[n] -> -(((1 - b^n)*c)/(-1 + b)) + b^(-1 + n)*C[1]}}`

**N32** `RSolve[a[n + 2] - a[n + 1] - a[n] == 1, a[n], n]`

- Mathilda: `{{a[n] -> -1 + C[1]*Fibonacci[n] + C[2]*LucasL[n]}}`
- reference: `{{a[n] -> -1 + C[1]*Fibonacci[n] + C[2]*LucasL[n]}}`

**N33** `RSolve[a[n + 1] - 2 a[n] == n^2 3^n, a[n], n]`

- Mathilda: `{{a[n] -> 3^n*(15 - 6*n + n^2) + 2^n*(-15 + C[1]/2)}}`
- reference: `{{a[n] -> -15*2^n + 5*3^(1 + n) - 2*3^(1 + n)*n + 3^n*n^2 + 2^(-1 + n)*C[1]}}`

**N34** `RSolve[a[n + 2] + a[n] == Cos[Pi n/2], a[n], n]`

- Mathilda: `{{a[n] -> I^n*C[1] + (-I)^n*C[2] - (n*Cos[(n*Pi)/2])/2}}`
- reference: `{{a[n] -> I^n*C[1] + (-I)^n*C[2] + (-(I^n*Floor[(-3 + n)/4]) - I^n*Floor[(-1 + n)/4] + I*(-I)^n*DifferenceRoot[Function[{\[FormalY], \[FormalN]}, {\[FormalY][\[FormalN]] - \[FormalY][1 + \[FormalN]] - \[FormalY][4 + \[FormalN]] + \[FormalY][5 + \[FormalN]] == 0, \[FormalY][0] == 0, \[FormalY][1] == 0, \[FormalY][2] == I, \[FormalY][3] == I, \[FormalY][4] == 2*I}]][1 + n])/2}}`

**C01** `RSolve[{f[n + 2] == f[n + 1] + f[n], f[0] == 0, f[1] == 1}, f[n], n]`

- Mathilda: `{{f[n] -> Fibonacci[n]}}`
- reference: `{{f[n] -> Fibonacci[n]}}`

**C02** `RSolve[{f[n + 2] == f[n + 1] + f[n], f[1] == 1, f[2] == 1}, f[n], n]`

- Mathilda: `{{f[n] -> Fibonacci[n]}}`
- reference: `{{f[n] -> Fibonacci[n]}}`

**C03** `RSolve[f[n + 2] == f[n + 1] + f[n], f, n]`

- Mathilda: `{{f -> Function[{n}, C[1]*Fibonacci[n] + C[2]*LucasL[n]]}}`
- reference: `{{f -> Function[{n}, C[1]*Fibonacci[n] + C[2]*LucasL[n]]}}`

**C04** `RSolve[{l[n + 2] == l[n + 1] + l[n], l[0] == 2, l[1] == 1}, l[n], n]`

- Mathilda: `{{l[n] -> LucasL[n]}}`
- reference: `{{l[n] -> LucasL[n]}}`

**C05** `RSolve[{p[n + 2] == 2 p[n + 1] + p[n], p[0] == 0, p[1] == 1}, p[n], n]`

- Mathilda: `{{p[n] -> (-(1 - Sqrt[2])^n + (1 + Sqrt[2])^n)/(2*Sqrt[2])}}`
- reference: `{{p[n] -> -1/2*((1 - Sqrt[2])^n - (1 + Sqrt[2])^n)/Sqrt[2]}}`

**C06** `RSolve[{j[n + 2] == j[n + 1] + 2 j[n], j[0] == 0, j[1] == 1}, j[n], n]`

- Mathilda: `{{j[n] -> (-(-1)^n + 2^n)/3}}`
- reference: `{{j[n] -> (-(-1)^n + 2^n)/3}}`

**C07** `RSolve[{t[n] == 2 t[n - 1] + 1, t[0] == 0}, t[n], n]`

- Mathilda: `{{t[n] -> -1 + 2^n}}`
- reference: `{{t[n] -> -1 + 2^n}}`

**C08** `RSolve[{t[n + 3] == t[n + 2] + t[n + 1] + t[n], t[0] == 0, t[1] == 0, t[2] == 1}, t[n], n]`

- Mathilda: `{{t[n] -> Root[-1 - #1 - #1^2 + #1^3 &, 1]^n*Root[-1 + 4*#1 + 44*#1^3 &, 1] + Root[-1 - #1 - #1^2 + #1^3 &, 2]^n*Root[-1 + 4*#1 + 44*#1^3 &, 2] + Root[-1 - #1 - #1^2 + #1^3 &, 3]^n*Root[-1 + 4*#1 + 44*#1^3 &, 3]}}`
- reference: `{{t[n] -> Root[-1 - #1 - #1^2 + #1^3 & , 1, 0]^n*Root[-1 + 4*#1 + 44*#1^3 & , 1, 0] + Root[-1 - #1 - #1^2 + #1^3 & , 2, 0]^n*Root[-1 + 4*#1 + 44*#1^3 & , 2, 0] + Root[-1 - #1 - #1^2 + #1^3 & , 3, 0]^n*Root[-1 + 4*#1 + 44*#1^3 & , 3, 0]}}`

**C09** `RSolve[{p[n + 3] == p[n + 1] + p[n], p[0] == p[1] == p[2] == 1}, p[n], n]`

- Mathilda: `{{p[n] -> Root[-1 - #1 + #1^3 &, 1]^n*Root[-1 + 6*#1 - 23*#1^2 + 23*#1^3 &, 1] + Root[-1 - #1 + #1^3 &, 3]^n*Root[-1 + 6*#1 - 23*#1^2 + 23*#1^3 &, 2] + Root[-1 - #1 + #1^3 &, 2]^n*Root[-1 + 6*#1 - 23*#1^2 + 23*#1^3 &, 3]}}`
- reference: `{{p[n] -> Root[-1 - #1 + #1^3 & , 1, 0]^n*Root[-1 + 6*#1 - 23*#1^2 + 23*#1^3 & , 1, 0] + Root[-1 - #1 + #1^3 & , 3, 0]^n*Root[-1 + 6*#1 - 23*#1^2 + 23*#1^3 & , 2, 0] + Root[-1 - #1 + #1^3 & , 2, 0]^n*Root[-1 + 6*#1 - 23*#1^2 + 23*#1^3 & , 3, 0]}}`

**C10** `RSolve[{p[n + 3] == p[n + 1] + p[n], p[0] == 3, p[1] == 0, p[2] == 2}, p[n], n]`

- Mathilda: `{{p[n] -> Root[-1 - #1 + #1^3 &, 1]^n + Root[-1 - #1 + #1^3 &, 2]^n + Root[-1 - #1 + #1^3 &, 3]^n}}`
- reference: `{{p[n] -> Root[-1 - #1 + #1^3 & , 1, 0]^n + Root[-1 - #1 + #1^3 & , 2, 0]^n + Root[-1 - #1 + #1^3 & , 3, 0]^n}}`

**C11** `RSolve[{c[n + 1] == (4 n + 2)/(n + 2) c[n], c[0] == 1}, c[n], n]`

- Mathilda: `{{c[n] -> (4^n*Pochhammer[2 + n, -3/2])/Sqrt[Pi]}}`
- reference: `{{c[n] -> (4^(-1 + n)*Pochhammer[3/2, -1 + n])/Pochhammer[3, -1 + n]}}`

**C12** `RSolve[{d[n] == n d[n - 1] + (-1)^n, d[0] == 1}, d[n], n]`

- Mathilda: `{{d[n] -> Gamma[1 + n, -1]/E}}`
- reference: `{{d[n] -> Gamma[1 + n, -1]/E}}`

**C13** `RSolve[{d[n] == (n - 1) (d[n - 1] + d[n - 2]), d[0] == 1, d[1] == 0}, d[n], n]`

- Mathilda: `{{d[n] -> Gamma[1 + n, -1]/E}}`
- reference: `{{d[n] -> Gamma[1 + n, -1]/E}}`

**C14** `RSolve[{l[n] == l[n - 1] + n, l[0] == 1}, l[n], n]`

- Mathilda: `{{l[n] -> (2 + n + n^2)/2}}`
- reference: `{{l[n] -> (2 + n + n^2)/2}}`

**C15** `RSolve[{q[n] == q[n - 1] + 2 n - 1, q[0] == 0}, q[n], n]`

- Mathilda: `{{q[n] -> n^2}}`
- reference: `{{q[n] -> n^2}}`

**C16** `RSolve[{s[n] == s[n - 1] + n^2, s[0] == 0}, s[n], n]`

- Mathilda: `{{s[n] -> (n*(1 + n)*(1 + 2*n))/6}}`
- reference: `{{s[n] -> ((1 + n)*(n + 2*n^2))/6}}`

**C17** `RSolve[{f[n] == n f[n - 1], f[0] == 1}, f[n], n]`

- Mathilda: `{{f[n] -> Gamma[1 + n]}}`
- reference: `{{f[n] -> Pochhammer[1, n]}}`

**C18** `RSolve[{h[n] == h[n - 1] + 1/n, h[1] == 1}, h[n], n]`

- Mathilda: `{{h[n] -> HarmonicNumber[n]}}`
- reference: `{{h[n] -> EulerGamma + PolyGamma[0, 1 + n]}}`

**C19** `RSolve[{a[n + 2] == 3 a[n + 1] - 2 a[n], a[0] == 0, a[1] == 1}, a[n], n]`

- Mathilda: `{{a[n] -> -1 + 2^n}}`
- reference: `{{a[n] -> -1 + 2^n}}`

**C20** `RSolve[{a[n] == 2 a[n - 1] + 1, a[1] == 1}, a[n], n]`

- Mathilda: `{{a[n] -> -1 + 2^n}}`
- reference: `{{a[n] -> -1 + 2^n}}`

**C21** `RSolve[{y[n + 2] - y[n + 1] - 2 y[n] == 0, y[0] == 1, y[1] == 2}, y[n], n]`

- Mathilda: `{{y[n] -> 2^n}}`
- reference: `{{y[n] -> 2^n}}`

**C22** `RSolve[{u[n + 2] == 4 u[n + 1] - u[n], u[0] == 1, u[1] == 2}, u[n], n]`

- Mathilda: `{{u[n] -> ((2 - Sqrt[3])^n + (2 + Sqrt[3])^n)/2}}`
- reference: `{{u[n] -> ((2 - Sqrt[3])^n + (2 + Sqrt[3])^n)/2}}`

**C23** `RSolve[{w[n + 1] == 2 w[n] + n, w[0] == 1}, w[n], n]`

- Mathilda: `{{w[n] -> -1 + 2^(1 + n) - n}}`
- reference: `{{w[n] -> -1 + 2^(1 + n) - n}}`

**C24** `RSolve[{x[n + 1] == x[n]/(1 + x[n]), x[0] == 1}, x[n], n]`

- Mathilda: `{{x[n] -> (1 + n)^(-1)}}`
- reference: `{{x[n] -> (1 + n)^(-1)}}`

**C25** `RSolve[{g[n] == 3 g[n - 1] + 2^n, g[0] == 1}, g[n], n]`

- Mathilda: `{{g[n] -> -2^(1 + n) + 3^(1 + n)}}`
- reference: `{{g[n] -> -2^(1 + n) + 3^(1 + n)}}`

**C26** `RSolve[{a[n + 1] == (n + 1) a[n] + 1, a[0] == 1}, a[n], n]`

- Mathilda: `{{a[n] -> E*Gamma[1 + n, 1]}}`
- reference: `{{a[n] -> E*Gamma[1 + n, 1]}}`

**C27** `RSolve[{a[n + 2] == 6 a[n + 1] - 9 a[n], a[0] == 1, a[1] == 3}, a[n], n]`

- Mathilda: `{{a[n] -> 3^n}}`
- reference: `{{a[n] -> 3^n}}`

**C28** `RSolve[{y[n + 1] == 1.5 y[n], y[0] == 2}, y[n], n]`

- Mathilda: `{{y[n] -> 3.0*1.5^(-1.0 + n)}}`
- reference: `{{y[n] -> 2./0.6666666666666666^(1.*n)}}`

**C29** `RSolve[{m[n + 1] == 2 m[n] + 1, m[1] == 1}, m, n]`

- Mathilda: `{{m -> Function[{n}, -1 + 2^n]}}`
- reference: `{{m -> Function[{n}, -1 + 2^n]}}`

**C30** `RSolveValue[{f[n + 2] == f[n + 1] + f[n], f[0] == 0, f[1] == 1}, f[n], n]`

- Mathilda: `Fibonacci[n]`
- reference: `Fibonacci[n]`

**V01** `RSolve[a[n + 1] == (n + 1) a[n], a[n], n]`

- Mathilda: `{{a[n] -> C[1]*Gamma[1 + n]}}`
- reference: `{{a[n] -> C[1]*Pochhammer[1, n]}}`

**V02** `RSolve[a[n + 1] == n a[n], a[n], n]`

- Mathilda: `{{a[n] -> C[1]*Factorial[-1 + n]}}`
- reference: `{{a[n] -> C[1]*Pochhammer[1, -1 + n]}}`

**V03** `RSolve[a[n + 1] == (n + 2)/(n + 1) a[n], a[n], n]`

- Mathilda: `{{a[n] -> ((1 + n)*C[1])/2}}`
- reference: `{{a[n] -> (1 + n)*C[1]}}`

**V04** `RSolve[(n + 1) a[n + 1] == 2 (2 n + 1) a[n], a[n], n]`

- Mathilda: `{{a[n] -> (4^(-1 + n)*C[1]*Pochhammer[3/2, -1 + n])/Pochhammer[2, -1 + n]}}`
- reference: `{{a[n] -> (4^(-1 + n)*C[1]*Pochhammer[3/2, -1 + n])/Pochhammer[2, -1 + n]}}`

**V05** `RSolve[a[n + 1] == a[n] + 1/(n + 1), a[n], n]`

- Mathilda: `{{a[n] -> C[1] + HarmonicNumber[n]}}`
- reference: `{{a[n] -> EulerGamma + C[1] + PolyGamma[0, 1 + n]}}`

**V06** `RSolve[a[n + 1] == a[n] + 1/(n + 1)!, a[n], n]`

- Mathilda: `{{a[n] -> -1 + C[1] + (E*Gamma[1 + n, 1])/Gamma[1 + n]}}`
- reference: `{{a[n] -> -1 + C[1] + (E*Gamma[1 + n, 1])/Gamma[1 + n]}}`

**V07** `RSolve[a[n + 1] == a[n] + 1/((n + 1) (n + 2)), a[n], n]`

- Mathilda: `{{a[n] -> n/(1 + n) + C[1]}}`
- reference: `{{a[n] -> n/(1 + n) + C[1]}}`

**V08** `RSolve[{a[n + 1] == (n + 1) a[n] + 1, a[0] == 1}, a[n], n]`

- Mathilda: `{{a[n] -> E*Gamma[1 + n, 1]}}`
- reference: `{{a[n] -> E*Gamma[1 + n, 1]}}`

**V09** `RSolve[a[n + 1] == 2 (n + 1) a[n], a[n], n]`

- Mathilda: `{{a[n] -> 2^(-1 + n)*C[1]*Gamma[1 + n]}}`
- reference: `{{a[n] -> 2^n*C[1]*Pochhammer[1, n]}}`

**V10** `RSolve[a[n + 1] == (n + 1)^2 a[n], a[n], n]`

- Mathilda: `{{a[n] -> C[1]*Gamma[1 + n]^2}}`
- reference: `{{a[n] -> C[1]*Pochhammer[1, n]^2}}`

**V11** `RSolve[a[n + 1] == a[n]/(n + 1), a[n], n]`

- Mathilda: `{{a[n] -> C[1]/Gamma[1 + n]}}`
- reference: `{{a[n] -> C[1]/Pochhammer[2, -1 + n]}}`

**V12** `RSolve[{a[n + 1] == (n + 1) a[n] + (n + 1)!, a[0] == 0}, a[n], n]`

- Mathilda: `{{a[n] -> n*Factorial[n]}}`
- reference: `{{a[n] -> n*Pochhammer[1, n]}}`

**V13** `RSolve[a[n + 1] == a[n] + n!, a[n], n]`

- Mathilda: `{{a[n] -> C[1] + Sum[Factorial[K[1]], {K[1], 0, -1 + n}]}}`
- reference: `{{a[n] -> C[1] - Subfactorial[-1] + (-1)^n*n!*Subfactorial[-1 - n]}}`

**V14** `RSolve[a[n + 1] == (n + 3) a[n], a[n], n]`

- Mathilda: `{{a[n] -> C[1]*Pochhammer[4, -1 + n]}}`
- reference: `{{a[n] -> C[1]*Pochhammer[1, 2 + n]}}`

**V15** `RSolve[n a[n] == (n - 2) a[n - 1] + 2, a[n], n]`

- Mathilda: `{{a[n] -> 1 + (2*C[1])/((-1 + n)*n)}}`
- reference: `{{a[n] -> 1 + (2*C[1])/((-1 + n)*n)}}`

**V16** `RSolve[a[n + 1] == (2 n + 1) a[n], a[n], n]`

- Mathilda: `{{a[n] -> 2^(-1 + n)*C[1]*Pochhammer[3/2, -1 + n]}}`
- reference: `{{a[n] -> 2^(-1 + n)*C[1]*Pochhammer[3/2, -1 + n]}}`

**V17** `RSolve[a[n + 1] == a[n] + 1/(n^2 + 1), a[n], n]`

- Mathilda: `{{a[n] -> C[1] + (-1/2*I)*(-PolyGamma[0, -I] + PolyGamma[0, -I + n]) + (I/2)*(-PolyGamma[0, I] + PolyGamma[0, I + n])}}`
- reference: `{{a[n] -> C[1] + (I/2)*(PolyGamma[0, -I] - PolyGamma[0, I] - PolyGamma[0, -I + n] + PolyGamma[0, I + n])}}`

**V18** `RSolve[{a[n + 1] == (n + 1)/(n + 3) a[n], a[0] == 1}, a[n], n]`

- Mathilda: `{{a[n] -> 2/(2 + 3*n + n^2)}}`
- reference: `{{a[n] -> 2/((1 + n)*(2 + n))}}`

**V19** `RSolve[a[n + 1] == 2^n a[n], a[n], n]`

- Mathilda: `{{a[n] -> 2^(((-1 + n)*n)/2)*C[1]}}`
- reference: `{{a[n] -> 2^(((-1 + n)*n)/2)*C[1]}}`

**V20** `RSolve[a[n + 1] == a[n] + 1/(n + 1)^2, a[n], n]`

- Mathilda: `{{a[n] -> C[1] + HarmonicNumber[n, 2]}}`
- reference: `{{a[n] -> Pi^2/6 + C[1] - PolyGamma[1, 1 + n]}}`

**V21** `RSolve[{a[n] == a[n - 1] + n 2^n, a[0] == 0}, a[n], n]`

- Mathilda: `{{a[n] -> 2 + 2^n*(-2 + 2*n)}}`
- reference: `{{a[n] -> 2*(1 - 2^n + 2^n*n)}}`

**V22** `RSolve[a[n + 1] == (n + 1) a[n] + n, a[n], n]`

- Mathilda: `{{a[n] -> -1 + (1 + C[1])*Gamma[1 + n]}}`
- reference: `{{a[n] -> C[1]*Pochhammer[1, n] + ((-1 - n + (1 + n)!)*Pochhammer[1, n])/(1 + n)!}}`

**V23** `RSolve[(n + 1) a[n + 1] - n a[n] == 1, a[n], n]`

- Mathilda: `{{a[n] -> (n + C[1])/n}}`
- reference: `{{a[n] -> 1 + C[1]/n}}`

**V24** `RSolve[a[n + 1] == x/(n + 1) a[n], a[n], n]`

- Mathilda: `{{a[n] -> (x^(-1 + n)*C[1])/Gamma[1 + n]}}`
- reference: `{{a[n] -> (x^(-1 + n)*C[1])/Pochhammer[2, -1 + n]}}`

**V25** `RSolve[{(n + 2) a[n + 1] == n a[n], a[1] == 1}, a[n], n]`

- Mathilda: `{{a[n] -> 2/(n + n^2)}}`
- reference: `{{a[n] -> 2/(n*(1 + n))}}`

**V26** `RSolve[a[n + 1] == a[n] + Binomial[n, 2], a[n], n]`

- Mathilda: `{{a[n] -> ((-2 + n)*(-1 + n)*n)/6 + C[1]}}`
- reference: `{{a[n] -> (n*(2 - 3*n + n^2))/6 + C[1]}}`

**P01** `RSolve[(n + 2) a[n + 2] - (2 n + 3) a[n + 1] + (n + 1) a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> C[1] + C[2]*HarmonicNumber[n]}}`
- reference: `{{a[n] -> C[1] + C[2]*(EulerGamma + PolyGamma[0, 1 + n])}}`

**P02** `RSolve[a[n + 2] - (n + 1) (a[n + 1] + a[n]) == 0, a[n], n]`

- Mathilda: `{{a[n] -> C[1]*Gamma[1 + n] + C[2]*(Gamma[1 + n] - Gamma[1 + n, -1]/E)}}`
- reference: `{{a[n] -> C[1]*n! + (2*C[2]*n!*(-E + Gamma[1 + n, -1]/Gamma[1 + n]))/E}}`

**P03** `RSolve[a[n] == (n - 1) (a[n - 1] + a[n - 2]), a[n], n]`

- Mathilda: `{{a[n] -> C[1]*Gamma[1 + n] + C[2]*(Gamma[1 + n] - Gamma[1 + n, -1]/E)}}`
- reference: `{{a[n] -> C[1]*n! + (2*C[2]*n!*(-E + Gamma[1 + n, -1]/Gamma[1 + n]))/E}}`

**P04** `RSolve[a[n + 2] - (n + 2) a[n + 1] + (n + 1) a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> C[1] + C[2]*Sum[Factorial[K[1]], {K[1], 0, -1 + n}]}}`
- reference: `{{a[n] -> C[1] + C[2]*(-Subfactorial[-1] + (-1)^n*n!*Subfactorial[-1 - n])}}`

**P05** `RSolve[a[n + 2] - 3 (n + 1) a[n + 1] + 2 n (n + 1) a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> C[1]*Gamma[n] + 2^n*C[2]*Gamma[n]}}`
- reference: `{{a[n] -> C[1]*LegendreP[0, n, 3, 3/Sqrt[5]] + C[2]*LegendreQ[0, n, 3, 3/Sqrt[5]]}}`

**P06** `RSolve[(n + 1) a[n + 2] - (3 n + 4) a[n + 1] + 2 (n + 1) a[n] == 0, a[n], n]`

- Mathilda: `RSolve[2*(1 + n)*a[n] - (4 + 3*n)*a[1 + n] + (1 + n)*a[2 + n] == 0, a[n], n]`
- reference: `{{a[n] -> 2^n*n*C[1] + C[2]*(-4 + 2^(1 + n)*n + 2*n*LerchPhi[1/2, 1, 1 + n] - 2^(1 + n)*n*(-1 + 2*Log[2]))}}`

**P07** `RSolve[a[n + 2] - 2 n a[n + 1] + (n^2 - 1) a[n] == 0, a[n], n]`

- Mathilda: `RSolve[(-1 + n^2)*a[n] - 2*n*a[1 + n] + a[2 + n] == 0, a[n], n]`
- reference: `{{a[n] -> DifferenceRoot[Function[{\[FormalY], \[FormalN]}, {(-1 + \[FormalN]^2)*\[FormalY][\[FormalN]] - 2*\[FormalN]*\[FormalY][1 + \[FormalN]] + \[FormalY][2 + \[FormalN]] == 0, \[FormalY][0] == C[1], \[FormalY][1] == C[2]}]][n]}}`

**P08** `RSolve[(n + 3) a[n + 2] - (2 n + 5) a[n + 1] + (n + 2) a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> C[1] + 2*C[2]*(-1 + HarmonicNumber[1 + n])}}`
- reference: `{{a[n] -> C[1] + C[2]*(-1 + EulerGamma + PolyGamma[0, 2 + n])}}`

**P09** `RSolve[a[n + 2] - (2 n + 3) a[n + 1] + (n + 1)^2 a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> C[1]*Gamma[1 + n] + C[2]*Gamma[1 + n]*HarmonicNumber[n]}}`
- reference: `{{a[n] -> C[1]*n! + C[2]*n!*(EulerGamma + PolyGamma[0, 1 + n])}}`

**P10** `RSolve[n a[n + 2] - (n + 1) a[n + 1] + a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> C[1] + (E*C[2]*Gamma[-1 + n, 1])/Gamma[-1 + n]}}`
- reference: `{{a[n] -> C[1] + (E*C[2]*Gamma[-1 + n, 1])/Gamma[-1 + n]}}`

**P11** `RSolve[(n + 2) a[n + 2] - (n + 3) a[n + 1] + a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> C[1] + C[2]*(-1 + (E*Gamma[1 + n, 1])/Gamma[1 + n])}}`
- reference: `{{a[n] -> C[1] + C[2]*(-2 + (2*E*Gamma[1 + n, 1])/Gamma[1 + n])}}`

**P12** `RSolve[a[n + 2] - (n + 3) a[n + 1] + (n + 2) a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> C[1] + C[2]*Sum[Pochhammer[2, K[1]], {K[1], 0, -1 + n}]}}`
- reference: `{{a[n] -> C[1] + C[2]*(Subfactorial[-2] - (-1)^n*Gamma[2 + n]*Subfactorial[-2 - n])}}`

**P13** `RSolve[(n + 1) (n + 2) a[n + 2] - 3 (n + 1) a[n + 1] + 2 a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> C[1]/Gamma[1 + n] + (2^n*C[2])/Gamma[1 + n]}}`
- reference: `{{a[n] -> (2*C[1])/n! + (2^n*C[2])/n!}}`

**P14** `RSolve[{(n + 2) a[n + 2] - (2 n + 3) a[n + 1] + (n + 1) a[n] == 0, a[0] == 0, a[1] == 1}, a[n], n]`

- Mathilda: `{{a[n] -> HarmonicNumber[n]}}`
- reference: `{{a[n] -> EulerGamma + PolyGamma[0, 1 + n]}}`

**P15** `RSolve[a[n + 2] - (n + 1) a[n + 1] - (n + 1) a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> C[1]*Gamma[1 + n] + C[2]*(Gamma[1 + n] - Gamma[1 + n, -1]/E)}}`
- reference: `{{a[n] -> C[1]*n! + (2*C[2]*n!*(-E + Gamma[1 + n, -1]/Gamma[1 + n]))/E}}`

**P16** `RSolve[2 (n + 1) a[n + 1] - (n + 2) a[n + 2] == 0, a[n], n]`

- Mathilda: `{{a[n] -> (2^(-1 + n)*C[1])/n}}`
- reference: `{{a[n] -> (2^(-1 + n)*C[1])/n}}`

**P17** `RSolve[(n + 2) a[n + 2] - (n + 1) a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> (C[1]*Gamma[(1 + n)/2])/(Sqrt[Pi]*Gamma[(2 + n)/2]) + ((-1)^n*C[2]*Gamma[(1 + n)/2])/(Sqrt[Pi]*Gamma[(2 + n)/2])}}`
- reference: `{{a[n] -> (C[1]*Gamma[(1 + n)/2])/(Sqrt[Pi]*Gamma[(2 + n)/2]) + ((-1)^n*C[2]*Gamma[(1 + n)/2])/(Sqrt[Pi]*Gamma[(2 + n)/2])}}`

**P18** `RSolve[a[n + 2] - 4 a[n + 1] + 4 a[n] == 2^n/(n + 1), a[n], n]`

- Mathilda: `{{a[n] -> 2^n*C[1] + 2^n*n*C[2] + 2^(-2 + n)*n*(-1 + HarmonicNumber[n])}}`
- reference: `{{a[n] -> 2^n*C[1] + 2^n*n*C[2] + 2^(-2 + n)*n*(-1 + PolyGamma[0, 1 + n])}}`

**P19** `RSolve[a[n + 2] - (n + 2) a[n + 1] + n a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> C[1]*Gamma[n] + E*C[2]*Gamma[n, 1]}}`
- reference: `{{a[n] -> C[2]*Pochhammer[1, -1 + n] + (E*C[1]*Gamma[n, 1]*Pochhammer[1, -1 + n])/Gamma[n]}}`

**P20** `RSolve[(n + 1) a[n + 2] - (2 n + 3) a[n + 1] + (n + 2) a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> n*(1 + n)*C[1] + (3*(-1 + n)*(2 + n)*C[2])/2}}`
- reference: `{{a[n] -> C[1] - ((-1 - n)*n*C[2])/2}}`

**P21** `RSolve[a[n + 2] == (n + 1) a[n], a[n], n]`

- Mathilda: `{{a[n] -> (2^(n/2)*C[1]*Gamma[(1 + n)/2])/Sqrt[Pi] + ((-1)^n*2^(n/2)*C[2]*Gamma[(1 + n)/2])/Sqrt[Pi]}}`
- reference: `{{a[n] -> (2^(n/2)*C[1]*Gamma[(1 + n)/2])/Sqrt[Pi] + ((-1)^n*2^(n/2)*C[2]*Gamma[(1 + n)/2])/Sqrt[Pi]}}`

**P22** `RSolve[a[n + 2] - a[n + 1] - (n + 1) a[n] == 0, a[n], n]`

- Mathilda: `RSolve[-((1 + n)*a[n]) - a[1 + n] + a[2 + n] == 0, a[n], n]`
- reference: `{{a[n] -> DifferenceRoot[Function[{\[FormalY], \[FormalN]}, {(-1 - \[FormalN])*\[FormalY][\[FormalN]] - \[FormalY][1 + \[FormalN]] + \[FormalY][2 + \[FormalN]] == 0, \[FormalY][0] == C[1], \[FormalY][1] == C[2]}]][n]}}`

**S01** `RSolve[{a[n + 1] == a[n] + b[n], b[n + 1] == a[n]}, {a, b}, n]`

- Mathilda: `{{a -> Function[{n}, (2^(-1 - n)*((1 - Sqrt[5])^n*(5 - Sqrt[5]) + (1 + Sqrt[5])^n*(5 + Sqrt[5]))*C[1])/5 + ((-(1 - Sqrt[5])^n + (1 + Sqrt[5])^n)*C[2])/(2^n*Sqrt[5])], b -> Function[{n}, ((-(1 - Sqrt[5])^n + (1 + Sqrt[5])^n)*C[1])/(2^n*Sqrt[5]) + (2^(-1 - n)*((5 - Sqrt[5])*(1 + Sqrt[5])^n + (1 - Sqrt[5])^n*(5 + Sqrt[5]))*C[2])/5]}}`
- reference: `{{a -> Function[{n}, -1/5*(2^(-1 - n)*(-5*(1 - Sqrt[5])^n + Sqrt[5]*(1 - Sqrt[5])^n - 5*(1 + Sqrt[5])^n - Sqrt[5]*(1 + Sqrt[5])^n)*C[1]) - ((((1 - Sqrt[5])/2)^n - ((1 + Sqrt[5])/2)^n)*C[2])/Sqrt[5]], b -> Function[{n}, -(((((1 - Sqrt[5])/2)^n - ((1 + Sqrt[5])/2)^n)*C[1])/Sqrt[5]) + (2^(-1 - n)*((1 - Sqrt[5])^n + Sqrt[5]*(1 - Sqrt[5])^n - (1 + Sqrt[5])^n + Sqrt[5]*(1 + Sqrt[5])^n)*C[2])/Sqrt[5]]}}`

**S02** `RSolve[{a[n + 1] == 2 a[n] + b[n], b[n + 1] == a[n] + 2 b[n], a[0] == 1, b[0] == 0}, {a[n], b[n]}, n]`

- Mathilda: `{{a[n] -> (1 + 3^n)/2, b[n] -> (-1 + 3^n)/2}}`
- reference: `{{a[n] -> (1 + 3^n)/2, b[n] -> (-1 + 3^n)/2}}`

**S03** `RSolve[{x[n + 1] == y[n], y[n + 1] == -x[n]}, {x, y}, n]`

- Mathilda: `{{x -> Function[{n}, (((-I)^n + I^n)*C[1])/2 + ((I/2)*(-I)^n + (-1/2*I)*I^n)*C[2]], y -> Function[{n}, ((-1/2*I)*(-I)^n + (I/2)*I^n)*C[1] + (((-I)^n + I^n)*C[2])/2]}}`
- reference: `{{x -> Function[{n}, ((1 + (-1)^n)*C[1])/(2*E^((I/2)*n*Pi)) - ((I/2)*(-1 + (-1)^n)*C[2])/E^((I/2)*n*Pi)], y -> Function[{n}, ((I/2)*(-1 + (-1)^n)*C[1])/E^((I/2)*n*Pi) + ((1 + (-1)^n)*C[2])/(2*E^((I/2)*n*Pi))]}}`

**S04** `RSolve[{x[n + 1] == 3 x[n] - y[n], y[n + 1] == x[n] + y[n], x[0] == 1, y[0] == 1}, {x[n], y[n]}, n]`

- Mathilda: `{{x[n] -> 2^n, y[n] -> 2^n}}`
- reference: `{{x[n] -> 2^n, y[n] -> 2^n}}`

**S05** `RSolve[{a[n + 1] == 4 a[n] - 2 b[n], b[n + 1] == a[n] + b[n]}, {a[n], b[n]}, n]`

- Mathilda: `{{a[n] -> (-2^n + 2*3^n)*C[1] + (2^(1 + n) - 2*3^n)*C[2], b[n] -> (-2^n + 3^n)*C[1] + (2^(1 + n) - 3^n)*C[2]}}`
- reference: `{{a[n] -> (-2^n + 2*3^n)*C[1] + 2*(2^n - 3^n)*C[2], b[n] -> (-2^n + 3^n)*C[1] + (2^(1 + n) - 3^n)*C[2]}}`

**S06** `RSolve[{a[n + 1] == a[n] + 2 b[n], b[n + 1] == 3 a[n] + 2 b[n], a[0] == 1, b[0] == 2}, {a[n], b[n]}, n]`

- Mathilda: `{{a[n] -> (-(-1)^n + 3*2^(1 + 2*n))/5, b[n] -> ((-1)^n + 9*4^n)/5}}`
- reference: `{{a[n] -> (-(-1)^n + 3*2^(1 + 2*n))/5, b[n] -> ((-1)^n + 9*4^n)/5}}`

**S07** `RSolve[{a[n + 1] == b[n], b[n + 1] == c[n], c[n + 1] == a[n]}, {a[n], b[n], c[n]}, n]`

- Mathilda: `{{a[n] -> ((1 + (-1/2 + (-1/2*I)*Sqrt[3])^n + (-1/2 + (I/2)*Sqrt[3])^n)*C[1])/3 + ((36 + (-1/2 + (I/2)*Sqrt[3])^n*(-18 - (18*I)*Sqrt[3]) + (-1/2 + (-1/2*I)*Sqrt[3])^n*(-18 + (18*I)*Sqrt[3]))*C[2])/108 + ((36 + (-1/2 + (-1/2*I)*Sqrt[3])^n*(-18 - (18*I)*Sqrt[3]) + (-1/2 + (I/2)*Sqrt[3])^n*(-18 + (18*I)*Sqrt[3]))*C[3])/108, b[n] -> ((36 + (-1/2 + (-1/2*I)*Sqrt[3])^n*(-18 - (18*I)*Sqrt[3]) + (-1/2 + (I/2)*Sqrt[3])^n*(-18 + (18*I)*Sqrt[3]))*C[1])/108 + ((1 + (-1/2 + (-1/2*I)*Sqrt[3])^n + (-1/2 + (I/2)*Sqrt[3])^n)*C[2])/3 + ((36 + (-1/2 + (I/2)*Sqrt[3])^n*(-18 - (18*I)*Sqrt[3]) + (-1/2 + (-1/2*I)*Sqrt[3])^n*(-18 + (18*I)*Sqrt[3]))*C[3])/108, c[n] -> ((36 + (-1/2 + (I/2)*Sqrt[3])^n*(-18 - (18*I)*Sqrt[3]) + (-1/2 + (-1/2*I)*Sqrt[3])^n*(-18 + (18*I)*Sqrt[3]))*C[1])/108 + ((36 + (-1/2 + (-1/2*I)*Sqrt[3])^n*(-18 - (18*I)*Sqrt[3]) + (-1/2 + (I/2)*Sqrt[3])^n*(-18 + (18*I)*Sqrt[3]))*C[2])/108 + ((1 + (-1/2 + (-1/2*I)*Sqrt[3])^n + (-1/2 + (I/2)*Sqrt[3])^n)*C[3])/3}}`
- reference: `{{a[n] -> ((-1)^(2/3)*(-1 + E^(((2*I)/3)*(2 + n)*Pi))*(1 + (-1)^(2/3) + (-1)^(2/3)*E^(((2*I)/3)*(2 + n)*Pi))*C[1])/(3*E^(((2*I)/3)*n*Pi)) - ((-1 + (-1)^(1/3) - E^(((2*I)/3)*(1 + n)*Pi))*(-1 + E^(((2*I)/3)*(1 + n)*Pi))*C[2])/(3*E^(((2*I)/3)*n*Pi)) + ((-1 + E^(((2*I)/3)*n*Pi))*(1 + (-1)^(2/3) + (-1)^(2/3)*E^(((2*I)/3)*n*Pi))*C[3])/(3*E^(((2*I)/3)*n*Pi)), b[n] -> ((-1 + E^(((2*I)/3)*n*Pi))*(1 + (-1)^(2/3) + (-1)^(2/3)*E^(((2*I)/3)*n*Pi))*C[1])/(3*E^(((2*I)/3)*n*Pi)) + ((-1)^(2/3)*(-1 + E^(((2*I)/3)*(2 + n)*Pi))*(1 + (-1)^(2/3) + (-1)^(2/3)*E^(((2*I)/3)*(2 + n)*Pi))*C[2])/(3*E^(((2*I)/3)*n*Pi)) - ((-1 + (-1)^(1/3) - E^(((2*I)/3)*(1 + n)*Pi))*(-1 + E^(((2*I)/3)*(1 + n)*Pi))*C[3])/(3*E^(((2*I)/3)*n*Pi)), c[n] -> -1/3*((-1 + (-1)^(1/3) - E^(((2*I)/3)*(1 + n)*Pi))*(-1 + E^(((2*I)/3)*(1 + n)*Pi))*C[1])/E^(((2*I)/3)*n*Pi) + ((-1 + E^(((2*I)/3)*n*Pi))*(1 + (-1)^(2/3) + (-1)^(2/3)*E^(((2*I)/3)*n*Pi))*C[2])/(3*E^(((2*I)/3)*n*Pi)) + ((-1)^(2/3)*(-1 + E^(((2*I)/3)*(2 + n)*Pi))*(1 + (-1)^(2/3) + (-1)^(2/3)*E^(((2*I)/3)*(2 + n)*Pi))*C[3])/(3*E^(((2*I)/3)*n*Pi))}}`

**S08** `RSolve[{a[n + 1] == a[n] + b[n] + 1, b[n + 1] == b[n], a[0] == 0, b[0] == 1}, {a[n], b[n]}, n]`

- Mathilda: `{{a[n] -> 2*n, b[n] -> 1}}`
- reference: `{{a[n] -> 2*n, b[n] -> 1}}`

**S09** `RSolve[{a[n + 1] == 2 a[n] + n, b[n + 1] == a[n] - b[n], a[0] == 0, b[0] == 0}, {a[n], b[n]}, n]`

- Mathilda: `{{a[n] -> -1 + 2^n - n, b[n] -> (-3 - (-1)^n + 2^(2 + n) - 6*n)/12}}`
- reference: `{{a[n] -> -1 + 2^n - n, b[n] -> (-3 - (-1)^n + 2^(2 + n) - 6*n)/12}}`

**S10** `RSolve[{u[n + 1] == 2 u[n] - v[n], v[n + 1] == -u[n] + 2 v[n], u[0] == 2, v[0] == 0}, {u[n], v[n]}, n]`

- Mathilda: `{{u[n] -> 1 + 3^n, v[n] -> 1 - 3^n}}`
- reference: `{{u[n] -> 1 + 3^n, v[n] -> 1 - 3^n}}`

**S11** `RSolve[{a[n + 1] == 5 a[n] + 3 b[n], b[n + 1] == -2 a[n] - b[n]}, {a[n], b[n]}, n]`

- Mathilda: `{{a[n] -> (((1 - Sqrt[3])*(2 - Sqrt[3])^n + (1 + Sqrt[3])*(2 + Sqrt[3])^n)*C[1])/2 + (Sqrt[3]*(-(2 - Sqrt[3])^n + (2 + Sqrt[3])^n)*C[2])/2, b[n] -> (((2 - Sqrt[3])^n - (2 + Sqrt[3])^n)*C[1])/Sqrt[3] + (((2 - Sqrt[3])^n*(1 + Sqrt[3]) + (1 - Sqrt[3])*(2 + Sqrt[3])^n)*C[2])/2}}`
- reference: `{{a[n] -> ((-3*(2 - Sqrt[3])^n + Sqrt[3]*(2 - Sqrt[3])^n + 3*(2 + Sqrt[3])^n + Sqrt[3]*(2 + Sqrt[3])^n)*C[1])/(2*Sqrt[3]) - (Sqrt[3]*((2 - Sqrt[3])^n - (2 + Sqrt[3])^n)*C[2])/2, b[n] -> (((2 - Sqrt[3])^n - (2 + Sqrt[3])^n)*C[1])/Sqrt[3] + ((3*(2 - Sqrt[3])^n + Sqrt[3]*(2 - Sqrt[3])^n - 3*(2 + Sqrt[3])^n + Sqrt[3]*(2 + Sqrt[3])^n)*C[2])/(2*Sqrt[3])}}`

**S12** `RSolve[{x[n + 1] == x[n] + y[n], y[n + 1] == y[n], x[0] == 0, y[0] == 1}, {x[n], y[n]}, n]`

- Mathilda: `{{x[n] -> n, y[n] -> 1}}`
- reference: `{{x[n] -> n, y[n] -> 1}}`

**S13** `RSolve[{a[n + 1] == b[n] + 2^n, b[n + 1] == a[n], a[0] == 0, b[0] == 0}, {a[n], b[n]}, n]`

- Mathilda: `{{a[n] -> (-3 - (-1)^n + 2^(2 + n))/6, b[n] -> (-3 + (-1)^n + 2^(1 + n))/6}}`
- reference: `{{a[n] -> (-3 - (-1)^n + (-1)^(2*n)*2^(2 + n))/6, b[n] -> (-3 + (-1)^n + (-1)^(2*n)*2^(1 + n))/6}}`

**S14** `RSolveValue[{a[n + 1] == 2 a[n] + b[n], b[n + 1] == a[n] + 2 b[n], a[0] == 1, b[0] == 0}, {a[n], b[n]}, n]`

- Mathilda: `{(1 + 3^n)/2, (-1 + 3^n)/2}`
- reference: `{(1 + 3^n)/2, (-1 + 3^n)/2}`

**S15** `RSolve[{a[n + 1] == 3 a[n] + b[n], b[n + 1] == -a[n] + b[n], a[0] == 1, b[0] == 0}, {a[n], b[n]}, n]`

- Mathilda: `{{a[n] -> 2^(-1 + n)*(2 + n), b[n] -> -(2^(-1 + n)*n)}}`
- reference: `{{a[n] -> 2^(-1 + n)*(2 + n), b[n] -> -(2^(-1 + n)*n)}}`

**L01** `RSolve[a[n + 1] == a[n]^2, a[n], n]`

- Mathilda: `{{a[n] -> E^(2^n*C[1])}}`
- reference: `{{a[n] -> E^(2^n*C[1])}}`

**L02** `RSolve[{a[n + 1] == a[n]^2, a[0] == 2}, a[n], n]`

- Mathilda: `{{a[n] -> 2^2^n}}`
- reference: `{{a[n] -> 2^2^n}}`

**L03** `RSolve[a[n + 1] == 3 a[n]^2, a[n], n]`

- Mathilda: `{{a[n] -> E^(2^n*C[1])/3}}`
- reference: `{{a[n] -> E^(2^n*C[1])/3}}`

**L04** `RSolve[a[n + 1] == a[n]/(1 + a[n]), a[n], n]`

- Mathilda: `{{a[n] -> (n + C[1])^(-1)}}`
- reference: `{{a[n] -> (n + C[1])^(-1)}}`

**L05** `RSolve[a[n + 1] == (2 a[n] + 1)/(a[n] + 2), a[n], n]`

- Mathilda: `{{a[n] -> 1 - 2/(1 + 3^n*C[1])}}`
- reference: `{{a[n] -> -(((-1/3)^n - 3*(-1)^n*C[1])/((-1/3)^n + 3*(-1)^n*C[1]))}}`

**L06** `RSolve[a[n + 1] == 1/(1 + a[n]), a[n], n]`

- Mathilda: `{{a[n] -> (Fibonacci[-1 + n] + C[1]*LucasL[-1 + n])/(Fibonacci[n] + C[1]*LucasL[n])}}`
- reference: `{{a[n] -> (((1 - Sqrt[5])/2)^n + ((1 + Sqrt[5])/2)^n*C[1])/(((1 - Sqrt[5])/2)^(1 + n) + (2/(1 + Sqrt[5]))^(-1 - n)*C[1])}}`

**L07** `RSolve[{a[n + 1] == a[n]^3, a[0] == 2}, a[n], n]`

- Mathilda: `{{a[n] -> 2^3^n}}`
- reference: `{{a[n] -> -E^(I*3^n*(Pi - I*Log[2]))}}`

**L08** `RSolve[a[n + 1] == a[n]/(2 + a[n]), a[n], n]`

- Mathilda: `{{a[n] -> (-1 + 2^n + 2^(-1 + n)*C[1])^(-1)}}`
- reference: `{{a[n] -> 2/(-2 + 2^(1 + n) + 2^n*C[1])}}`

**L09** `RSolve[{a[n + 1] == 2 a[n]/(1 + a[n]), a[0] == 1/3}, a[n], n]`

- Mathilda: `{{a[n] -> 2^n/(2 + 2^n)}}`
- reference: `{{a[n] -> 2^n/(2 + 2^n)}}`

**L10** `RSolve[a[n + 1] == Sqrt[a[n]], a[n], n]`

- Mathilda: `{{a[n] -> E^(C[1]/2^n)}}`
- reference: `{{a[n] -> E^(2^(1 - n)*C[1])}}`

**L11** `RSolve[a[n + 1] == 1/a[n], a[n], n]`

- Mathilda: `{{a[n] -> E^((-1)^n*C[1])}}`
- reference: `{{a[n] -> ((-1)^n + C[1])/((-1)^(1 + n) + C[1])}}`

**L12** `RSolve[a[n + 1] == 2 a[n]^2 - 1, a[n], n]`

- Mathilda: `{{a[n] -> Cos[2^n*C[1]]}}`
- reference: `{{a[n] -> Cos[2^n*C[1]]}}`

**L13** `RSolve[a[n + 1] a[n] == 1, a[n], n]`

- Mathilda: `{{a[n] -> E^((-1)^n*C[1])}}`
- reference: `{{a[n] -> ((-1)^n + C[1])/((-1)^(1 + n) + C[1])}}`

**L14** `RSolve[{a[n + 1] == a[n]^2/2, a[0] == 4}, a[n], n]`

- Mathilda: `{{a[n] -> 2^(1 + 2^n)}}`
- reference: `{{a[n] -> 2^(1 + 2^n)}}`

**O01** `RSolve[a[q n] == 2 a[n], a[n], n]`

- Mathilda: `RSolve[a[n*q] == 2*a[n], a[n], n]`
- reference: `{{a[n] -> 2^(-1 + Log[n]/Log[q])*C[1]}}`

**O02** `RSolve[a[2 n] == a[n] + 1, a[n], n]`

- Mathilda: `RSolve[a[2*n] == 1 + a[n], a[n], n]`
- reference: `{{a[n] -> C[1] + Log[n]/Log[2]}}`

**O03** `RSolve[a[n + 1] == a[n] + a[n - 1] + a[n - 2], a[n], n]`

- Mathilda: `{{a[n] -> C[1]*Root[-1 - #1 - #1^2 + #1^3 &, 1]^n + C[2]*Root[-1 - #1 - #1^2 + #1^3 &, 2]^n + C[3]*Root[-1 - #1 - #1^2 + #1^3 &, 3]^n}}`
- reference: `{{a[n] -> C[1]*Root[-1 - #1 - #1^2 + #1^3 & , 1, 0]^n + C[2]*Root[-1 - #1 - #1^2 + #1^3 & , 2, 0]^n + C[3]*Root[-1 - #1 - #1^2 + #1^3 & , 3, 0]^n}}`

**O04** `RSolve[a[n + 1] == a[n] + 1/Log[n + 2], a[n], n]`

- Mathilda: `{{a[n] -> C[1] + Sum[Log[2 + K[1]]^(-1), {K[1], 0, -1 + n}]}}`
- reference: `{{a[n] -> C[1] + Sum[Log[2 + K[1]]^(-1), {K[1], 0, -1 + n}]}}`

**O05** `RSolve[a[n + 2] == n a[n + 1] + a[n], a[n], n]`

- Mathilda: `RSolve[a[2 + n] == a[n] + n*a[1 + n], a[n], n]`
- reference: `{{a[n] -> BesselI[-1 + n, -2]*C[1] + BesselK[-1 + n, 2]*C[2]}}`

**O06** `RSolve[{a[n + 1] - a[n] == 0, a[0] == 1, a[0] == 2}, a[n], n]`

- Mathilda: `{}`
- reference: `{}`

**O07** `RSolve[a[n + 1] == a[n] + n, a[n], m]`

- Mathilda: `RSolve[a[1 + n] == n + a[n], a[n], m]`
- reference: `RSolve[a[1 + n] == n + a[n], a[n], m]`

**O08** `RSolve[a[n + 1]^2 == a[n], a[n], n]`

- Mathilda: `RSolve[a[1 + n]^2 == a[n], a[n], n]`
- reference: `{{a[n] -> E^(2^(1 - n)*C[1])}, {a[n] -> E^((-I)*2^(1 - n)*(1 - 2^n)*Pi + 2^(1 - n)*C[1])}}`

**O09** `RSolve[{a[n + 1] == 2 a[n] + b, a[0] == 0}, a[n], n]`

- Mathilda: `{{a[n] -> (-1 + 2^n)*b}}`
- reference: `{{a[n] -> (-1 + 2^n)*b}}`

**O10** `RSolve[a[n + 2] - 2 Cos[t] a[n + 1] + a[n] == 0, a[n], n]`

- Mathilda: `{{a[n] -> (C[1]*(2*Cos[t] - Sqrt[-4 + 4*Cos[t]^2])^n)/2^n + (C[2]*(2*Cos[t] + Sqrt[-4 + 4*Cos[t]^2])^n)/2^n}}`
- reference: `{{a[n] -> C[1]*(Cos[t] - I*Sin[t])^n + C[2]*(Cos[t] + I*Sin[t])^n}}`


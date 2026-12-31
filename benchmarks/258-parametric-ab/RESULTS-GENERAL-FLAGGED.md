# 258 — parametric A/B of the Trager and Bronstein cascade stages

153 cases; A = `Integrate`$CascadeParameters = {"Trager"}`, B = `{"Trager", "BronsteinGeneral"}`; timeout 25 s, check at a = 1/7.

- hard failures in B: **0**
- B worse than A: **9**
- B better than A: **23**

| A | B | cases |
|---|---|---|
| ELEM | ELEM | 114 |
| TIMEOUT | ELEM | 22 |
| TIMEOUT | TIMEOUT | 11 |
| CERT | CERT | 5 |
| UNEVAL | ELEM | 1 |

## Hard failures


## Worse

- `logxy-1-3` (elem): slower 1.1s -> 8.4s — `(-2 - a + 6*E^x + 3*a*E^x + 6*(-1 + 3*E^x - x)^(2/3) + 3*a*(-1 + 3*E^x - x)^(2/3) + 12*(-1 + 3*E^x - x) + 6*(-1 + 3*E^x - x)^(4/3) - 4*x + 12*E^x*x - 2*(-1 + 3*`
- `logxy-1-10` (elem): slower 1.1s -> 9.6s — `(-2 + E^x + 3*(3 + E^x - 2*x)^(2/3) + 3*(3 + E^x - 2*x) + 3*a*(3 + E^x - 2*x) + 3*(3 + E^x - 2*x)^(4/3) - 2*x - 2*a*x + E^x*x + a*E^x*x - 2*(3 + E^x - 2*x)^(1/3`
- `logxy-2-6` (elem): slower 2.8s -> 11.8s — `(6 + 3*a + 12*x + 6*x^2 + 6*x*(-3 + 3*Log[x])^(1/4) + 8*x*(-3 + 3*Log[x])^(3/4) + 4*a*x*(-3 + 3*Log[x])^(3/4) + 16*x*(-3 + 3*Log[x]) + 8*x^2*(-3 + 3*Log[x]) + 8`
- `constk-2-4` (elem): slower 1.1s -> 7.8s — `(-2 + a - 3*x + 2*a*x + 3*x^2 + 2*x^3 + x*(-3 + 2*x + Log[3*x])^(1/3) + 2*x^2*(-3 + 2*x + Log[3*x])^(1/3) - 6*x*(-3 + 2*x + Log[3*x])^(2/3) + 3*a*x*(-3 + 2*x + `
- `constk-2-5` (elem): slower 1.1s -> 8.0s — `(2 - 2*a - 6*E^x + 6*a*E^x - 3*(2 + 6*E^x - 2*x)^(2/3) + 3*a*(2 + 6*E^x - 2*x)^(2/3) + 6*(2 + 6*E^x - 2*x) + 3*(2 + 6*E^x - 2*x)^(4/3) - 4*x + 12*E^x*x - 2*(2 +`
- `constk-2-6` (elem): slower 1.7s -> 9.9s — `(-7 + 7*a + 17*x - 3*a*x + x^2 - 3*x^3 + 7*x*(2 - x + 3*Log[2 + 3*x])^(1/3) - 3*x^2*(2 - x + 3*Log[2 + 3*x])^(1/3) - 6*(2 - x + 3*Log[2 + 3*x])^(2/3) + 6*a*(2 -`
- `constk-2-8` (elem): slower 1.7s -> 12.3s — `(10 + 5*a + 24*x + 2*a*x + 18*x^2 + 4*x^3 + 10*x*(-1 + 2*x + 3*Log[3 + 3*x])^(1/4) + 4*x^2*(-1 + 2*x + 3*Log[3 + 3*x])^(1/4) + 8*(-1 + 2*x + 3*Log[3 + 3*x])^(3/`
- `constk-3-5` (elem): slower 2.5s -> 11.3s — `(4 + 2*a + 8*x + 2*a*x + 10*x^2 + 2*a*x^2 + 6*x^3 + 2*x^4 + 2*x*(2 + 2*x + Log[2*(1 + x^2)])^(1/3) + 2*x^2*(2 + 2*x + Log[2*(1 + x^2)])^(1/3) + 2*x^3*(2 + 2*x +`
- `constk-3-9` (elem): slower 1.2s -> 10.1s — `(-4 + 2*a - 2*x + 2*a*x + 4*x^2 + 2*x^3 + 2*x*(-3 + 2*x + 2*Log[3*x])^(1/3) + 2*x^2*(-3 + 2*x + 2*Log[3*x])^(1/3) - 6*x*(-3 + 2*x + 2*Log[3*x])^(2/3) + 3*a*x*(-`

## Better

- `cA-1-57` (elem): TIMEOUT -> ELEM — `(x^2*(1 + x^4)^(3/4) - (1 + x^4)^(3/4)*Sqrt[1 + a + x^4] + x^2*(1 + a + x^4)^(3/4) + 2*x^6*(1 + a + x^4)^(3/4) + Sqrt[1 + x^4]*(1 + a + x^4)^(3/4) + 6*x^2*(1 + `
- `cB-7-107` (unknown): TIMEOUT -> ELEM — `x*(-2 + (2 + a)*x)^(1/4)*Log[2 + 3*x]`
- `cB-7-178` (unknown): TIMEOUT -> ELEM — `x*(2 + (2 + a)*x)^(1/3)*Log[1 + 3*x]`
- `cB-7-190` (unknown): TIMEOUT -> ELEM — `(-1 + (2 + a)*x)^(2/3)*Log[-1 + 3*x]`
- `cB-7-230` (unknown): TIMEOUT -> ELEM — `x*(-2 + (3 + a)*x)^(2/3)*Log[1 + x]`
- `cB-7-240` (unknown): TIMEOUT -> ELEM — `(-1 + (2 + a)*x)^(2/3)*Log[-1 + x]`
- `cB-7-269` (unknown): TIMEOUT -> ELEM — `x*(-1 + (2 + a)*x)^(2/3)*Log[-2 + x]`
- `cB-8-4` (unknown): TIMEOUT -> ELEM — `(-2 + (2 + a)*x)^(1/3)*Log[3 + 2*x]`
- `cB-8-24` (unknown): TIMEOUT -> ELEM — `x*(-1 + (2 + a)*x)^(1/4)*Log[2 + 3*x]`
- `cB-8-58` (unknown): TIMEOUT -> ELEM — `x*(3 + (2 + a)*x)^(2/3)*Log[-1 + 3*x]`
- `cB-8-156` (unknown): TIMEOUT -> ELEM — `(-2 + (2 + a)*x)^(2/3)*Log[-1 + 3*x]`
- `cB-8-159` (unknown): TIMEOUT -> ELEM — `(-1 + (2 + a)*x)^(1/6)*Log[-1 + x]`
- `cB-8-258` (unknown): TIMEOUT -> ELEM — `x*(-1 + (3 + a)*x)^(1/4)*Log[1 + 2*x]`
- `cB-8-261` (unknown): TIMEOUT -> ELEM — `x*(-1 + (3 + a)*x)^(1/4)*Log[3 + 2*x]`
- `cB-9-71` (unknown): UNEVAL -> ELEM — `x*(-1 + a + x)^(1/4)*Log[-3 + x]`
- `cB-9-102` (unknown): TIMEOUT -> ELEM — `x*(-1 + (2 + a)*x)^(2/3)*Log[2 + 3*x]`
- `cB-9-125` (unknown): TIMEOUT -> ELEM — `x*(2 + (3 + a)*x)^(2/3)*Log[1 + 3*x]`
- `cB-9-273` (unknown): TIMEOUT -> ELEM — `(-2 + (3 + a)*x)^(2/3)*Log[-1 + x]`
- `cB-9-294` (unknown): TIMEOUT -> ELEM — `x*(-3 + (3 + a)*x)^(1/4)*Log[-3 + 2*x]`
- `cB-10-198` (unknown): TIMEOUT -> ELEM — `(3 + (3 + a)*x)^(2/3)*Log[-2 + 2*x]`
- `cB-10-240` (unknown): TIMEOUT -> ELEM — `x*(1 + (2 + a)*x)^(2/3)*Log[-2 + x]`
- `cB-11-166` (unknown): TIMEOUT -> ELEM — `(-3 + (3 + a)*x)^(2/3)*Log[3 + 3*x]`
- `cB-11-172` (unknown): TIMEOUT -> ELEM — `(-3 + (3 + a)*x)^(1/6)*Log[-2 + 3*x]`

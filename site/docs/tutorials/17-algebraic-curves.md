# Algebraic curves and their Riemann surfaces

A plane algebraic curve f(x, y) = 0 carries a great deal of structure:
- its singular points and the branches through them;
- the function field Q(x)[y]/(f) and its ring of integral functions;
- the holomorphic differentials, whose number is the genus;
- linear systems of functions with prescribed poles;
- and, over the complex numbers, a compact Riemann surface with a lattice of
  periods, an Abel map into its Jacobian, and theta functions.

Mathilda's algebraic-curves package computes all of these, exactly where the
mathematics is exact and in certified ball arithmetic where it is numerical.

This tutorial works through the package from the first object to the theta
functions. It is aimed at readers who know what a genus is and want to
compute with curves. Each section states the mathematics briefly, shows the
computation, and then checks the answer against something independent:
- a classical formula;
- a second algorithm;
- a closed form;
- an identity the answer must satisfy.

The package covers the commands of Maple's `algcurves` (except plotting), adds
Riemann–Roch spaces, hyperelliptic normal forms, point-free j-invariants and
Siegel theta functions, and has been stress-tested against AXIOM, FriCAS and
PARI/GP on 180 curves.

Every transcript below was produced by the Mathilda binary, as one continuous
session: definitions made in one section are used in later ones.

!!! note "Conventions"
    - A curve is given by a polynomial with rational coefficients in two
      variables (affine) or a homogeneous one in three (projective). It must
      be irreducible over Q.
    - Points are written `{x0, y0}` (affine) or `{x0, y0, z0}` (projective);
      `{0, 1, 0}` is the point at infinity in the y-direction.
    - The package projects the curve onto the x-line, so n = deg_y f is the
      number of sheets.

## 1. The curve as an object

`AlgebraicCurve[f, {x, y}]` validates f and puts it into a canonical form:
- denominators and integer content are cleared;
- the sign is fixed so that the leading coefficient is positive.

Two descriptions of the same curve therefore give the same object, and the
object evaluates to itself.

```mathematica
In[1]:= c = AlgebraicCurve[3 y^2/2 - 3 x^3/2 + 3 x/2, {x, y}]
Out[1]= AlgebraicCurve[x - x^3 + y^2, {x, y}]

In[2]:= c === AlgebraicCurve[-x + x^3 - y^2, {x, y}]
Out[2]= True

In[3]:= AlgebraicCurveQ[c]
Out[3]= True
```

An object answers property queries. `c["Properties"]` lists them all. Every
query that has a top-level head (`AlgebraicCurveGenus`, `PeriodMatrix`, ...)
also accepts the raw pair `f, {x, y}`, so the object is a convenience, not a
requirement.

```mathematica
In[4]:= {c["Degree"], c["ProjectiveQ"], c["AbsolutelyIrreducibleQ"]}
Out[4]= {3, False, True}

In[5]:= cp = HomogenizeCurve[c, z]
Out[5]= AlgebraicCurve[-x^3 + y^2 z + x z^2, {x, y, z}]

In[6]:= cp["AffineCurve"]
Out[6]= AlgebraicCurve[x - x^3 + y^2, {x, y}]
```

Irreducibility over Q is required, and an input that factors is refused with
the factorisation. Irreducibility over the algebraic closure is a property,
decided exactly. The pair of lines x² = 2y² is irreducible over Q but splits
over Q(√2). The genus is defined only for absolutely irreducible curves, so
`AlgebraicCurveGenus` refuses that one.

```mathematica
In[7]:= AlgebraicCurve[x^2 - y^2, {x, y}]
AlgebraicCurve::irred: x^2 - y^2 is not irreducible over the rationals: it is (x - y)*(x + y).
Out[7]= AlgebraicCurve[x^2 - y^2, {x, y}]

In[8]:= AlgebraicCurve[x^2 - 2 y^2, {x, y}]["AbsolutelyIrreducibleQ"]
Out[8]= False

In[9]:= AlgebraicCurveGenus[x^2 - 2 y^2, {x, y}]
AlgebraicCurveGenus::absirr: -x^2 + 2*y^2 is not absolutely irreducible; the invariant is defined for each component separately.
Out[9]= AlgebraicCurveGenus[x^2 - 2 y^2, {x, y}]
```

Everything the package computes about a curve is cached on the object. Asking
twice costs a table lookup:

```mathematica
In[10]:= big = AlgebraicCurve[x^7 + y^7 + x^3 y^2 - 1, {x, y}];

In[11]:= First[AbsoluteTiming[AlgebraicCurveGenus[big]]] < 1
Out[11]= True

In[12]:= First[AbsoluteTiming[AlgebraicCurveGenus[big]]] < 10^-3
Out[12]= True
```

## 2. Local structure: singular points, Newton polygons, Puiseux series

Near a point of the curve, the solutions y(x) of f(x, y) = 0 are fractional
power series: Puiseux series. Their exponents determine the topology of the
singularity. Take the classical curve (y² − x³)² − 4x⁵y − x⁷ = 0:

```mathematica
In[13]:= e = AlgebraicCurve[(y^2 - x^3)^2 - 4 x^5 y - x^7, {x, y}];

In[14]:= AlgebraicCurveSingularities[e]
Out[14]= {<|"Point" -> {0, 0, 1}, "Multiplicity" -> 4, "Delta" -> 8, "Branches" -> 1|>, <|"Point" -> {-4, -8, 1}, "Multiplicity" -> 2, "Delta" -> 1, "Branches" -> 2|>, <|"Point" -> {0, 1, 0}, "Multiplicity" -> 3, "Delta" -> 6, "Branches" -> 1|>}
```

There are three singular points: the origin, an ordinary node at (−4, −8) that
is easy to miss by eye, and a point at infinity. Each is listed with:
- its multiplicity;
- its δ-invariant (the number of double points it is worth);
- the number of analytic branches through it.

Points are exact. A singular point with irrational coordinates is given in
radicals or as `Root` objects, one entry per Galois conjugate.

The Newton polygon at x = 0 sees only the first characteristic exponent. All
four roots y(x) start like x^(3/2):

```mathematica
In[15]:= NewtonPolygon[e, {x, 0}]
Out[15]= <|"Vertices" -> {{0, 6}, {4, 0}}, "Exponents" -> {3/2}, "Multiplicities" -> {4}|>
```

The Puiseux expansion goes further:

```mathematica
In[16]:= PuiseuxSeries[e, {x, 0, 3}]
Out[16]= {x^(3/2) + x^(7/4) + O[x]^3}
```

y = x^(3/2) + x^(7/4) + …. The second characteristic exponent, 7/4, makes
the four roots one cycle: a single branch with ramification index 4 and
Puiseux characteristic (4; 6, 7). Duval's rational form shows the same branch
as one parametrization x = t⁴, without choosing an embedding of any
algebraic number:

```mathematica
In[17]:= PuiseuxSeries[e, {x, 0, 2}, t]
Out[17]= {{x -> t^4, y -> t^6 + t^7 + O[t]^8}}
```

The δ-invariant 8 at the origin agrees with Milnor's formula for this
characteristic: μ = 2δ − r + 1 = 16 for a single branch, r = 1.

Series at infinity are expansions in 1/x:

```mathematica
In[18]:= NewtonPolygon[e, {x, Infinity}]
Out[18]= <|"Vertices" -> {{0, 0}, {4, 7}}, "Exponents" -> {-7/4}, "Multiplicities" -> {4}|>

In[19]:= PuiseuxSeries[y^2 - x^3 - x, {x, y}, {x, Infinity, 3}]
Out[19]= {1/(1/x)^(3/2) + 1/2 Sqrt[1/x] - 1/8 (1/x)^(5/2) + O[1/x]^3}
```

At a point where the curve is smooth but the projection to x ramifies, the
expansion is in a root of x. Here three sheets of the Klein quartic meet over
x = 0:

```mathematica
In[20]:= klein = AlgebraicCurve[x^3 y + y^3 + x, {x, y}];

In[21]:= PuiseuxSeries[klein, {x, 0, 5}, t]
Out[21]= {{x -> -t^3, y -> t + 1/3 t^8 + O[t]^15}}
```

## 3. The genus, computed two ways

The geometric genus can be computed from the singularities or from the
ramification, and `AlgebraicCurveGenus` does both:
- **Plücker:** for a plane curve of degree d,
  g = (d − 1)(d − 2)/2 − Σ_P δ_P, summed over the singular points, including
  those at infinity.
- **Riemann–Hurwitz:** for the n-sheeted projection to the x-line,
  2g − 2 = −2n + Σ (e_P − 1), summed over all places, including those over
  x = ∞.

By default `AlgebraicCurveGenus` returns the genus only if the two routes
agree, and otherwise reports an internal inconsistency. Each route is also a
head of its own, and `"GenusCertificate"` shows both.

```mathematica
In[22]:= AlgebraicCurveGenus[e]
Out[22]= 0

In[23]:= e["GenusCertificate"]
Out[23]= <|"RiemannHurwitz" -> 0, "Plucker" -> 0|>

In[24]:= Names["AlgebraicCurveGenus`*"]
Out[24]= {"AlgebraicCurveGenus`Plucker", "AlgebraicCurveGenus`RiemannHurwitz"}

In[25]:= {AlgebraicCurveGenus`Plucker[klein], AlgebraicCurveGenus`RiemannHurwitz[klein]}
Out[25]= {3, 3}
```

For e: d = 7, so (d − 1)(d − 2)/2 = 15, and the δ-invariants 8 + 1 + 6 = 15
use it up. The curve is rational. The Fermat curves follow (n − 1)(n − 2)/2:

```mathematica
In[26]:= Table[AlgebraicCurveGenus[x^n + y^n - 1, {x, y}], {n, 2, 9}]
Out[26]= {0, 1, 3, 6, 10, 15, 21, 28}
```

Hyperelliptic and superelliptic curves of high degree are fast too. A simple
branch point is counted without any number-field arithmetic:

```mathematica
In[27]:= AlgebraicCurveGenus[y^2 - x^101 - 1, {x, y}]
Out[27]= 50

In[28]:= AlgebraicCurveGenus[y^5 - x^12 - 1, {x, y}]
Out[28]= 22
```

## 4. The function field: integral bases and holomorphic differentials

The integral closure of Q[x] in the function field Q(x)[y]/(f) is a free
Q[x]-module of rank n = deg_y f. `IntegralBasis` computes a triangular basis
by van Hoeij's algorithm. The denominators record how far y must be divided
by powers of x before integrality fails at the singular points above it.

```mathematica
In[29]:= IntegralBasis[y^3 - x^7, {x, y}]
Out[29]= {1, y/x^2, y^2/x^4}

In[30]:= IntegralBasis[e]
Out[30]= {1, y/x, y^2/x^3, (10 x^4 - 3 x^3 y + 2 x y^2 + y^3)/(4 x^4 + x^5)}
```

y/x² is integral on y³ = x⁷ because y ~ x^(7/3) on every branch at the
origin, so v(y/x²) = 1/3 > 0. The result is certified: the degree of the
discriminant must equal twice the total degree of the denominators plus the
finite ramification, which is computed independently.

Holomorphic differentials are P(x, y) dx / f_y, where P runs over the
**adjoint** polynomials of degree ≤ d − 3: those that vanish to the right
order at every branch of every singular point (Brill–Noether). On a smooth
plane curve every polynomial of degree ≤ d − 3 is adjoint. A node imposes one
condition. A rational curve has none at all.

```mathematica
In[31]:= HolomorphicDifferentials[y^2 - x^5 - 1, {x, y}]
Out[31]= {1/(2 y), x/(2 y)}

In[32]:= q = AlgebraicCurve[x^4 + y^4 + x^2 - y^2, {x, y}];

In[33]:= AlgebraicCurveSingularities[q]
Out[33]= {<|"Point" -> {0, 0, 1}, "Multiplicity" -> 2, "Delta" -> 1, "Branches" -> 2|>}

In[34]:= HolomorphicDifferentials[q]
Out[34]= {x/(-2 y + 4 y^3), y/(-2 y + 4 y^3)}

In[35]:= q["AdjointPolynomials", 1]
Out[35]= {x, y}

In[36]:= HolomorphicDifferentials[e]
Out[36]= {}
```

The quartic q has a node at the origin, so the adjoints of degree 1 must vanish
there: x and y, but not 1. That gives genus 3 − 1 = 2.

The numerators are the coordinates of the **canonical map** C → P^(g−1).
For the Klein quartic they are (1 : x : y): the canonical map is the plane
embedding itself, which is what being a smooth plane quartic means. For the
curve y² − 2x⁴y − 1 = 0 they are (1 : x : x²): the canonical map factors through
x, so it has degree 2 onto a conic. That is the hyperelliptic case (§9).

```mathematica
In[37]:= Together[HolomorphicDifferentials[klein] D[klein["Polynomial"], y]]
Out[37]= {1, x, y}

In[38]:= dis = AlgebraicCurve[y^2 - 2 x^4 y - 1, {x, y}];

In[39]:= Together[HolomorphicDifferentials[dis] D[dis["Polynomial"], y]]
Out[39]= {1, x, x^2}
```

## 5. Divisors, Riemann–Roch spaces and Weierstrass points

A divisor is a formal sum of points. `CurveDivisor` represents one on rational
points of a curve. Each point must be smooth, or singular with a single
branch. Divisors add, subtract and scale.

```mathematica
In[40]:= h = AlgebraicCurve[y^2 - x^5 - 1, {x, y}];

In[41]:= D1 = CurveDivisor[h, <|{0, 1} -> 2, {0, -1} -> 1|>]
Out[41]= CurveDivisor[AlgebraicCurve[-1 - x^5 + y^2, {x, y}], <|{0, -1, 1} -> 1, {0, 1, 1} -> 2|>]

In[42]:= D2 = CurveDivisor[h, <|{0, 1, 0} -> 3|>]
Out[42]= CurveDivisor[AlgebraicCurve[-1 - x^5 + y^2, {x, y}], <|{0, 1, 0} -> 3|>]

In[43]:= D1 + D2
Out[43]= CurveDivisor[AlgebraicCurve[-1 - x^5 + y^2, {x, y}], <|{0, -1, 1} -> 1, {0, 1, 0} -> 3, {0, 1, 1} -> 2|>]

In[44]:= {(D1 + D2)["Degree"], (D1 - D2)["EffectiveQ"]}
Out[44]= {6, False}
```

L(D) is the space of functions h with div(h) + D ≥ 0, and `RiemannRochBasis`
gives a basis of it. It uses the Brill–Noether residue theorem, so every
function is a quotient of adjoints. On a genus-2 curve, Riemann–Roch says
ℓ(D) = deg D − g + 1 = 5 for deg D = 6 > 2g − 2:

```mathematica
In[45]:= RiemannRochBasis[h, D1 + D2]
Out[45]= {1/x, (1 + y)/x^2, 1, y/x, x}

In[46]:= (2 D1)["Dimension"]
Out[46]= 5
```

The dimensions ℓ(kP) for k = 0, 1, 2, … increase by 0 or 1 at each step. The
values of k where they do not increase are the **Weierstrass gaps** at P, and
there are exactly g of them. At a general point the gaps are 1, …, g. A point
with any other gap sequence is a Weierstrass point.

On y² = x⁵ + 1 the Weierstrass points are the six fixed points of the
hyperelliptic involution: the point at infinity and the five points with
y = 0. Their gaps are {1, 3}. At an ordinary point such as (0, 1) the gaps are
{1, 2}:

```mathematica
In[47]:= Table[Length[RiemannRochBasis[h, <|{0, 1, 0} -> k|>]], {k, 0, 6}]
Out[47]= {1, 1, 2, 2, 3, 4, 5}

In[48]:= Table[Length[RiemannRochBasis[h, <|{-1, 0} -> k|>]], {k, 0, 6}]
Out[48]= {1, 1, 2, 2, 3, 4, 5}

In[49]:= Table[Length[RiemannRochBasis[h, <|{0, 1} -> k|>]], {k, 0, 6}]
Out[49]= {1, 1, 1, 2, 3, 4, 5}

In[50]:= RiemannRochBasis[h, <|{0, 1, 0} -> 5|>]
Out[50]= {1, x, y, x^2}
```

L(5·∞) = ⟨1, x, y, x²⟩: x has a double pole and y a pole of order 5 at
infinity, so no function has a pole of order 1 or 3 there. On the Fermat
quartic, (1, 0) is a hyperflex, where the tangent line x = 1 meets the curve
four times. Its gap sequence {1, 2, 5} is the one a smooth quartic has at a
hyperflex:

```mathematica
In[51]:= f4 = AlgebraicCurve[x^4 + y^4 - 1, {x, y}];

In[52]:= Table[Length[RiemannRochBasis[f4, <|{1, 0} -> k|>]], {k, 0, 7}]
Out[52]= {1, 1, 1, 2, 3, 3, 4, 5}
```

A point given with irrational coordinates, or one not on the curve, is
refused:

```mathematica
In[53]:= RiemannRochBasis[h, <|{2, Sqrt[33]} -> 1|>]
RiemannRochBasis::pt: {2, Sqrt[33]} is not a point {x0, y0} or {x0, y0, z0} with rational coordinates.
Out[53]= RiemannRochBasis[AlgebraicCurve[-1 - x^5 + y^2, {x, y}], <|{2, Sqrt[33]} -> 1|>]
```

## 6. Intersections

`AlgebraicCurveIntersections` gives every intersection point in the projective
plane, exactly, with its multiplicity. The multiplicity I_P is computed branch
by branch: for each branch of the first curve at P, the order of the second
polynomial along that branch, summed over the branches. Bézout's theorem,
Σ I_P = deg C₁ · deg C₂, is checked on every call.

```mathematica
In[54]:= AlgebraicCurveIntersections[AlgebraicCurve[y^2 - x^3, {x, y}], y^2 - x^3 - x^4]
Out[54]= {<|"Point" -> {0, 0, 1}, "Multiplicity" -> 8|>, <|"Point" -> {0, 1, 0}, "Multiplicity" -> 4|>}

In[55]:= AlgebraicCurveIntersections[klein, x]
Out[55]= {<|"Point" -> {0, 0, 1}, "Multiplicity" -> 3|>, <|"Point" -> {0, 1, 0}, "Multiplicity" -> 1|>}

In[56]:= ix = AlgebraicCurveIntersections[c, x^2 + y^2 - 4];

In[57]:= Length[ix]
Out[57]= 6

In[58]:= Total[#["Multiplicity"] & /@ ix]
Out[58]= 6
```

The cusp y² = x³ and the quartic y² = x³ + x⁴ meet with multiplicity 8 at
the origin: the branch x = t², y = t³ makes y² − x³ − x⁴ vanish to order 8.
They also meet with multiplicity 4 at infinity. The total is 3 · 4 = 12. The
line x = 0 is an inflectional tangent of the Klein quartic at the origin
(multiplicity 3). The cubic c meets the circle x² + y² = 4 in six simple
points, 3 · 2 = 6. Their coordinates are `Root` objects of degree 3 and 6, one
entry per Galois conjugate.

## 7. Rational curves: parametrization and implicitization

A curve of genus 0 with a rational smooth point P has a parametrization over
Q. The point gives a function h with L(P) = ⟨1, h⟩, which is a birational map
to the line. Inverting it gives x(t), y(t). Take the trifolium, whose triple
point at the origin takes all three of its δ:

```mathematica
In[59]:= trif = AlgebraicCurve[(x^2 + y^2)^2 + 3 x^2 y - y^3, {x, y}];

In[60]:= AlgebraicCurveSingularities[trif]
Out[60]= {<|"Point" -> {0, 0, 1}, "Multiplicity" -> 3, "Delta" -> 3, "Branches" -> 3|>}

In[61]:= p = AlgebraicCurveParametrization[trif, t]
Out[61]= {x -> (-3 t + t^3)/(1 + 2 t^2 + t^4), y -> (-3 t^2 + t^4)/(1 + 2 t^2 + t^4)}

In[62]:= Simplify[((x^2 + y^2)^2 + 3 x^2 y - y^3) /. p]
Out[62]= 0

In[63]:= AlgebraicCurveImplicitization[{x, y} /. p, t, {x, y}]
Out[63]= AlgebraicCurve[x^4 + 3 x^2 y + 2 x^2 y^2 - y^3 + y^4, {x, y}]
```

The round trip returns the curve. The nodal cubic gives the familiar
parametrization by lines through the node. A conic needs a rational point,
and the circle x² + y² = 2 has one, (1, 1). The option `"Point"` chooses
another:

```mathematica
In[64]:= AlgebraicCurveParametrization[y^2 - x^3 - x^2, {x, y}, t]
Out[64]= {x -> -1 + t^2, y -> -t + t^3}

In[65]:= AlgebraicCurveParametrization[x^2 + y^2 - 2, {x, y}, t, "Point" -> {1, -1}]
Out[65]= {x -> (-1 - 2 t + t^2)/(1 + t^2), y -> (1 - 2 t - t^2)/(1 + t^2)}
```

The circle x² + y² = 3 has no rational point at all, because 3 is not a sum of
two rational squares. So it has no parametrization over Q, and the package says
so instead of inventing one. A curve of positive genus has no rational
parametrization at all:

```mathematica
In[66]:= AlgebraicCurveParametrization[x^2 + y^2 - 3, {x, y}, t]
AlgebraicCurveParametrization::norat: No rational point was found on the curve; give one with "Point" -> {x0, y0}.
Out[66]= AlgebraicCurveParametrization[-3 + x^2 + y^2, {x, y}, t]

In[67]:= AlgebraicCurveParametrization[y^2 - x^3 - x, {x, y}, t]
AlgebraicCurveParametrization::genus: The curve has genus 1; only genus-0 curves have a rational parametrization.
Out[67]= AlgebraicCurveParametrization[-x - x^3 + y^2, {x, y}, t]
```

Implicitization accepts any rational parametrization. One that traces the
curve twice, such as (t², t⁴), gives the same curve:

```mathematica
In[68]:= AlgebraicCurveImplicitization[{(t^2 - 1)/(t^2 + 1), 2 t/(t^2 + 1)}, t, {x, y}]
Out[68]= AlgebraicCurve[-1 + x^2 + y^2, {x, y}]

In[69]:= AlgebraicCurveImplicitization[{t^2, t^4}, t, {x, y}]
Out[69]= AlgebraicCurve[-x^2 + y, {x, y}]
```

## 8. Genus one: Weierstrass forms and the j-invariant

A genus-1 curve with a rational point P is an elliptic curve. `WeierstrassForm`
builds its short Weierstrass model from the Riemann–Roch spaces:
- u ∈ L(2P) and v ∈ L(3P);
- the one linear relation among 1, u, v, u², uv, u³, v² in the
  7-dimensional space L(6P) is the cubic equation.

The result is the model and the birational maps in both directions.

```mathematica
In[70]:= cub = AlgebraicCurve[x^3 + y^3 - 2 x y - 1, {x, y}];

In[71]:= w = WeierstrassForm[cub, {u, v}]
Out[71]= {v^2 == -3562623/4 + 56862 u + u^3, {u -> (783 - 243 x - 243 y)/(2 + 3 x + 3 y), v -> (25515 x - 25515 y)/(4 + 6 x + 6 y)}, {x -> (7047 - 18 u + 2 v)/(4374 + 54 u), y -> (7047 - 18 u - 2 v)/(4374 + 54 u)}}
```

Both maps can be checked by substitution. Pulling v² − (u³ + Au + B) back to
the cubic gives a multiple of its equation, and pushing the cubic's equation
forward gives a multiple of the Weierstrass equation:

```mathematica
In[72]:= Together[(w[[1, 1]] - w[[1, 2]]) /. w[[2]]]
Out[72]= (651015225 (-1 + x^3 - 2 x y + y^3))/(2 + 3 x + 3 y)^3

In[73]:= Together[(x^3 + y^3 - 2 x y - 1) /. w[[3]]]
Out[73]= -(35 (-3562623 + 227448 u + 4 u^3 - 4 v^2))/(108 (81 + u)^3)

In[74]:= {aa, bb} = {Coefficient[w[[1, 2]], u, 1], Coefficient[w[[1, 2]], u, 0]}
Out[74]= {56862, -3562623/4}

In[75]:= {1728 4 aa^3/(4 aa^3 + 27 bb^2), JInvariant[cub]}
Out[75]= {71991296/42875, 71991296/42875}
```

`JInvariant` needs no rational point when the curve has degree 2 in one
variable, through the invariants of the binary quartic, or is a plane cubic,
through the Aronhold invariants S and T of the Hessian pencil. Selmer's cubic
3x³ + 4y³ + 5 = 0 has points everywhere locally but no rational point, and its
j-invariant is still 0:

```mathematica
In[76]:= JInvariant[3 x^3 + 4 y^3 + 5, {x, y}]
Out[76]= 0

In[77]:= JInvariant[x^2 y^2 - x^2 - y^2 - 3, {x, y}]
Out[77]= 2048/3

In[78]:= JInvariant[y^2 - x^4 - 1, {x, y}]
Out[78]= 1728
```

For other curves `JInvariant` goes through `WeierstrassForm`, which searches
for a rational point of small height. If it finds none it says so (`::norat`),
and a point can be supplied with `"Point" -> {x0, y0}`.

## 9. Hyperelliptic curves

A curve of genus g ≥ 2 is hyperelliptic when it has a map of degree 2 to the
line. `HyperellipticCurveQ` decides this by Noether's theorem. The products of
pairs of holomorphic differentials span 3g − 3 dimensions on a
non-hyperelliptic curve and only 2g − 1 on a hyperelliptic one. Every genus-2
curve is hyperelliptic. Smooth plane quartics and the Picard curve y³ = x⁴ + 1
are not:

```mathematica
In[79]:= HyperellipticCurveQ /@ {klein, f4, AlgebraicCurve[y^3 - x^4 - 1, {x, y}]}
Out[79]= {False, False, False}

In[80]:= {AlgebraicCurveGenus[dis], HyperellipticCurveQ[dis]}
Out[80]= {3, True}
```

`HyperellipticForm` finds the model v² = P(u) and the map to it. u is a
ratio of two holomorphic differentials, so it is a function of degree 2.
Disguised hyperelliptic curves come out in their natural form:

```mathematica
In[81]:= HyperellipticForm[dis, {u, v}]
Out[81]= {v^2 == 1 + u^8, {u -> x, v -> -x^4 + y}}

In[82]:= HyperellipticForm[q, {u, v}]
Out[82]= {v^2 == -1 + u^2 - u^4 + u^6, {u -> y/x, v -> (x^4 + y^4)/x^3}}
```

The nodal quartic q of §4 is hyperelliptic of genus 2. With u = y/x, the
quartic becomes x²(1 + u⁴) = u² − 1, and v = x(1 + u⁴) satisfies
v² = (u² − 1)(1 + u⁴), which is the sextic returned.

## 10. The Riemann surface: monodromy and homology

Over C, the curve is an n-sheeted branched cover of the Riemann sphere. The
numerical part of the package starts from the branch points: the roots of
disc_y(f) · lc_y(f).
- **Paths:** the paths avoid the branch points along the edges of their Voronoi
  diagram.
- **Continuation:** the n sheets are continued along every edge with step
  control.
- **Monodromy:** going once around a branch point permutes the sheets. That
  permutation is the local monodromy.

```mathematica
In[83]:= mono = MonodromyGroup[klein]["Monodromy"];

In[84]:= Length[mono]
Out[84]= 8

In[85]:= Values[mono]
Out[85]= {Cycles[{{1, 3}}], Cycles[{{1, 2, 3}}], Cycles[{{1, 3}}], Cycles[{{1, 2}}], Cycles[{{1, 2}}], Cycles[{{2, 3}}], Cycles[{{2, 3}}], Cycles[{{1, 2}}]}

In[86]:= GroupOrder[PermutationGroup[Values[mono]]]
Out[86]= 6
```

The Klein quartic has 8 finite branch points. Seven are simple (a
transposition) and one, over x = 0, is a 3-cycle: the three sheets of §2 that
meet there. The monodromy group is the full S₃, so the curve is irreducible
over C.

Riemann–Hurwitz now checks the genus from the topology alone. The finite
branch points contribute Σ(e − 1) = 9. The cover needs 2g − 2 + 2n = 10, and
the missing 1 comes from x = ∞, where two sheets meet (y ~ ±i x^(3/2)).

```mathematica
In[87]:= ram = Total[(Length[#] - 1) & /@ Flatten[First /@ Values[mono], 1]]
Out[87]= 9

In[88]:= 2 AlgebraicCurveGenus[klein] - 2 + 2*3 - ram
Out[88]= 1
```

Lifting the Voronoi graph to the sheets gives a graph whose cycles generate
the first homology group H₁. Intersection numbers come from the planar
rotation system, and integer symplectic reduction gives a canonical basis
a₁, …, a_g, b₁, …, b_g with a_i · b_j = δ_ij. Each basis cycle is an integer
combination of the lifted cycles:

```mathematica
In[89]:= hb = HomologyBasis[klein];

In[90]:= {Length[hb["Cycles"]], Dimensions[hb["a"]], Dimensions[hb["b"]]}
Out[90]= {22, {3, 22}, {3, 22}}
```

## 11. Periods and the Riemann matrix

Integrating the holomorphic differentials over the canonical cycles gives the
g × 2g period matrix (A | B), and the normalised **Riemann matrix**
Ω = A⁻¹B. The integrals are adaptive Gauss–Legendre quadratures in ball
arithmetic. Every path is cut into pieces no longer than their distance to the
nearest branch point, so the quadrature converges geometrically at any
precision. Two independent certificates are checked on every computation:
- Ω is symmetric;
- Im Ω is positive definite.

Both are Riemann's bilinear relations, and they fail for a wrong homology
basis, a wrong intersection number or a wrong sheet.

```mathematica
In[91]:= Dimensions[PeriodMatrix[klein]]
Out[91]= {3, 6}

In[92]:= Om = klein["RiemannMatrix"]
Out[92]= {{0.125 + 0.992157*I, 0.25 - 0.661438*I, -0.625 + 0.330719*I}, {0.25 - 0.661438*I, 0.5 + 1.32288*I, 0.25 - 0.661438*I}, {-0.625 + 0.330719*I, 0.25 - 0.661438*I, -0.875 + 0.992157*I}}

In[93]:= {Om === Transpose[Om], Eigenvalues[Im[Om]]}
Out[93]= {True, {2.25829, 0.661438, 0.387461}}
```

The Klein quartic has a closed form, Ω₁₁ = (1 + 3√7 i)/8 in this basis.
`WorkingPrecision` gives any number of digits, and the result carries exactly
the precision asked for:

```mathematica
In[94]:= Om30 = klein["RiemannMatrix", WorkingPrecision -> 30];

In[95]:= Precision[Om30]
Out[95]= 30.0

In[96]:= Om30[[1, 1]]
Out[96]= 0.125000000000000000000000000000 + 0.992156741649221471438105907615*I

In[97]:= Abs[Om30[[1, 1]] - (1/8 + 3 Sqrt[7]/8 I)] < 10^-29
Out[97]= True
```

For genus 1, τ = Ω₁₁ determines the curve up to isomorphism through
j(τ) = 32 (θ₂⁸ + θ₃⁸ + θ₄⁸)³ / (θ₂θ₃θ₄)⁸, where q = e^(iπτ). This is
an independent end-to-end check of the whole numerical pipeline against the
exact `JInvariant`:

```mathematica
In[98]:= ell = AlgebraicCurve[y^2 + y - x^3 + x, {x, y}];

In[99]:= tau = ell["RiemannMatrix", WorkingPrecision -> 30][[1, 1]]
Out[99]= 0.818915399106146445162493280839*I

In[100]:= jtheta[t_] := Module[{qq = Exp[I Pi t]}, 32 (EllipticTheta[2, 0, qq]^8 + EllipticTheta[3, 0, qq]^8 + EllipticTheta[4, 0, qq]^8)^3/(EllipticTheta[2, 0, qq] EllipticTheta[3, 0, qq] EllipticTheta[4, 0, qq])^8]

In[101]:= {jtheta[tau], N[JInvariant[ell], 30]}
Out[101]= {2988.97297297297297297297297297, 2988.97297297297297297297297297}
```

The curve y² + y = x³ − x is the elliptic curve of conductor 37 (37a1), with
j = 110592/37.

## 12. The Abel map

The Abel map sends a point P to ∫ from P₀ to P of the normalised differentials
(those with unit a-periods), modulo the period lattice Z^g + ΩZ^g. Its
values lie in the Jacobian. `AbelMap[c, P0, P]` computes it. The path runs from
P₀ into the path graph, along the lifted graph, and out to P. A point over a
branch point is reached by integrating in the local parameter there.

The Abel map turns the group law into addition. On 37a1 the point P = (0, 0)
generates the Mordell–Weil group: 2P = (1, 0), 3P = (−1, −1), 4P = (2, −3),
5P = (1/4, −5/8), 6P = (6, 14). With base point P, the image of (k + 1)P must
be k times the image of 2P, modulo the lattice ⟨1, τ⟩:

```mathematica
In[102]:= tau0 = ell["RiemannMatrix"][[1, 1]];

In[103]:= reduce[z_] := Module[{n = Round[Im[z]/Im[tau0]], r}, r = z - n tau0; Chop[r - Round[Re[r]], 10^-9]]

In[104]:= z1 = AbelMap[ell, {0, 0}, {1, 0}][[1]]
Out[104]= 0.310541 + 0.409458*I

In[105]:= pts = {{1, 0}, {-1, -1}, {2, -3}, {1/4, -5/8}, {6, 14}};

In[106]:= Table[reduce[AbelMap[ell, {0, 0}, pts[[k]]][[1]] - k z1], {k, 1, 5}]
Out[106]= {0, 0, 0, 0, 0}

In[107]:= AbelMap[ell, {0, 0}, {1/4, -5/8}, WorkingPrecision -> 20]
Out[107]= {0.24216543489655759993}
```

## 13. Theta functions

The Riemann theta function θ(z, Ω) = Σ_n exp(πi n·Ωn + 2πi n·z) and its
versions with characteristics are computed by `SiegelTheta`, through FLINT's
quasi-linear `acb_theta`. `SiegelReduce` moves Ω into the Siegel fundamental
domain and returns the symplectic matrix that does it.

```mathematica
In[108]:= g2 = AlgebraicCurve[y^2 - x^5 + 1, {x, y}];

In[109]:= W = g2["RiemannMatrix"]
Out[109]= {{1.0 + 1.17557*I, -0.809017 - 0.587785*I}, {-0.809017 - 0.587785*I, 0.309017 + 0.951057*I}}

In[110]:= {Wr, M} = SiegelReduce[W];

In[111]:= Wr
Out[111]= {{-0.309017 + 0.951057*I, -0.5 - 0.363271*I}, {-0.5 - 0.363271*I, 0.309017 + 0.951057*I}}

In[112]:= J4 = {{0, 0, 1, 0}, {0, 0, 0, 1}, {-1, 0, 0, 0}, {0, -1, 0, 0}};

In[113]:= M . J4 . Transpose[M] == J4
Out[113]= True
```

A genus-2 curve has 16 half-integer characteristics [a, b]:
- 6 are odd (4a·b odd), and their theta constants vanish identically;
- 10 are even, and for a smooth genus-2 curve none of their theta constants
  vanishes.

```mathematica
In[114]:= chars = Tuples[{0, 1/2}, 4];

In[115]:= parity = OddQ[4 #[[1 ;; 2]] . #[[3 ;; 4]]] & /@ chars;

In[116]:= thetas = Table[Abs[SiegelTheta[{ch[[1 ;; 2]], ch[[3 ;; 4]]}, W, {0., 0.}]], {ch, chars}];

In[117]:= Chop[Pick[thetas, parity], 10^-12]
Out[117]= {0, 0, 0, 0, 0, 0}

In[118]:= Min[Pick[thetas, Not /@ parity]]
Out[118]= 0.835976
```

Quasi-periodicity: θ(z + Ωe₁) = exp(−πiΩ₁₁ − 2πiz₁) θ(z).

```mathematica
In[119]:= SiegelTheta[W, {0.1, 0.2} + W . {1, 0}]/SiegelTheta[W, {0.1, 0.2}]
Out[119]= -32.4996 + 23.6124*I

In[120]:= Exp[-Pi I W[[1, 1]] - 2 Pi I 0.1]
Out[120]= -32.4996 + 23.6124*I
```

## 14. Methods, limits and where to go next

| Task | Head | Method |
|---|---|---|
| canonical object, properties | `AlgebraicCurve` | canonical form + per-curve cache |
| singular points, δ, branches | `AlgebraicCurveSingularities` | Duval's rational Newton–Puiseux over exact number fields |
| genus | `AlgebraicCurveGenus` | Riemann–Hurwitz and Plücker, which must agree |
| local expansions | `NewtonPolygon`, `PuiseuxSeries` | Duval |
| integral basis | `IntegralBasis` | van Hoeij 1994, certified by the discriminant |
| differentials | `HolomorphicDifferentials` | Brill–Noether adjoints |
| Riemann–Roch | `CurveDivisor`, `RiemannRochBasis` | residue theorem |
| intersections | `AlgebraicCurveIntersections` | branch orders, Bézout check |
| genus 0 | `AlgebraicCurveParametrization`, `AlgebraicCurveImplicitization` | L(P); resultants |
| genus 1 | `WeierstrassForm`, `JInvariant` | L(2P), L(3P), L(6P); invariant theory |
| hyperelliptic | `HyperellipticCurveQ`, `HyperellipticForm` | Noether; ratio of differentials |
| Riemann surface | `MonodromyGroup`, `HomologyBasis`, `PeriodMatrix`, `AbelMap` | Voronoi paths, ball Gauss–Legendre |
| theta | `SiegelTheta`, `SiegelReduce` | FLINT `acb_theta` |

Current limits, each with its own message:
- Curves must have rational coefficients (no `Extension`).
- `PuiseuxSeries` expands at rational points and at infinity, but not at an
  irrational algebraic point (`::alg`).
- Divisors are supported on rational points that are smooth or have a single
  branch.
- `AlgebraicCurveParametrization` and `WeierstrassForm` need a rational point
  of small height, or one given with `"Point"`.
- Branch points closer together than about 10⁻¹⁰ of their size defeat the
  double-precision path continuation (`MonodromyGroup::path`).

```mathematica
In[121]:= PuiseuxSeries[y^2 - x^3 - 2, {x, y}, {x, Sqrt[2], 3}]
PuiseuxSeries::alg: Expansions at the algebraic point Sqrt[2] are not yet supported; give a rational point or Infinity.
Out[121]= PuiseuxSeries[-2 - x^3 + y^2, {x, y}, {x, Sqrt[2], 3}]

In[122]:= WeierstrassForm[y^2 - x^4 + 6 x^3 - 11 x^2 + 6 x - 2, {x, y}, {u, v}]
WeierstrassForm::norat: No rational point was found on the curve; give one with "Point" -> {x0, y0}.
Out[122]= WeierstrassForm[-2 + 6 x - 11 x^2 + 6 x^3 - x^4 + y^2, {x, y}, {u, v}]

In[123]:= JInvariant[y^2 - x^4 + 6 x^3 - 11 x^2 + 6 x - 2, {x, y}]
Out[123]= 810448/41
```

The last curve shows the difference between the two routes. Its only rational
places are branches of a singular point at infinity, so `WeierstrassForm` has
no point to start from, but `JInvariant` needs none.

Further reading:
- Each head's reference page in the
  [documentation center](../documentation/algebraic-curves/index.md) has the
  options, messages and more examples.
- The literature behind the algorithms (Duval, van Hoeij, Brill–Noether, Hess,
  Deconinck–van Hoeij, Bruin–Sijsling–Zotine, Elkies–Kieffer) is collected in
  [`docs/references/alg_curves/`](https://github.com/stblake/mathilda/tree/main/docs/references/alg_curves).

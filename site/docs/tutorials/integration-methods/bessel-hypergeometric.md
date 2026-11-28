# Bessel integrals in hypergeometric and Meijer-G form

`Method -> "BesselHypergeometric"` integrates

\[
c\,x^{m}\,Z_1(bx^{p})\,\bigl[Z_2(bx^{p})\bigr], \qquad Z_i \in \{J, Y, I, K\},
\]

for any orders, numeric or symbolic, and any \(m, b, p\) free of \(x\). The
antiderivatives it handles cannot be written in Bessel functions, so the stage
writes them as generalized hypergeometric functions \({}_pF_q\) or as Meijer
\(G\)-functions:

```mathematica
In[1]:= Integrate[BesselJ[1/3, x]^2, x, Method -> "BesselHypergeometric"]
Out[1]= (3 x^(5/3) HypergeometricPFQ[{5/6, 5/6}, {4/3, 5/3, 11/6}, -x^2])/(5 2^(2/3) Gamma[4/3]^2)

In[2]:= Integrate[BesselK[0, x], x, Method -> "BesselHypergeometric"]
Out[2]= 1/4 x MeijerG[{{1/2}, {}}, {{0, 0}, {-1/2}}, 1/2 x, 1/2]
```

The [Holonomic](holonomic.md) stage looks for an antiderivative in the module
of Bessel products. Some integrands have none there: \(\int J_\nu^2\),
\(\int K_0\), and \(\int J_\mu J_\nu\) with \(\mu-\nu\notin\mathbb Z\) are
examples. Their antiderivatives are still D-finite, and the coefficients of
their power series are hypergeometric, so they are \({}_pF_q\) or \(G\)
functions with explicitly computable parameters. This stage computes those
parameters. Every identity it uses is derived in the source header of
`src/internal/BesselHyper.m` and was checked numerically before it was coded.
None of them comes from a table.

---

## 1. The mathematical idea

### Series of one and two Bessel functions

The defining series is

\[
J_\nu(w) = \frac{(w/2)^\nu}{\Gamma(\nu+1)}\;{}_0F_1\!\left(;\nu+1;-\tfrac{w^2}{4}\right),
\]

and \(I_\nu\) has \(+w^2/4\) in place of \(-w^2/4\). Multiplying two such
series and collecting powers of \(w\) gives an inner sum that
**Chu–Vandermonde** evaluates:

\[
\sum_{j=0}^{k}\binom{k}{j}(\mu+j+1)_{k-j}(\nu+k-j+1)_j = (\mu+\nu+k+1)_k ,
\]

so that

\[
J_\mu(w)J_\nu(w) = \frac{(w/2)^{\mu+\nu}}{\Gamma(\mu+1)\Gamma(\nu+1)}\;
{}_2F_3\!\left(\tfrac{\mu+\nu+1}{2},\tfrac{\mu+\nu+2}{2};\;\mu+1,\nu+1,\mu+\nu+1;\;-w^2\right).
\]

### Term-by-term integration

Let \(w=bx^p\). For each term, \(\frac{d}{dx}\bigl[x^{m+1}w^{\lambda+2k}\bigr]
=(m+1+p(\lambda+2k))\,x^mw^{\lambda+2k}\), and this holds on every branch of
\(x^p\). Set \(\alpha=(m+1+p\lambda)/(2p)\) and use
\(1/(\alpha+k)=(\alpha)_k/(\alpha\,(\alpha+1)_k)\). Then

\[
\int x^m w^\lambda\,{}_pF_q(\mathbf A;\mathbf B;\kappa w^2)\,dx
= \frac{x^{m+1}w^\lambda}{2p\,\alpha}\;
{}_{p+1}F_{q+1}(\mathbf A,\alpha;\ \mathbf B,\alpha+1;\ \kappa w^2).
\]

If \(\alpha=-j\) with \(j\in\{0,1,2,\dots\}\), the \(k=j\) term has exponent
zero. Its integral is a \(\log x\), and the rest of the series is re-indexed
into a shifted \({}_{p+2}F_{q+2}\).

### When the series route divides by zero: Mellin–Barnes

For non-integer \(\nu\), \(Y_\nu=(J_\nu\cos\nu\pi-J_{-\nu})/\sin\nu\pi\) and
\(K_\nu=\pi(I_{-\nu}-I_\nu)/(2\sin\nu\pi)\), and both expand bilinearly. At
integer or symbolic \(\nu\) these formulas divide by zero, or by a quantity
that may be zero. The stage then uses **Mellin–Barnes representations**.
Their Gamma factors are chosen so that the residue sum reproduces the power
series, and the behaviour at infinity fixes them uniquely. With \(t=w^2\),
two examples are

\[
K_\nu(w)=\tfrac12\,G^{2,0}_{0,2}\!\left(\tfrac{t}{4}\,\middle|\,\tfrac{\nu}{2},-\tfrac{\nu}{2}\right),
\qquad
J_\nu(w)^2+Y_\nu(w)^2=\frac{2\cos\nu\pi}{\pi^{5/2}}\,
G^{3,1}_{1,3}\!\left(t\,\middle|\,{\tfrac12 \atop \nu,0,-\nu}\right).
\]

To integrate a \(G\)-function, integrate under the contour:

\[
\int t^{\beta-1}\,G^{m,n}_{p,q}\!\left(t\,\middle|\,{\mathbf a\atop\mathbf b}\right)dt
= t^{\beta}\,G^{m,n+1}_{p+1,q+1}\!\left(t\,\middle|\,{1-\beta,\ \mathbf a\atop \mathbf b,\ -\beta}\right).
\]

The answer is not written as \(G(\kappa w^2)\), though. \(G(\kappa w^2)\) is even
in \(w\), while \(Y_\nu(w)\) and \(K_\nu(w)\) are not, so that form would equal
the Bessel antiderivative only for \(\operatorname{Re} w > 0\). The same
Mellin–Barnes integral with \((\kappa w^2)^{-s}\) read as
\((\sqrt\kappa\,w)^{-2s}\) is the four-argument
`MeijerG[{a, b}, Sqrt[kappa] w, 1/2]`, the generalized \(G\) whose argument
enters as \(z^{1/r}\) with \(r=\tfrac12\). Its residue series are powers of
\(w\) itself, so the answer continues the integrand's antiderivative to the
whole cut plane. Since \(\kappa\) is \(\tfrac14\) or \(1\), \(\sqrt\kappa\) is
rational: `Out[2]` reads `MeijerG[..., x/2, 1/2]`, which is
\(G(x^2/4)\) for \(\operatorname{Re} x > 0\).

### Integer order differences: recurrence and Wronskian

For \(J_0Y_1\), \(I_0K_1\) or \(Y_0Y_2\), the Mellin strip of the product is
empty. The stage uses the three-term recurrence and the Wronskian instead. Let
\(X=Z_{\nu+1}W_\nu\), \(Y=Z_\nu W_{\nu+1}\) and \(D=Z_\nu W_\nu\). Then

\[
s_Z X + s_W Y = \tfrac{2\nu}{w}D - D', \qquad s_Z X - s_W Y = \mathcal W[Z,W],
\]

where \(\mathcal W\) is \(2/(\pi w)\), \(-1/w\) or \(0\). So every such
product is a Laurent combination of the diagonal products \(D_\nu\),
\(D_{\nu+1}\) and \(D_\nu'\), and the \(D'\) terms integrate by parts. For
integer \(n\ge1\), \(\int D_n\,dx/x\) telescopes by

\[
\bigl(D_\nu + sD_{\nu+1}\bigr)' = \tfrac{2\nu}{w}D_\nu - \tfrac{2s(\nu+1)}{w}D_{\nu+1},
\]

with \(s=-1\) for \(I^2\) and \(K^2\) and \(s=+1\) otherwise. The telescoping
stops at \(\nu=0\), where the coefficient vanishes.

### References

1. G. N. Watson, *A Treatise on the Theory of Bessel Functions*, 2nd ed.,
   Cambridge, 1944. §5.41 (products of Bessel series), §3.54 (\(Y\), \(K\) by
   reflection).
2. Y. L. Luke, *The Special Functions and Their Approximations*, Vol. I,
   Academic Press, 1969. Chapter 5 (Meijer \(G\) and Mellin–Barnes
   integrals).
3. A. P. Prudnikov, Yu. A. Brychkov, O. I. Marichev, *Integrals and Series*,
   Vol. 3, Gordon & Breach, 1990. §8.2 (\(G\)-function calculus), §8.4
   (Bessel functions as \(G\)).
4. G. E. Andrews, R. Askey, R. Roy, *Special Functions*, Cambridge, 1999.
   §2.2 (Chu–Vandermonde).
5. NIST *Digital Library of Mathematical Functions*, §10.8 (series),
   §10.9 (Mellin–Barnes integrals), §16.17 (Meijer \(G\)).

---

## 2. Stage 0: the gate and the parser

The C wrapper `try_besselhyper` in `src/calculus/integrate.c` reuses the
Holonomic gate `hol_has_kernel`, so the integrand must contain a Bessel or
Airy head. It loads `src/internal/BesselHyper.m` lazily. If the file is
missing it reports `Integrate`BesselHypergeometric::nofile`. It then calls
`BesselHyper`Integrate[f, x]` with messages suppressed. As in Holonomic, an
atom (`$Failed`) or a leftover `Integrate`, `Return` or `Throw` counts as a
decline.

`BesselHyper`Integrate` integrates a sum term by term, and each term goes to
`BesselHyper`Term`. `Term` splits a product into a constant \(c\), a power
\(x^m\), and at most **two** Bessel factors. It reads a square
`BesselJ[ν, w]^2` as two factors. Any other factor that depends on \(x\)
throws `$Failed`. Both factors must have the same argument \(w\).
`BesselHyper`ArgForm` recovers \(w=bx^p\) by computing
\(p = x\,w'/w\), which must be free of \(x\) and non-zero, and then
\(b = w/x^p\), with `PowerExpand` as a fallback.

```mathematica
In[3]:= Integrate[BesselJ[0, x], x, Method -> "BesselHypergeometric"]
Out[3]= x HypergeometricPFQ[{1/2}, {1, 3/2}, -1/4 x^2]

In[4]:= Integrate[Sqrt[x] BesselJ[0, x], x, Method -> "BesselHypergeometric"]
Out[4]= 2/3 x^(3/2) HypergeometricPFQ[{3/4}, {1, 7/4}, -1/4 x^2]

In[5]:= Integrate[BesselJ[nu, x^2], x, Method -> "BesselHypergeometric"]
Out[5]= (2^(-2 - nu) x (x^2)^nu HypergeometricPFQ[{1/4 + 1/2 nu}, {1 + nu, 5/4 + 1/2 nu}, -1/4 x^4])/((1/4 + 1/2 nu) Gamma[1 + nu])
```

In `In[5]`, \(p=2\) and \(\alpha=(1+2\nu)/4\). That \(\alpha\) is the new
upper parameter \(\tfrac14+\tfrac\nu2\).

---

## 3. Stage 1: the dispatcher `BesselHyper`Int`

`BesselHyper`Int[c, m, fs, w, b, p, x]` applies these rules in order:

1. **Normalize** negative integer orders: \(J_{-n}=(-1)^nJ_n\),
   \(Y_{-n}=(-1)^nY_n\), \(I_{-n}=I_n\), \(K_{-n}=K_n\).
2. **Reflect** (D3) every \(Y\) or \(K\) of *numeric non-integer* order into
   \(J_{\pm\nu}\) or \(I_{\pm\nu}\) (`BesselHyper`Split`), and recurse. The
   answer is then a sum of \({}_pF_q\).
3. **One factor**: \(J\) and \(I\) go to the series route
   (`BesselHyper`IntSeries`), \(Y\) and \(K\) to the Mellin–Barnes route
   (`BesselHyper`IntMeijer`).
4. **Two factors**, sorted so that \(J\) or \(I\) comes before \(Y\) or \(K\):
    - a mixed ordinary/modified pair (\(J\,I\), \(J\,K\), \(Y\,I\)) declines,
      because the Chu–Vandermonde sum does not close;
    - \(J_\mu J_\nu\) or \(I_\mu I_\nu\): the \({}_2F_3\) series;
    - a diagonal \(D_n/x\) with integer \(n\ge1\): `BesselHyper`Telescope`;
    - \(K_\mu K_\nu\): one \(G^{4,0}_{2,4}\);
    - \(\mu-\nu\) a non-zero integer: `BesselHyper`Reduce` (D6);
    - \(\mu=\nu\): the \(G\) forms for \(I_\nu K_\nu\), \(J_\nu Y_\nu\), and
      \(Y_\nu^2\) (written as \((J_\nu^2+Y_\nu^2)-J_\nu^2\));
    - \(\mu-\nu\) not an integer: the \(G\) forms for \(I_\mu K_\nu\) and
      \(J_\mu Y_\nu\) (the latter minus \(\cot(\pi(\mu-\nu)/2)\,J_\mu J_\nu\)).
      A symbolic \(Y_\mu Y_\nu\) is reflected in one of its orders.
5. **Three or more factors** decline.

---

## 4. The series route

```mathematica
In[6]:= Integrate[BesselJ[0, x]^2, x, Method -> "BesselHypergeometric"]
Out[6]= x HypergeometricPFQ[{1/2, 1/2}, {1, 1, 3/2}, -x^2]

In[7]:= Integrate[BesselJ[nu, x]^2, x, Method -> "BesselHypergeometric"]
Out[7]= (2^(-1 - 2 nu) x^(1 + 2 nu) HypergeometricPFQ[{1/2 + nu, 1/2 + nu}, {1 + nu, 1 + 2 nu, 3/2 + nu}, -x^2])/((1/2 + nu) Gamma[1 + nu]^2)

In[8]:= Integrate[BesselJ[1/3, x] BesselJ[2/3, x], x, Method -> "BesselHypergeometric"]
Out[8]= (x^2 HypergeometricPFQ[{1, 3/2, 1}, {4/3, 5/3, 2, 2}, -x^2])/(4 Gamma[4/3] Gamma[5/3])

In[9]:= Integrate[BesselI[1/3, x] BesselI[5/4, x], x, Method -> "BesselHypergeometric"]
Out[9]= (3 2^(5/12) x^(31/12) HypergeometricPFQ[{31/24, 43/24, 31/24}, {4/3, 9/4, 31/12, 55/24}, x^2])/(31 Gamma[4/3] Gamma[9/4])
```

In `In[7]`, the Chu–Vandermonde parameters are
\(\{\nu+\tfrac12,\nu+1\}\) over \(\{\nu+1, 2\nu+1, \nu+1\}\). The factor
\(\nu+1\) cancels, leaving \(\{\nu+\tfrac12\}\) over \(\{\nu+1,2\nu+1\}\).
Integration then adds the pair \(\alpha=\nu+\tfrac12\) above and
\(\alpha+1\) below. In `In[9]`, \(I\) gives the argument \(+x^2\).

### 4.1 The logarithmic split

When \(\alpha\) is a non-positive integer, `IntSeries1` sums the head terms
\(k<j\) explicitly. The \(k=j\) term becomes \(c\,t_j\,x^{m+1}w^{\lambda+2j}\log
x\), and the tail becomes a shifted series with the extra parameters
\(\{1,1\}\) over \(\{j+2,2\}\):

```mathematica
In[10]:= Integrate[BesselJ[0, x]/x, x, Method -> "BesselHypergeometric"]
Out[10]= -1/8 x^2 HypergeometricPFQ[{1, 1}, {2, 2, 2}, -1/4 x^2] + Log[x]

In[11]:= Integrate[BesselJ[1, x]/x^2, x, Method -> "BesselHypergeometric"]
Out[11]= -1/32 x^2 HypergeometricPFQ[{1, 1}, {3, 2, 2}, -1/4 x^2] + 1/2 Log[x]
```

### 4.2 Reflection of non-integer \(Y\) and \(K\)

```mathematica
In[12]:= Integrate[BesselK[1/3, x], x, Method -> "BesselHypergeometric"]
Out[12]= (Sqrt[3] Pi x^(2/3) HypergeometricPFQ[{1/3}, {2/3, 4/3}, 1/4 x^2])/(2^(2/3) Gamma[2/3]) - (Sqrt[3] Pi x^(4/3) HypergeometricPFQ[{2/3}, {4/3, 5/3}, 1/4 x^2])/(4 2^(1/3) Gamma[4/3])

In[13]:= Integrate[BesselJ[1/3, x] BesselY[1/3, x], x, Method -> "BesselHypergeometric"]
Out[13]= -(2 x HypergeometricPFQ[{1/2, 1/2}, {2/3, 4/3, 3/2}, -x^2])/(Sqrt[3] Gamma[2/3] Gamma[4/3]) + (Sqrt[3] x^(5/3) HypergeometricPFQ[{5/6, 5/6}, {4/3, 5/3, 11/6}, -x^2])/(5 2^(2/3) Gamma[4/3]^2)
```

`In[13]` is \(\cot(\pi/3)\int J_{1/3}^2-\csc(\pi/3)\int J_{1/3}J_{-1/3}\).
Its second term is `Out[1]` scaled by \(\cot(\pi/3)=1/\sqrt3\).

---

## 5. The Meijer-G route

`BesselHyper`IntMeijer` applies the contour-integration formula of §1 with
\(\beta=(m+1)/(2p)\). Before building the result it calls
`BesselHyper`Degenerate`, which checks whether any
\(a_i-b_j\) (with \(a\) in the first \(n\) upper and \(b\) in the first \(m\)
lower parameters) is a positive integer. It checks both the original pair and
the pair with \(1-\beta\) prepended. If so, the \(G\) is not defined by its
contour, and the stage declines.

```mathematica
In[14]:= Integrate[BesselY[0, x], x, Method -> "BesselHypergeometric"]
Out[14]= 1/2 x MeijerG[{{1/2}, {-1/2}}, {{0, 0}, {-1/2, -1/2}}, 1/2 x, 1/2]

In[15]:= Integrate[BesselJ[0, x] BesselY[0, x], x, Method -> "BesselHypergeometric"]
Out[15]= -(x MeijerG[{{1/2}, {1/2}}, {{0, 0}, {-1/2, 0}}, x, 1/2])/(2 Sqrt[Pi])

In[16]:= Integrate[BesselK[0, x]^2, x, Method -> "BesselHypergeometric"]
Out[16]= 1/4 Sqrt[Pi] x MeijerG[{{1/2}, {1/2}}, {{0, 0, 0}, {-1/2}}, x, 1/2]

In[17]:= Integrate[x^2 BesselI[1/3, x] BesselK[0, x], x, Method -> "BesselHypergeometric"]
Out[17]= (x^3 MeijerG[{{-1/2, 0, 1/2}, {}}, {{1/6, 1/6}, {-3/2, -1/6, -1/6}}, x, 1/2])/(4 Sqrt[Pi])
```

A symbolic order of \(Y\) uses the \(J^2+Y^2\) representation, so the answer
has a \(\cos\nu\pi\) prefactor:

```mathematica
In[18]:= G1 = Integrate[BesselY[nu, x]^2, x, Method -> "BesselHypergeometric"]
Out[18]= -(2^(-1 - 2 nu) x^(1 + 2 nu) HypergeometricPFQ[{1/2 + nu, 1/2 + nu}, {1 + nu, 1 + 2 nu, 3/2 + nu}, -x^2])/((1/2 + nu) Gamma[1 + nu]^2) + (x Cos[nu Pi] MeijerG[{{1/2, 1/2}, {}}, {{0, -nu, nu}, {-1/2}}, x, 1/2])/Pi^(5/2)

In[19]:= PossibleZeroQ[D[G1, x] - BesselY[nu, x]^2]
Out[19]= True
```

---

## 6. Integer order differences and telescoping

`BesselHyper`Reduce` writes both factors in the basis
\(\{Z_{\nu_0}, Z_{\nu_0+1}\}\) (`BesselHyper`Basis`), where \(\nu_0\) is the
lower order. It eliminates the cross products \(X\) and \(Y\) with the two
identities of §1. Each remaining Laurent monomial is then integrated: \(D\)
and \(D_{\nu+1}\) recursively through `Int`, \(D'\) by parts, and a pure
power of \(x\) directly. The Wronskian term produces a \(\log x\):

```mathematica
In[20]:= G2 = Integrate[BesselJ[1, x] BesselY[2, x], x, Method -> "BesselHypergeometric"]
Out[20]= -1/2 BesselJ[1, x] BesselY[1, x] + 1/2 (-BesselJ[0, x] BesselY[0, x] - BesselJ[1, x] BesselY[1, x]) - Log[x]/Pi

In[21]:= Simplify[D[G2, x] - BesselJ[1, x] BesselY[2, x]]
Out[21]= 0

In[22]:= Integrate[BesselI[0, x] BesselK[1, x], x, Method -> "BesselHypergeometric"]
Out[22]= -1/2 BesselI[0, x] BesselK[0, x] + 1/2 Log[x]
```

`In[22]` follows from \(I_0'=I_1\), \(K_0'=-K_1\) and the Wronskian
\(I_1K_0+I_0K_1=1/x\). The answer is elementary in Bessel products, even
though the stage is named for hypergeometric output. The telescoping rule
covers the log-degenerate diagonal \(\int D_n\,dx/x\):

```mathematica
In[23]:= G3 = Integrate[BesselJ[3, x] BesselY[3, x]/x, x, Method -> "BesselHypergeometric"]
Out[23]= 1/6 (-BesselJ[0, x] BesselY[0, x] - 2 BesselJ[1, x] BesselY[1, x] - 2 BesselJ[2, x] BesselY[2, x] - BesselJ[3, x] BesselY[3, x])

In[24]:= Simplify[D[G3, x] - BesselJ[3, x] BesselY[3, x]/x]
Out[24]= 0

In[25]:= Integrate[BesselI[1, x] BesselK[1, x]/x, x, Method -> "BesselHypergeometric"]
Out[25]= 1/2 (-BesselI[0, x] BesselK[0, x] - BesselI[1, x] BesselK[1, x])
```

---

## 7. Graded examples and the decline boundary

### 7.1 A fractional power argument

When \(p\) is fractional, the argument of the \({}_pF_q\) is \(\kappa
b^2x^{2p}\):

```mathematica
In[26]:= G4 = Integrate[x^(1/3) BesselJ[1/3, 3 x^(2/3)], x, Method -> "BesselHypergeometric"]
Out[26]= (9 (3 x^(2/3))^(1/3) x^(4/3) HypergeometricPFQ[{7/6}, {4/3, 13/6}, -9/4 x^(4/3)])/(14 2^(1/3) Gamma[4/3])

In[27]:= PossibleZeroQ[D[G4, x] - x^(1/3) BesselJ[1/3, 3 x^(2/3)]]
Out[27]= True
```

The prefactor keeps the form \(w^\lambda=(3x^{2/3})^{1/3}\). It is never
`PowerExpand`ed, because the term-by-term identity of §1 holds on every branch
in exactly that form.

### 7.2 Declines

```mathematica
In[28]:= Integrate[BesselJ[0, x] BesselJ[0, 2 x], x, Method -> "BesselHypergeometric"]
Out[28]= Integrate[BesselJ[0, x] BesselJ[0, 2 x], x, Method -> "BesselHypergeometric"]

In[29]:= Integrate[BesselJ[0, x] BesselI[1, x], x, Method -> "BesselHypergeometric"]
Out[29]= Integrate[BesselI[1, x] BesselJ[0, x], x, Method -> "BesselHypergeometric"]

In[30]:= Integrate[BesselJ[0, x]^3, x, Method -> "BesselHypergeometric"]
Out[30]= Integrate[BesselJ[0, x]^3, x, Method -> "BesselHypergeometric"]

In[31]:= Integrate[BesselK[0, x]^2/x, x, Method -> "BesselHypergeometric"]
Out[31]= Integrate[BesselK[0, x]^2/x, x, Method -> "BesselHypergeometric"]
```

Each decline has a specific cause:

- **Different arguments.** \(J_0(x)J_0(2x)\) gives an Appell \(F_4\) double
  series, not a single \({}_pF_q\).
- **Mixed families.** For \(J\,I\), the Chu–Vandermonde inner sum does not
  close.
- **Three factors.** These are rejected in `Term`.
- **Log-degenerate Mellin–Barnes.** For \(K_0^2/x\), \(\beta=0\), so the
  prepended \(1-\beta=1\) collides with the lower parameter \(0\), and the
  telescoping rule needs \(n\ge1\). The same applies to a symbolic
  \(J_nY_{n+1}\).

!!! note "No certificate"
    Like Holonomic, this stage never proves that an antiderivative does not
    exist. A decline means only that the integrand is outside the stage's
    derived identities. Many of its answers are non-elementary, such as
    \(\int J_0\) and \(\int K_0\). The stage reports nothing about
    elementarity, and the Risch stages, which could, do not model Bessel
    kernels.

---

## 8. Interaction with neighbouring methods

- **Holonomic runs first (14c, before 14d).** So an antiderivative that
  closes in Bessel products is returned in that form. Pinned, this stage
  would return a hypergeometric form for the same integral:

```mathematica
In[32]:= Integrate[x BesselJ[0, x]^2, x, Method -> "BesselHypergeometric"]
Out[32]= 1/2 x^2 HypergeometricPFQ[{1/2}, {1, 2}, -x^2]

In[33]:= Integrate[x BesselJ[0, x]^2, x]
Out[33]= 1/2 x^2 BesselJ[0, x]^2 + 1/2 x^2 BesselJ[1, x]^2
```

- **The CRC table (14)** comes earlier still. It answers the textbook
  single-kernel cases, for example \(\int J_1 = -J_0\).
- **Struve and Lommel functions are not produced.** The stage does not
  rewrite a \({}_1F_2\) as Struve \(\mathbf H\). So \(\int xJ_1\,dx\) is
  returned as a \({}_1F_2\) (see the [Holonomic page](holonomic.md), §7).
- **Definite integrals** reach the stage through Newton–Leibniz:

```mathematica
In[34]:= Integrate[BesselJ[1/3, x]^2, {x, 0, 1}]
Out[34]= (27 Sqrt[3] Gamma[5/6] HypergeometricPFQ[{5/6, 5/6}, {4/3, 5/3, 11/6}, -1])/(20 Pi^(3/2))

In[35]:= Integrate[BesselK[0, x], {x, 0, 1}]
Out[35]= 1/2 MeijerG[{{1/2, 1/2}, {1}}, {{0}, {}}, 4]
```

  Newton–Leibniz rejects a boundary value that contains \(0^{(\text{symbolic})}\).
  A \(G\) antiderivative evaluated at \(0\) can produce a \(0\cdot\infty\)
  form, so without this guard a wrong value could be returned. `Limit` cannot
  yet take \(x^aG(\dots,cx^k)\) as \(x\to0\) for a symbolic \(a\). So
  `Integrate[x^a BesselK[0, x], {x, 0, 1}, Assumptions -> a > 0]` is
  currently returned unevaluated, even though the antiderivative exists.
- **Half-line definite integrals** of Bessel products are handled by
  [MeijerConvolution](meijer-convolution.md), which uses the same \(G\)
  representations.

---

## 9. Scope and how it fits the cascade

- **Pinning.** `Integrate[f, x, Method -> "BesselHypergeometric"]` runs only
  this stage. The name has no synonyms, and the stage is indefinite-only. Its
  stage label is **14d BesselHypergeometric**, immediately after
  14c Holonomic and before 15 LogByParts. Both run ahead of the
  08b/08c/16/17/17b/18 tail.
- **Budget.** The stage has no budget of its own and no resumption. Typical
  calls take about a millisecond. The construction is direct: no search, no
  linear system, and no verification step. The indefinite `TimeConstraint`
  (default 3 s) limits only DerivativeDivides.
- **Gate.** The integrand must contain a Bessel or Airy head (the shared C
  gate). Inside the package, every term must have the form
  \(c\,x^m\,Z_1(w)[Z_2(w)]\) with \(w=bx^p\).
- **Correctness.** Every identity is derived and was checked numerically when
  coded, so the answers are correct by construction. The test suite
  `tests/test_integrate_bessel_hyper.c` differentiates each answer and
  evaluates the difference at three numeric points. It also checks one
  definite value against `NIntegrate`.
- **Declines.**
    - three or more factors;
    - different arguments;
    - mixed ordinary and modified families;
    - degenerate Mellin–Barnes parameter sets;
    - Airy kernels, which pass the C gate but are rejected by `Term`.

  Half-integer pairs such as \(J_{-1/2}^2\) are elementary. The evaluator
  rewrites them before the stage runs.
- **Known limits.** There is no Struve or Lommel simplification of the output,
  and no Appell-function output for different arguments. For a definite
  integral from \(0\), the \(G\) answers depend on `Limit` at the endpoint.

---

Next: **[Roach's Meijer G method](roach.md)** · [All integration methods](index.md)

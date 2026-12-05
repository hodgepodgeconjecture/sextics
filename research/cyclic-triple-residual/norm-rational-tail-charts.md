# Rational tails reconnect to three missing genus-four points

Research checkpoint, 2026-12-01. This continues the
[finite-pole toric chart](norm-finite-pole-toric.md). Five exact charts
close the infinity end of its rational component, follow its other end
through further rational components, and return to three previously
omitted points of the [genus-four curve](norm-xy-exception-curve.md).
All 36 final residue forms extend through the new controlled charts.

The three returns are exactly the old points with lambda=infinity,
eta=0, and delta cubed equal to -54. They are not three additional
unrelated boundary gaps. Four points of the newest rational component,
one intervening infinity, five other points of the old genus-four
component, and the other previously recorded loci remain open.
There is no global residue/duality result, target Gysin computation,
or Lean HasCertificate proof here.

## 1. Conventions and exact checks

Use (X,x,y,a,b)=(X0,X1,Y0,Y1,Y2), k=5/7, r6=-1, and the fixed
original norm polynomial C and exchange coefficient beta. Throughout,
y=T and b=S. The auxiliary root V satisfies

\[
V^3=1+s^6+X_S^6,
\]

where X_S is the coefficient of S in X. At an exceptional center
V3=1; its derivative 3V2 is a unit.
These are local charts after the same etale root choice as in the
preceding calculations. On the dense open with nonzero monomial
coordinates, the original line and norm coefficients recover the
chart variables. Unit normal Jacobians then identify the indicated
strict transforms, rather than extraneous components of the divided
equations.

The script reads the protected instance and checks the coefficients
of u3-C, not an approximating polynomial. For a toric base hp=s3,
missing p factors are divided using s3=hp and the exact remainder
modulo that binomial is checked. The determinant-one row operations
specified below are performed before monomial division. All root,
component, Jacobian, canonical-volume, and exchange assertions are
exact over the rationals and the displayed root relations.

The final 36 numerators are unchanged from the
[generic-family checkpoint](norm-remaining-cancellations.md):

\[
H_{ay}c_0^2d^iU_0^jp_0^{10-i-2j},\qquad
H_{Xy}c_0d^iU_0^jp_0^{11-i-2j},
\]

for 0<=i<=5, 0<=j<=2, replacing each (0,0) corner by the negative
i=6,j=0 section. Here d in the numerator is the fixed Plucker
section; it is unrelated to local parameters named d below.
The previously established rank-36 residue block is unchanged.

## 2. Closing the first rational component at infinity

Call the earlier rational component R0, with parameter E_old and
tau_old=kr/(9V3*E_old). Take p=tau_old and use

\[
\begin{aligned}
X&=s^5ES+s^{10}GT,&
x&=s^{31}HS+(r+s^{39}Q)T,\\
a&=sS+s^9pT,&
u&=(V+s^{39}U)S^2+s^8MST+s^{13}NT^2.
\end{aligned}
\]

The seven incidence orders are 39,8,13,21,26,31,39. On s=0,

\[
E=\frac{kr}{9V^3},\quad M=\frac{k^2r^2}{27V^5},\quad
N=\frac{k^3r^4}{81V^8}-\frac{kr^2p}{V^2},\quad
G=\frac{3V^2N}{kr},
\]

\[
H=-\frac{kG^3}{6r^4},\quad
Q=\frac{N^3-krpG^3}{6r^5},\quad U=\frac{kEH}{3V^2}.
\]

The normal Jacobian vanishes precisely to order three at
p=k2*r2/(81*V6). Its exact nonzero factors are in the report. This
exceptional p is the crossing with the old genus-four curve already
treated in the preceding checkpoint. In particular, p=0 is smooth
and closes E_old=infinity. The other end p=infinity is E_old=0.

The canonical factor is s^-23. The exchange has exact critical
section s=S=0, kernel z3, and transverse Hessian -(kr)2; the
parametric Morse lemma gives an A2 surface times the p line.
The two families of final forms have remaining s orders at least
17 and 9. Thus this end and all other finite p except the previously
treated crossing are controlled.

## 3. Two successive toric bridges

First put rho=s3*tau_old and h=1/tau_old, so h*rho=s3. The chart is

\[
\begin{aligned}
X&=s^5ES+s^7\rho GT,&
x&=s^{22}\rho^3HS+(r+s^{27}\rho^4Q)T,\\
a&=sS+s^6\rho T,&
u&=(V+s^{30}\rho^3U)S^2+s^8MST+s^{10}\rho NT^2.
\end{aligned}
\]

The seven divisors have (s,rho) exponents
(30,3),(8,0),(10,1),(15,2),(20,2),(22,3),(27,4).
On s=h=0 the new rational component R1 has

\[
E=\frac{kr}{9V^3},\quad G=-3r,\quad H=Q=\frac{9k}{2r},\quad
U=\frac{k^3}{6V^5},\quad M=\frac{k^2r^2}{27V^5},\quad
N=-\frac{kr^2}{V^2}.
\]

Its normal Jacobian is 78732*k2*V6*r14, independent of rho. This
controls the R0--R1 crossing and all finite rho. At rho=infinity,
put D=s3*rho and h=1/rho. The new relation is hD=s3 and the chart is

\[
\begin{aligned}
X&=s^5ES+s^4DGT,&
x&=s^{13}D^3HS+(r+s^{15}D^4Q)T,\\
a&=sS+s^3DT,&
u&=(V+s^{21}D^3U)S^2+s^8MST+s^7DNT^2.
\end{aligned}
\]

If c_j is the coefficient of S^(6-j)T^j in u3-C, first replace
c4 by c4-s2*D*c3. This row operation has determinant one. The
divisor exponents become
(21,3),(8,0),(7,1),(9,2),(14,2),(13,3),(15,4).
The next rational component R2 is

\[
G=-3r,\quad N=-\frac{kr^2}{V^2},\quad
E=\frac{5D^2+3k^2r^4/V^3}{kr(4D+27r^2)},\quad
M=\frac{6D+krE}{3V^2},
\]

\[
H=-\frac{kG(D+G^2)}{6r^4},\quad Q=-\frac{kG^3}{6r^4},\quad
U=\frac{kEH}{3V^2}.
\]

The normal Jacobian is
2916*k2*V6*r12*(4D+27r2). Thus D=0 is the controlled R1--R2
toric crossing, and R1 now has both ends accounted for. R2 is
controlled at every finite D except D=-27r2/4. The numerator of
E is nonzero there, so this is an actual pole. D=infinity remains
unexamined.

## 4. The next finite pole gives a rational quartic

At D=-27r2/4 put n=s3*E and h=1/E. The relation is hn=s3. Keep
D as a unit and use

\[
\begin{aligned}
X&=s^2nS+s^4DGT,&
x&=s^{13}D^3HS+(r+s^{15}D^4Q)T,\\
a&=sS+s^3DT,&
u&=(V+s^{18}nD^3U)S^2+s^5nMST+s^7DNT^2.
\end{aligned}
\]

Again use c4-s2*D*c3. The divisors, displayed as (s,n,D) exponents,
are

\[
(18,1,3),(5,1,0),(7,0,1),(9,0,2),
(11,1,2),(13,0,3),(15,0,4).
\]

At s=h=n=0 the center is

\[
D=-\frac{27r^2}{4},\quad G=-3r,\quad
H=\frac{9k}{8r},\quad Q=\frac{9k}{2r},\quad
U=\frac{3k^2}{8rV^2},\quad M=\frac{kr}{3V^2},\quad N=-\frac{kr^2}{V^2}.
\]

The normal Jacobian is 11664*k2*V6*r12, a unit. On s=h=0 the
two remaining equations, after eliminating five coefficient variables,
are

\[
f=D(G^2+3rG+3rn+2nG)+rn^2(n+3G)=0,
\]

\[
g=2D(r+G)+rn^2-3rG^2=0.
\]

Eliminating D gives

\[
3G^4+6G^3n+9G^3r+5G^2n^2+9G^2nr+3Gn^2r-n^3r=0.
\]

Let P(t)=9t3+9t2+3t-1 and R(t)=3t2+6t+5. The new component R3
has the rational parametrization

\[
n=-\frac{rP(t)}{t^2R(t)},\qquad
G=-\frac{rP(t)}{tR(t)},\qquad
D=-\frac{r^2P(t)^2}{2t^3(2t+1)R(t)}.
\]

Substituting G=tn in the quartic gives n3*(n*t2*R+r*P).
Since gcd(P,t2*R)=1 and n=0 is not a component of the quartic,
this proves irreducibility as well as the rational parametrization.
The inverse is t=G/n on a dense open. At t=infinity this tends
to the displayed R2--R3 crossing. With t fixed, the determinant
of (f,g) in (D,n) is exactly

\[
\frac{r^4P(t)^3}{t^4R(t)^2}.
\]

The other five equations have normal determinant 972*V6*r10;
the two displayed equations differ from the divided equations by
the units -k/D and k. Thus the normalized parameter surface is
smooth for every finite t outside 0, -1/2, the two R roots, and
the three P roots. This includes ramification points of the map
to n: they are not further singularities. The exchange is A2,
and the final forms have remaining s orders at least 5 and 3.

## 5. Three attachments return to the old genus-four curve

At a P root, replace the preceding coefficients by

\[
D_{\rm old}=p^2d,\quad G_{\rm old}=pg,\quad n=p,
\]

\[
(H_{\rm old},Q_{\rm old},U_{\rm old})=p^3(H,Q,U),\qquad
N_{\rm old}=pN.
\]

Keep hp=s3. The full chart becomes

\[
\begin{aligned}
X&=s^2pS+s^4p^3dgT,&
x&=s^{13}p^9d^3HS+(r+s^{15}p^{11}d^4Q)T,\\
a&=sS+s^3p^2dT,&
u&=(V+s^{18}p^{10}d^3U)S^2+s^5pMST+s^7p^3dNT^2.
\end{aligned}
\]

Use c4-s2*p2*d*c3. The (s,p,d) divisor exponents are
(18,10,3),(5,1,0),(7,3,1),(9,5,2),(11,7,2),(13,9,3),(15,11,4).
At the crossing p=h=s=0,

\[
P(g)=0,\quad d=\frac{3g^2-1}{2},\quad M=\frac{kr}{3V^2},\quad
N=\frac{kr(g+3+1/d)}{3V^2},
\]

\[
H=-\frac{kg(d+3g+g^2)}{6r^4},\quad Q=-\frac{kg^3}{6r^4},\quad
U=\frac{kH}{3V^2}.
\]

Modulo P(g), the normal Jacobian is

\[
972k^2V^6r^{12}\frac{P'(g)}{d}
=\frac{145800V^6r^{12}(3g+1)^2}{49(3g^2-1)}.
\]

The exact coprimality check gcd(P,P'*(3g2-1))=1 proves this is a
unit at all three roots. Hence these are three etale A2 base models.

They are exactly the earlier missing genus-four points. On h nonzero,
the change back to the original zero chart is

\[
\tau_0=d/h^2,\quad E_0=h/d,\quad G_0=hg/d,\quad
H_0=hH/d^2,\quad Q_0=hQ/d^2,
\]

\[
U_0=h^2U/d^3,\quad M_0=hM/d,\quad N_0=hN/d.
\]

Here the subscripts refer to old local coefficient names, not the
global numerator section U0. Substituting p=s3/h checks every line
and norm coefficient exactly. On the old exceptional curve,

\[
\lambda=\frac{9d}{k^2r^2h^2},\quad
\eta=\frac{hM}{dV},\quad \nu=\frac{hN}{dV}.
\]

Thus h=0 gives lambda=infinity and eta=nu=0. The old auxiliary
coordinate delta=3lambda*eta2-2eta+3 tends to 3+3/d. The exact
resultant is

\[
\operatorname{Res}_g\bigl(P(g),(\delta-3)(3g^2-1)-6\bigr)
=-216(\delta^3+54).
\]

Both cubics are squarefree, so the three centers correspond
bijectively to the three old delta3=-54 points. This closes those
three old omissions, including their attachments to R3.

## 6. Canonical forms on all five charts

For hp=s3 write eta_A2=ds wedge dp/p. On the cover
h=A3,p=B3,s=AB, it pulls back to 3*dA wedge dB. The canonical
coefficients and remaining numerator orders are:

| Chart | Canonical coefficient, up to a unit | First 18 forms | Second 18 forms |
| --- | --- | --- | --- |
| R0 infinity | s^-23 | s order 17 | s order 9 |
| R0--R1 | s^-17*rho^-2 | (A,B) orders (11,17) | (6,9) |
| R1--R2 | s^-11*D^-2 | (5,11) | (3,6) |
| R2--R3 | -s^-11*D^-3, with D a unit | (5,5) | (3,3) |
| R3--old curve, three points | -s^-11*p^-6*d^-3, with d a unit | (5,14) | (3,9) |

These follow from the actual ambient coordinate determinants divided
by the products of the seven incidence divisors, followed by the
factor p converting ds wedge dp to eta_A2. The report records
every determinant and section valuation. Dividing by the normal
Jacobian is harmless precisely on the loci established above.

The canonical generator itself also extends. Every covered exchange
has tangent cubic

\[
z^3-3V_0S^2z+krABS,
\]

and its full remainder is divisible by A3*B3 with total degree at
least six. The script checks this before replacing coefficient
variables by their implicit holomorphic functions; such substitution
preserves the divisibility. The cubic surface has just the two A
and B coordinate singularities. Its ordinary vertex blowup has
discrepancy 4-1-3=0. At both singular charts the exact strict transform is

\[
Z^3-3V_0c^2Z+krdc+q^3d^3R=0.
\]

The critical section d=c=0 is exact, the kernel is Z3, and the
transverse Hessian is -(kr)2. The parametric Morse lemma and the
minimal A2 resolution give a crepant resolution of the cover.
The invariant volume descends through the same determinant-one
order-three quotient resolutions as in the preceding toric note.
Thus the positive coefficient bounds prove extension of the actual
forms, not merely absence of a coordinate pole before resolution.

## 7. Boundary accounting and remaining work

For each fixed r and V, the known attachments now have this shape.
An A2 crossing inserts rational curves on its minimal resolution;
the diagram suppresses those intervening curves.

```mermaid
graph TD
  C["Old genus-four curve"] ---|"finite nu pole"| R0["R0"]
  R0 --- R1["R1"]
  R1 --- R2["R2"]
  R2 --- R3["R3"]
  R3 ---|"three distinct crossings"| C
```

The components are distinct: their generic valuations of the
original coefficients (a_T,X_S,X_T) are respectively
(9,5,13), (9,5,10), (6,5,7), (3,5,4), and (3,2,4) for
C,R0,R1,R2,R3. The displayed attachment graph has three independent
cycles, before any unknown attachments are added. This is a statement
about the known local graph, not a global Hodge-number calculation.

R0 and R1 now have all their points controlled. R2 still has D=infinity
unexamined. R3 has four unexamined points: t=0, t=-1/2, and the two
roots of 3t2+6t+5. The old genus-four curve still has its four lambda=0
points at infinity and its fifth lambda=infinity point unexamined.
The infinity of the old affine-line component and the other families'
special points remain as previously recorded. No classification of
all norm singularities has been established.

Accordingly, these exact local extensions do not yet justify a
complete global residue sequence, a nonextension/vanishing result,
or the protected source's Gysin image. The Lean target is unsolved.

## Reproduction and credit

```sh
python research/cyclic-triple-residual/norm_rational_tail_charts.py
```

The [report](norm-rational-tail-charts.json) and
[independent replay hashes](norm-rational-tail-charts-replay.json)
record the checks. The script imports the unchanged polarization
helper and reads the original instance; the optional output is
created exclusively. No existing tracked file was changed.

The geometric argument uses classical Poincare residue and
adjunction formulas, the holomorphic Morse lemma with parameters,
minimal resolutions of rational double points, and elementary
cyclic quotient resolutions. These are the same inputs credited
in the preceding boundary notes; see also Looijenga's
[Rational surfaces and singularities](https://webspace.science.uu.nl/~looij101/delpezzo.pdf).
The new charts, rational parametrization, and exact return map were
developed with OpenAI Codex assistance for `hodgepodgeconjecture`.
These are symbolic checks and written geometry, not new Lean
theorems or protected verifier successes. No PR, discussion post,
human reply, or paid compute was used.

# Completing the displayed K3 boundary component

Research checkpoint, 2026-12-01, continuing
[the rank-54 local residue construction](norm-elliptic-k3-boundary.md).
The three previously missing points of its K3 parameter component are
now controlled for all 54 forms. One point introduces a rational
parameter component; its entire projective completion is also controlled.
The new 18 numerators additionally pass the twelve earlier special chart
types checked below. These results close this part of the boundary audit.

The complete global audit is still unfinished. In particular, the remote
coordinate-line loci met by these charts, older genus-four ends, other
previously listed boundaries, and possible undisplayed loci remain.
There is no global logarithmic-form theorem, nonextension theorem,
target Gysin calculation, or Lean certificate.

## 1. Fixed data and the parameter curve

Use the preceding notation (X,x,y,a,b)=(X0,X1,Y0,Y1,Y2), k=5/7,
r6=-1. In each chart y=T and b=S. Set V3 equal to the exact S6
coefficient of C restricted to the line, eliminating u0 by a unit
derivative 3V2. At the centers V3=1.

The old K3 chart, with parameters l0 and t0, has

\[
d_0=\frac{3r(t_0+3)}{3t_0+2},\qquad
e_0=-\frac{45r(t_0+3)^2}{k(3t_0+2)(3t_0^2+6t_0+5)},
\]

\[
X=l_0S+l_0^2d_0T,\quad
x=l_0^{11}e_0H_0S+(r+l_0^{12}e_0Q_0)T,\quad
a=l_0^5e_0t_0S+l_0^6e_0d_0T.
\]

The exceptional component is l0=0. Its previously missing points were
t0=-3,-2/3,infinity. The two quadratic-denominator roots were already
controlled by the ninth-root charts. At the two zeros of the elliptic
cubic coefficient, the total exceptional surface was already smooth.

The new script checks the original protected F at every step. All
divisions below are exact polynomial divisions. Normal Jacobians are
computed after eliminating u0. The inverse function theorem applies
because the displayed determinants are units. The coordinate changes
are birational on the indicated dense opens; uniqueness of the local
normal solution identifies their branches with the preceding chart.

## 2. The point t0=-3

Use l=l0 and h=d0, with E=e0/h2 and t=t0 as a normal variable:

\[
\begin{aligned}
X&=lS+l^2hT,\\
x&=l^{11}h^5HS+(r+l^{12}h^6Q)T,\\
a&=l^5h^2EtS+l^6h^3ET,\\
u&=VS^2+l^7hMST+l^8h^2NT^2.
\end{aligned}
\]

Divide the six remaining norm coefficients by l^(6+j)*h^j,
j=1,...,6. At l=h=0 the normal solution is

\[
(E,t,H,Q,M,N)=\left(\frac7{2r},-3,-\frac1{r^5},
-\frac7{12r^5},\frac2{V^2},\frac5{2V^2}\right),
\]

with determinant -24300*V4*r11/7. The ambient determinant is
-E*h19*l51, giving canonical coefficient

\[
-\frac{E}{3V^2h^2l^6}
\]

before the inverse unit normal Jacobian. Thus the parameter surface is
smooth at this end; no further exceptional parameter curve is necessary.

Keeping t as a normal variable matters. Substituting t=-3+h*J before
checking the full equations would force an unnecessary rescaling:
t+3 can also contain l6 terms. The unscaled t chart has a unit
Jacobian and avoids an artificial toric extension.

The exchange first uses weights (1,2,2) on (l,S,z), discrepancy -2.
In its l chart set S=l2*c and z=l2*Z. The remaining singular section
at h=c=Z=0 is resolved by the ordinary blowup in those three variables,
discrepancy -1. At the crossing its exceptional cubic is

\[
Z^3-3Vc^2Z+\frac{45}{14}=0.
\]

Its projective completion is smooth. The full, not just initial,
exchange polynomial is divisible by l6 and then h3 under these changes.
The other first-blowup charts are smooth on their finite covers because
the three roots of Z*(Z2-3V*c2) are distinct away from their common
point. This verifies the local resolution.

The h=0 curve away from l=0 approaches the coordinate-line locus
X=l*S, x=r*T, a=0, y=T, b=S. Its remote points are not covered by
this local calculation. Closing this endpoint does not classify that
entire locus.

## 3. The point t0=-2/3 and an added rational curve

Put h=1/d0, l=l0*d0, E=e0/d0, and retain t=t0 as a normal variable:

\[
\begin{aligned}
X&=hlS+hl^2T,\\
x&=h^6l^{11}HS+(r+h^6l^{12}Q)T,\\
a&=h^4l^5EtS+h^4l^6ET,\\
u&=VS^2+h^6l^7MST+h^6l^8NT^2.
\end{aligned}
\]

The six divisors are h6*l^(6+j), j=1,...,6. At the crossing:

\[
(E,t,H,Q,M,N)=\left(-21,-\frac23,-\frac1{r^5},
-\frac1{6r^5},\frac{16}{3V^2},\frac{20}{3V^2}\right).
\]

The normal determinant is 24300*V4*r10/7. The ambient determinant
E*h33*l51 gives canonical coefficient E/(3V2*h3*l6).

The old K3 parameter component is l=0. The new component is h=0,
with parameter l. At h=0 the divided equations and their normal
determinant are independent of l, so every finite l is controlled.
The exchange has the same two blowup weights and discrepancies as in
the preceding section; the last exceptional cubic is

\[
Z^3-3Vc^2Z+\frac57=0.
\]

At finite l nonzero it is enough to blow up (h,S,z) ordinarily.
Its tangent cone is z3-3V*S2*z+k*l6*h3, a smooth projective cubic.

The new component's infinity also closes. Write (L,Hbase) for the
preceding (l,h), and set p=1/L and epsilon=Hbase*L2. Then

\[
\begin{aligned}
X&=\epsilon pS+\epsilon T,\\
x&=\epsilon^6pHS+(r+\epsilon^6Q)T,\\
a&=\epsilon^4p^3EtS+\epsilon^4p^2ET,\\
u&=VS^2+\epsilon^6p^5MST+\epsilon^6p^4NT^2.
\end{aligned}
\]

The six exact divisors are epsilon6*p^(6-j). The center and normal
determinant are the same as above. The ambient determinant is
E*epsilon33*p15; the canonical coefficient is E/(3V2*epsilon3),
with no p pole. An ordinary (epsilon,S,z) blowup has discrepancy -1
and the same smooth exceptional cubic. All 54 forms are regular here.
This closes the rational component without adding another parameter
component. Remote points along p=0, which meet another coordinate-line
locus, are not included.

## 4. The point t0=infinity

Set h=1/t0, l=l0, E=e0*t0, and use t=d0 as a normal variable:

\[
\begin{aligned}
X&=lS+l^2tT,\\
x&=l^{11}HS+(r+l^{12}Q)T,\\
a&=l^5ES+l^6hEtT,\\
u&=VS^2+l^7MST+l^8NT^2.
\end{aligned}
\]

Divide by l^(6+j), j=1,...,6. At l=h=0:

\[
(E,t,H,Q,M,N)=\left(-7r,r,-\frac16,-\frac r6,
\frac r{3V^2},0\right).
\]

The determinant is 24300*V4*r15/7, and the canonical coefficient is
-E*t/(3V2*l6). The root with t=r is selected by the exact limit of
the old rational parameterization. Other roots of the initial system
are not being classified by this assertion.

A single weight-(1,2,2) blowup suffices. Its exceptional cubic is
Z3-3V*c2*Z+k*r3, again smooth. No additional parameter component is
introduced.

## 5. All 54 form orders

The first two families below are the preceding repaired 18+18
numerators. The third consists of aP*eP3*bP^i*U2^j*p0^(10-i-2j),
0<=i<=5, 0<=j<=2. Each has degree 14 in the line bundle L.
All orders include the actual canonical coefficient and the indicated
exchange discrepancies. A negative one means a simple logarithmic pole.

| Chart | Variables | First old family | Second old family | New K3 family |
|---|---|---:|---:|---:|
| t0=-3 | l,h | (18,8) | (8,3) | (-1,0) |
| t0=-2/3 | l,h | (18,14) | (8,7) | (-1,0) |
| t0=infinity | l | 18 | 8 | -1 |
| Added component infinity | epsilon | 14 | 7 | 0 |

Thus the old forms stay regular and the new forms acquire no pole
beyond the intended K3 divisor. The local rank remains 54; this
checkpoint enlarges the audited domain, not the rank.

The earlier quotient argument also applies to these logarithmic forms.
On a smooth cover with polar divisor x1=0, a monomial logarithmic
top form has character exponent vector (a1,a2+1,a3+1), with ai>=0.
Invariance puts that vector in the quotient character lattice. Its
pairing with a positive-cone ray is a nonnegative integer. A zero
pairing can occur only on the existing x1 ray when a1=0; every new
ray has positive pairing. Consequently quotient resolution introduces
no other polar divisor. Finite stabilizers are abelian in these
weighted charts and preserve the indicated divisor.

## 6. Audit of the new forms on the earlier special charts

The separate script recalculates the new 18 numerators on the exact
previously saved line/norm charts. It records hashes of those reports.
These are coefficient orders before any additional exchange discrepancy:

| Earlier chart | Variables | New-family lower bound |
|---|---|---:|
| R0 infinity | s | 12 |
| R0--R1 | A,B | (9,12) |
| R1--R2 | A,B | (6,9) |
| R2--R3 | A,B | (3,6) |
| Three genus-four return points | A,B | (3,15) |
| First finite genus-four pole | A,B | (12,15) |
| R3 at -1/2 | A,B | (7,3) |
| R2 infinity and the extra branch | A,B | (10,6) |
| R3 at 0 | l | 3 |
| Two R3 quadratic ends | A,B | (3,1) |
| X1,Y0 zero and controlled finite genus-four points | s,tau | (15,3) |
| Genus-34 zero points | s,t | (9,7) |

The crepant A2 charts preserve these bounds. The cubic-cover elliptic
cone discrepancies of -1 are absorbed by the displayed vanishing.
In the ninth-root chart, the two discrepancies -2 give orders (2,-1)
in its successive q,f coordinates. The f pole is exactly the intended
K3 residue; the quotient argument above adds no further pole.

This audit inherits every exclusion of its input charts. It does not
turn an earlier generic or finite-parameter calculation into a global
resolution. Combined with the preceding eleven generic-chart checks,
it places the new forms on the same controlled local regions as the
old 36, including the entire K3 parameter component and its new tail.

## 7. Evidence, attribution, and remaining work

Sources and reports:

- [K3 endpoint calculation](norm_k3_parameter_ends.py) and
  [its exact output](norm-k3-parameter-ends.json).
- [Earlier special-chart numerator audit](norm_k3_special_poles.py) and
  [its exact output](norm-k3-special-poles.json).
- [Independent replay hashes](norm-k3-special-replay.json).

The calculations were developed with AI assistance. They use the
preceding branch's exact incidence and residue construction, classical
Poincare residue/adjunction, weighted-blowup discrepancy calculations,
and the elementary quotient-character argument written above. The
elliptic K3 identification and its mathematical references remain in
[the preceding note](norm-elliptic-k3-boundary.md); no new attribution
claim is made for those classical results. The symbolic checks are
exact CAS checks, not Lean kernel checks.

Next work remains concrete:

- The rational-elliptic tails' q=infinity points and the extra G=0
  branch's other attachment.
- Four old genus-four lambda=0 points at infinity, its fifth
  lambda=infinity point, and the affine-line infinity.
- The remote coordinate-line loci exposed here, other previously
  listed special loci, and a classification of possible undisplayed
  norm-line singularities.
- Only after the global boundary audit: assemble the global residue
  and duality map, calculate the target Gysin contribution, and construct
  the exact HasCertificate proof in Lean.

All previously tracked files and the fixed (F,q,A) are unchanged. No
PR, discussion post, human-comment reply, paid computation, or target
verifier run is part of this checkpoint.

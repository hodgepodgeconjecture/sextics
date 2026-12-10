# Closing the rational chain and finding a K3 residue block

Research checkpoint, 2026-12-01. This continues the
[rational-tail charts](norm-rational-tail-charts.md). All remaining
points of R2 and R3 are now controlled for the preceding 36 forms.
The resolutions expose rational elliptic surfaces and a new elliptic
K3 surface. Eighteen additional global canonical numerators prescribe
the K3 residues, enlarging the checked **local** residue block to rank
54. The new forms pass the eleven previously audited generic charts.

This does not finish the global pole audit. The new components have
unexamined ends, earlier families still have outstanding points, and
the new 18 forms require their own remaining special-point audit.
No global nonextension, target Gysin result, or Lean certificate follows.

## 1. Fixed data and notation

Keep (X,x,y,a,b)=(X0,X1,Y0,Y1,Y2), k=5/7, r6=-1 and V3=1 at an
exceptional center. The original norm equation is u3=C on a line;
the exchange is z3-3uz+beta=0. The scripts read and check the protected
instance and never replace its (F,q,A).

The preceding R3 component has

\[
P(t)=9t^3+9t^2+3t-1,\qquad R(t)=3t^2+6t+5,
\]

\[
n=-\frac{rP}{t^2R},\quad G=-\frac{rP}{tR},\quad
D=-\frac{r^2P^2}{2t^3(2t+1)R}.
\]

Its points t=infinity and the three P roots were already controlled.
The outstanding points were 0, -1/2, and the two R roots. R2 still
had D=infinity outstanding. The results below address all five.

As before, auxiliary roots are etale choices with nonzero derivative.
After those choices the monomial coordinate changes are birational
on their dense opens, or explicit cyclic covers of such opens. Unit
normal Jacobians identify the indicated incidence branches. They do
not classify all singularities of the whole norm-line scheme.

## 2. Cyclic covers at t=-1/2 and D=infinity

At R3(t=-1/2), n tends to 2r, G to -r, and D has a simple pole.
The relevant normalized toric base has

\[
1/D=A^3,\quad s=A^2B,\quad v=AB^2,\quad q=B^3=s^3D^2.
\]

It is the quotient by (A,B) -> (omega*A,omega*B), a 1/3(1,1)
surface. The extra monomial v completes the normalization of
(1/D)^2*q=s3. This base is not the A2 model of the earlier charts.

The first cover chart, with y=T,b=S, is

\[
\begin{aligned}
X&=A^4B^2nS+A^5B^4GT,&
x&=A^{14}B^{13}HS+(r+A^{18}B^{15}Q)T,\\
a&=A^2BS+A^3B^3T,&
u&=(V+A^{24}B^{18}nU)S^2+A^{10}B^5nMST+A^{11}B^7NT^2.
\end{aligned}
\]

On A=0 its normal solution is

\[
n=2r,\ G=-r,\ H=\frac{k}{6r^3},\
Q=\frac{kr^4-B^3}{6r^5},\ U=\frac{k^2}{18r^3V^2},\
M=\frac{kr}{V^2},\ N=\frac{5kr^2}{3V^2}.
\]

The normal Jacobian is -388800*V6*r14/49, independent of B.
The canonical coefficient on the smooth cover is
3*n2/(A12*B11), times the unit normal-Jacobian inverse.

At R2(D=infinity), replace the first X coefficient by A7*B5*E,
and the first two norm coefficients by V+A27*B21*U and A13*B8*M.
The other line/norm coefficients stay as displayed. There are two
normal branches, G=-3r and G=0, with

\[
E=-\frac5{2k(G+r)},\quad H=-\frac{kG}{6r^4},\quad
N=\frac{krG}{3V^2},\quad Q=-\frac{B^3+krG^3}{6r^5},
\]

\[
M=\frac{6+krE}{3V^2},\qquad U=\frac{kEH}{3V^2}.
\]

Their normal Jacobians are 291600*V6*r12/49 and
145800*V6*r12/49. The first branch closes the old R2 endpoint.
The second is an additional locally controlled branch; its other
attachment has not been identified. Both have canonical coefficient
3/(A12*B11). All three branches are smooth on the cover for finite B.

The exact division uses c4-A*B2*c3 in place of c4, where c_j is the
S^(6-j)T^j incidence coefficient. The reports give all seven divisors
and ambient determinants. Every original coordinate is invariant
under the stated cubic action.

## 3. Resolving these exchange spaces

For finite B nonzero, the transverse cubic cone is

\[
z^3-3VS^2z+krB A^2S+krB^3A^3=0.
\]

Its projective cubic is singular only if 729*B6*V3=4*k2*r2.
At its singular point S=-3B2/2, z=-kr/(9VB), the derivative with
respect to B is 3krB2/2, a unit. Consequently the total exceptional
surface is smooth even at these nodal fibers. Blowing up the cone
vertex along the B line resolves the local threefold there; its
canonical discrepancy is -1.

At A=B=0 use weights (2,2,3,3) on (A,B,S,z), of weighted degree
nine. The first discrepancy is zero. The exceptional surface has
only its A and B coordinate singularities, apart from the finite
quotient charts intrinsic to the weighted blowup. In the A chart,
the exact critical section is d=c=0 with kernel Z3 and Hessian
-(kr)2: an A2 family. In the B chart, the cubic is

\[
Z^3-3Vc^2Z+krd^2c+krq^3d^3,
\]

with higher terms of ordinary (d,c,Z) degree at least four. At q=0
its projective cubic is smooth. The ordinary cone blowup has
discrepancy -1 and resolves this chart near q=0.

The old 36 numerators, after the actual cover canonical coefficient
is included, have minimum (A,B) orders (8,5) and (7,3). Their A
vanishing absorbs the extra -1 discrepancy. All these forms extend
through the crossings and every finite q of the new components.
The new q=infinity ends are not included in this assertion.

For completeness, descent here does not need the old determinant-one
restriction. At a finite abelian quotient of a smooth threefold,
diagonalize the stabilizer. An invariant monomial top form has an
exponent vector m=(a1+1,a2+1,a3+1) in the quotient character lattice,
with every ai nonnegative. On every nonzero ray v in the positive
quotient cone, <m,v> is a positive integer. Its differential order
<m,v>-1 is nonnegative. Thus every such form extends to a toric
resolution. Applying this to the invariant local power series handles
the finite quotient charts after the equivariant resolutions above.

## 4. The first new elliptic surfaces are rational

On the cone exceptional curve the cubic deck action sends
(B,S,z) to (omega*B,omega2*S,omega2*z). In invariant coordinates
q=B3, u=B*S, w=B*z, the quotient cubic is

\[
w^3-3Vu^2w+Kqu+Kq^2=0,\qquad K=kr.
\]

Putting Y=6Vwu-Kq gives

\[
Y^2=12Vw^4+12VKq^2w+K^2q^2.
\]

The script checks an explicit birational quartic-to-Weierstrass map.
The resulting minimal equation is

\[
y^2=x^3-3VK^2q^2x+27K^2q^4,
\]

with discriminant 432*K4*q6*(4K2-729q2). Its fibers are I0* at
zero, IV at infinity, and I1 at each of +/-2K/27. The minimal Hodge
line has degree one, so the smooth minimal surface is rational and
has pg=0. This classifies the exceptional surface; it does not
resolve the surrounding threefold at q=infinity.

## 5. Eliminating an artificial pole at R3(t=0)

Set l=s_old/t_old, t=t_old, E=t2*n_old, and d=t3*D_old. Since
G_old=t*n_old, use

\[
X=l^2ES+l^4dET,\quad x=l^{13}HS+(r+l^{15}Q)T,\quad
a=ltS+l^3dT.
\]

Let C_j be the coefficients of C on this exact line. Eliminate the
first two norm equations by setting u0=V with V3=C0 and
u1=C1/(3V2); put u2=l7*N. This uses determinant 9V4, a unit.
The five remaining incidence orders are 7,9,11,13,15. At l=t=0,

\[
E=r/5,\quad d=-r^2/10,\quad H=r^5/2100000,\quad
Q=-r^7/10500000,\quad N=-r^4/(1050V^2).
\]

The normal Jacobian is 27*V2*r21/61250. This is a smooth parameter
chart at the missing point, with canonical coefficient
-dE/(9V4*l11), times a unit. It adds no new parameter component.

The exchange tangent cubic is
z3-3VS2z+kr*l*t*S+kr*d*l3. Its ordinary vertex blowup is crepant,
and its only singular exceptional point is an exact A2 family.
The old forms have remaining l orders 5 and 3. This closes t=0.

Eliminating u1 before rescaling matters: retaining an unnecessarily
scaled u1 variable would make pure X0^6 terms appear as an artificial
pole. For efficient replay, the script multiplies the exchange by the
unit V2 before differentiating its blowup chart. This replaces a slow
rational-Hessian expansion by the same exact local calculation.

## 6. The last two R3 points use ninth-root covers

At each root of R(t), take

\[
l=A^2B,\quad \epsilon=A B^5,\quad
l^5/\epsilon=A^9,\quad \epsilon^2/l=B^9.
\]

The deck action is (A,B)->(omega*A,omega7*B), of order nine. A
single-binomial chart alone would miss the second integral monomial.
With y=T,b=S the full invariant coordinates are

\[
\begin{aligned}
X&=A^2BS+A^4B^2dT,&
x&=A^{13}B^{11}HS+(r+A^{15}B^{12}Q)T,\\
a&=AB^5tS+A^3B^6dT,&
u&=VS^2+A^5B^7MST+A^7B^8NT^2,
\end{aligned}
\]

where V3 is the exact C0 coefficient. The six remaining incidence
divisors have (A,B) exponents (5,7),(7,8),(9,9),(11,10),(13,11),(15,12).
At the crossings R(t)=0,

\[
d=-3r(t+1),\quad M=\frac{kt}{3V^2},\quad
N=\frac{k(d(1+2t)+rt)}{3V^2},
\]

\[
H=-\frac{kd^3(t+3)}{6r^4},\qquad Q=-\frac{kd^4}{6r^4}.
\]

The normal Jacobian modulo R is the unit 583200*V4*r14/49.
The canonical cover coefficient is -3d/(A11*B6*V2), times a unit.
The old forms have minimum coefficient orders (5,20) and (3,10).

The old R3 coordinate relation is r*B9*P(t)+R(t)=0; its old n,G,D
are 1/(B9*t2), 1/(B9*t), d/(B9*t3). This identifies both crossings
with the stated missing points, rather than just an unrelated
solution of initial equations.

Blow up with weights (1,1,3,3). The discrepancy is -2. The tangent
surface has only the A and B coordinate singularities. In the B
chart the singularity is an exact A2 family. In the A chart a second
blowup of weights (1,2,2) has discrepancy -2 and exceptional equation

\[
Z^3-3Vc^2Z+kd(r+q^9d^2)f^6=0.
\]

The coefficient is a unit near q=0, and this curve is smooth on its
finite quotient charts. The full higher terms have strictly greater
secondary weight. The form orders remaining after these two steps
are at least (23,11) on the first exceptional component and (18,8)
on the second, respectively for the two old families. The same
invariant-differential argument handles finite quotient descent.
This closes both R roots. All points of R0,R1,R2,R3 are now accounted
for, for these old 36 forms.

## 7. The adjacent rational curve carries an elliptic K3

On the new component use t as coordinate and

\[
d=\frac{3r(t+3)}{3t+2},\qquad
e=-\frac{45r(t+3)^2}{k(3t+2)R(t)}.
\]

Its ordinary birational chart is

\[
X=lS+l^2dT,\quad x=l^{11}eHS+(r+l^{12}eQ)T,\quad
a=l^5etS+l^6edT,\quad u=VS^2+l^7MST+l^8NT^2,
\]

with V3=C0. The other coefficients are explicitly listed in the
report. The normal Jacobian is

\[
J=\frac{1116026100V^4r^{17}(t+3)^9}{(3t+2)^6R(t)^2}.
\]

Every finite t outside -3,-2/3 and the already treated R roots is
therefore a smooth parameter point. The canonical coefficient is
d*e3/(3V2*l6*J). The weighted (1,2,2) exchange blowup has degree
six and exceptional cubic

\[
Z^3-3VC^2Z+c(t)=0,
\]

\[
c(t)=k d(d^2+re)
=\frac{405r^3(t+3)^3(t^2-5t-3)}{7(3t+2)^3R(t)}.
\]

**The d3 term is essential.** The original beta contains X0^3,
whose T3 coefficient contributes k*d3 at exactly this weight.
Keeping only kr*e*d would give the wrong elliptic model and fibers.
The full-polynomial replay detects and retains this term.

The birational map x=3Vc/Z, y=9V2*c*C/Z gives y2=x3+27c2.
Rescale by ((3t+2)R/(t+3)) in weights two and three. The global
minimal Weierstrass equation is

\[
\boxed{y^2=x^3-\frac{4428675}{49}(t^2-5t-3)^2(3t^2+6t+5)^4.}
\]

There are two IV fibers at the roots of t2-5t-3 and two IV* fibers
at the roots of R. The fibers at -3,-2/3,infinity are smooth. The
minimal Hodge line is O(2), so chi(O)=2 and pg=1; the smooth minimal
surface is an elliptic K3. The simple zeros of c do not produce
uncontrolled threefold singularities: although their plane cubics
are three concurrent lines, the derivative in t is a unit at their
common point, so the total exceptional surface is smooth there.

The old 36 forms have l orders 20 and 10 before the exchange blowup,
and orders 18 and 8 after its discrepancy -2. They are regular on
this controlled locus. The new component's points -3,-2/3,infinity
still need charts for the surrounding threefold, despite the smooth
fibers of its intrinsic minimal elliptic surface.

Any lift through the norm/exchange correspondence has original-sextic
limit [0:r:0:1:0:0]: the base line and weighted exchange coordinates
give X0,Y1,Y2,w tending to zero, X1 to r, and Y0 to one. Consequently
pg=1 by itself is not a nonzero Gysin result for the target.

## 8. Eighteen global numerators for the K3 residues

Write the following global Plucker sections of L=det(U*):

\[
a_P=p_{X_0,Y_0},\quad e_P=p_{X_0,Y_2},\quad
b_P=p_{X_1,Y_2},\quad p_0=p_{Y_0,Y_2}.
\]

Let U2 be the previously defined quadratic contraction, a section
of L2. On the new chart, a_P=l, e_P=-l2*d, b_P=-r+O(l12),
p0=-1, and U2=V. For 0<=i<=5, 0<=j<=2 use

\[
\boxed{a_P e_P^3 b_P^i U_2^j p_0^{10-i-2j}.}
\]

All eighteen are genuine global L14 sections; the smallest padding
exponent is one. Their leading terms are -l7*d3*r^i*V^j. The norm
canonical factor is l^-6 and the exchange blowup adds l^-2, so this
is exactly a logarithmic residue order.

On the exceptional cubic, dC/F_Z=-(1/2)dx/y. Including the global
Weierstrass rescaling gives the exact residue, up to the common
orientation sign,

\[
-\frac{49}{16200V^6r^{10}}\,r^iV^j\,
dt\wedge\frac{dx_{\min}}{y_{\min}}.
\]

The differential is the nonzero holomorphic two-form of the minimal
K3 surface. The six distinct r roots and three distinct V roots give
two Vandermonde factors, hence rank eighteen over C. A separate
evaluation modulo thirteen gives determinant one for the bare
18-by-18 evaluation matrix.

On the old pg=2 exceptional surfaces, the new numerators have orders
21+25i+10j, against canonical pole order seventeen, and hence no
residue there. The old 36 forms have no residue on the new K3
surfaces. Therefore the enlarged local matrix is block diagonal
and has rank 36+18=54.

The new forms also pass all eleven previously audited generic charts;
their minimum remaining orders, in the report's order, are
7,10,4,23,18,5,20,3,4,9,17. This uses the earlier exact normalized
charts and canonical factors, with freshly computed numerator
valuations. It retains all their special-point exclusions. The
smooth rank-seven family is regular without a pole correction.

These facts do not assert that all 54 rational forms are globally
logarithmic with only the stated residues. The remaining special
points must still be audited for the new forms before a global
residue/duality argument is justified.

## 9. Remaining work and reproduction

The newly controlled R0,R1,R2,R3 chain is complete for the old 36
forms. Outstanding loci now include the q=infinity ends of the new
rational-elliptic branches, the extra G=0 branch's other attachment,
and -3,-2/3,infinity on the K3-bearing parameter component. The old
genus-four curve's five remaining projective points, the old
affine-line infinity, other families' special points, and possible
singular lines outside the displayed families remain as before.

```sh
python research/cyclic-triple-residual/norm_elliptic_tail_covers.py
python research/cyclic-triple-residual/norm_remaining_r3_ends.py
python research/cyclic-triple-residual/norm_k3_residue_block.py
```

The [elliptic-cover report](norm-elliptic-tail-covers.json),
[remaining-endpoint report](norm-remaining-r3-ends.json),
[K3-residue report](norm-k3-residue-block.json), and
[replay hashes](norm-elliptic-k3-replay.json) record the exact checks.
All previous tracked files remain unchanged. No protected target
verification, PR, discussion comment, human reply, or paid compute
was performed.

The argument uses classical adjunction and Poincare residue,
weighted blowups, the parametric holomorphic Morse lemma, finite
quotient linearization, and the toric description of invariant top
forms. The elliptic-surface interpretation uses Rick Miranda's
[The Moduli of Weierstrass Fibrations over P1](https://www.math.colostate.edu/~miranda/preprints/weierstrassfibrations.pdf),
especially Proposition 2.3, Corollary 2.4 and Table 6.1. Rational
double-point resolutions are also described in Eduard Looijenga's
[Rational surfaces and singularities](https://webspace.science.uu.nl/~looij101/delpezzo.pdf).
The new charts, explicit elliptic models, residue numerators and
checks were developed with OpenAI Codex assistance for
`hodgepodgeconjecture`, building on the prior project work linked
above. These are exact symbolic calculations and written geometric
arguments, not new Lean proofs. The protected target remains open
in this work.

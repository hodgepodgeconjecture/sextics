# Completing the displayed genus-four parameter curve

Research checkpoint, 2026-12-01, following
[the K3 endpoint audit](norm-k3-special-boundary.md). The four remaining
points over lambda=0 and the fifth point over lambda=infinity now have
exact local charts. All 54 forms are regular on their exchange
resolutions. Together with the earlier finite, toric, and return charts,
this controls every point of the displayed genus-four parameter curve.

The last infinity point introduces a rational parameter component.
That component's other end is controlled too, but its resolution exposes
a second rational component, presently controlled only at finite
parameter. Its infinity and the separate old affine-line infinity remain
open. This is further local progress, not a global pole theorem, a
nonextension theorem, a target Gysin result, or a Lean certificate.

## 1. Protected data and the previous curve

The polynomial, q=1, and A=X0^3*Y0^3 are unchanged. Write
(X,x,y,a,b)=(X0,X1,Y0,Y1,Y2), k=5/7, and r6=-1. In every new
line chart y=T,b=S. The three choices of V at an exceptional center
satisfy V3=1 and are units.

The [earlier affine normalization](norm-xy-exception-curve.md) has
dimensionless coordinates eta,nu,lambda and

\[
\gamma=\nu+\eta^2-3\eta-\lambda\eta^3,\qquad
\delta=3\lambda\eta^2-2\eta+3.
\]

In terms of the old zero chart,

\[
\tau=\frac{k^2r^2\lambda}{9},\quad
E_{old}=\frac{3\eta}{kr},\quad
G_{old}=\frac{3\gamma}{kr},\quad
M_{old}=V\eta,\quad N_{old}=V\nu.
\]

Its smooth projective genus-four curve had nine points omitted from
that affine chart: four lambda=0 points, the finite pole at lambda=1/9,
three return points over lambda=infinity, and one last infinity point.
The finite pole and three return points were already controlled. This
checkpoint addresses the remaining five. The additional affine-line
component is distinct and is not silently included in that conclusion.

## 2. Four points over lambda=0

At the four projective points let c=delta/eta. It satisfies the
separable quartic

\[
P(c)=c^4+c^3-2c^2+2c-1=0,
\qquad \operatorname{disc}(P)=-475.
\]

The limits are lambda*eta=(c+2)/3 and
nu/eta2=(c2+c-1)/(3c). In particular c and c+2 are units at
all four roots. Rescale the old normal coefficients by

```
E=tau*E_old, G=tau2*G_old, H=tau5*H_old,
Q=tau6*Q_old, U=tau6*U_old,
M=tau*M_old, N=tau2*N_old.
```

The resulting chart is

\[
\begin{aligned}
X&=s^5ES+s^{13}GT,\\
x&=s^{40}HS+(r+s^{48}Q)T,\\
a&=sS+s^9\tau T,\\
u&=(V+s^{48}U)S^2+s^8MST+s^{16}NT^2,
\end{aligned}
\]

with V3=1+s6+s30*E6. The seven exact norm-equation divisors are
s^(48,8,16,24,32,40,48). At s=tau=0 the first four normal
coefficients are

\[
\begin{aligned}
E&=\frac{kr(c+2)}9,&
M&=\frac{Vk^2r^2(c+2)}{27},\\
N&=\frac{Vk^4r^4(c+2)^2(c^2+c-1)}{2187c},&
G&=\frac{k^3r^3(c+2)^2(2c-1)}{729c}.
\end{aligned}
\]

The others are H=(3MN2-krG3)/(6r5), Q=N3/(6r5), and
U=kEH/(3V2). Substitution into all seven divided original equations
gives zero modulo P(c), V3-1. The numerator of the normal Jacobian,
after reduction by those equations, is

\[
-39062500r^{20}(17c^3+25c^2-99c-152).
\]

Its gcd with P is one, and the Jacobian denominator is also coprime
to P. Thus all four points have unit normal Jacobian. No extra
parameter component is required. This assertion selects these four
nonzero centers; it does not assert smoothness at the zero solution
of the rescaled initial system.

The ambient volume is s187; the seven divisors sum to 216, giving
canonical coefficient s^-29 times a unit. The exchange has exact
critical section s=S=0, kernel z3, and transverse Hessian determinant
-(kr)2. The parametric holomorphic Morse lemma identifies an A2 family,
whose crepant resolution preserves all form orders. The two old
families and new K3 family have lower bounds 14,9,15 respectively.

## 3. The final point over lambda=infinity

The remaining projective point has delta unbounded and eta tending
to zero, with lambda*eta3 tending to -2/3. Set

\[
h=E_{old},\quad L=s_{old}/h,\quad
D=\tau_{old}h^3,\quad
G=G_{old}/h,\ M=M_{old}/h,\ U=U_{old}/h,
\]

leaving H,Q,N unscaled. Then

\[
\begin{aligned}
X&=h^3L^5DS+h^8L^{13}D^2GT,\\
x&=h^{25}L^{40}D^5HS+(r+h^{30}L^{48}D^6Q)T,\\
a&=hLS+h^6L^9DT,\\
u&=(V+h^{31}L^{48}D^6U)S^2+h^6L^8DMST+h^{10}L^{16}D^2NT^2.
\end{aligned}
\]

Take V3=1+h6*L6+h18*L30*D6. The seven exact divisors, in
(h,L,D) exponents, are

```
(31,48,6), (6,8,1), (10,16,2), (15,24,3),
(20,32,4), (25,40,5), (30,48,6).
```

At h=L=0 the selected normal solution is

\[
\begin{aligned}
D&=-\frac{2V^3}{kr},& G&=-\frac13,&
H&=\frac{8V^3}{81r^5},& Q&=-\frac{5V^3}{81r^5},\\
M&=\frac{kr}{3V^2},&N&=-\frac{2V}3,&
U&=\frac{8kV}{243r^5}.
\end{aligned}
\]

The limit D=3*lambda*eta3/(kr) selects this nonzero-D branch.
Its normal determinant is 97200*V9*r11/35. The initial divided
equations at h=0 are independent of L, so the added rational
component h=0 is smooth at every finite L. The old genus-four
component is L=0.

The ambient determinant is D23*L187*h119; dividing by the seven
norm factors gives

\[
\frac1{D^4h^{18}L^{29}}.
\]

The exchange has tangent cubic

\[
z^3-3VS^2z+krhLS.
\]

Every correction term has h and L orders at least three and total
(h,L,S,z) order at least six. The ordinary vertex blowup in four
variables is crepant. Its only two singular exceptional charts have
exact critical section d=c=0, kernel z3, and Hessian determinant
-(kr)2. Their A2 resolutions are also crepant. The three numerator
families have remaining (h,L) orders (10,14),(6,9),(9,15), so all
54 forms extend regularly.

## 4. Closing that rational component's infinity

Set epsilon=h_old*L_old3 and p=1/L_old, so h_old=epsilon*p3.
The full divided equations from the preceding chart become polynomial
in epsilon,p. At p=0 the same normal solution holds except

\[
M=\frac{kr+k\epsilon D}{3V^2}.
\]

The normal Jacobian remains 97200*V9*r11/35 for every finite epsilon.
Thus p=0 is a second rational component, with parameter epsilon.
The first component's missing point is its crossing epsilon=p=0.

The base differential determinant is -p, so the canonical coefficient
becomes -1/(D4*epsilon18*p24). The three remaining coefficient
orders in (epsilon,p) are (10,17),(6,10),(9,13).

The exchange tangent is

\[
z^3-3VS^2z+kr\epsilon p^2S.
\]

Use weights (2,1,2,2) on (epsilon,p,S,z); degree six gives discrepancy
zero. Its p chart is an exact A2 family. On the epsilon chart, the
remaining ordinary cubic cone is

\[
Z^3-3Vc^2Z+krd^2c.
\]

It is smooth projectively: the d derivative forces d=0 or c=0,
and the other two derivatives then force all homogeneous coordinates
to vanish. Higher terms have ordinary (d,c,Z) degree at least four.
The ordinary cone blowup has discrepancy -1, absorbed by the displayed
p orders. The other charts are finite abelian quotients, and the
previous invariant-monomial argument gives regular descent. For finite
epsilon nonzero, the ordinary (p,S,z) cone already has a smooth
projective cubic and the same -1 discrepancy.

This closes the entire first added rational component and every finite
point of the second. The second component's epsilon=infinity remains
unexamined. No assertion about its completion or geometric genus of a
compact exceptional surface is made here.

## 5. Verification, credit, and next work

[The exact script](norm_genus4_projective_ends.py) reads the protected
instance, checks exact divisions and normal determinants, checks the
full-polynomial exchange charts, and evaluates all 54 numerator bounds.
Its [report](norm-genus4-projective-ends.json) and
[independent replay](norm-genus4-projective-replay.json) record source,
input, and output hashes. An initial guessed orientation sign in an
assertion was corrected to the directly computed positive ambient
determinant before the final replays. It did not affect pole orders.

This extends the preceding branch's work, developed with AI assistance,
using classical Poincare residue/adjunction, the parametric holomorphic
Morse lemma, crepant resolutions of A2 surface singularities, and
weighted-blowup discrepancy calculations. These are exact symbolic
checks with an accompanying local geometric argument; they are not
Lean kernel proofs.

The original genus-four curve is fully covered. The remaining list is
smaller but still substantial: the new second rational component at
epsilon=infinity; the separate affine-line infinity; the older
rational-elliptic tails at q=infinity; the extra G=0 attachment; remote
coordinate-line loci from the K3-end charts; other previously listed
special loci and possible undisplayed norm singularities. The global
residue/duality and target Gysin steps remain separate, followed by
Lean formalization. The local residue rank is still 54.

All previously tracked files and the exact target remain unchanged.
No PR, discussion post, human reply, paid compute, or target-verifier
run is included in this research checkpoint.

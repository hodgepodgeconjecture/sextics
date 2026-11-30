# Exceptional constant-cubic boundaries of the repair curve

Research checkpoint, 2026-11-30, by OpenAI Codex for
`hodgepodgeconjecture`. This extends `repair-constant-boundary.md` to
72 constructed branches in a balanced K=0 chart and 36 branches on the
constant-cubic w=0 family. The respective repair differential orders are
exactly 9 and at least 19, in the rational motion charts specified below.
The local arguments have exact symbolic checks, but are not Lean proofs.
No global rational primitive or protected certificate is claimed.

Together with the earlier 288 branches, this controls local repair
behavior at 396 branches. That is not an exhaustive boundary count:
other K=0 scaling regimes have not been excluded, and the translated-cubic
w=0 family and other boundaries remain to be treated.

## Shared coordinates and repair equation

Keep the exact source H-sX0^3Y0^3 and write kappa=5/7, d=kappa^2-4.
Use the anchored direction chart
\[
X_0=K+bt,\quad X_1=1,\quad Y_2=L+t,\quad Y_1=ht,
\quad Y_0=\rho L+x+(\rho+u)t,\qquad\rho^6=-1.
\]
The symbol t in this display is the line coordinate; later local
parameters are explicitly identified. The boundary line is x=u=b=h=0,
with w^2=dK^6-4. Let W(t)=2Z(t)+kappa B3(t), so W^2=D(t), as in the
fixed algebraic model. The normalized discriminant is Delta_raw/h^6.

For a rational local coordinate v on the repair curve, let V0 be the
particular motion with V0 xi=a, V0 Delta=c, V0 v=0, where
\[
a=K^3/(6\xi^2),\qquad c=\Delta_s|_{K,L,z}.
\]
If the endpoint volume is R dxi wedge dDelta wedge dv, the repair equation
has differential
\[
\omega=\left(RK^3/(2\xi^3)-\partial_\xi(Ra)
                          -\partial_\Delta(Rc)\right)dv.
\]
The displayed derivatives hold v fixed. This uses the ordinary endpoint
divergence after the previously checked source-matching subtraction.
The explicit source derivative is retained throughout.

## Balanced K=0 branches

Here w=2 sigma rho^3 with sigma=+1 or -1. Blow up with
\[
K=bT,\quad h=b^2H,\quad x=b^4X,\quad u=b^4U.
\]
Give (K,b,h,x,u) weights (1,1,2,4,4). The coefficients D1,D2,D3 have
weight at least 4, so the square-root product corrections in the last
three incidence equations have weight at least 8. Their weight-four
initials are therefore those of D4,D5,D6 themselves.

Eliminating X and U gives
\[
H=\frac{4(T^2-4LT+3L^2)}{\kappa\rho},\qquad
X=\frac{4(L-T)^2(3L-T)}{3\rho^5},\qquad
U=-\frac{\kappa H}{6\rho^4}.
\]
The remaining initial incidence equation before division by h is
\[
\kappa^2\rho^2h^2-4\kappa\rho h(K^2-4KLb+3L^2b^2)=0.
\]
The nonzero-H solution has a unit Jacobian after the displayed blowup.
The leading raw discriminant is b^6 times
\[
D_6(H)=\frac{\kappa^3\rho^3w}{4}H^3
                -\frac{27\kappa^2w^2}{16}(1+H)^2.
\]
Thus the finite-discriminant condition has the initial selector
\[
P_\sigma(H)=10\sigma H^3-189(H+1)^2=0.
\]
Both cubics are squarefree and have no zero root. For each H, the
quadratic equation for T has two distinct roots for generic L.
Fixing xi solves L=xi/rho+O(b^4). The divided discriminant equation
has nonzero T derivative, so the full implicit-function theorem gives
one smooth branch at every selected root. The finite value Delta enters
that equation first at order b^6.

There are 6 choices of rho, 2 of sigma, 3 of H and 2 of T: 72 branches.
These are genuine branches with h nonzero off the boundary. This count
constructs all branches of this particular balanced chart; it does not
prove that every possible K=0 arc uses this scaling.

### Actual source and the order-nine jet

Put
\[
Y=4X-TX_T=\frac{4(L-T)(12L^2-9LT+T^2)}{3\rho^5},\qquad
f(H)=D_6(H)/H^6.
\]
The coordinate calculation gives
\[
R=\frac{6\xi^5Y}{\rho w f_H H_T}b^{10}+O(b^{11}).
\]
All displayed denominators are units at generic selected roots.
Differentiating the actual three incidence equations, with K,L,b fixed,
gives the leading source derivatives
\[
\begin{aligned}
x_s&=b^3X_s+O(b^4),&
X_s&=-\frac{12L^2-23LT+9T^2}{6\rho^2(3L-T)},\\
u_s&=b^3U_s+O(b^4),&
U_s&=\frac{3L-2T}{3\rho^2(3L-T)},\\
h_s&=bH_s+O(b^2),&
H_s&=-\frac{21\rho^2(L-T)}{5(3L-T)}.
\end{aligned}
\]
The script derives these by solving the differentiated weighted system
with forcing -4 rho^3 times the coefficients of (T+t)^3(L+t)^3.
The omitted square-root product terms have strictly higher weight.

To keep the endpoints fixed, the required b velocity has leading term
\[
B_s=\frac{T^3/(6\rho^2L^2)-X_s}{Y}.
\]
In particular the source derivative at fixed b is not c. Including this
coordinate-motion correction gives, before restriction to f=0,
\[
c=b^{-7}\left[f_HH_s+(-6f-Tf_HH_T)B_s\right]+O(b^{-6}).
\]
Define
\[
N=\partial_T(YH_s/H_T-YTB_s)-6YB_s.
\]
Exact simplification gives
\[
N=-\frac{(L-T)^2(237L^4-205L^3T+14L^2T^2+25LT^3-5T^4)}
 {3L^2\rho^2(2L-T)^2(3L-T)}.
\]
Since partial_Delta=b^6/(f_H H_T) partial_T to leading order, the
leading repair differential is
\[
\boxed{\omega=-\frac{6\xi^5N}{\rho w f_HH_T}b^9\,db+O(b^{10})\,db.}
\]
The other two terms in the divergence formula have order at least 13.
At f=0, differentiating f/(f_H H_T) with respect to T gives 1; this is
the origin of the -6YBs term and is included in the check.

The coefficient is nonzero generically. To verify this without guessing
from samples, the script sets y=T/L and lambda=L^2/rho. Over Q(lambda),
for each sign it checks that P_sigma((28/5)lambda(y^2-4y+3)) is squarefree
and coprime to all denominator and numerator factors used above, including
the quartic numerator of N. Therefore every selected branch has exact
order 9. A rational primitive in the b-motion chart must have
\[
g=g_0-\frac{3\xi^5N}{5\rho w f_HH_T}b^{10}+O(b^{11}).
\]
This is the same rational b coordinate used in the earlier 288-branch
checkpoint: the ratio of the old X0 and Y2 direction slopes.

## Constant-cubic w=0: the initial cone

Now K^6=196/171, so K is nonzero. The boundary cubic is the nonzero
constant Z0=-kappa K^3/2. Write W0,W1,W2,W3 for the four coefficients
of W. The seven equations are D_i-(W^2)_i=0.

The linear equations with indices 0,1,4,5,6 solve uniquely for
(K-K0,b,x,u,h). Their determinant is
\[
-12126827520K^{12}\rho^{11}/16807\ne0.
\]
The other two equations have quadratic initial forms in W. On W3=0,
these are
\[
SW_2^2-W_1^2-2W_0W_2=0,\qquad 3LW_2^2-2W_1W_2=0,
\]
where
\[
S=3L^2-\frac{K(\kappa K+(\kappa-2)\rho)}{2\rho}.
\]
A finite normalized discriminant must have W3=0 in its initial direction:
otherwise the quadratic term -27 Z0^2 W3^2/4 of Delta_raw dominates,
whereas h^6 has order at least twelve.

There are two possible projective directions. One is
\[
W_2=1,\quad W_1=3L/2,\quad
W_0=A_0=3L^2/8-K(\kappa K+(\kappa-2)\rho)/(4\rho),
\]
with Jacobian 4 in (W0,W1). The other is [W0:W1:W2]=[1:0:0].
Its intersection multiplicity with W3=0 is three: in W0=1, eliminate
W2=-W1^2/2+O(W1^4), and the second equation begins with W1^3.
This multiplicity alone is not a count of normalized branches.

### Excluding the triple-contact direction

Use local parameters t=W0 and q=W1/W0, and substitute
\[
K-K_0=t^2A,\ b=t^2qB,\ x=t^2q^5X,\ u=t^2q^6U,
\ h=t^2q^4H,\ W_2=tq^2V,\ W_3=tq^3J.
\]
The script checks, term by term in the full D_i, that the ith equation is
divisible by t^2 q^i. The seven divided equations at t=q=0 have the unit
Jacobian solution
\[
\begin{gathered}
A=1/(6dK^5),\quad B=1/(3dK^5),\quad V=-1/2,\quad J=1/2,\\
H=-5/(16\kappa K^2\rho),\quad X=1/(48\rho^5),\quad U=-1/(96\rho^5).
\end{gathered}
\]
The ordinary projective blowup is also smooth at this direction: its
Jacobian in W2/W0,W3/W0 is 4. Uniqueness identifies the divided solution
with that whole local chart, rather than merely exhibiting one arc.

The cubic coefficients now satisfy
\[
Z_0\text{ unit},\quad Z_1=tq\text{ unit},\quad
Z_2=tq^2\text{ unit},\quad Z_3=tq^3\text{ unit}.
\]
The discriminant is t^2 q^6 times a unit, with initial coefficient
-27 Z0^2/16. Since h^6=t^12 q^24 times a unit,
\[
\boxed{\Delta=t^{-10}q^{-18}\text{ times a unit}.}
\]
Thus every arc approaching this corner has a discriminant pole. This
excludes it from the fixed finite-Delta repair curve.

### The 36 ordinary branches

At the simple direction use t=W2 and r=W3/W2. The unit quadratic
Jacobian solves W0=t A(r,t), W1=t B(r,t). The five linear-pivot variables
are regular functions of these coefficients. Divide the discriminant
equation by t^2; its initial expression is
\[
-27 Z_0^2r^2/4-Z_0t/2.
\]
The t coefficient is a unit. Hence
\[
t=-(27Z_0/2)r^2+O(r^3),
\]
which supplies one smooth branch for each of the six rho and six K
values: exactly 36 on this w=0 family. The finite-Delta term enters the
divided equation at order t^10. Fixing xi again solves L=xi/rho plus
higher terms. The triple-contact direction was the only other candidate.

## Source bounds on the ordinary w=0 branches

For this calculation choose the rational r-motion chart V0 r=0.
The coordinate r is rational in the incidence field: it is W3/W2 in
the c=1 direction chart. It is different from the earlier b-motion chart.
Set U=t/r^2; U has nonzero boundary value U0=-27Z0/2.

The endpoint volume in (xi,t,r) is t^2 times a unit. Its leading
coefficient at r=0 is
\[
\nu=-A_0L^5/(6\rho dK^5),
\]
which is nonzero generically. For example, this follows by writing
K-K0=t^2 j2(r), z=Z0+t A(r)/2+O(t^2), and using
\[
j2(0)=A_0^2/(6dK^5),\qquad
j2'(0)=(2A_0A'(0)-2L^5)/(6dK^5).
\]
The unknown derivative A'(0) cancels in the volume determinant.

In (xi,U,r) the volume has order 6. Also Delta=r^-18 F(U)+higher terms,
where, with h2=-1/(4 kappa K^2 rho),
\[
F(U)=\frac{-27Z_0^2/4-Z_0U/2}{U^{10}h2^6},\qquad F'(U_0)\ne0.
\]
Therefore U_Delta has order 18 and R in (xi,Delta,r) has order 24.

Here are source bounds, including the change to fixed endpoints.
At fixed xi,t,r the two divided quadratic equations have inverse
Jacobian of order at worst t^-2 before division, so W0_s,W1_s=O(t^-1).
The five linear-pivot variables have source derivatives O(1): their
forcing is regular and the products W_i (W_j)_s are O(1). Adjusting L
to keep xi fixed preserves these bounds, since xi_L is a unit.
In particular K_s=O(1), z_s=O(r^-2), and h_s=O(1).

Along t=r^2U the cubic coefficient orders are (0,2,2,3).
Their explicit source derivative orders are at least (-2,-2,0,4).
The last bound uses B3=b^3+bh and b,h=O(t^2), while W3 is held fixed.
Consequently (Delta_raw)_s=O(r^3). The h normalization contributes
Delta times O(r^-4). Since generic Delta here has order -18, its
explicit source derivative at fixed xi,U,r is O(r^-22).

To hold K,L,z fixed, xi_s=a remains regular. The (K,z) Jacobian in
(U,r) has determinant of order 6, and its entries have orders at least
(4,3;2,1). Its inverse therefore gives
\[
U_s=O(r^{-5}),\qquad r_s=O(r^{-4}).
\]
Together with Delta_U=O(r^-18), Delta_r=O(r^-19), and the less singular
xi term, this proves c=Delta_s|endpoints=O(r^-23).
Thus Rc=O(r), and partial_Delta=U_Delta partial_U increases the
r-order by 18. Partial_xi at fixed Delta,r preserves orders, since its
U correction is regular. The repair differential consequently satisfies
\[
\boxed{\omega=O(r^{19})\,dr.}
\]
A rational primitive in this r-motion chart must be g=g0+O(r^20).
This is a lower bound, not an assertion that the order-19 coefficient
is nonzero. Transition to another motion chart changes the differential
by an exact rational differential; its residue remains zero, but the
primitive's principal part must also be transported.

## Reproduction, scope, and next unresolved work

```sh
python3 research/cyclic-triple-residual/repair_kzero_boundary.py
python3 research/cyclic-triple-residual/repair_wzero_cone.py
```

The scripts bind the coefficients to the protected target, check weighted
initials, solve the leading actual-source system, verify generic
coprimalities, and check the full-equation divisibility and unit Jacobians
used in the blowups. Their order tables are consequences of the local
proofs above, not independent numerical integration tests.

The next unfinished cases include the translated-cubic w=0 family,
possible additional K=0 scaling regimes, and the remaining projection
and compactification boundaries. Even a complete local pole list must
be followed by a global exactness calculation. No such global calculation
or Lean HasCertificate proof is supplied here.

Attribution follows the earlier checkpoint: the accepted companion
incidence construction and seed are due to `rbajaj5`; the source and
boundary calculations build on the work credited in README.md. These
new arguments use standard implicit-function, blowup, and divergence
calculations. All files are research additions. No protected file,
discussion post, or PR is changed.

# Normalizing the new families and separating their target cohomology

Research checkpoint, 2026-12-02. This continues the
[global coverage audit](norm-global-bad-locus.md). The rank-five genus-ten
family now has a checked normalization over its entire open parameter
curve where r*s is nonzero, including the quartic cover's ramification.
All 72 existing forms are regular there. The genus-25 family has a
unibranch cusp normalization, two removable double-pole contributions,
and 36 finite cusp degenerations accounted for by an A1 model.

The compact genus-25 boundary surface has a **five-dimensional protected
H2,0 block across its three norm copies**. This is intrinsic cohomology
of that surface. It is not a proved extension to the resolved exchange
threefold, a nonzero cylinder, or a certificate for the exact A.
Coordinate endpoints and the other global families remain unresolved.

## 1. Exact equations, normalization, and scope

Keep the protected polynomial, q=1 and A=X0^3*Y0^3 unchanged. Use
(X,x,w,y,a,b)=(X0,X1,X2,Y0,Y1,Y2), k=5/7 and F=w^6+beta*w^3+C as in
the preceding audit. Norm incidence is C|L=u^3. All computations below
start from that exact C and beta, with the protected SHA256 checked.
Every v below satisfies v^3=1.

The arguments concern the indicated local normalizations and resolutions
over C. They use exact polynomial calculations, the implicit function
theorem, and formal/analytic normal forms. They are not Lean proofs.
In particular, “normalized” does not assert that all of the global norm
surface, or the exchange space over it, has been resolved.

## 2. The genus-ten rank-five family: a quartic cover

The family is

\[
(X,x,y,a,b)=(0,rS,T,sS,S),\quad r^6+s^6+1=0,\quad u=vT^2.
\]

Work where r*s is nonzero. Use the birational weighted chart

\[
\begin{aligned}
X&=tS+t^3ET,&x&=rS+t^2FT,\\
y&=T,&a&=sS+t^2GT,&b&=S,\\
u&=t^8US^2+t^{10}MST+(v+t^{12}N)T^2.
\end{aligned}
\]

Here r is a normal variable near a chosen root, while s is initially the
base parameter. Divide the seven incidence coefficients by powers
(0,2,4,6,8,10,12) of t. Their exact initial equations are

\[
\begin{aligned}
0={}&r^6+s^6+1,\\
0={}&6r^5F+6s^5G+ks,\\
0={}&15r^4F^2+15s^4G^2+kG+2ksE,\\
0={}&20r^3F^3+20s^3G^3+k(sE^2+2EG),\\
0={}&15r^2F^4+15s^2G^4+kGE^2-3v^2U,\\
0={}&6rF^5+6sG^5-3v^2M,\\
0={}&F^6+G^6-3v^2N.
\end{aligned}
\]

Five equations eliminate r locally, F,U,M,N. The third eliminates E
with unit coefficient 2ks. Put V=s^6 and z=G*s^4/k. The remaining
boundary equation is the quartic

\[
\begin{aligned}
P(z,V)={}&97200z^4+(21600-8640V)z^3\\
&-(3456V^2+3672V+1296)z^2\\
&+(360V-720V^2)z-85V^2=0.
\end{aligned}
\]

The report records the exact proportionality to the original fourth
equation after eliminating F,E. No numerical root approximation is used.

This chart covers all branches over r*s nonzero. In the weighted
exceptional plane with weights (1,2,3) on the transverse variables
(d,g,e), setting d=0 reduces the first residual equation to
-15*s^4*g^2/r^6=0. Then the second reduces to k*s*e^2=0. There is no
projective exceptional point with d=0. The four simple roots over a
generic base point therefore describe all branches, not a chosen subset.
The smooth strict transform is finite over the original germ along this
open boundary and birational away from it, hence supplies its normalization.

The discriminant of P is

\[
-481469424205824000\,V^2(V+1)^4D(V),
\]

where

\[
D(V)=23104V^4-28576V^3+229609V^2-15338V+1053.
\]

D has nonzero discriminant 753495391322522132179652669440 and no root
at 0 or -1. A subresultant gives the unique double root over D=0:

\[
z=\frac{340784V^3+48944V^2}{39108135}
  -\frac{873827V}{52144180}+\frac{1675683}{52144180}.
\]

Substitution gives P=P_z=0 modulo D, while P_zz and P_V are units
modulo D. Thus the boundary cover is smooth at all 144 simple
ramification points above the affine Fermat curve. Changing from s to z
as local parameter removes the apparent failure of the normal Jacobian;
these are not additional unresolved endpoints.

## 3. Genus-ten exchange and all 72 pole bounds

The ambient coordinate determinant is t^37 and the incidence powers sum
to 42. The canonical norm two-form has order -5. After eliminating F,E,
the full divided normal determinant is

\[
-1944ksr^{10}v^6\,\frac{dP_{\rm raw}}{dG},
\]

where P_raw is the fourth equation with F,E substituted. At a branch
point use the unit base derivative instead; the boundary density remains
regular in the new local parameter.

The limiting exchange cubic is

\[
z^3-3vT^2z+krsS^2T=0.
\]

It is smooth for r*s nonzero. Its S derivative forces S*T=0 at a
putative singular point, and either case contradicts another partial.
It is a quadratic twist of the elliptic curve with j=1728. Since the
fiber is smooth, the total exchange space is smooth near it over the
normalized base; no additional exchange blowup is needed there.

The script evaluates the generators of all 72 final global numerators.
The minimum orders of the resulting three-forms are:

| Numerator family | Minimum order along t=0 |
| --- | ---: |
| First old family, 18 forms | 9 |
| Second old family, 18 forms | 8 |
| Old K3 family, 18 forms | 5 |
| Coordinate family, 18 forms | 2 |

These are lower bounds, so vanishing leading coefficients only improve
them. All forms are regular, including over the finite ramification
points. The result holds in every character and for all three norm
copies. The six r=0, six s=0, and six projective b=0 endpoints of the
Fermat curve are still outside this argument.

## 4. The genus-25 cusp: one normalization branch

Let

\[
H(c,e)=c^6-kc^3e^3+e^{12}+e^6+1,\qquad K=11c^3-ke^3.
\]

The boundary line is (S,-e^2S,T,cS,eS), with H=0 and u=vT^2.
For c*K nonzero use

\[
\begin{aligned}
X&=S,&y&=T,\\
x&=(-e^2+t^2D)S+(-2et^3G+t^4F)T,\\
a&=cS+t^2GT,&b&=eS+t^3GT,\\
u&=t^8US^2+t^{10}MST+(v+t^{12}N)T^2.
\end{aligned}
\]

The parameter is birational: t=b_T/a_T. It avoids counting the two signs
of an auxiliary square root as distinct normalization branches. Divide
by the same seven incidence powers as above. The center is

\[
\begin{aligned}
G_0&=-kc/K,&D_0&=(-6c^4/k+3ce^3)G_0,\\
F_0&=-9c^3G_0^2/k,&
U_0&=(15c^2G_0^4+kG_0^3)/(3v^2),\\
M_0&=2cG_0^5/v^2,&N_0&=G_0^6/(3v^2).
\end{aligned}
\]

With c a normal variable and e the parameter, the exact divided normal
Jacobian is 27*k^3*c^3*v^6*H_c*G0. At H_c=0 use H_e instead; the
script verifies that complementary determinant too. H is smooth, so
these two parameter charts suffice. This is the unibranch normalization
of the generic transverse cusp, not a double cover of H.

The ambient determinant is -G*t^40. Thus the canonical order is -2,
with leading density, up to the common orientation convention,

\[
\rho_0=-\frac1{27k^3c^3v^6H_c}.
\]

The first 54 forms remain regular, with minimum orders 12,10,7.
Of the coordinate 18, only even_UXX_4 and odd_f_0 have a possible
pole; both have order -2. Their boundary numerators are e^10 and
-c*e^5 respectively.

## 5. Removing the double poles without changing the class

A double pole alone does not imply a nonzero residue. Write J(t) for
the full divided normal determinant. The exact first-jet computation
solves the differentiated initial equations and proves

\[
\frac{G_1}{G_0}=\frac{J_1}{J_0}
=\frac{3e^2(5c^3-28e^9-14e^3)}{c^2(77c^3-5e^3)}.
\]

Therefore G(t)/J(t) has no linear term. All original line and norm
coordinates have no linear t term either: c_1=0 in the e chart, and
the complementary statement holds in the c chart. Every polynomial
numerator and the exchange coefficients consequently have no first jet.

On T=1, at the generic point of the boundary surface, use e,S as the
tangential coordinates and solve the exchange cubic for z. Its derivative
is nonzero there, so z_t=O(t). Each of the two polar forms has expansion

\[
\alpha=\frac{f_0+O(t^2)}{t^2}\,dt\wedge de\wedge dS,
\qquad
f_0=\frac{\rho_0N_0}{3(z^2-v)}.
\]

Here N0 is respectively e^10 or -c*e^5. Regard the displayed f0 as the
rational function of the actual c,e,z on the normalized space, and put

\[
\eta=-\frac{f_0}{t}\,de\wedge dS.
\]

Then d eta has the displayed t^-2 leading term. Its remaining term is
-(d f0/t) wedge de wedge dS. Only c_t and z_t can contribute to its
normal coefficient, and both are O(t), so that term is regular.
Consequently alpha-d eta is regular at the generic point of this divisor.
This is an explicit rational local pole subtraction, not merely an
assertion that a formal residue coefficient vanishes.

A useful extension of the old weight-four criterion follows. If a
rational three-form can be made regular along a divisor by subtracting
the differential of a rational two-form, its cohomological residue on a
suitable dense open of that divisor is zero. Remove the additional
poles of the two-form before applying localization. Restriction from
H2,0 of a smooth complete surface to a dense open is injective: the
removed curves contribute only type (1,1) to the degree-two kernel.
Thus the weight-four, type-(3,1) component residue on that complete
boundary component is zero too.

This verifies zero additional component residue for all 72 forms along
the genus-25 boundary, even though the boundary itself has target
holomorphic two-forms. It does not say those two-forms extend to the
threefold, or that all other residues have been classified.

## 6. The intrinsic genus-25 boundary surface has five target forms

The exact limiting cubic is

\[
z^3-3vT^2z+A_0S^3-B_0S^2T=0,
\quad A_0=k(1+ce),\quad B_0=kce^2.
\]

The S^2*T term is obtained directly from the protected x*y*a monomial;
replacing it by S*T^2 would give a different surface and fiber test.
The gradient computation shows singular fibers occur exactly when

\[
729A_0^4-4B_0^6=0.
\]

A0 and B0 cannot vanish together. At such a point S is nonzero,
T/S=3A0/(2B0) and z/S=-B0^2/(9vA0). The affine Hessian is a unit,
so the singularity of the fiber is an ordinary node.

For an exact count put m=ce, V=e^6 and L=729/(4k^2). The base equation
becomes m^6-k*m^3*V+V^3+V^2+V=0, and the fiber discriminant imposes
V=L*(1+m)^4/m^6. The resulting degree-24 polynomial is

\[
m^{24}-kLm^{15}(1+m)^4+L^3(1+m)^{12}
+L^2m^6(1+m)^8+Lm^{12}(1+m)^4.
\]

It is squarefree and has no root at 0 or -1. Each root gives six choices
of e, hence 144 simple nodal fibers. Simplicity means the total elliptic
surface is smooth at these nodes. At the base curve's infinity, use its
weighted coordinates (c,e,h): the coefficients become
A0=k*h^3*(h^3+ce) and B0=k*c*e^2. There h=0 and c,e are nonzero, so
A0=0, B0 is nonzero, and the fiber is smooth. The c=0 fibers are smooth
as well. This defines a smooth compact intrinsic surface for each v.

On the genus-25 curve in P(2,1,1), K_C=O_C(8). The tautological line
bundle splits as U=O_C(-2) plus O_C, so relative cubic adjunction gives
K_surface=pullback O_C(10). The 36 monomials c^i*e^j*h^(10-2i-j),
with 0<=i<=5 and 0<=j<=10-2i, give its holomorphic two-forms. Across
three v copies the dimension is 108.

The complete G18 character calculation includes the canonical frame.
For coordinate weights (gX,gx,gw,gy,ga,0), c,e,v have weights
(ga-gX), -gX, and 2gw-2gy. The frame

\[
\Psi=\frac{de}{H_c}\wedge\frac{dS}{G_z}
\quad\text{on }T=1
\]

has weight ga-gX+gy-2gw. Evaluating all 18 group elements on the 108
basis vectors gives exactly five with the protected A*Omega character:

\[
e^5\Psi,\quad c\Psi,\quad ce^6\Psi,\quad c^2e\Psi,\quad c^3e^2\Psi.
\]

All have v exponent zero in the direct-sum basis v^m, m=0,1,2.
The source checks covariance of both H and the entire exchange cubic
for every group element. These five forms are an explicit intrinsic
boundary block. They are not five supported target classes. In
particular, no restriction/extension or exact-A membership result has
been obtained from this dimension calculation.

## 7. The 36 cusp degenerations introduce only pg=0 surfaces

K=0 meets H in 36 simple finite points per norm copy. At them c,e and
H_c are nonzero. Putting c^3=k*e^3/11 reduces the base equation to

\[
V^2+(1-10k^2/121)V+1=0,\qquad V=e^6.
\]

This quadratic has simple nonzero roots. The intersection determinant
is -198*c^2*e^5 times its derivative in V, so K is a local parameter
on H there. The nodal-fiber polynomial above is coprime to
11*m^9-k*L*(1+m)^4; hence the limiting exchange fiber at every one of
these 36 points is smooth.

After eliminating six independent incidence equations, let g,h be the
T coefficients of a,b. The residual quadratic is k*c*h^2, and its
pure g cubic coefficient is K. These identities follow from the full
initial equations before dividing by K. Completing the square in h
with parameters gives an equation

\[
\widehat h^2+g^3f(\delta,g)=0,
\]

where f(delta,0) has a simple zero at the point. There are no constant,
linear-g, or quadratic-g terms: the whole boundary is singular with
the displayed quadratic for every base parameter. The critical h shift
starts at g^2, so it preserves the cubic coefficient. Use f as the new
parameter delta. This gives the exact formal/analytic normal form

\[
\widehat h^2+\delta g^3=0.
\]

Its normalization adjoins q=widehat_h/g and is
q^2+delta*g=0, an A1 surface singularity. The extension is finite and
birational, and the latter ring is normal. Blowing up its vertex resolves
it with exceptional curve P1. Pulling back the exchange family is smooth
near that curve because its limiting cubic is smooth. The exceptional
surface is P1 times that fixed elliptic curve: the original line and its
norm data are constant on the contracted P1. Its geometric genus is zero.

This accounts for these 36 degenerations in every character, without
requiring bounds on pole orders along their pg=0 exceptional surfaces.
It does not resolve the coordinate endpoints below.

## 8. Updated local ledger and next task

| Locus | Status after this checkpoint |
| --- | --- |
| Genus-ten rank-five family, r*s nonzero | Full quartic normalization; smooth exchange; all 72 forms regular |
| Its 144 simple quartic-cover ramification points | Smooth boundary and total normalization; included |
| Genus-25 family, c*K nonzero | Unibranch normalization; all 72 component residues zero after the two explicit pole subtractions |
| Its 144 nodal elliptic fibers | Total boundary surface smooth; included in the intrinsic geometry |
| Its 36 K=0 points | A1 normalization; elliptic ruled exceptional surfaces have pg=0 |
| Genus-ten coordinate endpoints | Six r=0, six s=0, six b=0 remain |
| Genus-25 coordinate endpoints | Twelve c=0 and six infinity points remain |
| Other genus-ten families, 108 smooth-base exchange cusp points, old independent ends, other global components | Unchanged; still require their own audits |

The six infinity points of genus 25 map to
(X,x,y,a,b)=(0,-S,T,cS,0), c^6=-1. These are precisely the six b=0
endpoints of the genus-ten rank-five family. They form one shared
junction to study next, not two independent endpoint lists.

For the weight-four argument, the smooth parts described here do not
require new exchange-resolution divisors after resolving the norm base.
The genus-25 vertical divisor may remain polar for the original forms,
but the rational subtractions prove that its component residue is zero.
This preserves the old residue relations on this enlarged open locus;
it does not establish global exactness or exhaust the remaining bad loci.

## 9. Reproduction and credit

```sh
python research/cyclic-triple-residual/norm_new_family_normalizations.py
```

The [saved report](norm-new-family-normalizations.json) includes the
original-polynomial initial equations, full normal determinants, quartic
ramification checks, every numerator bound, first-jet cancellation,
fiber discriminant checks, and the complete character table. All checks
use exact rational arithmetic. No paid compute was needed. No Lean
compilation, kernel replay, or solve verifier is claimed for these
research additions.

The framework uses classical normalization, adjunction, the Morse lemma
with parameters, and Poincare residue. The residue sequence is recorded
in the [Stacks Project, Tag 0FMU](https://stacks.math.columbia.edu/tag/0FMU),
and lci adjunction in
[Tag 0E9Z](https://stacks.math.columbia.edu/tag/0E9Z). The Hodge-theoretic
restriction step is the same one used in the existing
[weight-four criterion](norm-weight-four-residue-gate.md), based on
Deligne's mixed Hodge theory. The target-specific calculations were
prepared with OpenAI Codex assistance for `hodgepodgeconjecture`.

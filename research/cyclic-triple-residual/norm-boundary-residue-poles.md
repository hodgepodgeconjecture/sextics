# Repairing the residue block across another norm-line boundary

Research checkpoint, 2026-12-01. The [local residue block](norm-boundary-residue-block.md)
had rank 36 at the eighteen displayed exceptional surfaces, but its other
poles were uncontrolled. This audit finds actual poles of orders two,
three, and five on another cancellation family, and replaces the
numerators by global sections with the same residues and no poles on
any generic branch of that family. The replacement also passes every
previously displayed generic chart and the resolved zero endpoints.

This is progress on the global pole audit, not its completion. There is
still no global extension or nonextension theorem, target Gysin result,
rational current for the source, or Lean HasCertificate proof.

## 1. The boundary inventory is larger than the first family

Continue to use

\[
(X,x,y,a,b)=(X_0,X_1,Y_0,Y_1,Y_2),\quad k=5/7,
\]

\[
C=X^6+x^6+y^6+a^6+b^6+
k(X^3xya+X^2yab^2+Xxa^3b),\qquad
\beta=k(X^3+Xab+xya).
\]

On X=0, choose any pair of the four remaining coordinates to be rT,T,
with r6=-1, and the other pair to be sS,S. Then
u=vS2 with v3=s6+1 is a norm line. There are six such genus-four
parameter curves for each choice of the cancelling pair. At generic
points, their exact incidence ranks are:

| Cancelling pair | Number of displayed curves | Incidence rank |
| --- | ---: | ---: |
| X1,Y0 | 6 | 5 |
| X1,Y1 | 6 | 6 |
| X1,Y2 | 6 | 6 |
| Y0,Y1 | 6 | 7 |
| Y0,Y2 | 6 | 5 |
| Y1,Y2 | 6 | 6 |

The script gives monomial nonzero minors over characteristic zero for
these ranks. The table is an inventory of displayed curves; it is not
a classification of every singular norm line. Rank seven settles the
parameter-surface smoothness on that generic family, not the exchange
threefold's singularities.

## 2. Three branches over the Y0,Y2 cancellation curve

The new family is

\[
X=0,\quad x=sS,\quad y=rT,\quad a=S,\quad b=T,
\qquad u=vS^2,\quad r^6=-1,\quad v^3=s^6+1.
\]

Work generically, excluding s=0, v=0, s6=1, 3s6=1, and infinity.
Five linear incidence equations can be eliminated. In the remaining
normal coordinates E,G,K, the quadratic tangent cone is

\[
6vMN-kGK-krE^2=0,\qquad 3vN^2-2krEG=0,
\]

where M=(6s5K+ksE)/(3v2), N=ksG/(3v2). The two quadrics are
coprime, so this one-dimensional complete intersection has
multiplicity four.

The three normalizations below have multiplicities 1,1,2. Their sum
exhausts that multiplicity. The nonzero divided Jacobians establish
the actual reduced branches, rather than just candidate tangent
directions. Thus they exhaust the generic normalization over this
family, including the branch tangent to the degenerate cone point.

Write

\[
\begin{aligned}
X&=\epsilon^{w_E}E S+\epsilon^{w_G}GT,\\
x&=sS+\epsilon^{w_x}KT,\\
y&=\epsilon^{w_H}HS+(r+\epsilon^{w_Q}Q)T,\\
u&=(v+\epsilon^{w_U}U)S^2+
       \epsilon^{w_M}MST+\epsilon^{w_N}NT^2.
\end{aligned}
\]

Set E=1 in the first row and K=1 in the other rows.

| Branch | (wE,wG,wx,wH,wQ,wU,wM,wN) | Incidence coefficient orders |
| --- | --- | --- |
| First smooth | (1,1,1,2,3,5,1,1) | (5,1,1,2,2,2,3) |
| Second smooth | (2,2,1,4,6,10,1,2) | (10,1,2,3,4,4,6) |
| Cuspidal | (3,5,2,10,12,18,2,4) | (18,2,4,6,8,10,12) |

For the first branch, convenient initial coefficients are

\[
G=\frac{6rv^3}{ks^2},\quad K=-\frac{ks^2}{2(3s^6-1)},\quad
N=\frac{2rv}{s},\quad M=-\frac{ks}{3v^2(3s^6-1)}.
\]

For the second branch,

\[
M=\frac{2s^5}{v^2},\quad
G=-\frac{20s^3(s^6-1)}{kv^3(3s^6-1)},\quad
N=\frac{s^4(9s^{12}+22s^6+5)}{3v^5(3s^6-1)}.
\]

For the cusp,

\[
M=\frac{2s^5}{v^2},\quad N=\frac{s^4(s^6+5)}{v^5},\quad
E^2=\frac{20s^3(s^6-1)}{krv^6}.
\]

The two signs of E are identified by
(epsilon,E,G) -> (-epsilon,-E,-G), which fixes every original
coordinate. They describe one cusp branch. The report supplies the
other coefficients and all seven original-equation checks.

The initial Jacobian determinants, in the variable orders recorded
in the script, are respectively

\[
-\frac{58320r^{12}v^6(3s^6-1)}{7s^2},\qquad
-\frac{194400r^{11}s^3(s^6-1)}7,\qquad
\frac{97200E^2r^{12}v^6}{49}.
\]

The exchange is transversely A1, A2, and E6 respectively. On the
cuspidal branch its weighted initial equation, with weights (3,6,4)
for (epsilon,S,z), is

\[
Z^3+krsR^2+krR
=Z^3+krs\left(R+\frac1{2s}\right)^2-\frac{kr}{4s}.
\]

This is the (2,3,4) rational double point. The other two types follow
from the quadratic ranks, and the kernel cubic z3 in the A2 case.
These rational double points do not introduce a negative canonical
discrepancy or an integral Hodge-line correction.

The ambient Jacobian and seven incidence orders give canonical
three-form orders -2,-3,-5. The old numerator
U2*c0^3*d^5*U0^2 has no p0 factor and is generically nonzero here.
It therefore really has poles of those orders. The old rank-36
calculation remains correct locally at infinity, but its particular
forms could not be used directly as globally logarithmic forms.

## 3. A global repair using the polarized norm quadratic

Let pi be the tautological two-vector, regarded as a section of
wedge2(U) tensor L. A fixed coordinate functional f gives
i_f(pi) in U tensor L. Polarize the quadratic u, and set

\[
H_{ay}=u(i_{Y_1}\pi,i_{Y_0}\pi),\qquad
H_{Xy}=u(i_{X_0}\pi,i_{Y_0}\pi).
\]

Both are global sections of L2. Keep p0,c0,d,U0,U2 as in the
preceding residue note. The replacement sections of L14 are

\[
H_{ay}c_0^2d^iU_0^jp_0^{10-i-2j},\qquad
H_{Xy}c_0d^iU_0^jp_0^{11-i-2j},
\quad 0\le i\le5,\quad0\le j\le2.
\]

The minimum p0 exponents are one and two. These are genuine global
sections, with no division by a Plucker coordinate.

The universal contraction identity

\[
p_0\,i_a\pi=c_0\,i_y\pi+p_{y,a}\,i_b\pi
\]

shows exactly how the new sections differ from the old ones. In the
infinity chart,

\[
H_{ay}=\epsilon^{12}N+O(\epsilon^{21}),\qquad
H_{Xy}=\epsilon^{14}EN+O(\epsilon^{23}).
\]

Multiplying by c0 squared or c0 gives the same epsilon16*N and
epsilon16*E*N initial numerators. The difference from each old
numerator has order at least 25. Since the canonical form has order
-17 there, the differences have zero logarithmic residue. Thus all
36 old residues, their nonzero common factor, and the Vandermonde
rank-36 proof are preserved exactly.

## 4. The checked pole bounds

The following are lower bounds for the orders of all eighteen
three-forms in each replacement family. Cancellations after imposing
the initial equations can only improve the numerator bounds.

| Generic chart | Canonical order | First replacement family | Second replacement family |
| --- | ---: | ---: | ---: |
| New first smooth branch | -2 | 1 | 3 |
| New second smooth branch | -3 | 2 | 7 |
| New cuspidal branch | -5 | 7 | 20 |
| Earlier genus-34 boundary | -2 | 0 | 2 |
| Fermat rank-six extraction | -2 | 2 | 2 |
| First rank-five extraction | -3 | 0 | 0 |
| Second rank-five, small u2 | -5 | 13 | 28 |
| Second rank-five, other component | -4 | 8 | 17 |

At the previously resolved s=t=0 endpoints the norm volume factor
is 1/(s*t2), while Hay is divisible by s2*t2 and HXy by s2*t4.
The divided normal Jacobian is a unit and the exchange is A2 there.
The replacements therefore remain regular across those endpoints,
not just their generic punctured boundary.

These are the checked charts. No claim covers the still omitted
cancellation families, their exceptional parameter values, every
special E value on the pg=2 surface, or every other norm-line
singularity. In particular, preserving a full local residue block
and removing these poles is not yet enough to apply a global
residue sequence or to decide extension of the exceptional forms.

## Reproduction and credit

```sh
python research/cyclic-triple-residual/norm_boundary_residue_poles.py
```

The [saved report](norm-boundary-residue-poles.json) contains the exact
initial equations, solutions, determinants, branch multiplicities,
section degrees, and order bounds. The script reads the protected
instance unchanged. Its optional --output creates a new file only.

The arguments use Poincare residue, adjunction, polarization of
quadratic forms, complete-intersection multiplicity, and the ADE
classification of rational double points. For the latter, see
Looijenga's [Rational surfaces and singularities, Table 1 and Section 4](https://webspace.science.uu.nl/~looij101/delpezzo.pdf).
Earlier project and mathematical work is credited in the linked
boundary and residue notes. The new charts, pole audit, and
polarization repair were developed with OpenAI Codex assistance for
`hodgepodgeconjecture`. These are exact symbolic calculations and
written mathematical arguments; no new Lean proof or protected
target-verifier success is claimed.

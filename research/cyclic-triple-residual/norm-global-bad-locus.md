# Global bad-locus equations and the missing norm families

Research checkpoint, 2026-12-02. This executes the first stage of the
[roadmap](ROADMAP_2026-12-02.md). It gives exact equations for the global
coverage problem, an exhaustive rational-point census over F13, and
characteristic-zero families missing from the previous inventory. It does
**not** give an exhaustive characteristic-zero decomposition, a complete
resolution, a global Gysin conclusion, or a Lean certificate.

The previous local computations remain useful on their stated charts.
The new families show why those computations cannot be promoted to a
complete boundary classification. In particular, the old target residue
block of dimension 23 must not be called the whole boundary block.

## 1. Protected equations and a smaller global rank test

Keep (X,x,w,y,a,b)=(X0,X1,X2,Y0,Y1,Y2), k=5/7, q=1 and A=X^3*y^3.
Then F=w^6+beta*w^3+C, where

\[
\begin{aligned}
\beta&=k(X^3+Xab+xya),\\
C&=X^6+x^6+y^6+a^6+b^6
   +k(X^3xya+X^2yab^2+Xxa^3b).
\end{aligned}
\]

On any standard affine chart of Gr(2,5), the norm incidence is the seven
coefficient equations C|L=u^3, with six line parameters and three
coefficients of the binary quadratic u. If g_i are the three quintic
normal partial derivatives of C restricted to the line, its Jacobian has
columns

\[
Sg_1,Tg_1,Sg_2,Tg_2,Sg_3,Tg_3,
-3u^2S^2,-3u^2ST,-3u^2T^2.
\]

For u nonzero the last three columns are independent, so

\[
\operatorname{rank}J=3+
\operatorname{rank}\{Sg_i,Tg_i\text{ in }\operatorname{Sym}^6/(u^2\operatorname{Sym}^2)\}.
\]

The quotient has dimension four. In the S=1 chart, if the coefficient
u2 of T^2 is a unit, reduce the six columns modulo
(u0+u1*T+u2*T^2)^2. The basis-change determinant from
1,T,T^2,T^3,q,Tq,T^2q is u2^6. Thus fifteen 4-by-4 minors of a 4-by-6
matrix replace thirty-six 7-by-7 minors of the full 7-by-9 matrix.
The three line-basis choices putting (1,0), (0,1), or (1,1) at the new
T axis cover all nonzero quadratics. Together with the ten Grassmannian
charts and the separate u=0 locus this is a finite global cover.

There are useful further reductions on the root cover of u. For distinct
roots put u=cST and write the endpoint coefficients of each g_i as
(a_i,b_i,...,c_i,d_i). The reduced columns are

\[
S_i=(a_i,b_i,d_i,0),\qquad T_i=(0,a_i,c_i,d_i).
\]

Where a,d are independent, change normal basis so a=(1,0,0), d=(0,1,0).
The maximal-minor ideal is exactly

\[
(b_3,c_3,b_2c_1-1).
\]

Where a,d are nonzero and proportional, the ideal, up to unit coordinate
scalings, is (b2,b3)*(c2,c3). Its support is the union where b is
proportional to a or c is proportional to a. Cases with a zero endpoint
gradient are retained in the general matrix test; we have not assumed
that the branch hypersurface C=0 is smooth everywhere.

For a double root u=cT^2, and nonzero first endpoint gradient normalized
to a=(1,0,0), the first two pivots leave the matrix

\[
\begin{pmatrix}
c_2-b_1b_2&b_2&c_3-b_1b_3&b_3\\
d_2-c_1b_2&c_2&d_3-c_1b_3&c_3
\end{pmatrix}.
\]

Its six 2-by-2 minors give rank drop. The exact Groebner and block-matrix
identities are checked by the accompanying script. This is a reduction
of the classification problem, not its solution.

## 2. Exchange singularities and polar support

Over the rank-seven norm locus the pointed base is smooth. The exchange
equation is G=z^3-3uz+beta. Away from u=0, its total-space singularities
are precisely the critical points, in **all base directions**, of
Delta=beta^2-4u^3 on Delta=0. Indeed G=G_z=0 implies
u=z^2, beta=2z^3, and

\[
d\Delta=4uz(d\beta-3z\,du).
\]

A repeated root in the line coordinate alone is not enough: the
horizontal derivatives must also vanish. At u=beta=z=0 the correct
criterion is d beta=0 on the pointed base; d Delta is automatically zero
there and cannot distinguish smooth from singular points.

In a line chart these conditions can be tested without solving for
base coordinates: impose G=G_z=G_t=0 and require that adjoining the row
of horizontal derivatives of G to J does not increase its rank. This
criterion, the norm rank-drop locus, and the u=0 cusp case provide exact
global equations for the bad locus. Their components still need to be
classified.

There is also a useful simplification of the pole audit. All **72 final
numerators** used in the old 36, K3 18, and coordinate 18 residue blocks
are polynomial sections of the Plucker bundle L^14. The final repair
uses i=6 in place of i=0 when (i,j)=(0,0) in the first two families;
the script checks that every padding exponent stays nonnegative.
There is no division by a Plucker coordinate in any of them.

On the expected smooth incidence locus, adjunction gives

\[
K_S=L^{-5}\otimes L^{-3}\otimes L^{21}=L^{13}.
\]

Here S is cut out in Tot(Sym^2 U*) by a section of Sym^6 U*. The relative
plane cubic in P(U plus O), using the convention of lines in the bundle,
has relative dualizing line L. Hence K_Y is the pullback of L^14.
Consequently these 72 residue forms are regular on the smooth exchange
space over the rank-seven locus. A vanishing chart minor is not an
additional genuine polar divisor if another local minor is a unit.

Thus their poles after resolution lie over the global bad locus above.
This does not prove that the complete norm scheme is pure of dimension
two or globally lci; extra components are part of the rank-drop audit.
Nor does it prove any pole bound or target-character vanishing over the
bad locus. It narrows the coverage problem without dropping any actual
polar component from the weight-four criterion.

## 3. What the F13 census does and does not establish

The C++ program enumerates all 5,259,970 rational lines in Gr(2,5)(F13),
using ten disjoint reduced-echelon cells. It compares each restricted
sextic with all 2,197 binary quadratics cubed. It finds 1,476 norm points.
It uses all six directions of the ambient Grassmannian chart when
computing ranks, including directions transverse to the echelon cell.

| Location | Norm type | Rank and rational-point counts |
| --- | --- | --- |
| X=0 | zero | rank 5: 72; rank 6: 36 |
| X=0 | nonzero square | rank 5: 162; rank 6: 54 |
| a=0, X not identically zero | zero | rank 6: 108 |
| a=0, X not identically zero | nonzero square | rank 5: 54; rank 6: 72; rank 7: 36 |
| outside both hyperplanes | distinct roots | rank 7: 558 |
| outside both hyperplanes | nonzero square | rank 5: 54; rank 6: 180; rank 7: 90 |

Over rank-seven norm points it finds 72 singular exchange points and
90 points with singular fiber but smooth total exchange space. All
singular-total-space representatives in the report have u=beta=z=0.
The Python replay checks every reported stratum representative directly
from the protected F, including the augmented horizontal Jacobian.
It does not independently repeat the entire five-million-line census.

The census is exhaustive only for **rational points over F13**. It does
not classify points over its algebraic closure and does not prove the
absence of characteristic-zero components. The next two sections give
concrete examples of both kinds of danger: generic families invisible
at this prime, and rank drops caused by this prime.

## 4. Missing genus-ten families inside the Fermat hyperplanes

Both X=0 and a=0 make C a sum of four sixth powers. Choose one of the
four remaining coordinates to be T. Set the other three to rS,sS,S,
where r^6+s^6+1=0. Then C=T^6 and u=vT^2 for any v^3=1.
For each choice, the projective parameter curve is a smooth plane
sextic of genus ten. There are three norm copies per choice: twelve
curves in each hyperplane, generically distinct from the previously
listed pair-cancellation families.

| Zero coordinate | Free T coordinate | Generic norm rank | Number of norm curves |
| --- | --- | ---: | ---: |
| X | x | 6 | 3 |
| X | y | 5 | 3 |
| X | a | 6 | 3 |
| X | b | 6 | 3 |
| a | X | 7 | 3 |
| a | x | 6 | 3 |
| a | y | 6 | 3 |
| a | b | 7 | 3 |

The saved report gives explicit chart coordinates and a nonzero generic
minor for every row. Some rank drops at special parameter values must
still be classified. A curve of positive genus does not itself supply
H2,0 of a boundary surface; its normalization and the exchange geometry
must be analyzed before assigning a target-character contribution.

Every nonzero sixth power in F13 is 1 or -1. Three such values cannot
sum to zero. Consequently **every F13 point** on these plane sextics
has a zero coordinate. The census sees only their intersections with
other coordinate strata; it cannot reveal their generic geometry.
This is a direct counterexample to inferring exhaustion from the census.

## 5. A genus-25 curve outside both hyperplanes

Let

\[
H(c,e)=c^6-kc^3e^3+e^{12}+e^6+1.
\]

For every point of H=0 take

\[
(X,x,y,a,b)=(S,-e^2S,T,cS,eS),\qquad u=vT^2,\quad v^3=1.
\]

Direct substitution gives C=T^6+H*S^6. There are three norm copies.
For c nonzero this curve lies outside both coordinate hyperplanes.
The three normal quintics, with pivots X=S,y=T, have coefficients

\[
g_i=A_iS^5+B_iS^4T,
\]

where

\[
\begin{aligned}
A&=(-6e^{10}+kc^3e,\ 6c^5-3kc^2e^3,\ 6e^5-ke^2c^3),\\
B&=(kc,0,2kce).
\end{aligned}
\]

Rank is six whenever c is nonzero and A,B are independent. Dependence
would force H_c=H_e=0, since A2=H_c and A3-2e*A1=H_e. If c,e are
both nonzero, set U=c^3,V=e^3. The critical equations give U=kV/2 and
V^2=(k^2-4)/8. Substitution into H gives the nonzero constant

\[
\frac{124423}{153664}.
\]

The c=0 and e=0 cases separately have simple roots. Thus H is smooth
in characteristic zero, and the incidence rank on c nonzero is six.
This is an actual singular surface locus rather than a smooth
excess-dimensional component: after solving the six independent
equations, the remaining equation has transverse quadratic term
k*c*h^2, where h is the T coefficient of b. To check it, the linear
S^4*T^2 equation gives f=-2e*h for the T coefficient f of x, and the
quadratic S^3*T^3 term is k(f*g+2e*g*h+c*h^2)=k*c*h^2. The first-order
u0,u1 variations vanish. Hence the local dimension is two and the
three-dimensional tangent space is singular. Higher normal terms and
the normalization have not yet been computed.

The weighted closure

\[
c^6-kc^3e^3h^3+e^{12}+e^6h^6+h^{12}=0
\quad\text{in }\mathbf P(2,1,1)
\]

is smooth: the affine calculation applies at h nonzero, and at h=0
both c,e are nonzero and the c derivative is nonzero. It avoids the
ambient orbifold point. Adjunction gives omega=O(8), with
9+7+5+3+1=25 sections. Smoothness and positive intersection of distinct
weighted plane components give irreducibility. Its genus is therefore
25. Its six infinity points land in X=0; its twelve c=0 points land in
a=0. These overlaps do not transfer old local resolution bounds without
checking the actual transition charts.

The integer 124423 is divisible by 13. The off-hyperplane rank-five
representative in the census lies on this curve's singular reduction:
c=1,e=5, with H=H_c=H_e=0 modulo 13. It cannot lift **within this family**
to a characteristic-zero rank-five point. A census rank drop must not
be interpreted as a new characteristic-zero component without this check.

## 6. 108 exchange singularities above smooth norm points

Set r^6=s^6=-1, v^3=k*r*s^2 and take

\[
(X,x,y,a,b)=(S,0,T,rS,sT),\qquad u=vST.
\]

Then C=u^3. A seven-row norm minor is

\[
-\frac{81000}{343}\,r v^2(1+r^2s)^2.
\]

It is a unit: (r^2s)^6=-1, and
(1+r^2s)*sum_{j=0}^5(-r^2s)^j=2. Thus all 108 norm points are smooth
and have distinct norm roots. Nevertheless at (S,T,z)=(0,1,0), all
ambient partial derivatives of beta vanish. G and its full gradient
vanish, so the total exchange space is singular. These are genuine
characteristic-zero examples showing why resolving only the norm base
cannot complete the audit. No resolution or target H2,0 calculation
for these points is claimed here.

There are also 108 zero-norm Fermat lines in a=0, in the three pairings
(X,x)|(y,b), (X,y)|(x,b), and (X,b)|(x,y). Their exact ranks are all six.
They are disjoint from the 108 old X=0 zero-norm lines. The last 36
are the known V=0 ends of the coordinate family; the other 72 need to
be matched to actual existing charts or treated separately.

## 7. Coverage ledger after this audit

“Controlled” below means controlled on the displayed local model only.
The genus of a parameter curve is not a computed target H2,0 block.

| Stratum or family | Existing control | Remaining requirement |
| --- | --- | --- |
| Rank-seven norm, smooth exchange | All 72 forms regular by global adjunction | None locally; identify its global complement |
| Six old X=0 pair-cancellation families | Generic charts, normalization, residue orders | Match every special parameter and overlap |
| Old X=0 zero-norm Fermat lines | Rank-five/rank-six extractions | Other special endpoints, including rho=0,y=0 |
| Old pg=2 surfaces | Residue rank 36; target dimension 2 | Confirm no new global correction term |
| Old elliptic K3 block | Residue rank 18; target dimension 3; its parameter ends controlled | Preserve separation from older rational-elliptic tails |
| Genus-four exceptional curve and attached rational chain | Projective ends and chain closed | Do not reintroduce these as unresolved |
| Separate affine-line component eta=nu=0 | Every finite lambda | Its own lambda=infinity |
| Older rational-elliptic tails | Finite q charts and intrinsic rationality | Ambient q=infinity and extra G=0 attachment |
| Coordinate genus-34 boundary | Target residue rank 18; finite nodes and both V=0 ends controlled | Reconcile with global loci and overlaps |
| Coordinate-infinity K3 | All three ends and four I1 attachments controlled; target-free there | No new local task from this family |
| 24 genus-ten norm curves above | Generic rank table only | Normalize rank-drop curves; examine exchange and special points |
| Three genus-25 norm curves above | Exact embedding, rank six, transverse quadratic | Normalize and compute exchange geometry and target action |
| 108 a=0 zero-norm lines | Exact rank six; 36 known coordinate ends | Resolve or match other 72 |
| 108 exchange cusp points above | Smooth norm and singular total exchange proved | Resolve total-space singularities and compute target block |
| All other global components | Finite chart equations only | Saturated characteristic-zero component/coverage certificates |

The controlling older references are the
[weight-four criterion](norm-weight-four-residue-gate.md),
[genus-four tail closure](norm-genus4-tail-closure.md),
[coordinate completions](norm-coordinate-good-v-completion.md), and
[K3 attachment completion](norm-coordinate-k3-attachments.md).
The known 23-dimensional target block remains a conditional exclusion
input. The newly exposed families currently have **unknown** resolved
target contributions, not zero contributions.

## 8. Reproduction, limits, and credit

From the repository root:

```sh
g++ -O3 -std=c++17 research/cyclic-triple-residual/norm_global_census.cpp -o /tmp/norm-global-census
/tmp/norm-global-census > /tmp/norm-global-census.json
cmp /tmp/norm-global-census.json research/cyclic-triple-residual/norm-global-census.json
python research/cyclic-triple-residual/norm_global_bad_locus.py
```

The [census](norm-global-census.json) and
[exact audit](norm-global-bad-locus.json) record scope and representatives.
The Python script verifies the protected instance SHA256 before work.
These are exact computer-algebra checks and mathematical arguments, not
Lean kernel checks. No solve manifest or solution theorem is supplied.

The calculations use classical adjunction, Jacobian rank criteria,
Fermat curve geometry, and Buchberger's Groebner-basis method. The
adjunction/fundamental-class input is recorded by the
[Stacks Project, Tag 0E9Z](https://stacks.math.columbia.edu/tag/0E9Z);
plane-curve genus is treated in
[Tag 0BYA](https://stacks.math.columbia.edu/tag/0BYA).
The target-specific families and checks here were prepared with OpenAI
Codex assistance for `hodgepodgeconjecture`, building on the linked
research checkpoints. No originality claim beyond this repository audit
is intended.

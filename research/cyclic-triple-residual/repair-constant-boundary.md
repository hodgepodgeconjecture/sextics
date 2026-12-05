# Boundary jets for the three-component repair equation

Research checkpoint, 2026-11-30, prepared by OpenAI Codex for
`hodgepodgeconjecture`. This analyzes a boundary of the new curve with xi
and Delta fixed. It is different from the older curve with K and L fixed.
The result is an exact local algebraic argument with symbolic checks;
it is not Lean-formalized and does not construct a global rational current.

## Result

For generic nonzero xi and finite Delta, the repair curve has exactly
288 branches on the constant-cubic boundary open set with finite,
nonzero K and w. In a specified rational motion chart, its repair
differential has a zero of **exact order 17** at each branch. A rational
primitive, if one exists, must be regular there and have the prescribed
order-18 jet given below.

The count is restricted to this boundary open set. It does not include
K=0, w=0, K at infinity, other boundary families, or interior critical
points of the projection. No genus or global exactness conclusion follows.

## The global pencils and their base locus

The projective line-incidence model M on Gr(2,5) is described in
`strategy-reassessment.md`. A point consists of a line and a binary cubic
Z satisfying the unchanged weighted equation H=0. Put
\[
p=X_1\wedge Y_1,\qquad q=Y_0\wedge Y_1.
\]
On p nonzero, the unique endpoint Y1=0 has coordinate xi=q/p.
The binary cubic discriminant is a section of the sixth power of the
Pluecker line bundle, and the normalized discriminant is Delta_raw/p^6.
Thus fixing xi=xi0 and Delta=delta means
\[
q-\xi_0p=0,\qquad \Delta_{\rm raw}-\delta p^6=0,
\]
followed by closure from p nonzero. In local equations this closure
requires saturation by p. Simply intersecting the displayed divisors
retains fixed boundary components and cannot justify a genus calculation.

For example, a constant-cubic line in Y1=0 has p=q=Delta_raw=0 and
belongs to the base locus of both pencils. The calculation below resolves
which branches of the moving fiber actually approach this family.
The script checks the endpoint ratio and discriminant covariance under
shear, interchange, and diagonal changes of binary coordinates.

## A degree-eight selector

Use the established local model from `finite-boundary.md`:
\[
X_0=K+bt,\quad X_1=1,\quad Y_2=L+t,\quad Y_1=ht,
\quad Y_0=\rho L+x+(\rho+u)t,\qquad \rho^6=-1.
\]
The parameter u in this display is a slope perturbation. Write
\(\kappa=5/7\) and \(d=\kappa^2-4=-171/49\). At b=0,
\[
x=u=h=0,\qquad w^2=dK^6-4,\qquad Z=(w-\kappa K^3)/2.
\]
The unit local Jacobian gives
\[
h=H_4b^4+O(b^5),\qquad x=X_5b^5+O(b^6),\qquad u=O(b^6).
\]
This anchored parameter space resolves part of the pencil base locus:
at b=0 different L values describe different marked endpoints on the
same underlying constant-cubic line. It need not be an etale chart on
the unmarked line space at that boundary.

Introduce a different variable
\[
v=7w/K^3,\qquad K^6=-196/(v^2+171).
\]
Let C(K,w) be the coefficient of b^6 in Delta_raw. Direct expansion gives
\[
C(K,w)=K^6 f(v),\qquad
f(v)=-\frac{675(v^2+171)^2P(v)}{153664v^{10}},
\]
where
\[
\begin{aligned}
P(v)={}&4v^8+2736v^7+474012v^6-1052676v^5\\
 &+275537943v^4-1350056970v^3+48602050920v^2\\
 &-323203638618v+623321303049.
\end{aligned}
\]
The leading coefficients simplify to
\[
\rho H_4=-\frac{513(v^2+171)(4v^4+4617v^2+789507)}{112v^6},
\]
\[
\frac{\rho^5X_5}{K}
=\frac{171(v^2+171)(v^2+513)(16v^4-1539v^2-789507)}{784v^8}.
\]
Exact polynomial gcds show that P is squarefree and is coprime to v,
v^2+171, and the two displayed coefficient numerators. Consequently
all eight roots give nonzero w,K,H4,X5.

Along the boundary, v_K=588/(v K^7). At a root of P,
\[
C_K=588f'(v)/(vK)\ne0.
\]
Here and below a K derivative on the boundary follows its chosen smooth
w branch. Define
\[
A(K)=C(K,w(K))/H_4(K)^6.
\]
At the selected point, A=0 and A_K is nonzero.

## Saturation and the branch count

First fix xi. The equation xi=rho L+x solves uniquely for L near
L=xi/rho. In these coordinates,
\[
\Delta=b^{-18}\bigl(A(K)+O(b)\bigr).
\]
Equivalently, divide Delta_raw-delta h^6 by b^6 before setting b=0.
The resulting equation has initial term C(K,w), with nonzero K derivative
at every selected root. The implicit function theorem therefore gives
one smooth branch K=K(b;xi,delta) at each root, and h is nonzero for
nonzero b. These are actual branches of the moving fiber, not the fixed
base component removed by saturation.

There are six choices of rho, eight choices of v, and six distinct
solutions for K at each v; w=vK^3/7 is then determined. This gives
6*8*6=288 branches in the stated open set. Conversely, finite Delta in
this chart forces C=0. The other factor v^2+171 in C cannot vanish at
finite K, so this list exhausts that open set.

## Volume and the correct source derivative

Write the fixed fiber value as delta. On the punctured local chart use
coordinates (xi,delta,b), and define the volume density R by
\[
dK\wedge dL\wedge dz=R\,d\xi\wedge d\delta\wedge db.
\]
The endpoint equation implies
\[
dK\wedge dL\wedge dz
=-\frac{6\xi^5}{w}\,dK\wedge dL\wedge d\xi.
\]
Since L_b=-5X5 b^4/rho+O(b^5) at fixed xi,K, while
K_delta=b^18/A_K+O(b^19), it follows that
\[
R=\frac{30\xi^5X_5}{\rho w A_K}b^{22}+O(b^{23}).
\]
In particular, the cross-gradient field W has W(b)=1/R. It has a pole
here, so the earlier regular-overlap lemma alone does not cover these
points.

Let a=xi_s=K^3/(6xi^2) and c=Delta_s, where s denotes the actual
source H-sX0^3Y0^3 **at fixed endpoints K,L,z**. The earlier boundary
calculation instead gives, at fixed K,L,b,
\[
x_s=O(b^2),\qquad h_s=O(b),\qquad (\Delta_{\rm raw})_s=O(b^3).
\]
The last bound follows from the coefficient weights (0,1,2,3) of Z and
regularity of their source derivatives. These bounds do not permit us
to identify the two source derivatives. To keep z fixed, one must add
\[
b_s=\frac{a-x_s|_{K,L,b}}{x_b|_{K,L}}
=\frac{a}{5X_5}b^{-4}+O(b^{-3}).
\]
At generic K near the selected root,
\[
\Delta_b|_{K,L}=-18A(K)b^{-19}+O(b^{-18}).
\]
The source derivative at fixed b is only O(b^-21), and hence the leading
term at fixed endpoints is
\[
c=-\frac{18A(K)a}{5X_5}b^{-23}+O(b^{-22}).
\]
These Laurent expressions are taken in the neighborhood before restricting
K to the selected branch. After restriction A(K(b))=O(b), c is at worst
O(b^-22). Omitting the b_s term would give the wrong leading order.

## Exact order of the repair differential

Choose the rational particular motion V0 satisfying
\[
V^0\xi=a,\qquad V^0\Delta=c,\qquad V^0b=0.
\]
Here b is the rational ratio of the old X0 and Y2 direction slopes,
so this is one rational motion chart on the incidence field. Such a motion
exists by the inverse Jacobian.
With F0=K^3/(2xi^3), the equation W(g)=F0-div(V0) becomes
\[
dg=\omega,\qquad
\omega=\left(RF_0-\partial_\xi(Ra)-\partial_\delta(Rc)\right)db.
\]
All derivatives on the right hold b fixed. This is the ordinary
divergence formula in the displayed volume coordinates; no Kummer
connection term has been dropped.

Before restricting K to the fiber, multiplication of the leading terms
gives
\[
Rc=-\frac{18\xi^3 K^3 A(K)}{\rho w A_K}b^{-1}+O(1).
\]
At fixed xi,b, partial_delta=(Delta_K)^(-1) partial_K adds 18 to
these b-orders. At A=0,
\[
\partial_K\left(\frac{K^3 A}{w A_K}\right)=K^3/w.
\]
Also partial_xi at fixed delta,b preserves b-orders: its correction to
partial_xi at fixed K,b is -(Delta_xi/Delta_K)partial_K, with a regular
coefficient. Therefore RF0 and partial_xi(Ra) have order at least 22,
whereas
\[
\boxed{\omega=
\frac{18\xi^3 K^3}{\rho w A_K}b^{17}\,db+O(b^{18})\,db.}
\]
The displayed coefficient is nonzero. This proves exact order 17, not
just a lower bound. Any rational solution must have
\[
\boxed{g=g_0+\frac{\xi^3K^3}{\rho w A_K}b^{18}+O(b^{19}).}
\]
The boundary quantities in these coefficients are evaluated at b=0;
g0 is unrestricted by this local calculation. In another motion chart,
the differentials differ by an exact rational differential, as proved in
`motion-chart-gluing.md`. The residue is still zero, but the displayed
primitive jet applies to the specified V0 with V0 b=0.

## Checks, limitations, and next step

Run:

```sh
python3 research/cyclic-triple-residual/repair_constant_boundary.py
```

The script reruns the protected-target and source binding in the earlier
constant-cubic model, checks the new coefficient identities against that
model, factors the selector, verifies all required coprimalities, and
checks the leading-term products and coordinate-covariance identities.
Its order table records consequences of the local proof above; it is not
an independent global integration computation. The JSON report includes
the equations, branch count, exact order, and primitive jet.

There is also a simple exclusion on the translated-cubic family from
`finite-boundary.md`: its raw discriminant is -27*kappa^2*w^2/16.
Since p=h vanishes there, a fiber with finite normalized Delta can meet
that boundary only where w=0 (equivalently L^6=-1). Thus its generic
w-nonzero points do not supply additional boundary branches of this
repair curve. The w=0 stratum is not resolved here.

These conditions can constrain a rational primitive once the remaining
boundary and pole bounds are known. They do not yet define a complete
Riemann--Roch problem. In particular K=0, w=0, other line-chart boundaries,
and singularities of the fixed-xi, fixed-Delta projection still require
analysis. The full three-component equation also permits currents outside
the source-matching ansatz used here.

This work uses the accepted companion incidence construction and seed due
to `rbajaj5`, the existing source reduction, and the earlier boundary
calculations credited in README.md. The local implicit-function,
divergence, and valuation arguments are standard. No protected file,
Lean theorem, discussion post, or PR is changed by this checkpoint.

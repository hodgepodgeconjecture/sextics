# A support obstruction for the rank-one equation

**Result for review over $\mathbb C$.** For [equation (1)](cyclic-prym.md) there is no solution with all four coefficients regular on the affine open $f\ne0$. This allows **arbitrary pole orders** and arbitrary growth at infinity. More generally, at the protected member no nonzero combination of the [41 graph right sides](cyclic-prym-graphs.md) has a primitive whose finite poles lie on a finite union of

* $f=(p-b)(m-p)^2D^5=0$,
* $\ell=0$ or any affine hyperplanes in $(r,c,d)$,
* $n=c^6+d^6=t$ for $t=1/27$ or any of the regular levels specified in Section 4.

In particular $n=0$ is allowed, being a union of hyperplanes. The regular levels contain a nonempty Zariski open in the parameter line. No bound on the number of allowed factors is needed. This leaves the unrestricted rational problem open.

The key point is to take the first variation **before** removing the ramification. At a crossing the separate Kummer characters prevent a loss of cohomology. At the cusp one cannot assume this. Instead we exclude the whole level of the cusp by an invariant-cycle argument on the original fourfold. The [replay](cyclic_prym_support.py) checks the polynomial, face and rank calculations. The geometric proof was prepared with OpenAI Codex assistance and has no Lean verification.

## 1. The crossings and one simultaneous variation

Use $s=w^6$ in the $v=1$ chart as in the [finite traces](cyclic-prym-traces.md). Write $X$ for the protected sextic. For now remove from the $(r,c,d)$ base the listed extra pole divisors, including $\ell=0$, $n=0,1/27$. Also remove the singular loci of the two surfaces
$$
                     D(b,n)=0,\qquad D(m,n)=0 .
$$
These loci have codimension at least two. As polynomials in $r$ the two equations have degree eighteen and nonzero constant leading coefficients. At $c=d=1$ their discriminants reduce to $97,1$ respectively modulo 101. Thus both are squarefree. Over the remaining base $S$ the divisors $p-b=0,m-p=0,D=0$ in $S\times\mathbb A^1_p$ have simple normal crossings. Indeed the graphs are disjoint, the roots of $D$ are simple, and the restrictions of $D$ to the graphs have smooth zero loci.

Use the simultaneous root cover
$$
                 x_1^6=p-b,\qquad x_2^6=m-p,\qquad x_3^6=D,
                 \qquad Y=x_1 x_2^2 x_3^5 .
$$
It is smooth. On its cohomology, restriction away from the three branch divisors is injective in the character of $1/Y$. In fact the rotation in any one of the vanishing coordinates fixes that stratum pointwise and acts trivially on its complex Thom class. Its character on $1/Y$ is nontrivial for **each** of the three coordinates. Purity and localization, removing the smooth divisors successively, give the assertion. This argument also covers crossings of the $1$ and $5$ exponents, even though their sum is six. Keeping separate roots avoids inferring nonresonance from that sum.

Take a complex linear combination $N$ of the 41 labels. Suppress its dependence on the base and put
$$
             w^3N=A_1s+A_2s^2+A_3s^3+(J_1s+J_2s^2)T^3 .
$$
We vary the fiber equation by $\epsilon w^3N$. To stay in the cubic family to first order, put $h=-2J_2/\ell$, $s=\sigma/(1+\epsilon h\sigma)$ and $T=W/(1+\epsilon h\sigma)^{1/2}$. Multiply the equation by $(1+\epsilon h\sigma)^3$. As in [the plane calculation](cyclic-prym-plane.md#the-first-variation-with-a-quadratic-term), the coefficient changes starting at $C=1$ are
$$
 \dot C=A_1+3h,\quad \dot m=A_2+2h,\quad
 \dot n=A_3+mh,\quad \dot\ell=J_1,\qquad
 \frac{ds}{F_{\epsilon,T}}=
    \frac{(1+\epsilon h\sigma/2)\,d\sigma}{F_{\rm new,W}}
       \pmod{\epsilon^2}.
$$
The differential identity is relative to the base. For the following argument extend these first jets by **linear** changes of the four coefficients and the affine numerator. We only use the first infinitesimal neighborhood, so higher coefficients are immaterial.

Let $\nu=dr\wedge dc\wedge dd$. In the notation $U,V,W$ of [the table](cyclic-prym-graphs.md), with $W$ there denoting a quadratic polynomial in $p$, use on the varying root cover the relative top form over the parameter
$$
                 \Omega_Y=\nu\wedge (U+\epsilon hV/2)\,dp/Y .
$$
Use the varying $C,\ell,m,n$ also in $U,V,b,D$ and the three root equations. This is regular, since at a crossing the pullback of the base volume $\nu\wedge dp$ gains a factor $x_i^5$ for each vanishing root. We work on the smooth relative open containing the central fiber. On the curve side take the corresponding top form
$$
                 \Omega_C=\nu\wedge
                 (1+\epsilon h\sigma/2)\,d\sigma/F_{\rm new,W}.
$$
It extends by hypersurface residue through $F_{\rm new,W}=0$ on the smooth locus. The central chart with $\sigma\ne0$ is smooth by the étale cover $w^6=\sigma$ from the smooth chart of $X$.

On the unramified open use the product chart $x_i\mapsto x_i(1+\epsilon\dot g_i/(6g_i))$ for the varying radicands $g_i=x_i^6$ at the center. The first derivative of $\Omega_Y$ holding $r,c,d,p$ fixed is the graph right side times $\nu\wedge dp/Y$ modulo regular exact forms there. Indeed the $A_i,J_1$ terms are the first four rows of the table. For the last row the extra coefficient after discarding the $p$ derivative of $h(3W+mV)/Y$ is
$$
 h\left(\frac{(3W+2U+mV)\Lambda}{6}+\frac V2\right)
       =-\frac{\ell J_2 V}{12(p-b)} .
$$
The full discarded numerator is $A_1W+A_3V+h(3W+mV)$. Here $C=1$, $3W+2U+pV=0$ and $\Lambda=1/(p-b)+2/(p-m)$. Thus a primitive on the stated pole set makes this first derivative cohomologically zero on the unramified open. The injectivity just proved makes the intrinsic first variation zero on the entire smooth root cover over $S$.

## 2. Why the variation passes through ramification

We give details because a field identity by itself would allow new poles in the trace of a primitive. For a smooth one-parameter family $Z$ let $Z_1$ denote its restriction to $E=\mathbb C[\epsilon]/(\epsilon^2)$ and $Z_0$ its central fiber. The first variation used here is the connecting map of complexes
$$
 0\longrightarrow\Omega^{\bullet-1}_{Z_0/\mathbb C}
   \xrightarrow{d\epsilon\wedge}\Omega^\bullet_{Z_1/\mathbb C}
   \longrightarrow\Omega^\bullet_{Z_1/E}\longrightarrow0
$$
with the shifted differential on the left. This is exact in smooth coordinates since $\epsilon\,d\epsilon=0$. In a product trivialization it differentiates relative forms at zero. It is compatible with restriction, and vanishing means precisely that the relative class lifts to absolute de Rham hypercohomology on $Z_1$. No properness of these opens is required.

Normalize $C$ as in [the graph calculation](cyclic-prym-graphs.md#derivation) and take the reverse polynomial $P$ in [(3) of the finite traces](cyclic-prym-traces.md#the-two-algebras). In detail, replace $s$ by $\sigma$, $T$ by the new fiber coordinate, and use the cubic $B=1+C\sigma+p\sigma^2+n\sigma^3$. Its covariants are
$$
 H=(p^2-3Cn)\sigma^2+(Cp-9n)\sigma+C^2-3p,
 \qquad J=2B_\sigma H-3BH_\sigma .
$$
Under normalization these become $H/C^2,J/C^3$. Multiplying the normalized polynomial by $C^8$ gives $4z^2(p-b)H^3-27(m-p)DB^3$, where $z$ is the cube of the new fiber coordinate. Its central leading coefficient in $p$ is
$$
                     4s^6(T^6-27).
$$
On the curve side keep $s\ne0,T^6\ne27$ and invert the varying leading coefficient and normalization units near the central fiber. The polynomial now gives a finite algebra. In its generic field factors use the formula for $Y$ from the reverse trace, undoing the normalization, and adjoin all choices of $x_2,x_3$. Then $x_1=Y/(x_2^2x_3^5)$ is integral as well. Take the normalization of the curve-side total space in this product of fields, finite since we are of finite type over $\mathbb C$. It maps to the simultaneous root cover by the integral coordinate equations, including where the rational formulas initially have indeterminacies. On the first neighborhood the image is in its smooth relative open because this holds on the central fiber. Equivalently one can shrink the total curve side by the closed image of the bad locus under the finite map. Generic degrees and trace identities persist by the central nonvanishings in the finite trace calculation.

For a finite dominant map from a normal variety to a smooth one in characteristic zero, field trace on differentials takes regular Kähler forms to regular forms on the smooth target. For example, pass to a common finite normal closure. The pullback of the trace is the sum of the conjugate pullbacks, regular in codimension one. A pole downstairs would still be a pole upstairs. At a general point above a divisor with uniformizer $t$ downstairs one has $t=u^e$ after extracting a unit étale locally, with separable residue field extension. In tangential coordinates coefficients of terms containing $dt$ gain only $e-1$ orders, and other terms gain none, while any pole costs at least $e$. Regularity downstairs follows by local freeness. This proof applies to all degrees, and the traces commute with exterior derivative by the field calculation.

Use this sheaf trace on the **total space**. It commutes with multiplication by $\epsilon$ and wedging with $d\epsilon$, so it descends modulo $(\epsilon^2,\epsilon\,d\epsilon)$ to absolute forms on the first neighborhood, and also to the relative quotient. Pullback and this trace act on hypercohomology since the forward projection is finite and its pushforward on quasi-coherent terms has no higher direct images. In particular an absolute lift on the root side gives an absolute lift of its relative trace on the curve side. This avoids any assumption of smoothness or étaleness of the incidence over a crossing.

The relative trace is $36\cdot(36/\rho)\Omega_C$ by the reverse trace, with the first 36 counting the two extra sixth roots and $\rho^6=-432$. Equality of the regular relative forms follows from generic equality on the smooth total curve side. Hence the first variation of $\Omega_C$ vanishes.

Pull this calculation back along $w^6=s$ and undo the first-order coordinate change. The sixth root of the changing unit with prescribed constant term exists to first order. Up to orientation the resulting form is the relative residue of
$$
       \frac{6\,du\wedge dT\wedge dx\wedge dy\wedge dw}
            {w^3(F+\epsilon w^3 N)} .
$$
The Jacobian is $w^8$ and $ds=6w^5dw$, giving the factor $6/w^3$. Its first variation, with a consistent choice of sign, is the restriction of $-6\operatorname{Res}_X(N\Omega/F^2)$ in the affine chart. Indeed residue commutes with this variation up to the common sign convention. One can take the exact sequence above also for logarithmic forms along the smooth moving hypersurface, using the normal coordinate $F+\epsilon w^3 N$. Taking its log residue gives the sequence for the hypersurface with the degree shift. On the complement one may calculate in the original coordinates by differentiating the displayed fraction, since the infinitesimal complement is constant. Logarithmic forms compute that complement by the smooth-divisor pole reduction, also in relative coordinates over $E$ by the same integration of higher normal powers. These arguments use the [residue convention of Chapter 1](../../docs/01-certificates.md).

We have obtained vanishing on $X$ away from the preimages of the deleted base loci, the chart hyperplanes and $T^6=27v^6$. A deleted codimension-two base locus stays of codimension at least two there because the affine fiber equation is monic in $T$. No divisor over $D(b,n)=0$ or $D(m,n)=0$ has been removed wholesale.

## 3. The cubic and hyperplane supports on the sextic

The 41 residues are independent classes of type $(3,1)$, by the box basis at Fermat modulo five, smoothness and Griffiths reduction as in [the quartic support argument](cyclic-quartic-support.md#the-link-between-supports-and-the-tests). The volume character excludes a $(4,0)$ term. By [Gysin support](../../docs/03-geometric-support.md#31-divisor-support-and-its-source), in type $(3,1)$ a finite union contributes the sum of the images from holomorphic two-forms on resolutions of its divisors. Codimension at least two adds nothing in this type. We may project each image to the protected character, grouping translates when needed.

The chart hyperplanes and the six hyperplanes $T=\lambda v$ with $\lambda^6=27$ give smooth sections. For the latter, reduce at five with the coefficient $1+27$ a unit. These sections have no holomorphic two-forms. For $\ell$ and the affine linear factors the homogeneous equations are
$$
 E_0=u^3+uyw+vxy,\qquad
 E_{\mathbf z}=z_0w^3+z_1uv w+z_2xv^2+z_3yv^2,\quad \mathbf z\ne0.
$$
Each defines a stable divisor for the diagonal group. If a nonzero combination of the labels were supported on one such cubic, the [prescribed-support theorem](../../docs/01-certificates.md#prescribed-support-and-pole-multiplicity) at $q=1$ would imply that multiplication by the cubic kills that combination in the Jacobian ring. This uses the version without a parity requirement and the fact that a multiple of the reduced equation also works.

In degree nine take the columns of the partials of $7F$ times quartics in the required weight. For $E_0$ the 77 Jacobian columns and 41 products are jointly independent modulo 101. For the second system the 76 Jacobian columns are independent. In their quotient let $M_i$ be the matrices of the four monomial multipliers. For degree $d\ge1$ require 41-vectors $b_\nu$ indexed by $|\nu|=d$ to satisfy
$$
                \sum_i M_i b_{\mu+e_i}=0\qquad(|\mu|=d-1).
$$
The solution dimensions at 101 in degrees one through seven are
$$
                        75,\ 71,\ 40,\ 11,\ 6,\ 3,\ 0 .
$$
The replay builds four overlapping copies at each step and checks the original equations on the reconstructed arrays. Agreement on overlaps is necessary and sufficient. Full column rank of the degree-seven system lifts over the localization at 101 by choosing a unit minor for the Jacobian columns. A nonzero kernel vector $b$ for a multiplier over $\mathbb C$ would give $b_\nu=\mathbf z^\nu b$, a contradiction. This also handles all components of $n=0$.

## 4. Why even the cusp level cannot supply support

On $v=1$ use the torus coordinates $u,T,w,c=x/w^3,d=y/w^3$. Call $t\ne0$ regular here if the two Laurent polynomials
$$
\begin{aligned}
 G_t&=c^6+d^6-t,\\
 F_t&=1+w^6+t w^{18}+u^6+T^6\\
    &\quad+k(u^3T^3+udw^4T^3+cdw^6T^3+u^3cdw^6+u^2cdw^8+ud^3w^{10})
\end{aligned}
$$
cut out a smooth complete intersection on every common initial system, including weight zero. Empty intersections are allowed. Here $k=5/7$. These are the equations of the $n$-level on the torus, after substituting $n=t$ in $F$.

Here is the geometric consequence. Take a smooth projective toric refinement of the two normal fans, also refining the fan giving the original projective coordinates. On every orbit, dividing the equations by their face monomials gives the initial system. Independence of the two differentials there implies relative smoothness and transversality to the orbit, since the initial equations factor through its torus after division. Thus the simultaneous closures are smooth proper over an open of the parameter line about each regular level. There are no extra components confined to an orbit, by the same local coordinates. The rank-drop locus of the two relative logarithmic differentials along the toric boundary is closed on the proper common zero scheme. The log differentials in a boundary chart restrict in rank to the differentials along the orbit. Thus the transversality conditions hold on an open set of levels. The total family is birational to $X$ by forgetting $t$ on the torus, and the toric projection gives a morphism to $X$. A smooth projective compactification of the total family has $H^{2,0}=0$ by birational invariance and weak Lefschetz on $X$.

For a smooth compact fiber $Z_t$, the restriction of a degree-four class of $X$ is monodromy invariant. Cup product by a relative ample class identifies $H^2(Z_t)$ with $H^4(Z_t)$ by hard Lefschetz, equivariantly for monodromy. By [Deligne, *Théorie de Hodge II*, Theorem 4.1.1(ii), p. 40](https://www.numdam.org/item/PMIHES_1971__40__5_0/), the invariants in $H^2$ come from the smooth compactification of the total space. The base here is smooth and separated, the family smooth and proper. Hence the invariant $H^4$ is of type $(2,2)$. By the projection formula the pushforward of $H^{2,0}(Z_t)$ to $H^{3,1}(X)$ is zero. This works component by component since the fiber is smooth. It handles all divisorial closures on the torus, and any lost coordinate sections have already been handled.

### Checking $t=1/27$

We use minima for initial weights. If the weights of $c,d$ are nonnegative, an initial system with solutions has at least one of them zero. In the variables $u,T,w$ the exponents are in the simplex with vertices $1,u^6,T^6,w^{18}$, where we label vertices by monomials. Apart from $u^3T^3$, every mixed monomial has weighted degree strictly less than eighteen for weights $(3,3,1)$. Consequently if the minimum on this simplex is negative, only the top face and its subfaces can contribute. The only mixed term there is $ku^3T^3$, and $k^2\ne4$. If the minimum is zero and the weight of $w$ is positive, only a constant and terms in $u,T$ remain, again smooth or empty on the torus. In both cases $G_t$ is independent of these surviving variables.

In the remaining case $w$ has weight zero. Put any of $u,T,c,d$ of strictly positive weight equal to zero. Use $r=u/w^2,s=w^6$. If $T$ is present, stationarity in $T$ requires $2T^3=-\ell s$, so completing the square leaves $1+s+bs^2+ts^3$. If absent use $m$ instead of $b$. A singular point needs a multiple root in $s$, so the corresponding coefficient $q=b$ or $m$ must satisfy
$$
                 27D(q,1/27)=-(3q-1)^2(12q+5)=0 .
$$
It must also be stationary in the surviving $r$ and along the surviving $G_t$ curve.

For $q_0=1/3,-5/12$ and $q=m,b$ the replay forms
$$
       R(d)=\operatorname{Res}_c(c^6+d^6-t,\operatorname{disc}_r(q-q_0)).
$$
The degree and constant modulo 101 in that order are $(114,100),(120,6),(114,14),(120,17)$. The degrees do not drop and all four polynomials are squarefree modulo 101, hence over $\mathbb C$. This rules out stationarity with all three variables. Indeed the sextic in $r$ has constant nonzero leading coefficient. At a multiple root where the tangent derivative on the smooth $G_t$ curve also vanishes, its discriminant has a zero of order at least two on that curve. For a single double root this follows by lifting off the coprime factors and completing the square. For higher multiplicity or two double roots the Sylvester matrix already has corank at least two. Taking the norm down to $d$ adds the orders of zeros over a point, giving a repeated root of $R$.

For either omitted $c$ or omitted $d$ the univariate discriminants have no common root with the remaining sixth-power equation, as checked separately. If $r$ is absent, $m=0$ and $b=-k^2c^2d^2/4$. Nonzero critical values then require $c^6=d^6=t/2$, and neither $q_0^3$ equals $(-k^2/4)^3(t/2)^2$.

Finally negative weight in $c$ or $d$ requires equal negative weights for both. Set $c=\lambda d$, $\lambda^6=-1$, on the initial torus. The terms of $F_t$ in displayed order have indices $0,\ldots,10$. The replay enumerates the 38 faces with at least two terms exposed by weights with negative $d$ coordinate, using the four exponents of $u,T,w,d$. Affinely independent exponent sets give no singular zero by logarithmic differentiation. The ten dependent sets have the following forms.

* $\{0,1,2\}$ with any subset of $\{7,10\}$. An extra term is detected by the $T$ or $u$ derivative. With no extra term $1+s+ts^3$ is separable since $4+27t\ne0$.
* $\{3,4,5\}$ with optionally $\{7,8\}$ together and optionally one of $0,2$. Without the pair use $k^2\ne4$. With the pair the $d$ derivative forces $u^3+T^3=0$, and subtracting the derivatives in $u^3,T^3$ forces $(2-k)(u^3-T^3)=0$.

The facets are found from four affinely independent exponents by exact linear algebra. Every desired face lies in a facet with negative last coordinate of its inward normal, since the normal cone is generated by its facet normals. Intersecting with the other facets gives the list. This completes the regularity check at the cusp level.

## 5. Scope and verification

The support contradiction proves the stated independence on the open. A solution using other divisors need not restrict to a regular primitive there. In particular the argument excludes polynomial logarithmic corrections to the trial current, even with further arbitrary powers of the listed factors. It gives no unrestricted impossibility statement.

From the repository root, in addition to the [trace](cyclic-prym-traces.md#verification), [plane](cyclic-prym-plane.md#replay) and [graph](cyclic-prym-graphs.md#verification) checks, run

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B research/cyclic-triple-residual/cyclic_prym_support.py
~~~

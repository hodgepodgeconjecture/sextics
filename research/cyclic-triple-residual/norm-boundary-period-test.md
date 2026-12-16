# The genus-25 boundary determines the mixed two-forms on its exchange component

On every irreducible norm-line surface containing one of the three previously normalized genus-25 germs, **every holomorphic two-form on a smooth projective model of the exchange threefold comes from the parameter surface**. In particular the five protected-character forms on the genus-25 boundary and the three on its attached elliptic products have zero restriction image from the threefold. The proof works in characteristic zero and in every character. It uses a curve on which the elliptic period varies, so unresolved fibers elsewhere on the same component do not enter the argument.

The protected instance is the fixed sextic with source $X_0^3Y_0^3$ and $q=1$. The [exact replay](norm_boundary_period_test.py) reads the hash-checked instance through the existing norm module. The local normalization, including the chart at the attachment to each elliptic product, is as in the [genus-25](norm-new-family-normalizations.md) and [shared-junction](norm-shared-junction.md) calculations.

## A restriction test using two periods

Let a smooth projective threefold model fiber generically in smooth genus-one curves over a smooth surface. Work analytically over a simply connected smooth-family open set. For a holomorphic two-form $\sigma$, integration over a flat basis of fiber one-cycles gives two holomorphic base one-forms $\theta_1,\theta_2$. Concretely, lift a base tangent vector, contract it with $\sigma$, and integrate the resulting holomorphic fiber differential. The fiber has dimension one, so the result is independent of the lift. These one-forms are closed. Indeed $d\sigma=0$ by compact Kählerness, and integration along a locally transported loop commutes with exterior differentiation by Stokes. The argument needs no section of the genus-one fibration. If the chosen resolution modifies any smooth fibers, use birational invariance of holomorphic forms to work on the smooth-family model there.

The fiber differentials form a line. Normalizing its first period to one gives $\theta_2=\tau\theta_1$, with $\tau$ the second period. Closedness gives $d\tau\wedge\theta_1=0$. At a nondegenerate critical point of $\tau$ on the base surface, linearize this identity. The Hessian is invertible, so $\theta_1$ at that point wedges to zero with every cotangent vector. Hence $\theta_1=0$ there. At a regular point of $\tau$, local coordinates $(\tau,s)$ instead give $\theta_1=f(\tau)d\tau$, since $\theta_1$ is closed. This last fact propagates vanishing from a nonconstant-period boundary curve to an open subset of the threefold.

## Ninety nondegenerate critical points on each norm copy

Use the normalized genus-25 chart with boundary $t=0$, parameter $e$ and curve equation
$$
H(c,e)=c^6-kc^3e^3+e^{12}+e^6+1=0,\qquad k=5/7.
$$
Write $m=ce$, $V=e^6$. Then $H_0=m^6-km^3V+V^3+V^2+V=0$. The limiting cubic is $z^3-3vT^2z+A S^3+P S^2T=0$, with $v^3=1$, $A=k(1+m)$ and $P=-kme$. Up to second order the only additional binary coefficient is $QST^2$. Projection from $(S,T,z)=(0,1,0)$ gives the binary quartic $P^2-4(l^3+A)(Q-3vl)$ using $l=z/S$. For the classical quartic invariants $I,J$ use $R=J^2/I^3$. On $Q=0$,
$$
 R=729v^3 A^4/P^6 .
$$
Away from singular fibers and $I J=0$, this is a local moduli coordinate, since $j=6912/(4-R)$ and the period-to-$j$ map is unramified off $0,1728$. The points below all meet these conditions. For the quartic formulas see [Fisher, On binary quartics and the Cassels–Tate pairing, §2](https://www.dpmms.cam.ac.uk/~taf1000/papers/bq-ctp.pdf).

On the boundary $R$ is a nonzero constant times $(1+m)^4/(m^6V)$. Thus the critical equations are $H_0=0$ and
$$
 K=m(1+m)\partial_m H_0-2(m+3)V\partial_V H_0=0.
$$
Eliminating $V$ gives $m^6$ times a squarefree degree-15 polynomial. On this degree-15 factor the penultimate subresultant is linear in $V$ with unit leading coefficient. Substitution verifies both original equations. In this rational quotient algebra $m,1+m,V,\partial_VH_0,2m^3-kV,11m^3-kV$ are units, as are the fiber discriminant and the Jacobian of $(H_0,K)$. Thus there are 15 distinct simple critical points in $(m,V)$, each with six distinct lifts to $(c,e)$. The unit conditions place all of them inside the verified smooth normalization chart.

It matters that the critical points are nondegenerate on the **surface**. All first normal jets vanish along the curve. Put $c(t)=c+t^2h_2+O(t^3)$ with $e$ fixed. The protected norm equation at $T=0$ gives $H_c h_2=(6e^{10}-kc^3e)D$. The chart supplies $G=-kc/(11c^3-ke^3)$ and $D=(-6c^4/k+3ce^3)G$. Substitution in the protected exchange polynomial gives the coefficients of $t^2$,
$$
 A_2=keh_2,\qquad P_2=k(eG+Dc-e^2h_2),\qquad Q_2=-ke^2G .
$$
The norm quadratic has no correction at this order. The second-order change of $R$, divided by $R/(A P^2)$, is
$$
 4P^2 A_2-6AP P_2+9A^2 Q_2.
$$
After division by $e^4$ this is a unit on the entire degree-15 factor. Independently the determinant of the nine infinitesimal linear coordinate-change columns of the plane cubic augmented by this deformation is the same expression times $17496 A v^4$, in the replay's row ordering. The mixed tangent-normal derivative vanishes because the first normal derivative vanishes identically along the boundary. The tangential second derivative is nonzero by the critical-system Jacobian. Both eigen-directions of the Hessian are therefore nondegenerate, also for the local period $\tau$.

## Restriction, propagation and the protected image

On each genus-25 curve $B$, the compact exchange surface has canonical bundle pulled back from $\mathcal O_B(10)$. Equivalently $K_B=\mathcal O_B(8)$ and the fiber Hodge line is $\mathcal O_B(2)$. The six points of the hyperplane $h=0$ give $\deg\mathcal O_B(1)=6$, so the restriction of $\sigma$ is a section of a line of degree 60 on the smooth connected curve $B$. The restriction is holomorphic on the compact intrinsic model: resolve the graph of its rational map to the projective threefold and descend the holomorphic form by birational invariance on smooth surfaces. Its period vanishes at the 90 distinct smooth fibers above. A nonzero section of degree 60 cannot vanish there. This proves zero restriction for **all** holomorphic two-forms. There is also an independent linear check tailored to the target. After multiplying the five earlier basis coefficients by the unit $e$ at these points they become $(V,m,mV,m^2,m^3)$. Their evaluations have rank five over the rationals in the degree-15 algebra. The independent evaluation of all 36 compact basis monomials in the degree-90 algebra has block ranks $(6,7,5,6,7,5)$, totaling 36.

Now take a general point of $B$ where $d(\tau|_B)\ne0$. The formula $\theta_1=f(\tau)d\tau$ implies $f=0$ on an open disc, since $\theta_1|_B=0$. The mixed fiber component of $\sigma$ vanishes on an open set and hence generically on the entire irreducible exchange component. A horizontal two-form there is pulled back from a rational base two-form: over a smooth-family open set the fibers are proper and geometrically connected and $\pi_*\mathcal O=\mathcal O$. This base form is holomorphic on a smooth projective base model. To check a prime divisor of the base, resolve the map and choose a divisor above it dominating it. If the base form has order $a$ there and transverse ramification index is $b$, its pullback has order $ba+b-1$ in characteristic zero (the residue-field extension is separable). Holomorphic pullback forces $a\ge0$. The same argument applies after smooth base modification. Conversely holomorphic base forms pull back, giving equality.

The transverse attachment previously normalized at each of the six junctions places the elliptic product germs on the same local base component as the corresponding genus-25 curve. Pullback of a base two-form restricts to zero on a surface over a base curve. This rules out all three protected-character directions on those products as well. The [whole-plane-section cylinder](norm-line-cylinder-gate.md) kills the primitive image of base pullbacks. Hence these exchange components cannot produce the protected primitive class by this route. Their incidence image really has dimension three: on $S=1$ fixing $y=T$ and $e$, varying $t^2$ changes $(x,a,b)$ in direction $(D,h_2+GT,0)$, independent at a general point of the $e$ direction whose $b$ coefficient is one. This gives full rank off the boundary together with variation of $T$.

The proof applies to the components containing the three indicated genus-25 germs, which need not be globally distinct. Identification with the independent mod-11 norm-line seed, or with every component of the norm-line scheme, requires more information. There is no global exclusion of all norm lines here and the protected certificate is open.

Additional component tests are recorded in [Period witnesses on earlier boundary charts](norm-period-witnesses.md).

Run `python research/cyclic-triple-residual/norm_boundary_period_test.py` from the repository root. The calculation uses exact rational algebra. Prepared with OpenAI Codex assistance for the research branch.

# Components of toric fibers as families of curves

**Result for review over $\mathbb C$.** Take any of the [16 toric projections of curve genus at most six](cyclic-prym.md#exhaustion-at-small-genus) from the order-six quotient of the fixed sextic $X$. Let a surface parameterize curves in $X$ obtained by taking components of fibers of that projection, including after finite covers and with arbitrary integer multiplicities. Then the [integer cylinder test](cyclic-prym-intersections.md) gives
$$
                         m=0 .
$$
Even a locus of special fibers over a surface in the base does not give the required cylinder this way. This concerns the action on two-forms **from the parameter surface**. It leaves open a different source of two-forms on a resolution of the total threefold. For the [projection to $r,c,d$](cyclic-prym-vertical.md) there is already a stronger exclusion allowing all two-forms.

Outside loci cut out upstairs by equations of degree at most six, the geometric generic fiber downstairs over any base surface is integral. It includes nonreduced fibers. The [replay](cyclic_prym_toric_fibers.py) uses just two exact determinants in each of fourteen cases and two cubic tests. The test can be used without period calculations for other families. Prepared with OpenAI Codex assistance.

## Fiber equations

Let $\mathbb T$ be the dense torus of $\mathbb P^5$, $K$ the order-six group of weights $(2,0,0,3,3,1)$, and $q\colon\mathbb T/K\to T_3$ a torus quotient with two-dimensional connected kernel. We consider $q$ on $(X\cap\mathbb T)/K$, or the composite upstairs. Take a representative $Z=(u,v,T,x,y,w)$ with nonzero entries of a translate in the ambient torus. Put $c_m=[Z^m] (7F)$ and use the marked points $p_i$ in the [enumeration](cyclic_toric_curves.py), in record order. The fiber downstairs is the Laurent curve
$$
             f(s,t)=\sum_m c_m Z^m s^{j_1(m)}t^{j_2(m)}=0,
                     \qquad j(m)=\frac16\sum_i m_i p_i .
$$
The exponents are integral. The polygon $P$ is the convex hull of the $p_i$. For each exponent group with at least one term write $C_j(Z)$ for the coefficient sum, a homogeneous sextic. Every case has a singleton group, so $f$ never vanishes identically. Thus every nonempty fiber in the torus has dimension one.

Fix an integral surface $S\subset T_3$. The inverse image of $S$ on the torus of six coordinates is pure of codimension one by smoothness of the quotient. If a $C_j$ vanishes over its generic point, the pullback is in a sextic. More explicitly, each $C_j$ scales by a character under the full inverse image of the two-dimensional kernel, since its monomials have the same restriction. Hence its vanishing is independent of the lift. We may exclude all these loci. In particular the whole polygon remains and $f$ is a nonunit. Use the algebraic closure of the generic field of the surface, or an algebraically closed extension to accommodate a lift.

## A small linear test for geometric integrality

Use all lattice points of $P$ for each of two unknown Laurent polynomials $G,H$. Consider closed forms
$$
                 \frac{G\,d\log s+H\,d\log t}{f} .
$$
Write $N=\#(P\cap\mathbb Z^2)$. The matrix of closedness has $2N$ columns and rows indexed by the lattice points of $2P$. The contribution of $C_{(x,y)}$ from the pair of columns at $(u',v')$ goes to the row at $(u'+x,v'+y)$, with entries
$$
                         (y-v', u'-x)\,C_{(x,y)}.
$$
This follows by clearing $f^2$ in the exterior derivative. A nonzero minor of size $2N-3$ proves geometric integrality.

Indeed there are always three independent forms $d\log s,d\log t,d\log f$. If $f$ has at least two distinct prime factors in the Laurent ring, replace $d\log f$ by the logarithmic differentials of the factors. Their residues on the torus show independence from one another and the two torus forms. All numerators are supported in $P$ by additivity of Newton polytopes under products. If a factor $Q$ is repeated, also consider
$$
                             d(s^i t^j/Q)
$$
for a lattice point $(i,j)$ of its Newton polygon. This has a double pole along $Q$ and its numerator after multiplication by $f$ again lies in $P$, using $Q^2\mid f$. Each type of failure therefore gives kernel dimension at least four.

In the fourteen cases in the table take the two minors specified by the bit masks in the replay. Rows are in lexicographic order, columns in lexicographic order of the point with $G$ before $H$. Divide out the content monomial of each determinant. Here are the total degrees of the two-minor gcds over $\mathbb Q$ and the maximum degrees in factorizations of those gcds.

| Index in the enumeration, starting at zero | Minor size | Gcd degree | Largest factor degree |
|---|---:|---:|---:|
| 0 | 17 | 35 | 4 |
| 1 | 17 | 38 | 6 |
| 2 | 17 | 12 | 6 |
| 3 | 17 | 38 | 4 |
| 4 | 27 | 30 | 4 |
| 5 | 27 | 24 | 4 |
| 6 | 29 | 18 | 4 |
| 7 | 29 | 20 | 4 |
| 8 | 29 | 66 | 6 |
| 9 | 29 | 45 | 6 |
| 10 | 29 | 51 | 6 |
| 11 | 29 | 36 | 6 |
| 12 | 29 | 48 | 6 |
| 15 | 29 | 27 | 6 |

These are bounds on possible bad divisors, with no sufficiency claimed for the factors. The determinants are computed in six variables by fraction-free elimination with pivoting, and checked at two additional integer points by ordinary integer determinants. The replay also multiplies the factors back. If the generic fiber over $S$ is geometrically reducible or nonreduced, both minors vanish on **every** lift of a general base point. Every irreducible component of the torus pullback of $S$ must then lie in a factor of degree at most six. Indeed two coprime polynomials over $\mathbb Q$ cannot acquire a common hypersurface after extension to $\mathbb C$, by dimension under field extension. The homogeneous factor equations descend to projective space.

## The two cubics

In cases 13 and 14 the equation has the shape
$$
            c s^6+L(t)s^3+M(t)=0,\qquad
            \deg L\le1,\qquad M=a_0+a_1t+a_2t^2+a_3t^3.
$$
Here $c a_0 a_3\ne0$ after the coefficient exclusions. The quadratic in $z=s^3$ is irreducible since the discriminant has odd degree three. If $M$ has a simple root, the point there with $z=0$ is smooth on the quadratic curve and $z$ is a local parameter, even if $L$ vanishes there. Thus $z$ is not a cube in the function field. This gives geometric integrality of the sextic Laurent equation by the tower law and primitivity.

A triple root would force
$$
             a_1^2-3a_0a_2=a_2^2-3a_1a_3=0 .
$$
In the six variables the two gcds for the respective projections are $5uy$ and $1$ up to units. Neither permits a surface in the base torus.

## Passage from the generic fiber to a compact correspondence

Let $B$ be a smooth projective surface and let a general fiber of the cycle $\Gamma\subset B\times X$ over $B$ use curves in the specified fibers. We can work with one component at a time. Components over proper subsets of $B$ act trivially on holomorphic two-forms. Components of curves lying in the coordinate boundary of $X$ give zero protected projection by the [low-degree support bound](cyclic-prym-single.md#one-irreducible-component). After a generically finite smooth projective change of parameter surface we may suppose there is one rational map $B\dashrightarrow T_3$ specifying the fiber and the geometric components are defined on the generic fiber. This change preserves the zero test by push-pull. If the image in $T_3$ has dimension at most one, the curves sweep out dimension at most two on $X$ and cannot contribute by differential rank. If it is a surface in one of the bad loci above, the whole image is in a union of divisors of degrees at most six, again sufficient for vanishing.

Otherwise the downstairs Laurent curve is geometrically integral. On the projective torus upstairs its inverse image is reduced, and $K$ acts transitively on its geometric components by the finite étale quotient at the generic point. Hence after summing the cycle over $K$ we obtain a multiple of the whole inverse image over the generic field of $B$. The protected projection only sees this sum, up to division by six.

To check the compactification, take the closure in $B\times\mathbb P^5$ of the **ambient** family of translates of the kernel upstairs. Include all components. Its generic fiber is a union of toric surfaces. It has proper intersection with $B\times X$ over the generic point of $B$. No boundary curve of those surfaces lies in $X$. Indeed on each normalized toric surface, the homogeneous coordinate characters are the six marked points up to a common translation and common rescaling of their lattice realization. More precisely the exponents of their sixth powers are the $p_i$ pulled back by the isogeny of connected kernels downstairs and upstairs. The restriction to a boundary orbit uses only terms on the corresponding face. At each vertex the coefficient sum is nonzero, so the face polynomial does not vanish identically. This can also be read by taking the terms of lowest weight along a one-parameter subgroup defining that face. Normalization is finite, so this checks every boundary curve.

The refined restriction of this ambient cycle to $B\times X$ therefore agrees with the whole inverse image over a dense open. Any differences at the boundary of $B$ have zero action on $H^{2,0}(B)$. The ambient cycle acts through $H^4(\mathbb P^5)$ by functoriality of the restriction, so has zero projected cylinder. This proves the assertion, including possible splitting of the curve upstairs.

## Replay

From the repository root, using the dependencies of the [middle calculation](cyclic-prym-middle.md), run

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_toric_curves.py"
python3 -B "$d/cyclic_prym_toric_fibers.py"
~~~

The two-minor and triple-root tests are exact computations in characteristic zero. The geometric arguments require mathematical review. No protected certificate is claimed.

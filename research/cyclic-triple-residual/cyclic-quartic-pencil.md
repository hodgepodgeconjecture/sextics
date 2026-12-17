# Three interior forms and six boundary forms on the pair space

**Result for review at the fixed coefficient.** In the [quartic pair transfer](cyclic-quartic-pairs.md) put $v=1$, use $q=L/s$ and consider the torus with coordinates $(T,x,y,R,z,s,q)$. The three equations are
$$
 \begin{aligned}
 F_1&=4+s^2-z^2,\\
 F_2&=s q-k(T^3+xy),\\
 F_3&=1+T^6+x^6+y^6-zR^3+q^2+
           k(R^2xy+Ry^3+RyT^3+T^3xy),\qquad k=5/7 .
 \end{aligned}                                                        \tag{1}
$$
The involution $\beta$ negates $x,y,R,z,s,q$. Pair complementation $\tau$ negates just $s,q$. Let $\delta$ multiply $T$ by a primitive cube root $\omega$. In this order use additive characters modulo $(2,2,3)$. The protected character on the pair space is $\chi=(0,1,1)$. Indeed the parity in the [original character calculation](cyclic-pencil-characters.md#the-weights) acts by $\beta$, the simple-residue trace is odd under complementation, and differentiation with numerator $u^3x^3$ preserves this last sign. The $T$ character follows from the volume.

Consider a pencil on the pair space given by **any nonconstant Laurent monomial** in the seven coordinates, or a nonconstant rational function of this monomial. On the full general fiber, take the restriction of $\chi$ to any subgroup of the displayed group acting trivially on the pencil base. Then
$$
                             h^{3,0}_\chi>0                           \tag{2}
$$
on a smooth projective model. This rules out obtaining level one for the **whole sector** by these pencils, in the approach of [upstream Section 3D.9 by `fqlx`](https://github.com/hodge-computer/sextics/blob/90dfe98cf0aabf0ac8812afbda3137257e355a99/docs/03d-hodge-loci.md#3d9-weierstrass-pencils-moving-curves-and-singular-pencil-specialization). It does not decide if a smaller summand, another transfer, or a different pencil works. A test on six boundary loci for more general pencils is given below. Prepared with OpenAI Codex assistance.

## The forms

Write $P_i$ for the three Newton polytopes of (1) and $P$ for their Minkowski sum. For a Laurent monomial $M$ take
$$
 \rho(M)=\operatorname{Res}\frac{M\,d\log T\wedge d\log x\wedge d\log y
                         \wedge d\log R\wedge d\log z\wedge d\log s\wedge d\log q}
                         {F_1 F_2 F_3}.
$$
All three equations are invariant. The form on the dense torus complete intersection is nonzero, with the character of $M$. This open is integral since the quartic has full $S_4$ monodromy on the roots, and the pair description there is finite over the base with no extra components. In detail, the cubic in $z$ has unit leading coefficient for $R\ne0$ and is generically simple. Invert $s$ in the double cover and recover $q$ by the second equation. The finite free algebra before localization embeds in its generic field.

The [exact replay](cyclic_quartic_pencil.py) and the smoothness argument below give the following data. Write $N=TxyRzsq$.
* The monomials $N,sN,zN$ are interior to $P$, with characters $(0,0,1),(1,1,1),(1,0,1)$ respectively.
* The six monomials in the table have character $\chi$. Each lies in the relative interior of one facet. The vector $e_i$ extracts the exponent of the indicated coordinate.

| Multiplier of $N$ | Primitive inward normal |
|---|---|
| $s/x$ | $e_x$ |
| $s/y$ | $e_y$ |
| $s/z$ | $e_z$ |
| $z/s$ | $e_s$ |
| $R/q$ | $e_q$ |
| $s x$ | $(-1,-1,-1,-2,0,0,-3)$ |

On a smooth complete toric refinement of the normal fan, the closed complete intersection is smooth and transverse to the torus orbits by the face calculation below. Indeed in each chart divide each equation by a monomial of its minimal order along the rays of the cone. On the orbit this gives the face equations, up to units. Their independent differentials along the orbit at all common zeros ensure smoothness there, and local density of the open torus intersection. The character group actions extend by torus multiplication.

For a ray $w$ the order of a residue with exponent $m$ along the corresponding boundary on this model is bounded below by
$$
                  \langle w,m\rangle-\min_{u\in P}\langle w,u\rangle-1 .
$$
This follows in the same local coordinates, since the logarithmic volume has one simple pole and the transverse residue introduces no further poles. Thus the first three forms are regular. Each of the six others has at most simple poles on the boundary of its own ray alone.

### Using the table

For a general rational pencil $f$, a pole of a table entry causes no problem if **all** the boundary components of that ray are vertical over the pencil. Indeed on a resolution of the pencil no exceptional poles occur. At a center of codimension at least two meeting the smooth polar divisor, take a local equation $u$ of the latter and another parameter $v$ vanishing on the center at its general point. The potential pole in $du/u\wedge dv$ disappears at an exceptional valuation positive on both parameters. Dividing the form by $df$ now gives a nonzero holomorphic three-form on the full smooth general fiber. It has the restricted character for any subgroup fixing $f$. In particular, to avoid (2), **each** of the six rays must have at least one horizontal component.

If the subgroup fixing the pencil has proper image in the two signs, some nonzero sign character vanishes there. One of the three interior forms already restricts to the desired character, and the same argument applies without any poles.

For a primitive monomial with exponent vector $b$, a table ray with $\langle w,b\rangle\ne0$ is vertical. The common kernel of all six normals is the line generated by $(-2,0,0,1,0,0,0)$. This leaves $R/T^2$ and its inverse, whose stabilizer has proper sign image. Finally if $f$ is a nonconstant rational function of the primitive monomial, use a general value of $f$ so the fiber is a disjoint union over several values of the monomial. For a subgroup fixing $f$ use the stabilizer of one such value, which fixes the monomial itself since the action on it is by scaling. Extend its three-form to the orbit by translates weighted by the inverse character, and by zero elsewhere. This gives (2), including powers and disconnected fibers.

## Smoothness for every face

Here are details of the arithmetic and geometry in the replay. The support slots in each row are ordered as written in (1), distributing $k$. Put each support point $m$ of row $i$ into the row vector $(m,-e_i)$ with the last three entries used for the equation labels. In the ten-dimensional dual space form the cone on which all 16 rows are nonnegative. A point of this cone consists of a weight vector and three lower bounds for its values on the supports. An extreme ray attaining all three bounds gives a facet normal of the sum. Conversely for any facet the common equalities on the three exposed supports have rank nine, from the six directions spanning the facet and the three bounds. This gives all 33 facets.

The replay starts with ten independent inequalities and adds the others successively, keeping the old nonnegative rays and cutting the two-dimensional faces joining opposite signs. Two distinct extreme rays span such a face if no third ray satisfies all their common tight inequalities. This follows by taking the smallest face containing both. A new ray in the cutting hyperplane comes from an old ray or such a face, since cutting the relative interior of a larger face cannot reduce it to a ray. Intersecting the resulting facets of the sum gives 2,579 nonempty faces including the whole polytope. The minimizing supports on an intersection are the intersections of the minimizing supports in each row, as seen by adding inward normals.

There are 378 faces with at least two terms in every row. A singular common zero requires a linear dependence involving some nonempty subset of the three logarithmic gradients. On those rows the vectors $(m,-e_i)$ must admit a dependence with **every coefficient nonzero**. The coefficients are the term values times their row multipliers, with the last three equations expressing the vanishing of the row sums. Only 20 distinct subsystems pass this test.

For 15 of these, solve any first two equations present and check smoothness of the remaining hypersurface in the torus. In the first row one has $s^2=-4$ or $z^2=4$ when present. The two signs of $z$ are exchanged by $\beta$. The second row eliminates $q$ or $T^3$. Replacing $T$ by its cube is étale here. When the resulting polynomial still contains that variable and is not a single monomial, its second derivative in that variable is a nonzero constant, so one can substitute the critical value. With one monomial case removed, 14 unit ideals over $\mathbb Q$ verify smoothness.

### The remaining five systems

For all three terms of the first row to occur among the 20 remaining cases, the system must be the pair system on a coordinate section of the original sextic retaining $u,w$ and one of
$$
      vTy,\quad Txy,\quad Ty,\quad vTxy,\quad vxy .
$$
Here a string lists coordinates, with omitted ones set to zero. Use an available nonzero weight-one coordinate to dehomogenize. The replay uses the affine chart $v=1$ before taking faces, so omission of $v$ leaves a free scale. Each original coordinate section is smooth by reduction modulo five. Its quartic root hypersurface on the torus is also smooth, since the substitution $(u,w)\mapsto (U,R)=(u^3,uw)$ is étale there.

To check the pair space at a multiple-root point, keep $R,L,s$ nonzero as in the torus. The quartic cannot have two double roots, including a quadruple root, since a square $(U^2+hU+c)^2$ with $c\ne0$ and no linear term would have $h=0$, contradicting $L\ne0$. Locally the two quadratic factors encoding the pair are ordered, with products $aR^3,R^3/a$ and $a=(z+s)/2$. Their linear coefficients are recovered regularly by the coefficient equations since $s\ne0$. This identification with the factorization scheme holds also at multiple roots, by the [factorization identity](cyclic-quartic-pairs.md#the-six-pairs).

At coprime factors the multiplication map on monic factors is étale by its differential. Otherwise a repeated root belongs to both factors. There is a simple root distinct from it, varying analytically on the base. Pick one such simple root and the factor containing it at the point. Nearby, that factor must still contain it since the other factor is nonzero there. The local choice of the two factors is exactly the choice of a root of the remaining cubic to put with this simple root. Polynomial division gives the inverse construction. At the chosen remaining root the cubic hypersurface is smooth because the removed linear factor is a unit there and the quartic hypersurface is smooth. This proves smoothness in all five cases.

## Verification

Run with Python 3.10 or later, SymPy and the dependencies of the earlier quartic check.

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_quartic_pairs.py"
python3 -B "$d/cyclic_quartic_pencil.py"
~~~

The second program checks the support geometry, characters, list of five sections, and the unit and ideal calculations. The transfer, compactification, extension and character arguments are mathematical proofs for review. No protected certificate is obtained.

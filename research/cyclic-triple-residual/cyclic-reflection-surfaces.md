# Two surfaces of maps and the equations for keeping them

Use $F_*,A=u^3x^3$ from the [protected record](../../data/cyclic-triple-residual/instance.rec). Let $F_0$ be Fermat, $\kappa=5/7$, and let $\gamma$ give $u,w$ opposite characters modulo three, all other coordinates fixed.

The two [single-branch-type degree-eighteen seeds](cyclic-character-indices.md#two-degree-eighteen-tests) passed the entire two-parameter calculation through order thirteen at five. In fact **both give genuine smooth surfaces of maps** after removing frame choices. The explanation is a second symmetry. It gives positive characteristic-zero examples on
$$
 \begin{aligned}
 F_{\rm I}&=F_*+\kappa(uvx^3w+uT^3xw),\\
 F_{\rm II}&=F_0+\kappa(u^2xyw^2+vT^3xy).
 \end{aligned}
$$
The first keeps every coefficient of the target apart from adding the indicated two monomials. The extra symmetry is the exchange of $x,y$ for I and the sign on $u$ for II. On each member two actual motions have nonzero trace on $A$. The curves are given by smooth genus-four sources birational to their images, allowing self-intersections.

**Local rigidity result.** In the full space of 180 $\gamma$-invariant sextic coefficients, the formal locus keeping a surface in these binary map charts is smooth of codimension 60 in each case. For I it consists exactly of equations preserving the exchange reflection up to a nearby linear change of the four base coordinates. For II it consists exactly of equations even in $u$. The equations for these loci already follow from the coefficients of the residual through orders 10 and 14 respectively. This result holds over the complete local base at five. It excludes the protected sextic in both charts, including all unitary orientations of the four base rows over $\mathbb F_{25}$ and ramified lifts. It concerns the $\gamma$-equivariant map charts. It does not exclude surfaces of maps breaking $\gamma$.

## Two extra involutions

Write $z^3=D(a,b)$, where $z$ has degree two and $D$ has six simple roots. Use
$$
 [u:v:T:x:y:w]=[z^2 U:V:P:X_1:Y:zL]
$$
with $V,P,X_1,Y$ sextics, $U$ quadratic and $L$ quartic. The coefficient order is $V,P,X_1,Y,L,U,D$. For I apply the following orthogonal matrix over $\mathbb F_5$ to the four base rows of the earlier seed. For II leave the seed unchanged.
$$
 R=\begin{pmatrix}
 0&1&1&3\\1&0&0&0\\0&1&2&4\\0&3&4&1
 \end{pmatrix}.
$$
For a binary form of degree $2e$ put $S_k f=k^{-e} f(b,ka)$ with $k=1,2$ respectively. In both cases $S_k$ is an involution. Use the source transformation $(a,b,z)\mapsto(b,ka,kz)$. Its square is a weighted scalar. In I, $S_1$ fixes $V,P,U,L,D$ and exchanges $X_1,Y$. In II, $S_2$ negates $U$ and fixes the other six slots. These identities make the maps intertwine the indicated involutions.

The [replay](cyclic_reflection_surfaces.py) checks that the fixed linear subspace has dimension 24 in the 43 input coefficients. For a sextic invariant under $\gamma$ and the indicated reflection, its substitution belongs to the positive eigenspace of $S_k$ on binary forms of degree 36, of dimension 19. Indeed the middle coefficient is fixed and the other coefficients occur in pairs. The differential from the 24 variables has rank 19 at both seeds. The fixed subspaces lift over $\mathbb Z_5$ via the involution projectors. Thus there is relative smoothness of dimension five in this presentation over the reflection-preserving coefficients. In particular the displayed $F_{\rm I}, F_{\rm II}$ lift by Hensel with a unit minor. The ambient hypersurfaces are smooth by Fermat reduction. Take algebraic choices for the free variables to get algebraic points, as the square system in the pivot variables is nonsingular.

There are five frame choices in the whole binary chart, from a projective frame of the base line, common scaling of the sections and scale of $z$. Exactly three commute infinitesimally with the source involution. The centralizer in $\mathrm{PGL}_2$ has dimension one, and both scalar directions are fixed. Equivalently use linear changes on $a,b$ and scale of $z$ since six is a unit. These actions are free infinitesimally by the smooth source of genus four and the nonzero sections. The remaining dimension is two. The unrestricted binary differential has rank 36, with 37 rows. Its kernel modulo all five frame directions also has dimension two. The two motions from the reflected family therefore exhaust the invariant tangent space.

### Image, pairing and characteristic zero

The [map checks](cyclic_degree_eighteen.py) give absence of base points and injectivity of the tangent map at every point of the source. These properties persist on lifting. The maps are birational onto the images. To verify this, take the quotient of the base line by $(a,b)\mapsto(b,ka)$, with coordinates $a b,b^2+ka^2$. The positive $S_k$ forms in degree $2e$ are the pullbacks of all degree-$e$ forms in those coordinates, by inclusion and dimension.

* In I, the cubic products of $V,P,X_1+Y$, their degree-one products with $uw$, and $u^3,w^3$ span this positive space in degree 18 by a rank-ten minor. Here the products with $uw$ use one of the three displayed sextics. Thus the quotient point is recovered. The ratio of $X_1-Y$ to a nonzero fixed base row distinguishes the two general base arguments.
* In II the four base rows already give the complete cubic system on the quotient. To distinguish the two general base arguments use $uV/w^2$, which is $\gamma$-invariant, nonzero generically and changes sign under the involution.

With the base argument known, $w$ relative to a base row recovers $z$ generically. This proves the birational assertion. In particular a positive-dimensional variation of maps modulo frames cannot keep the image fixed. The source is the normalization and its given $\gamma$ action is induced by the action on the image, determining the quotient and the generator up to the stated choices.

In both cases the twisted matrix has rank 34 on 36 columns. The unique left kernel of the ordinary differential, with the normalization in the replay, evaluates to one on $D^2U^3X_1^3$. The [binary normal calculation](cyclic-character-indices.md#computing-all-three-tests-with-binary-forms) works on the smooth source for these everywhere unramified maps. Its sequences use the quotient of $\phi^*T_X$ by the line $T_D$ locally along the source. The trace uses the family of morphisms from smooth curves and needs no identification of the image with the source. In characteristic zero the ordinary rank stays 36 by the minor and the two motions modulo frames. The twisted rank stays 34 by its minor and the twisted frame sections. The source column still raises rank. The invariant normal bundle on the quotient therefore splits as $(0,0,-2)$ and the two independent motions pair nontrivially on $A$. This constructs the surfaces at the stated characteristic-zero members as well as explaining the all-orders lifting on the Fermat reduction.

## The ambient equations for a surface

Work over $\mathbb Z_5$ in the formal neighborhood of the Fermat reduction, with independent coefficients for all 180 monomials of degree six satisfying $m_u-m_w=0\bmod 3$. Call their deviations from Fermat $b_m$. Frame choices need not respect the reflection in this calculation. Fix five transverse frame coordinates and solve 36 equations using a unit minor, as in the earlier two-parameter replay. There are two free map variables $p,q$ and one residual
$$
 g(p,q;b)=\sum_{i,j\ge0}g_{ij}(b)p^i q^j .
$$
A two-dimensional fiber in this slice requires identically zero residual. For example, after specialization to a finite DVR extension with the given reduction, a nonzero series in the two variables cuts the relative dimension down to at most one on components dominating the DVR. This follows by the dimension bound for a nonzero principal ideal in the three-dimensional regular local ring. The argument does not require that the characteristic-zero point have $p=q=0$.

On the reflection-preserving coefficients all the $g_{ij}$ vanish. Indeed there is a smooth reflected family whose two motions map isomorphically to the two free tangent directions modulo frames at the residue point. Adjust its frames to the chosen slice. The formal implicit function theorem gives an isomorphism in the two parameters, so the residual vanishes identically there. This remains true after a nearby linear change of the four base coordinates, since that change acts on both the sextic and the four rows of the map.

### Linear conditions from the whole surface

At the Fermat reduction let $f(p,q)$ denote the jets of the two-parameter solution of the binary equations in the chosen slice, now over $\mathbb F_5$. Denote the ordinary $37\times43$ differential along that solution by $J(p,q)$. The replay extends a nonzero left kernel row at the origin to a series $\ell$ with
$$
 \ell J=0 .
$$
At each monomial of positive degree, multiply the previous terms with the positive coefficients of $J$, take the negative on the 36 pivot columns and apply the left inverse of those columns. All 43 entries of the resulting relation are checked through the specified order. The kernel line is free since the rank is 36 along the surface and the pivot minor is a unit.

For each ambient monomial $m$, the coefficient series for the corresponding derivative of $g$ is, up to a common unit series,
$$
 \ell(p,q)\,m(\phi(p,q)).
$$
Indeed the terms from changing the map lie in the image of $J$, and the left kernel row obtained by differentiating the implicit elimination is another generator of the same line. Multiplication by a unit does not affect ranks at any total-degree cutoff.

For I take one representative of each unequal pair exchanged by $x,y$. There are 66. For II take the 60 monomials odd in $u$. In each case exactly 60 of the resulting columns have all exponents at most four. On those 60 columns the cumulative ranks, starting with the constant row, are
$$
\begin{aligned}
 {\rm I}&:\quad 1,3,6,10,15,21,28,36,44,54,60,\\
 {\rm II}&:\quad 1,3,6,10,15,20,24,30,38,48,54,55,56,58,60 .
\end{aligned}
$$
The replay also checks the vanishing on fixed directions and on monomials outside the box. This is a test on the two free variables together. A first-order test at the single central map would give just the first row.

### Why the finite calculation gives equality of formal loci

Choose 60 coefficient equations of $g$ whose ambient differentials have an invertible minor. They define a formally smooth locus of relative dimension $180-60=120$ over $\mathbb Z_5$. For II the even coefficient family already has dimension 120 and the same tangent space. For I the symmetric family has dimension $180-66=114$. Add six linear coordinate-change parameters on $(v,T,x,y)$ that interchange the positive three-space and negative line of the exchange involution infinitesimally. Their differentials on Fermat are independent since the off-diagonal matrix entries give independent monomials $Z_i^5 Z_j$ with coefficient six. Equivariance of this differential makes the six images anti-invariant, hence independent modulo the symmetric family. Use the changes $I+M$ for an anti-invariant endomorphism $M$ near zero.

In each case the resulting 120 parameters map into the selected smooth locus, and the tangent map is invertible modulo five. Thus the formal inverse function theorem identifies the two. Every coefficient equation of $g$ vanishes on that parameterization, so the 60 selected equations already define the full locus. This proves equality over the complete base with no assumption that the general fibers of other map components are smooth.

## Consequence for the protected equation

A unitary change of the four base rows over $\mathbb F_{25}$ preserves the Fermat reduction. For any such orientation lift its matrix to an invertible linear change over an unramified extension and pull the exact target equation back to the seed chart. The new equation still reduces to Fermat. If a surface in this chart lifted, the formal description above would force the target to preserve a conjugate of the corresponding reflection. For II the sign of $u$ is unchanged by every allowed coordinate change, and it fails already on $u^3 T^3$.

For I, in fact the only linear symmetries acting on $v,T,x,y$ alone and fixing $u,w$ come from cube roots on $T$. Compare coefficients of $u^2w^2,u^3,uw$. Writing primes for the transformed linear forms gives
$$
 x'y'=xy,\qquad v'xy+T'^3=vxy+T^3,\qquad
 v'y'^3+T'^3y'=vy^3+T^3 y .
$$
The first identity fixes the two lines of forms up to scalars and permutation. Setting $x=0$ and $y=0$ separately in the second shows $T'=\eta T$ with the same cube root of unity on both hyperplanes, and hence on the whole space since the forms are linear. Then $v'=v$. Comparing the $T^3$ coefficient in the last identity gives $y'=y$, and also $x'=x$. No nontrivial involution remains. A scalar multiple of the equation cannot intervene because the $u^6$ coefficient is fixed. This finishes the exclusion even for orientations with zero reduced source pairing.

## Beyond the equivariant charts

The [full tangent replay](cyclic_reflection_transverse.py) identifies a remaining possibility. Allow the map to break $\gamma$, keeping the ambient equation $\gamma$-invariant. Use the [canonical deformation chart](cyclic-genus-four.md#a-chart-covering-all-embedded-deformations) on the smooth source, with canonical coordinates $a^2,b^2,m=ab,z$, equations $m^2=a^2 b^2,\ z^3=D$ and section bundle initially $3K$. Vary the canonical relations, all six cubic sections and all four Picard coordinates. The vanishing of $H^1(3K)$ gives free section lifts. The 105 equations are now in degree 18 in the canonical variables. The frame directions are projective canonical changes and common section scale, of combined dimension 16. This chart applies to the maps even with collisions, since we deform the source with its line bundle and sections.

Use substitution shifts $0,1,2$ for $\gamma$ and also take the positive eigenspace for the second involution, called the fixed part in this table. Dimensions and ranks are at five.

| Shift | Inputs | Rows | Frames | Ranks I, II | Fixed inputs | Fixed rows | Fixed frames | Fixed ranks I, II |
|---|---:|---:|---:|---|---:|---:|---:|---|
| 0 | 48 | 37 | 10 | 36, 36 | 27 | 19 | 6 | 19, 19 |
| 1 | 31 | 33 | 3 | 28, 27 | 18 | 17 | 2 | 16, 15 |
| 2 | 39 | 35 | 3 | 34, 32 | 22 | 18 | 2 | 18, 17 |

On a canonical monomial with first two exponents $i,j$ the involution exchanges them with multiplier $k^{j-i}$. The chart exchange contributes a further minus sign to the Čech classes. For counting inputs use the associated graded for the section and Picard variables. To find the fixed rank project the **output** of the whole differential to its positive eigenspace, which works by exactness of invariants and avoids any requirement of an equivariant splitting of section lifts. The frame representation is the endomorphisms of the four canonical coordinates. The first three have positive and negative dimensions two and one, and $z$ is positive.

In shift two, the three changes of the conic relation can be killed by adding multiples of $z$ to its other three coordinates, since the conic is smooth. The replay computes the squares of the remaining two or four tangent vectors and all polarizations in the shift-one cokernel. It uses the [second overlap and cubic reduction](cyclic-genus-four-node.md#checking-the-entire-hilbert-germ) with the cubic sections in place of quadrics. The quadratic map from the symmetric square has rank **zero** in I and **five** in II.

For I this gives a useful test even for ramified lifts of unrestricted maps. Every reflection-negative input after removing frames has a pivot. Work over the complete DVR on a reflection-stable slice, with the four remaining tangent parameters all positive. Such coordinates can be chosen by averaging lifts of cotangent vectors since two is a unit. The equations may likewise be taken in equivariant frames for the equation bundle. For the reference Fermat equation, solving the negative pivots sets all negative variables to zero by uniqueness, and **every** remaining negative equation vanishes identically for positive inputs. There are six such rows, in shifts $0,1,2$ with multiplicities $1,4,1$. There is also a single residual positive row in shift one. Thus the full germ at the reduction has dimension at least three. The two-dimensional surface above is its $\gamma$-fixed part locally.

Now rotate I by any orthogonal orientation over $\mathbb F_5$ and pull back $7F_*$ by an integral lift of the matrix. This equation still reduces to the same Fermat multiple. After the same implicit eliminations all six negative residuals are divisible by five **as series** in the four free variables. For a lift even over a ramified extension the divided equations must vanish at the residue point. In shift zero the constant test is precisely the ordinary left kernel applied to the substituted ambient error divided by five. The invariant binary variables already span the 36-dimensional linear image of the larger shift-zero block, and all pivot adjustments lie in that image. This gives the test without requiring the map to remain $\gamma$-equivariant.

Exactly 5,612 of the 28,800 orientations pass that necessary test. Of these, 3,072 have nonzero reduced source test. The other 23,188 cannot lift even as individual smooth-source maps with this reduction on the protected target. The six divided equations away from the center, and the possible motions breaking $\gamma$ at surviving orientations, are not decided here.

## Replay

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python "$d/cyclic_reflection_surfaces.py"
python "$d/cyclic_reflection_transverse.py"
~~~

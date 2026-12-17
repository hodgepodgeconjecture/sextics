# Moving plane cubics on an enlarged family

**Construction for review.** There is an irreducible algebraic family of invariant sextics containing the protected line in its closure, with a tangent direction outside the [cubic pullback locus](cyclic-prym-cubic-locus.md) along that line near Fermat, with the following property. On a very general member there is a smooth plane cubic with an embedded **two-parameter deformation through total degree four** on the same member. The two tangent vectors have nonzero normal pairing against an invariant $(3,1)$ input. The curves and jets exist over a finite extension of the generic field. The resulting Hilbert point is isolated of length 25. The jets fail to lift through degree five. Thus the construction gives no supported class yet.

The calculation separates motion in the sextic coefficients from motion of the curve on a fixed sextic. It gives three explicit algebraic functions in three local variables. A common surface of zeros through an ordinary point with the indicated trace would give the missing relation via [propagation and specialization](cyclic-prym-cubic-locus.md#from-one-moving-relation-to-the-fixed-member). Neither such a surface nor the protected certificate has been obtained. Prepared with OpenAI Codex assistance.

## Three equations

Work over characteristic zero. Use spatial coordinates $(u,v,x,y,w)$ of weights $(2,0,3,3,1)$ modulo six and $T$ of weight zero. In the coordinates of the [weighted lines](cyclic-prym-delta.md), put
$$
 L=k(u^3+uyw+vxy),\qquad
 M=\sum_{\rm spatial} X_i^6+k(u^3vxy+u^2w^2xy+uvy^3w),\qquad D=L^2-4M.
$$
We also allow a fixed diagonal change of the spatial coordinates in these three polynomials. Use
$$
 F=(2T^3+L)^2-D-sTR-s^2T^2Q,                                       \tag{1}
$$
where $R,Q$ are invariant spatial forms of degrees five and four and the $v^5$ coefficient of $R$ is zero. There are $22+15$ free coefficients. At $s=0$ undo the diagonal change and divide by four to recover the line $F_k$, including the protected $k=5/7$.

Use binary variables $a,b$ and the graph line
$$
 h=(u_0a+u_1b,a,x_0a+x_1b,b,w_0a+w_1b),\qquad C^2=D(h).
$$
Here $C$ is a binary cubic with $b^3$ coefficient $C_3\ne0$. Write $S_i$ for binary forms of degree $i$ and let the matrix of six columns in $S_5$ be
$$
 J=[D_u(h),D_x(h),D_w(h),-2Ca^2,-2Cab,-2Cb^2].
$$
Assume $J$ invertible. Then $u_1,x_1,w_1$ are étale coordinates on the weighted line space. Indeed the three constant graph coefficients and the first three coefficients of $C$ give the columns $aJ$, and the last gives $-2Cb^3$. Take the plane cubic
$$
 E\colon 2T^3+L(h)=C.
$$
We require $C-L(h)$ separable for smoothness of $E$.

To deform $E$, take a plane with spatial coordinate vector $h+Tz$, where $z$ has only $u,x,w$ entries. Restrict (1) and divide by its leading coefficient in $T$, a unit. Seek the monic factorization
$$
 (T^3+A_1T^2+A_2T+A_3)^2-(B_1T^2+B_2T+B_3)^2,\quad
 A_i,B_i\in S_i.                                                       \tag{2}
$$
At the starting point $z=0$, $A_3=L(h)/2$, $B_3=C/2$, and the lower indexed forms vanish. Take the difference factor for the moving curve. The monic residual factor is unique by division. The chart covers embedded deformations of the smooth plane cubic. Indeed the restriction of linear forms to the cubic surjects onto its three sections of $\mathcal O(1)$ and $H^1(\mathcal O(1))=0$. Over Artin thickenings the kernel therefore cuts out a unique plane, and in the plane the curve remains a cubic, by the same argument in degree three.

Equate coefficients in (2) and keep the slopes $u_1,x_1,w_1$ free.

* Degrees five through three in $T$ solve for the nine coefficients of the $A_i$ in succession.
* At the starting point the degree-zero equation has invertible differential in $u_0,x_0,w_0,2B_3$ by the weighted line calculation.
* The degree-one equation solves for $z,2B_2$ with differential proportional to $J$.
* In degree two use the $b^4,ab^3$ coefficients to solve for $2B_1$. This uses the highest two coefficients of a multiple of $C$ by a linear form.

These last three blocks decouple in the differential after solving for $A_i$. For instance the linear change in the first square due to $z$ comes from replacing $L(h)$ by $L(h+Tz)$ and cancels the same variation on the left. This leaves three scalar residuals. Use (2) minus the normalized restriction, times four. All implicit solutions are algebraic on an étale neighborhood.

At $s=0$ the residuals vanish identically in the slopes. To first order all three still vanish. The horizontal first variations and those of $B_1,B_3$ are zero at fixed slopes. With $z=sZ+O(s^2)$ and $2B_2=sU+O(s^2)$ the only required solve is
$$
                        D_Z(h)+R(h)=2CU,                               \tag{3}
$$
where subscripts denote constant directional derivatives. Thus the residuals divided by $s^2$ are regular on this chart. Their restriction to $s=0$ is the remainder
$$
 \mathcal S(R,Q)=
 \left[\tfrac12 D_{ZZ}(h)+R_Z(h)+Q(h)-U^2\right]\pmod {C S_1}.         \tag{4}
$$
Use $a^4,a^3b,a^2b^2$ for the remainder. Indeed through order two the leading coefficient is four and the first parenthesis in (2) equals $T^3+L(h+Tz)/2$. The omitted $T^3$ term inside $L(h+Tz)$ contributes only in order three, as does $B_1 B_2$. Taking the coefficient of $T^2$ now gives (4). For $s\ne0$ the **full** divided residuals, with their higher terms, give the desired local zero scheme.

## Why a surface would suffice

At $s=0$ the three slope motions form a frame of $N=N_{E/X}$ for $X=\{F=0\}$. To see this, evaluate at a point over $a=0,b=1$. The variations in the three spatial coordinates transverse to the plane are the independent slope variations. Hence the determinant of these sections is nonzero somewhere. It is a section of $\det N=K_E\simeq\mathcal O_E$ by adjunction, so $N$ is trivial.

The connecting class of a sextic $T^2 H$ in $H^1(N)$ is measured by $H(h)$ modulo $C S_1$. In fact the ambient normal bundle is $\mathcal O_E(1)^3\oplus\mathcal O_E(3)$. The transverse plane variations multiply by spatial quintics after reducing $T^3$ on $E$, so they have no $T^2$ part. Variation of the plane cubic multiplies by a nonzero constant times $C$ and supplies exactly $C S_1$ in this part. The ambient normal bundle has vanishing $H^1$, and the quotient already accounts for all three dimensions of $H^1(N)$. The 13 weight-three quartics $H$ yield invariant inputs because the volume has weight three. At the seed below their remainders span the quotient. Consequently **any** independent tangent pair has nonzero [normal pairing](../../docs/03-geometric-support.md#two-forms-on-curve-families) against some such input by Serre duality.

This nonvanishing persists for the moving pair. One can take the relative boundary of the sextic, wedge with the two relative normal sections and take the relative trace on the smooth proper curves. This composite is regular even if $h^0(N)$ changes. If the divided residuals on a family escaping the cubic pullbacks have a common surface of zeros through such points on general fibers, restricting to a smooth open of the reduced surface supplies an actual curve correspondence. The [enlarged family criterion](cyclic-prym-cubic-locus.md) then applies. A pair of infinitesimal directions by itself supplies no correspondence.

## A fourth-order motion uniform in the sextic parameters

Choose fixed diagonal scalings in (1) so that at $k=0$
$$
 D=\tfrac7{12}u^6+\tfrac49v^6-\tfrac1{24}x^6+
                         \tfrac{16}3 y^6+\tfrac1{72}w^6.
$$
It suffices to take sixth roots of the coefficients divided by $-4$. Use the rational point
$$
 h=(a+b,a,a-b,b,a+3b),\qquad
 C=a^3+2a^2b+3ab^2+4b^3 .
$$
Then $C^2=D(h)$, the discriminant of $C$ is $-200$ and $\det J=-44800/3$ in increasing powers of $b$.

Let $n,r,t$ be the increments of $u_1,x_1,w_1$ from this point. Set $n=f(r,t)$ with no constant term, using 14 graph coefficients through total degree four. Require the three divided residuals after substitution to vanish modulo $(r,t)^5$. Thus **$R,Q$ are constant in both curve parameters**. There are 45 scalar constraints in 51 variables. At $k=s=0$ these are polynomial equations over $\mathbb Q$ by (3) and (4). They have a real solution with the following properties, certified by the [jet replay](cyclic_prym_lifted_jets.py).

* The first $R$ coefficient, on $u^3v^2$, is in $(1,2)$. There is an invertible minor of size 45 with respect to coefficients of $R,Q,f$.
* Write $d=\partial_n\mathcal S(0,0,0)$, and $e=[t^5]\mathcal S(f(0,t),0,t)$. Then $3/100<d_0<4/100$ and $2<d_0 e_1-d_1 e_0<3$.

With the six unused coordinates fixed, the algebraic implicit function theorem gives a component dominating $(k,s)$, étale locally near the seed. Indeed the finite jets in $r,t$ of the full divided residuals are algebraic functions by successive implicit differentiation. Any regular division by $s^2$ here can also be made in the étale local ring by the two vanishing coefficients in $s$. All fixed coordinates are dyadic rationals and the isolated simple root is algebraic. Taking the closure of the image in the sextic coefficients and undoing the fixed diagonal change gives the asserted family. Its closure contains the line since it contains an open germ at $s=0$ with $k$ free.

To check the tangent direction, at $s=0$ the only velocity in (1) is $-TR$ when varying $s$ at fixed $k$. In [the tangent test](cyclic-prym-cubic-locus.md#every-constant-direction-breaking-the-deck-action-works) the vanishing coefficients at $T^5,T^4,v^5T$ force the corresponding parameters $\dot a,\dot b,\rho$ all to vanish, so the nonzero $R$ leaves the local cubic locus. A flat projector extending the cubic summand near the line cannot persist on this branch. More explicitly one can restrict the variation to the smooth local base dominating $(k,s)$ above and use its open line germ and the derivative in $s$ in that test.

For general parameters with $s\ne0$ we have a cubic at $r=t=0$ on the actual sextic and a morphism from $\operatorname{Spec} K[r,t]/(r,t)^5$ to its cubic parameter space over a finite extension $K$ of the generic field. To pass to the generic field of the image if necessary take a closed point of the nonempty finite type open of witnesses on its generic fiber. The jet is immersive by the two independent slope velocities. The displayed minor remains nonzero for the full divided residuals by openness. Adjusting the $t^5$ coefficient of the graph can only change $e$ by a multiple of $d$. Even a reparametrized lift can be written as a graph by inverting the two base slopes. This proves failure at degree five for this jet. At $s=0$ this argument obstructs only the **divided** system. The original central cubics move in three dimensions.

### The completed local ring

There is a sharper test. Use all six coefficients of each binary quintic
$$
 B_i=d_0 [\mathcal S_i(f,r,t)]_5-d_i [\mathcal S_0(f,r,t)]_5,\qquad i=1,2,
$$
where brackets denote total degree. The minor $d_0 e_1-d_1 e_0$ is the $t^5$ coefficient of $B_1$. The Sylvester determinant of these two forms lies in $(26582,26583)$ with the convention in the replay. Thus the quintics have no common projective root.

By openness this works on general members using the full divided residuals. Eliminate $n$ by the zeroth residual. Its solution agrees with $f$ through degree four, and its correction in degree five is minus the degree-five error divided by the nonzero normal derivative. Thus the other two equations on the graph have initial forms $B_i/d_0$. These generate the initial ideal in the maximal ideal filtration. In fact any cancellation of lowest terms in a combination of the two equations comes from the single Koszul syzygy on the coprime initial forms. Subtracting that multiple of the exact Koszul syzygy of the equations raises the minimum order, and this process terminates for any nonzero combination once its order is reached. The associated graded ring therefore has Hilbert series $(1+z+\cdots+z^4)^2$. The local length is 25 and there is no nonconstant reduced motion through this point. The calculation illustrates how two independent trace-detecting tangents can persist to high order at an isolated curve.

### Certification

The replay expands the weighted line in the three slopes by solving with the same rational differential in every positive degree through five. It verifies the square identity and (3) coefficientwise. The remainder (4) is stored as 253 coefficients of quadratic monomials in $R$ and 15 linear coefficients of $Q$. For the graph, the monomials are ordered by increasing total degree and then increasing exponent of $r$. Form monomials use lexicographically increasing tuples of spatial variable indices, with repetitions. The replay differentiates coefficient substitution using $\partial_n\mathcal S$ for graph changes.

The decimal starting data are numerical guesses. The proof uses 320-bit ball arithmetic with exact dyadic midpoints. Write $V$ for the 45 equations with the six inactive coordinates fixed. At a refined midpoint $x$ take $B$ the midpoint of an enclosure of the inverse derivative. For $I$ the closed sup norm ball of radius $\epsilon=2^{-100}$ about $x$, the replay verifies
$$
 \|B V(x)\|_\infty<\epsilon/4,\qquad
 \sup_{y\in I}\|1-B V'(y)\|_\infty<1/4
$$
using the row-sum norm. Hence $y\mapsto y-BV(y)$ maps the ball into itself and contracts. The derivative bound implies invertibility of both square matrices. The fixed point solves the polynomial system, and the strict interval tests hold on the whole box.

## Why seek a surface inside the threefold

At $k=5/7$, without changing spatial coordinates, the 268 columns of (4) are linearly independent as triples of rational functions on the weighted line threefold. In particular no fixed nonzero choice of $(R,Q)$ as above makes the entire threefold solve (4).

The [second replay](cyclic_prym_lifted_rank.py) uses 150 graph lines at each of 13 and 17. It reconstructs $D(h)$ by interpolation at seven values of $b$ with $a=1$, finds a cubic square root and verifies the full square. Both $C_3$ and $\det J$ must be units. Using (3), it evaluates the symmetric matrix of the quadratic part of (4) and the $Q$ part by interpolation at five values, followed by ordinary cubic division. The symmetric matrix convention halves the mixed columns relative to the jet replay. Both stacked matrices have rank 268. All the interpolations have invertible Vandermonde matrices.

Either prime suffices. With slopes fixed, each sample lifts by the seven invertible weighted line equations. Thus a nonzero minor in the reduction gives a nonzero minor in characteristic zero. The [integrality of the weighted line scheme](cyclic-prym-delta.md) on this member ensures that an identity on a dense open would hold at all these points of regularity. Here separability of the plane cubic is unnecessary. This computation concerns only a common perturbation on the **whole** threefold. It does not test vanishing on a divisor.

## Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_lifted_jets.py"
python3 -B "$d/cyclic_prym_lifted_rank.py"
~~~

Use Python 3.10 or later with NumPy, SymPy and python-flint 0.9. Expect trace rank 3, contraction bound below $1/4$, the indicated strict derivative, minor and resultant bounds and twice rank 268 on 450 rows. The geometric implications require review. This is a finite-order construction and leaves the formal task open.

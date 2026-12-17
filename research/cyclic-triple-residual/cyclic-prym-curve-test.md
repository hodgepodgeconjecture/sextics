# A determinant on one curve

**Equivalent construction for review at the protected member.** A single univariate function on a curve suffices once a candidate threefold is chosen. In the version with a finite projection to projective three-space, use the normalized inverse image of a general line. The function can have poles only over infinity on that line, of order at most **twice** the fiber there. The scalar test is a sum of residues with numerator $u^3x^3$. There is no requirement of two actual motions of curves.

Below we also give a version on several lines with simple poles and just three-term matching of values. Both versions apply directly to the [full wave equation](cyclic-prym-wave.md#the-moving-term) by using the [weighted line threefold](cyclic-prym-wave-lines.md) and a moving elliptic point. We give a positive example on the Fermat fourfold. A small calculation there gives $32/63$ in our residue convention, and one larger curve detects 100 directions. The [replay](cyclic_prym_curve_test.py) checks both evaluations of the small example and the grid in the larger one. **We have no passing curve at $5/7$ yet.** Prepared with OpenAI Codex assistance.

## Direct test on the sextic

Use the [fixed $X$](../../data/cyclic-triple-residual/instance.rec), $Z=(u,v,T,x,y,w)$, defining polynomial $F$ and $A=u^3x^3$. Write $\Xi=\iota_{\rm Euler}(du\wedge dv\wedge dT\wedge dx\wedge dy\wedge dw)$. Choose a smooth threefold $Y$ mapping by $f$ to $X$, and a smooth complete curve $C$ in it. One can work on a neighborhood of $C$. Choose
$$
                            h\in H^0(C,\det N_{C/Y}).
$$
For constant vectors $a,b$ write $F_a,F_b$ for directional derivatives. Take them general so neither vanishes identically on any component of the curve and they have no common zero there. Use
$$
                  \Phi=\frac{A\,\iota_b\iota_a\Xi}{F_a F_b}.               \tag{1}
$$
First pull the three-form to $Y$, then restrict it as a **section** of $K_Y|_C$. Contract with $h$ by adjunction to get a meromorphic differential on $C$. The test is
$$
                  \boxed{\quad\sum_{F_a=0}\operatorname{Res}_C
                                   (h\, f^*\Phi)\ne0 .\quad}           \tag{2}
$$
Use all points of the indicated fiber of the divisor, with the actual differential even at a multiple zero. A direct computation uses three local variables on $Y$, two defining $C$ and one along $C$. If $h$ has coefficient $h_0$ in the two normal directions and the coefficient of $f^*\Phi$ in that order is $g$, use $h_0 g\,dt$ on $C$ for the last coordinate $t$. One needs transverse derivatives **before** substituting the curve equations.

Here is the justification. Let $\gamma\in H^1(X,\Omega_X^3)$ be the normal connecting class of $A$ contracted into the residue volume. This is the $(3,1)$ double-pole class up to a fixed nonzero scalar by the [normal pairing](cyclic-complete-intersection.md#a-nonzero-alternating-trace-and-what-it-proves). On the two opens use the normal lifts $Aa/F_a,Ab/F_b$. Their difference is tangent and contraction with the volume gives (1) up to sign, by using one of $a/F_a,b/F_b$ as the remaining normal lift. The forms descend from the cone by homogeneity and horizontality. Smoothness makes the gradient system base point free, so the two opens cover a neighborhood of $f(C)$ for general choices.

Thus (2) computes the Serre pairing of the restriction of
$$
                            \xi=f^*\gamma\in H^1(Y,K_Y)
$$
with $h$. Here $\omega_C\otimes K_Y^{-1}|_C=\det N_{C/Y}$. For the implication to the certificate one can compactify the graph and resolve away from the given smooth open. Nonzero restriction forces $\xi\ne0$ there as well. Pairing against a class of type $(0,2)$ on the proper threefold and transposing gives a nonzero protected projection, hence the certificate by the [single-support argument](cyclic-prym-single.md). An image of dimension below three gives zero in (1).

Conversely existence of a certificate gives a smooth projective threefold with $\xi\ne0$. Indeed the [support theorem](cyclic-prym-fixed.md#a-kernel-defined-over-the-rationals) puts the class in the sum of Gysin images. Pair against its conjugate, using primitivity and positivity on $X$, and take a resolution of one contributing prime divisor. Choose an ample bundle $H$ sufficiently positive on this resolution and take the intersection of two general members as $C$. The Koszul sequence gives
$$
 0\to K_Y-2H\to(K_Y-H)^{\oplus2}\to K_Y\otimes\mathcal I_C\to0 .
$$
Here and below the notation for line bundles is additive. The groups $H^1(K_Y-H)$ and $H^2(K_Y-2H)$ vanish by duality and Serre vanishing. Consequently restriction of $H^1(K_Y)$ to $C$ is injective. Duality on $C$ supplies the desired section. This proves necessity allowing the choice of $Y,C$.

## A calculation in one variable

In the preceding necessity argument use four general sections of $H$ to get a finite map $\pi$ to $\mathbb P^3$ with coordinates $[s_0:s_1:s_2:s_3]$. There are no common zeros, and ampleness rules out contracted curves. Take the first two equations of $C$ to be $s_1=s_2=0$. With $t=s_3/s_0$ on this line we get
$$
                \det N_{C/Y}=2H|_C,\qquad
                h=h_0s_0^2,\quad (h_0)_\infty\le 2(t)_\infty .         \tag{3}
$$
The coefficient $h_0$ belongs to the finite function field of the curve over $\mathbb C(t)$. Use all components if needed. With $s_1/s_0,s_2/s_0,t$ as separating coordinates, take the ordinary field derivatives of $f$ to evaluate (1). The coefficient formula continues meromorphically through branch points. Use the differential on the normalized curve. A change of frame at infinity cancels between $h$ and the two normal derivatives.

For sufficiency a convenient way to specify $Y$ is by a three-dimensional function field with a rational map to $X$ and three separating coordinates. Take the normalization of $\mathbb P^3$ in that field. Its smooth locus omits a set of codimension at least two. On the smooth locus the map to $X$ is regular off another such set by properness. The finite images of these bad sets miss a general line. The preimage of a general line is smooth by Bertini and agrees with its normalization. This permits (3) on an affine presentation without finding a global resolution. For a particular nongeneral line one must check the smooth neighborhood, morphism and normal coordinates used in (2).

There is an important saving in the search for $h$. For the complete intersection on a smooth proper $Y$, sections from $H^0(Y,2H)$ always pair to zero. Indeed the dual of restriction sends $h$ to $H^2(\mathcal O_Y)$ by the two connecting maps of the twisted Koszul sequence
$$
 0\to\mathcal O_Y\to H^{\oplus 2}\to 2H\to 2H|_C\to0 .
$$
The first connecting map on $h$ already vanishes for those sections. For sufficiently positive $H$ the quotient by these restrictions is exactly $H^2(\mathcal O_Y)$ by Serre vanishing. Thus in searching with (3) seek extra functions on the normalized curve. Restriction to quadratics in the projective coordinates alone would miss the test.

## Several lines with matching values

Keep a fixed very ample $H$ and take $d\ge2$ general members $s_i=0$, with smooth pair intersections $C_{ij}$, transverse triple points and no fourfold intersection. For example take pullbacks of general planes by the same finite projection. Write $C$ for the reduced union of the pair intersections. Use skew entries
$$
 h_{ij}\in H^0(C_{ij},dH),\qquad
       h_{ij}+h_{jk}+h_{ki}=0\quad\text{at every triple point}.         \tag{4}
$$
For $i<j$ use the normal equations $s_i,s_j$ in order. In (2) replace $h$ by
$$
                     h_{ij}\big/\prod_{k\ne i,j}s_k                    \tag{5}
$$
on this curve and sum over all pairs. Take both polars nonzero at all triple points. Each nonzero total suffices, and for a smooth projective $Y$ with $\xi\ne0$ a choice exists for all sufficiently large $d$. Thus one can fix the degree of the projection, counting all sheets, and vary the lines and the bounds.

Indeed the local model for $C$ at a triple point is the three coordinate axes. Its dualizing differentials are tuples on the normalization with at most simple poles there and sum of residues zero. This follows also by dualizing the normalization sequence, whose local quotient is three copies of the residue field modulo the diagonal. The two independent residue differences give precisely the dual of this quotient. With coefficients in $K_Y^{-1}$, divide a local top form by the two normal differentials on each branch. The residue of its product with (5) uses the third coordinate as parameter. The order $i,j,k$ yields the same sign as its cyclic rotations. All other factors are common units, so (4) is exactly the sum condition. Thus these are all sections dual to restriction. The Serre trace is the sum in (2) since the indicated principal parts are away from the nodes.

For injectivity use the resolution
$$
 0\longrightarrow\mathcal O_Y(-dH)^{d-1}
 \longrightarrow\mathcal O_Y(-(d-1)H)^d
 \longrightarrow\mathcal I_C\longrightarrow0 .
$$
The generators are the products omitting one section. The columns of relations are $s_i\mathbf e_i-s_1\mathbf e_1$ for $i>1$. Locally the ideal is the unit ideal, a pair of parameters, or the three pair products of three parameters. Reducing a relation modulo each $s_i$ forces its coefficient to be divisible by $s_i$, proving exactness. Twist by $K_Y$ and use duality and Serre vanishing as before.

## On the wave equation

Take the [weighted lines](cyclic-prym-wave-lines.md#the-product-and-the-converse) and one nonzero $\Omega_N$, for example the nine-term combination. Let $Y$ now map dominantly and generically finitely to that threefold, and take any nonconstant elliptic mark $e:Y\to E$ on the same cover, with $E$ the fixed elliptic curve there. Write $\Omega$ for the pulled-back three-form. Test
$$
           \xi=\Omega\cdot e^*\lambda,\qquad
                     0\ne\lambda\in H^1(E,\mathcal O_E).
$$
One such nonzero class suffices. Conversely the [wedge criterion](cyclic-prym-wedge.md) and the compact trace give such a class on some cover with some mark. In fact in a holomorphic decomposition by elliptic one-forms at least one summand pairs nontrivially against the conjugate of the volume. This tests the full equation, with the moving terms and all seven third-order adjoints. For a given mark it can detect a pairing even if the whole three-form does not decompose through that mark.

Use (3) or (4)–(5) to form differentials $\psi_{ij}$ on the curves by contracting $\Omega$ with the indicated determinants. The test is
$$
                 \boxed{\quad \sum_{i<j}
                    \operatorname{Tr}_{e|C_{ij}}\psi_{ij}\ne0 .\quad}    \tag{6}
$$
Omit components with constant map to $E$. One evaluation at a general point suffices. Represent $\lambda$ by the principal part $1/u$ at such a point with local parameter $u$. It is nonzero by its residue against a nonzero invariant differential. In the Serre pairing the residues over that point sum exactly the coefficients against $du$ in (6). The total is holomorphic by the node matching and trace of differentials, or directly by varying the point and pairing with the corresponding principal part. For constant components the sum of their residues at nodes is zero at their common image by the residue theorem on each component. On the [moving mark of the lines](cyclic-prym-wave-lines.md#one-moving-point-for-the-prescribed-scalar) all the entries for $\Omega$ and $e$ come from the seven line equations and one implicit solve. No differential equation for a global two-form enters (6).

## Positive example on the Fermat fourfold

Here change $F$ to the sum of the six pure sixth powers. Let $P=(u,v,T)$ and $Q=(x,y,w)$ range on the two plane Fermat curves of degree six. Write $S$ for their product. Take $Y$ to be the projective bundle of lines in
$$
                 \mathcal O_S(-1,0)\oplus\mathcal O_S(0,-1).
$$
It maps by $[l_1P:l_2Q]$ to the fourfold, with tautological hyperplane bundle $B$. For a product of plane cubics $A=P_3(P)Q_3(Q)$ the class on $Y$ on the overlap of the two fiber charts is represented up to common sign by
$$
               \frac{d\lambda}{\lambda}\wedge\omega_A,\qquad
 \lambda=l_2/l_1,\qquad
 \omega_A=P_3(1,v,T)Q_3(1,y,w)
                   \frac{dT\wedge dw}{36v^5y^5} .                    \tag{7}
$$
Here $u=x=1$ on the base chart. To verify this use the two normal lifts from the first and second plane respectively. In the chart $l_1=1$ the affine volume has factor $\lambda^2$ in variables $v,T,\lambda,y,w$. The defining polynomial is $1+v^6+T^6+\lambda^6(1+y^6+w^6)$ and the numerator has factor $\lambda^3$. Using the $v,y$ lifts gives (7). One can use any nonzero plane partial in the corresponding group. Two choices in the same group have difference giving zero after pullback. Indeed in evaluating $\Xi$ with both lifts in one group, the other group must supply three independent directions on its plane cone. This is impossible since the cone has dimension two and even the Euler vector projects to a tangent there. Thus the Čech description works on the two full fiber charts. The base two-form is regular by plane adjunction. Changes of frame of $\lambda$ add a base differential killed by the wedge.

Take sections on $S$ of types
$$
       a:(r+1,r),\qquad b:(r,r+1),\qquad G:(m,m)
$$
with $a,b$ meeting transversely in a finite scheme $Z$, and $D=(G=0)$ smooth and missing $Z$. On $Y$ take the two equations
$$
                   G=0,\qquad l_1a-l_2b=0 .
$$
Their curve is the section $[l_1:l_2]=[b:a]$ over $D$. Here $B|_D$ has type $(r+1,r+1)$ by the two groups of coordinates of the map to the fourfold. The second equation is a section of $B+(r,r)$, so the determinant on the curve has type $(m+2r+1,m+2r+1)$.

For a section $h$ of this type on $S$, the pairing on $D$ becomes, up to an overall sign,
$$
 \sum_{a=G=0}\operatorname{Res}_{D}
       \frac{h}{ab}\frac{\omega_A}{dG}
       \ =\ \pm\sum_{a=b=0}\frac{h}{G}\frac{\omega_A}{da\wedge db}.     \tag{8}
$$
Indeed $\lambda=a/b$ on $D$. In the $l_1=1$ frame the determinant coefficient is $h/b$. Dividing the fiber differential in (7) by the $\lambda$ derivative $-b$ of the second equation supplies the other factor $-1/a$. The two sides of (8) agree up to orientation by taking the residue of $h\omega_A/(Gab)$ first on $a=0$ and using the residue theorem. In the examples $a$ is a union of smooth fibers. At crossings away from $G,b$ the two simple residues cancel. For more general $a$ use the global residue theorem with the two polar groups $(a)$ and $(Gb)$, with the local residue at $a=G=0$ evaluated on the smooth $D$. All the expressions are homogeneous, so the formula uses any convenient local frames. A section of the determinant restricted from the **sum of the two defining bundles on $Y$** gives zero as above. Concretely, for variations of both equations in their given linear systems the numerator $h$ has a factor $a$ or $b$ in each summand and the right side vanishes.

### A small curve

Use $a=T,b=w,G=ux+cvy$ with $c(c^6-1)\ne0$, and $A=u^3x^3,h=u^2x^2$. The curve $D$ is a fiber product over a projective line using $v/u,y/x$ and the relation given by $G$. The branch sets are disjoint by $c^6\ne1$ and $D$ misses $Z$. In the left side of (8) at $T=0$ we have
$$
        v^6=-1,\qquad y=-1/(cv),\qquad w^6=-1+1/c^6,\qquad
                    G_w=-cvw^5/y^5 .
$$
Use $dG$ first in division by $dG$. The 36 residues are each $1/(36c v^6 w^6)$. On the right side use $s=vy$, with $v^6=y^6=-1$. The common result in these conventions is
$$
                  \frac16\sum_{s^6=1}\frac{s}{1+cs}
                    =\frac{c^5}{c^6-1}.
$$
At $c=2$ this is $32/63$.

### One curve for 100 directions

Use $r=3,m=6$ and the following formulas on $u=x=1$, homogenized separately,
$$
 \begin{aligned}
 a&=\prod_{i=1}^4(v-i)\prod_{j=5}^7(y-j),&
 b&=\prod_{i=5}^7(v-i)\prod_{j=1}^4(y-j),\\
 G&=1+2y^6+3v^6+5v^6y^6 .
 \end{aligned}
$$
The two maps by sixth powers have branch values $0,-1,\infty$. The bilinear relation on these powers is invertible and contains no pair of branch values, giving smoothness. The 900 points of $Z$ use $v,y$ both from the first set or both from the second set, with six choices of each of $T,w$. They are transverse and $G$ is nonzero there. Neither $a$ nor $b$ has additional components at infinity.

Sections $h$ of type $(13,13)$ give arbitrary values on $Z$. Already on the 42 points of either factor one interpolates in $T$ through degree five, then in $v$ through degree six, and similarly on the other factor. The cubic sections are independent even on the first 24 points, by Bézout or by the same evaluation. Hence the right side of (8), as $h$ varies, separates all $10\cdot10$ products. This uses the entire canonical system on the product $S$. The weights in (8) are all units there in the sense of evaluation at the points. The model explains why extra determinant sections are useful even for a family whose defining equations give no trace by variation.

## Checks and construction question

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_curve_test.py"
~~~

Use Python 3.10 or later. The replay uses multiplication traces and evaluation in finite étale algebras over the rationals. The cohomology and residue arguments require mathematical review.

For the protected input try a projection retaining the two coordinates of the elliptic mark as functions on the normalized curves, with the remaining equations given by the weighted lines. Look for elements in (3) beyond the restrictions and evaluate (6). An alternative is to choose a family of curves with a varying determinant section on a threefold mapping into the original fourfold and use (1)–(2). The Fermat calculation concerns a different polynomial and does not justify transporting a section to the protected coefficient.

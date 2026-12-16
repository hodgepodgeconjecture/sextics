# A moving surface of genus-ten curves with two independent traces

Use the [same coordinates and numerator weights](cyclic-two-parameter-simplicity.md) as for the protected target, with $F_0=\sum Z_i^6$. A word denotes a monomial by its exponents in order $u,v,T,x,y,w$.

**Result.** On every smooth sextic in the following affine six-parameter family, the two sources $T^3xy^2$ and $u^3xy^2$ admit certificates with pole parameter one.
$$
 F_0+\operatorname{span}\{020400,040200,110031,200202,220002,303000\}.
 \tag{1}
$$
The proof constructs curves over this base and gives existence over $\mathbb C$, without a denominator bound. The base contains two of the six mixed monomials of the fixed sextic, $uvy^3w$ and $u^3T^3$. The two sources belong to the 41-label sector for the original group. Neither is the protected source. The last section explains the obstruction to extending the construction in two specific ways. The fixed certificate remains open.

## The curves and their two-form

Use ternary coordinates $a,b,c$. The smooth plane sextic $g=a^6+b^6+c^6=0$ has genus ten. With independent parameters $p,q$ and $h=pa^6+qb^6+c^6$, set
$$
 M=(a^2,bc,b^2,c^2,ab,ac),\qquad
 (\lambda_i^6)=(p,q+1,q,1,p+q,p+1).
$$
Over the open set where all six entries are nonzero take the finite étale cover choosing the roots. The map $\phi_i=\lambda_i M_i$ embeds the plane by its complete quadrics. Since $F_0(\phi)=gh$, the image of $g=0$ is a smooth degree-twelve curve in the Fermat fourfold. Moving $p,q$ gives actual curve motions.

Here is an explicit [normal-sequence trace](../../docs/03-geometric-support.md#two-forms-on-curve-families). Use the cover $a\ne0,b\ne0$ of $g=0$. Lift an ambient sextic $U$ by the coordinate slots $u,T$ respectively, using $U/F_{0,u}$ and $U/F_{0,T}$ on the curve. The difference represents the boundary class. Wedge with the two parameter motions and contract with the residue volume form. In the homogeneous determinant the two lifts occupy the $u,T$ rows. This follows by using one of the two unit normal lifts to evaluate the hypersurface volume, then subtracting the lifts in the other column. The denominator is a unit times $a^{10}b^{10}$.

In the remaining rows, ordered $x,v,w,y$, the four columns are the Euler vector, the two derivatives and the curve tangent. Divide each row by its constant scale $\lambda_i$ and multiply both parameter columns by six. With $z_i=\lambda_i^6$ the rows become
$$
 \left(M_i,\quad M_i\,\partial_p z_i/z_i,\quad M_i\,\partial_q z_i/z_i,\quad
 (c^5\partial_b-b^5\partial_c)M_i\right).
$$
To read the determinant as a section of $K_C=\mathcal O_C(3)$ divide it by $a$ up to a unit. On the affine chart $a=1$ the last column uses the vector dual to $db/c^5$. Homogenization has the indicated factor since the ternary Euler contraction on that vector is $a$ times the equation differential up to a scalar. Equivalently the determinant has degree eleven while the numerator after multiplication by $U(\phi)$ must have degree $20+3$. The determinant is divisible by $a$.

The resulting Čech numerator, up to a common nonzero scalar, is
$$
 U(\phi)\, abc^3\big((1-p)c^6+(2-p-q)b^6\big).
$$
For the trace take the coefficient of $a^9 b^9 c^5$ after reduction by $c^6=-a^6-b^6$ and modulo $a^{10},b^{10}$. Indeed the connecting map to $H^2(\mathbb P^2,\mathcal O(-3))$ divides the representative by $g$ on the intersection of the opens for $a,b,g$. The surviving monomial represents the generator. To see this directly, the transition to denominators $a^{10},b^{10},c^6$ replaces $g$ by $c^6$ for that monomial since both terms of $a^9 b^9 c^5(g-c^6)$ are divisible by $a^{10}$ or $b^{10}$. Its fraction then reduces to $1/(abc)$. In particular the two values, omitting the common unit and retaining the separate monomial scales, are
$$
 \begin{array}{c|c|c}
 U& M^U&\text{trace}\\\hline
 T^3xy^2&a^2 b^8 c^2&\lambda_T^3\lambda_x\lambda_y^2(p-1)\\
 u^3xy^2&a^8 b^2 c^2&\lambda_u^3\lambda_x\lambda_y^2(1-q).
 \end{array}
$$
Here $M^U$ means the monomial evaluated on $M$. Choose general $p,q$ and repeat after multiplying $\lambda_u$ by a primitive sixth root of unity. This changes the relative sign of the two entries, giving a two-by-two evaluation matrix of full rank.

## Moving the curves in characteristic zero

Give each ternary monomial its exponent vector modulo six. For an ambient monomial $m$ write $\rho(m)$ for the resulting weight after substitution of $M$. Put
$$
 H=\{(0,0,0),(0,2,4),(0,4,2)\}.
$$
Every parameter in (1) has weight in $H$. Vary each of the six quadrics in the span of quadratic monomials of the same weight modulo $H$. Vary both $g,h$ in the degree-six part of weight in $H$. Consider all the coefficients of
$$
 F(\phi)-g h=0 .
$$
By the weight rule only twelve degree-twelve coefficients can occur. At the Fermat seed the differential in the eighteen curve and factor variables surjects onto those twelve coefficients. The [replay](cyclic_veronese.py) proves this over $\mathbb Q(p,q)$, removing root scales by taking variations $\delta\phi_i=\lambda_i d_i$. The columns are
$$
 6z_i M_i^5 d_i,\qquad -h\,\delta g,\qquad -g\,\delta h .
$$
Thus the incidence is smooth over the six-parameter base on an open set containing the two chosen general seeds. Smoothness of the plane curve and independence of the quadrics are open too. The two trace evaluations stay independent on an open set of the fiber product of the two neighborhoods over the base. This uses local extensions of the two vertical tangent vectors at each point, available by relative smoothness. The open set dominates the base.

For a very general member project the supported images of the resulting curve correspondences to the required character. Use the original diagonal group and also the substitutions on the six coordinates induced by the ternary sixth roots annihilating $H$. These preserve all of (1). The additional numerator character is $\rho=(2,2,2)$ modulo $H$. The determinant twist is common, and the holomorphic four-form is outside the original character. Enumeration in the Fermat box gives **exactly the two displayed first-layer labels** in the simultaneous character. This remains a basis on a dense open by the equivariant Jacobian presentation.

For clarity, the combined pullback from this two-dimensional space to holomorphic two-forms on the curve parameter spaces is injective by the two evaluations. Compactify using the universal cycles and resolve as in the [curve-family support criterion](../../docs/03-geometric-support.md#two-forms-on-curve-families). Restriction to smooth complete-intersection surfaces preserves injectivity by weak Lefschetz. The adjoint images of type $(1,3)$, projected to the inverse residue character, therefore pair with the entire two-dimensional space with rank two by Poincaré duality. The images are divisor-supported, also after projection by the finite group. Conjugating gives the full simultaneous $(3,1)$ space supported. This use of two independent evaluations avoids inferring support of a particular input from a single nonzero pairing.

The [prescribed-support theorem](../../docs/01-certificates.md#prescribed-support-and-pole-multiplicity) now gives the two certificates at a very general member. Descent to the generic point, normalized trace and [specialization](cyclic-two-parameter-simplicity.md#from-the-relation-to-the-protected-certificate) give the assertion on every smooth member of (1). This proof does not use simplicity on the smaller base. Its extra symmetry separates the protected source, whose $\rho$ is zero.

## What goes wrong in extending the construction

Now allow all six quadrics and both sextics to vary without the $H$ restriction. The full differential has rank 74 in 91 rows, with 92 columns. It splits by ternary weights. The replay gives the kernel weights as zero and the six permutations of $(0,1,5)$.

**The straight line fails in first order at the general seed.** Among the six terms in the protected velocity $S$, the only obstructed block is $(1,2,3)$. Write its polynomials as $ab^2c^3$ times a linear combination of $a^6,b^6,c^6$. Its image is the span of $g,h$. The two terms contributing are $u^3vxy,vT^3xy$. Their coefficient triple up to a unit is $(\lambda_u^3,\lambda_T^3,0)$. Membership would force $p(q-1)^2=q(p-1)^2$, false at independent $p,q$.

**Passing first order and arithmetic simplicity together is still insufficient.** Consider the following three alternative velocities.
$$
\begin{aligned}
 D_1&=-040200-110031+020040+040110,\\
 D_2&=-220002-013200+000123-103011,\\
 D_3&=+310200-020400-040020+303000.
\end{aligned}
$$
Each individual term is in a surjective block of the differential. The [arithmetic proof](cyclic-two-parameter-simplicity.md) works with these three velocities. The same end test, using six composites, has rank 1,066 at both primes. Alternating middle elimination leaves $62,24,4,2,0$ columns. Higher-order invariant coefficients could in principle arrange a prescribed member without altering that arithmetic argument.

But no invariant second-order correction to the ambient family can lift this general seed along $D_2$. The block $(5,4,3)$ is a single row with no differential columns. No invariant ambient sextic restricts to that weight. Neither a pair of kernel weights nor a kernel weight plus a weight in $D_2$ sums to it, so arbitrary choices of first-order lifts have no effect on this row. The sole contributing pair is $P=220002$ and $Q=000123$.

Strip off the nonzero root scales of the two monomials and take their signs positive for the calculation. For $P$ the restricted term is $a^6b^2c^4$ and a first-order correction is
$$
 d_x=-\frac{(q-1)b^2}{6(p-q)},\qquad \delta g=\frac{b^2c^4}{p-q},\qquad
 \delta h=-q\,\delta g.
$$
For $Q$ the term is $a^5b^2c^5$ and only $d_w=-b^2/(6(p+1))$ is needed. The mixed term in the indicated row is
$$
 2a^5 b^2 c^3d_w+a^5 b^2 c^3d_x
 =-\frac{(p-1)(q+1)}{6(p+1)(p-q)}\,a^5 b^4 c^3 .
$$
It is nonzero. Restoring the signs and scales multiplies it by a unit. This excludes the specified velocity for a smooth deformation through the general seed in this construction. It leaves other velocities, other curve families and singular or ramified degenerations open.

Run from the repository root

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/cyclic_veronese.py
~~~

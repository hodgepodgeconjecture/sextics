# The two-dimensional spans with vanishing middle coefficient

Use the [degree-two section equations](cyclic-quartic-sections.md#degree-two-at-five) at five, on the **fixed** target. Write
$$
 X=P s^2+Qst+S t^2,\qquad R=st B,\qquad
 D=s^2t^2(s^2+t^2).
$$
In this note $B$ reduces to zero, and the columns of $X$ span a two-space $\Lambda$ in the reduction. Normalize by weighted projective scaling. The valuation is normalized by $v_5(5)=1$.

**Result.** There are 756 possible totally isotropic planes $\Lambda$. At 648 of them the reductions of horizontal components have dimension at most one. At the remaining 108, the only way to get a two-dimensional special component with general point of rank two is for **both marked evaluations to lie in the same specified one-space**, allowing one of them to vanish. This conclusion includes ramified lifts. It is a necessary condition. The rank-one spans of $X$ are separate.

## The first divided constraint on a plane

The planes satisfy $\Lambda^{[5]}=\Lambda^\perp$, hence are defined over the field of 25. Take a basis $e,f$ and write the reduced $X=e u+f v$ with $u,v$ independent binary quadratics. Let $V$ be their two-dimensional span. Lift the basis arbitrarily to the unramified integers. Form the binary sextic obtained by substituting $e u+f v$ in $M_0$ and dividing by five. Its central coefficients at indices $2,3,4$ modulo five are $c_2,c_3,c_4$. They do not depend on the lifts since changing those adds only terms in $(u^5,v^5)$. The replay uses the binomial coefficients divided by five for these three terms and the mixed coefficient $1/7$ reduced to three.

Put
$$
 Z=u^2v^2(c_2 u^2+c_3uv+c_4v^2),\qquad
 h(u,v)=c_2 u^2+3c_3uv+c_4v^2.
$$
Under a basis substitution with matrix $A$ the new quadratic is $\det(A)^2 h\circ A$. This polynomial identity in characteristic five is checked in the replay. Thus rank, radical and incidence with the roots of $\ell=T^3+v_{\rm base}xy$ on $\Lambda$ are intrinsic. The three roots of $\ell$ are distinct on every plane.

| Rank of $h$ | Common roots of $h,\ell$ on the line | Planes |
|---|---:|---:|
| 2 | 0 | 648 |
| 1 | 1 | 108 |

The [replay](cyclic_quartic_planes.py) enumerates reduced row echelon bases over $\mathbb F_5[\sqrt 2]$ and tests the dot products and homogeneous gcds, including roots at infinity. For rank one denote the unique zero of $h$ by $o$. The 108 planes can also be identified directly. Choose $z$ among the base coordinates $v,T,x,y$ other than $T$ and call the two remaining coordinates $i,j$ in order. Set $z=\alpha T$, $i=\beta j$ with $\alpha^6=\beta^6=-1$. There are $3\cdot6^2=108$ distinct such planes. They are isotropic, and $vxy=\alpha\beta Tj^2$. Taking coefficient lifts with the same sixth powers makes the pure sixth powers cancel exactly. The central term left after division is a nonzero multiple of $T^4 j^2$, so $h$ is proportional to $T^2$. This accounts for every rank-one case.

Let $b=v_5(B)$ be the minimum coefficient valuation. The following congruences are in degree twelve, modulo
$$
                         u^5 S_2+v^5 S_2,                     \tag{4}
$$
where $S_2$ is the space of binary quadratics.

* If $b\ge1/3$, then $Z\equiv D B_0^3$ for some quadratic $B_0$ over the residue field, zero for $b>1/3$. Take the reduction of $B/5^{1/3}$ after extension.
* If $0<b<1/3$, then $0\equiv D B_0^3$ where $B_0$ is a nonzero leading quadratic obtained by dividing by an element of valuation $b$.

Indeed decompose the actual four rows into their two lifted basis directions and two complementary directions. The latter coefficients have valuation at least $\min(1,3b)$. Otherwise the leading error would be a nonzero term in (4). The linear map on the complement is injective since $e^{[5]},f^{[5]}$ pair perfectly with it and $u^5 S_2,v^5 S_2$ have zero intersection, even for quadratics sharing one linear factor. All higher powers of the transverse displacement have strictly larger valuation. Upon division at the stated order only its linear image, the indicated central terms and the cubic in $B$ can contribute. The terms $kRM_1,kR^2M_2,k^2(st)^2J^2$ have higher valuation.

## The case below one third

At the four missing indices $3,4,8,9$, the space (4) is zero. The [four equations](cyclic-quartic-sections.md#degree-two-at-five) therefore force $B_0$ proportional to $st$. Then $(st)^5(s^2+t^2)$ belongs to (4) only if $st\in V$, by independence of the nine monomials $s^{5i}t^{10-5i}S_2$ for $0\le i\le2$.

There is another constraint even in this lower valuation range. For $B=\alpha s^2+\beta st+\chi t^2$, the index 4 term $\alpha(\alpha^2+3\beta^2+3\alpha\chi)$ has valuation at least one by (1) of the section note. Thus $v_5(\alpha)\ge1-2b$, and the same holds for $\chi$ by index 8. The index 3 and 9 terms of $DB^3$ have valuation at least $2-3b>1$. Divide those equations by five. Their Fermat coefficients are multiples of five as polynomials, so we simply evaluate the divided coefficients on the reduction. They are the corresponding coefficients of $Z$.

After exchanging $s,t$ if needed, write $X=e(s^2+\delta t^2)+f st$ in the reduction, with $e,f$ now the associated basis. Index 3 forces $c_3=0$, that is, orthogonality of $e,f$ for $h$. For $1+\delta\ne0$, the points $[(1+\delta)e\pm f]$ are two distinct roots of $\ell$. Fix representatives $p,q$ of the two roots. Up to common scale there is just a relative scalar $z$ and the parameter $\delta$. Orthogonality requires $h(p)=z^2 h(q)$, which has finitely many nonzero solutions since both values cannot vanish. This gives dimension at most one. For $\delta=-1$, $[f]$ is a marked root and $e$ has two coefficients after scale. Orthogonality cuts one unless $[f]=o$ in the rank-one case. In this exception both evaluations are in the radical.

## Quadratics with a common factor at or above one third

Write $X=k_1(es+ft)$ with $k_1=a s+b_1 t$. If $k_1=s$ or $t$ up to scale, the two marked evaluations determine two distinct roots and leave at most one relative scale. Otherwise (4) and $Z$ are divisible by $k_1^5$. In $D$ the multiplicity of $k_1$ is at most one. Therefore $B_0$ is a multiple of $k_1^2$, possibly zero. After removing $k_1^5$ we must match the coefficients at indices 3 and 4 of the resulting septic, modulo $s^5 S_2+t^5 S_2$. For some $\rho$ this requires
$$
 b_1(c_2-\rho)+a c_3=0,\qquad a(c_4-\rho)+b_1 c_3=0,
$$
so $ab_1(c_2-c_4)+(a^2-b_1^2)c_3=0$.

For $k_1\ne s\pm t$ projectively, $e+f,e-f$ map to two distinct marked roots. The last equation cuts the two variables consisting of $[a:b_1]$ and the relative scale. Indeed $3c_3$ is proportional to the difference of the values of $h$ at the scaled representatives of those two roots. It cannot vanish identically in the relative scale. For $k_1=s\pm t$, the equation says $c_2=c_4$, or orthogonality of $e+f,e-f$. One of these maps to a marked root and the other is unrestricted up to this equation. It cuts one dimension unless the marked root is the radical. In that case the other evaluation of $X$ itself is zero.

## Coprime quadratics at or above one third

Over the algebraic closure there are independent linear forms $l,m$ with $V=\langle l^2,m^2\rangle$. Indeed the line of quadratics meets the conic of squares in two distinct points, as a tangent would correspond to a common factor. In these coordinates the quotient by (4) keeps exactly indices 3 through 9. Write $d_i$ for the coefficients of $DB_0^3$ in $l,m$. Since $h$ never has rank zero, $B_0\ne0$. We require
$$
 d_3=d_5=d_7=d_9=0,\qquad
 h_{\rm new}(u,v)=d_4u^2+3d_6uv+d_8v^2                    \tag{5}
$$
in the associated basis for $l^2,m^2$. It suffices to use the second equation up to scale.

### Dimension of the odd coefficient locus

The pairs $(V,[B_0])$ satisfying the four odd equations have dimension at most one. The family of $V$ here is an irreducible open in a projective plane. The projection is closed on this open by properness of $[B_0]$. It misses the test point $s=m,t=l+m$, as the replay checks by three affine Gröbner bases.

Only finitely many $V$ can have a positive-dimensional fiber. Indeed such a fiber must meet both lines setting an outside coefficient of $B_0$ to zero. If the coefficient of $m^6$ in $D$ is nonzero, then setting the $m^2$ coefficient of $B_0$ to zero forces its $lm$ coefficient to vanish by index 9. So $B_0$ is proportional to $l^2$ at that point, forcing indices 3 and 5 of $D$ to vanish. Interchanging the axes gives indices 1 and 3 if the other outside coefficient of $D$ is nonzero. With both outside coefficients nonzero the involution changing the sign of $m$ therefore preserves the four-point root set of $D$. Only finitely many projectivities can do this. If one axis is a root of $D$ and the other is not, the forced coefficient next to the nonzero end is a directional derivative of $D$ in the fixed root direction, evaluated on the varying axis. This binary quintic is nonzero, since the two first partials of $D$ are linearly independent. Both axes roots give only finitely many choices as well. Finally a fiber cannot be the entire projective plane of $B_0$. Cubes of quadratics span all sextics by polarization, and no nonzero $D$ times all sextics can have those four coefficients zero.

### Reconstructing the row choices

The row choices up to scale identify the line of values $[l^2:m^2]$ with $\mathbb P(\Lambda)$. For rank two in (5), this projectivity must match the two roots of the two quadratics and send one marked evaluation to an $\ell$ root disjoint from them. That leaves finitely many choices. For rank one, we have the same finiteness if both evaluations are distinct and neither maps to $o$, by matching the radical and the two evaluations. The remaining details control the possibility of a free projectivity parameter.

### When one evaluation maps to the radical

It suffices to use $(s,t)=(1,1)$ by changing the sign of $t$. For a binary form $F=DB_0^3$ of degree twelve let $J_F$ be the binary sextic represented in $s=1$ by the coefficient of $y^3$ in $F(1,x+y)$. Explicitly only indices $3,4,8,9$ can contribute, with multipliers $1,4,1,4$ modulo five. Its zero condition is intrinsic. Adding a multiple of the point to the differentiating direction changes no third coefficient, since $\binom{12-j}{3-j}=0$ modulo five for $j=0,1,2$. Changing directions thus scales the third coefficient by the cube of the transverse multiplier. Equivalently the coefficient at a point and direction is their determinant cubed times the homogeneous sextic at the point.

By (5) both coordinate axes are roots of $J_F$. If the marked evaluation maps to the radical then $(1,1)$ is also a root. In fact in $l,m$ coordinates the sextic is $lm(4d_4 l^4+d_8m^4)$, and for the marked coordinates $(l_*,m_*)$ we have
$$
 d_4 l_*^2=d_6 m_*^2,\qquad d_6 l_*^2=d_8 m_*^2 .
$$
The sextic cannot vanish identically. Writing $B_0=a s^2+b_1 st+c t^2$, vanishing of indices $3,4,8,9$ in the original coordinates would give $B_0$ proportional to $st$ as before. In the new coordinates we would have $d_4=d_8=0$, inconsistent with rank one.

The single equation $J_F(1,1)=0$ factors as
$$
 (c-a)\big(a^2-ac+c^2+2b_1(a+c)-2b_1^2\big)=0 .
$$
On each component only finitely many $[B_0]$ can work. To check this, restrict first to the open with six distinct roots of $J_F$. Choosing two distinct ordered roots for the axes is finite étale there. Conditions (5) and the two marked relations are closed on this finite cover, so it suffices to miss a point on each component. The replay checks the line at $[1:0:1]$ and the smooth conic at $[1:2:3]$. It verifies separability using the determinant of the two linear forms in the fifth powers in $J_F$ and checks the two charts of distinct axes by Gröbner bases. The complement of the separable open on each component is finite. For any nonzero $J_F$ there are only finitely many axis pairs.

Thus if the two marked evaluations are distinct and one is the radical, at most one parameter remains for the projectivity matching both. If both map to the radical we retain the exception in the claim.

### Equal evaluations

If the two marked evaluations coincide, $V$ contains $s^2-t^2$. The two axes can then be written, up to scale and exchange, as $(1,r),(r,1)$ with $r^2\ne1$. Indeed the two squares have equal projective evaluations at the marked points exactly when the swap of $s,t$ interchanges their linear forms projectively. This also follows by expanding the determinant of the two evaluations. Use $s=l+rm,t=rl+m$.

For rank one the replay imposes the four odd equations and $d_4d_8=d_6^2$ in these coordinates. Invert $r^2-1$ with one auxiliary variable and dehomogenize the coefficients of $B_0$ in $l,m$. The $l^2$ and $lm$ charts give dimension zero or the unit ideal, and exchange covers the last chart. There are finitely many choices. Matching an evaluation different from the radical as well as the radical itself leaves at most one parameter. This proves the result in all cases.

## What remains

For rank two of the projected rows, a surface would have to specialize on a rank-one $h$ plane with both evaluations in its radical. In particular if $\lambda$ is any linear form on $\Lambda$ cutting out that radical, then $\lambda(X)$ is a nonzero multiple of $s^2-t^2$. One can take $\lambda=T$. This is compatible with the lower valuation case, the common factor boundary and a finite set of coprime configurations in (5). Higher lifting equations at these points, and the collapsed rank-one spans of the four projected rows, remain to be determined.

~~~sh
python research/cyclic-triple-residual/cyclic_quartic_planes.py
~~~

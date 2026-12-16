# Three reflections and a first-order family at Fermat

Use the [deformation line](cyclic-prym-line.md) $F_0-tS$, where $F_0$ is Fermat and $S$ is the sum of the six mixed sextics with coefficient one. Put $r=v+x$, $s=v-x$. Sign changes of $T,r,s$ independently preserve $F_0$, since
$$
        v^6+x^6=(v^2+x^2)^3-3(v^2+x^2)(vx)^2.
$$

**Results for review.** There is a seven-dimensional family of smooth genus-17 curves on $X_0$ for which the embedded curves lift individually to first order along $S$. The family has four independent protected cylinder two-forms, each of rank six. At the points in the open studied here the whole Fermat Hilbert scheme has **three** smooth branches of dimension eight. They meet along the seven-dimensional family. In the relative Hilbert scheme on the original line one has **$t^2=0$** locally. This excludes even ramified lifts of the individual general curves. It does not use persistence of any reflections in a proposed lift.

The calculation concerns deformations of curves. A deformation of a map from a threefold need not deform individual fibers of a ruling. The separate [image symmetry test](cyclic-prym-map-symmetry.md) excludes that application too for these families whenever they retain a reflection exchanging $v,x$ up to signs.

## 1. A curve and seven actual motions

Take binary quadratics $a,b,c$ in $y,w$ and a linear form $l$ satisfying
$$
            a^3+b^3+c^3-3ac l^2+y^6+w^6=0 .
$$
Use the four quadrics
$$
    u^2=a,\qquad T^2=b,\qquad v^2+x^2=c,\qquad vx=u l.             \tag{1}
$$
This gives an explicit point on the larger locus of curves invariant under the three reflections. Modulo 43 use
$$
  a=(24,37,16),\qquad b=(6,26,29),\qquad c=(40,35,8),
               \qquad l=(2,3)
$$
in ascending powers of $w$. The identity holds and $ab(c^2-4a l^2)$ has eight distinct roots. This gives a smooth connected complete intersection $C$ of four quadrics. Indeed, over the smooth conic $u^2=a$ take independent square roots of $b,c+2ul,c-2ul$, giving $T,r,s$. The three branch sets are nonempty, reduced and disjoint. Over the roots of the last binary quartic the conic is étale and at most one factor vanishes. Thus the resulting cover is smooth and connected. There are no points with $y=w=0$. Adjunction gives $K_C=\mathcal O_C(2)$, degree 32. In the homogeneous ring $R$ of $C$ the squarefree monomials in $u,T,r,s$ form a basis over the binary ring, by the successive monic relations.

Set
$$
     J_1=a^2-cl^2,\quad J_2=b^2,\quad J_3=c^2-al^2,
                    \qquad J_4=-2cul .
$$
The six $J_i y,J_i w$ for $i=1,2,3$ span all binary quintics, and $J_1,J_2,J_3,cl y,cl w$ span all binary quartics. Their determinants modulo 43 are 22 and 34. The first test implies the seven coefficient equations above have full Jacobian rank in $a,b,c$ alone. Fix $l$ and lift by a nonsingular minor after fixing the free coordinates. All the nonvanishing tests below persist at the resulting characteristic-zero point. In particular these are open conditions on the relevant loci.

### The Hilbert chart

Nearby curves in projective space are complete intersections. In detail, $H^1(\mathcal I_C(2))=0$ by the Koszul resolution. Thus the four quadrics lift along any embedded infinitesimal deformation and generate the relative ideal by Nakayama. Conversely the nearby planes of four quadrics give a flat family of complete intersections. Use the Grassmannian chart with displacements $(D,E,G,H)$ on the right sides of (1), each in $R_2$, represented by squarefree forms in $u,T,r,s$. Under the reflections each original equation is invariant. The condition for lying on the sextic has values in $R_6$ by projective normality. These same monomial representatives trivialize the degree-six quotient near the point by freeness and reduction on the central fiber.

Its differential in the curve coordinates is
$$
            M(D,E,G,H)=3(J_1 D+J_2 E+J_3 G+J_4 H).
$$
Denote the three signs by the same letters $T,r,s$, and write characters as products of signs. The ranks are as follows.

| Character | Source | Target | Rank |
|---|---:|---:|---:|
| trivial | 20 | 13 | 13 |
| each one sign | 12 | 11 | 11 |
| each two signs | 4 | 9 | 4 |
| all three | 0 | 7 | 0 |

Indeed $R_2$ in the trivial character consists of binary quadratics and $u$ times binary linear forms. The first three columns give the two target summands by the quintic test. In a one-sign character $i$, the terms $i$ times binary linear forms likewise fill the $i$ times quintics. For $ui$ times quartics use the quartic test. The fourth column on $ui$ itself reduces to $i$ times a binary quintic. Thus the unconstrained coordinate for the tangent kernel can be taken as the coefficient of $ui$ in $H$. For a two-sign character use the independence of $J_1,J_2,J_3,J_4$. This proves the ranks, including over characteristic zero.

It follows by the implicit function theorem that the three-reflection fixed locus is smooth of dimension seven. For any specified two reflections the fixed locus is smooth of dimension eight, by including the one-sign character for the remaining coordinate. These larger families admit a simple description. For instance, retaining the reflections of $r,s$, take an elliptic complete intersection of two quadrics in $(u,T,y,w)$ and specify the two remaining squares $r^2,s^2$ as quadratics on it. In the notation $v^2+x^2=c'$, $vx=d'$ the equation on the elliptic curve is
$$
             (c')^3-3c'(d')^2+u^6+T^6+y^6+w^6=0.
$$
Here $c',d'$ can depend on all four remaining variables. At (1) this elliptic curve is smooth by the branch test. The description follows by solving the two independent invariant equations for $r^2,s^2$ near this point. The same elimination applies for the other choices of two reflections.

### The first-order direction

Throughout a neighborhood in the seven-dimensional family, $S$ is in the image of $M$. Indeed it has only trivial and one-sign components, and the surjectivity there persists on the fixed locus. At (1) its restriction is
$$
   S_0=uTb(a+yw+yl)+a^2yl+a x y w^2+u v y^3w .
$$
In contrast, $Tw^3v^2$ has a nonzero three-sign component and is outside the image. These statements concern the embedded deformation equations and do not require a smooth full Hilbert scheme.

## 2. Four cylinder forms on this locus

Let $h,k$ be tangent displacements in the seven-dimensional locus. For a sextic $A$, the cylinder two-form evaluated on $h,k$ is, up to a nonzero scalar, the image of
$$
              A (h_3 k_4-h_4 k_3) \quad\text{in }(R/(J_1,J_2))_{10}.
                                                                    \tag{2}
$$
Here the indices refer to the four equations in (1). The two displayed binary quartics have no common zero. This holds at the indicated reduction and hence after lifting.

To see (2), put $N=N_{C/X_0}$. In the normal sequence
$$
           0\longrightarrow N\longrightarrow
            \mathcal O_C(2)^4\xrightarrow{M}\mathcal O_C(6)
                 \longrightarrow0
$$
take the two local lifts $A e_i/(3J_i)$ on $J_i\ne0$ for $i=1,2$. The connecting class paired with $h\wedge k$ in $H^1(\det N)=H^1(K_C)$ is the cylinder value, by the [normal trace calculation](cyclic-prym-obstruction.md). Use the determinant in the middle bundle and divide out the last normal factor by a local lift of one. This gives the Čech fraction with numerator (2) and denominator $J_1 J_2$, up to sign and scalar. The connecting map for the two quartics twisted to degree ten identifies the quotient in (2) with $H^1(\mathcal O_C(2))$, since $H^1(\mathcal O_C(6))=0$. Equivalently it is the socle of the complete intersection of degrees $2,2,2,2,4,4$.

Only the three-sign part of $A$ contributes. In degree ten the quotient is the product of $uTrs$ with the degree-six socle of the binary ring modulo $J_1,J_2$. For the protected labels
$$
             v^2T^3y,\qquad v^2Tw^3,\qquad v^2Ty^3,\qquad v^4Ty
$$
the three-sign terms are $Trs/2$ times $by,w^3,y^3,cy$, respectively. Apply (2) to a basis of the seven motions. The four skew matrices have rank six each and their span has dimension four modulo 43. These are maximal ranks, so both assertions hold in characteristic zero on an open of the seven-dimensional family. This is detection on actual motions. In particular each nonzero value can be retained on a smooth surface slice with the two indicated tangent directions.

The volume-character numerator directions for the full group of 18 have zero cylinder on this locus. Indeed a Fermat box monomial there has $m_T=0,3$, $m_u-m_w=0\bmod3$ and $m_x+m_y+m_w$ even. A three-sign term would need $m_T=3$ and even $m_v+m_x\ge2$. The product $vx$ has no $rs$ term, and for $v^2$ or $x^2$ the remaining single factor would have to be $u$ by parity, contradicting the order-three condition. The same reflection argument works on the fixed locus near (1) since the canonical character of the three reflections is their product.

## 3. The second equations and ramification

Allow four independent parameters, one for each of the trivial and three one-sign parts of $S$, and multiply these parts by $t_0,t_T,t_r,t_s$ respectively. Change the sign of each parameter according to its character. This makes the relative chart equivariant. Its diagonal $t_i=t$ is exactly the original line.

Solve out the 58 independent linear equations formally using invariant complements by character. The remaining formal coordinates are seven trivial motions, three one-sign motions $d_T,d_r,d_s$ and the four parameters. The remaining equations take values in the cokernel of $M$. For a distinct pair $i,j$ of signs the five equations of character $ij$ belong to
$$
                       (d_i,t_i)(d_j,t_j).                          \tag{3}
$$
This follows for every monomial by equivariance, also at higher orders. The four quadratic coefficients in this ideal have ranks 4, 4, 3 for the pairs $(T,r),(T,s),(r,s)$ respectively modulo 43. The coefficient of $d_i d_j$ is nonzero in each case. Only the two ranks four and those three nonvanishings are needed in characteristic zero.

Thus for the first pair the five equations generate all of (3) by Nakayama. On the diagonal this forces $t^2=0$. In particular no nonconstant arc on this deformation line, even with arbitrary ramification, lifts the individual curve. On the central fiber each pair gives $d_i d_j=0$ by the same argument. All remaining equations already belong to the ideal of these three products, since their characters use at least two different signs. This proves the claim about the full Fermat Hilbert germ. The same rank and equivariance proof applies along an open of the seven-dimensional family. This gives a concrete failure of the smooth-Hilbert hypothesis in the [variational criterion](cyclic-prym-variational-ext.md).

### Computing the four coefficients

For clarity one can compute all the needed quadratic terms on the diagonal alone. Let $z=(D,E,G,H)$ be displacements in (1) to first order in $\epsilon$, and $t=\epsilon h$. Let $H_u$ denote the coefficient of $u$ in the chosen representative, which is at most linear in $u$. The second term for a first-order lift $M z=h S_0$ is the image modulo $M$ of
$$
\begin{aligned}
 R(z,h)={}&3(a D^2+b E^2+c G^2-DG l^2)
                  -6GulH-3cH^2-6clD H_u\\
          &-h\{uT(Db+aE+y(w+l)E)+HyTb+2aDly+uaHy+Dxyw^2\}.
\end{aligned}
$$
Indeed substitute $a+\epsilon D,b+\epsilon E,c+\epsilon G,ul+\epsilon H$ for the four left sides of (1) in $F_0-\epsilon h S$. For the square of $ul$ use $(a+\epsilon D)l^2$. Reduction of the linear term $-6culH$ uses the same varying $u^2$, giving the term with $H_u$. All other first-order terms after the displayed substitution are already squarefree in the four root variables. A choice of second-order displacements adds only an image of $M$.

Choose $z_0$ solving $M z_0=S_0$ with the free $ui$ coefficients of $H$ zero, using elimination separately in the character blocks. Let $z_i$ be the kernel motion with that one coefficient equal to one and of character $i$. Project these vectors to the pair cokernel after evaluating the following four polynomials:
$$
 R(z_0,1),\quad R(z_0+z_i,1)-R(z_0,1),\quad
 R(z_0+z_j,1)-R(z_0,1),\quad R(z_i+z_j,0).
$$
By the character condition they give precisely the coefficients of $t_i t_j,d_i t_j,t_i d_j,d_i d_j$ in (3). Elimination uses only nonzero minors at the reduction, so it can be made compatibly in characteristic zero. In particular the full-rank tests are nonvanishing tests, not deductions from failure to find a modular point.

## Replay

Use Python 3.10 or later, NumPy, SymPy, PyYAML and python-flint.
~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_three_reflections.py
~~~
The [replay](cyclic_prym_three_reflections.py) checks the curve, two binary determinants, all character ranks, the projected second equations and the four cylinder matrices. For all seven required evaluations of the quadratic formula it independently substitutes the actual sextic and reduces by the perturbed monic relations modulo $\epsilon^3$. The geometric arguments are for review. Prepared with OpenAI Codex assistance. No protected certificate is asserted.

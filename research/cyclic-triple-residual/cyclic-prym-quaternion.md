# A quaternion norm with five independent physical traces

**Construction for review at the [fixed sextic](../../data/cyclic-triple-residual/instance.rec).** A moving rank-three quadric and a binary quadratic form give four local motions on the fixed member. The space of alternating pairs maps to cohomology with rank **five**. The only kernel is the line of pairs keeping the quadric fixed. Thus even one motion of the quadric and an independent motion of the other coefficients suffice. These are complete traces from actual algebraic families in characteristic zero. They reach the rotation-fixed summand $W$. The protected pair $V$ is still open.

For any chosen contributing plane of motions we can also leave the cubic pullbacks on an algebraic family of dimension at least **59**, preserving both infinitesimal motions and the nonzero matrix test. In this enlarged family we still need to integrate the two motions with the member fixed. This distinction is essential for [propagation](cyclic-prym-cubic-locus.md). The construction uses the [graded trace argument](cyclic-prym-determinant-pair.md#why-the-trace-gives-support) and is motivated by the [normal lift calculation](cyclic-prym-bundle-lifts.md). The note and [replay](cyclic_prym_quaternion.py) were prepared with OpenAI Codex assistance.

## A quadratic form with its discriminant

Use $z=(u,v,x,y,w)$, with record order $(u,v,T,x,y,w)$ when including $T$. The $G$ weights are $(2,0,0,3,3,1)$ modulo six, and $\delta$ rotates $T$ by a primitive cube root. Use
$$
 \begin{aligned}
 \Delta&=AC-B^2,\\
 \eta&=Ar^2+2Brs+Cs^2-d^2\Delta,\\
 \Phi&=Y^2+\eta+fg+hi .
 \end{aligned}                                                       \tag{1}
$$
The slots are as follows. Initially require every exponent of $T$ divisible by three.

|Slot|$Y$|$r$|$s$|$d$|$A$|$B$|$C$|$f$|$g$|$h$|$i$|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|Degree|3|2|2|1|2|2|2|2|4|3|3|
|Weight|0|0|3|3|0|3|0|4|2|3|3|
|Dimension|8|4|3|2|4|3|4|3|12|8|8|

Take generators $e_1,e_2$ with $e_1^2=A,\ e_2^2=C,\ e_1e_2+e_2e_1=2B$. Then $e_{12}=e_1e_2-B$ anticommutes with them and squares to $-\Delta$. In the ordered basis $1,e_1,e_2,e_{12}$ the matrix of left multiplication by $r e_1+s e_2+d e_{12}$ is
$$
 \Gamma=\begin{pmatrix}
   0&G&H&-d\Delta\\
   r&Bd&Cd&-H\\
   s&-Ad&-Bd&G\\
   d&-s&r&0
 \end{pmatrix},\qquad G=Ar+Bs,\qquad H=Br+Cs .
$$
Here $G$ in the matrix just denotes this polynomial. We have $\Gamma^2=\eta I$ identically, including on the discriminant. Take $\iota^2=-1$ and the graded tensor sum of the three factorizations with block pairs
$$
                (YI+\iota\Gamma,YI-\iota\Gamma),\qquad
                                  (f,g),\qquad (h,i).
$$
This has size 16 in each parity. In the first factor the degree offsets of the four basis vectors are $(0,1,1,2)$ on both sides. Matrix entries have degree three plus the column offset minus the row offset, including the diagonal $Y$. Use offsets $(1,0)$ for the two parities in the second factor and $(0,0)$ in the last. Thus spatial scaling is degree three times diagonal conjugation as required for the graded trace argument.

Write $\mathrm d$ for the full differential in space and in the parameters of the motion. Up to a common nonzero factor the trace to use is the coefficient of spatial volume in
$$
       \mathrm dY\wedge\operatorname{tr}((\mathrm d\Gamma)^3)\wedge
              \mathrm df\wedge\mathrm dg\wedge\mathrm dh\wedge\mathrm di .    \tag{2}
$$
Indeed in the supertrace of the eighth power only the distribution $4,2,2$ contributes. Different factors commute after including the exterior signs and parity signs. The two scalar factors each require two derivatives. The first supertrace is twice the ordinary trace of the square of $\mathrm d(YI+\iota\Gamma)\wedge\mathrm d(YI-\iota\Gamma)$. Expand and use vanishing of the trace of the fourth power of a matrix of one-forms by cyclicity. This gives (2). In particular all derivatives of the moving $A,B,C$ count.

By the [surface trace proof](cyclic-prym-matrix-trace.md#identifying-the-supported-class) with the cited grading adjustment, a nonzero result modulo the six partials for **actual motions** gives a supported primitive class of type $(1,3)$. In (2) the total $G$ weight is zero including the spatial volume, since $\Gamma$ transforms by diagonal conjugation with basis weights $(0,0,3,3)$. Initially all slots are also fixed by $\delta$. The resulting classes are therefore in $W$. For four local parameters one can use the same proof on smooth surface slices.

## Lifting a small point

Use the fixed polynomial
$$
 F=T^6+\sum z_i^6+\tfrac57
       ((u^3+uwy+vxy)T^3+u^3vxy+u^2w^2xy+uvy^3w).
$$
The following slots satisfy $\Phi=F$ modulo five.
$$
\begin{array}{ll}
 Y=T^3,& r=v^2+3x^2+4y^2,\\
 s=uw+vx+3vy,&d=x+2y,\\
 A=v^2+4x^2+2xy,&B=3vx+3vy,\\
 C=2v^2+2x^2+4xy+2y^2,&f=u^2-xw,\\
 g=u^4+u^2xw+w^2(4v^2+4x^2+xy+3y^2),\\
 h=w^3+2v^2x+3x^3+2x^2y+4v^2y+3y^3+uvw,\\
 i=w^3+2v^2x+x^3+4x^2y+3xy^2+v^2y+2y^3+4uvw.
\end{array}
$$
To find such points one can set $f=u^2-w\ell$ for a binary linear form $\ell$ and $Y=T^3+\tfrac5{14}(u^3+uwy+vxy)$. Modulo $f$ write $R=uw$, so $u^3=R\ell$ and $R^2=w^3\ell$. Try $h,i=w^3+\ell Z\pm H$ with $Z$ an even quadratic in $v,x,y$ under simultaneous sign on $x,y$, and $H=H_3(x,y)+v^2H_1(x,y)+j v R$. For $s=R+vS(x,y)$ and $B=vB_1(x,y)$ the $R^2$ and $R$ coefficients determine $Z$ and the part of $H$ independent of $R$ when $j\ne0$. With $[v^2]r=1$ the two highest powers of $v$ in the remaining even sextic equation determine $A$. The last two binary identities can be tested first on the coordinate axes. The replay checks the displayed point directly.

Write $[m]b$ for the coefficient of $m$ in slot $b$. Freeze the following six coefficients to the displayed values (using $0,1$ in characteristic zero),
$$
          [v^2]r,\ [uw]s,\ [uw]B,\ [u^2]f,\ [w^3]h,\ [uT^3]g.
$$
Use the four coordinates
$$
             y_1=[xw]f,\quad y_2=[yw]f,\quad
             y_3=[x^2]r,\quad y_4=[xy]r.                              \tag{3}
$$
The coefficient map to the 49 sextic slots, six frozen coefficients and (3) has Jacobian determinant **one modulo five** in replay order. For the center take integral lifts of (3), for example $(-1,0,3,0)$. Hensel lifting over $\mathbb Z_5$ gives a point above the exact $F$. The solution is algebraic since it lies on the étale locus of a zero-dimensional fiber. Thus it can also be taken over $\mathbb C$. The four coordinates give a smooth local fourfold in the slice with $F$ fixed. The same construction works after varying all 49 coefficients in a neighborhood. In order to use the trace on any specified tangent plane one takes the local preimage of an affine plane under the étale coordinate map.

### Exact alternating test

Use the six pairs of coordinate tangents in increasing lexicographic order. Clear the common constants in (2) **in characteristic zero**. Take $\operatorname{tr}(U[V,W])$ for the three slots in the alternating trace of $\mathrm d\Gamma$, removing the common factor three by cyclicity. At the reduced point $\mathrm dY$ supplies $3T^2\,\mathrm dT$, since the only other possible occurrence of $T$ is frozen to zero in $g$. Drop that common coefficient and the power of $T$. Test the resulting spatial polynomials of degree 16 by the five quartics
$$
                  u^3x,\ u^3y,\ uv^2w,\ v^3x,\ v^3y.                  \tag{4}
$$
In other words multiply the original trace by $T^2$ times (4) and use the socle of the Jacobian ring. The reduced gradients generate the ideal of fifth powers, so the remaining test is extraction of the coefficient of $(uvxyw)^4$. Normalizations removed before reduction only matter up to a nonzero factor over characteristic zero.

The following table gives the six rows up to common normalization,
$$
 \begin{pmatrix}
 0&4&2&1&4\\
 4&0&0&4&0\\
 2&1&1&2&0\\
 0&1&1&0&4\\
 1&3&3&0&3\\
 0&0&0&0&0
 \end{pmatrix}\pmod5 .
$$
The replay sums each degree-20 polynomial on one representative of each point of $\mathbb P^4(\mathbb F_5)$. This extracts the coefficient exactly. On summing over all vectors a monomial survives only if each exponent is a positive multiple of four. The surviving coefficient is multiplied by $(-1)^5$ and passage to projective representatives divides by four. The determinant of the first five rows is **three**. This computation was also checked by direct multiplication modulo the spatial fifth powers.

The minor gives a lower bound in characteristic zero. The partials form a regular sequence both at reduction and in characteristic zero. In particular the degree-24 quotient has rank one over the lifting ring with basis the product of all six fourth powers, by the common Hilbert function and Nakayama's lemma. The tangent lifts use the inverse of the unit Jacobian. This supplies five independent actual traces, with no assertion of lifting a vanishing minor.

### Why the sixth pair vanishes

Holding $y_1,y_2$ fixed holds $f$ fixed. On $X\setminus (f=0)$ the cokernel bundle of the factorization is a fixed sum of line bundles. Indeed isolate the $(f,g)$ factor. In the odd-to-even matrix use the block $fI$ as invertible pivot, leaving the complementary block zero by the factorization of $F-fg$. This works over the whole parameter surface on that open. Thus the mixed Chern character used for (2) is supported on $D=X\cap(f=0)$ in the spatial factor. The primitive projection may discard an ambient class of type $(2,2)$.

For general nearby values $f=u^2-w\ell$ with $\ell$ nonzero. On $u=w=\ell=0$ the sextic cuts a smooth plane curve, already true at the reduced point. Along this curve the singularity of $D$ is the product locally analytically of a surface node with a smooth curve. Away from the vertex one needs transversality of $X$ with the quadric. At the reduced point this can also be checked directly. There $f=u^2-xw$, and dependence of gradients forces $v=T=y=0$. On the remaining conic $[u:x:w]=[ab:a^2:b^2]$ the equation is
$$
                 a^{12}+a^6 b^6+b^{12}=0 ,
$$
with simple roots modulo five. Both transversality assertions persist under lifting. For the second one, blow up the vertex plane in the quadric to work on a proper smooth variety. The pullback sextic is smooth along the exceptional divisor by the first assertion.

Consequently $D$ has rational singularities and its resolution $\widetilde D$ has $H^2(\mathcal O_{\widetilde D})=0$, since this holds on the complete intersection $D$ by the Koszul resolution. A class of type $(1,3)$ supported on $D$ is zero by the [support and Gysin argument](cyclic-prym-single.md). More explicitly the relevant degree-four image comes from $H^2(\widetilde D)$ with a Tate twist, up to classes of type $(2,2)$. One can also use the resolution square in homology. The center is a curve and the exceptional divisor a smooth ruled surface, whose third homology has weight $-3$ and cannot add to the weight $-4$ image in $H_4(X)$. This proves vanishing for the pair $34$, hence rank exactly five on this four-space and kernel exactly its vertical pair line. All statements about the kernel here are for the slice (3).

## Preserving a contributing plane on an enlarged family

Now allow all $T$-exponents in the same degrees and $G$ weights. Write $E_j$ for the slot directions of exponent $j$ modulo three, $P_j$ for the sextic outputs, $J_j$ for the corresponding Jacobian blocks at the central point. Before freezing entries the replay gives
$$
\begin{array}{c|ccc}
 j&0&1&2\\ \hline
 \dim E_j&59&22&10\\
 \dim P_j&49&27&16\\
 \operatorname{rank} J_j&49&22&10
\end{array}
$$
These are maximal ranks, hence hold upstairs. With the same six coefficients frozen use $49+22+10=81$ output coordinates $b$ from $\Phi$ including all of $P_0$ and any choice of the other rows giving these ranks. Together with the four $y$ of (3) these are étale coordinates on the slice near the lifted point. The other eleven output coefficients are regular functions $R$ on this chart.

Choose any plane $L$ in $y$-space other than the vertical plane. Impose
$$
                         \partial_L R=0 .                             \tag{5}
$$
Here derivatives keep $b$ fixed and there are 22 scalar equations, two per remaining output. They hold identically over the central chart with only $E_0$ entries, since there we have the full fourfold of motions. In particular they hold on the local central 49-fold where $y$ is set to its center value.

Work on this fixed-$y$ slice of dimension 81 for the **points** at which to impose (5). The derivatives themselves are taken in the original chart. Some irreducible component of (5) contains the central germ and has dimension at least $81-22=59$ by the height bound. Its image under $\Phi$ has the same dimension since $b$ alone gives an étale map on the fixed-$y$ slice. Its closure contains $P_0$ by dominance on the central germ. Thus the construction gives actual ambient displacements outside the [cubic pullbacks](cyclic-prym-cubic-locus.md), whose closure has dimension at most 55. On a dense open the two first derivatives are still in the kernel for **all** sextic coefficients and their matrix expression (2) still has nonzero class by openness. One works over a generically finite cover to keep the presentation.

The [irreducibility proof](cyclic-prym-cubic-locus.md) applies to this enlarged base. Indeed its closure in the smooth open contains the original line. A nontrivial local Hodge projector could be continued along a resolution to a curve over that line generically finite there, as in that proof. On the line the three summands are pairwise inequivalent and absolutely irreducible after such base change. A nontrivial Hodge projector would force the transported projector onto $W$ to stay Hodge, using also the conjugate and the complement. Near Fermat its Hodge locus has dimension at most 55 by the infinitesimal calculation there. A branch of dimension at least 59 cannot be contained in this locus. This uses just the dimension bound and containment of the line in the closure. It does not require identifying a particular transverse linear plane in the image.

Hence an actual two-dimensional motion with this nonzero trace over a very general member of the enlarged family would suffice for the protected certificate. Condition (5) does **not** give such a motion. At the given off-locus presentation we have yet to construct a surface through $y$ in the common fiber of the eleven functions $R$ at fixed $b$, or replace the presentation. Compare the [other determinant motions](cyclic-prym-determinant-motion.md) and the [higher cone jets](cyclic-prym-cone-four.md).

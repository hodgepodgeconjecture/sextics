# An exact transfer to pairs of quartic roots

For the [fixed sextic](../../data/cyclic-triple-residual/instance.rec), the certificate question is equivalent to a rank-three rational divergence equation in four variables below. The correspondence sums over **two** roots. The reverse correspondence multiplies the source by two. Summing over all four roots would give zero.

This is a new reduction of the open problem. The [support calculation](cyclic-quartic-support.md) proves that a solution needs poles beyond the branch locus and the fibers of the pair parameter. The equations below give the test for other constructions.

## The quartic

Use $(u,v,T,x,y,w)$ in record order, $k=5/7$, and set
$$
\begin{aligned}
 U&=u^3,\quad W=w^3,\quad R=uw,\quad C=R^3=UW,\\
 L&=k(T^3+vxy),\\
 M&=v^6+T^6+x^6+y^6+k\big(R^2xy+R(vy^3+T^3y)+vT^3xy\big).
\end{aligned}
$$
Then $F=U^2+W^2+LU+M$. On $v=1$ let $K=\mathbb C(T,x,y,R)$. The quotient by $\gamma$, which scales $u,w$ by opposite cube roots, has equation
$$
 P(U)=U^4+LU^3+MU^2+C^2=0.
$$
In fact $P=U^2 F$ after substituting $W=C/U$. The change from $u,w$ to $U,R$ has determinant $3U$. With the common volume in the four base coordinates suppressed, the simple-pole residue at the root $U_i$ is therefore $h_i/3$, where
$$
 h_i=\frac{U_i}{P'(U_i)},\qquad \sum_i h_i=0.
$$
The sum follows by partial fractions at infinity. All identities can be made on the open set of simple roots with $C\ne 0$.

The double pole for $A=Ux^3$ gives $-x^3\partial_L h_i/3$ with $M,C$ held fixed. Here $\partial_L$ is formal parameter differentiation before inserting the displayed coefficients. Indeed deform $F$ to $F+\epsilon A$ and take minus the derivative of the simple-pole residue following each root. In the normal coordinate $F$ this extracts the coefficient of $F^{-1}$ in the double-pole density. The four base coordinates are held fixed throughout. This also follows by differentiating the simple-pole coefficient in a small contour enclosing just that root.

### Why field exactness is the required test

All field differentials other than parameter derivatives in this note are over the constant field. A rational top form on a finite separable extension of $K$ is exact precisely when its coefficient in the base volume is a sum of four derivatives in the extension. These derivatives commute with finite traces, by extending to a splitting field and summing the embeddings. This shows both directions of the test on passing between $X$ and the quartic, since the displayed coefficient already descends. It also permits finite product algebras.

For the link to the [certificate contract](../../formal/README.md), the divergence identity for a homogeneous certificate gives exactness of the projective residue at the generic point. One can use the Euler contraction of the homogeneous density, dehomogenize, then take the normal Laurent coefficient. Conversely an exact rational residue in this chart gives an exact residue on the cone by wedging with $dv/v$ in scaled coordinates. A change of normal coordinates preserves the residue modulo tangential exact forms. For example, first subtract an exact form integrating the terms of normal order below $-1$. The remaining simple-pole residue is intrinsic, and the coefficient from any exact form is tangentially exact. Now apply the [degree extraction and reconstruction](cyclic-two-parameter-simplicity.md#from-the-relation-to-the-protected-certificate) at the generic point of $F$. Thus this equivalence requires no conjectural passage from a Hodge condition to support.

## The six pairs

For a parameter $a$ set
$$
 z=a+a^{-1},\qquad s=a-a^{-1},\qquad q_0=L/s,\qquad G=M-zC+q_0^2 .
$$
Here $q_0$ is an auxiliary function. The pole parameter of the record stays one. We have the identity
$$
 P=Q_a Q_{1/a}+U^2G,\qquad Q_a=U^2+a q_0 U+a C,
$$
where $q_0$ changes sign for $1/a$. For two chosen roots set $a$ equal to their product over $C$. The other product is $C/a$. Matching the linear and cubic coefficients gives the displayed quadratics. Thus we get one point per unordered pair and inversion takes the complementary pair. Equivalently, the pairs form the cover
$$
 f(z)=(z^2-4)(Cz-M)-L^2=0,\qquad s^2=z^2-4,\qquad a=(z+s)/2.
$$
We use $L\ne0$ for this presentation. The discriminant check is
$$
 \operatorname{disc}(P)=C^2\Delta,\qquad
 \Delta=\operatorname{disc}(f)
 =256C^4-27C^2L^4+144C^2L^2 M-128C^2 M^2-4L^2M^3+16M^4.
$$
The six points are distinct generically. In particular $\Delta$ is nonzero by the line test below.

Let $S$ be the six-by-four incidence matrix of pairs versus roots. We get
$$
 (Sh)_a=\sum_{Q_a(b)=0}\frac{b}{P'(b)}
       =\frac{1}{aG_a}=-\frac{s}{f'(z)}.
$$
Indeed differentiating the factorization in $a$ at such $b$ gives $(\partial_a Q_a)(b)Q_{1/a}(b)=-b^2G_a$. The sum of $1/Q'_a(b)$ is zero and the sum of $1/(b Q'_a(b))$ is $-1/(aC)$. Use $G=-f/s^2$ and $a\partial_a z=s$ for the last identity.

The combinatorial identity $S^tS=2I+\mathbf 1\mathbf 1^t$ gives $S^tSh=2h$. Incidence commutes with parameter differentiation and with the spatial differential. Both directions are defined over the ground field by summing on the incidence algebra, even when individual roots are unavailable there. In particular, with the harmless constant $1/3$ dropped, the exact target becomes
$$
 x^3\partial_L\left(\frac{s}{f'(z)}\right).
$$
The ordinary four-sheet trace and the trace identifying complementary pairs both kill this function. The incidence transfer used here is invertible on the trace-zero part.

### Monodromy at the protected coefficients

The geometric quartic group is $S_4$. On the cone take $T=R=1,\ x=y=0$ and vary $v$. Before the substitution $M=v^6+1$ the degree-four map is $M=-U^2-kU-1/U^2$. The replay checks four distinct finite simple discriminant zeros and that $M=1$ is not among them. Loops around finite branch points generate the monodromy, since their product accounts for infinity. They are transpositions acting transitively by connectedness of the source, hence generate $S_4$. The cyclic base change $v^6=M-1$ is unramified over every finite branch value. Taking loops based away from $1$ around those values gives the same generators on the pullback, since each has winding number zero about $1$. They occur in the monodromy of the whole simple-root open. Scaling to $v=1$ just changes the root by the rational factor $v^{-3}$.

## Three rational coordinates for the primitive

The coefficient changes sign under $a\mapsto 1/a$. Project any proposed primitive to that sign by taking half the difference. A basis of this three-dimensional space over $K$ is
$$
 E=(q_0,\ zq_0,\ s).
$$
In fact $q_0^2=Cz-M$, $sq_0=L$, and $s/q_0=(z^2-4)/L$. Use columns $e_0,e_1,e_2$ of the identity matrix in that order. The matrices representing multiplication by $z$ and $f'(z)$ are
$$
 Z=\begin{pmatrix}0&4&L/C\\1&0&0\\0&L&M/C\end{pmatrix},
 \qquad H=3CZ^2-2MZ-4CI,\qquad \det H=-\Delta/C.
$$
For a derivation $d$ of the base put
$$
 B=(dM)I-(dC)Z,\qquad J=2L(dL)I+(Z^2-4I)B,
$$
$$
 b=C(dL)e_2-ZB e_0,\quad c=2(dL)Z e_0+ZB e_2,
 \qquad \Gamma_d=H^{-1}\begin{bmatrix} b & Zb+J e_0 & c\end{bmatrix}.
$$
Then $dE=E\Gamma_d$. These formulas follow by implicit differentiation of $f=0$, $q_0^2=Cz-M$ and $s^2=z^2-4$. For example $f'(z)dz=2L\,dL+(z^2-4)(dM-z\,dC)$. No division by $L$ is needed in the matrices.

**Exact rational equation.** With $t=(T,x,y,R)$ and $v=1$, find four columns $b_i\in K^3$ satisfying
$$
 \boxed{\displaystyle
 \sum_{i=1}^4 (\partial_{t_i} b_i+\Gamma_{\partial_{t_i}}b_i)
 = x^3 H^{-3}\big(2H Z e_0 - 2L(6CZ-2MI)e_2\big).}
$$
Multiplication by $E$ identifies the left side with the divergence of the four coefficients $E b_i$ and the right side with the transferred source. The inverse trace above and rational reconstruction then give a certificate. The converse holds as well. The system is flat because its derivations are induced from commuting derivatives in a separable algebra. Flatness alone supplies no rational primitive.

## A simpler source over a moving family

Take the six mixed terms independently at Fermat and adjoin the two coefficients of $u^3v^3,u^4xw$. Every term fits the same presentation. The last two add $v^3,Rx$ to the available terms of $L$. The [graph argument](cyclic-complete-intersection.md#a-graph-test-for-monomial-velocities) applies and the replay checks all 186 labels are connected.

In particular one may replace $Ux^3$ by $C=R^3=u^3w^3$ **over the generic eight-parameter family**. It is a nonzero box label. It changes only $M$, so the right side of the boxed equation becomes
$$
 C H^{-3}\left(3H Z e_2-(6CZ-2MI)(Z^2-4I)e_2\right).
$$
This follows from $C\partial_M(s/f')$. A rational solution there would give a nonzero generic relation, which suffices for the protected target by arithmetic simplicity and specialization. A solution just for this other source on the fixed member would not imply the desired result.

## Replay

~~~sh
d=research/cyclic-triple-residual
python "$d/cyclic_quartic_pairs.py"
python "$d/cyclic_quartic_support.py"
~~~

The [first program](cyclic_quartic_pairs.py) verifies the record, the polynomial factorization, trace, derivative matrices, both right sides, line discriminant and connectivity. Its derivative checks use independent $L,C$ and the generic pair parameter $a$, with $M=Cz-L^2/s^2$. The [second](cyclic_quartic_support.py) treats possible polar loci.

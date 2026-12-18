# Displacing an entire surface of presentations at the fixed member

**Construction for review.** On the [protected member](../../data/cyclic-triple-residual/instance.rec) we exhibit an algebraic surface of presentations with nonzero invariant trace. It gives a class in $W$, fixed by the rotation of $T$. This time **every** displacement in $P_1$ lifts over a common open of the surface to first order. In particular one can fix the displaced sextic independently of both motion parameters. The previous [four motions](cyclic-prym-determinant-motion.md) gave displacements at individual tangent planes.

Here $P_j$ denotes invariant sextics with $T$-exponent $j$ modulo three, as in the four motions note. Modulo the trivial changes there are 22 independent displacements in $P_1$. For the equations below the second-order correction amounts to four scalar tests along the surface. Through order two in both local coordinates together, the first displacements passing these tests include a projective variety of dimension at least twelve. For the entire germ through either of our two lifts the tests leave a single relation on the products of the displacement coefficients. It is realized by an explicit algebra with cube-zero maximal ideal. No nonzero ordinary scalar displacement satisfies this last test in the given model.

The goal in [propagating outside the cubic family](cyclic-prym-cubic-locus.md) is an **actual** surface of motions that persists off that locus. The infinitesimal extensions here do not give the [protected certificate](../../data/cyclic-triple-residual/instance.rec). The second-order result applies to the specified presentation, with no claim about all deformations of its curves or sheaves. Prepared with OpenAI Codex assistance.

## A cone and eight scalar equations

Use $u,v,T,x,y,w$ in record order, $k=5/7$ and $Z=T^3$. Put
$$
    V=w^2/u,\qquad W'=u^2/w .
$$
These are coordinates on the quotient by opposite cube rotations of $u,w$. Indeed $u^3=V(W')^2$, $w^3=V^2 W'$, $uw=V W'$ and one can recover $u,w$ by one cube root. In this note we write $B_0=W'$ to avoid confusion with the cohomology summand. The other generator of the order-six symmetry negates $B_0,x,y$. Given a form in the original variables invariant under the rotations, use a star for substitution in this quotient. Every invariant monomial is polynomial in $u^3,w^3,uw$ and the other variables. Write
$$
 F^*=(Z+L/2)^2+C,\qquad
 L=k(V B_0^2+V B_0 y+vxy).
$$
Restrict to $V=a v,\ B_0=r x+s y$. This imposes the maximal minors of the matrix with rows $(V,w),(w,u),(u,B_0)$ in the original projective space, giving a cone over a twisted cubic when the four entries $V,w,u,B_0$ are independent. Use $V,B_0$ below for the linear forms on this cone.

Write $C=v^6+C_4v^4+C_2v^2+x^6+y^6$ on the restriction. The subscript indicates the exponent of $v$. Put
$$
 \begin{aligned}
 C_4&=a^4 B_0^2,\qquad E=B_0^2+B_0y,\\
 C_2&=a^2 B_0^4+k((a+a^2)B_0^2xy+aB_0y^3)-k^2(a E+xy)^2/4 .
 \end{aligned}                                                       \tag{1}
$$
Choose binary cubics $A B=x^6+y^6$. Take a binary quadratic $P$ and binary linear forms $l,m$. Then
$$
 \begin{gathered}
 C=D^2+f g,\qquad D=v^3+vP,\quad f=A+v^2 l,\quad g=B+v^2 m\\
 \Longleftrightarrow\quad
                  2P+l m=C_4,\qquad P^2+A m+B l=C_2 .               \tag{2}
 \end{gathered}
$$
These are eight coefficients in ten variables $a,r,s,P,l,m$. Here and in the [replay](cyclic_prym_cone.py) order binary coefficients by increasing exponent of $y$.

| prime | $A$ | $B$ | $a,r,s$ | $P$ | $l$ | $m$ |
| --- | --- | --- | --- | --- | --- | --- |
| 37 | 1,9,22,31 | 1,28,22,6 | 22,19,12 | 0,13,16 | 15,14 | 2,11 |
| 61 | 1,0,0,11 | 1,0,0,50 | 39,13,27 | 10,57,8 | 9,25 | 0,56 |

Each row solves (2), and the Jacobian in the first eight variables is invertible. The factors lift with leading coefficients one by coprimality. Fix lifts of the entries of $m$, for example the indicated integers. The simple solutions lift to characteristic zero by Hensel's lemma. They are algebraic since the fiber fixing $m$ is zero-dimensional there. Thus each gives a smooth surface germ with coordinates the two entries of $m$.

## A nonzero trace on each germ

Set $S=Z+L/2$. The presentation on the original space, still using $V=a v$, $B_0=r x+s y$, is
$$
 \begin{aligned}
  c&=u^3+V B_0^2+k(Z+vxy),\qquad d=w^3+V^2 B_0,\\
  h&=B_0 c+Vd+k((uw+V B_0)xy+vy^3+yZ),\\
  M&=\begin{pmatrix}
        V&w&-u c\\ w&u&h\\ u&B_0&-w d
      \end{pmatrix},\\
  F&=\det M+(S+iD)(S-iD)+fg,\qquad i^2=-1 .
 \end{aligned}                                                       \tag{3}
$$
Expand the last column and use $u^3-V B_0^2=u(u^2-w B_0)+(uw-V B_0)B_0$ and the corresponding identity for $w^3$. This also shows how to lift changes of the restriction identity back to presentations. In general, reducing any rotation-invariant monomial using $u^3,w^3,uw$ gives a difference in these same minors, with homogeneous quartic multipliers for a sextic.

Use the [supported trace calculation](cyclic-prym-determinant-pair.md#why-the-trace-gives-support) on (3). The diagonal weights for the first factor are now $0,0,0$ on the even side and $2,2,-1$ on the odd side. Indeed spatial scaling acts on the odd matrix by the third power times conjugation as there. Thus one may use the coefficient of the eight differentials in
$$
  \operatorname{tr}\big((dM\wedge d\operatorname{adj}M)^2\big)
          \wedge d(S+iD)\wedge d(S-iD)\wedge df\wedge dg .            \tag{4}
$$
For the order-six symmetry the entry weights of $M$ are row weights $0,1,2$ plus column weights $0,1,2$ modulo six. The pairs of cubics have weights $0,0$ and $3,3$. Thus the form in (4) is invariant. The substitutions also give invariance under rotation of $T$.

The [spatial replay](cyclic_prym_cone_trace.py) computes (4) at $F_Z=0$, using $dZ$ and taking all derivatives before evaluation. For the motion derivatives take the two coordinate velocities from (2). Along each individual line of differentiation $V,B_0$ have degree at most one, so all entries have degree at most four. Five-point interpolation therefore gives the exact derivatives. At each prime, on 870 test inputs the five-variable gradient multiples have rank 806 and adjoining (4) gives **807**. This uses the [same reduction to degree sixteen](cyclic-prym-determinant-motion.md#direct-calculation-in-the-spatial-jacobian), since $dZ=3T^2 dT$. The five-variable sextic at $F_Z=0$ is smooth in characteristic zero by reduction at five. The upper bound $819-13=806$ is therefore valid here by the regular gradient sequence. All inverses in the calculations are units at the seeds. This proves nonvanishing in the spatial Jacobian quotient on both lifts, and hence on a dense open of each component. In particular these are actual motions detecting $W$ at the fixed coefficient.

## A common displacement over the surface

Normalize a first displacement in $P_1$ by the substitutions $Z\mapsto Z+\lambda T h_2$ and $v\mapsto v+\lambda c T$. Here $h_2$ is a linear combination of $v^2,x^2,xy,y^2$, and $c$ is constant over the surface. These substitutions on (3) lift the trivial directions, since its entries are polynomials in $Z$. They give five independent first displacements. The coefficient of $v^5 T$ fixes $c$ and the terms in $T^4$ then fix $h_2$. For a normalized displacement use
$$
              F_\lambda=F+\lambda T H+\lambda^2 T^2 G                 \tag{5}
$$
through order two. Take all 22 possible quintic columns $H$ free of $T$ and without $v^5$, and all 15 quartic columns $G$ free of $T$, of invariant weight. We take linear combinations with coefficients independent of the surface point. The possible $T^5 v$ at second order can likewise be removed by changing $Z$. Write $t=\lambda T$. In the quotient restriction keep $B_0$ and use
$$
 \begin{aligned}
 V&=av+t b, & D_t&=D+tQ+t^2 v e,\\
 f_t&=f+t v l_1+t^2 l_2,& g_t&=g+t v m_1+t^2 m_2 ,
 \end{aligned}                                                       \tag{6}
$$
where $Q$ is a binary quadratic, the $l_j,m_j$ are binary linear forms and $b,e$ are scalars. Use the new $V$ also in $S$. We look for (2) with the left side the completed restriction of (5) and the right side $D_t^2+f_tg_t$.

For $H^*$ substitute $V=a v$ and write the result as $v^3 H_3+v H_1$. For $G^*$ write $v^4 G_4+v^2 G_2+G_0$. The allowed exponents give these expansions directly. In (1) and these restrictions $V=a v+t b$ is evaluated by changing $a$ to $a+t b/v$. Denote differentiation in $a$ by a prime. The first equations are
$$
 \mathcal J
 \begin{pmatrix} b\\ Q\\ l_1\\ m_1\end{pmatrix}
 :=
 \begin{pmatrix}
     -C_4' b+2Q+m l_1+l m_1\\
     -C_2' b+2P Q+B l_1+A m_1
 \end{pmatrix}
 =\binom{H_3}{H_1}.                                                   \tag{7}
$$
The map $\mathcal J$ between eight-spaces is invertible at both seeds. Hence **all 22 first displacements work simultaneously**, with corrections depending regularly on the surface over the open $\det\mathcal J\ne0$. More precisely one can take the first coefficients as independent generators of an ideal of square zero. Lifting from the restriction by the minors as in (3) gives the presentations over this algebra. The two surface derivations still fix the displaced sextic. Its trace reduces to the nonzero (4).

## From one more order to a quadratic identity

Take $e=G_4/2$ by comparing $v^4$ at order two. The remaining requirement is
$$
 \boxed{\quad
 \begin{pmatrix}m l_2+l m_2\\ B l_2+A m_2\end{pmatrix}
   =
 \begin{pmatrix}
  G_2-PG_4+bH_3'+b^2 C_4''/2-l_1m_1\\
  G_0+bH_1'+b^2 C_2''/2-Q^2
 \end{pmatrix} .\quad}                                                \tag{8}
$$
Since the left side uses the last four columns of $\mathcal J$, apply $\mathcal J^{-1}$ and retain just the first four rows of the right side. This gives **four** tests along the surface. In particular for a general first choice there is no need to solve for the second corrections in order to evaluate these tests.

Linearize in the 253 pairwise products of the 22 first coefficients including squares, and the 15 second coefficients. At each order in the two surface coordinates take all Taylor coefficients through that total order. The ranks at the two seeds agree.

| Total order | 0 | 1 | 5 | 10 | 11 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Rank on 268 columns | 4 | 12 | 84 | 264 | 267 |

To compute this, use the two entries of $m$ as coordinates and take arcs of velocities $(1,j)$ for $0\le j\le11$. Lift along them by (2) with the same eight by eight inverse at each order. Use truncated ring arithmetic and the successive coefficient equations in (7) and (8). Binary forms of degree two and four are evaluated on $(1,y)$ for $0\le y\le2,4$ respectively. These inputs suffice by interpolation. The slopes of the arcs likewise recover homogeneous coefficients in the two local parameters through degree eleven. All ranks are lower bounds in characteristic zero. For the first four columns of the table the number of rows before taking arcs is the same upper bound. The final upper bound comes from the identity below.

**Ordinary scalar displacements on a finite neighborhood.** Through order two in the local coordinates there are 24 scalar equations and the 15 columns for $G$ alone have rank 15 at both primes. Eliminate $G$ using a minor. There are only nine homogeneous quadrics left in $\mathbb P^{21}$. Their common zero locus has dimension at least twelve over the algebraic closure by the projective dimension theorem. Each solution lifts as in (6) modulo $\lambda^3$ and modulo the cube of the surface maximal ideal, since (7) is invertible and (8) then determines $l_2,m_2$. This concerns the identity of polynomials on the indicated finite neighborhood.

**The whole surface.** Take the three columns of $H^*$ given by
$$
      v^2 V B_0^2,\quad v V^2 B_0^2,\quad V^3 B_0^2.
$$
Write $d_1,d_2,d_3$ for their coefficients. Before substituting $B_0$ these are the images of $v^2u^3,v u^2w^2,u w^4$. Set all products of first coefficients to zero except
$$
                     d_1d_3=-1,\qquad d_2^2=2                          \tag{9}
$$
as a vector of formal product values, and set all second coefficients to zero. For the three columns (7) has common right side $(B_0^2,0)$ times $f_*(a)=d_1a+d_2a^2+d_3a^3$. Thus every quadratic expression in the corrections is proportional to $f_*^2$, and the derivative term to $f_* f_*'$. Both vanish on (9). This explains the relation independently of the ranks.

Equivalently take the commutative algebra with basis $1,d_1,d_2,d_3,\epsilon$ and products $d_1d_3=-\epsilon,\ d_2^2=2\epsilon$, all other products in the maximal ideal zero. Equations (6) and (7), with $t$ interpreted as $T$ and the coefficients now in that ideal, give an actual family over this algebra with zero second corrections. Terms of order three vanish. The same construction allows all other first coefficients as extra generators annihilating the maximal ideal.

The rank 267 forces every linearized solution through order eleven at the lifts to be proportional to (9). Its symmetric product matrix on the indicated three coordinates has rank three, whereas products of one nonzero scalar vector have rank one. Thus no nontrivial scalar first displacement in (5) extends via (6) through second order on either entire germ. The failure through order eleven at a point also excludes a solution on a dense open of its component, since the four tests are regular on the invertibility open and must then vanish identically. The result leaves other choices of restricted surface, presentation, or deformation method open.

## Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_cone.py"
python3 -B "$d/cyclic_prym_cone_trace.py"
~~~

Use Python 3.10 or later with python-flint 0.9 and NumPy. The tests check the displayed ranks in the two residue fields. The geometric interpretation, lifting arguments and comparison with the spatial Jacobian in characteristic zero are for review.

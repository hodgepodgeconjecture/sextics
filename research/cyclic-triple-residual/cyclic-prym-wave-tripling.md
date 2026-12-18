# Tripling the elliptic point and lifting a compact surface form

**Construction for review on the protected member.** A single rational level with twelve moving positions gives the full physical moment
$$
                       \frac{dx\wedge dz\wedge da}{9 Z^2\theta}.           \tag{1}
$$
The two-form giving it is holomorphic on a **compact surface** for general $a$, including the entire $z$ direction. There are 25 independent choices of this kind. They also give holomorphic forms on the limiting surfaces at both twist divisors, in different coordinates there.

This reduces a possible construction to finding a horizontal section of a surface period system. For (1) itself the 25 choices with coefficients algebraic in $a$ are insufficient. A first derivative test detects this even though all the surfaces have the required holomorphic forms. The moment here is an identity of differentials, and the [protected problem](../../data/cyclic-triple-residual/instance.rec) remains open. The missing condition is a lift to a holomorphic form on a compact **threefold**, or some other source of the field relation.

[Replay of the identities, compactness checks and derivative test](cyclic_prym_wave_tripling.py). Prepared with OpenAI Codex assistance.

## A rational level with an invariant differential

Use $k=5/7$, $D=z^2-4-4ak^2$, $\gamma=27z^2$, $Z^3=z$, $\theta^6=a^4(1+4a)^5D^3$. As in the [moving pencil](cyclic-prym-wave-transport.md#where-to-place-the-poles), write
$$
\begin{aligned}
 m&=kx+ak^2+4a^2 k^4/D,\qquad
 B=k+2ak^2x(1+(4ak^2+2k)/D),\\
 C&=k^2x^2(a+(1+2ak)^2/D),\\
 q&=-zR^3+mR^2+B uR+u^6+x^6+1+Cu^2,\\
 I&=m^2+3zBu,\qquad
 J=2m^3+9zmBu+\gamma(u^6+x^6+1+Cu^2),\\
 W^6&=\theta^6(4I^3-J^2)/\gamma.
\end{aligned}
$$
Here $B,C$ are cubic coefficients. Write
$$
  H=81a^3-9a-1,\qquad G=(9a+2)(243a^3+81a^2+9a+1).
$$
Choose the level and its scales as follows, with $\mathrm i^2=-1$,
$$
\begin{aligned}
 \lambda&=\frac{729a^2(3a+1)^6(4a+1)}{H^3},\qquad
 d=\frac{\mathrm i G}{H^{3/2}},\qquad
 \ell=\frac{\sqrt3\,a(3a+1)(4a+1)\sqrt D}{Z\sqrt H},\\
 r^2&=I,\qquad J=d r^3,\qquad W=\ell r,\qquad F=J^2-d^2 I^3 .
\end{aligned}                                                         \tag{2}
$$
Indeed $4-d^2=\lambda$, $\ell^6=\theta^6\lambda/\gamma$.

To find this level, use the [elliptic change of parameter](cyclic-prym-wave-ramified.md#the-elliptic-change-of-parameter) $b^6=a^2(1+4a),\ y=b^3/a$. The point $P=(3b/y,\sqrt{-27}/y)$ on $V^2=4U^3-27$ has level $l=27/U^3=4+1/a$. The three points over the two twist divisors map to the origin and the two flexes with $U=0$. Tripling sends all three to the origin. The standard tripling formula gives
$$
           \frac{U(3P)}{U(P)}
             =1-\frac{8(1-l/4)(1-5l-l^2/2)}{9(1-l)^2}.
$$
Dividing $l$ by the cube of this ratio gives (2). The level vanishes to orders two and one at $a=0,-1/4$ respectively. They are collisions with the ramification curve $4I^3=J^2$. At the two values the polynomial complete intersections in $r$ still make sense, with $d=\pm2$.

On a general member, $F$ has twelve simple roots in $u$ over the generic $x$, and none with $I=0$ or $4I^3-J^2=0$. Use $r=J/(d I)$. These assertions can also be checked by the critical algebra of the [nodal calculation](cyclic-prym-wave-nodal.md#selecting-the-poles), avoiding the critical levels. We give a direct check below. The positions move with $x$ since at fixed $u$ the degree twelve term in $x$ of $F$ has nonzero constant coefficient.

On one sheet the elliptic point in the [physical test](cyclic-prym-wave-moment.md#the-field-and-the-moment) is
$$
       e=\left(\frac{\theta^2}{Z^2\ell^2},\frac{d\theta^3}{z\ell^3}\right).
$$
The absolute differential has the simple expression
$$
             \eta_e=-\frac{Z\ell}{3\theta d}\frac{d\lambda}{\lambda}
                       =\frac{3}{\sqrt{-27}}\frac{\sqrt D}{\theta}\,da, \tag{3}
$$
where $\sqrt{-27}=3\mathrm i\sqrt3$. This follows directly from
$\lambda_a/\lambda=-G/(a(3a+1)(4a+1)H)$, using (2) and the chosen scales. In particular the motion of the elliptic point compensates for the twist in the target.

## Computing the full trace

Put $\Lambda=2rJ_u-3dr^2 I_u$. Use the surface two-form at fixed $a$
$$
                   \tau=3\mathrm i\sqrt3\,\frac{zZ}{\sqrt D}
                       \frac{r u^3\,dx\wedge dz}{\Lambda}.              \tag{4}
$$
Take any rational lift $\sigma$ to the threefold, for example (4) as written. By (3), adding a term divisible by $da$ does not change $\eta_e\wedge\sigma$. At the roots $F_u=J\Lambda/r$. Thus
$$
             \sum_{F=0} u^2 \frac{r u^3}{\Lambda}
              =\sum_{F=0}\frac{J u^5}{F_u}=\frac{1}{\gamma}.
$$
The leading coefficients in degrees eleven and twelve in the numerator and $F$ are $\gamma,\gamma^2$ respectively. With $1,u$ for the weight the interpolated sums vanish. Multiplication by the remaining factors in (3) and (4) gives (1).

This value persists on taking **all** embeddings. Keep the reference $Z,\theta$ fixed when evaluating. If the $Z$ used in the data is replaced by $Z'$, the first expression in (3) still has the reference $Z$. The factor $Z/Z'$ from $\ell$ cancels the extra factor $Z'/Z$ in (4). Changing the sign of $\sqrt D$ changes both forms by sign. Changing the sign of $\sqrt H$ changes $d,\ell,r$ together and leaves the product unchanged. These choices include the entire six-sheet orbit of $W$. For parity take $z'=-z,u'=-u,Z'=-Z$ in the data. The factors $dz',u'^3,\Lambda'$ each acquire a minus sign in (4), and $\ell$ acquires one in the first expression in (3). Hence parity also preserves (1). We sum over the twelve positions and average over the auxiliary choices and parity. Equivalently take these operations on a split algebra including every component with multiplicities.

## Compactness on the surfaces

For general $a$ take the surface (2) with $Z,\sqrt D$ adjoined, on a smooth proper model. The following 25 forms are regular there,
$$
   \tau_g=\frac{z Z}{\sqrt D}\frac{g\,dx\wedge dz}{\Lambda},\qquad
   g=x^i u^j r^h,\qquad h=0,1,\quad i+j+h\le 4 .                        \tag{5}
$$
The same assertion holds for the two special surfaces defined by $a=0,-1/4$ and $d=\pm2$. Here we consider those equations and their proper models individually, without asserting smoothness of a family of compactifications through the special values. Independence on the general member follows from the [normal forms on the complete curves](cyclic-prym-wave-transport.md#one-pole-factor).

### The residue test used in all three calculations

Use Laurent equations $f_1,\ldots,f_c$ on a torus of dimension $c+2$, and the full-dimensional Minkowski sum $\Delta$ of their Newton polytopes. For a covector $v$ take minimizing terms throughout. Require the face equations to have independent differentials at every common torus zero, including for $v=0$. A face containing only a single term in one equation gives no points. For a residue of
$$
                   \frac{X^\alpha\bigwedge_j d\log X_j}{\prod_i f_i}
$$
allow fractional exponents on a finite monomial cover. It suffices to check, for the inward normals of facets whose tuples have at least two terms in every equation,
$$
                 \langle v,\alpha\rangle>
                            \min_{w\in\Delta}\langle v,w\rangle .        \tag{6}
$$

Indeed use a smooth complete toric refinement of the normal fan, taking the cover lattice if appropriate. On each chart clear the boundary monomials of the equations. Their restrictions on an orbit are the face equations up to units, and their differentials at common zeros are independent in the orbit directions. This last assertion follows also by pulling back along the quotient torus, since on the zero set unit factors do not affect independence. Thus the closure is smooth and transverse to the toric boundary. The associated logarithmic residue has the order in (6) after subtracting the right side, counted against logarithmic differentials. Every nonzero ray meeting the closure is a sum with nonnegative real coefficients of normals of facets containing its minimizing face. All these facets have at least two terms from each equation. Therefore (6) gives positive integral order after clearing exponents, sufficient for regularity. Regularity passes to any smooth proper model by a common resolution.

We check face smoothness modulo $1009$ with unchanged supports. This suffices in characteristic zero. For example use a proper smooth toric refinement for the **uncovered** equations over the local parameter ring. All face systems at the test point have the asserted rank, so the relative intersections are smooth and transverse there. More explicitly, in the closure of any orbit the rank failure along the orbit is contained in the rank failure of the restricted equations in that orbit closure, a closed set missing the special fiber by the tests on that orbit and the smaller ones. Such an orbit closure is proper, hence its rank failure can be excluded on a neighborhood of the test point. Use all finitely many orbit closures. The monomial cover in characteristic zero then preserves the face tests. For (2) use the test $a=1,d=157$ modulo $1009$, on the prescribed curve $d^2=-G^2/H^3$. It lifts with $a=1$ and the condition holds generically, with the two signs equivalent by changing $r$.

### General member

Use $t=D$ and coordinates $z,t,x,u,r,m$. In the formulas for $m,B,C$ above use $t$ in the denominators. Take equations
$$
 \begin{aligned}
 0&=t-z^2+4(1+ak^2),\\
 0&=m-kx-ak^2-4a^2 k^4/t,\\
 0&=m^2+3zBu-r^2,\\
 0&=3mr^2-m^3+\gamma(u^6+x^6+1+Cu^2)-dr^3 .
 \end{aligned}
$$
The last equation uses the preceding one to replace $I$ by $r^2$. With ordinary differentials in the residue the eliminated determinant is $\pm\Lambda$, so the log exponents for (5) are
$$
                 (7/3,1/2,1+i,1+j,1+h,1).
$$
The replay also checks at $z=8$ that $F$ is coprime to $F_u,I$ and $4I^3-J^2$, and that its level misses all 37 critical values. The complete curves over the generic $z$ are smooth by the [base point and slope calculation](cyclic-prym-wave-transport.md#all-six-slopes-at-once). In particular we use the surface component dominating the $z$-line, with the displayed torus open dense in it.

### Collisions

Change the sign of $r$ if needed to take $d=2$. Now use $r=m-3zR$. The two equations become
$$
                            q_R=0,\qquad q=0 .
$$
In fact $I-r^2=3zq_R$, $J-2r^3=27z^2 q+9zr q_R$ and $\Lambda=54z^2r q_u$ on this locus. The eliminated determinant for $q_R,q$ is $\pm2r q_u$. Thus the required ordinary residue numerator is proportional to $z^{-1}Z g/\sqrt t$. Use the same equation for $t$ as before. The formulas give inverse maps on dense opens. For generic $z$ the plane equation has constant nonzero leading coefficients in both directions, and $I,J$ have only finitely many common zeros. One can check the latter by the degree twelve resultant in the [two boundary tests](cyclic-prym-wave-ramified.md#boundary-matrices). The torus restrictions cause no loss of a component. For example $R=0$ requires $Bu=0$ and gives at most finitely many points for generic $z$. The same holds for $x=0$ or $u=0$ by the plane equation.

* At $a=0$ use $z,t,x,u,R$ and $q_R,q-Rq_R/3$. Here $m=kx$. The log exponents needed are $(1/3,1/2,1+i,1+j,1)$ for $i+j\le4$, and $(4/3,1/2,1+i,1+j,2)$ for $i+j\le3$.
* At $a=-1/4$ include a variable $N$ with $tN=2akR+(1+2ak)xu$. Then
$$
    q=q_0+k^2tN^2,\qquad
    q_0=-zR^3+kxR^2+kuR+u^6+x^6+1+ak^2(R+xu)^2 .
$$
Use the equation for $N$ and the following two equations, obtained from $q_R,2q-Rq_R$,
$$
 \begin{aligned}
  0&=(q_0)_R+4ak^3N,\\
  0&=zR^3+kuR+2(u^6+x^6+1)+2ak^2 xu(R+xu)+2k^2(1+2ak)Nxu .
 \end{aligned}
$$
There is no component in $N=0$ over general $z$. Substituting $R=-(1+2ak)xu/(2ak)$ in the first gives a multiple of $u$ with remaining factor linear in $u$ and leading coefficient a nonzero constant times $zx^2$. On the nonzero solution $u=O(1)$ as $x$ tends to infinity, so the term $x^6$ in $q$ survives. The elimination of $N$ contributes an extra factor $t$ to the required numerator. In order $z,t,x,u,R,N$ use
$$
\begin{array}{ll}
 (1/3,3/2,1+i,1+j,1,1)& i+j\le4,\\
 (1/3,1/2,1+i,1+j,1,1)& i+j\le3,\\
 (4/3,3/2,1+i,1+j,2,1)& i+j\le3 .
\end{array}
$$
These include the $1/t$ term of $m$ in $r=m-3zR$.

The replay checks (6) and the face equations with the following counts. Within each degree triangle it suffices to test the vertices for (6).

| system | relevant facets | face systems including the torus |
|---|---:|---:|
| general | 15 | 86 |
| $a=0$ | 19 | 52 |
| $a=-1/4$ | 18 | 74 |

For a facet choose independent differences spanning its direction space. These can be taken from the individual minimizing supports, with a common starting term within each support used. Indeed differences from any one term in each support already span. Some equations may contribute no selected difference. The script enumerates all such selections, finds exact normals and tries both signs. Intersecting the resulting faces finds all relevant tuples. It multiplies each equation by $t$ to clear denominators and shifts the log exponents accordingly. For each tuple it checks the unit ideal generated by its equations and the maximal Jacobian minors on the torus, using an inverse for the product of all coordinates.

## The fixed part that would suffice

For a level depending algebraically on $a$ take smooth proper models over a base curve carrying $a,d$ and any further algebraic parameters. Shrink the curve for a smooth projective family of the surfaces, retaining $z$ as a **surface** coordinate. Suppose a family of holomorphic two-forms on these surfaces gives a nonzero moment after (3) or the corresponding elliptic differential and the full trace. It suffices to have
$$
                            \nabla[\tau]=0                              \tag{7}
$$
for the surface Gauss–Manin connection, allowing finite base change.

Indeed such a section is monodromy invariant. By the global invariant cycle theorem its value on a general fiber comes from degree two on a smooth projective compactification of the total space. Take the $(2,0)$ part there by compatibility of restriction with Hodge decomposition. The resulting holomorphic two-form restricts to the given forms everywhere on the open, by horizontality and injectivity of holomorphic forms into cohomology. Since the elliptic differential is in the base direction it sees just this restriction. The [compact moment theorem](cyclic-prym-wave-moment.md) would give the protected certificate. Conversely the restrictions of a global holomorphic form are horizontal. One may use disconnected covers componentwise and take proper trace.

### Testing the first 25 directions

For (2), **no nonzero combination of (5) with coefficients algebraic in $a$ satisfies (7)**. Here is an exact first derivative test that does not require computing the whole surface connection.

If such a lift exists, project to the relevant deck character. Indeed at fixed $a,d$ the sixth root in (2) uses just $\sqrt D/Z$ up to a constant and the forms (5) have the inverse character. Over the generic $z,a$ use the [reconstruction on complete curves](cyclic-prym-wave-reconstruct.md#what-compact-weights-would-require), only through the normalization and the linear equations. In its notation the restriction at fixed $a$ is
$$
                \frac{\lambda}{\ell}\,(p_a+r q_a/d)
                              \frac{dx\wedge dz}{\Lambda} .
$$
Consequently the 25 slots $f_a=(p_a,q_a)$ must be $z\,h(a)$ for some column $h$ algebraic in $a$. Normalization by the base two-form does not change these slots. For (4) the one nonzero slot is $[u^3]q_a=-9zd^2/\lambda_a$.

Write $f_z=(p_z,q_z)$. At the chosen level the [linear equations](cyclic-prym-wave-reconstruct.md#algebraic-matching-and-closedness) give matrices
$$
                f_a=M f_z,\qquad
                \partial_z f_z+\partial_a f_a+K f_z=0.
$$
The replay uses all 211 rows of the algebraic solve for fixed $f_z$. At $z=8,a=1$ modulo $1009$ it succeeds and $\det M=958$. Put $T=M^{-1}$. The required equation becomes
$$
                   h'+(T_z+T/z+K T)h=0 .                              \tag{8}
$$
Differentiate with respect to $z$ at fixed $a$. The determinant of the derivative of the parenthesized matrix is **741** at the same test point. The script computes $T$ through degree two in $z-8$ by series inversion and includes the first derivative of $K$. This proves invertibility over the field and forces $h=0$. This concerns the subspace (5). It is important that the coefficients in this test depend only on $a$.

The calculation separates two tasks. Even one level can retain the desired physical trace with compact input in two spatial variables. To carry the same method further, enlarge the space of surface forms allowing additional dependence on $z$, and use (8) with $h_z$ retained. Another option is to change the surface parameter itself so that the elliptic level can move in both original variables. The goal in either case is one nonzero trace on the fixed part.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_tripling.py
~~~

Use Python 3.10 or later, python-flint 0.9, SymPy, NumPy, PyYAML and Singular 4.4 on `PATH`. The replay checks rational identities, the position and tangency tests, the facet inequalities and the modular face systems. The compactification, trace and fixed part arguments are for mathematical review.

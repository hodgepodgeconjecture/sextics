# Sections of the pair cover, including collapsed reductions

Use the [pair cover](cyclic-quartic-pairs.md) of the exact sextic. Its parameter $a$ records a chosen pair of roots. A curve that varies with $a$ is a natural candidate for the [necessary moving support](cyclic-quartic-support.md). Here we consider sections over $a$, using forms with coefficients in characteristic zero. The parameter is fixed, so there is no projective reparametrization of its line to remove.

**Result.** The space of sections with four linear base coordinates and quadratic $R$ has dimension at most one, modulo weighted scaling, on the open set of the correspondence. This includes all extensions and bad reductions at five of such presentations. For quadratic base coordinates and quartic $R$, every integral reduction has projected row rank at most two. A surface of degree-two sections must reduce entirely into $R=0$. The [subsequent endpoint calculation](cyclic-quartic-six.md) finishes the bound in degree two, including this case.

## Equations

Write $a=s/t$ on the parameter line. In this note $s,t$ denote binary variables. Use four forms $X=(v,T,x,y)$ of degree $d$ and $R$ of degree $2d$. Define
$$
 \ell=T^3+vxy,\qquad
 M_0=v^6+T^6+x^6+y^6+k vT^3xy,\quad
 M_1=vy^3+T^3y,\quad M_2=xy,
 \qquad k=5/7.
$$
Then $L=k\ell$ and $M=M_0+kR M_1+kR^2 M_2$. From the poles of $G$ at $0,\infty$ and $1,-1$ we must have
$$
 R=st B,\qquad \ell(X)=(s^2-t^2)J,\qquad
 M(X,R)=(st)^2\big((s^2+t^2)B^3-k^2 J^2\big).                 \tag{1}
$$
Conversely these polynomial identities give $G=0$. Here $\deg B=2d-2$ and $\deg J=3d-2$. We require that the generic point be in the open of the incidence transfer, in particular $R L\ne0$. The section pulls back to the quartic by a quadratic equation. Putting $U=s^2 h$ in $Q_a$ gives
$$
 h^2+kJh+t^2B^3=0 .
$$
Thus the first presentation gives a double cover with a binary quadratic discriminant. The second gives one with a binary octic discriminant, of genus three if squarefree. These formulas give explicit curves to use for a trace test if a family survives. They do not assume the images are embedded.

## Degree one

Here $B=r$ is a scalar. Take the closure of the desired locus in weighted projective space over $\mathbb Z_5$ with the eight linear coefficients of weight one and $r$ of weight two. The equation for $J$ is divisibility by a fixed monic polynomial, so $J$ is integral in normalized coordinates. In particular this closure satisfies (1), with the factor $k$ already removed from the divisibility test. In characteristic zero a presentation with proportional base rows would have $\ell(X)$ a scalar times a cube of a linear form. Divisibility at both marked points forces $\ell(X)=0$, outside our open.

At five, comparing the $s^4t^2$ coefficient gives $r=0$ since a sum of sixth powers of linear forms uses only indices $0,1,5,6$. The four base forms cannot all vanish in the reduction. Write $X=P s+Q t$. When $P,Q$ are independent, their span $V$ is a totally isotropic plane for the pairing $u^{[5]}\cdot v$, where square brackets denote entrywise powers. Thus $V^{[5]}=V^\perp$ and $V^{[25]}=V$. There are only finitely many such planes.

No such projective line is contained in $\ell=0$. If $T$ restricts nontrivially, the three linear factors of $vxy$ would all be proportional to it. If $T$ vanishes, another coordinate vanishes and the coordinate line fails the Fermat equation. The two points $[P+Q]$ and $[P-Q]$ therefore have finitely many choices on each line. After the common scale only their relative scalar varies. This gives dimension at most one for the independent reductions.

A remaining rank-one reduction has the form $X=p(s+\beta t)$ on a dense chart with
$$
 p\in C_0=\{v^6+T^6+x^6+y^6=0,\quad T^3+vxy=0\}\subset\mathbb P^3 .
$$
This follows even when the binary linear factor vanishes at one marked point, by using the other point. Thus the rank-one locus is contained in $C_0\times\mathbb P^1$. Its dimension is two. Ruling out surfaces requires a separate lifting argument.

### The fifth coefficient at a collapsed line

Suppose a horizontal component has relative dimension at least two. Its projective closure has special fiber of dimension at least two, so contains a component of $C_0\times\mathbb P^1$. At a general point of that component take a DVR specialization with generic point in the desired open, for instance by normalizing the closure above the generic point of this special component. This argument can start after finite extension of the ground field since the equations and open conditions are algebraic. We allow arbitrary ramification. We may assume $\beta(\beta^2-1)(\beta^2+1)$ is a unit.

The locus on $C_0$ with $T=0$ is finite. Normalize $T(p)=1$ and work over the DVR with
$$
 b=s+\beta t,\quad d'=t,\qquad X=p b+\epsilon n d',\qquad T(n)=0 .
$$
Here $p,\beta$ have been lifted, $\epsilon$ has positive valuation, and $n$ has nonzero reduction. Such a presentation comes from the actual coefficients by using the $T$ row for $b$ and removing their common valuation in the transverse column. Below $O(z)$ means membership in the principal ideal $(z)$, coefficientwise for a form.

Put $A_0=st=(b-\beta d')d'$ and $H=s^2-t^2$. The $d'^2$ coefficient of $H$ is a unit. Comparing $d'^3,bd'^2$ in $\ell=HJ$ gives
$$
 J=j_0 b+j_1 d',\qquad j_1=O(\epsilon^3),\qquad j_0=O(\epsilon^2).
$$
This also forces $d\ell_p(n)=0$ in the residue field. The coefficient of $b^4d'^2$ in $M_0$ belongs to $(k\epsilon^2)$ and that of $b^3d'^3$ to $(k\epsilon^3)$ by the binomial coefficients at five. In (1), move the right side to the left and regard $kr,r^3$ as the two unknown quantities. In these two positions their coefficient matrix reduces to
$$
 \begin{pmatrix}-\beta M_1(p)&-1\\0&4\beta\end{pmatrix}.
$$
Indeed $k r^2$ terms can be included in the first column since $r$ reduces to zero. The terms from $k^2J^2$ belong to $(k\epsilon^2)$. At the general point $M_1(p)\ne0$ as checked below. Consequently $r=O(\epsilon^2)$. From the $b^5 d'$ coefficient divided by $\epsilon$ we get $p^{[5]}\cdot n=0$ modulo the maximal ideal.

Now take $b d'^5$ and divide by $\epsilon^5$. In $k r A_0 M_1$ the required coefficient of $M_1$ has at least three factors of $\epsilon$. In $k r^2 A_0^2 M_2$ it has at least one. In $k^2A_0^2J^2$ the contributing products are $j_0j_1,j_1^2$. All vanish after division and reduction. The $r^3$ term is $O(\epsilon^6)$. The remaining condition is
$$
                         p\cdot n^{[5]}=0.                    \tag{2}
$$

To see the contradiction, put $(A,B_1,C)=(v^6,x^6,y^6)$ at the reduced point. They have sum $-1$ and product $1$. Their second elementary symmetric function $e_2$ is nonconstant on each curve component, since fixing it fixes the three roots up to permutation and there are only finitely many sixth roots. Thus generically $e_2\ne0$ and the three entries are distinct. In particular $M_1(p)=y(1-y/x)\ne0$. The two tangent equations on $T=1$ make the triple of logarithmic components of $n$ proportional to
$$
                    (B_1-C,\ C-A,\ A-B_1).
$$
The proportionality factor is nonzero. For this representative the left side of (2) is
$$
 A(B_1-C)^5+B_1(C-A)^5+C(A-B_1)^5
   =-2e_2(A-B_1)(A-C)(B_1-C)
$$
in characteristic five, a contradiction. This rules out the general point of every possible two-dimensional special component and finishes the proof.

## Degree two at five

Now $B=\alpha s^2+\beta st+\chi t^2$. Again use the weights one on the four base forms and two on the coefficients of $B$. At five the four sixth powers omit indices $3,4,8,9$. Matching these four coefficients on the right of (1) gives
$$
 3\alpha^2\beta=0,\quad
 \alpha(\alpha^2+3\alpha\chi+3\beta^2)=0,\quad
 \chi(3\alpha\chi+3\beta^2+\chi^2)=0,\quad
 3\beta\chi^2=0.
$$
The only projective solution over the algebraic closure is $[0:1:0]$, checked in the three affine charts. Write $X=P s^2+Q st+S t^2$. The matrix whose entries are the dot products of the fifth powers of these columns with the columns themselves has rank at most one. In fact its only possible nonzero entries are the middle row at the outside columns, both $\beta^3$, from indices 5 and 7. If the three columns were independent this product of rank-three matrices through a four-space would have rank at least two.

* At $\beta=0$ the span is totally isotropic. If it is two-dimensional, it is one of the finitely many planes over the field of 25 above. Collapsed spans of dimension one also need consideration.
* At $\beta\ne0$, the right and left radical conditions force $P=S$. Indeed $P,S$ lie in the same one-dimensional left radical within the two-dimensional span and $Q^{[5]}$ takes the same nonzero value on both. Thus $X=P(s^2+t^2)+Qst$ and $R=\beta (st)^2$. In this reduction inversion $a\mapsto1/a$ preserves the section. A lift must break this symmetry to have nonzero trace in the pair character, since inversion negates the transferred form. We can in fact exclude a surface at these reductions.

### The nonzero middle coefficient

**Claim.** The part of the closure of the characteristic-zero section locus with $\beta\ne0$ in the reduction has special-fiber dimension at most one. Thus a horizontal surface cannot meet this open. The argument allows all changes of the section, including those breaking inversion.

Keep integral lifts of $\alpha,\beta,\chi,P,Q,S$ in (1). In the positions 4 and 8, the Fermat contribution is divisible by five as a polynomial and so are the mixed terms. Since $3\beta^2$ is a unit and $\alpha,\chi$ reduce to zero, we obtain $\alpha,\chi\in(5)$ even over a ramified DVR. The contribution $3\alpha^2\beta$ at index 3 is now zero modulo 25. Divide that coefficient equation by five and reduce. In what follows all letters denote residues, in particular $S=P$.

For a polynomial $D$ write $[D]_i(P,Q)$ for the coefficient of $u^i$ in $D(P+uQ)$, and put
$$
 e(P,Q)=4\sum_i P_i^3 Q_i^3+3[vT^3xy]_3(P,Q),\qquad
 m(P,Q)=3[M_1]_1(P,Q).
$$
The divided equation is
$$
                         e(P,Q)+\beta m(P,Q)=0.               \tag{3}
$$
Indeed the coefficient from one sixth power is $20P_i^3 Q_i^3+30P_i^4 Q_i S_i$ before division, and $P^{[5]}\cdot Q=0$. Substitution $P(1+t^2)+Qt$ also gives $5[vT^3xy]_1$ in index 3, zero in the residue field. The multiplier $1/7$ reduces to three.

Project to $[P]$ on the smooth irreducible Fermat surface $F_0(P)=\sum P_i^6=0$. The direction $[n]$ of the line $\langle P,Q\rangle$ is in the projectivized tangent plane modulo $P$, a projective line. Set
$$
 d_0=n^{[5]}\cdot P,\qquad q=d_0 n-F_0(n)P.
$$
For a solution $d_0\ne0$, since $Q^{[5]}\cdot P=\beta^3\ne0$. Then $Q=g q$ for some $g\ne0$. This follows from $F_0(Q)=0$, $P^{[5]}\cdot n=0$. Normalize a coordinate of $P$ to one, and write
$$
 \ell(P+u q)=a_0+a_1 u+a_2 u^2+a_3 u^3,\qquad D=q^{[5]}\cdot P.
$$
The conditions $\ell(2P\pm Q)=0$ imply $g^2a_2=-4a_0$ and $g^2a_3=-4a_1$. The line is not contained in $\ell=0$. Every line in that cubic has $T=0$ and another coordinate zero by the factor argument above. On such a coordinate line $P^{[5]}$ cannot annihilate the entire two-space. Thus there are at most two choices of $g$, and finitely many of $\beta$.

Cubing (3) with $\beta^3=g^5 D$ gives $g e(P,q)^3+D m(P,q)^3=0$. Consequently the direction must satisfy
$$
 \begin{aligned}
 G&=a_0a_3-a_1a_2=0,\\
 H&=a_2D^2m(P,q)^6+4a_0 e(P,q)^6=0.
 \end{aligned}
$$
These are binary forms of degrees 18 and 108 because $q$ has degree six in the direction. The replay checks that they have no common zero at
$$
 P=(1,1,r^2,4r^2+2r+4),\qquad r^3+r+1=0
$$
over the field of 125 elements. Take $n_v=0,n_T=1,n_x=t$, solving $P^{[5]}\cdot n=0$ for $n_y$. The affine ideal with the cubic relation contains one and both forms have full degree, excluding the direction at infinity too. Properness of the direction line over this coordinate chart now excludes dominance over the Fermat surface.

It remains to bound fibers over curves of special points $[P]$. Whenever $d_0$ is not identically zero it has a single zero of order five on the direction line. In a linear complement of $P$ inside its tangent plane, $F_0(n)$ has at most a simple zero there. Indeed if $F_0(n)=0$, then $n^{[5]}$ kills $P$ and $n$. If it killed the remaining tangent direction as well it would be proportional to $P^{[5]}$, impossible. Thus at that direction, after removing any common scalar factor, $q$ specializes to $P$ projectively. If $a_0\ne0$, then $G$ cannot be identically zero since at $q=P$ its value is $(1-9)a_0^2$.

If $a_0=0$, the first derivative $b(n)=[\ell]_1(P,n)$ is nonzero as a linear form on the tangent plane modulo $P$ away from finitely many points. This was checked above on each component of $C_0$ by independence of the two tangent equations. Now $a_1=d_0 b(n)$ and
$$
 a_2=d_0\big(d_0[\ell]_2(P,n)-2F_0(n)b(n)\big).
$$
The two terms inside the parentheses cannot agree identically. At the zero of $d_0$ the first vanishes to order at least five and the second to order at most two. Thus $G$ is nonzero here as a polynomial as well. Points with identically zero $d_0$ have no solutions. We have finite fibers outside a finite set of points, and at most the one-dimensional direction line up to finite choices on that set. This proves the claim.

Any surface of degree-two sections must therefore specialize entirely into $B=0$ at five. The rank-two and rank-one spans there remain open. In particular a positive-dimensional special fiber in $B=0$ alone does not establish lifting.

## Replay

The [symbolic checks](cyclic_quartic_sections.py) verify the section identity, the quadratic incidence lift, the two low coefficients, the tangent obstruction and both degree-two projective calculations.

~~~sh
python research/cyclic-triple-residual/cyclic_quartic_sections.py
~~~

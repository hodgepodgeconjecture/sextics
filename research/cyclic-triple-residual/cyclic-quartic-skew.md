# The twelve skew genus-two patterns

**Result.** At each of the twelve skew reductions in the [projection list](cyclic-quartic-odd.md), every characteristic-zero component of the marked pair chart on the [fixed sextic](../../data/cyclic-triple-residual/instance.rec) specializing through the point has dimension at most one. We allow arbitrary ramification, arbitrary algebraic orientations, and variations of the cover, bundle and sections. Together with the [symmetric calculation](cyclic-quartic-moving-divisor.md) this covers all 24 patterns from that list. The hypotheses on the starting reduction, in particular the field of definition there, remain essential.

An extra tangent vector at the initial point always has a quadratic obstruction in characteristic five. Over a ramified base the square of this vector can contribute at the first divided order. The proof keeps that contribution.

## 1. Data and tangent vectors

Use the [marked equations](cyclic-quartic-double-unitary.md#two-deformation-problems) with $X=(v,T,x,y)$, $d=s^2-t^2$, $D=(st)^2(s^2+t^2)$, $R=stB$ and $k=5/7$.

$$
\begin{aligned}
 dH&=T^3+vxy,\\
 0&=M_0(X)+5R M_1(X)+kR^2xy-DB^3+k^2(st)^2H^2,\\
 M_0(X)&=\sum X_i^6+k vT^3xy,\qquad M_1(X)=(vy^3+T^3y)/7.
\end{aligned}
$$

Work in the unmarked chart first, retaining the second equation modulo 25. In the special fiber $\pi:\Gamma\to\mathbb P^1$ is the smooth double cover $z^2=Z$, with $K=\pi^*\mathcal O(1)$ the canonical bundle. We use additive notation for line bundles. As in the [moving-divisor argument](cyclic-quartic-moving-divisor.md), put

$$
 \mathcal D=\mathcal O(\Delta),\qquad 2\mathcal D=3K,\qquad
 W^2=J=p+z,\quad UW=V,\quad U^2=(p-z)/\kappa .
$$

Here $p,V$ are binary cubics, $p^2-Z=\kappa V^2$ and $p,V$ are coprime. The divisor $\Delta$ is cut out by $V=0$ on $z=-p$. The two sections $U,W$ give a base-point-free pencil of degree three. The argument will keep track of the known smooth family of dimension eight

$$
 X=nN+h(aU+bW),\qquad B=\epsilon h^2 l,\qquad
 \mathcal L=\mathcal D+E,\quad h=0\text{ on }E .
 \tag{1}
$$

The divisor $E$ of degree three moves near $\Delta$ with canonical section $h$, initially $W$. The section $N$ of $\mathcal L$ is a unit along $E$ and varies in five dimensions. The cover and stripped data are fixed. We remove the two presentation scales throughout. Here $l$ vanishes at one mark and $\epsilon=\pm1$ allows the sign convention in the projection list. The isotropic vector $n$ spans the radical of the tangent plane and the quotient frame $a,b$ has Frobenius Gram matrix $\epsilon g$, where $g$ has off-diagonal entries $c,-c$ and diagonal zero. Thus

$$
 c(U^5W-W^5U)=D l^3.
$$

The [finite check](cyclic_quartic_skew.py) verifies the following table. The points in it are unramified for $\pi$. In type I the double point lies over an axis and the simple point over a zero of $s^2+t^2$. In type II the triple point lies over the zero of $l$. The last column lists all extra tangent directions by their changes of $B$, using a linear form $A$ or scalar $u$.

| Type | Count | Divisor | Rank of 26 columns | Extra $\dot B$ |
|---|---:|---|---:|---|
| I | 8 | $2P+Q$ | 19 | $pA$ |
| II | 4 | $3P$ | 20 | $u p l$ |

In the [26-column matrix](cyclic-quartic-radical.md#all-the-unmarked-motions-in-the-symmetric-case) keep the coefficients of $V,J$ fixed in their presentation in $1,z$ and take zero Picard variation. Each displayed $\dot B$ is canceled by a unique change of $Z$. The resulting changes of $Z$ are independent modulo its scalar, so they are independent of (1). The sign can be absorbed by multiplying the change of $B$ by $\epsilon$. Five transverse columns add five independent conditions by restriction to $4\Delta$ as in the symmetric case. Indeed one may take a transverse vector pairing to one with $n$ and orthogonal to $a,b$. Its contribution is $N^5$ times a section of degree six. The tangent dimension after both scales is $36-5-\mathrm{rank}-2$. Thus the table exhausts the excess over eight.

## 2. The quadratic obstruction and arbitrary ramification

Take a trait through the initial datum, with uniformizer $\varpi$. Write $e=\mathrm{ord}_\varpi 5$ in mixed characteristic and $e=\infty$ in equal characteristic five. Compare with (1) modulo $\varpi^e$. If the map first departs from this family at order $r<e$, lift its parameters by smoothness and absorb the eight tangent motions at order $r$. The difference at that order is a nonzero extra vector from the table. If there is no departure in mixed characteristic, put $r=e$. The comparison works for maps to any truncation containing the orders in use. In particular (1) is locally a smooth embedded family in the ambient presentation by its injective tangent map.

Lift the reference data locally along $\Delta$ retaining the factor $h$ in the two quotient rows and $h^2$ in $B$. This only requires matching the given data through order $r-1$. Locally one may lift the equation of the divisor and the stripped sections in smooth curve coordinates. The transverse coordinate $Y$ is global, namely the coefficient of a fixed complementary vector in the decomposition of $X$ in a lifted frame. In mixed characteristic choose $n$ lifted to $M_0=0$ with $a,b$ tangent there. This is possible by a unit partial derivative. In the transverse coordinate take the reference to be zero.

**Change of local coordinates.** The table specifies the change of the coefficients of $B$ in the moving basis $1,z$. At fixed base coordinate near $\Delta$, signs suppressed, the change is instead

$$
 b_1=\dot B+l\dot J,\qquad \dot J=\dot Z/(2z).
$$

Here one may choose the reference variation to have no increment at order $r$ in the eight free parameters after making the comparison. An extra reference motion contributes a multiple of $W$ to $b_1$. The linearized equation for the extra vector gives

$$
 3(\dot B+l\dot J)=\frac{cV^5}{D l^2J^2}\dot J
 =\frac{l}{1-(J/V)^4}\dot J .
$$

Since $J/V=W/U$ and $U$ is a unit here, this yields $b_1\equiv 2\dot B\bmod W$ in characteristic five, with the common sign restored if needed. The replay also checks $l\dot Z+2p\dot B=0$ modulo the full binary cubic $V$, including its multiple roots.

Restrict the unmarked equation modulo $h^4$ and work through order $\min(2r,e)$. The transverse linear term is $N^5Y$ at its first nonzero order, with the transverse vector normalized as above. The pure quotient terms in characteristic five are fifth powers times linear forms. Terms with fewer than four factors of $h$ from these products require at least five changed factors in the fifth power. In mixed characteristic the other terms from the pure quotient part have coefficients divisible by five and give zero on the reference modulo $h^4$. In $-DB^3$ the linear correction is a multiple of $h^4$, and at order $2r$ the contribution modulo $W^4$ is

$$
 Q=-3\epsilon D l W^2 b_1^2.                                  \tag{2}
$$

For type I, $D$ has precisely the orders of $\Delta$ there and $l$ is a unit. For type II, $D$ is a unit, $l$ has order one, and $b_1$ has order one for a nonzero extra. In both cases $Q$ vanishes on $3\Delta$. It cannot vanish on $4\Delta$ for a nonzero extra. In type I this would require $A$ to vanish at the two distinct base points, and in type II the order is nine instead of twelve.

For $2r<e$ these are the only possible terms. Inductively $Y$ vanishes at all earlier orders, since restriction of a section of degree six to the length-twelve $4\Delta$ is injective and $N$ is a unit. At order $2r$ restriction to $3\Delta$ still forces its coefficient to be zero. This contradicts (2). These coefficient comparisons are valid also for a moving $h$, by flatness of its thickenings and reduction at each first nonzero order.

Consequently $2r\ge e$ in mixed characteristic. In characteristic five every arc belongs to (1), and a first-order extra cannot extend through order two. The reduced unmarked germ is therefore exactly (1). Indeed a reduced component escaping that smooth subgerm would give a trait through the point with generic point outside it, by a curve section and normalization.

## 3. Away from the initial divisor

We need the scheme structure at a general moving $E$. The extra vectors disappear there. To see this consider $f=[U:W]$ of degree three. The map $(\pi,f)$ to $\mathbb P^1\times\mathbb P^1$ is birational onto its image by coprimality of the degrees. The image has arithmetic genus two, equal to the genus of the source, so this map is an embedding.

At (1) the same restriction to $4E$ forces a first-order transverse variation to vanish. Project any remaining tangent vector to a rational variation $\dot f$ at fixed base coordinate, using the ratio of the two quotient rows. This variation has at most simple poles at ramification of $\pi$ since differentiating the double-cover equation divides by $2z$. Shrink around the initial divisor so that $E$ avoids that ramification. Put

$$
 A_0=\mathrm{div}(\pi^*(D l^2)),\qquad G=\gcd(E,A_0).
$$

At a point of multiplicity $m$ in $E$ and $j$ in $A_0$, away from ramification, the variation has order at least $-m$ by the common factor. It also has order at least $j-2m$. Indeed divide the equation by the sixth power of the row whose stripped value is a unit. The left side is a unit constant times $f-f^5$ in the corresponding chart. On differentiating the right side the $B$ variation has order at least $j-2m$ and the denominator variation has order at least $j-m$. At ramification the same calculation allows one extra pole in the varying sections. Thus

$$
 \dot f\in H^0(f^*T_{\mathbb P^1}+\mathrm{Ram}_\pi+E-A_0+G)
 =H^0(E+G-2K).
$$

Here $f^*T_{\mathbb P^1}=3K$, $\mathrm{Ram}_\pi=3K$ and $A_0\sim8K$. If $\dot f=0$, all branch variations vanish modulo scaling. Indeed $df$ is nonzero at every ramification point of $\pi$ by the embedding, so absence of a simple pole forces $\dot Z$ to vanish at all six branch values. With the cover fixed the two quotient rows must then be the fixed stripped pair times a common varying section, because $U,W$ have no common zero. The linearized equation fixes $B$ given those rows, as $3DB^2$ is generically nonzero. This is exactly the tangent space of (1), including $N$.

Suppose $E$ varies on a component specializing to $\Delta$. The common part $G$ is generically fixed, with $G\le\Delta$. If $\deg G=0$ the displayed bundle has negative degree. Degree one for $G$ would require $E+G\sim 2K$, hence $\Delta\sim 2K-G$ in the limit, impossible since $|2K-G|$ has a base point. If $\deg G=2$, write $\Delta=G+P_0$, $E=G+Q_0$. Effectivity would give $2G+Q_0-2K\sim Y_0$ for a point $Y_0$, so with hyperelliptic involution $\iota$,

$$
 Y_0+\iota Q_0\sim 2G-K\sim 2\iota P_0 .
$$

The right side has a unique effective representative since $P_0$ is unramified. This forces $Q_0=P_0$. Degree three would already fix $E$. Thus at a general moving $E$ there is no extra tangent, and the smooth family (1) exhausts the unmarked scheme germ there.

## 4. First divided equation on the fixed member

Use the coefficients from the [first local test](cyclic-quartic-radical.md#the-first-local-obstruction-on-the-fixed-member). For a tangent vector $w$ write $\beta(w),\delta(w)$ for the coefficients of orders two and three in $M_0(n+qw)$ divided by five and reduced. Put $\chi=M_1(n)$, $\omega(w)=\partial_w M_1(n)$ and let $\zeta$ be the polar coefficient of $\beta$ on $(a,b)$. Define the fixed sections

$$
 S=\epsilon stl,\qquad L=\beta(aU+bW)+\chi S,\qquad
 M=\delta(aU+bW)+\omega(aU+bW) S .
$$

For a mixed-characteristic trait the first divided condition modulo $h^4$ at the special point is

$$
 N^5Y_e+h^2 N^4 L+h^3 N^3 M+\widetilde Q=0 .                 \tag{3}
$$

Here $Y_e$ is a section of $\mathcal L$, after dividing by five. At $E=\Delta$ the term $\widetilde Q$ is zero unless $2r=e$, in which case it is (2) times the nonzero reduction of $\varpi^{2r}/5$. At a general moving $E$ it is zero by Section 3. Formula (3) follows by the comparison in Section 2. The vanishing of the constant and linear terms of $M_0$ on the lifted frame leaves exactly its divided quadratic and cubic terms, and the $5R M_1$ term gives the other two displayed contributions. The terms $kR^2xy$ and $k^2(st)^2H^2$ have no contribution at this precision and jet order. In particular $Y_e$ vanishes along $2E$.

The [replay](cyclic_quartic_skew.py) uses the following finite data. There are 3,276 possible radical points $[n]$ over the quadratic field. In the quotient of each tangent plane the two directions $[a],[b]$ must be distinct isotropic lines. There are six such lines and they are defined over the quadratic field. In a unitary frame the matrix $K_0$ of the quotient vectors satisfies $K_0^{[25]}=K_0 g^{-1}g^t=-K_0$. Thus with $\lambda^2=3$ and $\theta^2=\lambda$ the quotient vectors are $\theta$ times vectors over $\mathbb F_{25}$. One can choose lifts with the same property by absorbing multiples of $n$ into $N$. For any ordered pair of directions and either sign there are exactly 24 frame choices, because scaling the first vector by a nonzero element of $\mathbb F_{25}$ fixes the second scalar by the cross pairing. The equations on vanishing and proportionality used below are invariant under the radical representative choices. For example $\delta(w+cn)=\delta(w)+4c\beta(w)$ and $\omega(w+cn)=\omega(w)+4c\chi$ with $n$ fixed.

Of the 19,656 choices of $[n],[a]$, exactly 144 have $\beta(a)=\chi=0$.

| Support of $n$ | Count | Additional facts |
|---|---:|---|
| $v,x$ | 36 | $L=M=0$ |
| $x,y$ | 36 | $L=0$ |
| All four | 72 | $\zeta\ne0$ and $T^3+vxy\ne0$ at $n$ |

For the last assertion on $\zeta$, testing one complement suffices since $\beta(a)=0$ and the quotient has dimension two. In the first two rows the divided quadratic vanishes identically on the tangent plane, as is also verified in the replay. In these coordinates the two isotropic directions have nonzero components in both of the two remaining coordinates.

## 5. The two supports of size two admit no lift

For support $x,y$ put $x=N,y=\eta N$, $\eta^6=-1$, with quotient coordinates $v,T$. Here $M$ is a nonzero constant times $S$ times the stripped $v$ row, by the term $Rvy^3$. That row is a unit along $\Delta$ since the coefficient of $U$ is nonzero. At the initial divisor equation (3) forces $Y_e=0$ by restriction to $3\Delta$. Divide by $W^3$. In type I at the double point the $M$ term has order one because $S$ has a simple zero there. The correction is a unit times a square modulo the length-two divisor, which cannot have order one. In type II the $M$ term again has order one at the triple point and the correction is either a unit or zero there modulo $W$. Thus neither type can lift.

For support $v,x$ write $v=N,x=\eta N$ and choose quotient coordinates $T,y$. Lift $\eta$ as a sixth root of $-1$ and take $Y=x-\eta v$. First suppose $r<e$. The comparison modulo $h^4$ can now be made all the way through order $2r$, even when $2r\ge e$. Indeed $T,y$ are multiples of $h$ modulo $\varpi^r$, and $B$ a multiple of $h^2$ there. The reference contributions of the mixed terms with coefficient $k$ vanish modulo $h^4$ and their changes have valuation at least $e+r>2r$, using $Y=0$ on the reference. The squared term has valuation at least $2e$. The exact cancellation of $v^6+(\eta v)^6$ leaves a transverse linear term with unit coefficient along the divisor. As in Section 2 it cannot cancel (2). Hence the lift must agree with (1) modulo five, including all its nilpotent parameters.

Work next modulo $\varpi^{e+1}$. Locally write

$$
 T=hT_1+5T_2,\qquad y=h y_1+5 y_2,\qquad B=h^2 b_0+5 B_2.
$$

Restriction to $h^4$ forces $Y=0$ to this precision by the degree-six argument. The reference contribution $h^6(T_1^6+y_1^6-D b_0^3)$ is divisible by $5h^6$ since the special-fiber identity holds modulo five on the full truncated base, and $h$ is a nonzerodivisor there. Divide by five and take the coefficient of $h^4$ on the special divisor. This gives

$$
 -3D b_0^2 B_2+\eta N^2 T_1^3 y_1/7=0\quad\text{on }\Delta .
$$

At every point of its support either $D$ or $b_0=\epsilon l$ is zero. But $T_1,y_1$ and $N$ are all units there. This is a contradiction. These exclusions apply already to a trait through the initial point, hence also rule out any horizontal component through that point.

## 6. Fixed and moving divisors

As in the [dimension argument](cyclic-quartic-moving-divisor.md#working-on-the-whole-special-fiber-germ), a horizontal component of dimension at least two on the generic fiber specializing through the point would yield a special component there of dimension at least two in its flat closure. A trait at a general point of this special component supplies (3). By Section 2 its reduced support is in (1). At each of the four marks outside $E$ the value of $N$ has finitely many possibilities by the [line argument on the marked cubic](cyclic-quartic-moving-divisor.md#effect-of-the-marks).

### Fixed $E=\Delta$

If $(\beta(a),\chi)\ne(0,0)$ then $L|_\Delta\ne0$. Indeed $U^2|_\Delta=2p/\kappa$ and $S|_\Delta$ are independent by the rank-three test on $V,p,stl$. We have $Y_e=mW^2$ by degree. Modulo $3\Delta$ the correction in (3) vanishes, so $mN+L=0$ along $\Delta$. Thus $m\ne0$ and $N$ lies in the span of $L,V,J$, since the sections vanishing along $\Delta$ are spanned by $V,J$. The last two have independent evaluations on the marks off $\Delta$ by the replay. This leaves dimension at most one.

Only the last row of the table in Section 4 remains. Type II is impossible since at the point of $\Delta$ on the mark the cubic of $n$ is nonzero. In type I the four marked evaluations of $N$ have finitely many possibilities. Their common kernel on $H^0(3K)$ consists of $d$ times binary linear forms, by division by $d$. Each possible affine plane of choices therefore has the form $N_0+d(is+jt)$. Equation (3) gives $Y_e=0$ by restriction to $3\Delta$ because $L$ vanishes on $\Delta$. Divide through by $W^3$ and restrict to $\Delta$. The section

$$
 F_N=N^3\big(\zeta U N+\delta(a)U^3+\omega(a)US\big)
$$

must equal a fixed unit times a square of a binary linear form on $\Delta$, allowing zero. In fact (2) after division is a scalar times $(D/W)l p^2 A^2$ there. Absorb the scalar into the square over the algebraic closure.

This condition cuts every such affine plane properly. After division by the fixed unit and local trivializations, use a base coordinate $r_0$ taking $P,Q$ to $0,1$. The three data on $2P+Q$ of a square of $a_0+b_0r_0$ are $u=a_0^2$, $w=2a_0 b_0$, $v=(a_0+b_0)^2$. They satisfy $uv=(u+w/2)^2$. In the degree-four leading terms for $F_N$, use coordinates $i,j$ so that the varying linear form is $i+jr_0$. Since $d$ is a unit at both points and $\zeta\ne0$, the first and third entries are nonzero constants times $i^4,(i+j)^4$, while the middle entry is a combination of $i^4,i^3j$. In degree eight the left side has a nonzero $i^4j^4$ term and the right side has none. This proves the required dimension bound even when $2r=e$.

### Moving $E$

Here $\widetilde Q=0$ by Section 3. The sections $U^2,UW,W^2,S$ are independent, again by the rank test and the nonzero $z$ coefficient of $J$. The only points with $L$ identically zero are the two excluded supports in Section 5. If $Y_e=0$ then $E$ is a subdivisor of the fixed zero divisor of $L$, so it cannot move. Otherwise $Y_e$ vanishes on $2E$ and degree gives $E\in|\mathcal D|$.

For a general value take $h=W-qU$ and $Y_e=m h^2$. Equation (3) gives $N=-L/m+hZ_1$ and $Z_1L=M$ on $E$, with $Z_1\in\langle U,W\rangle$. The independence of $U^2,S$ on $E$ follows by openness from $q=0$. Since $W=qU$ on $E$, comparison requires the cubic identity

$$
 \beta(a+qb)\omega(a+qb)=\chi\delta(a+qb)
$$

for all $q$. For each general $q$ the directions left for $N$ are $L,h^2$, as $Z_1$ is determined modulo $h$. A surface would force their evaluations at the four marks to have rank at most one. The evaluations of $h^2$ span at least two dimensions as $q$ varies, since $V,J$ do. Thus $L$ must vanish at all four marks.

The replay tests the cubic identity on four directions in a basis of each quotient. This condition is independent of the basis. For $L\ne0$ only 12 radical points pass, six each with support $v,y$ and $v,T,y$. For each point test the 30 ordered pairs of distinct isotropic directions, the 24 scalars, both signs and the 12 patterns. Since $\theta^2=\lambda$, the marked quadratic expression uses only arithmetic over the quadratic field. None of these 207,360 choices makes $L$ vanish at all four marks. This finishes the proof.

## Replay and scope

Run from the repository root with the same dependencies as the odd-pattern calculation.

~~~sh
d=research/cyclic-triple-residual
python "$d/cyclic_quartic_odd.py"
python "$d/cyclic_quartic_radical.py"
python "$d/cyclic_quartic_skew.py"
~~~

The argument bounds dimensions through the stated smooth reductions. The [trigonal argument](cyclic-quartic-trigonal.md) removes the field restriction for projections into these Hermitian tangent planes. Other projected planes, degenerations of the cover and other initial line bundles remain outside this calculation. The protected certificate remains open. The finite checks support a written proof and have not been formalized in Lean.

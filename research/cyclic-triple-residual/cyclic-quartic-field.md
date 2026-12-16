# A rank-one construction over the field of 25 elements

We enlarge the [even-$B$ search](cyclic-quartic-low.md) by allowing both $Z$ and $B$ to have coefficients in $\mathbb F_{25}$. The search finds four smooth rank-one Gram data. Each gives a two-parameter family of marked maps in characteristic five. In the even equation there is also a smooth conic of directions admitting fourth-order extensions. A local computation obstructs them at order five.

The family in (1) does **not** lift to the fixed member, even with ramification and changes of the bundle. A second orientation passes the first local test. A global obstruction and a later local coefficient rule out all lifts there as well. These are partial results in the pair chart. They do not establish a nonzero trace or a protected certificate.

## 1. An exhaustive coefficient search

Use $z^2=Z$, with $Z$ a squarefree binary sextic, $B$ a nonzero binary quartic, and weight-one bundle $3K$ for $K$ the pullback of $\mathcal O(1)$. Write $D=(st)^2(s^2+t^2)$, $d=s^2-t^2$, $R=stB$ and use [equation (1)](cyclic-quartic-full.md#1-reduction-to-a-finite-list-of-frames). For $X=P+c z$ over the quadratic field and $c\ne0$, the [isotropic exclusion](cyclic-quartic-low.md#1-why-four-more-pairs-suffice) still applies. The two cross terms are independent. Normalize the first nonzero coefficient of $B$ to $1$ or $\lambda$ according to square class, with $\lambda^2=3$. Normalize the norm of $c$ to $3$ by rescaling $z$. This leaves $Z$ up to multiplication by a cube root of unity. These changes use scalars in the quadratic field, since its norm is onto and all cube roots of unity in it are squares.

For the monomial column $m=(s^3,s^2t,st^2,t^3)^t$ require
$$
 DB^3-3 Z^3=m^{[5]t}Gm,\qquad G^{[5]t}=G.
$$
A necessary condition is that the left side evaluates into $\mathbb F_5$ on the 26 rational points of the parameter line over $\mathbb F_{25}$. At $t/s=0,2,3,\infty$ this leaves 13 values of $Z$ each. With $1,4,\lambda$ added, the seven values determine a sextic. Take the least representative of the first nonzero evaluation modulo the cube roots of unity in that order. There are $(13^4\cdot25^3-1)/3=148,755,208$ choices and $(25^5-1)/12=813,802$ quartics.

The [enumerator](cyclic_quartic_field.cpp) indexes the quartics by the imaginary parts of $DB^3$ and compares all 22 remaining evaluations, including those used for hashing. The [replay](cyclic_quartic_field.py) independently checks the three missing coefficients and the Hermitian identities on all 3,410 matches. Exactly 1,876 have squarefree $Z$.

| Rank of $G$ | Smooth pairs | Already represented over five | Additional pairs |
|---|---:|---:|---:|
| 4 | 1,480 | 56 | 1,424 |
| 3 | 374 | 30 | 344 |
| 2 | 18 | 4 | 14 |
| 1 | 4 | 0 | 4 |

Rank four for $G$ is impossible in $c^\perp$. The counts are of normalized data before further parameter symmetries, marks or lifting.

## 2. Two actual motions on the special fiber

For each rank-one form write $m^{[5]t}Gm=k^6$. The replay checks
$$
 Z=kg,\qquad B=kl,\qquad k^3+3g^3=D l^3,
$$
where $k,g$ are binary cubics and $l$ is linear with its zero at one mark. In ascending $t$-degree, using $a+5b$ for $a+b\lambda$, the first example is
$$
 k=(1,2,19,22),\quad g=(2,4,23,14),\quad l=(5,20).
$$
All four $k$ are nonzero at both marks, with $Z$ nonzero there too. Write $\Delta$ for the three ramification points over the zeros of $k$. The divisor of $k$ on the cover is $2\Delta$. Both $D$ and $l$ are units along $\Delta$ by squarefreeness and the identity.

Take $\eta=2$, $\xi=2\lambda$, with sixth powers $-1,3$ respectively. Put
$$
 v=k,\qquad T=N=d(is+jt),\qquad x=\xi z,\qquad y=\eta N.                 \tag{1}
$$
The reduced sextic equation holds and $T^3+vxy$ is divisible by $d$. For $N$ a unit on $\Delta$ the rows have no common zero. The two variations of $N$ are independent with $v,x,B$ fixed. They survive the presentation scales, and an automorphism over the parameter line is at most the deck involution. These are actual marked motions in characteristic five. The protected numerator still has to be tested in characteristic zero.

## 3. A conic through order four, with a fifth-order obstruction

First vary just $v=A$, $Z$ and $B$ as binary forms with $N$ fixed in (1). Work in characteristic five with parameter $\tau$. The marks hold identically. The equation is
$$
 A^6+3Z^3-DB^3=0.
$$
The derivative $J$ at $(k,kg,kl)$ has rank twelve on sixteen inputs. Its kernel consists of $(V,2gV,2lV)$ for binary cubics $V$. Modulo scale these form a three-space. Indeed, along this tangent the left side is
$$
 (k+\tau V)^6-k^3(k+2\tau V)^3.
$$
The second coefficient is $3k^4 V^2$. The image of $J$ has codimension one inside the thirteen-space of forms divisible by $k^2$. The resulting quadratic form on $V\bmod k$ has rank three in each example by the replay. Thus the second-order condition is a nonsingular conic in the projective plane.

Here is why **every** conic direction extends through order four, even over the algebraic closure. At a root of $k$ use $b=B/l$ as local parameter varying with $\tau$. Choose the local cube root $\omega^3=D/3$ with $\omega=g/l$ at that root. The difference $g-\omega l$ has order three in $k$. For any extension having the specified first derivative, $U=Z-\omega B$ belongs to $(b,\tau)^2$. After solving the second coefficient it belongs to $(b,\tau)^3$, and after solving the third it belongs to $(b,\tau)^4$. To see these last two assertions use the local equation
$$
 A^6+9\omega^2 B^2 U+9\omega B U^2+3U^3=0.
$$
If $U$ starts in total degree $m=2$ or $3$, its first contribution has degree $m+2<6$ and is a unit times $b^2 U_m$. As the coefficients through order $m$ in $\tau$ vanish, this is impossible.

Consequently at order three or four, given a solution through the preceding order, the residual vanishes to order at least two at each root of $k$. Indeed its total degree is at least five or six respectively in $(b,\tau)$, and the earlier coefficients vanish. Thus it belongs to the thirteen-space above. Adjusting the previous coefficient along $(W,2gW,2lW)$ changes the new residual by $6k^4 VW$ modulo the image. This polar functional is nonzero on each projective conic point. It supplies the missing dimension.

At order five choose a root $p$ of $k$ with $V(p)\ne0$. Then $A=b-\tau V(p)$ to first order. In total degree six the coefficient of $b\tau^5$ from $A^6$ is $-V(p)^5\ne0$. All the other terms in that degree are divisible by $b^2$ since $U$ has order at least four. This forbids a fifth-order extension. The replay solves for the successive corrections and checks the failure for all $4\cdot26$ projective conic points rational over the quadratic field. This argument concerns the even subsystem, with no inference about mixed characteristic from the jet failure alone.

## 4. The family (1) has no lift, even with ramification

We now allow all deformations of the map, cover and line bundle in the smooth chart. Suppose a lift exists to a DVR with uniformizer $\pi$ and $e=\operatorname{ord}_\pi(5)$. Work through order $e$, allowing a residue field extension. At each point of $\Delta$ use $T$ as a local frame and write
$$
 X=x/T,\qquad V=v/T,\qquad Y=y/T,\qquad C=B/T^2
$$
on the affine base chart $s=1$. Here $X$ is a local parameter on the varying curve, since it has a simple zero on the initial fiber. In that fiber $V$ has order two with nonzero leading coefficient, $C$ has order two and both are even in $X$. In fact the deck involution takes $X$ to $-X$. Every initial global section of $3K$ divided by $T$ has **zero cubic coefficient** in $X$, being an even function plus a constant multiple of $X$.

We show inductively that up to every order below $e$, the section $y$ is a constant linear combination of $T,v,x$. Suppose this holds modulo $\pi^j$ for $1\le j\le e$ and write
$$
 y=cT+a v+b x+\pi^j S,\qquad (c,a,b)\equiv(\eta,0,0)\pmod\pi .
$$
The starting case is (1). The error $S$ is a section of the varying line bundle. The coefficients $c,a,b$ are global scalars. For the calculation at order $j$, work modulo $\pi^{j+1}$. In $1+V^6+X^6+Y^6$ the term from $S$ is $\pi^j\eta^5 S/T$ at this precision. The remainder is
$$
 P=1+c^6+c^5(aV+bX)+V^5 U_1+X^5 U_2,\qquad
 U_1=V+a^5(c+aV+bX),\quad U_2=X+b^5(c+aV+bX).
$$
Indeed the mixed terms in expanding the fifth power have a factor $5$ and a factor in $(a,b)$.

### Removing the moving cube

Choose $q$ in the maximal ideal so that $V'(q)^5 U_1(q)+U_2(q)=0$, with derivative taken in $X$. The special equation has simple root zero, so Hensel lifting applies. Since $q,V(q)$ reduce to zero,
$$
 V^5-V(q)^5=(X-q)^5\left(\frac{V(X)-V(q)}{X-q}\right)^5,\qquad
 X^5-q^5=(X-q)^5
$$
at the stated precision. The remaining factor multiplying $(X-q)^5$ is
$$
 W=\left(\frac{V(X)-V(q)}{X-q}\right)^5 U_1+U_2 .
$$
It vanishes at $q$ and has simple zero there. Hence $(X-q)^5 W=D\widehat C^3$ for a local series $\widehat C$, taking the cube root of a unit and choosing its reduction so that $\widehat C=C$ on the initial fiber. That choice is possible by the initial equation. This gives
$$
 P=D\widehat C^3+r_0+r_1 V+r_2 X,\quad
 r_0+r_1 V+r_2 X=
 1+c^6+c^5(aV+bX)+V(q)^5 U_1+q^5 U_2.                 \tag{2}
$$
The $r_i$ are local scalars, potentially different at the three points.

Through orders below $j$ the equation is $D(C^3-\widehat C^3)=r_0+r_1 V+r_2 X$. It follows that $C=\widehat C$ and each $r_i=0$ modulo $\pi^j$. Indeed at the next order of agreement the difference of cubes is a unit times $X^4$ times the new difference. The reductions of $1,V,X$ are independent modulo $X^4$. This proves the assertion by induction, starting with agreement modulo $\pi$.

### Returning to global sections

The order-$j$ terms of $r_0$ agree at all three points. To see this, the matrix of $V,X$ coefficients in $U_1,U_2$ reduces to the identity and their constant coefficients are in the maximal ideal. Thus a global linear combination of $r_1,r_2$ with multipliers in that ideal removes $V(q)^5,q^5$ from $r_0$. Both $r_1,r_2$ already vanish modulo $\pi^j$.

For $j<e$ there is no mixed term from the fixed sextic. Evaluation at the three points now gives the same value of $S/T$ at each one, since $C^3-\widehat C^3$ at order $j$ vanishes modulo $X^4$. Subtract this common scalar times $T$ from $S$ on the initial fiber. The result vanishes on $\Delta$, so is in the span of $k,z$ by the description of the sections of $3K$. It can be absorbed in the three global coefficients, completing the induction.

At $j=e$ the divided mixed term contributes a nonzero scalar times
$$
 \eta VX+st C(\eta^3 V+\eta)+(st C)^2\eta X .
$$
This follows by dividing the equation by $7T^6$ and accounting for $5/\pi^e$. The squared marking term has larger valuation. The first term has nonzero cubic coefficient, the middle term is even and the last has order five. All terms from (2) and $S/T$ have zero cubic coefficient, and the difference of cubes still vanishes modulo $X^4$ at this order. This is the contradiction. It uses no bound on $e$.

## 5. An orientation without the cubic obstruction

Consider instead the radical supported on $v,x$. Write
$$
 v=hN,\quad x=\eta hN,\quad T=p T_0,\quad y=q y_0,\quad
 \eta^6=-1,\quad p^6=q^6=1,\quad h^2\eta q=p^3 ,
$$
where the ordered rows $T_0,y_0$ are combinations of $k,z$ with Gram matrix $\operatorname{diag}(1,3)$ on the columns. Here $q$ denotes a phase. The removed phases have exact sixth-root lifts. Absorbing the radical scale in $N$ leaves $T_0^3+N^2y_0=0$ at the marks.

The replay enumerates 20 choices for the first row up to phase, fixing the second up to phase by orthogonality. At the four marked points it takes all square roots of $-T_0^3/y_0$ in the field of 625 elements. If $y_0$ vanishes then $T_0$ is nonzero there. The two differences of the values of $N$ on opposite sheets divided by the corresponding differences of $z$ must agree. This leaves two frames with four sign choices each per Gram datum. All retained values belong to the quadratic field and determine
$$
 N=N_0+d(is+jt)
$$
with $i,j$ arbitrary over the algebraic closure.

Here the mixed terms all vanish on $4\Delta$. Test the first divided equation for an **unramified** lift. The initial transverse correction to $x-\eta v$ must vanish identically. Indeed it contributes a unit times $N^5$ times a section of $3K$, while all remaining terms vanish along $4\Delta$. Restriction to this length-twelve divisor is injective, and we require no common zero so $N$ is a unit along $\Delta$. For the pure error one may lift $Z=kg,B=kl$ with the displayed factors, giving order at least six there. The other derivative columns vanish to order at least four. In the replay arbitrary coefficient lifts can be used instead, since changing the lifts adds derivative columns.

The remaining even derivative is $J$ of Section 3. The odd derivative has rank six by the [twist and two Picard columns](cyclic-quartic-full.md#2-coordinates-allowing-the-bundle-to-move), with the two unused cubic rows zero. Indeed a constant row transformation gives the reduced pure form $k^6+3z^6$, and varying these two sections, the branch, $B$ and the bundle gives exactly these two blocks. Project off both images. In the resulting 17 coordinates impose the vanishing of
$$
 \frac{7}{5}(T_0^6+y_0^6-DB^3)
 +N^2 T_0^3 y_0+p^3 q R T_0^3 y_0+h q^3 R N y_0^3+\eta h q R^2 N y_0 .
$$
The first term is evaluated on lifts before reducing and one lifts $\eta$ with $\eta^6=-1$. The phase triples $(p^3q,hq^3,\eta hq)$ take 72 values.

For each of $4\cdot8\cdot72=2,304$ tests the matrix on $1,i,j,i^2,ij,j^2$ has rank five and the kernel line has first coordinate nonzero. Normalize the first coordinate to one. Per Gram datum, 528 vectors satisfy none of the three required product identities and 48 satisfy exactly one. There is no unramified lift through 25 in this orientation. The next argument controls contributions from ramified deformations.

## 6. Why ramification cannot rescue the second orientation

In fact the unramified test in Section 5 is necessary for **every** lift in that orientation. Here both coefficients of $z$ in $T,y$ are nonzero. The replay checks a property of the surviving marks that matters at a later order. Put
$$
 X=y/v,\qquad V=T/v,\qquad Y=x/v,\qquad C=B/v^2
$$
locally on the three discs at $\Delta$. In the initial fiber $X$ is a parameter and $V$ has expansion $\alpha X+\cdots$ with $\alpha^6=2$. The two quotient rows are independent, so $V-\alpha X$ has order exactly two. Moreover every initial global section divided by $v$ belongs locally to
$$
 \langle 1,V,X\rangle\pmod {X^4}.                                 \tag{3}
$$
Indeed subtract a multiple of $v$ to kill its value at the point and then a multiple of $z$ to make it even before division by $v$. The remaining binary cubic is a scalar multiple of $k$ modulo order four there. This uses that $k$ cuts out twice each of the three ramification points.

### Detecting a departure from the moving-divisor family

In the unmarked characteristic-five equation there is a smooth eight-dimensional family as in the [moving-divisor construction](cyclic-quartic-radical.md#all-the-unmarked-motions-in-the-symmetric-case). Strip the common divisor $\Delta$ from $T,y$ and its square from $B$. Keep the resulting data and the cover fixed, multiply back by an arbitrary moving degree-three divisor and its square, and allow the free row $v$ to vary, with $x=\eta v$. The two quotient rows recover the divisor and their stripped values fix the scale. This gives eight independent parameters after removing presentation scales.

The unmarked tangent dimension is $36-2-5-12-6=11$ by the same presentation count and Section 5. The three additional directions are the directions of Section 3 modulo $k$, transformed by the constant quotient frame. They are detected by the values of $V$ at the three moving zeros $X=0$. Indeed in the binary direction $A=k+\tau V_1$, $Z=kg+2\tau g V_1$, the condition $y=0$ gives $z$ proportional to $A$ and hence $z^2=0$ to first order at the moving point. Thus $k=-2\tau V_1$ and $A=-\tau V_1$ there. Invertibility of the frame gives a nonzero multiple of $V_1$ at each point as the variation of $V(0)$. The three evaluations are independent modulo $k$.

Suppose the lift agrees with this smooth family modulo five, including its nilpotent parameters. Lift the family as ambient data one step further to precision $\pi^{e+1}$. For example lift the fixed $k,g,l$ and use $Z=kg$, lifting the three ramification points and dividing by their divisor as before. The moving divisor lifts by smoothness, and the free section lifts by vanishing of $H^1$. The stripped pure equation is zero modulo five, so its divided error, reduced modulo $\pi$, depends only on the starting point. The mixed term divided by five also depends only on that point. Comparing with the purported lift at order $e$ gives precisely the obstruction of Section 5 modulo the derivative image. The choice of reference lift does not affect this projection. Thus agreement modulo five is impossible.

Otherwise let $r<e$ be the first order of departure. Comparing through successive orders with the smooth family, a difference tangent to the family can be absorbed in its parameters. By the preceding tangent calculation the minimum valuation of $V(0)$ over the three discs is exactly $r$. This statement uses $X$ as the moving local coordinate, so it includes the motion of the zeros of $y$.

### The coefficient at order $e+r$

Set $m=e+r<2e$. We adapt (2) through order $m$, with $x=c v+aT+b y+\pi^j S$ at step $j$. Take $\eta$ to be an exact lift with $\eta^6=-1$. We will maintain
$$
 c-\eta,\ a,\ b\ \in(\pi^{5r})
$$
when choosing representatives through precision $\pi^j$. Start with $c=\eta,a=b=0$. Define $U_1,U_2$ as in Section 4. At each point take the same Hensel root $q$ of $V'(q)^5 U_1(q)+U_2(q)=0$. The residue derivative is now $1+\alpha^6\ne0$, and $q,V(q)$ have valuation at least $r$. In particular
$$
 q+\alpha^5 V(q)=0\pmod{\pi^{r+1}},\qquad
 (1+\alpha^6)V(q)=V(0)\pmod{\pi^{r+1}},
$$
where residue constants multiplying terms of order $r$ may be lifted arbitrarily.

Write $w=X-q$. Formula (2) holds through all orders below $m$. At order $m$ it holds modulo $w^4$, which suffices. In fact the binomial terms omitted in expanding $(c+aV+bX)^5$ have valuation at least $e+5r$. In expanding $V^5$ about $V(q)$, or $X^5$ about $q$, the first mixed term has valuation at least $e+r$ and contains $w^4$. The other mixed terms have still higher valuation. The construction of $\widehat C$ is unchanged, with a zero of order two in $w$ since $1+\alpha^6$ is a unit.

For clarity, fix the coefficients of any induction step $j\le m$ and compare the equation below that order. Up to order $e-1$ the proof of Section 4 gives $C=\widehat C$ and $r_i=0$ to the available precision. For $j>e$ we consequently have $C-\widehat C=0\bmod\pi^e$. Below order $m$ the difference of their cubes is then a multiple of $w^4$ since $2e>m$. The mixed term is
$$
 \frac57\left(Y V^3 X+st C(X^3+V^3 Y)+(st C)^2 Y X\right).
$$
It too vanishes modulo $w^4$ below order $m$, since modulo $\pi^r$ one can use $C=\widehat C$, $V,X$ divisible by $w$, and $\widehat C$ divisible by $w^2$. It follows by independence that the three $r_i$ vanish modulo $\pi^j$.

At order $j<m$ the same argument as in Section 4 gives a common value of $S/v$ at the three points and permits absorbing $S$ into $c,a,b$. For $j<5r$ all three residual coefficients in (2) already vanish through order $j$ with $c=\eta,a=b=0$, by the orders of $V(q)^5,q^5$. In this case $S/v$ vanishes modulo $w^4$ at all three points, so $S$ reduces to zero by degree. This proves the maintained valuation bound and completes the induction through $j=m-1$.

At order $m$ all available terms modulo $w^4$ other than the mixed term lie in (3), including the new $S/v$. For the mixed term the two summands containing $C$ still vanish to order at least four in $w$ at this precision. In the first summand the coefficient of $w^3$ at order $r$ before multiplication by $5/7$ is the reduction of
$$
 \eta\alpha^2\frac{3V(q)+\alpha q}{\pi^r}
 \equiv \eta\alpha^2(3-\alpha^6)\frac{V(q)}{\pi^r}\pmod\pi.
$$
Terms of smaller $w$-degree require at least two displaced factors and hence have larger valuation. At a point attaining $r$ the displayed coefficient is nonzero because $\alpha^6=2$. A pure cubic modulo $w^4$ is independent of (3), as $V-\alpha X$ has order two. This contradiction excludes the departure and finishes the ramified case.

## 7. The additional pairs of Gram ranks two and three

Return to the remaining new data in Section 1 and require that the four rows have no common zero. At both ranks the even coefficient span is nondegenerate of the specified rank in $c^\perp$. For rank two this follows because a three-dimensional span there would give rank three. Compute a matrix of cubics $K_0$ with $K_0^{[5]t}K_0=G$ by splitting off lines of nonzero norm. A common zero of its rows and $Z$ is a base point of the four sections in every orientation. This eliminates eight of the fourteen new rank-two pairs and four of the 344 new rank-three pairs. The replay checks also the point at infinity. In each of the twelve cases $B$ vanishes there too.

For the six remaining rank-two pairs the marked vectors are independent. The odd derivative has rank ten, enlarged to twelve by adjoining the four fifth powers. The [necessary projected equation](cyclic-quartic-low.md#2-a-necessary-equation-valid-along-the-whole-special-component) therefore applies without change. Of 4,068 marked frames tested with 36 phase choices each, none passes it.

For the 340 remaining rank-three pairs use the [full-rank calculation](cyclic-quartic-full.md), including the second divided test. Group by interchanging the parameters, negating one parameter, and conjugating the coefficients over five. The first two use the same changes of the rows as before. Conjugation preserves every test because the fixed equations and the chosen parameter values at the marks are defined over the prime field. Restore the normalization of $B$ by scaling the rows, and of $Z$ by scaling the odd generator. Explicitly if $B$ is multiplied by the square $u$, then $Z$ is multiplied by $u$ times a cube root of unity. The Gram decomposition subsequently ranges over all isometries, so a different matrix of cubics does not change the test.

The 60 representatives all have even rank 19 and odd rank 11. In one case the two nonzero marked vectors are proportional. If $K_-=\rho K_+$ the image of the second is $\rho$ times the first. The enumerator tests that image with the actual value of $Z_-$ and uses it in the derivative. This also handles the older cases with $\rho=\pm1$.

| Mark derivative rank | Marked frames | First odd cancellations |
|---|---:|---:|
| 0 | 0 | 0 |
| 1 | 2,166 | 0 |
| 2 | 111,906 | 12 |
| 3 | 24,960 | 0 |
| 4 | 173,280 | 0 |
| Total | 312,312 | 12 |

There are 11,243,232 phase tests. All twelve hits require a nonzero Picard change and fail the full marked test through 25 over the unramified ring. For each the second odd matrix has rank four and its augmentation has rank five. The [injectivity argument](cyclic-quartic-full.md#4-the-second-divided-test-and-ramification) excludes lifts also over every ramified extension.

Together with the [prime-field bounds](cyclic-quartic-low.md), this leaves only Gram rank one for a moving family under the stated smoothness, field, bundle and nonvanishing assumptions. At rank one, if the even span had dimension one, the common zeros of $k$ and $z$ would be base points. Thus it must be a plane with one-dimensional radical. A three-dimensional span would exhaust $c^\perp$. The remaining question in this chart is about the orientations of this radical plane and the free row.

## Scope and replay

Run from the repository root with Python, NumPy, SymPy and a C++17 compiler.

~~~sh
export OPENBLAS_NUM_THREADS=1
python research/cyclic-triple-residual/cyclic_quartic_field.py
~~~

The rank-one tests treat the indicated orientations. Other rank-one orientations remain open. No conclusion is drawn for other initial bundles, singular reductions, $c=0$ or general fields of definition. The local arguments are mathematical proofs subject to review. They have not been formalized in Lean.

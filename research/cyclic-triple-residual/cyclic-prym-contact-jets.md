# Finding a support by interpolation on moving arcs

**Criterion for review over $\mathbb C$.** One can search for a protected certificate by choosing families of truncated arcs on the fixed fourfold. A single strict rank inequality (2) suffices. The same test is necessary for some choice of the data. The entries use only evaluations, first derivatives and coefficients in a single power series variable. There is no requirement to start with an equation for the support or to check that the equation found is reduced. The test works with arbitrary ramification.

There is a positive calculation on a comparison family with five mixed terms from the [protected member](../../data/cyclic-triple-residual/instance.rec). Two weighted arc families detect three independent supported directions missed by the ordinary orders at the same points. We give rational primitives and prove the rank statement for **every** power of the support. The comparison changes the sextic. The protected certificate remains open.

The argument builds on [adjoint interpolation](cyclic-prym-adjoint.md) and [detection on one divisor](cyclic-prym-single.md). This note and the [replay](cyclic_prym_contact_jets.py) were prepared with OpenAI Codex assistance.

## One rank inequality

Use a smooth sextic $X=(F=0)$ in $\mathbb P^5$ and write $S_j$ for the homogeneous polynomials of degree $j$. For $A\in S_6$ write $\gamma_A$ for the $(3,1)$ class of its double pole. Fix a positive integer $d$.

Choose a finite list of arcs, separately allowing different fields and lengths. For one entry use a finitely generated extension $K/\mathbb C$ of transcendence degree three with separating parameters $s_1,s_2,s_3$. In a standard affine chart of $X$ choose
$$
         z(t)\in X(K[t]/t^{m+1}),\qquad m\ge 1 .
$$
The Zariski closure of the center $z(0)$ must have dimension at most two. Take an affine coordinate $z_i$ with $F_i(z(0))\ne0$, using the dehomogenized equation. Let $b$ be the four other affine coordinates. Compute
$$
 a=\operatorname{ord}_t\det\left(
           b_t,\ b_{s_1},\ b_{s_2},\ b_{s_3}\right),\qquad
                         a<m,\qquad n=m-a .                          \tag{1}
$$
Only the determinant modulo $t^m$ is required. Smoothness and the choice of $z_i$ allow lifting the jet to $K[[t]]$, for example by continuing $b$ arbitrarily and solving for $z_i$. Here $a$ is also the order of the pullback of a local nonvanishing volume form, so the choice of étale coordinates does not matter. The center condition implies $a\ge1$.

Stack the following linear maps on $S_d$ using ordinary dehomogenization on each chart,
$$
 \begin{aligned}
 H(D)&= D(z(t))\bmod t^m,\\
 C(B)&= B(z(t))\bmod t^n,\\
 T_A(D)&= (A\,D_i/F_i)(z(t))\bmod t^n.
 \end{aligned}
$$
Take ranks over **the constants**, not over the fields of the arcs. Only finite spans of the coefficients in the fields are needed. For example one can take coordinates in an algebraic extension of a rational field, clear denominators and compare coefficients.

On the protected sextic take $A=u^3x^3$. A certificate exists if and only if for some such test
$$
 \boxed{\qquad
    \operatorname{rank}\begin{pmatrix}H&0\\T_A&C\end{pmatrix}
                      >\operatorname{rank}H+\operatorname{rank}C .
 \qquad}                                                             \tag{2}
$$
Equivalently, find $D$ of high contact on every arc for which the smaller simultaneous interpolation problem $C(B)=T_A(D)$ has no solution. This follows by restricting the bottom block to the kernel of the top one. A multiple of $F$ cannot give failure since $D=FQ$ allows $B=AQ$.

For a general smooth sextic a success implies nonzero pullback of $\gamma_A$ to a resolution of at least one component of $D|_X$. Conversely, for a reduced divisor $D|_X$ and nonzero pullback, there are arcs giving failure with this $D$. On the protected member even one nonzero pullback suffices by [the full image theorem](cyclic-prym-single.md#the-projected-rank). Necessity there follows by taking the equation of a supporting prime divisor as in [the same note](cyclic-prym-single.md#one-irreducible-component). Thus (2) also tests existence in the [full wave problem](cyclic-prym-wave.md#the-moving-term), including the seven third-order adjoints and moving terms.

## Why the shorter order is enough

First suppose $D|_X$ is reduced and the pullbacks all vanish. The [adjoint test](cyclic-prym-adjoint.md#1-the-section-on-the-adjoint-scheme) gives a homogeneous $B$ of degree $d$ such that locally on $X$
$$
                      h=A D_i/F_i-B
$$
lies in the adjoint ideal. For a local nonvanishing four-form $\omega$, this means $h\omega/D$ on an embedded resolution has at most simple poles on the smooth disjoint strict transforms and no others. Line bundles here are trivialized on the chosen affine chart.

Lift the completed arc to the resolution. Its generic point is dominant on $X$, since the four differentials have nonzero determinant in (1). More explicitly, an algebraic dependence of the four coordinates over $\mathbb C$ would force the determinant to vanish by separability. Properness gives the lift. The pullback of $h\omega/D$ is regular in $t$ in the frame $dt\wedge ds_1\wedge ds_2\wedge ds_3$. In fact if the lifted center lies on a strict transform with equation $r=0$, write the possible pole as $dr/r$ wedged with a regular three-form. The coefficient of $dt/t$ restricts up to the factor $\operatorname{ord}_t r$ to that three-form at the lifted center. The latter center cannot dominate this strict transform, since then the original center would dominate a divisor. Its dimension is at most two, so this coefficient vanishes. This uses just the coefficient derivations of $K((t))$ and the ordinary $t$ derivative.

It follows that
$$
              \operatorname{ord}_t h(z(t))\ \ge\
                          \operatorname{ord}_t D(z(t))-a              \tag{3}
$$
for the same $B$ on every arc. This proves the required interpolation. A change of local unit normal has no effect at this precision, since the difference applied to $D$ is a tangent derivative. Equivalently, contract a tangent field into $\omega$ and use $dD$ wedged with this regular three-form to obtain the same bound. In this last argument the pullback of $dD$ can lose one order in its $dt$ term, and the coefficient of the three-form without $dt$ vanishes at the center by the dimension condition.

Now allow an arbitrary nonzero $D|_X$. Factor
$$
                     D=FQ+c\prod_j D_j^{e_j}
$$
using homogeneous lifts of the prime divisors, possible by Lefschetz for the Picard group and the restriction sequence. The scalar $c$ is nonzero. If every component has zero pullback, take interpolants $B_j$ for the individual factors and use
$$
                    B=AQ+c\sum_j e_j B_j D_j^{e_j-1}
                                      \prod_{k\ne j}D_k^{e_k}.
$$
On $X$ the product rule and (3) give (3) again with this $B$. This explains why repeated components are harmless for sufficiency.

Conversely take reduced $D|_X$ and an embedded log resolution with disjoint smooth strict transforms. For each exceptional prime with order $m$ on $D|_X$ greater than its discrepancy $a$, take the expansion at its generic point in a uniformizer $t$. Use the residue field of the prime for $K$ and lift its three separating coordinates. One obtains the expansion by completing the discrete valuation ring, lifting the remaining finite separable field by the simple-root rule. The Jacobian determinant in (1) has order $a$ by the relative canonical divisor formula. These exceptional centers have codimension at least two. Conditions $C(B)=T_A(D)$ for this finite list are precisely the adjoint inequalities. Indeed the strict transforms impose no further conditions, and changing normals in the neighborhoods does not affect these inequalities. A solution would imply vanishing of all the pullbacks, proving the converse.

### Choosing the arcs before the support

After $t\mapsto t^e$ use length parameter $em$. The order in (1) becomes $e(a+1)-1$, so the short modulus exponent becomes $e(n-1)+1$. On series in $t^e$ these tests are exactly the old ones. One can therefore use a common $m$.

At a smooth center of codimension $c\ge2$ a simple choice uses local parameters of the center and the substitutions
$$
     z_1=t^{w_1},\qquad z_j=t^{w_j}s_{j-1}\quad(2\le j\le c)
$$
in regular normal coordinates, with positive integral weights. The tangent coordinates supply the other $4-c$ parameters. Here $a=\sum w_j-1$. With all weights one the two orders are $m$ and $m-c+1$.

In particular for two smooth integral centers with homogeneous ideals $I,J$ in the ambient projective space, consider a polynomial identity
$$
            FL=D+E,\qquad D\in I^m,\qquad E\in J^r .
$$
Use $m,r$ at least the respective codimensions $c,b$ on $X$. Let $I'_l,J'_l$ be the ideals of homogeneous forms vanishing to order at least $l$ on $X$ at the generic points of those centers. A sufficient condition for (2) is
$$
                    AL\notin I'_{m-c+1}+J'_{r-b+1}.                  \tag{4}
$$
Indeed at the first center $D_i$ vanishes to order at least $m-1$, and at the second $D_i-F_iL$ on $X$ vanishes to order at least $r-1$. These orders suffice. One must use the indicated generic orders, including saturation when computing with ideals. This gives an initial linear search for $L$ using only $F$ and two ideals.

For example take $F=G(U)+H(W)$ with smooth plane sextics in complementary triples, use the two coordinate plane curves and $m=r=6,\ L=1,\ D=G$. In the coordinate ring on $X$ the order-four ideals are $(U)^4,(W)^4$. Indeed the associated graded rings for their first powers are polynomial rings over the coordinate rings of the opposite curves, by the initial forms $H,G$. Thus these powers already give the generic orders. The test keeps all 100 independent bidegree $(3,3)$ monomials since $F$ lies in the sum of the two ambient powers. The next example uses a different mechanism.

## Two weighted jets and three supported directions

For this comparison **only**, change the equation to
$$
 \begin{aligned}
 P&=(u^2-x^2)^3+v^6+T^6+w^6+yH,\\
 H&=y^5+u^5+u^4v+k(uwT^3+vxT^3+u^3vx+u^2w^2x+uvy^2w).
 \end{aligned}                                                       \tag{5}
$$
This keeps five original mixed terms at $k=5/7$. It drops $ku^3T^3$, replaces $u^6+x^6$ by the binary cube and adds $y(u^5+u^4v)$. It retains the rotation of $T$. The computations work at every smooth member of (5).

Smoothness at $5/7$ follows by reduction at five. At a putative singularity $T=w=0$. For $u=0$ all coordinates vanish. Set $u=1$ and obtain
$$
 x(1-x^2)^2=0,\quad y=-v^5,\quad
             (1-x^2)^2-yv=0,\quad y^5+1+v=0.
$$
For $x=\pm1$ this forces $v=y=0$, impossible. For $x=0$ we have $v^6=-1$ and the last left side becomes $1$.

Put $E=x\partial_u+u\partial_x$. For each $\ell=v,T,w$ take $A_\ell=\ell E(H)$. The three rational fields $N_\ell=\ell E/y$ satisfy
$$
    N_\ell(P)=A_\ell,\qquad
    \operatorname{div}N_\ell=0,\qquad
    \operatorname{div}(-N_\ell/P)=A_\ell/P^2 .
$$
Hence the three labels have primitives with an extra pole just on $y=0$. Equivalently their polynomial fields $\ell E$ satisfy the two normalized equations with denominator $y$.

Here is a test showing **independence** of their restrictions. Let $D=y^j$ for any $j\ge1$ and consider the two points
$$
                 (u,v,T,x,y,w)=(1,0,0,\epsilon,0,0),\qquad
                              \epsilon=\pm1 .
$$
Ordinary order at either point gives $m=3j$, discrepancy three. Every normal variation $A D_y/P_y$ already has order at least $3j-3$ there, so ordinary orders at these two points see nothing. Instead, use independent $s,b,c$ and put
$$
              u=1,\quad v=ts,\quad T=tb,\quad w=t,\quad
                  x=\epsilon+t^2c,\qquad P=0 .
$$
Solve for $y$ with zero constant term. We have $P_y(0)=1$ and
$$
     y=-t^6(s^6+b^6+1-8\epsilon c^3)+O(t^7),\qquad
               a=4,\quad m=6j,\quad n=6j-4 .
$$
In particular the short test for $j=1$ sees both the constant and the first coefficient. Since $E(H)$ at these points is $5\epsilon$, an interpolating linear form for $A_\ell$ would need opposite coefficients of $\ell$ at the two points. This works for every nonzero linear combination of $v,T,w$ as well. Each point separately allows interpolation.

For arbitrary $j$, reduce $B\in S_j$ modulo $P$ to degree at most five in $w$ by monic division. Write it uniquely in this remainder space as
$$
                    B=\sum_{i=0}^j y^i Q_{j-i}(u,v,T,x,w).
$$
Expand the coefficients on $u=1$ in $v,T,x-\epsilon,w$ with weights $1,1,2,1$. The lowest order of $B$ is the smallest weight among these terms with $6i$ added. In fact in the initial substitution for $y$ the degree-six polynomial in $w$ is monic up to sign. The term with highest $i$ at a given weight has a leading $w$ power that cannot cancel, as every coefficient has degree at most five in $w$. Setting the initial $w$ to one preserves nonvanishing by weighted homogeneity.

The normal variation $j y^{j-1}A/P_y$ has order at least $6(j-1)$. For $i\le j-2$ every weight above is bounded by $6i+2(j-i)<6(j-1)$. Thus any interpolating $B$ must be divisible by $y^{j-1}$ in the remainder space. Cancellation of that factor gives just the first-power test, up to dividing by $j$. The three variations are independent for every $j$. They span the jet obstruction for this $D$ as $A$ ranges over all sextics. Only the two constant and six linear coefficients of $A/P_y$ matter. The two constants can be prescribed by $u,x$, and common linear coefficients by $v,T,w$.

The original polynomial $A=u^3x^3$ is detected on this comparison family too. Indeed
$$
                 A/P_y=\epsilon-(\epsilon+k)s t+O(t^2).
$$
Its variation modulo interpolation equals $-1/5$ times that for $A_v$. This last computation concerns a pullback on (5). The implication from nonzero pullback to a certificate for the given numerator uses the arithmetic of the **original** fourfold and is not asserted on (5).

## Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_contact_jets.py
~~~

Use Python 3.10 or later with SymPy and python-flint. The program checks the three polynomial identities for the normalized fields, the Jacobian and first coefficients, and solves the jets through the required order at 32 parameter triples per sign using seed 406. The ranks below agree at 1009 and 1013.

| $j$ | $H$ | $C$ | $C$ with the three variations | Also with $A$ |
| --- | --- | --- | --- | --- |
| 1 | 5 | 5 | 8 | 8 |
| 2 | 20 | 20 | 23 | 23 |
| 4 | 125 | 125 | 128 | 128 |

These numerical ranks give lower bounds over the rationals since the solved jets use unit linear coefficient and $7$ is invertible. The common kernel vector $y^j$ gives the upper bounds on the first two ranks, and the linear coefficient comparison gives the last two. The proof for all powers and the geometric criterion are for review.

For a construction on the actual fourfold one can vary the centers and the higher jet coefficients together. A natural target is a configuration where the single-center interpolations exist and their differences are detected simultaneously, as in (5). One can also use a family of tests on the [enlarged coefficient space](cyclic-prym-cubic-locus.md), proving the rank gap at a general member before propagation and specialization.

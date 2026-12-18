# A surface that moves and a normal direction that cannot

**Construction for review over $\mathbb C$.** In the [surface test](cyclic-prym-surface.md) there was a difficulty with using surfaces which deform to first order along the prescribed sextic variation. The pairing on the surface is then always zero.

Here we can use such surfaces. We look for a normal line which **cannot move with the surface**. This has a second meaning. In the proposed threefold, take twice the surface, the ribbon with square-zero ideal given by its conormal line. On this ribbon the pairing can be nonzero, and is calculated by the obstruction for the normal line. No actual threefold needs to be supplied.

* On a split model a smooth surface can stay fixed over the variation. The normal line test, including the extension conditions, succeeds. The first restriction of the 100-dimensional space of pairings has rank 99 and the next restriction has rank 100. The one direction recovered is precisely the one used in the construction.
* On the [protected sextic](../../data/cyclic-triple-residual/instance.rec) we exhibit a pencil for which the normal line cannot move over $u^3x^3$, even allowing **every** first-order motion of the surface. Extending to order two inside the fixed sextic is a separate requirement. This fails here. We explain why a complete intersection is useful for this calculation but should be replaced in the search for an actual threefold.

The general construction, if successful with the protected numerator, suffices for the [full wave problem](cyclic-prym-wave.md#the-moving-term) including all seven third-order operators and the moving terms, by [geometric support](cyclic-prym-single.md). The protected problem remains open. [Replay](cyclic_prym_ribbon.py). Prepared with OpenAI Codex assistance.

## The test

Use a smooth sextic fourfold $X=(F=0)$ and a sextic $A$. Let $M=X\times P$ with $P$ any smooth projective variety, possibly a point. Write $M_\epsilon$ for the analogous family with $F=\epsilon A$ and $\epsilon^2=0$. Take a smooth connected projective surface $W\subset M$ and a line subbundle in the normal bundle
$$
                    0\to B\to N\to Q\to0 .
$$
Write $U\subset T_M|_W$ for the preimage of $B$. Then $\det U^\vee=K_W-B$, using additive notation for line bundles. Contraction into the pullback of the residue volume of $X$ gives
$$
                 \rho:Q\to K_W-B.
$$
Indeed $U$ is rank three so contraction by a vector in $U$ evaluates to zero on $\bigwedge^3 U$.

First require that $W$ have an embedded first-order deformation $W_\epsilon\subset M_\epsilon$. Fix one. Its relative normal bundle deforms $N$. Compute the ordinary obstruction to lifting $B$ as a line subbundle,
$$
 z_A\in H^1(W,Q\otimes B^{-1}).
$$
For example, use the differences of local lifts, taken as maps from $B$ into $Q$ after division by $\epsilon$. If $A$ restricts to zero on $W$ one can keep $W$ fixed. Then $z_A$ up to sign is the boundary of $dA|_B$ in
$$
  0\to Q\to N_{W/(\mathbb P^5\times P)}/B
                          \xrightarrow{dF}\mathcal O_W(6)\to0
$$
after tensoring by $B^{-1}$. Indeed a lifted normal vector must satisfy $dF=\epsilon\,dA$. The line on the right is pulled back from the first factor.

Here are sufficient conditions.

1. $B$ has positive intersection with some ample class.
2. $H^1(W,Q\otimes B^{-m})=0$ for $m\ge2$.
3. $H^0(W,K_W-B)=0$ and
   $$
                    \boxed{\quad\rho_* z_A\ne0
                                  \ \text{in } H^1(W,K_W-2B).\quad}       \tag{1}
   $$

The conclusion is nonzero pullback of the $(3,1)$ class $\gamma_A$ on a smooth proper threefold mapping to $X$. There is a more flexible test if the space of sections in condition 3 is nonzero.

## Why this is the next pairing

Let $I$ be the ideal of $W$ in $M$. Choose local smooth threefolds through $W$ with tangent bundle $U$ along $W$. They agree modulo $I^2$ and define the same ribbon $R$, whose ideal of $W$ in it is $B^{-1}$. Suppose their equations have been matched modulo $I^3$. This requires the vanishing of one obstruction in $H^1(Q\otimes B^{-2})$ by the [formal lifting argument](cyclic-prym-surface.md#why-this-suffices). Their canonical bundles restricted to $R$ then agree since the conormal differentials agree there. Write $\mathcal K$ for the resulting line bundle, with sequence
$$
       0\to K_W-2B\to\mathcal K\to K_W-B\to0,\qquad
       \partial:H^0(K_W-B)\to H^1(K_W-2B).
$$
Then the restriction of the class, evaluating three-forms on the matched tangent spaces on $R$, is
$$
                \boxed{\quad \pm[\rho_* z_A]\quad
                  \text{in }H^1(K_W-2B)/\operatorname{im}\partial
                                \ \hookrightarrow H^1(R,\mathcal K).\quad} \tag{2}
$$

To check this, locally trivialize the first-order deformation of the smooth pair $(M,W)$ compatibly with $W_\epsilon$. Such identifications exist locally by lifting regular coordinates of the pair. Their differences give vector fields $v_{ij}$ on $M$ tangent to $W$. They represent the Kodaira–Spencer cocycle for $A$ up to sign. Contracting with the pulled-back volume gives the class to restrict. In the trivializations use the constant lifts of $B$. On overlaps the change in the normal line is the action of $v_{ij}$ on normal vectors in $B$, modulo $B$. Equivalently this uses the normal components of the bracket with a local extension of a section of $B$.

In coordinates on one of the chosen threefold charts use $x_1,x_2$ on $W$, a parameter $t$ in the threefold vanishing on $W$ and transverse equations $y_1,\ldots,y_r$ of the threefold. On $R$ the threefold tangent components of $v_{ij}$ contribute nothing. The remaining coefficients are
$$
             v_{ij}(y_k)\equiv t\,\partial_t v_{ij}(y_k)|_W
                                 \pmod{(y_1,\ldots,y_r,t^2)}
$$
for each transverse coordinate $y_k$. These derivatives are exactly the bracket coefficients up to sign. Contraction with the volume therefore gives the image from $K_W-2B$ in (2). This proves the formula, including independence in the quotient of the choice of $W_\epsilon$.

One can thus replace condition 3 by nonvanishing in (2) for a chosen match modulo $I^3$. Also condition 2 may be replaced by matching the local threefolds through any initial orders and vanishing of the indicated groups for the remaining orders. Continuing formally, the [dimension and normalization argument](cyclic-prym-surface.md#why-this-suffices) applies by condition 1. It gives an algebraic threefold with a smooth branch containing $W$ and realizing the formal data, followed by a projective resolution preserving the branch. The canonical restriction on $R$ is now the restriction of an actual pullback. Nonvanishing gives the conclusion. As before, for ample $B$ only finitely many cohomology vanishings need be checked, by duality and Serre vanishing.

### One more way to use (2)

For $M=X$, $\rho$ is an isomorphism and $Q=K_W-B$. Suppose $H^0(N)\to H^0(Q)$ is onto. Then (2) is nonzero exactly when **no** choice of $W_\epsilon$ admits a lift of $B$, once the order-two match exists.

Indeed change the deformation by a normal section $\nu$. Extend $\nu$ locally to vector fields. The changes of the cocycle $v_{ij}$ are differences of these fields up to sign. On $R$ their contractions are local lifts in $\mathcal K$ of $\rho(\nu\bmod B)$. Thus $\rho_*z_A$ changes by $\pm\partial(\rho(\nu\bmod B))$, and every value of the boundary is obtained. The set of embedded deformations, assumed nonempty, is a torsor for $H^0(N)$ by the same local difference argument. This proves the assertion.

## A split example where the surface alone misses the class

On the Fermat sextic take the [standard join](cyclic-prym-curve-test.md#positive-example-on-the-fermat-fourfold)
$$
 Y=\mathbb P_D(\mathcal O(-1,0)\oplus\mathcal O(0,-1))
             \ \subset\ X\times D,\qquad D=C_1\times C_2
$$
with $C_1,C_2$ the smooth plane sextics in the two triples $(u,v,T),(x,y,w)$. Use the lines convention, write $H$ for the pulled-back hyperplane on $Y$ and use $l_1,l_2$ for the two coefficients in a ruling. Put
$$
             L=2H+(2,2),\qquad
       A=R_{4,2}+u^3x^3+R_{2,4}
$$
with the outer terms general of the indicated bidegrees. Pullback of $A$ has the factor $l_1^2l_2^2$. Use as $W$ the surface cut by the remaining section
$$
              l_1^2 R_{4,2}+l_1l_2 u^3x^3+l_2^2R_{2,4}
                    \ \in H^0(Y,L),                                     \tag{3}
$$
where the forms on the right are evaluated on the base. This is smooth by Bertini since the outer summands alone are base point free, and connected by ampleness of $L$ from the product embedding. The open from Bertini on the linear span meets the chart with the middle coefficient normalized to one. Take $B=L|_W$, $Q=Q_0|_W$ with $Q_0=N_{Y/(X\times D)}$. Keep $W$ fixed over $F=\epsilon A$.

The [two-chart trace](cyclic-prym-curve-test.md#positive-example-on-the-fermat-fourfold) on $Y$ gives the product with numerator $u^3x^3$ in
$$
                     H^1(Y,K_Y)=H^0(D,K_D).
$$
Indeed on the fiber chart with parameter $l_2/l_1$, replacing the second degree 3 by $j$ changes the Laurent term from exponent $-1$ to $j-4$. Only $j=3$ contributes. Equivalently the block scalar of order six acts trivially on the base and kills the outer contributions by character projection. This product is nonzero by adjunction on the two plane curves.

For $n\ge0$, cohomology of $nH+(a,b)$ on $Y$ is the sum of the cohomologies of $(a+i,b+n-i)$ on $D$ for $0\le i\le n$. In particular the dimensions of $H^2$ for $\mathcal O_Y,L,2L$ are $100,1,0$. For $L$ only the middle summand contributes. Multiplication by (3) induces a surjection $H^2(\mathcal O_Y)\to H^2(L)$. More explicitly its dual sends a generator of $H^2(L)^\vee$ to that product. Thus restriction on $H^1(K_Y)$ to $W$ kills precisely this line and restriction to $2W$ is injective, by the two restriction sequences and duality. Also $H^0(K_Y|_W)=0$ since $H^0(K_Y)=0$ and $H^1(K_Y-L)\to H^1(K_Y)$ is injective. This verifies (1) using (2).

For completeness condition 2 holds here as well. The [normal bundle computation](cyclic-prym-surface.md#a-surface-on-which-the-test-succeeds) gives $Q_0^\vee\otimes K_Y\otimes L^n$ with graded lines
$$
                (2n+2)H+(2n-1,2n-1),\qquad
                (2n-3)H+(2n+3,2n+3)+4H_i\quad(i=1,2),
$$
where $H_i$ are the two base hyperplanes. For $n\ge2$ all relative degrees are nonnegative and $H^2$ is zero, since in every base summand at least one degree exceeds three. For $n\ge3$ both degrees exceed three and $H^1$ vanishes too. Restrict at $n=m+1$ and use adjunction and duality on $W$ to obtain condition 2. In particular this example passes all the tests that would be used without the threefold in hand.

## Computing both obstructions on the protected sextic

Here $P$ is a point. For a smooth complete intersection $W=(p=q=0)$ in $X$ with equal degrees $n$, the choice of $B$ amounts to a map
$$
 \varphi:W\to\mathbb P^1,\qquad J=\varphi^*\mathcal O(1),\qquad
 B=nH-J,\qquad Q=nH+J,\qquad Q-B=2J .
$$
Here $H$ denotes the hyperplane bundle on $W$. Use $(dp,dq)$ as normal coordinates. If $W_\epsilon$ is lifted by moving the equations, its normal bundle in the moving fourfold still has this two-coordinate description. Thus $z_A$ is just the obstruction to moving $\varphi$, given by the differences of local lifts of the map. The obstruction to matching to order two **inside $X$** has a closely related calculation. Extend $\varphi=[\alpha : \beta]$ in local charts and take the local threefold equations $\alpha q-\beta p$. To order two their differences modulo the first equation are obtained by taking the differences of the extended maps on the first neighborhood in the direction $B$. Indeed substitute $(p,q)=t(\alpha,\beta)$ to first order. The difference of the two equations, after matching first terms, has coefficient at $t^2$ given up to sign by the derivative of the two-row determinant. This gives the class in $H^1(2J-B)$, with changes of the second coefficient contributing coboundaries.

### A pencil with a nonzero protected variation

Use the [obstructed line](special-line-obstruction.md)
$$
 (u,v,T,x,y,w)=(s,ct,-s,t,0,es),\qquad c^6=-1,\quad e^6=-9/7.
$$
Let $F$ be normalized with diagonal coefficients one. Set
$$
 U=v-cx,\quad V=T+u,\quad a=y,\quad b=w-eu,\qquad
                 F=Up+Vq+aC+bD                                           \tag{4}
$$
where the last decomposition is by quintics. Choose them so that
$$
 W=V_X(p,q),\qquad L=V_{\mathbb P^5}(a,b,p,q)
$$
are smooth complete intersections and $C,D$ have no common zero on $L$.

Here are existence details. First work in the three-space $a=b=0$. The surface $F=0$ there is smooth since its binary part $7T^6+5u^3 T^3-2u^6$ up to scale is squarefree. The restrictions on the line of $p,q$ are $6c^5 t^5,-27s^5/7$, so $L$ misses the line. Off the line on this smooth surface the pair $(p,q)$ is locally a multiple of $(V,-U)$. Vary that multiple by arbitrary quartics. This system has no base points there and gives a smooth curve by Bertini. The two equations in the three-space then cut it transversely by (4). Next change $p,q$ by arbitrary multiples of $a,b$ of the right degrees. Adjust $C,D$ by the corresponding multiples of $U,V$. These changes give independent base point free systems for $C,D$ on $L$, since $U,V$ have no common zero there. They also give smooth $W$ outside $L$ by Bertini on $X$ outside $a=b=0$. Along $L$ smoothness follows from independence of $da,db,dp,dq$ and (4) with $(C,D)$ nonzero. The smooth complete intersections are connected.

Use the pencil
$$
              [a:b]=[D:-C],\qquad J=H-L,\qquad B=4H+L .
$$
Indeed the first pair cuts out $L$ on $W$, with the second pair giving a frame for the ratio there by (4). Write $(a,b)=r(\alpha,\beta)$ and $(D,-C)=h(\alpha,\beta)$ for generating sections $\alpha,\beta$ of $J$. Thus $r$ cuts out $L$ and $h$ is a section of $5H-J$ nonvanishing on $L$. In particular
$$
                  L|_L=-4H|_L,\qquad K_L=6H|_L
$$
also by adjunction. We have $H^1(B)=0$, since the boundary from $H^1(\mathcal O_L)$ in $0\to\mathcal O_W(4)\to B\to\mathcal O_L\to0$ is dual to the surjective restriction in degree six, and $H^1(\mathcal O_W(4))=0$. These are the ordinary complete intersection vanishings. Thus $H^0(N)\to H^0(Q)$ is onto.

Write $S$ for the polynomial ring in the six coordinates. For the first-order motion $F=\epsilon A,\ p=\epsilon P_1,\ q=\epsilon P_2$, use the two pairs defining the pencil on their respective opens as local lifts. Their determinant is $-ac-bD$ and the obstruction is represented up to sign by
$$
           \frac{A-UP_1-VP_2}{rh}\quad\text{in }H^1(2J).
$$
This holds in local frames by taking the determinant of lifts with the same reduction. All choices of the motion are covered by varying $P_1,P_2$ through quintics since $N=\mathcal O_W(5)^2$ and quintics restrict surjectively.

More precisely,
$$
              H^1(2J)=\big[S/(a,b,p,q,C,D)\big]_6 .                    \tag{5}
$$
Use the boundary from $(2J+L)|_L=6H|_L$ to $H^1(2J)$. It is onto by $H^1(2H-L)=0$, using surjectivity in degree two on $L$. On $L$, trivializing $5H-J$ by $h$ identifies the numerator of the cocycle with the section used in the boundary. The sections of $2H-L$ come from quadrics vanishing on $L$, hence linear multiples of $a,b$ divided by $r$. On restriction these give exactly the linear multiples of $D,-C$ after the trivialization. This proves (5).

Consequently the class for $A$ modulo every motion is just its image in
$$
            \big[S/(U,V,a,b,p,q,C,D)\big]_6
                =\big[\mathbb C[s,t]/(t^5,s^5,s^4t)\big]_6 .          \tag{6}
$$
Indeed restriction to the line in (4) gives the four coefficients as the derivatives in $v,T,y,w$. Besides $p,q$ we get
$$
                  C=\tfrac57(e^2s^4t-e s^5),\qquad D=6 e^5s^5 .
$$
Thus $u^3x^3$ maps to $s^3t^3\ne0$. In this way the line calculation supplies an obstruction on an entire smooth surface with a pencil, already modulo the free motions of both cutting equations.

### The second-order match

For the other calculation substitute $A=0$ and $(P_1,P_2)=(\alpha,\beta)$ in the local determinant calculation, with the line twists understood. The result up to sign is the boundary in $H^1(2J-B)$ from
$$
            (2J-B+L)|_L=6H|_L,\qquad
                           (DU-CV)|_L .                               \tag{7}
$$
Indeed the cocycle is $(\alpha U+\beta V)/(rh)$, whose numerator after removing the pole $1/r$ gives $(DU-CV)/h^2$ along $L$. The boundary is injective since $2J-B+L=-2H-2L$ has no sections. And $DU-CV$ is nonzero on $L$ as a section. Otherwise the two maps $[U:V]$ and $[C:D]$ on the curve coincide, impossible since the pullbacks of $\mathcal O(1)$ have different degrees. Thus (6) survives every motion but the order-two match fails.

### Why to change the surface

More generally a nonconstant pencil in this equal-degree complete intersection setup cannot give a formal threefold through all orders. A formal smooth branch would define a Cartier divisor in the formal completion of $X$ along $W$ and its line bundle would restrict to $Q=nH+J$ on $W$. Take a smooth threefold $Z$ in the pencil generated by $p,q$ on $X$, by Bertini and the independent conormals along $W$. Restrict the **line bundle** to the formal completion of $Z$ along the ample divisor $W$. The restriction of such a formal line bundle to $W$ must be a multiple of $H$, as we detail below. Thus $J$ is a multiple of $H$ on $W$. But $J^2=0$ and $J.H>0$ for a nonconstant map to the line. This proves the claim.

Here is a direct argument for this use of formal Lefschetz. Let $\mathcal L$ be a formal line bundle along $W$ in $Z$, with restriction $L_0$. For large $d$ the space of sections of $L_0(d)$ which lift formally has codimension bounded independently of $d$. Indeed the obstruction spaces at steps $j\ge1$ are
$$
                     H^1(W,L_0(d-jn)).
$$
The sum of their dimensions is bounded by duality and Serre vanishing at the two ends. To see the bound using actual lifts, pass at each step to the kernel of the obstruction on the space of sections already lifted, then choose a linear lifting on that kernel. Only finitely many steps have nonzero obstruction space. In particular the liftable system has no fixed curve for large $d$. Any integral curve on $W$ imposes at least $d-d_0+1$ conditions by multiplying a section of a fixed globally generated $L_0(d_0)$ nonzero there by binary forms in two linear coordinates with nonconstant ratio.

Multiply a basis of these lifts by one formal section of $\mathcal L^{-1}(d)$ nonzero on $W$ generically, available by the same bound. All products come from sections of $\mathcal O_Z(2d)$ since $W\sim nH$ and $H^1(Z,\mathcal O_Z(i))=0$ for all $i$. At the generic point of every curve in $W$ their base ideal on $Z$ becomes principal in the completed local ring, since some first factor is a unit there. Thus it is already principal locally by faithful flatness. Cancel the common divisorial part on smooth $Z$. The remaining system has no base point in codimension one on $W$. It defines the same projective map on $W$ off a finite set as the original liftable system, by the equality on a dense open. Hence $L_0(d)$ is the restriction of the line bundle of this remaining system by extension across codimension two on smooth $W$. Now use weak Lefschetz $\operatorname{Pic}(Z)=\mathbb Z H$.

The purpose of (5)–(7) is to separate the two calculations and make the numerator visible. For continuation, use for instance an auxiliary factor as in (3). Another possibility is to work over a singular sextic cut containing $W$ and use the fixed-surface formula before (1). Singularities matter here since a smooth divisor on a smooth complete intersection threefold has a very restricted divisor class.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_ribbon.py
~~~

Use Python 3.10 or later with SymPy. Expect dimensions $100,1,0$ on the split join, then ranks $5,6$ in the line quotient calculation. The script checks the dimension arithmetic, the line restriction, the normal coefficients and the binary ranks. The lifting, trace and geometric arguments are for review.

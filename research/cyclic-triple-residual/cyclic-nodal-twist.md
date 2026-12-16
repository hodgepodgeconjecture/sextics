# A nodal complete intersection on the six-term member

Use the [fixed record](../../data/cyclic-triple-residual/instance.rec) in the order $(u,v,T,x,y,w)$, with $\kappa=5/7$ and $A=u^3x^3$. Write $X=V(F_*)$. Combine the order-three rotation of $u,w$ with the deck rotation of $T$. Including the sign on $x,y,w$ gives the cyclic action with weights
$$
 (2,0,2,3,3,1)\pmod 6.
$$
Its effect on the volume has weight five, and $A$ has weight three. Thus two variations of the equations, each shifting polynomial weights by two, are candidates for a nonzero alternating trace. They move the hyperplane $v=0$ towards the span of $u,T$.

**Result.** There is an integral curve $D\subset X$ of degree twelve with three ordinary nodes. Its normalization is a smooth plane sextic of genus ten. The two shift-two embedded first-order motions have nonzero normal pairing on the exact source $A$. On the fixed $X$ the Hilbert scheme at $D$ has embedding dimension five and local length **42**. The normalization map, allowing the smooth source and the line bundle to move, is also isolated. In this second problem there are three tangent directions and the obstruction already cuts out the origin at order three.

The pairing is infinitesimal. Neither germ supplies the moving surface of curves needed for the [arithmetic argument](cyclic-two-parameter-simplicity.md). The calculations do not preclude other points of either moduli space. These are written arguments with finite checks and have not been formalized in Lean.

## 1. The curve

Let $j^2=-1$ and set
$$
 L(x,y)=c(x^3+j y^3),\qquad M(x,y)=c^{-1}(x^3-j y^3),
 \qquad L+M=\alpha x^3+\beta y^3 .
$$
Seek two binary quadrics $P,Q$ in $u,T$ and a scalar $c\ne0$ satisfying
$$
 u^6+T^6+\kappa(u^3T^3+u^2 P Q+uT^3 Q)
       =\alpha P^3+\beta Q^3.                                      \tag{1}
$$
The [first replay](cyclic_nodal_twist.py) checks all seven coefficients and the rank-seven Jacobian at the following point modulo 29, with coefficients in increasing powers of $T$.
$$
 j=12,\quad c=18,\quad P=(0,23,19),\qquad Q=(9,21,6).
$$
We use the characteristic-zero lift given by the unit minor. Equivalently, the solution scheme is étale there after choosing $j$, so we can work at an algebraic point with this reduction. The fixed coefficients, including the term $uT^3yw$, are used throughout.

Put $R=wx$, $S=wy$ and take
$$
\begin{aligned}
 f_0&=v, &g_0&=v^5+\kappa((u^3+T^3)xy+uy^3w),\\
 f_1&=R-P, &g_1&=\kappa u^2 S-\alpha(R^2+RP+P^2),\\
 f_2&=S-Q, &g_2&=\kappa(u^2P+uT^3)-\beta(S^2+SQ+Q^2),\\
 f_3&=w^3+L, &g_3&=w^3+M .
\end{aligned}
$$
Equation (1) and $LM=x^6+y^6$ give $F_*=\sum f_i g_i$. Set $D=V(f_0,f_1,f_2,f_3)$. Its normalization and map are
$$
 C=\{r^6+L(P(a,b),Q(a,b))=0\}\subset\mathbb P^2,\qquad
 \phi=[ra:0:rb:P(a,b):Q(a,b):r^2].                                \tag{2}
$$

The quadrics have no common zero and $L(P,Q)$ has six simple roots, all in the chart $a=1$. Thus $C$ is a smooth integral plane sextic. On $w=1$ the inverse identifies $u,T$ with $a/r,b/r$. At $w=0$ the equations force $u=T=0$ and $L(x,y)=0$. There are three points, all with $x\ne0$. On $x=1$ eliminate $w=P(u,T)$ and solve $w^3+L(1,y)=0$ for $y$ near each root $y_0$. The leading quadratic in the remaining equation is $Q-y_0P$. It has two distinct roots since $L(P,Q)$ is squarefree. These are ordinary nodes. This also proves the four equations cut out a complete intersection, reduced everywhere. Adjunction gives $\omega_D=\mathcal O_D(2)$ and arithmetic genus thirteen. The map (2) is immersive on each branch.

## 2. An exact tangent pairing

Use the normal sequence
$$
 0\longrightarrow N_{D/X}\longrightarrow
 \bigoplus_{i=0}^3\mathcal O_D(\deg f_i)
 \xrightarrow{g}\mathcal O_D(6)\longrightarrow0 .
$$
The last map is surjective since $X$ is smooth. This is a sequence of vector bundles even at the nodes, by the regular immersions. Its kernel has determinant $\omega_D$. For $s,t$ in its space of sections, wedge with the connecting class of $A$ and take the Serre trace. This defines the normal pairing without any assumption on smoothability.

The two opens $g_2\ne0$, $g_3\ne0$ cover $D$. At $w=0$ the binary cubics $L,M$ have no common root. Away from that locus a failure on (2) would give a common zero of
$$
 (L-M)(P,Q),\qquad \kappa(u^2P+uT^3)-3\beta Q^2
$$
on the binary line. The replay checks coprimality and the leading term at infinity. As in the [five-term calculation](cyclic-complete-intersection.md), lifting $A$ in these two slots gives the Čech class
$$
 \frac{A(s_0t_1-s_1t_0)}{g_2g_3}.
$$
The base-point-free sequence for $g_2,g_3$ has kernel $\omega_D$ after twisting its last term to $\mathcal O_D(9)$. The middle terms of degrees five and six have vanishing $H^1$ by duality. Projective normality identifies the trace test with reduction of the numerator in the degree-nine socle of
$$
 \mathbb C[u,v,T,x,y,w]/(f_0,f_1,f_2,f_3,g_2,g_3).
$$
Its weight is five by the determinant of the Jacobian. In this weight there are 333 monomials. At the two shift-two tangent vectors found below the ideal matrix has rank 332, augmented rank 333. This lifts, since the regular sequence leaves a one-dimensional socle of the same weight in characteristic zero and the tangent vectors lift by unit pivots. Thus the pairing on $A$ is nonzero.

## 3. The embedded local ring

Write $B=(f_0,\ldots,f_3,g_0,\ldots,g_3)$, $i^*$ for the index paired with $i$, and $\Phi=\sum f_i g_i$. We vary *all* coefficients of these degrees, requiring $\Phi=F_*$. A column indexed by $i$ and a monomial $m$ changes $B_{i^*}$ by $m$. Its image is $m B_i$. Use shift $h$ when this product has weight $h$. For distinct $i,j$ the Koszul vectors change $B_{i^*},B_{j^*}$ by $tB_j,-tB_i$ in the permitted degrees.

Here is why removing these vectors gives the embedded deformation problem.

* The complete intersection resolution gives $H^1(\mathcal I_D(d))=0$ in every degree. Thus generators lift across small extensions of any embedded deformation. They continue to cut out the deformation by Nakayama's lemma. Since $F_*$ vanishes there, the multipliers $g_i$ lift as well, using the resolution in degree six or lifting first and expressing the remaining small-extension error in the original ideal.
* A variation inducing the zero embedded tangent changes the $f_i$ by combinations of the $f_j$. Subtract the corresponding changes of generators with inverse changes of multipliers. The remaining variations of the $g_i$ are syzygies on a regular sequence, generated by the Koszul relations. Conversely every displayed Koszul vector gives a change of presentation. Indeed two distinct $g$ degrees always sum to more than six, so there is no vector changing two generators by the complementary multipliers. The mixed relations are generator changes, including diagonal rescalings.
* Consequently the map of presentation germs to the Hilbert germ is formally smooth with those vertical vectors. Their dimension stays constant by the Hilbert functions of the complete intersection and its syzygies. Fixing independent pivot coordinates of these vectors gives a formal slice isomorphic to the Hilbert germ. One may equally use successive changes of generators and syzygies to impose the slice over small extensions.

Here are the ranks modulo 29. The last two columns refer to the differential after slicing.

| Shift | Output | Input | Presentation directions | Rank | Cokernel | Kernel |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 82 | 119 | 37 | 82 | 0 | 0 |
| 1 | 74 | 109 | 32 | 74 | 0 | 3 |
| 2 | 78 | 111 | 31 | 78 | 0 | 2 |
| 3 | 77 | 109 | 36 | 73 | 4 | 0 |
| 4 | 76 | 111 | 39 | 72 | 4 | 0 |
| 5 | 75 | 105 | 32 | 73 | 2 | 0 |

Each sliced block has maximal rank, so the same table holds at the lift. In particular the construction persists over an open neighborhood in the 82 invariant coefficients, even though the fiber has nilpotents. The action on the parameters here is by substitution in the equations followed by restoring the initial weights.

Give the three kernel parameters of shift one weight one, the other two weight two. Eliminate the pivot equations by formal substitution. At each weight the error is the sum of products of earlier corrections in paired slots, and its projection to the cokernel gives the remaining equations. All terms of a residual equation have the corresponding weight modulo six. Thus the only possible terms through weight six are four cubics, four quartics and two quintics in these weights. The quartics restricted to the last two parameters span all their ordinary quadratics. In particular no nonzero shift-two tangent alone lifts to order two.

The replay multiplies the displayed leading forms by all monomials up to weight six. The quotient dimensions in weights zero through six are
$$
                      1,\ 3,\ 8,\ 12,\ 14,\ 4,\ 0 .
$$
The ranks through weight five are maximal by the row counts, and at weight six all 80 columns are hit. These ranks persist. Every monomial of higher weight has a weight-six divisor since the variables have weights one and two. The associated graded quotient therefore vanishes from weight six onward. Below six the calculation is exact, since omitted terms first occur at weight nine. Completeness gives the asserted local length 42.

## 4. The smooth-source problem

A deformation of the map in (2) may separate the two images at a node. The Hilbert calculation alone cannot answer this question. We give a separate [replay](cyclic_nodal_normalization.py).

First compute tangents allowing both the smooth curve and the map to vary, modulo source isomorphisms. Since $\phi$ is immersive, the cokernel of its tangent map is the normal bundle and the tangent space is $H^0(N_{\phi/X})$. Map these sections into $\bigoplus_i H^0(C,\mathcal O_C(2\deg f_i))$ by differentiating the four equations. Their image is the kernel of the pulled-back row $g$ subject to the six conditions
$$
                     Q\,\dot f_1-P\,\dot f_2=0
                     \quad\text{at }r=0 .                          \tag{3}
$$
Indeed on a smooth branch of a node with local equation $z_1 z_2=0$, the normal derivative for that equation has image the maximal ideal at the preimage of the node. The other two local equations of $D$ in $X$ give free slots. In our coordinates the unique dependence of the ambient differentials at the node is between the two quadrics, exactly (3). This proves equality as subsheaves and then on global sections.

In the plane ring reduce powers of $r$ modulo (2). The matrix has 63 columns and 63 rows before the six evaluations. It has rank 54 before and 60 after them. In the convention of Section 3 all three remaining directions are of shift one. Indeed the source action fixes $a,b$ and gives $r$ weight five. The six coordinates in (2) have the ambient weights plus three. A term containing $r^l$ in slot $i$ therefore has shift $5l-\operatorname{wt}(f_i)-3\deg f_i$. The rank bound lifts. The three embedded shift-one tangents also satisfy (3) by weight and remain independent on pullback. This proves equality at the lift.

### Why equivariant jets suffice

A nonconstant arc, even with zero ordinary derivative, would give a nonzero tangent direction admitting a third-order jet with coefficients of shifts one, two and three. To see this, take the completed map germ. The map is birational onto its image and has trivial automorphism group. One can use the pointed local deformation space, with source isomorphisms removed. Average lifts of a basis of its cotangent space to get three coordinates transforming by the same primitive sixth root under the substitution action. The ideal is stable and can be split into weight pieces. In each piece the ordinary degrees are congruent modulo six. For an arc whose first nonzero coefficient is a vector $b$ at order $m$, the first homogeneous part of each equation must vanish on $b$ by comparing the coefficient at its degree times $m$. Hence substitution of $\epsilon b$ satisfies all equations modulo $\epsilon^4$. This jet respects the cyclic action. In particular allowing arbitrary ramification does not weaken the necessity of the test below.

### Equations on the affine part

Set $w=1$ and write $a=u,b=T$ on this affine chart. The initial affine model is $1+L(P,Q)=0$. On an infinitesimal deformation the coordinates $a,b$ still generate the affine coordinate algebra, by reduction and induction through the nilpotent ideal. Equivalently use the open of the source mapping into $w\ne0$, which is affine since its reduction is affine. The first-order difference of any two lifts of a coordinate function is a regular function on the initial affine curve. Thus at each successive order we can write
$$
 v=\sum_{i=1}^3 \epsilon^i V_i(a,b),\quad
 x=P+\sum_{i=1}^3\epsilon^i X_i(a,b),\quad
 y=Q+\sum_{i=1}^3\epsilon^i Y_i(a,b),\quad
 1+L(x,y)=\sum_{i=1}^3\epsilon^i H_i(a,b).                           \tag{4}
$$
The last relation defines the deformed plane equation after the substitutions, as can also be seen by lifting a principal ideal over a nilpotent extension.

The degrees of these binary forms are respectively $i-1,i+2,i+2,i$. Here are details of the degree bound, which matters when the line bundle moves. Regular functions on the initial affine curve with poles at most $d$ along $r=0$ come from plane forms of degree $d$, by the restriction sequence for the plane sextic. On $w=1$ both $a,b$ have weight one, so the possible degrees in each slot have the indicated congruences modulo six. In the chart $x=1$ use $q=u$ as parameter at a point of $r=0$. Initially $w$ has order two and $T$ has order at least one in $q$. Before imposing any bounds the order-one corrections to $v,wx-P,wy-Q,w^3+L$ are regular, so the affine differences have pole bounds $2,4,4,6$ after dividing by the corresponding powers of $w$. This gives the asserted degrees at order one. In particular $w_1$ vanishes at least to order one in $q$ by the first quadric equation.

For subsequent orders give $q,\epsilon$ degree one here. Then $u,T$ have order at least one and $w$ at least two in this filtration. A term of index $i$ in the homogenized right sides of (4) has total order at least $3,2,2,6$ respectively, using the degrees already proved at smaller indices. This estimate also holds in Laurent expansion in $\epsilon$ with coefficients in the field of Laurent series in $q$, by expanding $1/w$ starting with the initial double zero. Thus through order three the differences are regular before division by $w,w^2,w^2,w^3$, except possibly for a simple pole in the two quadrics at order three. The resulting pole bounds and congruences give precisely the indicated degrees, including the degree-five bound for $X_3,Y_3$. This induction does not require the zeros of $w$ to stay double.

Evaluate the binary forms at $(1,t)$, $t=b/a$, and use $z=\epsilon a$ to collect the orders. Denote the resulting four series by $V,X,Y,H$, including initial terms $0,P,Q,0$. Thus on this chart the affine coordinates are $a^{-1}V,a^2 X,a^2 Y$ in the $v,x,y$ slots. Set $N=1-H$. Eliminate $a^6=-N/L(X,Y)$ from (4). Substitution in the fixed sextic and division by $a^6$ give the following equation modulo $z^4$, after multiplication by $N$.
$$
 N\big[1+t^6+\kappa(t^3+XY+t^3Y+V((1+t^3)XY+Y^3))\big]
       -L(X,Y)-N^2 M(X,Y)=0.                                        \tag{5}
$$
The term in $V^6$ starts later. Once the preceding orders vanish, the current coefficient must vanish identically in $t$ since $a$ is generically a unit and $t$ is nonconstant. There are $7+i$ coefficients at order $i$.

### The six branches

In the chart $x=1$ substitute $\epsilon=q\delta$, $T=q B$, $w=q^2 D$. The previous bounds show $B,D$ are regular after this substitution. At $q=0$ they have degrees at most one and two in $\delta$ respectively. At a root $t$ of $L(P,Q)$ write $B=t+b_1\delta$, $D=P(t)+d_1\delta+d_2\delta^2$. The last equation of (4) gives $y=Q(t)/P(t)$ at $q=0$ since the homogenized correction is divisible by $q^6$. The two quadrics require
$$
 D=X(B,\delta/D),\qquad D\,Q(t)/P(t)=Y(B,\delta/D) \pmod{\delta^4}. \tag{6}
$$
Here the arguments denote evaluation at $(1,B)$ and substitution for $z$. The linear equations solve for $b_1,d_1$ because $P$ and $Q'-(Q/P)P'$ are units at the six roots. At order two solve for $d_2$ and retain one condition per root. At order three retain both conditions per root. The replay does all six at once modulo the branch polynomial.

The successive linear systems for (5) and (6) are as follows.

| Order | Rows | Columns | Rank |
|---|---:|---:|---:|
| 1 | 8 | 11 | 8 |
| 2 | 15 | 15 | 15 |
| 3 | 22 | 19 | 19 |

The three first-order parameters detect every nonzero tangent, since vanishing on the dense affine chart gives the zero normal section. Order two has a unique solution in this test. Order three leaves three homogeneous cubics in the three parameters. The replay interpolates them on ten directions with invertible evaluation matrix. Multiplying the cubics up to degrees four through seven gives ranks $9,18,27,36$. The last is the entire degree-seven piece. The unit minors used in solving and multiplying lift, so the three cubics have no common projective zero in characteristic zero. This rules out the proposed jet, proving isolation of the smooth-source map.

## 5. A family for further constructions

There is a useful separation between the arithmetic directions and the curve equations here. Write $Z^m$ for a monomial in record order. Use the three mixed terms without $v$,
$$
 D_1=u^3T^3,\qquad D_2=u^2xyw^2,\qquad D_3=uT^3yw,
$$
and let $J$ be the sum of the other three mixed monomials. Let $m$ run over the five words
$$
                  020040,\quad 020400,\quad 022002,\quad 220002,\quad 330000.
$$
Take the family
$$
 F_{\rm diag}+\sum_{i=1}^3 s_i D_i+\sum_m b_m Z^m+(s_1^2/\kappa)J .   \tag{7}
$$
It contains Fermat at the origin and the exact target at $(s_i,b_m)=(\kappa,0)$ for every $i,m$. The last five velocities vanish to order at least two along $v=0$. Consequently for fixed $s$ they leave *both* the hyperplane section and the first derivatives there unchanged. For instance the curve of Section 1 remains on all the members with $s_i=\kappa$, and its embedded first-order normal pairing is unchanged. Higher-order obstructions need not be constant.

The same [opposite-prime graph proof](cyclic-complete-intersection.md#a-graph-test-for-monomial-velocities) applies to the cyclic weights of this note. The weight-three box has layer sizes $73,288,68$, with neither end label. The eight independent monomial velocities at Fermat connect all 429 labels, verified by the first replay. Thus **one nonzero generic relation in this sector suffices for the protected certificate**. In fact the coefficient of $J$ can be any polynomial with vanishing constant and first terms and the required value at the target. More generally any higher-order corrections of weight zero preserving that member are allowed.

To use a curve family here, it would suffice to produce two actual vertical motions with a nonzero pairing on one first-layer input over this base. The [correspondence and specialization argument](cyclic-two-parameter-simplicity.md#a-sufficient-geometric-input) applies with the residue character of weight two and its dual. In particular one must pair on a reduced surface. The point of Sections 1–4 illustrates the gap, even when the curve and a nonzero infinitesimal pairing coexist with arithmetic simplicity.

## Replay

Run from the root. The first program is the earlier positive control, with the five-term member. The last two use the full fixed polynomial.

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python "$d/cyclic_complete_intersection.py"
python "$d/cyclic_nodal_twist.py"
python "$d/cyclic_nodal_normalization.py"
~~~

# An integer intersection test for a family of curves

Use the [fixed sextic fourfold](../../data/cyclic-triple-residual/instance.rec) $X$. Let $K$ be the cyclic group of order six given by weights $(2,0,0,3,3,1)$ on $(u,v,T,x,y,w)$ and $\gamma$ the rotation of $T$ by a primitive cube root. They commute. Let $B$ be any smooth projective complex surface, and take two cycles with **integer coefficients**
$$
                         \Gamma_0,\Gamma_1\in\mathrm{CH}^3(B\times X).
$$
A family of curves over an open of $B$ gives such a cycle by closure, including multiplicities. Define three integers using intersection degrees on the smooth projective sixfold,
$$
 S_j(\Gamma_0,\Gamma_1)=
       \sum_{k\in K}\deg\left(\Gamma_0\cdot(1,k\gamma^j)_*\Gamma_1\right),
                          \qquad j=0,1,2 .                            \tag{1}
$$

**Criterion for review.** For one cycle use $\Gamma_0=\Gamma_1=\Gamma$. Then
$$
 \boxed{\quad
       S_2=S_1,\qquad
       m(\Gamma)=\frac{S_1-S_0}{3348}\in\mathbb Z_{\ge0}.
       \quad}                                                       \tag{2}
$$
**A strict inequality $S_1>S_0$ is equivalent to a nonzero protected cylinder.** It would give a supporting divisor for all 67 directions. One can instead use a mixed test, for example to avoid an improper self-intersection. If any two of the three mixed integers differ, **both cycles contribute**. In fact set
$$
          a=\frac{S_0-S_1}{3348},\qquad b=\frac{S_2-S_1}{3348}.
$$
Then
$$
              a,b\in\mathbb Z,\qquad
              a^2-ab+b^2\le m(\Gamma_0)m(\Gamma_1).                  \tag{3}
$$
The difference tests are unchanged by arbitrary corrections supported over the boundary of $B$. They can also be evaluated by specialization, including at good primes of the fixed fourfold. Below we give formulas for families of smooth or nodal curves and more general proper incidence maps. No pair passing the positive test is asserted. The argument and [replay](cyclic_prym_intersections.py) were prepared with OpenAI Codex assistance.

## Why these three numbers suffice

Write $P_i$ for the action of $\Gamma_i$ from $H^2(B)$ to $H^4(X)$, of Hodge bidegree $(1,1)$. The map denoted $P_i^{\mathsf t}$ is induced by the transposed cycle. We use the ordinary Poincaré pairings without changing any signs,
$$
            \int_X (P_i u)\smile v=\int_B u\smile P_i^{\mathsf t}v.
$$
Writing the source as $H^2(B)(-1)$ accounts for the bidegree. We will determine the sign by the ordinary integrals on the two varieties. No primitive-image hypothesis is imposed on the cycles or their transposes.

Let $V$ be the protected rational space of dimension 372. The operator
$$
                  L=P_1 P_0^{\mathsf t}\colon H^4(X)\to H^4(X)
$$
preserves $V$. Indeed the projection of $L|_V$ to any other rational diagonal sector would be injective if nonzero by [simplicity for constructed kernels](cyclic-prym-middle.md#algebraic-images-at-the-fixed-member). This is impossible in bidegree $(3,1)$. In all but one of those sectors the whole dimension in that bidegree is less than 67. For the remaining parity-odd sector the [slope obstruction at 11](cyclic-prym-single.md#removing-the-other-characters) gives dimension strictly below 67 for the projected image of $P_1$, as it comes from degree two with twist. The ambient line also has no $(3,1)$ part.

By the [centralizer theorem](cyclic-prym-centralizer.md), $L|_V$ is multiplication by some $c\in E=\mathbb Q(\omega)$, identifying $\omega$ with the **pushforward** $\gamma_*|_V$. The map $L$ preserves integral cohomology modulo torsion since both cycles are integral. It thus preserves the intersection of this lattice with $V$, a full lattice there. Hence $c$ is an algebraic integer and
$$
                   c=a+b\omega,\qquad a,b\in\mathbb Z .
$$
The transpose acts by $\bar c$ on $V$, since the adjoint of $\gamma_*$ is its inverse. In particular in the self case $b=0$.

The diagonal trace formula gives the intersection with the translate by $g$ as the alternating trace of $g_*\circ(\Gamma_1)_*\circ(\Gamma_0^{\mathsf t})_*$ on all cohomology of $X$. Equivalently expand the two cycle classes by Künneth and use the ordinary dual bases. All odd groups of $X$ vanish. Outside degree four the cohomology is ambient and the diagonal group acts trivially. In degree four the sum over $K$ acts as six times projection to its invariants. The only nontrivial action of $\gamma$ among those invariants is precisely on $V$. Thus, up to a term independent of $j$,
$$
                    S_j=6\cdot186\,\operatorname{Tr}_{E/\mathbb Q}
                                     (\omega^j c).
$$
Here 186 is the dimension over $E$. The three traces in order are $2a-b,-a-b,-a+2b$. This proves the difference formulas, including divisibility by $6\cdot186\cdot3=3348$.

### Sign and nonvanishing

Every $v\in V^{3,1}$ is primitive. For $v\ne0$ the Hodge–Riemann relations give
$$
         \int_X v\smile\bar v<0,\qquad
         \int_B u\smile\bar u>0\quad(0\ne u\in H^{2,0}(B)).
$$
Only these Hodge pieces enter the sign test. The class $P_i^{\mathsf t}v$ has type $(2,0)$, so is automatically primitive. More generally on $V$ the transpose is orthogonal to all divisor classes on $B$, since $P_i$ takes those to algebraic classes, which have zero projection to $V$ by the [primitive-class calculation](cyclic-prym-primitive.md).

Choose $v\ne0$ in the $\omega$ eigenspace for $\gamma_*$ in $V^{3,1}$, using the corresponding complex embedding of $E$. Both signs occur. Then
$$
       c\int_X v\smile\bar v
                 =\int_B P_0^{\mathsf t}v\smile
                                      \overline{P_1^{\mathsf t}v}.
$$
This gives $c=-m(\Gamma)$ in the self case with $m\ge0$, and gives (3) by Cauchy–Schwarz. The kernel of $P_i^{\mathsf t}|_V$ is zero or $V$ by the same constructed-kernel result. Consequently $m>0$ exactly when the transpose is nonzero on $V$, equivalently when the projected cylinder is nonzero on holomorphic two-forms. The [single-support theorem](cyclic-prym-single.md#one-irreducible-component) then gives a prime divisor supporting all 67 directions, since the image in $X$ of each cycle component has dimension at most three.

For a rational cycle clear denominators before using integrality. For a collection of cycles the matrix of negatives of the mixed scalars is Hermitian positive semidefinite under the chosen embedding, by the same integral. A nonzero mixed pairing thus suffices without either self-intersection.

## Working on an open family and specializing

A cycle supported over a proper closed subset of $B$ has zero $P$ on $H^{2,0}(B)$. Resolve its components and pull back the two-form. Each map to $B$ has differential rank at most one. The projected map to $V$ therefore vanishes, since otherwise its image would be all of $V$ by the [middle calculation](cyclic-prym-middle.md#algebraic-images-at-the-fixed-member). By duality the transpose vanishes on $V$. This proves the claimed freedom in extending either cycle over the boundary. It does **not** by itself allow dropping boundary intersections in (1). One must still use the compact intersection product, or show that the omitted contributions cancel.

If $B'\to B$ is a generically finite morphism of smooth projective surfaces of degree $n$, pulling both cycles back in the Chow ring multiplies the differences by $n$ by projection formula. One can equally use arbitrary closures of the pulled-back families on the finite flat open, by the preceding argument. In particular birational changes of the parameter surface do not alter the answers.

Here are two specialization rules.

1. Over a discrete valuation ring with smooth projective models for $B$ and $X$, and with the diagonal action extended, specialize the cycles to the special fiber. The three degrees in (1) are unchanged by compatibility of specialization with products and proper pushforward. This includes cycles with singular or reducible limits. For instance for a model at five one may extend the field so the roots of unity and the data are defined, use good reduction of $X$ to Fermat and calculate on that special fiber. A cycle found only in the residue field requires a lift before drawing any conclusion for the protected member.
2. Over a complex curve one may allow the parameter surface to degenerate. Suppose the total parameter space is smooth, with a projective morphism to the curve, smooth projective general fiber and central Cartier fiber $\sum_i n_i B_i$ with smooth components. Take a smooth projective family of fourfolds with the group action, and extend the cycles by closure in the fiber product. Restrict the cycles to $B_i\times X_0$ by the refined pullback for its Cartier inclusion. The general values of $S_j$ are the sums of the component values with weights $n_i$. Indeed the fiber product is smooth, and intersecting the two extended cycles with the class of a fiber specializes to the sum of the intersections with the component classes, by the projection formula. With $X$ kept fixed this also gives $m_{\rm gen}=\sum_i n_i m_i$ in the self case. With $X$ varying, the numerical formula for $S_j$ persists, but the component signs need their own justification.

## Computing the degrees

Take smooth projective threefolds $M_i$ with morphisms $b_i\colon M_i\to B$ and $f_i\colon M_i\to X$. Put $j_i=(b_i,f_i)$ and $\Gamma_i=(j_i)_*[M_i]$. This allows multiple covers, whose degrees are included. For a diagonal element $g$ form the scheme
$$
 W_g=\{(p,q)\in M_0\times M_1\mid
                   b_0(p)=b_1(q),\ f_0(p)=g f_1(q)\}.
$$
When finite, its length is the corresponding summand of (1). The diagonal of $B\times X$ has codimension six and the source is smooth of dimension six, so these equations cut a local complete intersection at every isolated solution. For nonproper intersections the general expression is
$$
     \int_{W_g}
        \left\{ c(j_0^*T_{B\times X})\cap
                          s(W_g,M_0\times M_1)\right\}_0 ,
$$
where pullback from the first factor is understood and $s$ denotes the Segre class of the normal cone. This is the refined diagonal intersection formula. On a regularly embedded component disjoint from the others one may replace the Segre class by inverse normal Chern class times the fundamental cycle. These formulas use the usual intersection theory of the diagonal, including the excess formula, as in Fulton, *Intersection Theory*, Chapters 4 and 6.

### The identity term of an embedded family

Suppose $j=(b,f)\colon M\hookrightarrow B\times X$ is a closed embedding with smooth projective $M$. Write $h=f^*c_1(\mathcal O_X(1))$, $K_{M/B}=K_M-b^*K_B$ and
$$
                        Q=T_M-b^*T_B\quad\text{in }K^0(M).
$$
Use $K'$ for $c_1(\omega_{M/B})$. The self term at $g=1$ is
$$
 \begin{aligned}
     \deg\Gamma^2
       &=\int_M \left\{\frac{c(f^*T_X)}{c(Q)}\right\}_3\\
       &=\int_M\big((K')^3+15K'h^2-70h^3
                             -2K'c_2(Q)-c_3(Q)\big).               \tag{4}
 \end{aligned}
$$
Here the subscript 3 indicates codimension. This follows by self-intersection and $c(f^*T_X)=(1+h)^6/(1+6h)$. If $b$ is smooth, $Q$ is a line bundle and the last two terms vanish.

When $b$ is flat with nodal fibers and smooth total space, the last two terms together have degree
$$
                    \int_Z c_1(N_{Z/M}),\qquad Z=\operatorname{Sing}(M/B).
$$
Indeed étale locally at a node the family is $xy=t$ for a smooth parameter $t$ on $B$, by smoothness of $M$. Thus $Z$ is a smooth curve, possibly disconnected. There is an exact sequence
$$
        0\to\Omega^1_{M/B}\to\omega_{M/B}
                         \to\omega_{M/B}|_Z\to0 ,
$$
seen by $dx\mapsto x\,dx/x$ and $dy\mapsto-y\,dx/x$ on that chart. The residue trivializes the last line bundle on the double cover ordering the two branches, so $K'|_Z$ has degree zero. The relative differential sheaf represents $Q^\vee$ by the cotangent sequence, injective at the left by generic smoothness. Riemann–Roch for $i\colon Z\hookrightarrow M$ gives
$$
      \operatorname{ch}(Q^\vee)
           =\exp(K')-i_*\big(1+K'|_Z-c_1(N_{Z/M})/2\big).
$$
Consequently $c_2(Q)=[Z]$ and $c_3(Q)=K'[Z]-i_*c_1(N_{Z/M})$, giving the formula. Empty $Z$ is allowed.

For a smooth family $M=\mathbb P_B(\mathcal E)$ of projective lines for a rank-two bundle in quotient convention, write $h=e\xi+b^*l$ with $\xi=c_1(\mathcal O(1))$. Let $\Delta=c_1(\mathcal E)^2/4-c_2(\mathcal E)$ and $\beta=l+e c_1(\mathcal E)/2$. Then (4) is
$$
       -\int_B\Big((8+30e^2+70e^3)\Delta+(30+210e)\beta^2\Big).       \tag{5}
$$
Indeed $\xi-b^*c_1(\mathcal E)/2$ has square $b^*\Delta$ and is $-K'/2$.

## Replay

Use Python 3 with SymPy.

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_intersections.py
~~~

The [replay](cyclic_prym_intersections.py) verifies the character sums, constants, mixed norm, Chern class expansions and formulas (4)–(5). The arithmetic, comparison, sign and intersection arguments require mathematical review.

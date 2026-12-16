# Products of branch sections at the inactive edge

**Result for review over $\mathbb C$.** Under the hypotheses of the [component stabilizer calculation](cyclic-surface-stabilizer.md), the four remaining $CD$ choices are excluded. Thus, if the contributing nonarrangement part $Z$ is irreducible, all 40 single-type choices there fail. This includes the protected direction $b=0$, with $s\ne0$ throughout. We use a general point on the plane sextic for the pole fiber, as in the original setup. The extra open conditions below involve only the fixed projections and arrangement. For empty double locus one may choose a general fiber as an upper bound.

This tests a particular quadratic degeneration of the [Fermat cycle](cyclic-surface-single.md) through a nodal double cover. It gives no certificate or Lean proof for the [protected instance](../../data/cyclic-triple-residual/instance.rec). Several contributing components, other numerical classes and more general degenerations remain open.

The key is to multiply pairs of the [normalization sections](cyclic-surface-quadratic.md#7-differences-on-the-normalization-in-the-two-point-case). Their common square bundle can be compared to a bundle with a deck action even though the root bundle has no specified action. The unknown multipliers of the period rows must still be allowed.

## 1. A degree bound on the normalized curve

Keep the [quadratic period hypotheses](cyclic-surface-quadratic.md#1-the-surface-and-the-eighth-cut), [nodal double cover](cyclic-surface-asymmetric.md#1-where-a-branch-derivative-is-required) and [orbit test](cyclic-surface-orbits.md#3-a-test-with-just-one-contributing-nonarrangement-component). Assume the numerical class of $\Delta\sim2L_0$ is fixed by the inertias of $CD,C,D,AB$. Set $g=g_{CD}$, $h=g_{AB}$ and $G=\langle g,g_C,g_D,h\rangle$. These are coordinate scalings by a primitive sixth root $\zeta$ as in the [stabilizer calculation](cyclic-surface-stabilizer.md#1-the-stabilizer-preserves-the-contributing-curve). We use its Sections 1–2. Thus $Z$ is $G$-invariant, contains all 1,728 active nodes of $\Delta$, and is pulled back from $\Gamma$ on $Q=W/G$. Write $C_*$ for the normalization of $Z$. Write $B_J$ for the reduced sum of the curves over type $J$.

Use the pole class $F$ from projection $p\in\{A,B,C,D\}$ and normalize the following **intersection numbers by 216**.
$$
 r= B_{CD}\cdot Z/216,\quad l=B_{AB}\cdot Z/216,\quad
 c=B_C\cdot Z/216,\quad d=B_D\cdot Z/216,\quad
 a=B_p\cdot Z/216,\quad f=F\cdot Z/216,\quad z=-Z^2/216.
$$
Here $n$ denotes the number of self-nodes of $Z$ divided by 216. By invariance and transversality at $B_C,B_D$ all self-nodes occur among the six free active orbits, the [selected cuts](cyclic-surface-asymmetric.md#1-where-a-branch-derivative-is-required). Each orbit is entirely self-nodes or entirely mixed nodes. In particular $0\le n\le6$. Let $M$ on $C_*$ consist of the points over active mixed nodes. It is $G$-invariant, of degree $216(8-n)$. Write $Y=\Delta-Z$. On $C_*$ the intersection divisor with $Y$ contains $M$. Adjunction on $\Gamma$ and the pole pencil identity give
$$
 z\le3r-l-c-d+2-2n,\qquad 6f=r+c+d-a.                               \tag{1}
$$
For the second identity use $E_C+E_D+L_{CD}=H=P_p+E_p$ on the plane blowup. The projection of $C_*$ to the direction sextic is nonconstant. On a vertex curve over $p$ it meets the six points of a required corner and these have six distinct directions.

Let $P$ be the pullback by the projection through $p$ of the hyperplane bundle on the direction Fermat sextic. Write $T$ for the pullback of the tangent line at the general pole point. Thus $T$ vanishes on $2F$, and we choose the point so $T$ misses every active center. This excludes only finitely many points by the tangent equation. Put
$$
 \mathcal B=\mathcal O_{C_*}(-Z-M),
$$
where $-Z$ denotes restriction from $W$. For the sections $a_i$ of $\mathcal O_{C_*}(F-L_0)$ associated to the 67 inputs, each product $a_i a_j$ is a section of $\mathcal B(2F)$ after multiplication by the section of $Y|_{C_*}-M$. This multiplier is nonzero at all active mixed nodes. Multiplying further by $T$ in the meromorphic description with poles $2F$ gives a holomorphic section of $\mathcal B(P)$. Its normalized degree satisfies
$$
 z-8+n+6f\ \le\ 4r-l-a-6-n\ <\ 4r .                                  \tag{2}
$$

Use the natural action on ideal bundles by pullback, and the linearization on $P$ from its three coordinate sections. For this last action one can work with the coordinate lifts of the generators before taking the quotient by common scalars. They commute and have order six. At every fixed point of $g$ on $C_*$ the fiber weight of $\mathcal B(P)$ is zero. Indeed $Z$ is transverse to $B_{CD}$ there, giving an invariant conormal generator by averaging, and $M$ misses these points. On the projection sextic at least one unscaled coordinate is nonzero. The analogous assertions hold for $h$ at $B_{AB}$. There are $216r$ distinct points over $B_{CD}$, with a local parameter multiplied by $\zeta$. A section of $g$-weight $j$ must vanish to order at least $j$ there, for $0\le j\le5$. This follows by expanding in an eigenframe obtained by local averaging. Thus (2) permits only **weights $0,1,2,3$**.

## 2. Both vertex types have to contribute

On a free $g$ orbit put $t=\zeta^i$ at its $i$th point, and transport frames by the action. The product matrix at any active mixed orbit has the form $v_t v_t^{\mathsf T}$, where $v_t$ is the evaluation row on $Z$ times some nonzero scalar. We write the rows as column vectors in these outer products. The scalars may vary point by point, since we have taken arbitrary square roots of the common product multipliers. All entries are polynomials in $t$ of degree at most three by Section 1.

The column span of the six-by-67 matrix of these rows is totally isotropic for both diagonal forms with diagonals $(t)$ and $(t^2)$. This follows by summing the products against the two missing modes. Its dimension is at most two. Indeed a three-plane would equal its own orthogonal complement for the first form, hence be preserved by the diagonal operator with entries $t$. Its spectrum is simple, so the plane would contain a coordinate vector, impossible. At $04$ every point on $Z$ is smooth by $g_D$ invariance. The [four-column test](cyclic-surface-stabilizer.md#which-orbits-need-four-directions) has rank four on each orbit if $b\ne0$ and rank at least three if $b=0$. The other branch can supply at most one dimension, from its vertex curve over $D$. Thus $b\ne0$ is excluded, and every $D$ curve must contribute when $b=0$.

At $35$, again smooth on $Z$, two columns have period modes $1,5$ on $g$. If the $C$ curve contributes nothing, the product rows supply all of $1,t^2,t^4$ times a common nowhere zero function of the six points. A nonzero Fourier coefficient of this function would require a translate of $\{0,2,4\}$ to lie in $\{0,1,2,3\}$, impossible. So every $C$ curve must contribute as well.

Each contributing vertex curve has at most eight nodes and already meets $Z$ at its six required points. Any further intersection with $Z$ would give a whole six-point optional orbit, by $g$ invariance. Therefore
$$
                        c=d=1,\qquad z\le3r-l-2n .                     \tag{3}
$$
We also have $a\ge1$. For $p=A,B$ the two selected corners at that vertex give
$$
                     a\ge 2+\max(0,n-4),                               \tag{4}
$$
as each self-node counts at least twice.

### Vertex frames

At either cut choose the six points on one contributing vertex curve $J$ over $C$ or $D$. Write $Y'=Y-B_C-B_D$. Along $J$ the bundle $\mathcal O_J(-Z-B_C-B_D)$ is equivariantly trivial for $g$. The normal bundle of $J$ is $\mathcal O_J(-1)$ by the [blown-up cone chart](cyclic-surface-nodes.md#1-the-six-lines-and-their-cover), and $Z$ cuts a coordinate hyperplane, the six points just found. The linearization is trivial because at a point of $J$ over $CD$ the normal to $J$ is fixed and $Z$ is absent.

Multiply the vertex products by the section of $Y'$ there. They now lie in $\mathcal O_J(2F)$ in this trivialization. This space has dimension one. Indeed $F|_J$ is zero or a point, and a plane sextic has no pencil of degree two, since its canonical bundle $\mathcal O_J(3)$ is very ample. Thus in the meromorphic description all entries of the vertex product matrix are constant. The identifications at the six nodes agree with those on $Z$. In a neighborhood of the orbit the bundle $\mathcal B$ is the restriction of $\mathcal O_W(-Z-B_C-B_D)$, since $M$ there is the transverse vertex intersection. Both product comparisons use exactly $Y'$ near the nodes. More explicitly, $M=(B_C+B_D)|_{C_*}+M_{\rm sel}$, with $M_{\rm sel}$ the selected mixed points. Its canonical section gives an invariant trivialization of the last divisor factor near the vertex orbit. The line bundle of $L_0$ itself needs no linearization.

In transported frames, after choosing the signs of the square roots in the two rows together, the product matrix on $Z$ is therefore
$$
       P(t)=T(t) v_t v_t^{\mathsf T},\qquad v_t=w+\lambda_t R_t,          \tag{5}
$$
where $w$ is a constant nonzero row from $J$, $R_t$ is the arithmetic period row and $\lambda_t\ne0$ are arbitrary. This uses the [difference formula](cyclic-surface-quadratic.md#7-differences-on-the-normalization-in-the-two-point-case). The constant vertex product has rank one, so its square roots as rows differ by signs only. When $p$ is the tested vertex, $T(t)$ is a nonzero multiple of $1+u t$ for a general scalar $u$. Indeed the orbit on the Fermat sextic has one zero coordinate and exactly one of the other two scales, and the tangent coefficients are fifth powers of the coordinates of the pole point. The ratio is nonconstant. When the projection is fixed under $g$ we can take $T(t)=1$ up to a constant.

For $s\ne0,b=0$ the [replay](cyclic_surface_products.py) gives the following supports. The rows vary by the displayed positive powers since the integral over a translated exceptional curve pairs with the pullback of the input.

| Cut | Period modes on $g$ | Test inputs in that order |
|---|---|---|
| $04$ | $1,2,4$ | $131001,210102,021300$ |
| $35$ | $1,5$ | $030300,100014$ |

Each test input has exactly the listed hit at that cut and no hit at the other. Furthermore $210102$ has **no hit on any other active cut**. At $04$ the three coefficient rows of $R_t$ are independent. The vertex row $w$ belongs to their span, since otherwise projection modulo $w$ gives rank three on $Z$. At $35$ it likewise belongs to the span of the two coefficient rows, since otherwise projection modulo $w$ gives the impossible three product modes of Section 2. Consequently the listed inputs give zero on $Z$ at the opposite vertex cut.

## 3. Weighted logarithmic bounds

Use the same [quotient $Q$ and grid](cyclic-surface-stabilizer.md#2-a-rational-quotient-with-36-grid-points). Put coefficient one on the twelve fibers coming from $C,D$, coefficient $\beta$ on the six from $AB$, and coefficient $\alpha$ on $\Gamma$. All these coefficients are rational, $1/6\le\beta\le1$ and $0<\alpha\le1$. For the weighted fiber divisor $B'$ a multiple of $K_Q+B'$ is effective because $K_Q+B/6=E/2$ for the full reduced union $B$ and the total exceptional divisor $E$ over the grid. All crossings including the self-nodes are ordinary, so the pair is log canonical.

Apply [Langer, *Logarithmic orbifold Euler numbers of surfaces with applications*, Theorem 0.1 and Proposition 9.3.1](https://arxiv.org/abs/math/0012180). The defect $3e_{\rm orb}-(K_Q+B')^2$ before adding $\Gamma$ is $60-84\beta+36\beta^2$, from 18 disjoint rational curves of square $-6$, $K_Q^2=-30$ and $e(Q)=42$. The correction uses the product of the two complementary coefficients at every crossing, giving
$$
 (3-\alpha)z+(6-3\alpha)n\le 3r+10+(6\beta-1)l+
                         (60-84\beta+36\beta^2)/\alpha .
$$
Indeed $\Gamma^2=-z$, $(K_Q+B')\cdot\Gamma=3r+10+(6\beta-1)l$ and its normalization has Euler number $-(K_Q+\Gamma)\cdot\Gamma+2n$. At $(\alpha,\beta)=(3/4,1),(2/3,4/9),(1/2,3/4)$ respectively we get
$$
 \begin{aligned}
  9z+15n&\le12r+20l+104,\\
  7z+12n&\le9r+5l+164,\\
  5z+9n&\le6r+7l+89 .
 \end{aligned}                                                        \tag{6}
$$
Combining the second with (3) gives the useful strict bound
$$
             12z+22n\le24r+164,\qquad z-2r-22+3n<0                    \tag{7}
$$
since $n\le6$.

### Fiber weights for the four generators

For a simultaneous eigencomponent of a product in $\mathcal B(P)$ let $j,k$ be its weights on $g,h$. Let $m_C,m_D$ be the least nonnegative orders allowed by the weights at the fixed points over $C,D$, increased by six as needed to respect any known vanishing there. On those fixed sets the fiber weights of $\mathcal B(P)$ are $1+\mathbf1_{p=C}$ and $1+\mathbf1_{p=D}$. The contribution of one at each vertex comes from the ideal of $M$. The corresponding generator scales all three projection coordinates for its own vertex and leaves a nonzero one unscaled at the other vertices. The product of the two vertex generators with $h$ equals $g$ times the common scalar $\zeta$ on the six slots. The scalar acts on $P$ with weight one and trivially on the ideals. Hence
$$
            m_C+m_D\equiv j-1-\mathbf1_{p\in\{C,D\}}-k\pmod6 .         \tag{8}
$$
The four fixed sets on $C_*$ are disjoint by the stabilizer argument. Each unit of order there costs respectively $r,l,1,1$ in normalized degree. Known zeros on invariant sets persist on projecting to a character.

## 4. The pencils through C and D

Use the $35$ test pair for $p=C$ and the two $04$ entries of modes $2,4$ for $p=D$. The products of these inputs vanish to order at least two at all points of the opposite vertex. Suppose such a product has a nonzero weight-three component for $g$, and take a nonzero simultaneous component in it. By (8) we have $m_C+m_D\equiv1-k$ and $m_C+m_D\ge2$, so $m_C+m_D\ge7-k$. When $l\ge1$ this gives
$$
           z-8+n+(r+1)\ \ge\ 3r+kl+7-k\ \ge\ 3r+7 .
$$
It implies $z\ge2r+14-n$, contradicting $12z+22n\le24r+164$ in (7). When $l\le1$ the cost two alone gives $z\ge2r+9-n$. By (3) this implies $r\ge9+l+n$. The first inequality of (6) gives $6r+6n\le23+20l$, impossible for $l\le1$.

Thus on each tested orbit the two-by-two matrix (5) has degree at most two. By reordering and rescaling columns and absorbing a power in the nonzero $\lambda_t$, we have $R_t=(t^2,1)$ for both pairs. The restricted row $w$ on these two inputs is nonzero, since otherwise the three product modes $0,2,4$ up to common row factors are impossible. Scale $T(t)$ to $1+ut$. The determinant vanishes identically, having degree at most four and six distinct roots. A nonzero symmetric rank-one polynomial matrix of degree at most two either has constant projective image or is of the form
$$
                  P(t)=(v_0+t v_1)(v_0+t v_1)^{\mathsf T}
$$
with independent constant vectors. Indeed use a primitive polynomial column in its generic image. Its symmetric square has relatively prime entries, so the scalar multiplier is polynomial. A nonconstant primitive column must then have degree one and the scalar is constant.

Contract both slots with $(1,-t^2)$. For constant projective image $P(t)=S(t)vv^{\mathsf T}$ this gives
$$
    S(t)(v_1'-t^2 v_2')^2=(1+ut)(w_1-t^2w_2)^2\pmod {t^6-1}
$$
where $v=(v_1',v_2')$ and $\deg S\le2$. Comparing the odd powers gives proportionality of $v$ and $w$, impossible since $\lambda_t$ never vanishes and the $R_t$ span two dimensions.

In the nonconstant case the same contraction gives a polynomial of degree at most three taking values
$$
                  \epsilon_t \sqrt{1+ut}\,(w_1-t^2w_2),
                      \qquad \epsilon_t\in\{1,-1\}.
$$
Put $A_i=\sum_{t^6=1} t^i\epsilon_t\sqrt{1+ut}$. The two missing modes imply $A_1 w_1-A_3 w_2=A_2 w_1-A_4 w_2=0$. But $A_2 A_3-A_1 A_4$ is nonzero for general $u$. In the expansion, the coefficient of the product of the radicals at distinct $t,v$, up to sign, is $-tv(t+v)(t-v)^2$. It is nonzero for nonopposite roots. These products are independent over $\mathbb C(u)$ since the six linear factors have independent square classes by their distinct simple zeros. This already suffices for general pole points. In fact the [exact replay](cyclic_surface_products.py) multiplies all 64 determinants using the pair coefficients above and the six square relations. It gives
$$
          \prod_{\epsilon}(A_2A_3-A_1A_4)=2^{64}3^{56}u^{64},
$$
so no extra nonzero slope is exceptional. This contradiction finishes both vertex pencils.

## 5. The pencils through A and B

Here the pole projection is fixed by $g$. Use the products in $\mathcal B(2F)$ directly, without the tangent section. Weight three or higher on $g$ would give
$$
             z-8+n+(r+2-a)/3\ge 3r .
$$
But the first inequality in (6) combined with (3) gives $29z+55n\le72r+104$, incompatible even for $a=2$. Hence the product matrices again have degree at most two.

### The forced mode at 04

Use the three columns in the table at $04$, scaled to $R_t=(1,t,t^3)$ after absorbing $t$ in $\lambda_t$. Now $T(t)=1$ in (5). These six vectors $v_t$ span exactly two dimensions since the $R_t$ span three and the products have the bound in Section 2. The same degree argument as in Section 4 applies to all two-row minors, so $P(t)=(v_0+t v_1)(v_0+t v_1)^{\mathsf T}$ for independent vectors. Choose a linear functional $L$ killing their plane with $L(w)=1$, possible since $w$ cannot be in that plane. Thus
$$
     L(R_t)\ne0,\qquad
     L(R_t)w-R_t =\epsilon_t L(R_t)(v_0+t v_1).
$$
In the functions on the six roots, $\epsilon_t L(R_t)$ and its product with $t$ both belong to $\langle1,t,t^3\rangle$ by taking coordinates in this basis of the plane. Hence $\epsilon_t L(R_t)$ is constant, so $L(R_t)^2$ is constant. Writing $L(R_t)=x+yt+ut^3$ gives $y=0$ and $xu=0$. The coefficient of $t^3$ in the displayed vector equation gives $uw=(0,0,1)$, hence $x=0$. The square of the second entry of $v_t$ is therefore a nonzero multiple of $t^2$.

Let $s_2$ be the weight-two projection for $g$ of the product in $\mathcal B(2F)$ from squaring input $210102$. It is nonzero. It vanishes doubly above $C$, and also at all $216(6-n)$ selected mixed nodes because that input has no other arithmetic hit and the other branch cannot contribute there. At the fixed set over $CD$ it vanishes at least twice by its weight. This counts the order in $\mathcal B(2F)$ even if a point is on the pole fiber. For $p=A,B$ the projection is $g$-invariant, so a local equation pulled back from the base gives fiber weight zero on the pole factor. These sets are all $G$-invariant. Degree gives
$$
             z\ge (5r+a+64)/3-3n.                                     \tag{9}
$$
Consequently $l>1$, since otherwise the first inequality of (6) would give $3r+3a+192-12n\le124$.

### Removing the pole

Multiply $s_2$ by the tangent section $T$ as before. This has $g$-weight two. For a nonzero simultaneous component of $h$-weight $k$, (8) gives $m_C+m_D\ge7-k$ as in Section 4. If $k\ge2$ then $kl+7-k\ge 2l+5$. Including the zeros at the selected mixed nodes gives
$$
 z-8+n+r+2-a\ge2r+2l+5+2(6-n),\qquad
 z\ge r+2l+a+23-3n .
$$
Adding $7/2$ times this last bound to $3/2$ times (9) gives
$$
                5z\ge6r+7l+4a+225/2-15n .
$$
The last inequality of (6) would require $6n-4a\ge47/2$, whereas (4) gives at most 20. Thus $Ts_2$ has only weights zero and one for $h$.

Divide off the forced double zeros of $s_2$ over $CD,C$ and at the selected mixed nodes, regarding it as a meromorphic section $s'$ of the resulting bundle $\mathcal B'$ with poles at most $2F$. Its normalized degree as a bundle **before** twisting by $2F$ is
$$
                        z-2r-22+3n<0
$$
by (7). Dividing by the canonical sections of these invariant divisors preserves the two $h$-weights of $Ts'$ in the induced linearization.

On the plane sextic let $x$ denote the coordinate scaled by $h$ and $y,z'$ the others. Write the pole point $P_0=[a_0:b_0:c_0]$. Its tangent $T=a_0^5 x+b_0^5 y+c_0^5 z'$ has contact exactly two at a general point. This follows by restricting the quadratic term there, or from the nonzero Hessian when the three coordinates are nonzero. For general $P_0$ the tangent misses the six points $x=0$. Choose any residual point $P_1$ of the tangent section. No other point in its $h$ orbit lies on this tangent, and that orbit is disjoint from the orbit of $P_0$.

Write $F_1$ for the entire fiber on $C_*$ over $P_1$. On its six translates identify bundles by the action. Both $T$ and $Ts'$ have values affine in $\zeta^i$ on $h^i F_1$, since each has only weights zero and one. Both vanish at $i=0$ and $T$ is nowhere zero for $1\le i\le5$. Their quotient thus takes equal values at all five nonidentity translates. This holds on the scheme fiber, since modulo the ideal of $F_1$ both affine expressions have constant term equal to minus their linear coefficient. Thus $h^*s'-s'$ has zeros on $h^i F_1$ for $1\le i\le4$, of total degree at least $4\deg(F|_{C_*})$, and poles of degree at most the same. The negative degree of $\mathcal B'$ forces $h^*s'=s'$. The potential pole fiber and its translate are disjoint, so $s'$ is holomorphic. This contradicts negative degree and nonvanishing.

## Replay and scope

After the [stabilizer replay](cyclic-surface-stabilizer.md#replay) run from the repository root

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B research/cyclic-triple-residual/cyclic_surface_products.py
~~~

The replay checks the oriented hits, action and Fourier arithmetic, polynomial identities and weighted inequalities. The geometric steps, including the bundle identifications, the log canonical pair and the argument on scheme fibers, have also been checked in a separate reading. The geometric argument is for review. This note and the replay were prepared with OpenAI Codex assistance.

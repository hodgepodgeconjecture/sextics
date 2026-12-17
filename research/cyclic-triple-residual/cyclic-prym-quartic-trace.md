# A fixed quartic and one value of a trace

**Criterion for review at the fixed member.** Let $B$ be a smooth projective model of the [frame threefold](cyclic-prym-frame-product.md) and use its prescribed form $\Omega=(v_0x_1+v_1x_0)\sigma$. One can fix the target of the [two linear systems](cyclic-prym-trace-bundle.md) once and for all. The first solution is automatic. The unknowns are an algebraic frame over that target and **four functions of bounded pole order with one linear relation**. The final test is a scalar, obtainable by evaluating at a single general point.

The [construction at five](cyclic-prym-quartic-five.md) gives a nonzero trace in a degeneration with this same target. We do not have a lift or a protected certificate. Prepared with OpenAI Codex assistance.

## The fixed field test

Take $E\colon y^2=x^3+1$ with origin $O$ at infinity, $L=\mathcal O_E(4O)$ and $s=(1,x,y,x^2)^t$. The quartic incidence
$$
 D=\{(h,P)\in\mathbb P^3\times E\mid h^t s(P)=0\}
      \xrightarrow{\ p,\ q\ }\mathbb P^3,\ E
$$
has fibers $\mathbb P^2$ over $E$. Over $\mathbb P^3$ it is finite flat of degree four since each $h$ cuts out a divisor of length four. Write $H=p^*\mathcal O(1)$. In the chart $h_0=1$ use
$$
  K=\mathbb C(h_1,h_2,h_3),\quad
  K_D=K(x,y),\quad S=1+h_1x+h_2y+h_3x^2=0,\quad
  S_\eta=h_1y+\tfrac32h_2x^2+2h_3xy .
$$
The last expression differentiates $S$ on $E$ using $\eta=dx/y$ as unit differential.

Take any finite extension $M/K_D$ and any embedding of $\mathbb C(B)$ over $\mathbb C$ into $M$. Equivalently choose a generic point of the specified frame component with coordinates in $M$ and transcendence degree three over $\mathbb C$. The framing variables and the $h_i$ of this note are separate. Write the resulting three-form on $M$ as
$$
                \Omega_M=R\,dh_1\wedge dh_2\wedge dh_3 .
$$
Look for $c_0,c_1,c_2,c_3\in M$ such that

* $c_0+h_1c_1+h_2c_2+h_3c_3=0$,
* in the monic characteristic polynomial of **each** $c_i$ over $K$, the coefficient in position $j$ after the leading term belongs to $\mathbb C[h_1,h_2,h_3]$ and has total degree at most $3j$,
* the following expression is nonzero.
$$
             \boxed{\qquad S_\eta\,\operatorname{Tr}_{M/K_D}(R c_0)
                               \ne 0 .\qquad}                         \tag{1}
$$

Under the first two conditions the left side is constant. In particular a verified nonzero value at one point where the expression is defined suffices. For a fixed extension and embedding, both conditions on the $c_i$ describe a linear space. **Existence of such data is equivalent to existence of the protected certificate.** The degrees of the extension and of the frame entries are free. One may replace $M$ by the compositum of the two indicated function fields in $M$. Indeed take the trace of the $c_i$ to the compositum. It preserves (1) and regularity as sections, as explained below.

## Why the trace is one scalar

On the normalization of $\mathbb P^3$ in $M$, the characteristic polynomial condition says precisely that $c_i$ is a regular section of $3H$. On the standard affine chart at $h_j$ one needs integrality of $c_i/h_j^3$ in the $h_0=1$ notation. For integral entries all the coefficients are integral by taking elementary symmetric functions of the conjugates, and the base charts are normal. In the other direction the degree bounds give a monic equation on every chart by homogenization. The same description holds on a smooth model mapping to the normalization, by normality and proper birational pushforward. This explains also the assertion about intermediate traces.

Resolve the maps from the normalization to obtain a smooth projective $Y$ with morphisms
$$
                     r\colon Y\to B,\qquad a\colon Y\to D .
$$
Both are dominant generically finite. The second already exists before resolution by integrality, since $D$ is finite and normal over $\mathbb P^3$. The four sections now define a section $c$ of $a^*\mathcal V$ with
$$
       \mathcal V=p^*\Omega^1_{\mathbb P^3}(4)
           =\bigwedge^2 p^*T_{\mathbb P^3}
           =\ker\big(\mathcal O_D(3H)^4\xrightarrow{h^t}\mathcal O_D(4H)\big).
$$
Fix the standard determinant on the four homogeneous coordinates. The top-form trace
$$
       a_*(r^*\Omega\,c)\in H^0(D,\omega_D\otimes\mathcal V)           \tag{2}
$$
is regular by trace on top forms, applied in bundle frames. By adjunction using $\eta$,
$\omega_D=\mathcal O_D(-3H)\otimes q^*L$. Thus (2) is a tuple of sections of $q^*L$ killed by $h^t$. Every entry comes from $E$, since the fibers of $q$ are planes. A covector killing every $h$ in the plane over $P$ is proportional to $s(P)$. The ratio is regular since the four components of $s$ have no common zero. Hence (2) equals a **constant times $s$**.

Locally adjunction uses $(dh_1\wedge dh_2\wedge dh_3)/S_\eta$ as generator, up to the common choice of sign. This gives (1) from entry zero. In fact the traces with the other three entries are the same scalar times $x,y,x^2$ after multiplication by $S_\eta$.

## Why this scalar tests the pairing

Let $\nu=p^*c_1(\mathcal O(1))$ with values in $p^*\Omega^1_{\mathbb P^3}$. For $0\ne u_E\in H^1(E,\mathcal O_E)$ consider
$$
    \int_Y r^*\Omega \smile (qa)^*u_E \smile
                       \iota_c\, a^*(\nu\wedge\nu).                   \tag{3}
$$
The integral denotes Serre trace. By the projection formula this depends on (2) via pairing on $D$ with $q^*u_E$ and $\nu\wedge\nu$. This computation also follows by integrating over the finite étale locus of $a$, as in the [trace calculation](cyclic-prym-trace-bundle.md#trace-and-interpolation).

The resulting functional on the one-dimensional space of (2) is nonzero. Indeed $dp$ identifies the relative tangent bundle $T_{D/E}$ with the plane subbundle of $p^*T_{\mathbb P^3}$ cut out by $s$. The line
$$
         \bigwedge^2 T_{D/E}=\mathcal O_D(3H)\otimes q^*L^{-1}
                    \ \subset\ \mathcal V                           \tag{4}
$$
is included by multiplication by $s$, up to the fixed determinant convention. Tensoring it by $\omega_D$ gives $q^*\omega_E$. Consequently the generator of (2) pairs, up to a nonzero constant, by integrating the square of the hyperplane class on each plane and then pairing $u_E$ with $\eta$. The first integral is one and the second is nonzero. Thus (1) is exactly nonvanishing of (3). The [wedge criterion](cyclic-prym-wedge.md) proves sufficiency.

## Every witness admits this one quartic

First split the plane bundle after an isogeny. Via the group law identify $|4O|$ with the space of degree-four effective divisors of sum zero. With one point $P$ marked, the residual divisor of degree three has sum $-P$, including when $P$ occurs more than once. After $P=-3z$, subtracting $z$ from each of the three residual points identifies these divisors with $|3O|$. This gives a finite étale map
$$
        \mu\colon E\times\mathbb P^2\longrightarrow D,\qquad
        (z,C)\longmapsto\big((-3z)+(C+z),\,-3z\big),                \tag{5}
$$
of degree nine. Parentheses in the first entry denote effective divisors, and $C+z$ translates each point of $C$. The identification is regular in families by addition and subtraction of a marked Cartier subdivisor on a smooth curve. The hyperplane class pulls back to
$$
                \mu^*H=\mathcal O_E(12O)\boxtimes\mathcal O(1).
$$
Indeed the condition that the degree-four divisor contain $O$ is the sum of the condition $-3z=O$ and the incidence $-z\in C$. The first has line bundle $\mathcal O_E(9O)$ since the sum of the three-torsion subgroup is zero. The second has bidegree $(3O,1)$. The relative anticanonical line (4) pulls back to the plane's $\mathcal O(3)$.

Suppose a certificate exists. By the [elliptic pairing criterion](cyclic-prym-wedge.md#recovering-a-map-on-the-same-threefold) take a smooth projective $Y$ with maps $r\colon Y\to B$ dominant generically finite and $e\colon Y\to E$ such that $r^*\Omega\smile e^*u_E$ pairs nontrivially with some $v\in H^2(Y,\mathcal O_Y)$.

One can arrange a **finite** map $(e,\pi)\colon Y\to E\times\mathbb P^2$ after blowing up points. Use three general sections of the square of a very ample bundle $A$ on $Y$. Their common zeros are finitely many reduced points in distinct fibers of $e$. Indeed the locus of distinct ordered pairs in the same fiber has dimension at most five, while vanishing at such a pair imposes six independent conditions on the triple of sections. Transversality at the points follows by very ampleness. Blow them up and use the resulting plane map $\pi$. On every exceptional plane this is an isomorphism. Any other integral curve contracted by $e$ has image meeting at most one base point. Its degree for $\pi^*\mathcal O(1)$ is at least twice its original $A$-degree minus its multiplicity at that point, hence positive by intersecting with a hyperplane through the point. This proves finiteness by properness. The nonzero pairing is preserved by pullback.

For $n\ge1$ use $a_n=\mu\circ([n]e,\pi^{[n^2]})$, where the plane coordinates are raised to the $n^2$-th power. These maps are finite, $qa_n=[-3n]e$ and $a_n^*H=n^2 a_1^*H$ in additive notation. For the last assertion use $[n]^*\mathcal O_E(O)=\mathcal O_E(n^2O)$. The first class is scaled by $-3n$. The line bundle $a_1^*H$ is ample. By Serre vanishing and the [two Euler connecting maps](cyclic-prym-trace-bundle.md#existence-in-the-reverse-direction), for sufficiently large $n$ the classes $\iota_c a_n^*(\nu\wedge\nu)$ exhaust $H^2(Y,\mathcal O_Y)$. Taking one representing $v$ proves necessity.

## Two ways to search

One may impose $c=g\,s$ with $g$ a section of the pullback of (4). Over (5) this just uses $g$ of plane degree three. If one has a map to $E\times S$ for a surface $S$ finite over the plane, the test asks for a nonzero weighted trace of the top form. In this case $g$ can be supplied by the surface. The [special-fiber example](cyclic-prym-quartic-five.md) does this by interpolation at one point.

In general all four entries are available. The assertion that their **trace** lies in (4) does not require $c$ itself to lie there. In fact on a proper model over $E\times\mathbb P^2$ with connected geometric generic fiber over the plane, a section of the pulled back plane $\mathcal O(3)$ comes just from the plane, by Stein factorization in characteristic zero. Such sections give zero since the unweighted trace of a regular top form to $E\times\mathbb P^2$ is zero. This is a reason to allow all syzygies in the search.

The [Euler replay](cyclic-prym-trace-bundle.md#verification) checks the connecting maps. The [special-fiber replay](cyclic-prym-quartic-five.md#verification) includes the affine adjunction and trace tests. The equivalence and geometric arguments require mathematical review.

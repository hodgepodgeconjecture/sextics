# Components of curve fibers defined by four forms

**Fixed-member theorem for review.** On the [sextic fourfold](../../data/cyclic-triple-residual/instance.rec) $X$ let $Q_0,\ldots,Q_3$ be four forms of the same degree $h>0$ with **finite curvilinear** common zero scheme on $X$. This includes reduced base points. Consider the map
$$
                       Q\colon X\dashrightarrow\mathbb P^3.
$$
No family of components of curve fibers of $Q$, even after a finite change of parameter surface, has nonzero [protected cylinder](cyclic-prym-intersections.md). In particular this holds for projection from **any line** in $\mathbb P^5$, including by a separate argument a line lying on $X$.

Here is a more geometric statement.

* Over the generic point of every integral surface of degree $d\ge7$ in $\mathbb P^3$ the curve is geometrically integral.
* For $d=6$ and $h\ge2$, a splitting has exactly two integral components over the geometric generic point. Both have arithmetic genus one and degree $3h^3$.

This concerns forms coming from the parameter surface. It leaves open other holomorphic two-forms on a resolution of the total threefold, and systems with more complicated base schemes. Prepared with OpenAI Codex assistance.

## The graph and the base points

Write $H$ for the hyperplane class. The graph $W\subset X\times\mathbb P^3$ is cut by the condition $Q(x)\in\langle z\rangle$, where $z$ is the parameter, using the rank-three tautological quotient bundle twisted by $\mathcal O_X(h)$. Each fiber is a complete intersection of three degree-$h$ equations on $X$. Indeed it is nonempty and any component of dimension at least two would meet the remaining degree-$h$ equation in positive dimension. The graph is a local complete intersection, pure of dimension four, and the part over the base points has dimension only three. Thus these equations give the integral graph, since away from the base points it is isomorphic to an open of $X$. Write $\pi$ and $q$ for the projections to $X$ and $\mathbb P^3$.

Fix an integral surface $B$ of degree $d\ge2$ with equation $\Phi$. At any base point $P$, the differential of the four forms in a trivialization has rank at least three, precisely the curvilinear hypothesis. After projecting modulo the parameter line the rank is three outside at most a plane in parameter space. Thus the general fiber over $B$ is smooth at **every** base point, and $W$ is smooth there too. Every geometric component of the fiber meets a base point by ampleness of $\mathcal O_X(h)$ and the remaining equation. Consequently the fiber is reduced and each geometric component is defined over the generic field of $B$. Indeed a component through a given base point is unique there and fixed by Galois. The complete intersection has no embedded points.

Write
$$
             \operatorname{div}_X\Phi(Q)=\sum_i D_i,\qquad
             D_i\sim n_i H,\qquad \sum_i n_i=hd .
$$
Here the $D_i$ are the distinct primes, one for each generic component $C_i$. This follows since all fibers on the graph have dimension one, the inverse image of $B$ has no threefold component above a base point, and the generic fiber is reduced. We use $\operatorname{Pic}(X)=\mathbb Z H$ by weak Lefschetz.

A given base point $P$ belongs to **exactly one** $D_i$. In fact if it belongs to $D_i$, the strict transform in $W$ meets the exceptional fiber over $P$ in dimension at least two. To see this, the graph is the blowup of the base ideal, which becomes invertible, and the strict transform maps properly onto $D_i$. The intersection is therefore a nonempty divisor on that transform near $P$. Its support lies in $\{P\}\times B$, so it fills this surface. Thus $C_i$ passes through $P$, which specifies $i$ uniquely.

## Two numerical identities

Let $a_i=H\cdot C_i$ and let $g_i$ be its arithmetic genus. Then
$$
          d a_i=6 h^2 n_i,\qquad
          2g_i-2=\big(n_i+(3-d)h\big)a_i.                         \tag{1}
$$
For the first equality cut $D_i$ by the two equations of a general line in parameter space, pulled back by $Q$. The one-cycle consists of $d$ fibers of the indicated component, with no curve in the base locus. Taking its degree gives the result.

For the second equality let $E$ be cut out by the pulled-back base ideal on $W$, with its scheme multiplicities. We have $\pi^*(hH)-E=q^*\mathcal O(1)$ in additive notation. Near the generic fiber $C_i$, the strict transform $\widetilde D_i$ is Cartier with class
$$
                           \pi^*(n_iH)-dE .
$$
Indeed at a base point on $C_i$ the other factors of $\Phi(Q)$ are units on $X$. On the graph the total equation is a local generator of the base ideal raised to $d$, times the parameter equation $\Phi(z)$ in local frames. Only the component through that point occurs locally over the generic point of $B$. Off the exceptional divisor we just use the Cartier divisor $D_i$.

Adjunction in $X\times\mathbb P^3$ gives $\omega_W$ of degree $3h a_i$ on $C_i$ since $K_X=0$ and parameter line bundles have degree zero there. Apply adjunction again to $\widetilde D_i$ near this fiber. Passing to the generic fiber over $B$ removes only a line from the base. This proves (1) for the dualizing bundle, without a smoothness assumption away from the base points.

## The degree bound

Every $a_i\ge2$. A degree-one component would be a line, and distinct general parameters give distinct lines since the common base is finite. This contradicts the [line dimension theorem](cyclic-line-dimension.md).

In a splitting choose $n_i$ minimal, hence $n_i\le hd/2$. As $g_i\ge0$, (1) gives
$$
                             (d-6) h a_i\le4.
$$
If $d\ge7$, the possibilities are
$$
        (h,d,a_i)=(1,7,2),(1,7,3),(1,7,4),(1,8,2),(2,7,2).
$$
In each case $6h^2$ fails to divide $d a_i$. This proves integrality in that range. If $d=6$ and $h\ge2$, then $a_i=h^2 n_i\ge4$, so (1) forces $n_i\ge3h$. Equality holds for both components, giving the genus and degree asserted.

## Projection from a line contained in the fourfold

Let $L\subset X$ be a line, and use the planes through $L$, parametrized by $\mathbb P^3$. No plane lies in $X$ by the line dimension theorem. Over any integral surface in the parameter space the generic plane curve consists of $L$ and a residual quintic without $L$ as a component. Indeed for multiplicity at least two the directional derivative of $F$ along the extra plane direction must vanish identically on $L$. The four such derivative sections have no common zero on $L$ by smoothness, so span at least two dimensions in $H^0(L,\mathcal O(5))$. The exceptional parameters have dimension at most one.

We claim that the residual quintic has only one prime over the generic field. Otherwise take the swept-out prime divisors $D_i\sim n_i H$ on $X$ corresponding to the different primes. Restrict to a general sextic surface $S$ cut out by a three-space through $L$, equivalently by a general line in parameter space. This surface is smooth by Bertini off $L$ and by the absence of common zeros for two general directional derivatives on $L$. The residual plane sections give a morphism $S\to\mathbb P^1$ with fiber class $H-L$. Indeed a base point after removing $L$ would be a common zero of those derivatives. We have $L^2=-4$ on $S$ by adjunction.

Write $D_i|_S=b_i L+Z_i$ with $Z_i$ effective vertical for this pencil. Intersecting with $H-L$ yields $5n_i=5b_i$, so $Z_i\sim n_i(H-L)$. Hence all pairwise intersections $Z_i Z_j$ vanish. For a general parameter line the different $Z_i$ have no common components and together cover every residual quintic over the intersection with the parameter surface. Each $Z_i$ meets each of these fibers, by generic flatness after shrinking the surface. This is impossible since every plane quintic is connected. The claim follows.

The prime degree five now implies that a multiple or geometrically split residual curve would consist geometrically of lines with multiplicities allowed. Again these would supply at least a surface of lines. Thus the residual quintic is geometrically integral.

## Passing to a correspondence

Take a smooth projective parameter surface with a generically finite rational map to $B$. Work one irreducible correspondence at a time. Over images of dimension below two the moving curves sweep out at most a surface, giving zero by differential rank. Components over a proper subset of the parameter surface have zero action on holomorphic two-forms.

For finite curvilinear base and $2\le d\le6$, all generic components are defined over the field of $B$ by the base point argument. Thus each family acts on holomorphic two-forms through a resolution of $B$ by trace, using the closure of the generic component there. This remains valid after resolving rational maps and taking further generically finite covers by push-pull. The resolution has at most $\binom{d-1}{3}\le10$ holomorphic two-forms by adjunction and canonical trace into the dualizing sheaf. This is too few by the [rank-67 theorem](cyclic-prym-single.md).

For $d=1$ the argument at base points can fail for a nonreduced curvilinear base. Change parameter coordinates so that $B$ is given by the last coordinate. Each prime in $Q_3=0$ on $X$ has class $nH$ with $n\le h$. On that prime the other three forms have finite curvilinear common zero scheme since this is a subscheme of the original base scheme. The [trace bound](cyclic-prym-trace-jets.md) would require $n\ge6h$ for a contributing family. This excludes the exceptional planes too.

For $d\ge7$ only the entire complete intersection occurs. Its cycle acts trivially on holomorphic two-forms. Indeed over the parameter surface it is given generically by the zero section formula for the rank-three bundle used for $W$, after resolving the map to $\mathbb P^3$. Its top Chern class uses only hyperplane classes on $X$. For a line $L\subset X$ the whole plane section acts trivially by the same argument, and the constant line has zero action. This proves the asserted vanishing.

The argument is geometric. The small divisibility and degree bounds are checked in the [trace replay](cyclic_prym_trace_jets.py). See also its discussion of the hypotheses in the parameter-plane case.

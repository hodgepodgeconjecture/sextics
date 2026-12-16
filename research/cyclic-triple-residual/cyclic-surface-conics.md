# Conics over the arithmetic plane

**Result for review.** On $F=F_0+sS+tB$ as in the [arithmetic reduction](cyclic-two-parameter-simplicity.md), no algebraic family of conics dominating the base gives a nonzero cylinder on **any of the 41 first-layer labels**. This includes finite extensions of the base, arbitrary limiting planes, smooth, reducible and doubled special conics. It is a trace theorem. It does not classify the dimension of the conic scheme or exclude families confined to the [fixed member](../../data/cyclic-triple-residual/instance.rec).

The [earlier conic calculation](cyclic-conic-slices.md) tested 5,292 special points at five on the fixed member. Here we work in characteristic zero and use the [specialization and rank theorem](cyclic-surface-test.md) at **Fermat**. The new ingredient is the first-layer label
$$
                         m=010320,\qquad Z^m=v x^3y^2 .
$$
This is one of the 41, although it differs from the protected numerator. If one label works on a moving surface over the base, this one must survive on some parameter component over Fermat. We show that on every such component its trace is forced to be zero by the 67 vanishing tests. The [replay](cyclic_surface_conics.py) checks all monomial lists and small polynomial identities.

## 1. Setup

Use record order $u,v,T,x,y,w$. Write $\mathcal E$ for the 67 degree-six box labels of numerator weights $(0,0,0),(1,0,0)$, and $\mathcal P$ for the 67 of weights $(0,0,1),(1,0,1)$. Call them even and protected respectively for this note, including the conjugate in each list. On every resolved parameter component in the limit, the cylinder is zero on $\mathcal E$. We can pass to a generically finite cover to choose a component or order the lines, always testing the sum of the cycles.

A smooth conic specializes in the projective bundle of plane quadrics over the Grassmannian of planes. Containment in the family of hypersurfaces is closed. This gives a proper parameter space and a flat family through the possible degenerations. The same space handles intersecting pairs and plane double lines. For any family through this parameter space, components mapping into a curve or point give zero on two-forms. Otherwise its general cycle is a smooth conic, two intersecting lines or twice a line. Work on a dense open of a resolved surface throughout. Equality of holomorphic forms can be checked there.

## 2. Smooth conics

Fix two parameter tangent vectors at a general smooth member $C$. By the [normal pairing](../../docs/03-geometric-support.md#two-forms-on-curve-families), the evaluated trace is a linear functional $K$ on $H^0(C,\mathcal O_C(6))$ applied to the restricted sextic. It kills all restrictions from $\mathcal E$ and all monomials containing a fifth power. The latter are Fermat Jacobian terms, whose normal lifts come from linear vector fields on projective space. In particular, writing $H_d$ for binary forms in $x,y$, it kills
$$
           H_6,\quad v^2 H_4,\quad vT H_4,\quad uvw H_3,\quad
                     w^3 H_3,\quad vx^5,\quad vy^5 .                \tag{1}
$$
These are identities of sections along the actual conic.

Suppose $K(vx^3 y^2)\ne0$. If $x,y$ are dependent, the test follows from a fifth power. If they are independent and $v$ belongs to their span, use $H_6$. Hence $v,x,y$ are coordinates of the conic plane. On binary quintics set
$$
                              \nu(h)=K(vh).
$$
This functional is nonzero and kills $x^5,y^5$. It cannot vanish on $L H_4$ for any nonzero binary linear form $L$, since the quotient in degree five is evaluation at its root. It can annihilate $Q H_3$ for **at most one projective binary quadratic** $Q$. Indeed two coprime quadrics already span degree five with their multiples by cubics. Two distinct quadrics sharing a linear factor span its multiples.

Write the conic as $c v^2+vL+Q=0$. Multiplying by $H_4$ and using (1) shows that $L=0$. Smoothness then gives
$$
                    v^2=r(x,y)\quad\text{with $r$ squarefree}.
$$
Writing $T=c'v+L'$ and using $vT H_4$ shows $L'=0$ as well. These equations hold at a general parameter under the supposition of a nonzero trace, since nonvanishing is open.

### Mixed coordinates

Call a coordinate mixed if its expression has both a nonzero $v$ term and a nonzero binary linear term. For $u=a(v+U)$ with $a\ne0$, the coefficient of $v$ in $u^6$ modulo $v^2-r$ is
$$
                  2a^6 P(U),\qquad P(U)=3U^5+10U^3r+3Ur^2 .
$$
This is nonzero when $U\ne0$, since $r/U^2$ is nonconstant. Thus the Fermat equation forbids precisely one mixed coordinate among $u,w$.

Suppose both are mixed, $u=a(v+U),\ w=b(v+W)$. The last two cubic tests of (1), subtracting their binary even parts, show that $\nu$ kills the cubic multiples of both
$$
                             UW+r,\qquad 3W^2+r.
$$
The second is nonzero. Therefore $UW+r=k(3W^2+r)$ for some scalar $k$, allowing zero. If $W$ does not divide $r$, reduction modulo $W$ gives $k=1$ and $U=3W$. Otherwise reduce the odd Fermat identity $a^6P(U)+b^6P(W)=0$ modulo $W$, obtaining $W\mid U$. Comparison of the coefficients of $W^2,r$ gives $U=3W$ again. But $P(3W),P(W)$ are independent by their coefficients of $W^5,W^3r,Wr^2$. This contradicts the odd identity.

### Pure coordinates

Now $u,w$ are each binary or a multiple of $v$. If a coordinate vanishes identically on all the curves of the component, its reflection fixes the cycles. For an absent $u,T$ or $w$ it negates the residue of $m$ by the volume factor, giving zero. The three coordinates in $m$ are already independent.

If precisely one of $u,w$ is proportional to $v$, the equation becomes
$$
                      c'' r^3 + x^6+y^6+H^6=0
$$
for one linear form $H$. If $c''=0$, the squarefree $x^6+y^6$ would be a sixth power up to scalar. Otherwise the third partials of $r^3$ span four dimensions, by taking $r$ to $xy$, whereas the three sixth powers give at most three. This is impossible.

In the remaining cases negate $v,T$ and also $u,w$ if both are proportional to $v$. This is a **single fixed Fermat symmetry** on the general curves of the component, with determinant one. It preserves every such conic by $v^2=r$ and negates $vx^3 y^2$. The trace therefore vanishes. This last step uses an actual family, since a symmetry preserving one curve need not fix arbitrary Hilbert tangent vectors. We have proved the smooth case.

## 3. Lines and singular conics

A line on the Fermat sextic has six coordinates that are binary linear forms. Sixth powers of at most six pairwise nonproportional linear forms are independent by the Vandermonde determinant. Group the nonzero coordinates by their projective linear forms. The sum of the sixth powers within each block must vanish, so every block has size at least two. Three blocks give a line in one of finitely many fixed planes, each with line space $\mathbb P^2$, hence zero two-form. Two blocks using fewer than six slots have at most one parameter. It remains to use a partition $I,J$ of all six slots with sizes $2,4$ or $3,3$. Take the smaller block first and require index zero in the first block in a tie.

The line joins a point $a$ of the Fermat sextic on $I$ to a point $b$ of that on $J$, with coordinates $\lambda a,\mu b$. For size two fix one of the six possible points. The other parameters give a smooth projective surface, either the Fermat sextic surface or a product of two Fermat sextic curves. The normal evaluation has rank two at a general point on a general line, since the endpoint motions are independent modulo the two endpoint vectors. Every monomial restricts nontrivially.

For a family dominating one such surface, a degree-six box label $n$ has nonzero trace exactly when
$$
                               \sum_{i\in I} n_i=6-|I|.              \tag{2}
$$
Indeed lift the normal variation using one nonzero coordinate on each side, with denominators proportional to $\lambda^5,\mu^5$. In adjunction use the two endpoint columns for the affine tangent space of the line and two parameter derivatives. Together with the two slots used for the lifts, the determinant separates into the endpoint determinants. They are nonzero since each endpoint and its tangent columns span its cone tangent hyperplane and the chosen coordinate vector is transverse. The parameter columns supply $\lambda^{|I|-2}\mu^{|J|-2}$. The trace in $H^1(\mathbb P^1,\mathcal O(-2))$ picks $\lambda^4\mu^4$ in the numerator. This gives (2), and for two active labels the ratio of the forms is the ratio of their endpoint monomials. This computation is compatible with generically finite changes of parameter surface.

For each of the 25 partitions form the subset of $\mathcal E$ satisfying (2). These 25 sets are distinct. Only $012|345$ gives the empty set, and $m$ is inactive there. Thus a doubled line cannot contribute to $m$. For two lines, if one contributes to $m$, it has a nonempty even set, so the other must dominate a line surface and have the same even set to cancel every one of its nonzero entries. They therefore have the same partition.

Two such lines meeting must have one endpoint in common, by projection to the two blocks. For each possible first block the table gives active even labels agreeing with $m$ on the indicated block.

| $I$ | Even set size | Agrees on $I$ | Agrees on $J$ |
|---|---:|---|---|
| 13 | 7 | 011310 | 000420 |
| 014 | 15 | 011220 | 000330 |
| 023 | 14 | 000303 | 011220 |
| 035 | 16 | 000330 | 110121 |

Choose the column agreeing on the **varying** endpoint between the two lines. The ratio of the $m$ trace to this even trace depends only on their common endpoint, so it is the same for both. Cancellation of that even trace forces cancellation for $m$. This proves the remaining cases. The replay finds twelve labels forced to vanish by this endpoint argument, eight of them in the original 41.

## 4. Consequences

Every component gives zero on $m$. This contradicts joint injectivity on $\mathcal P$ from the [specialization test](cyclic-surface-test.md#5-degenerating-the-surface) if **any** protected trace is generically nonzero. The result applies even if all limiting conics are singular and a finite cover is needed to separate their components. No assumption on the ramification of the map to the arithmetic plane is made.

A separate check illustrates the same vanishing criterion at the [Veronese seeds](cyclic-veronese.md#the-curves-and-their-two-form). At general $p,q$ the Čech coefficient is nonzero exactly when the three ternary exponents after substitution permute $(8,2,2)$. Of the 720 assignments, 588 detect labels in both sets, 60 only in $\mathcal E$, and 72 in neither. Thus a surface component parametrizing just one such general Veronese family cannot contribute to the rank while killing $\mathcal E$. This does not exclude cancellation between distinct curve summands or other specializations.

## Replay

Use Python, NumPy, SymPy and a C++17 compiler from the repository root, with assertions enabled.

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in two_parameter_simplicity surface_periods veronese surface_conics; do
    python "$d/cyclic_$t.py" || exit 1
done
~~~

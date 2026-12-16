# The compact line correspondence on the reduction at five

**Result for review.** Let $X_5$ be the Fermat reduction of the [fixed sextic](../../data/cyclic-triple-residual/instance.rec). On the [surface of lines](cyclic-prym-frame-surface.md#a-chart-near-a-triple-cubic) take the compact cycle with **all** components and the multiplicities specified below. Take pairs of points on each line and push to $X_5\times X_5$. On the primitive fourth cohomology the resulting correspondence acts by
$$
                            \boxed{-360\,\mathrm{id}}.                \tag{1}
$$
This is independent of the [coherent rank test](cyclic-prym-line-trace.md), which used just one component. Here we compute a cycle class, including the contribution of the diagonal. In particular every one of the 372 protected primitive characters occurs in the calculation.

A combination of diagonal translates over the same parameter has an explicit test for lifting its pair correspondence. A nonzero cylinder from a lifting family would suffice for the protected problem. A lift of a four-cycle on the square **alone** does not suffice. The distinction and the role of boundary components are described below.

## The marked surface with its multiplicities

Work over $\overline{\mathbb F}_5$. Write $F$ for the variety of lines in $X_5$, $S$ for its tautological bundle of rank two, $H=c_1(S^\vee)$ and $c=c_2(S^\vee)$. The variety $F$ is smooth irreducible of dimension four. Its subvariety $F_R$ of lines in $T=0$ is smooth irreducible of dimension two. These follow from [Cheng, *$q$-bic hypersurfaces and their Fano schemes*](https://arxiv.org/abs/2307.06160), Theorem A, with $q=5$, projective dimensions 5 and 4 and line dimension 1. Both Fermat hypersurfaces are smooth. In particular $F$ is the regular zero locus on $\mathrm{Gr}(2,6)$ of the pairing between the Frobenius pullback of $S$ and $S$. One can also check the codimension and smoothness directly by varying both basis vectors against their two independent fifth powers.

For the original protected equation $F_{\rm orig}$, divide its middle three binary coefficients on a line by five before reducing. Denote them by $E_2,E_3,E_4$ in order of increasing exponent of $V$. The quadratic
$$
             \Phi= E_2 U^2+\tfrac12 E_3 UV+E_4 V^2
$$
is a section of $\operatorname{Sym}^2 S^\vee\otimes(\det S^\vee)^2$. The covariance proof is the [binary quotient calculation](cyclic-prym-frame-five.md#the-divided-equations) with all six coordinates. In particular the mixed terms of $F_{\rm orig}$ enter this section.

Use the lines convention for $\mathbb P(S)$ with projection $\pi$, and put $x=c_1(\mathcal O(1))$. A point is a line $L$ with a mark $[b]$ on it. Define $\Sigma$ by
$$
                         T(b)=0,\qquad \Phi_L(b,-)=0,                 \tag{2}
$$
using the symmetric bilinear form associated to the quadratic. Away from $F_R$ the mark is unique and the second condition says that $\Phi_L$ is proportional to $(T|_L)^2$. These give exactly the surface equations on the earlier open with $U=T$, $V=y$ and nonzero proportionality factor.

### Expected dimension including the boundary

The zero locus of $\Phi$ in $F$ has dimension at most one. Here we need the statement about the actual **divided locus in the residue field**. The [plane avoidance and plane exclusion calculations](cyclic-line-dimension.md) give it. In detail, the divided equations of that note are the three coefficients here multiplied by 7. The tests use them on pairs of vectors of a line, and they hold on every such pair by covariance. Thus no line of this locus meets the test plane. A surface of lines would have to sweep a plane since otherwise it sweeps dimension at least three, which meets that test plane. On a swept plane the lines are dense in its dual plane, so the three equations hold for every pair of its vectors. The plane calculation excludes this over $\overline{\mathbb F}_5$.

On $F_R$ the quadratic is generically nonsingular. Indeed the [torus seed](cyclic-prym-frame-five.md#a-point-on-the-selected-component) gives the binary form $729UV$, and $F_R$ is irreducible. Consequently the part of (2) over $F_R$ projects into dimension at most one. It has dimension at most two even with the whole projective line of marks above a zero of $\Phi$.

Now suppose an irreducible component away from $F_R$ has projected closure $Y$ of dimension at least three. Everywhere on $Y$ the rank of $\Phi$ is at most one. Thus $Y\cap F_R$ has dimension at most one. On $Y\setminus F_R$ write $\Phi=P(T|_L)^2$ with $P$ a regular section of $\mathcal O(2H)$. It extends on the normalization of $Y$ across the missing codimension at least two. It is nonzero by the dimension of the zero locus of $\Phi$. Since the pulled-back line bundle is ample, this section must have a zero divisor of dimension at least two. That contradicts the same dimension bound off $F_R$.

It follows that (2) has pure dimension two. Use its scheme multiplicities, since it is cut out in a smooth fivefold by a section of a rank-three bundle of the expected codimension. With $s,t$ the Chern roots of $S^\vee$,
$$
 \begin{aligned}
  [\Sigma]&=x(x+2H+s)(x+2H+t)
          =x(x^2+5xH+6H^2+c),\\
  \pi_*[\Sigma]&=\boxed{12H^2}.
 \end{aligned}                                                       \tag{3}
$$
Indeed the two-component condition in (2) uses $\mathcal O(1)\otimes S^\vee\otimes(\det S^\vee)^2$, and the first scalar uses $\mathcal O(1)$. Push $x,x^2,x^3$ to $1,H,H^2-c$. No degree-one projection onto the entire earlier chart, irreducibility of $\Sigma$ or generic reducedness of every component is assumed. Components projecting to dimension less than two contribute zero after this push.

## Pairs of points on lines

On $Z=\mathbb P(S)\times_F\mathbb P(S)$ denote by $D$ the relative diagonal and by $h_1,h_2$ the two point hyperplanes. Use the map $f\colon Z\to X_5^2$ and the same letters downstairs for the hyperplanes. We have
$$
                        H=h_1+h_2-D
$$
by wedging the tautological vectors in $S$. The wedge vanishes simply on $D$. Off the diagonal two distinct points $P,Q$ determine their line. The image is cut out there by $P^{[5]}\cdot Q=Q^{[5]}\cdot P=0$, with this same scheme structure, by the span map. These two equations of bidegrees $(5,1),(1,5)$ intersect properly on $X_5^2$, since the diagonal has dimension four and the open incidence has dimension six. Thus
$$
         f_*[Z]=(5h_1+h_2)(h_1+5h_2),\qquad f_*[D]=0 .
$$
The latter holds because $D$ has dimension five and maps to the diagonal. But $f_*(D^2)$ is a multiple of the diagonal in dimension four.

To compute the multiple, identify $D$ with $\mathbb P(S)$. Its normal bundle is the relative tangent line with first Chern class $2x-H$. Hence
$$
  \int_Z D^2 h_1^4
       =\int_{\mathbb P(S)}(2x-H)x^4
       =\int_F(s^4+t^4)=-180 .
$$
For the last integral use the Grassmannian formula
$$
      [s^5 t^4]\ (s-t)(s^4+t^4)\,36st(5s+t)(s+5t).
$$
Here the last factor including $36st$ is the top Chern class of the four pairing equations, whose roots are $6s,5s+t,s+5t,6t$. The coefficient rule follows by the two-variable Schur formula. In degree eight on $\mathrm{Gr}(2,6)$ only the partition $(4,4)$ has a nonzero integral, equal to one, and multiplication by $s-t$ detects precisely that coefficient. Since the degree of $X_5$ is 6 this proves $f_*(D^2)=-30[\Delta]$.

Take the cycle of pairs on a line parametrized by $\Sigma$, pushing the corresponding projective bundles with the multiplicities of (2). By (3) the resulting four-cycle is
$$
 \begin{aligned}
     Z_\Sigma&=12 f_*(H^2)\\
      &=12(h_1+h_2)^2(5h_1+h_2)(h_1+5h_2)-360[\Delta]
                           \quad\text{in }\mathrm{CH}^4(X_5^2).
 \end{aligned}                                                       \tag{4}
$$
The ambient term kills primitive cohomology, proving (1). As a check the intersection number $\int_F H^4=2052$ is also obtained by multiplying $f_*(H^2)$ by $h_1^2 h_2^2$.

## A norm condition on the whole diagonal orbit

Let $\mathcal D=\mu_6^6/\mu_6$ act on the Fermat fourfold by coordinate scalings, in record order. For integers $n_g$ take the four-cycle
$$
             Z_{\mathbf n}=\sum_{g,h\in\mathcal D} n_g n_h
                                      (g,h)_* Z_\Sigma .
$$
Thus the two points are chosen on translates of the **same** parameter line, with all pairs of translates included.

For the cohomology calculation use $\mathbb Q_{37}$ and identify sixth roots with powers of a fixed abstract root $\zeta_6$, using compatible choices for the two fields. Write
$$
 \chi_m(g)=\prod_i g_i^{m_i},\qquad
 c_m=\sum_g n_g\chi_m(g)\in\mathbb Z[\zeta_6],\qquad
 m_i\in\{1,2,3,4,5\},\qquad \sum m_i=0\bmod 6 .
$$
All such characters occur once each in primitive cohomology. This can be seen by smooth proper base change from the Fermat lift with its diagonal action. Over $\mathbb C$ the graded Jacobian box gives the characters with $m_i$ one more than the exponents, including the determinant from the volume. On character $m$ the action of $Z_{\mathbf n}$ is
$$
                       -360\,c_m\overline{c_m} .                       \tag{5}
$$
Indeed the two translations contribute inverse factors on pushforward and pullback. The 372 protected characters satisfy
$$
             2m_0+3m_3+3m_4+m_5=0\bmod 6,\qquad m_2\ne0\bmod3 .
$$
These are precisely the summands singled out by the fixed projector, which extends over the good reduction.

Suppose a characteristic-zero rational algebraic correspondence on the **fixed** $X^2$ specializes on the protected pair to the action of $Z_{\mathbf n}$. Equality of the projected classes suffices. Then
$$
               \boxed{\quad c_m\overline{c_m}
                   \text{ is constant on all 372 characters.}\quad} \tag{6}
$$
In fact one can symmetrize the correspondence by transpose, since (5) is self-adjoint. The [centralizer theorem](cyclic-prym-centralizer.md) gives scalars on the two signs after applying the protected projector on both sides. The two scalars coincide by transposition since the signs are in perfect duality. This applies after any finite extension, also for a cycle spread from a larger characteristic-zero coefficient field. In that case specialize the spread over an algebraic point of a connected smooth open where the cycle is flat. Its cohomology class in the constant ambient family does not change. Compare at good reduction using smooth proper base change. This proves (6).

In particular if one $c_m$ is zero modulo five then **every protected $c_m$ is zero modulo five**, since five is inert in the Eisenstein field. Use the same choice of reduction on the character values throughout. This combines with the [first-order node calculation](cyclic-prym-line-nodes.md).

### How much boundary control is needed

For example (6) applies if a smooth projective surface model carries a family of curves with special cycle the indicated combination on the whole parameter surface, up to a common nonzero multiplicity in the pair cycle. Products and proper pushforward specialize on smooth proper models, as in the [integer intersection test](cyclic-prym-intersections.md#why-these-three-numbers-suffice). More generally it is enough to know that the specialized self-correspondence acts as a common nonzero multiple of (5) after projection. A lift of the curve correspondence with nonzero self-action would give the desired support in characteristic zero by the same test.

If the specialized action differs from (5) by a map of rank at most $r$, all but at most $r$ protected characters must have the same norm, **provided the lifting correspondence is symmetric**. Indeed subtract its scalar restriction from the diagonal matrix (5). If the correction is instead to the map from the surface to $X$, of rank at most $d$ on the relevant subspace after projection, one may use $r=2d$ by expanding the difference of the two products with their transposes. For a smooth proper parameter model a correction supported above a boundary curve has image in the span of the surface classes obtained by pushing the three-dimensional components over the curve to $X$ after intersecting with a general fiber of the projection to the curve. This follows by restricting the input degree-two class to the curve, or its normalization. A component over a point gives zero. These corrections cannot in general be discarded just because they lie over the boundary.

For example if $2d<104$ in that situation and the [graph calculation](cyclic-prym-line-nodes.md#cancellation-on-graphs-of-diagonal-translates) applies to the multiplicities, the negative generic self scalar is a multiple of $360\cdot25=9000$ in the normalization (5). Indeed at least one of the 104 labels forced zero modulo five must have the generic scalar. This does not force every character sum to reduce to zero with boundary corrections.

When (5) itself is scalar there is a sharper conclusion for a smooth projective surface model. Rank $d<372$ suffices to preserve that scalar by the [positive plane form](cyclic-prym-regular-model.md#two-consequences-for-smooth-surface-models). The same proof works on any one norm level of multiplicity greater than $d$, since that eigenspace is defined over the rational plane span by its rational eigenvalue. For singular special parameters see the [regular model bound](cyclic-prym-regular-model.md#what-can-be-lost-by-keeping-just-the-special-families).

For the sum of the six $K$ translates, $c_m=6$ on the protected characters, so (5) is $-12960$ there. This candidate passes (6) and gives a nonzero coherent trace. But even a cycle whose pair action specializes as in (4) need not lift as a family. In fact the diagonal and ambient expression in (4) itself lifts immediately, without giving any line family.

## Verification

Use [the line dimension check](cyclic-line-dimension.md#dimension-and-replay), the [torus seed](cyclic-prym-frame-five.md#replay), the [centralizer replay](cyclic-prym-centralizer.md#replay) and the following calculation with python-flint, SymPy and PyYAML.

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_contact_pair.py
~~~

The exact arithmetic gives the constants $12,-30,2052$ and the [character counts](cyclic-prym-line-nodes.md#replay). The geometric argument requires mathematical review. Prepared with OpenAI Codex assistance.

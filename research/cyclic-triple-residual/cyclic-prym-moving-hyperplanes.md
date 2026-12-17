# Moving hyperplanes and arbitrary changes of the elliptic parameter

**Theorem for review in characteristic zero.** In the [frame construction](cyclic-prym-frame-product.md), choose a general spatial hyperplane $\ell$ and mark its intersection with the moving line. Put
$$
             f_\ell=-\ell(h_0)/\ell(h_1)\in\mathbb C(B).
$$
The [surface period equation](cyclic-prym-algebraic-periods.md) for $\Omega$ and $f_\ell$ has **no nonzero algebraic solution**. In particular no nonconstant mark parameter $t$ algebraic over $\mathbb C(f_\ell)$ succeeds in the [three-space test](cyclic-prym-three-values.md). The same holds with $f_\ell$ replaced by the parameter $-4 f_\ell^3/(1+f_\ell^3)^2$.

There is a version in every degree. Choose a general homogeneous polynomial of any fixed positive degree in the spatial coordinates, or in all six coordinates. Use any intersection point with the framed cubic. No reparameterization algebraic over the field of the resulting **elliptic point alone** can give the desired pairing. This includes adjoining new finite curve covers after the polynomial is chosen.

Here **general** means on a nonempty Zariski open for each system, uniform in the curve cover. This leaves special choices such as the individual coordinate $y$, and changes involving further functions of the weighted line. The result uses the [finite seed](cyclic_prym_moving_hyperplanes.py), the decomposition theorem, the projective Radon transform and Picard–Lefschetz theory. It does not prove the [protected certificate](../../data/cyclic-triple-residual/instance.rec). Prepared with OpenAI Codex assistance.

## A geometric test for a family of surfaces

Let $B$ be a smooth projective integral threefold over $\mathbb C$, $A$ a smooth connected projective curve, and
$$
                     g:B\times A\dashrightarrow\mathbb P^n
$$
a rational map with four-dimensional image. Resolve it by $\widetilde B\to B\times A$. On a general fiber $B_a$ over $a\in A$, write $g_a$ for the morphism and $Y_a$ for its three-dimensional image. Require the projective dual of $Y_a$ to be a hypersurface. For a general hyperplane $\ell$ put
$$
                     J_\ell=g^{-1}(\ell)\subset\widetilde B,\qquad
                     S_{\ell,a}=J_\ell\cap B_a ,
$$
using the resolved map. These general sections are smooth and integral by Bertini, since their systems are base point free with image of dimension at least two. Write $\pi$ for the projection to $A$ and $r$ for that to $B$.

We prove the following statement for the general smooth surface $S=S_{\ell,a}$.

> A class in $H^{2,0}(S)$ whose orbit under monodromy in $a$ at fixed $\ell$ is finite comes by restriction from $H^{2,0}(B)$.

This applies to classes on **all** finite curve base changes at once. The proof uses the motion of the tangent hyperplanes as $a$ varies. Irreducibility in the hyperplane variable alone would not suffice.

### From monodromy in the curve to tangencies in the dual space

Use the open of smooth surfaces in $(\mathbb P^n)^\vee\times A$, shrinking it by algebraic subsets as needed. One can restrict $\ell$ to a nonempty Zariski open over which this open family of parameters is a locally trivial fibration with fiber a punctured $A$. Indeed after removing closed subsets over a proper locus of $\ell$, the reduced complement in the product is finite étale over the open of $\ell$, by properness and generic smoothness. Use local motions of disjoint disks around the punctures. In particular the image $N$ of monodromy in $a$ is normal in the whole monodromy group.

For fixed general $a$, a general tangent hyperplane to $Y_a$ has a unique point of contact, in the smooth open over which $g_a$ is finite étale. The tangency is ordinary. These statements follow from biduality and generic smoothness of the conormal projection to the dual hypersurface. They can also be seen in local parameters by differentiating the tangent equations, where invertibility in the three point variables means a nonsingular Hessian. No other point gives a singularity upstairs. Indeed stratify the complement of the good open into finitely many smooth pieces on which the maps to smooth image strata are submersions. The unwanted hyperplanes lie in the duals of proper subvarieties of $Y_a$. These duals cannot contain its dual hypersurface by biduality.

The total divisor of these tangencies **dominates hyperplane space** and is generically transverse to the curve of varying $a$ at fixed $\ell$. At a general preimage of the contact the differential of $g$ has rank four. A general tangent hyperplane to $Y_a$ there annihilates the three fiber derivatives but not the additional direction. In the local equation for the critical value the derivative in $a$ is precisely this last derivative up to a unit, since the three point derivatives vanish. This proves the assertion and also shows that the divisor remains present after the shrinking in $\ell$.

Thus a small meridian in hyperplane space around a general tangency at fixed $a$ acts by an element of $N$. Indeed it is a meridian of the same smooth divisor as a meridian in the curve direction, up to conjugacy. Take $\Gamma$ to be the normal subgroup of the fixed-$a$ hyperplane monodromy generated by those tangency meridians. Then
$$
                             \Gamma\subset N .                      \tag{1}
$$
All loops may use a common good base point. Passing to smaller nonempty Zariski opens surjects on the previous fundamental groups.

### What the tangencies detect

Fix this $a$, and work on the open of hyperplanes. We claim
$$
   H^2(S,\mathbb C)^\Gamma
     \ \subseteq\
       \operatorname{im}\big(H^2(B_a,\mathbb C)\to H^2(S,\mathbb C)\big)
                     +\langle\text{classes of curves on }S\rangle .  \tag{2}
$$
The image from $B_a$ is itself fixed. Here is a proof including the case of several sheets over a contact point.

Use the [decomposition theorem](https://arxiv.org/abs/0712.0349), Theorem 1.6.1, with complex coefficients for the proper map $g_a$. In $R g_{a*}\mathbb C_{B_a}[3]$ the summands with support $Y_a$ are simple perverse sheaves $P=IC_{Y_a}(\mathcal L)$, without shifts. Indeed on the good open one has the finite permutation system in degree $-3$. Take all simple factors, with multiplicities. The summands with smaller support contribute only classes supported on curves or points of a general $S$. To check this, restrict to the inverse image of the good open, where their maps into cohomology vanish. The complement there in $S$ has dimension at most one, since its closure before slicing has dimension at most two and the system is base point free. The degree-two kernel of restriction is spanned by curve classes by localization.

For incidence projections $p,q$ to projective and dual projective space use $\mathcal R=Rq_*p^*[n-1]$. Proper base change identifies the transform of the full complex with the direct image for the family of sections, with shift $n+2$. Its degree $-n$ on the good hyperplane open gives $H^2(S)$. This total direct image is again a sum of shifts of semisimple perverse sheaves, since the universal section is a projective bundle over the smooth $B_a$.

For each $P$ there is at most **one** nonconstant simple perverse summand of $\mathcal R P$, counting shifts and multiplicities. We recall the argument behind the [Brylinski–Radon transform](https://arxiv.org/abs/2307.00352). The kernel of the double transform before shifts comes from the hyperplanes through two points. The fibers are $\mathbb P^{n-2}$ off the diagonal and $\mathbb P^{n-1}$ on it. Use the first $n-1$ powers of the hyperplane class starting at one. The cone of their map from the corresponding shifted constant sheaves has just the top class on the diagonal, in degree $2(n-1)$, also generated there by the hyperplane class. Thus after the two shifts the double transform is the identity modulo complexes with constant cohomology. A transform of a constant complex has constant cohomology. Explicitly, in each perverse cohomology group of the double transform, the nonconstant composition factors are exactly those of the original group, by the resulting triangle. The subcategory of constant perverse sheaves is closed under subquotients and extensions here, since the spaces are simply connected. Applying the reverse transform to each direct summand, any nonconstant simple summand has to give at least one nonconstant factor, by the same double-transform argument in the other direction. This proves the assertion. The direct summands used here split into shifts of simple perverse sheaves by the decomposition theorem for the total complex, or equivalently by taking the perverse truncations and their split cohomology.

This one possible nonconstant summand **does occur on the open in degree $-n$**, with nontrivial meridian. At the chosen general tangency there is one ordinary surface node at each point over the contact. The vanishing spheres are disjoint with squares $-2$. Hence restriction to their vanishing cohomology is onto, since evaluating their dual classes gives a nonsingular diagonal matrix. This map to vanishing cohomology respects the direct sum decomposition. More explicitly, on a transverse disk of hyperplanes apply the map from nearby to vanishing cycles of the incidence family. Proper base change computes the vanishing term locally at the contact. There the direct image is the sheet system on the smooth image, so the local Morse calculation with coefficients in $\mathcal L$ gives the fiber of $\mathcal L$ times the one vanishing class. The same surjectivity therefore holds on every $P$ summand. The meridian acts by $-1$ on this nonzero quotient.

It follows that the nonconstant part for each such $P$ on the open is an irreducible local system with nontrivial $\Gamma$ action. Indeed a simple perverse sheaf of full support restricts to an irreducible shifted local system on a sufficiently small open. Its $\Gamma$-fixed space is zero by normality in the hyperplane monodromy. The remaining constant parts are invariant for the full hyperplane monodromy, so come from cohomology of the universal section by the [global invariant cycle theorem](https://arxiv.org/abs/0712.0349), Theorem 1.7.1. In degree two the projective bundle formula gives the image from $B_a$, since the additional hyperplane class from the parameter space restricts to zero on a fiber. This proves (2).

### A finite orbit and the sign of the intersection form

Let $I=H^2(S)^\Gamma$. By (2) it is a Hodge subspace. Indeed it contains the Hodge image from $B_a$, and modulo that image only classes of type $(1,1)$ can occur. It contains an ample class and is nondegenerate by the Hodge index theorem. Use the Hermitian form $h(v,w)=\int_S v\wedge\overline w$.

Let $v$ be holomorphic with finite orbit under $N$. Its orthogonal projection $v'$ to $I^\perp$ is still holomorphic and has finite orbit under $\Gamma$ by (1). The span of this orbit carries an invariant positive definite metric by averaging over the finite permutation image. The positive spectral subspace of $h$ relative to that metric is $\Gamma$-stable. Each generating meridian $T$ satisfies
$$
                \operatorname{im}(T-1)
                 \ \subseteq\ \langle\text{vanishing spheres}\rangle ,
$$
a negative definite space by the disjoint node calculation. This remains true for each conjugate, with its transported spheres. Thus $T-1$ kills the positive spectral subspace, which would otherwise contain a negative vector. All its vectors belong to $I$ and to $I^\perp$, so this positive subspace is zero. On holomorphic two-forms the intersection form is positive definite. Hence $v'=0$.

Taking the $(2,0)$ part in (2) finishes the claim, since $H^{2,0}(B_a)$ comes from $B$ by birational invariance. One can now fix a single good $a$ and keep a nonempty Zariski open of $\ell$'s in that slice, also satisfying the fibration condition used in (1). All open conditions so far precede the choice of a curve cover.

## Consequence for periods and finite covers

Let $\Omega$ be a holomorphic three-form on $B$. Assume that after pushing back to $B\times A$, the class of the general section $J_\ell$ is a sum of divisor classes from the factors. This is automatic when $A=\mathbb P^1$.

Take any finite morphism $D\to A$ of smooth connected projective curves. Resolve the base change of $J_\ell$ over $D$. On its general surface fiber a global holomorphic two-form $\theta$ restricts to a class with finite orbit in $a$, by flatness over the unramified open and finite index. By the test there is a holomorphic two-form $\theta_B$ on $B$ whose restriction is the same at the chosen general fiber. One can keep the base change unchanged over the smooth locus of the original family, even if the cover ramifies above the chosen point. Deleting the further branch points still surjects on the original fundamental group. Both restrictions are flat, hence agree along the connected smooth open in $D$. On a smooth fiber equality of their classes gives equality of holomorphic forms.

Consequently the pushforward of $r^*\Omega\wedge\overline\theta$ to $D$ is the pullback of the pushforward of $r^*(\Omega\wedge\overline{\theta_B})$ from $J_\ell$ to $A$. One may compute over the smooth open, since these are holomorphic one-forms by the [closed current argument](cyclic-prym-algebraic-periods.md#algebraic-solutions-are-holomorphic-differentials-on-a-finite-cover). The latter pushforward is zero by the divisor class hypothesis. Pair it with a conjugate one-form on $A$ and use the projection formula on $B\times A$. Neither a divisor from $B$ nor one from $A$ can give a nonzero product, by degree on the factors.

For $A=\mathbb P^1$ this kills every algebraic solution of the minimal period equation for $r^*\Omega$ by [formula (3) of the period criterion](cyclic-prym-algebraic-periods.md#algebraic-solutions-are-holomorphic-differentials-on-a-finite-cover). For either base, every elliptic point defined over a finite extension of $\mathbb C(A)$ gives zero pairing. It suffices to use the full curve base change since the general surface is geometrically integral. Passing to further finite extensions cannot repair vanishing, by normalized trace of the two-form. This also covers algebraic changes of the quotient parameter, since the elliptic point above such a parameter requires only a finite extension.

## Application to the fixed frame

Use first the spatial map with $A=\mathbb P^1$,
$$
                        g(h,z)=[h_0+zh_1]\in\mathbb P^4 .
$$
For a hyperplane the general incidence is birational to $B$, with parameter $f_\ell$. More generally take the degree-$d$ Veronese of this map. For all six variables use $A=E_f$, with affine equation $U^3=1+z^3$, and take the degree-$d$ Veronese of
$$
                   (h,z,U)\longmapsto [h_0+zh_1:9^{1/3}U]\in X .
$$
The divisor class hypothesis holds in the elliptic case too. Clear poles of the frame entries on $B$. The coordinates on the product are then sections of an exterior product with the plane cubic hyperplane bundle. Over a general frame the three linear coordinates giving this embedding of the cubic have no common zero. Thus every fixed divisor maps into a proper subvariety of $B$, and must be pulled from $B$ by dimension. After removal of these divisors the general section on the product is the pushforward of the one on the resolution. The same reasoning applies to the powers.

### Curvature check

At the [frame seed](cyclic-prym-frame-product.md#a-seed-on-the-fixed-member) modulo 13, use the three free coordinates following the minor of determinant $11$. Put $z=1$. For $h=h_0+h_1$ take the column $h$ followed by its three first derivatives in those coordinates. Its signed maximal minors, starting with the positive sign, give the row
$$
       \ell_*=(8,2,10,4,3),\qquad \ell_* h_1=1\bmod 13 .
$$
In particular the spatial map has rank four. The matrix of second derivatives of $\ell_*(h_0+h_1)$ in the three coordinates is
$$
                      \begin{pmatrix}
                           3&3&4\\3&12&2\\4&2&8
                       \end{pmatrix},
                \qquad \det=8\bmod 13 .
$$
The Hessian at this tangency is unchanged up to a unit under changing the affine lift of the spatial point, since the value and first derivatives vanish. The seed lifts on the frame component by the unit minor, so these nonvanishings hold on a characteristic-zero open. At an immersed point the map from tangent point and tangent hyperplane to the hyperplane has injective differential in the point variables exactly when this Hessian is nonsingular. The incidence has dimension $n-1$. Thus the dual of the general image is a hypersurface. One may work on the immersion open even before restricting to the preimage of the smooth image locus, since the latter is dense there.

For the elliptic curve map take the same tangent hyperplane with zero coefficient on the last coordinate. The projection to the spatial map has the same three derivatives at fixed $(z,U)$, and the parameter $z$ is étale here on the elliptic curve. For degree $d$ multiply the tangent linear form by the $(d-1)$st power of a form nonzero at the point. This preserves tangency and the nonsingular Hessian. The argument therefore treats all the stated systems.

### Verification

With Python 3.10 or later and SymPy run

~~~sh
d=research/cyclic-triple-residual
for t in frame_product moving_hyperplanes; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

The second replay differentiates the frame equations twice, then checks the resulting jets by direct substitution into the sextic at seven values of the line coordinate. It checks both the normal and the second form. The global geometry, monodromy and period arguments require mathematical review.

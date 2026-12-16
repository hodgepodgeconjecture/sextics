# The two central charts of the Picard graph

**Claim for review.** The three individual [elliptic graphs at Fermat](cyclic-prym-picard-tail.md) have a nonzero pairing. Nevertheless their displayed algebraic incidence (6)–(7), using the full degree-three Picard correspondence, has **zero projected Gysin map at generic $k$** on the original coefficient line. This addresses the generic deformation, leaving the isolated value $k=5/7$ and other incidences open. The two calculations here identify where that construction would need to change. In particular a relation introducing new dependence on the sheet as $k^{1/3}$ approaches a shape infinity is a different problem.

Use the [Picard notation](cyclic-prym-picard.md) throughout. A useful coordinate is $z=-(1+2\lambda)$, so that
$$
       A=y_0 z-\ell f/2,\qquad D=h z-\ell/2,\qquad
       P=A\big[D^3-(27n/4) A(1-z^2)\big].
$$
Work with $n=\pi^6,\ c=\pi C,\ d=\pi B,\ C^6+B^6=1$ and $U=U_\Sigma=(1+B^{-3})/2$. Denote by $\mathcal D$ the threefold family on the Picard side given by
$$
       U D^3=(27n/4) A(1-z^2),\qquad W^3=A D^3(1-U).                    \tag{1}
$$
Use the components dominating the spatial base $(r,c,d)$ on the general member, keeping the choices of $\pi$ and of the finite flex. Denote by $\mathcal I$ the correspondence from $\mathcal D$ to $X$ given by **all** solutions of [the cubic (6)](cyclic-prym-picard.md#three-lines-per-picard-point) with $w^6=s$ and the usual spatial evaluation. In particular the tested map takes a two-form on $\mathcal D$, pulls it to this correspondence, then pushes to $X$ and projects. No assumption is made on how this two-form was constructed. The statement does not concern arbitrary independent two-forms on further covers of $\mathcal D$.

## 1. Compatible two-forms suffice for the central test

Make the base change $k=t^3$. Use smooth projective models on a smooth coefficient open and a smooth total compactification of $\mathcal D$, retaining the smooth charts below. One can first compactify the graph of the rational coordinates, including the spatial coordinates as maps to projective lines, and the indicated blowup, then resolve off those charts. A finite disjoint union of models can be used. A component over a further coefficient cover is accounted for by the direct sum over its conjugates. Take the closure of the correspondence over this model, using the actual smooth family $X$ near $t=0$.

Let $\gamma=[vxT^4]_{X_0}$. If the map were generically nonzero after projection to the rank-186 sector $V$ containing $\gamma$ (the negative sign), then the central correspondence would pair nontrivially with $\bar\gamma$ on a **compatible collection** of holomorphic two-forms on the central components. Compatibility here means that the forms agree upon restriction to a common smooth intersection. Conjugation interchanges the two projected sectors.

Here is a justification that avoids any hypothesis on log poles of arbitrary limits. The relative correspondence is a morphism of variations
$$
                  H^2(\mathcal D_t)(-1)\longrightarrow V_t .
$$
It would be onto by [absolute irreducibility on the line](cyclic-prym-line.md), including after the base change. Split it as a map of polarizable complex variations by taking the Hermitian orthogonal complement of the kernel. Precompose the splitting with the sector projector on $H^4(X_t)$. By duality on $X_t$ the resulting map is represented by a flat class of type $(3,3)$ in $H^6(X_t\times\mathcal D_t)$. By the [global invariant cycle theorem, Théorie de Hodge II, Theorem 4.1.1](https://www.numdam.org/item/PMIHES_1971__40__5_0/) this class is the restriction of a class on a smooth compactification of the total fiber product over the curve. We may take its $(3,3)$ component since restriction respects Hodge types. Use a compactification unchanged over a neighborhood of the central fiber, where $X$ is smooth over the curve and the chosen total space of $\mathcal D$ is smooth.

Restrict to $X_0$ times the central fiber, cup with $\gamma$ on the first factor and integrate over it. On each smooth projective central component the result has type $(2,0)$. It is compatible on all intersections since it comes from a single class. This argument works on resolutions of components too, and equality in cohomology for holomorphic forms on their smooth projective intersections is equality of forms. For specialization of the pairing, extend $\gamma,\bar\gamma$ flatly on a disk using smoothness of $X$. The same cup and integration construction gives an ordinary cohomology class over this disk. Its pairing through the correspondence on a nearby fiber is $\int_{X_0}\gamma\smile\bar\gamma\ne0$ by the splitting and the primitive pairing. It equals the sum over the central correspondence cycle, with multiplicities, by specialization. Indeed one can use the ambient cohomology classes on the total spaces over the disk, pull them to the graph closure and evaluate on the fiber cycle. The central fiber cycle of each dominating component is the specialization of the general one by the Cartier parameter, and the restrictions of the ambient classes are compatible with this specialization. Thus this test uses the actual compact correspondence, even in the presence of extra boundary components.

## 2. Images over proper spatial subsets

We can compute the central pairing over the generic point of the spatial base, in the following sense. Any omitted Gysin images supported over proper spatial subsets pair trivially with $\bar\gamma$. Images of codimension at least two contribute nothing in type $(3,1)$, and the coordinate sections of $X_0$ are smooth with no holomorphic two-forms. Consider a remaining prime divisor above a proper subset of $(r,c,d)$ on the torus. The spatial map has one-dimensional fibers there. Such a divisor therefore projects to a surface and contains a component of the general fiber over it.

Average over the order-six group giving the genus-four quotient, under which $\gamma$ is invariant. In the quotient the general fiber over the spatial surface has normalization of
$$
                     T^6=-1-s-r^6s^2-ns^3 .
$$
The right hand side has degree two or three with at most one double root and has a simple root. The triple-root and degree-two double-root exceptions each require two conditions. Thus this curve is integral. The order-six action $T\mapsto\zeta_6 T$ at Fermat has no eigenvalue $\zeta_6^5$ on its holomorphic one-forms. Indeed such a form would be $R(s)\,ds/T$. At either a simple or double zero of the right hand side a pole of $R$ is impossible by the local orders, and at infinity $ds/T$ already has a pole. On a resolution of the divisor, restriction of absolute holomorphic two-forms to the general compact curve as sections of the absolute cotangent wedge has only the base two-form part and the base one-form times a relative one-form part. Neither can have this character. This also applies to a divisor upstairs after averaging, by pushing the two-form to a resolution of the quotient divisor using finite trace at the generic point. The sector of $\gamma$ has exactly this $T$ eigenvalue at Fermat.

Consequently we may ignore all pairing corrections supported over a proper spatial subset. In particular when a relation on a dense spatial open is computed by compactifying a generically finite correspondence, any discrepancy of compact classes supported over the missing spatial locus gives zero by localization and the preceding argument.

## 3. A necessary zero on each elliptic branch

For $\ell=0$ the first equation of (1) factors as
$$
               z\big[(K+h^3 U)z^2-K\big]=0,\qquad
               K=27n y_0/4 .
$$
The simple root $z=0$ is resolved on the [scaled chart](cyclic-prym-picard-tail.md#the-algebraic-incidence-through-these-graphs) by $A=\ell^3 a,\ W=\ell^2 w_1$. In the notation there, $e_*=D/\ell,\ v_*=-d_0/(2y_0)$ and the three branches are
$$
             a=\frac{4v_*^3 U}{27n},\qquad
             w_1=\omega^i\kappa v_*^2 w_\Sigma/\pi^2 .
$$
They are smooth on this chart by the two-variable Jacobian of the scaled equations. The central component of each branch is birational to $S\times\Sigma$, with
$$
 S\colon d_0^2=-1-q^3,\qquad
 r^6=b_*(q,\pi)=\frac{1-6q^2\pi^2-(12q+3q^4)\pi^4}{4(1+q^3)} .
$$
Use all components as needed. In (5) of the tail note only the $H^{2,0}(S)$ part of a two-form can pair nontrivially. Indeed the conjugate holomorphic three-form contains the conjugate of $C\omega_\Sigma$, and the elliptic differential on the graph already gives the holomorphic differential on $\Sigma$. Thus it suffices to show that the restriction to $S$ at one angular point is zero.

Work near any angular infinity, using $\epsilon=1/C,\ b_1=B/C$, with $b_1^6=\epsilon^6-1$. Blow up $(t,\epsilon)$ by writing $t=\epsilon\beta$. Then
$$
 \ell=\beta^3(r^3\epsilon^3+r\pi b_1\epsilon^2+\pi^2 b_1\epsilon),\qquad
 m=r^6+\beta^3((r^3+r^2)\pi^2 b_1\epsilon+r\pi^3 b_1^3) .
$$
In particular $\ell=0$ along both $\beta=0$ and $\epsilon=0$. At their common generic point $U=1/2$ and $w_\Sigma$ is a nonzero unit. The marked flex is étale over general $(b,n)$ and the same scaled equations have invertible Jacobian here. These charts therefore give a smooth total space with parameter $\epsilon\beta$, retaining the two intersecting components. The one at $\beta=0$ is the branch already described. The adjacent component at $\epsilon=0$ on the same choice of $w_1$ is birational to
$$
       \beta^3=\frac{b_*(q,\pi)-r^6}{r\pi^3 b_1(0)^3},\qquad
       d_0^2=-1-q^3 .                                                 \tag{2}
$$
This cover is integral by the simple zeros of the numerator over the general $(q,\pi,d_0)$. The rotation in $\beta$ fixes the intersection pointwise. Its quotient has function field that of the product of the curve $d_0^2=-1-q^3$ with the two rational coordinates $\pi,r$. Thus every invariant holomorphic two-form on a smooth projective model of (2) is zero by trace to a smooth model of the quotient. Averaging any holomorphic two-form preserves its restriction to the fixed intersection. This proves zero restriction there, and compatibility gives zero on $S$ in each of the three branches. Birational modifications have no effect since the calculation is at the generic point of the intersection and holomorphic forms on smooth projective models are birationally invariant.

## 4. The other roots and a two-branch quotient

It remains to check the two roots $z^2=K/(K+h^3 U)$ together with their $W$ choices. Here the central Picard equation is
$$
              W^3=y_0 z^2(J_1 z^2-K),\qquad J_1=h^3+K .
$$
Take a further finite cover of $S$ to choose the roots in the normalization
$$
       Z=\sqrt{J_1/K}\ z,\qquad w'=W/(y_0 K^2/J_1)^{1/3},\qquad
       G\colon (w')^3=Z^2(Z^2-1).
$$
This leaves $\Sigma$ unchanged. Write $S'$ for a smooth projective model of this cover. Pullback followed by trace divided by the degree allows the pairing to be computed upstairs. The normalized $G$ has genus two. The central cubic correspondence over the main curve $G$ is equivariant for two actions
$$
 \begin{array}{c|c}
       G& X_0\\ \hline
       w'\mapsto\omega w'&T\mapsto\omega T\\
       (Z,w')\mapsto(1/Z,-w'/Z^2)& T\mapsto -T .
 \end{array}
$$
Indeed the coefficient $D/(3A)$ in (6) of the Picard note is constant as a function of $z$. The other coefficient $(Q-27nA\lambda)/(27A^2)$ becomes
$$
                      (J_1 z+2K+K/z)/(27y_0^2),
$$
unchanged by the displayed inversion, while $W/A$ changes sign.

Use the entire central cubic correspondence over $S'\times\Sigma\times G$ to pull $\gamma$ to this product by evaluation at $X_0$ and proper trace to the product. This is the analogue of $\mathcal A$ in the tail note. On the generic open the maps are generically finite, as seen directly from the cubic with the nonconstant coefficient above and $s=f+t_1+(h/(3y_0))t_1^2$ in its unscaled parameter $t_1$. The correspondence commutes with the two actions by the equations on their dense charts. The two holomorphic forms of $G$ are $dZ/w'$ and $Z\,dZ/(w')^2$. The first has eigenvalue $\omega^2$ and is invariant under inversion. The second has eigenvalue $\omega$ and is negated by inversion. Thus the image of $\gamma$, with eigenvalues $\omega^2,-1$, belongs to
$$
       H^{3,0}(S'\times\Sigma)\otimes
                                  \overline{\mathbb C\, Z\,dZ/(w')^2}.
$$
In the $\Sigma$ factor the character is $(2,1)$ under independent sixth-root rotations of $C,B$, by the weights of $vxT^4$ and the ambient volume. The angular line is $\mathbb C\, C\omega_\Sigma$ by the plane sextic differentials. Both curve factors therefore come from the two elliptic curves given by (3) of the tail note and
$$
           U'=1/Z^2,\qquad w''=w'/Z^2,\qquad (w'')^3=U'(1-U').
$$

On the remaining locus the relation becomes
$$
           U'=1-a+aU,\qquad a=h^3/J_1 ,
$$
where $a$ depends only on $S'$. Push a holomorphic two-form from any chosen component to a resolution of the image $\mathcal G$ over $S'$ in the product of the two elliptic curves. By projection formula this suffices for the pairing. At the generic point this image has the full curve
$$
       w_\Sigma^3=U(1-U),\quad (w'')^3=U'(1-U'),\quad U'=1-a+aU        \tag{3}
$$
as its fiber. Indeed $a$ is generically different from $0,1$ and the two cube classes are independent by their simple zeros at $0$ and $1-1/a$, respectively. These facts also show that (3) is geometrically integral.

The only character of the two-form needed against the conjugate of the trace is $(\omega,\omega^{-1})$ under the two rotations of $w_\Sigma,w''$. On (3) it factors through
$$
                       (w_\Sigma/w'')^3=U/(aU').
$$
This is a rational curve, since the right side is fractional linear in $U$. There are no holomorphic one-forms in that character. The same base and relative cotangent sequence as in Section 2 now shows that a holomorphic two-form on the compact total space of (3) has zero component in this character. This proves the required vanishing for every remaining branch.

To see explicitly that these product computations suffice, all roots in (1) have been accounted for over general spatial coordinates. On the main branches the two $z$ roots are simple and $W$ is a unit. On the scaled branches the invertible Jacobian gives the three simple choices. The central incidence over each is the full cubic with $w^6=s$, by direct substitution on the main branches and (7) of the tail note on the scaled branches. The generic values on each limiting curve avoid the finite branch sets of these nonconstant curve correspondences, since $U$ varies with the independent angular variable. Thus pulling back the graph cycle by the product correspondence agrees on a dense spatial open with the central correspondence acting on the two-form of that component. One can shrink the open to have finite étale maps at all these points. All remaining terms are supported over proper spatial subsets and have zero pairing by Section 2. This contradicts the necessary nonzero pairing of Section 1 and proves the claim.

## Replay and scope

After the Picard and tail replays, run

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_picard_corner.py
~~~

The replay uses SymPy to check the two central coordinate charts, the inversion and elliptic quotient, and the cancellation in (3). The specialization, traces and cohomological arguments are mathematical arguments for review. This note and its replay were prepared with OpenAI Codex assistance.

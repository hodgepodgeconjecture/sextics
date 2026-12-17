# Two closed two-forms on a cover of the fourfold

**Equivalence for review over $\mathbb C$ at the fixed member.** Write $X$ for the [protected fourfold](../../data/cyclic-triple-residual/instance.rec), $L=\overline{\mathbb C(X)}$, and $\Omega_X$ for the simple-pole volume. Use record coordinates $u,v,T,x,y,w$. One can test the certificate by
$$
   \boxed{\qquad
   \left[\frac{vx}{T^2}\Omega_X\right]\in
          \operatorname{im}\left(H^2(L)\otimes H^2(L)
                           \xrightarrow{\ \wedge\ }H^4(L)\right) .\qquad} \tag{1}
$$
Use the ordinary Kähler differential complex over $\mathbb C$. One may allow **arbitrary poles**, a finite sum of products, any finite extension, and an exact summand. The same criterion works on the product of the [threefold of lines](cyclic-prym-wave-lines.md#the-product-and-the-converse) with the fixed elliptic curve, with the left side replaced by $[\Omega_P\wedge\nu]$. In particular, one can target the sum (5) of [the closed level construction](cyclic-prym-wave-integral.md#from-the-integral-to-moving-intersections).

There is also a compact test involving only coherent cohomology of a cover. For the two-form test the key point is that if such products reach the protected pair then **one input can be taken to be a divisor class** in compact cohomology. This uses the large arithmetic group at 37. We give the extraction argument below. We do not know a pair of forms giving (1). Prepared with OpenAI Codex assistance.

## A four-variable equation

Take any separating coordinates $b_1,\ldots,b_4$ on $X$ and write the form on the left in (1) as $g\,db_1\wedge\cdots\wedge db_4$. It suffices to find finitely many skew arrays $a^j=(a^j_{il})$ and a vector $u$ over $L$ with
$$
 \begin{aligned}
    &\partial_i a^j_{lm}+\partial_l a^j_{mi}+\partial_m a^j_{il}=0
                                &&(i<l<m),\\
    &g=\sum_j\left(a^j_{12}a^j_{34}-a^j_{13}a^j_{24}+a^j_{14}a^j_{23}\right)
                                      +\sum_i\partial_i u_i .           \tag{2}
 \end{aligned}
$$
Use the same system on other fields with the respective volume coefficients. The equations assert closedness and sum the half-squares of the two-forms. Polarization gives every sum of products this way. The [quadratic multiplier criterion](cyclic-prym-dual.md#a-single-differentiation-in-the-original-coordinates) gives necessity even with the empty sum. It is sufficiency, including the possibility of cancellations after a finite cover, that requires proof.

## A compact criterion

Let $V=V^+\oplus V^-$ be the [protected rational pair](cyclic-prym-fixed.md) and take a nonzero $\gamma\in H^{3,1}$ in one sign, for example the class for $T(2T^3+k(u^3+uyw+vxy))vx$. The following is sufficient on **any** smooth projective fourfold $Y$ with a morphism $f:Y\to X$. The test is
$$
       \boxed{\qquad
       H^2(Y,\mathcal O_Y)\xrightarrow{\ \smile f^*\gamma\ }
                    H^3(Y,\Omega_Y^3)\quad\text{nonzero}.\qquad}         \tag{3}
$$
Equivalently for the sufficient test, there are two degree-two classes on $Y$ whose cup product projects nontrivially to $V$ by $f_*$. We prove below that if this happens the rank $m$ of (3) is positive and independent of $\gamma$ in the indicated range, with
$$
                 h^{2,0}(Y)\ge 67m,\qquad b_2(Y)\ge 373m+1.
$$
Conversely, existence of the protected certificate gives (3) on some smooth projective $Y$ generically finite over $X$. In fact the existence of such a cover is equivalent to the certificate.

### Extracting a divisor

Allow more generally any rational algebraic correspondence $B:H^4(Y)\to H^4(X)$ of degree zero. In (3) replace $f^*$ by its transpose $B^t$. Use rational cohomology, and put
$$
          W=V(2),\qquad U=H^2(Y)(1).
$$
Give $W$ the cup pairing. Polarize $U$ by Lefschetz decomposition with respect to an ample class $h$. Use $-\int_Y uu'h^2$ on the primitive part and the opposite sign on the line of $h$. Define a family of operators by
$$
                  (T_v u,u')_U=\langle v,B(u\smile u')\rangle_X
                          \qquad (v\in W,\ u,u'\in U).                  \tag{4}
$$
These are self-adjoint for the bilinear form. Their joint map $W\otimes U\to U$ is a morphism of Hodge structures. Indeed the pairings, cup product and correspondence maps with these twists are compatible. For the polarization of $U$ one uses also the projection $u\mapsto h\int_Y uh^3/\int_Y h^4$. Thus (4) is available in all the realizations below.

Define $R=T(W,U)$, using spans for images. Then
$$
              \bigcap_v\ker T_v=R^\perp,\qquad R\cap R^\perp=0,
$$
the second equality by polarization of the Hodge substructure. Write $\tau$ for rotation of $T$ on $W$ by a primitive cube root. Define the following rational Hodge substructures
$$
 \begin{aligned}
  I&=\ker\left(W\otimes W\to\mathbb Q^2,\quad
            v\otimes w\mapsto(\langle v,w\rangle,\langle v,\tau w\rangle)\right),\\
  K&=\left\{u\in U\mid \sum_i T_{v_i}T_{w_i}u=0
                  \text{ for every } \sum_i v_i\otimes w_i\in I\right\},\\
  D&=K\cap R,\qquad R_1=R\cap D^\perp .                               \tag{5}
 \end{aligned}
$$
We will show that $D$ consists of divisor classes. The two contractions in the definition of $I$ serve to isolate it without knowing any divisors on $Y$ except an ample one.

Spread the finite diagram over a connected smooth open and specialize at an algebraic point as in [the comparison argument](cyclic-prym-middle.md#algebraic-images-at-the-fixed-member). Include $h$, all cycles with component resolutions, the constant $X$ and the automorphism $\tau$. The constructions in (4) and (5) are flat in the family and ranks and Hodge numbers are unchanged by strictness. Take a common number field containing the cube roots of unity. Work at a place over 37 and extend coefficients to $\mathbb C_{37}$. The étale and de Rham comparisons respect the maps, as in [the one-form argument](cyclic-prym-wedge.md#a-width-argument-for-the-image).

Use the connected simultaneous algebraic monodromy group of the representations, including the Tate character, after finite extension. Take a Levi subgroup containing the Hodge–Tate cocharacter. This is possible in characteristic zero by extending its image to a maximal torus and conjugating a Levi subgroup. Use the [large group and width calculation](cyclic-prym-global.md#a-restriction-on-sources-for-a-construction). A simple ideal $\mathfrak s=\mathfrak{sl}_{186}$ acts on $W^+,W^-$ as standard and dual, in some order. The traceless part of the cocharacter differential on the standard representation has width two, with extreme multiplicities 41 and 26. Any nontrivial irreducible $\mathfrak s$-module other than these two has width at least four. On $U$ all degrees are in $[-1,1]$. Consequently
$$
                 U=U_0\oplus U_1
$$
where $U_0$ is trivial on $\mathfrak s$, and $U_1$ is a sum of standard and dual copies. These two parts are stable under the grading. We use this splitting only in the arithmetic calculation. No semisimplicity of the full Galois representation on $Y$ is required.

The map (4) is equivariant. A tensor of two standard or dual factors has no standard or dual constituent, as seen for instance by the center of the simply connected group. Thus
$$
           T(W,U_0)\subset U_1,\qquad T(W,U_1)\subset U_0 .
$$
The second image has **only degree zero**. Contraction between opposite factors is the only possible map to a trivial module. On all standard copies in either $W$ or $U_1$ the scalar shift of the traceless operator is fixed by having to fit in $[-1,1]$. Any additional grading on a multiplicity space has width zero. For the dual copies the traceless operator is the negative transpose, and the scalar shift is opposite by the same endpoints. The weights therefore sum to zero in the contraction.

For $u_0\in U_0$, the map $v\otimes w\mapsto T_v T_w u_0$ lands in $U_0$ and factors through the two invariant contractions. Indeed the two ordered opposite-sign pairings are separated by $\tau$. Hence $U_0\subset K$. Suppose $u_1\in K\cap U_1$. Then $T_v T_w u_1$ also depends only on the two contractions. For $v,w$ of fixed opposite signs paired to one, it is independent of the pair. Yet it lies in
$$
            \operatorname{span}(v)\otimes M_\pm
                         \ \subset\ W^\pm\otimes M_\pm\ \subset U_1
$$
for the sign of $v$, where $M_\pm$ is the corresponding multiplicity space. This follows by applying $T_v$ to $T_w u_1\in U_0$ and using equivariance. Choosing two independent $v$ with their partners forces that output to vanish. This works in both orders, and the same-sign contractions already vanish. It follows that $T_w u_1\in R\cap R^\perp=0$ for all $w$, so $u_1\in R^\perp$.

We have proved, after extension,
$$
             D=R\cap U_0=T(W,U_1),\qquad R_1=T(W,U_0)=T(W,D).          \tag{6}
$$
Indeed $U_0,U_1$ are mutually orthogonal, and $U=R\oplus R^\perp$ compatibly with the two parts. This also explains why $T(W,D)$ suffices. It follows by comparison and transport that the **rational** Hodge structure $D$ has only type $(0,0)$, so consists of rational divisor classes by the Lefschetz $(1,1)$ theorem. This deduction concerns the original complex $Y$.

If (4) is nonzero then $D\ne0$, by (6). Some $d\in D$ and $u\in U$ have $B(d\smile u)$ projecting nontrivially to $V$, since $D\cap R^\perp=0$. In particular we have extracted a divisor. In fact products of two classes in $D^\perp$ always project to zero, since $T(W,D^\perp)\subset D$.

### Rank and support

The two multiplicities in $R_1$ are equal, say $m$, by nondegeneracy of its invariant pairing. Write $r=\dim D$. In the arithmetic calculation the action $T(W,D)$ on the two signs takes the form
$$
                     v\otimes d\mapsto v\otimes L_\pm d,
$$
with $L_+,L_-$ separately onto spaces of dimension $m$, and jointly injective by $D\cap R^\perp=0$. Thus $m\le r\le 2m$. Choosing $m$ elements of $D$ giving bases on both signs gives an isomorphism $W^{\oplus m}\to R_1$ via (4). The nonvanishing of the determinant transfers by comparison. More explicitly this condition defines a nonempty open in $D^m$ over the Betti rationals, since the maps are identified by transport and Betti–étale comparison. We can take rational elements, so this is an isomorphism of Hodge structures. Also $T_v$ on $D$ has rank $m$ for **every** nonzero $v$ in one sign over $\mathbb C$. Indeed the higher minors vanish identically and the rank-drop locus on the projective sign is empty. These algebraic assertions over $\mathbb Q(\omega)$ hold after the extension used in (6), hence also over $\mathbb C$.

For $v=\gamma$ as in (3), $T_v$ maps $D$ to $H^{2,0}(Y)$ before twisting. Its transpose on $H^{0,2}(Y)$ has image in $D_{\mathbb C}$, and the rest of the target of this restriction of $T_v$ is zero by (6). The polarization pairs the two extreme types perfectly. By (4) and Poincaré duality, the rank of (3) is therefore exactly $m$. For any $B$,
$$
               h^{2,0}(Y)\ge67m,\qquad b_2(Y)\ge372m+r .
$$
When $B=f_*$ and $m>0$, $f^*$ of the hyperplane class on $X$ gives one further dimension in $R^\perp$. Indeed $f$ is nonconstant and the protected pair is primitive. This proves the bounds stated above for nonzero (3).

For $m>0$, apply (4) with a divisor class $d\in D$ giving a nonzero pairing against $\gamma$. Resolve the prime components of a representative. The products with $d$ come from degree two of these threefolds by restriction and Gysin, with the corresponding coefficients. After composition with $B$ and the protected projector these are still supported, since the composed correspondence cycles from the threefolds to $X$ have dimension three. Taking Hodge type $(1,3)$ and conjugating gives a nonzero supported $(3,1)$ class in $V$. The [fixed-member theorem](cyclic-prym-fixed.md) gives the certificate.

### A cover from a support

Conversely, a certificate gives a smooth projective threefold $D_0$ with a morphism $i:D_0\to X$ birational onto a divisor and $i^*\gamma\ne0$, by [single support](cyclic-prym-single.md). Choose $a\in H^{0,2}(D_0)$ with $\int_{D_0}i^*\gamma\smile a\ne0$. A general linear projection $X\dashrightarrow\mathbb P^3$ restricts to a dominant generically finite separable map on $D_0$, by linear projection of its image. Over dense opens it is defined on $X$ and étale on $D_0$ in the latter restriction. Form their fiber product over $\mathbb P^3$ on these opens. The component through the generic point of the graph $(i,\mathrm{id})$ is dominant and generically finite over $X$, since the projection to $X$ is étale there. Take the closure in $X\times D_0$ and a smooth projective resolution $Y$ isomorphic at that generic point. Denote its maps by $f,p$. The strict transform of the graph is a divisor $Z$ and
$$
              \int_Y f^*\gamma\smile p^*a\smile[Z]
                    =\int_{D_0} i^*\gamma\smile a\ne0 .
$$
This gives (3). The cover is essential in this argument, since on birational models of $X$ one has $h^{2,0}=0$.

## Passing from the differential equation to compact classes

Suppose (1) holds. Take a common finite extension and a smooth projective model $Y$ mapping to $X$ by $f$. On an affine dense open of $Y$ all the forms, including the primitives and the comparison with the [quadratic residue](cyclic-prym-dual.md#a-single-differentiation-in-the-original-coordinates), give an equality in ordinary algebraic de Rham cohomology. Thus a nonzero scalar multiple of $f^*\gamma$ restricts to an element in the image of cup product of two degree-two classes, allowing sums.

This image is defined by a map of mixed Hodge structures. The class has weight at most four, and the two input spaces have weights at least two each. By strictness it already comes from the product of the bottom weights, hence from products on $Y$. The difference on $Y$ comes by Gysin from the boundary after resolution, by the weight sequence. These uses of weights are as in [the threefold argument](cyclic-prym-wedge.md#necessity-and-arbitrary-poles). Push by $f_*$ and project to $V$. The result for the original class is nonzero by the degree formula. If a boundary term contributes in type $(3,1)$ then we already have support. Otherwise (4) is nonzero, which also gives support by extraction. This proves (1) sufficient for arbitrary poles.

For the product $\mathcal B\times E$ use the same proof with $B=A^t f_*$, where $f$ now maps to the product, and $A$ is the [line correspondence](cyclic-prym-wave-lines.md#the-product-and-the-converse). The left side comes from $A\gamma$ for the indicated combination of negative labels up to a nonzero scalar. Its pairing with $A\bar\gamma$ is nonzero by primitivity on the product, so the projected push is again nonzero. Necessity in this version follows from the same line argument. More generally the proof only needs a compact algebraic correspondence giving such a detected class.

## A family with an actual factorization

For a positive model take $F=G(u,v,T)+H(x,y,w)$ with smooth plane sextics in disjoint triples over $\mathbb C$. This includes the Fermat specialization. On $G=1,\ H=-1$ there is a generically finite map to $F=0$ by projectivization, of degree six by simultaneous rescaling. On the indicated chart the pullback is
$$
       \frac{vx}{T^2}\Omega_X
          =\frac{v}{T^2G_T}\,du\wedge dv\ \wedge\
                           \frac{6x}{H_w}\,dx\wedge dy.                  \tag{7}
$$
Here $X$ in the formula denotes this model. Use the convention $dF\wedge\Omega_X=\iota_{\mathcal E}\mathrm{vol}$ along the cone, with $\mathcal E$ the Euler field. Evaluate the six-volume on $\mathcal E,\partial_w/H_w$ and the four coordinate tangent vectors on the two levels. The determinant is $\mathcal E(G)/(G_T H_w)$, giving (7). The two factors are absolutely closed since each comes from a surface. This solves (2) in this family even with zero divergence. The large-group hypothesis was proved for the protected member, so we draw no support conclusion from this model.

For a nonsplit construction, (2) allows sums and arbitrary mixed entries. For instance, in [the last level formula](cyclic-prym-wave-integral.md#three-targets-with-no-correction) take $x,t,z,d$ as separating variables. One can seek two-forms with mixed terms involving $dx\wedge dz$, $dt\wedge dd$ and the other directions. The holomorphicity of the vertical form for fixed $z,d$ alone does not give absolute closedness.

## Verification

~~~sh
d=research/cyclic-triple-residual
for t in dual global wave_lines wave_integral products; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with python-flint, NumPy, SymPy and PyYAML. The [additional replay](cyclic_prym_products.py) verifies the determinant in (7), Pfaffian polarization in (2), fundamental widths and five small linear models of (5). The models take standard dimension four and every $m\le r\le2m$ at $m=1,2$, with a further inactive line. They test the extraction even when the two multiplicity maps have different kernels. The arithmetic, Hodge and geometric arguments above and the earlier [arithmetic inputs](cyclic-prym-global.md#verification) require mathematical review. No Lean verification is claimed.

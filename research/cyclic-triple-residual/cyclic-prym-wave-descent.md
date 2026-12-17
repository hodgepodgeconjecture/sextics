# One surviving compact contribution suffices

**Sufficient test for review on the fixed fourfold.** In the [wave equation](cyclic-prym-wave.md#the-moving-term) one can seek **any nonzero moving contribution modulo all adjoints**, subject to two conditions. Use holomorphic two-forms on smooth projective models of the point fields, and take the indicated trace and character below. One need not prescribe the scalar output of this construction. The proof transfers the resulting compact class through two families of surfaces to the protected fourfold. Then the [single-support theorem](cyclic-prym-single.md) gives the result for the prescribed numerator.

The [auxiliary double planes](cyclic-prym-wave-motion.md) give holomorphic residues with an additional character. I do not have a contribution meeting all the conditions or a protected certificate. Prepared with OpenAI Codex assistance.

## The space and the trace

Use the [pair chart](cyclic-prym-pairs.md) with the original $y=1$. Write $u$ here for $v_{\rm orig}/y$, $x$ for $x_{\rm orig}/y$, and $R$ for the product of the original first and last coordinates divided by $y^2$. Take
$$
\begin{gathered}
 k=5/7,\qquad w=z^2-4,\qquad D=w-4ak^2,\qquad h=a^4(1+4a)^5,\\
 Q=D(u^6+x^6+1-zR^3+kxR^2+kuR)
       +k^2\big((ux)^2+a(w(R+ux)^2+4kux(R+ux))\big),\\
 P=\operatorname{disc}_R Q/D,\qquad \mathcal W\colon W^6=hP .
\end{gathered}                                                       \tag{1}
$$
We use smooth projective models where indicated. Put $\zeta=\exp(2\pi i/6)$ and $\omega=\zeta^2$. Take the character $\zeta^{-1}$ for pullback by $W\mapsto\zeta W$ and the invariant part under
$$
                  \beta\colon (u,z)\longmapsto(-u,-z),\qquad W\mapsto W .
$$
The [normalization](cyclic-prym-wave.md#normalization) uses $m_0^6=1+x^6$, $Z^3=z$,
$$
             \psi=m_0 Z\sqrt D\, h^{1/6},\qquad
               v=u/m_0,\qquad Y=W/(m_0\psi).
$$
In particular $W^6=m_0^{12}z^2D^3 h\,p(v)$. Retain $A,B,C,\Omega,K,\mathcal I$ from the [full system](cyclic-prym-wave-system.md), with $K$ the algebraic closure of the base function field.

Choose a point of the $u$-curve over a finite extension of $\mathbb C(x,z,a)$ and a holomorphic two-form $\theta$ on a smooth projective model of that extension. The point must project to an unbranched position of the cyclic cover. Infinity is allowed. Take the following operations.

1. Take **all** embeddings of the point and form over $\mathbb C(x,z,a)$, with multiplicities if using a larger field. Also add the $\beta$ translates of this entire data set, including their action on the forms. Dividing by the degrees of these sums is optional.
2. In **one common normalization** use $t=u/m_0,\ Y_t=W/(m_0\psi)$ at each point and $\iota_b\Omega=\theta$. Apply [the moving formula](cyclic-prym-wave-system.md#moving-term-with-the-elliptic-projection-already-taken) and sum. The use of $\nu_t$ in that formula implements the primitive character, up to a common factor of six.

If the sum is nonzero in $K/\mathcal I$, the [fixed certificate](../../data/cyclic-triple-residual/instance.rec) exists. Finite sums from different fields work as well. The projection to the nine-dimensional trace kernel already built into that formula is allowed. All tests for nonzero in this statement are made **before** quotienting by moving contributions.

## From the moving formula to compact cohomology

Take the closure of the graph of the point, with its map from a smooth projective model of the point field to a compact model of $\mathcal W$, resolving indeterminacies. Apply Gysin to $\theta$ and the two character projections above. This gives a class $\alpha$ of type $(3,1)$ in degree four. We claim that the test implies $\alpha$ remains nonzero on the family of proper $u$-curves over **every sufficiently small dense open** in $(x,z,a)$.

Indeed over a smooth affine open of the base let $\mathcal H$ be the proper relative $H^1$ in the specified sixth-root character. In that character Leray identifies degree four with $H^3(\mathrm{base},\mathcal H)$ since degrees zero and two of the fibers are invariant. After étale splitting of the points, puncture the curves at their orbits. The residue sequence for relative $H^1$ gives an extension of the residue space by $\mathcal H$. The connecting map on base cohomology in degree two gives precisely the Gysin map under this Leray identification, up to the common residue convention. This follows by applying the relative localization triangle and then base cohomology. In this character both proper and punctured fiber cohomology are concentrated in degree one.

For the projected residue at a section use the relative lift $\nu_t/6$ of the wave calculation. Its residues at the translates are $\zeta^{-j}/6$ in the order of multiplication by $\zeta^j$. Lifting the two-form by this section of the residue sequence and applying the connection gives the earlier moving term, since the two-form is closed. The trace back is the sum over embeddings. Passing to the algebraic closure of the function field and projecting away the elliptic line gives exactly the class in the test, up to a nonzero common constant. A class vanishing over the open has zero image in that quotient. Only this implication is needed.

We next show how to get from such an $\alpha$ to a nonzero class on the sextic. In particular it is important to control the boundary of the two transfers. Equality of the fields' exactness tests by itself would not prove this implication for a supported class.

## Surfaces over the $(x,z)$-plane

Work over a sufficiently small smooth affine open $S$ of the $(x,z)$-plane, invariant under $z\mapsto-z$. On the first side take a smooth proper family of surfaces $W_S$ from (1), compactifying $(u,a)$ to a product of projective lines. The branch expression homogenizes to degree twelve in each coordinate. Normalize and resolve as described below. On the second side pass to the étale double cover
$$
        z=j+1/j,\quad s=j-1/j,\quad s^2=w
$$
of $S$ and use the surface equation
$$
\begin{aligned}
 G&=-zR^3+kxy^2R^2+kyR(uy^2+T^3)\\
  &\hspace{8mm}+u^6+T^6+(1+x^6)y^6+kuT^3xy^2+
                                      \frac{k^2}{w}(T^3+uxy^2)^2=0
\end{aligned}                                                        \tag{2}
$$
in $\mathbb P(1,1,1,2)$ with coordinates $u,T,y,R$. It is smooth generically. At $x=z=1$ modulo five the equation is diagonal, and the vertex is avoided. Blow up the three basepoints $u=y=0$ to obtain the morphism to the $u$-line $[u:y]$. They are simple by the cubic in $R/T^2$ there. Call the family $P_S$, viewed over $S$ with both choices of $j$.

On this family $\tau$ inverts $j$ without changing the surface coordinates, $\beta$ negates $j,u,T,R$ and fixes $x,y$, and $\delta$ multiplies $T$ by $\omega$. They commute. All resolutions and compactifications can be made equivariant, retaining the indicated smooth models over a smaller open. We use projection to the anti-invariant part for $\tau$.

### Vertical classes for the $u$-line

On the first surface no component of a fiber over the $u$-line contributes to the primitive sixth-root character in degree two, for the following choice of resolution. Write (2) at $y=1$ as
$$
 G=A_T T^6+B_1(R-R_0)T^3+C_0(R),\qquad
 A_T=1+k^2/w,\quad B_1=k,\quad R_0=-ux(1+2k/w).
$$
Put $g=C_0(R_0)$, $b=C'_0(R_0)$ and $l=-z$. Then
$$
 Q=D C_0(R)+aw k^2(R-R_0)^2 .
$$
After translating $R$, the quadratic coefficient in $Q/D$ is $t=C_0''(R_0)/2+k^2aw/D$. For an independent $t$,
$$
 \operatorname{disc}_t \operatorname{disc}_r(lr^3+t r^2+b r+g)
                         =16l(b^3-27g^2l)^3.
$$
Thus the discriminant in $a$ of $P$ is the right side times $(k^2w^2)^6$ by the binary cubic transformation rule. Put $H=b^3-27g^2l$ and $P_i=[a^i]P$. The four polynomials in $u$
$$
             H,\quad P_0,\quad 64P(-1/4),\quad P_3
$$
have degree twelve and squarefree product. In this display the argument of $P$ is $a$. Also $H$ is prime to $P_2^2-3P_1P_3$. The replay checks the nonvanishings at $x=1,z=3$ modulo 1009, proving the generic assertions.

At a root of $H$ there is one double root in $a$ and a distinct simple root. Factoring off the simple root and completing the square gives an ordinary cusp at the double root, since the discriminant has order three. At other finite $u$ the three roots on the projective $a$-line are distinct. The intersections with the two marked lines $a=0,-1/4$ are transverse. At $u=\infty$ there is one triple position $D=0$. With $q=1/u$ the initial part of $q^{12}P$ for weights one on $q$ and two on $D$ is
$$
                    -27 z^2 D^3-4(w^2/4)^3 q^6 .
$$
Hence there are three smooth branches with distinct quadratic terms and a common tangent.

Resolve the branch on the base surface and then normalize in the sixth root. At a cusp the successive exceptional multiplicities are $2,3,6$ by the three point blowups resolving the cusp. At infinity the two blowups give $3,6$. In each case the final multiplicity-six component meets a branch of multiplicity one. Above a component of multiplicity $m$ the number of components divides $\gcd(6,m)$, by inertia. At multiplicity six the adjacent simple branch makes the residual sixth-root cover connected by its simple order there. At a crossing of multiplicities $m,n$ the normalized local model comes from $Y^6=r^m s^n$ after removing a unit. There are $\gcd(6,m,n)$ local branches and the stabilizer acts by the torus on each toric resolution, fixing its exceptional curves as sets. No crossing here has both multiplicities divisible by six. Finally each strict original fiber is irreducible upstairs. There is a simple or multiplicity-five branch on that $a$-line, also at a collision with one mark and at infinity. Thus all component orbits have size strictly below six.

By localization on the smooth proper surface this proves injectivity on primitive degree two upon deleting any finite set of $u$-fibers. In fact the kernel in degree two is spanned by classes of irreducible components.

### No primitive degree one on the first surface

Now use the $a$-line. Over its smooth open the fiber is the curve of [the wave calculation](cyclic-prym-wave.md#the-ten-relative-classes) with the scale in (1). The first nine successive derivatives, starting at order zero, of $du/W$ in $a$ span the trace kernel in character $\zeta^{-1}$. To check this remove the scalar $h^{-1/6}$ from the differential, which changes the derivative basis triangularly. Use $P$ as the degree-twelve polynomial in the relative matrix of order eight. For the elliptic column use
$$
 I=q_2^2-3q_3 q_1,\quad J=2q_2^3-9q_3q_2q_1+27 q_3^2 q_0,
 \qquad I(2IJ'-3I'J)P^7
$$
with $q_i=[R^i]Q$ and primes in $u$. This gives the same elliptic line since $4I^3-J^2=27 z^2D^3 P$, and the extra scale is constant in $u$. The determinant is $488$ at $(x,z,a)=(1,3,1)$ modulo 1009.

As in the [slice argument](cyclic-prym-wave-motion.md#the-slice-over-the-c-line), no restriction of a global holomorphic one-form can have nonzero projection to this trace kernel or its conjugate. In the one-dimensional holomorphic character this follows by differentiation, and in the opposite one by pairing with all nine derivatives. The remaining elliptic part has no invariant vector on the $a$-line. Indeed its trivialization uses $(z^2D^3/h)^{1/6}W$ in the two cubic invariants. Around $a=0$ the multiplier has order three, acting nontrivially on both elliptic characters. The restriction of a global one-form is single-valued. Finally a class of degree one vanishing on the general fibers comes over the smooth open from the base, which has trivial action. Restriction in degree one to that open is injective. This proves vanishing of the primitive part in degree one, and by duality also in degree three.

## The correspondence between the surfaces

Over $j$ and a common smooth open of the $u$-line, (2) is a [genus-four curve](cyclic-prym-pairs.md#normalizing-the-curve-and-canceling-the-square-root) with the two [Prym traces](cyclic-prym-traces.md). For clarity we check the descent and the signs of these traces on the actual families. Use
$$
 \begin{gathered}
 d=g/b,\qquad e^6=g/A_T,\qquad r=(R-R_0)/d,\quad \theta=T/e,\quad
 \ell=k d e^3/g,\quad m=C_0''(R_0)d^2/(2g),\quad n=-z d^3/g,\\
 p_0=m+\ell^2 A_T aw/D,\quad p_a=\partial_a p_0=\ell^2 A_T w^2/D^2,\\
 U=m-p_0,\quad V=p_0-m+\ell^2/4,\qquad \Delta=d^6P/(g^4D^3).
 \end{gathered}
$$
The normalized curve in $r,\theta$ has the polynomial $\theta^6+\ell r\theta^3+1+r+mr^2+nr^3$. The other curve uses $y_0^6=U^2 V\Delta^5$. Put $c^6=16$ and set
$$
              W=c\frac{g s}{d e^2}\frac{2UV\Delta}{\ell y_0 p_a}.
$$
Then $W^6=hP$ by substitution. In formula (3) of the [trace calculation](cyclic-prym-traces.md#the-two-algebras) use its covariant $J_r$ in $r$, $\rho^6=-432$, and $h_0=\ell\theta^3/(2r)$. Its expression for $y_0$ gives
$$
            W=\frac{2c}{\rho}\frac{g A_T s T J_r V}
                                        {k d^2 p_a r(U+h_0)} .         \tag{3}
$$
In particular the auxiliary $e$ has canceled. Equivalently, on changing $e$ by a sixth root of unity $\epsilon$, $y_0$ changes by $\epsilon$, $\ell$ by $\epsilon^3$ and $\theta$ by $\epsilon^{-1}$. The other algebra, formula (2) of the same calculation, uses an auxiliary quotient proportional to $\ell/y_0^3$, unchanged by these substitutions, and recovers $T=e\theta$. Thus both transfer maps descend.

The two traces in either order on the specified curve summands give multiplication by six. This holds on the three holomorphic lines counted with multiplicity by the [two-form calculation](cyclic-prym-traces.md#setting-and-result) and the [remaining line](cyclic-prym-traces.md#the-remaining-prym-line), then on their conjugates since the correspondences have rational coefficients. The summands are the two primitive sixth-root characters for (1) and the nontrivial $T$ characters for (2). Under $\tau$ the variable $W$ changes sign. Under $\beta$ it is fixed, since $s,T,d,R-R_0$ all change sign and $r,h_0,m,n,p_0$ stay fixed. Under $\delta$ it changes by $\omega$. The relations of the two algebras are preserved, as is also seen by the corresponding transformations of $(\ell,\theta,y_0)$. Thus our character maps to
$$
                       \tau=-1,\qquad \beta=1,\qquad \delta=\omega^{-1}.
$$

Take the closures of the curve correspondences as relative correspondences of the proper surfaces. Over a smooth affine open of the $u$-line, primitive degree two of the first family is computed by degree one on the line with coefficients in relative degree one. This follows from Leray since the fiber degree zero and two are invariant. The composition on this cohomology is six by the curve calculation. Injectivity after removing the finitely many fibers proves that the composition on the proper first surface is also six in primitive degree two. Working over the two sheets of $j$ adds their contributions, or one may divide the reverse trace by two.

These identities hold on the local systems on a smaller $S$. For $W_S$ in primitive total degree four the only Leray term is $H^2(S,R^2)$, by the degree-three vanishing, invariance of degree four on the fibers and the cohomological dimension of the affine surface. No differential can hit or leave it. The relative correspondences respect this filtration by compatibility of pullback and proper trace, using smooth resolutions over $S$. Thus their composition is still a nonzero scalar there. It follows that $\alpha$ maps to a class $\gamma$ on a smooth projective compactification of $P_S$ whose restriction to $P_S$ is nonzero. Here we extend the correspondences over compactifications by closure over a common compact base, so restriction over $S$ gives back the indicated maps. The class is of type $(3,1)$ in the displayed character.

## The pair space back to the sextic

Use the weighted base $\mathbb P(1,1,1,1,2)$ of the [quartic construction](cyclic-quartic-pairs.md#the-quartic). The original sextic maps finitely to it by its four coordinates other than the first and last, together with their missing pair's product. The coordinates have no common zero on the sextic. Finiteness follows from the quartic and the cube-root choices on the torus, or everywhere from ampleness of the pulled-back $\mathcal O(2)$. The map on (2) uses
$$
                         [u,T,xy,y,R].
$$
Choose a smooth projective compactification $\bar P$ extending this morphism and retaining $P_S$. The map is quasi-finite on the open $U_0\subset P_S$ where $y\ne0$ and the quartic coefficients $R,L,M$ do not vanish simultaneously. In fact the cubic resolvent is identically zero in its parameter only at that simultaneous zero. On $y=1$ this discarded set has codimension at least two, since $R=0,\ T^3=-ux$ and $u^6+x^6+1+(1-k)u^2x^2=0$ leave at most a curve before adjoining $j$.

We claim that $\gamma$ stays nonzero on $U_0$. A compact class in the kernel of restriction to this open is a sum of boundary Gysin images. This follows from the normal crossings weight sequence after a boundary resolution and pushforward, as in the [total boundary calculation](cyclic-prym-total.md#the-inverse-on-total-cohomology). In type $(3,1)$ one can take holomorphic two-forms on resolutions of boundary divisors by strictness and Hodge decomposition. A component mapping into codimension at least two contributes zero in this type, by factoring through a resolution of its image or by purity. Components outside $P_S$ vanish on restriction there. These arguments commute with the finite group projections.

The exceptional divisors of the three basepoints have no holomorphic two-forms on smooth projective models. They are ruled over surfaces birational to the product of the $x$-line with a finite curve cover of the $j$-line. The strict $y=0$ divisor has the free $x$-line and the family of curves
$$
                     R^3=(u^6+A_T T^6)/z .
$$
On the chart $T=1$ the relative holomorphic forms are $du/R$ and $u^i du/R^2$ for $0\le i\le2$, by the branch and infinity orders. Since $\delta$ sends $(u,R)$ to $(\omega^{-1}u,\omega^{-2}R)$, only $u\,du/R^2$ has eigenvalue $\omega^{-1}$. Thus a holomorphic two-form with the required signs must be
$$
                  f(z)\,\frac{dz}{s}\wedge\frac{u\,du}{R^2},
                     \qquad f(-z)=f(z).
$$
Here the rational $x$ factor adds no holomorphic forms, $\tau$ fixes the fiber coordinates, and $\beta$ negates $R$ in this chart. After the finite cover trivializing the curve by $u=A_T^{1/6}u'$, $R=(A_T/z)^{1/3}R'$, the base differential must be regular. It is
$$
                  f(z)z^{2/3}w^{-1/6}(w+k^2)^{-1/3}\,dz .
$$
The rational order of a differential before ramification must exceed $-1$. The only finite pole of $f$ allowed would be a simple pole at zero, ruled out by evenness. At infinity the order without $f$ is $-5/3$, impossible for a nonzero polynomial multiplier. This proves the claim.

Finally take the closure of the incidence of a root in a pair between $\bar P$ and the sextic $X$ and precompose with $(1-\tau)/2$, obtaining a correspondence $J$. On $\bar P\times U_0$ one has the cycle identity
$$
                           J^t J=3(1-\tau).                            \tag{4}
$$
Indeed the product is supported in the fiber product over the weighted base. After restricting the second factor to $U_0$ this is quasi-finite over the first factor. Every four-dimensional component therefore dominates the first factor and hence the weighted base. It suffices to compute the multiplicities over the finite étale locus, using the intersection product with support. There are three choices of the original pair of coordinates per quartic root. The matrix of common-root counts on pairs is $1-\tau$ plus the all-ones matrix, with $1$ denoting the identity. Anti-projection kills the all-ones part. This gives (4) without requiring étaleness at the branch divisor.

By (4), $J_*\gamma$ is nonzero. It is invariant under the opposite cube rotations of the original first and last coordinates, invariant under the original parity and nontrivial under rotation of $T$. Thus it is in the protected pair of characters. The operations from the chosen source threefolds to $X$ are rational algebraic correspondences up to taking complex linear combinations of finite group actions. Some rational correspondence therefore has nonzero projected image in type $(3,1)$. The [fixed projected rank theorem](cyclic-prym-single.md#the-projected-rank) and the [support description](../../docs/03-geometric-support.md) give the certificate. For the support assertion, a correspondence of this degree from a threefold is represented by cycles of dimension three, whose images on $X$ are proper.

## A version allowing cancellations

The same implication applies to closed forms with poles if their summed image on a smooth open of the proper $u$-curve family, in the two required characters, has weight at most four and lies in $F^3$, and its projection in the test is nonzero. Here the image means the actual degree-four cohomology class before taking the elliptic kernel or passing to the generic point. Use a common affine open where the points form étale multisections, with the source forms regular. The sum of Gysin maps is a morphism of mixed Hodge structures with the degree-two input twisted by $(-1)$. By strictness for weights its intersection with weight four comes from bottom weight two on the sources, hence from compactifications. In that weight take type $(3,1)$ since the inputs have degree two and there can be no $(4,0)$ in the image. Finite character projection may be performed on the output by adding all translates before taking the sum. This recovers the compact input used in the proof.

## Verification

~~~sh
d=research/cyclic-triple-residual
for t in traces pairs wave wave_system wave_descent; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy, NumPy, PyYAML and python-flint. The [new replay](cyclic_prym_wave_descent.py) checks the binary discriminant, tangencies, slice nonvanishings, relative determinant, sixth-root normalization and final generic incidence matrix. The geometric and cohomological steps are arguments for review. The implication is sufficient, with no assertion that every certificate must arise this way.

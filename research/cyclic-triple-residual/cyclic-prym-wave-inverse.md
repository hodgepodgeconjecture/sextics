# The compact part of the wave quotient

**Theorem for review on the fixed member.** Use the [full wave quotient](cyclic-prym-wave.md#operators-from-the-curve) $K/\mathcal I$, including all seven third-order adjoints. Follow the conventions of [the compact contribution test](cyclic-prym-wave-descent.md). The image in this quotient from compact $(3,1)$ classes with the specified characters has dimension **26**. More precisely, restriction to this quotient and transfer to the protected sign of $X$ have the same kernel. Transfer is onto that sign.

In particular the compact contribution test is **necessary and sufficient** for existence of the protected certificate. One can use just one closed point of the curve over $\mathbb C(x,z,a)$, taking all conjugates as in the test. If some holomorphic two-form there succeeds, the outputs from that point already span the 26 dimensions as the form varies. The source threefold must then have at least 67 holomorphic two-forms. This gives a finite-dimensional test for the output of a proposed compact construction, without an explicit primitive in the full wave system.

The proof uses the [rank theorem](cyclic-prym-single.md), both surface families and the correspondences in the compact contribution test. We have no successful point or certificate. The [replay](cyclic_prym_wave_inverse.py) concerns the algebraic calculations in the proof. Prepared with OpenAI Codex assistance.

## The two maps

Keep (1)–(3) of [the surface construction](cyclic-prym-wave-descent.md#surfaces-over-the-xz-plane), in particular $P=\operatorname{disc}_R Q/D$ and $\mathcal W$ with $W^6=hP$. Use a smooth projective compactification $\bar W$ retaining the resolved surfaces $W_S$ over a small open $S$ of the $(x,z)$-plane. Use $\bar P$ for the compactification of the other surface family $P_S$ with parameter $j+1/j=z$. Take the models equivariantly over a common compactification of this plane, using closures of graphs and resolutions. Shrinking $S$ is allowed throughout.

Set
$$
 U=H^{3,1}(\bar W)_{\zeta^{-1},\,\beta=1},
 \qquad V_-=H^{3,1}(V^-(X)).
$$
The first character is for $W\mapsto\zeta W$. The second uses $\beta$ negating $u,z$ and fixing $W$. On $X$ take the sign $\delta=\omega^{-1}$ for rotation of $T$ with invariance under parity and opposite cube rotations. Its dimension is 26 by the [fixed calculation](cyclic-prym-fixed.md#labels-and-consequences).

* Write $r\colon U\to K/\mathcal I$ for restriction to the family of proper $u$-curves over an open in $(x,z,a)$, followed by Leray, extension to $K$, projection off the elliptic line and use of $\Omega,\phi$ in the wave calculation. Fix one normalization throughout.
* Write $L,L'$ for the two directions of the Prym correspondence, $L$ going from $\bar W$ to $\bar P$. Use the primitive sixth-root summand on the first side and the nontrivial $\delta$ summand anti-invariant under $\tau$ on the second. Here $\tau$ inverts $j$. Use both sheets and divide the return by two. With the [root incidence](cyclic-prym-wave-descent.md#the-pair-space-back-to-the-sextic) $J$, put
  $$
                         A=JL,\qquad B=L'J^t .
  $$
  We use the indicated projections on these maps, including parity. The maps on the two conjugate signs together are rational algebraic correspondences. They intertwine the actions by the transformation rules of the correspondences on the dense opens, which persist on their closures. Equivalently take the equivariant averages.

We shall prove
$$
       AB=36\,\mathrm{id}_{V_-},\qquad
       \ker(r\mid U)=\ker(A\mid U).                                    \tag{1}
$$
The implication $r(\alpha)\ne0\Rightarrow A(\alpha)\ne0$ already follows from the [forward proof](cyclic-prym-wave-descent.md#the-correspondence-between-the-surfaces). Indeed it only uses that $\alpha$ is a compact class of the specified type and signs remaining nonzero over $S$. A nonzero restriction in $r$ ensures this, since we can further restrict to the proper smooth $u$-curves there.

## Boundary of the pair family

We first show that $J$ kills, after protected projection, any compact $(3,1)$ class vanishing over $S$. By normal crossings localization and strictness as in the forward proof, we may treat Gysin from holomorphic two-forms on resolutions of prime divisors in the complement. A class supported in dimension at most two vanishes in this type.

Write $B_0=\mathbb P(1,1,1,1,2)$ for the weighted base of the [quartic construction](cyclic-quartic-pairs.md#the-quartic), with $X\to B_0$ finite. The correspondence $J$ lives over $B_0$. Thus we can discard any prime with image of dimension at most two there. We can also discard any whose image lies over
$$
                     yR L_0=0,\qquad L_0=k(T^3+vxy)
$$
using original coordinates on $X$. Indeed this gives support on $X$ in a union of hypersurface sections of degrees at most three. These cannot contribute by the [single-support theorem](cyclic-prym-single.md#one-irreducible-component).

On the remaining open, $x=x_{\rm orig}/y$ and the pair parameter $j$ are regular with $j$ finite nonzero and $s=j-1/j\ne0$, by the monic resolvent after division by its leading unit and the equation for $j$. If $x$ is constant, the image on $X$ lies in a hyperplane. If $z$ is constant, $j$ is constant on a prime as well. For a chosen root the incidence then gives
$$
             u_{\rm orig}^3+jL_0/s+jw_{\rm orig}^3=0
$$
by dividing the [pair quadratic](cyclic-quartic-pairs.md#the-six-pairs) by its root. The complementary pair has the analogous cubic. Again the projected image is zero.

The remaining case has $x,z$ varying in a curve. We prove below that at its generic point the weighted surface (2) of the forward proof is geometrically integral with at most rational double points. Consequently our prime is birational to the family of those surfaces over a curve with coordinates $x,j$. Indeed its dimension-three image in $B_0$ forces dominance on the surface over the generic base point. The chart in (2) is regular at that generic surface point. The birational map from the graph model is an isomorphism at such a codimension-one point by normality and properness, or by the unique dominating divisorial valuation there.

Each resolved surface has $q=0,\ p_g=3$. The vertex is avoided, the canonical sheaf is $\mathcal O(1)$ by adjunction, and the structure sequence gives the irregularity and three canonical sections by vanishing of intermediate cohomology on weighted projective space. Rational double points preserve the calculation upon resolution. Thus any smooth projective model of the prime has at most three holomorphic two-forms. To see this, resolve the projection to a smooth curve and restrict to smooth general fibers. A form identically zero on such fibers has mixed component in base one-forms times fiber one-forms, hence zero, and there are no base two-forms. Moreover restriction in cohomology is flat, so vanishing on one general fiber implies vanishing on all the general fibers. This proves the bound. The composite correspondence to $X$ now has zero protected image by the [projected rank theorem](cyclic-prym-single.md#the-projected-rank), as the bound is less than 67.

### The surface singularities

Work over the generic point of any such curve with both $x,z$ nonconstant. At $y=0$ smoothness follows from the terms $-zR^3+u^6+A_T T^6$. On $y=1$ write
$$
 \begin{gathered}
 w=z^2-4,\quad A_T=1+k^2/w,\quad R_0=-ux(1+2k/w),\\
 C_0=-zR^3+kxR^2+kuR+u^6+x^6+1+k^2u^2x^2/w,\\
 G=A_T T^6+k(R-R_0)T^3+C_0 .
 \end{gathered}
$$
When $T\ne0$ complete the square in $T^3$. The remaining polynomial is
$$
 C_*=C_0-\frac{k^2(R-R_0)^2}{4A_T}
       = (Q/D)|_{a=-1/4}.
$$
Thus singularities here require a singularity of $C_*=0$. At $T=0$ they require a singularity of $C_0=0$. Both plane curves have only finitely many singularities since their discriminants in $R$ have degree twelve in $u$, with constant nonzero leading coefficient in $R$ of the cubics. In particular the surface has isolated singularities, hence is integral since two components would meet in positive dimension.

The mixed $u,R$ entry of the Hessian of $C_*$ is
$$
               k-\frac{k^2 x(w+2k)}{2(w+k^2)} .
$$
On its zero graph the discriminant of $C_*$ in $R$ is generically squarefree in $u$, checked at $z=1,\ x=244/55$. Thus this graph gives no singularity at $T\ne0$. Otherwise the Hessian of the surface at such a singularity has rank at least two, including the square direction.

For $T=0$ use $p=P|_{a=0}=w^3\operatorname{disc}_R C_0$. The mixed entry of the plane Hessian is $k$. If this Hessian is degenerate, $(C_0)_{RR}\ne0$. At a singular point the critical value of $C_0$ along $(C_0)_R=0$ then has order at least three in $u-u_0$, since its second derivative is the Hessian determinant divided by $(C_0)_{RR}$. The other critical value is nonzero there, so $p$ has a root of multiplicity at least three. This is impossible by the exact calculation in $\mathbb Q[x,z]$, up to units,
$$
 \gcd\big(\operatorname{Res}_u(p,p_u),
          \operatorname{Res}_u(p,p_{uu})\big)=z^{12}w^{42}.
$$
In fact $R\ne R_0$ at these singularities. With $g=w^3 C_0(R_0),\ b=w^2(C_0)_R(R_0)$ the gcd of the first resultant with $\operatorname{Res}_u(g,b)$ is $(x^6+1)w^6$. Thus these singularities are of type $A_2$. For our purpose rank at least two suffices in both cases. By the analytic splitting lemma an isolated hypersurface singularity with this Hessian rank in three variables is a rational double point of type $A$.

## The composition on the protected sign

On $X$ the composition $JJ^t$ is supported on $X\times_{B_0}X$. Both projections of this fiber product are finite, so every four-dimensional component dominates $B_0$. As for the forward composition, it suffices to calculate the cycle over the finite étale locus. With the anti-projection on pairs the four-by-four common-pair matrix of roots is
$$
                2I_4-\tfrac12\mathbf 1_4 ,
$$
where $\mathbf 1_m$ denotes the all-ones matrix. Tensor this with $\mathbf 1_3$ for the three lifts of each root. The first term acts by six on the invariants under opposite cube rotations. The all-sheets term factors through the weighted base, where rotation of $T$ acts trivially on cohomology. For instance one can restrict the base to its smooth locus and use finite flat pullback and trace there. The missing vertex has finite preimage, giving injectivity in degree four on $X$ by purity. This proves $JJ^t=6$ on the protected sign.

On $P_S$ the composition $LL'$ is six on the specified summand. To see this in the reverse order of the forward proof, we check the needed injectivity on the weighted surfaces. At a general $(x,j)$ every fiber of their resolved $u$-pencil is irreducible. At infinity this follows from $zR^3=u^6+A_T T^6$. At every finite $u$ the quadratic in $T^3$ has nonsquare discriminant of degree three in $R$. Also $C_0$ has a simple root, since a triple root would contradict squarefreeness of $P|_{a=0}$ in $u$ at general $x,z$. On the normalization of the quadratic, $T^3$ as a function has a simple zero there. This holds even if the middle coefficient vanishes there, by the simple derivative in $R$. Thus adjoining its cube root gives an integral curve. The three simple basepoints give sections after blowup. No component class of any fiber contributes in a nontrivial $\delta$ character.

Restriction of surface degree two in that character to the smooth pencil open is therefore injective. There the common composition on relative degree one is six by the [two Prym traces](cyclic-prym-traces.md). In the two $j$ sheets the opposite signs are identified by the anti-projection, with the division by two in $L'$ compensating for the two sheets. Leray gives the assertion for the surface as in the forward proof. It also gives it for total degree four over $S$, since the surfaces have vanishing degree one and three, and degree four is invariant. Thus $(LL'-6)J^t$ on the sign in question has image vanishing over $S$. The pair boundary result proves $AB=36$. The same boundary result shows that $A$ kills classes on $\bar W$ vanishing over $S$, because the Prym correspondences are relative there.

## What vanishing in the quotient implies

Let $\alpha\in U$ have $r(\alpha)=0$. Before projection off the elliptic line, restriction to the proper $u$-curves over an affine base open belongs by Leray to degree three on the base with coefficients in relative degree one. The zero class in the nine-dimensional connection quotient means zero on a smaller open in that summand. Indeed any expression as a sum of connections uses only finitely many algebraic functions. Degree three for the connection on a smooth affine threefold is the quotient by the covariant derivatives of regular two-forms. Pass to a finite étale cover of a smaller open to realize the expression and descend vanishing by trace.

We also have zero elliptic component. For the original $Q$ use the invariants
$$
        I=q_2^2-3q_3q_1,\qquad
        J_0=2q_2^3-9q_3q_2q_1+27q_3^2q_0,\qquad q_i=[R^i]Q .
$$
We have $4I^3-J_0^2=27z^2D^3 P$. Over the base cover adjoining $\lambda=(z^2D^3/h)^{1/6}$, the coordinates $I/(\lambda W)^2,J_0/(\lambda W)^3$ give the map to the constant elliptic curve of the [wave normalization](cyclic-prym-wave.md#the-ten-relative-classes). It is the same map up to a constant automorphism, by the scaling in that normalization. Use its proper trace on the curve family over a sufficiently small open $O$ of this cover. In the chosen character the elliptic line is of type $(0,1)$, so a contribution of weight four and Hodge filtration at least three requires $F^3 W_3 H^3(O)\ne0$ by Künneth and functoriality. This space is zero. Indeed the extension for $\lambda$ is independent of $x$, so each component admits a compact model birational to a product of a projective line and a surface, with no holomorphic three-form. Bottom weight comes from such a compactification. Tracing through the finite covers again gives the assertion.

It follows that $\alpha$ vanishes over a dense open of the three-dimensional base with **proper** curve fibers. By localization it comes from holomorphic two-forms on resolutions of boundary divisors. We can shrink $S$ to discard all those not dominating the $(x,z)$-plane, using the last assertion of the preceding section. The others lie at $a=\infty$ or above algebraic values of $a$ over $\mathbb C(x,z)$. We show that these contribute nothing in character $\zeta^{-1}$.

## Curves over algebraic values of the parameter

Work over general $x,z$, allowing finite extensions. First treat $a\ne 0,-1/4$ and $D\ne0$, including $a=\infty$ with the homogeneous leading coefficients. Then $P$ as a polynomial in $u$ has twelve simple roots or ten simple roots and one double root. Here is the check uniform in $a$.

* The binary discriminant in $u$ has degree at most 66 in $a$. At $D=0$ it has order at least 15. In $q=1/u$ the [initial part at infinity](cyclic-prym-wave-descent.md#vertical-classes-for-the-u-line) has terms $-27z^2D^3-4(w^2/4)^3q^6$. Thus six roots have distinct nonzero leading multiples of $\sqrt D$, contributing one per pair. The remaining finite sextic is squarefree, checked at $x=1,z=3$ modulo 1009.
* At that same specialization the discriminant has degree 66. The quotient by $D^{15}$ is coprime to $D$ and to the principal subresultant of index one of $P,P_u$, of degree 63 in $a$. These nonvanishings hold generically, since the residual degree is the full 51. Away from $D=0$ the leading coefficient $-27z^2D^3$ in $u$ is nonzero, so the gcd with $P_u$ has degree at most one. The leading coefficient of the discriminant in $a$ also proves squarefreeness at infinity.

### Variation of the normalized roots

In the [normalized coordinates](cyclic-prym-wave.md#normalization) the coefficients $A,B,C$ have rank two on **every** graph just considered. For a check set
$$
 \begin{gathered}
 n=1+x^6,\quad c=(kxD+ak^2w,\ kD+2ak^2(w+2k)x,\ k^2(1+a(w+4k))x^2)^t,\\
 E=\operatorname{diag}(2,3,4),\qquad H=\operatorname{diag}(2,1,0).
 \end{gathered}
$$
The shape vector is $n^{-E/6}z^{-H/3}c/D$. Take the matrix with columns $D c_i-D_i c$ for $i=x,z,a$ where subscripts here mean differentiation. Replace the first two columns $X,Z$ by $nX-x^5DEc,\ 3zZ-DHc$. This is the shape Jacobian up to invertible row and column scalings. Its determinant divided by $D^3$ is a polynomial $N$ of degree one in $a$. Hence rank two along the graphs is immediate except possibly on $N=0$ and at infinity. On $N=0$ replace the last row by $(nN_x,3zN_z,N_a)$. The determinant is nonzero there generically, checked at $x=1,z=3$. At infinity use the ratios of the linear coefficients of $c,D$ and differentiate the first two shapes in $x,z$. The determinant is again nonzero at $1,3$. The same specialization checks that no two of the three shapes vanish together anywhere under consideration.

This gives rank two even modulo projective motion of the marked roots, counting the double root just once. Write
$$
 p=-27v^{12}-54Cv^8-18ABv^7-(4A^3+54)v^6-27C^2v^4+
 (4B^3-18ABC)v^3+(A^2B^2-(4A^3+54)C)v^2-18ABv-4A^3-27 .
$$
A variation from a projective motion is a combination of
$$
                p',\qquad vp'-12p,\qquad v^2p'-12vp ,
$$
since the leading coefficient is fixed. The coefficient at degree eleven forces the first multiplier to vanish. Degree nine forces the last to vanish when $C\ne0$. When $C$ vanishes on the graph use degree eight and $AB\ne0$ instead. The variations at degrees six and zero are equal, forcing the middle multiplier to vanish if $A\ne0$. If $A=0$ use degree six directly. The remaining coefficients then give zero variation of $C,A^3,AB,B^3$, hence of $A,B,C$.

### From variation to holomorphic forms

On the smooth proper normalization of $Y^6=p(v)$ the holomorphic line of character $\zeta^{-1}$ is spanned by $\phi=dv/Y$. In the opposite character the holomorphic forms are
$$
             g(v)\,dv/Y^5,\qquad \deg g\le 8,
$$
with $g$ vanishing at the double root if present. These descriptions follow by orders at the branch points and infinity, using orders three and one for $v-v_0,Y$ over a double root $v_0$. Multiplication by $\phi$ gives exactly the pullbacks of all quadratic differentials on the line with at most simple poles at the distinct marked roots.

Consequently the Kodaira–Spencer map on this holomorphic line has rank two over the graph. Indeed pairing the variation of $\phi$ against the opposite forms tests the motion of the marked roots against all the indicated quadratic differentials. In a local parameter with $v-v_i=t^e$ the difference of lifts of a base derivative is the lift of the root velocity times $\partial_v$, up to sign and regular fields. Contract with the quadratic differential and sum residues. The factors $e$ over each root sum to six. This gives six times the usual cotangent pairing for distinct marks on the projective line, perfect modulo projective fields by Serre duality for the tangent bundle twisted down by the marks. This works with the double root moving along its stratum.

Now apply the [closedness argument](cyclic-prym-vertical.md#transport-and-closedness) on a smooth projective resolution of the threefold over the graph. A holomorphic two-form in the given character has mixed part $\eta\otimes\phi$ for a one-form $\eta$ on the base surface. Closedness gives $\eta\wedge\nabla\phi=0$ modulo holomorphic fiber classes. Rank two forces $\eta=0$. A pure base form has trivial character since the general fiber is connected. This proves the required vanishing on the strict curves in this case.

### Remaining components

We spell this out for the resolution of the branch followed by normalization and resolution of crossings in the forward proof. It suffices to work over a finite cover of the graph separating the geometric components of the general fibers and use the action of each stabilizer. The mixed and pure base description just used still applies to each component on a smooth model.

* At $D=0$ the strict finite sextic is squarefree. Its sixth-root cover is connected with no holomorphic forms of character $\zeta^{-1}$, by the pole of $du/W$ at infinity and the absence of any allowed finite poles for its rational multiplier.
* At $a=0,-1/4$ the branch multiplicities are four and five. Above any branch component of multiplicity prime to six or more generally not divisible by six, nontrivial inertia fixes the lifted component pointwise. This also takes care of the exceptional multiplicities two and three.
* The final multiplicity-six exceptional lines at the cusps and at infinity have connected residual covers, with exponents respectively $(1,2,3)$ and $(1,1,1,3)$ at the adjacent branches. In both cases the exponents add to six. With infinity on the line away from these marks, the inverse-character differential again has a pole at infinity with no allowed finite poles in the multiplier. Thus the mixed part vanishes. For these connected covers and the strict finite sextic, pure base forms cannot contribute either.
* Over a crossing of multiplicities $m,n$ the toric exceptional curves are rational, and the number of local sheets is $\gcd(6,m,n)<6$. The stabilizer of a sheet acts by the torus and preserves each exceptional curve. Hence the mixed part is zero and a pure base part cannot transform by the primitive character on this nontrivial stabilizer.

There are no further exceptional components over general $x,z$ for this model. This proves $\ker r\subseteq\ker A$, completing (1).

## How to use the result

It follows from (1) that
$$
        r(U)\ \xrightarrow[\ \sim\ ]{\ r(\alpha)\mapsto A\alpha\ }\ V_-
                \qquad\text{has inverse}\qquad v\longmapsto r(Bv)/36 .          \tag{2}
$$
In particular one can test a proposed compact output by pairing its transfer with a basis of $H^{1,3}(V^+(X))$. Equivalently pull those classes back by $A^t$ to $\bar W$ and restrict to the proposed threefold with its trace and character projections.

If the protected certificate exists, [one prime on $X$](cyclic-prym-single.md#one-irreducible-component) supports $V_-$ in full. Apply $B$ to a nonzero element of this sign. Its image on $\bar W$ is supported on divisors, since the composed correspondence from a resolved threefold has dimension three. By localization on $\bar W$ it comes from holomorphic two-forms on resolutions of primes. Its image under $r$ is nonzero by (1). Primes vertical over $(x,z,a)$ have zero image there by restriction. A horizontal prime gives a closed point of the proper curve over $\mathbb C(x,z,a)$. A branch point is fixed by the cyclic group, so cannot contribute. This gives a point and a holomorphic form as in the compact contribution test, whose moving term is nonzero modulo **all** adjoints. The converse is the forward proof.

Finally fix one successful point and use the Gysin map of its model followed by $JL$ with the rational projections on the two signs together. This rational correspondence has nonzero protected image. The projected rank theorem gives all 67 directions from the same threefold, hence all 26 after taking our sign. The equivariance of $L,J$ identifies this last projection with taking the specified character on $\bar W$. Apply (2). Thus one may equally test whether **one fixed nonzero dual class** pairs nontrivially as the holomorphic form varies on that model.

The dimension here concerns precisely the image in (2). The full quotient also receives classes from opens, for example the [moving traces of logarithmic forms](cyclic-prym-wave-trace.md). Identifying a particular field expression with a particular compact lift requires tracking it on proper curve families, since generic field exactness already allows moving poles.

## Verification

~~~sh
d=research/cyclic-triple-residual
for t in wave wave_system wave_descent wave_inverse; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy and python-flint. The new replay checks the incidence, the degree-51 residual discriminant and degree-63 subresultant modulo 1009, the shape Jacobian and the two exact resultant gcds. For the geometric inputs see the forward proof and the separately documented checks in the rank theorem.

# A direct adjoint interpolation test on the sextic

**Exact criterion for review.** Let $X=(F=0)$ be the [fixed smooth sextic](../../data/cyclic-triple-residual/instance.rec) in $\mathbb P^5$, in coordinates $Z=(u,v,T,x,y,w)$. Let $D$ have degree $d$ and cut a **reduced** divisor $Y$ on $X$. On a certain closed subscheme $\Sigma$ of the singular locus of $Y$, the six ratios $D_i/F_i$ glue to a section of degree $d-6$, using subscripts for partial derivatives. Take $A=u^3x^3$.

Then $Y$ supports the protected class exactly when multiplying this section by $A$ gives a section which **cannot** be interpolated by a degree-$d$ polynomial. In particular a positive answer can be proved using only a suitable subscheme of $\Sigma$. Section 2 gives a search starting from a surface without specifying the denominator first. Sections 3–5 give restrictions on the adjoint scheme, the surfaces over the singularities and the numerators of a successful denominator.

This uses the [single-support theorem](cyclic-prym-single.md), the [residue and support results](../../docs/01-certificates.md) and a normal derivative calculation. The argument and [replay](cyclic_prym_adjoint.py) were prepared with OpenAI Codex assistance. No successful center or Lean certificate is asserted.

## 1. The section on the adjoint scheme

Let $p\colon\widetilde Y\to Y$ be the disjoint union of resolutions of the components and $f\colon\widetilde Y\to X$ the resulting map. Use the adjoint ideal on the smooth fourfold $X$,
$$
 \mathcal I_{\Sigma/X}=\operatorname{adj}_X(Y)
      =\pi_*\mathcal O_{\widetilde X}(K_{\widetilde X/X}-\pi^*Y+Y'),
$$
for an embedded resolution with smooth disjoint strict transforms $Y'$. Write $I_\Sigma\subset S=\mathbb C[Z]$ for the saturated homogeneous ideal of $\Sigma$ in $\mathbb P^5$. By adjunction, triviality of $\omega_X$ and [Grauert–Riemenschneider vanishing](https://doi.org/10.1007/BF01403182) the trace is an inclusion
$$
   p_*\omega_{\widetilde Y}\subset\omega_Y=\mathcal O_Y(d),\qquad
   \omega_Y/p_*\omega_{\widetilde Y}=\mathcal O_\Sigma(d).
$$
Indeed push down the residue sequence of $Y'$ on $\widetilde X$. The resulting subsheaf of $\omega_Y$ is the image of $\omega_X(Y)\otimes\mathcal I_{\Sigma/X}$. One may use any resolution of the components by birational invariance of the canonical direct image. In the singularity test here use this adjoint ideal even when a multiplier ideal just below coefficient one would be trivial.

The ideals contain $F,D$ and all $F_i D_j-F_j D_i$. To see the last assertion, any local vector field $v$ on $X$ contracts a nowhere vanishing four-form $\Omega_X$ to a holomorphic three-form whose pullback to $\widetilde Y$ is holomorphic. Via adjunction its trace on $Y$ is $v(D)$ up to the common sign and local line trivializations. The identity holds on the smooth locus and hence on the reduced divisor since $\omega_Y$ is invertible. Apply this to the tangent fields $F_i\partial_j-F_j\partial_i$ on the cone, in local projective trivializations. Euler terms only add a multiple of $D$.

Since the $F_i$ have no common zero on $X$, there is a unique
$$
     \lambda_D\in H^0(\Sigma,\mathcal O_\Sigma(d-6)),
             \qquad D_i|_\Sigma=F_i|_\Sigma\,\lambda_D\quad(0\le i\le5).
$$
Replacing $D$ by $D+FQ$ changes $\lambda_D$ by a polynomial restriction. For every sextic $A$ let $\gamma_A\in H^{3,1}(X)$ denote the graded double-pole class. Then
$$
 \boxed{\quad
 f^*\gamma_A=0
  \ \Longleftrightarrow\
 A\lambda_D\in\operatorname{im}
   \big[S_d\longrightarrow H^0(\Sigma,\mathcal O_\Sigma(d))\big]
  \ \Longleftrightarrow\
 \exists B\in S_d\quad A D_i-B F_i\in I_\Sigma\quad\text{for all }i .
 \quad}                                                              \tag{1}
$$

For the proof, the double-pole Čech representative in $H^1(X,\Omega_X^3)$ is contraction of $\Omega_X$ with differences of the local normal lifts $n_i=(A/F_i)\partial_i$, up to a fixed nonzero scalar. This follows from the normal sequence or the [double-pole construction](../../docs/01-certificates.md#residues-of-forms-with-higher-poles). On restriction to the resolution these differences, written by adjunction, are exactly the differences of the sections $(A/F_i)D_i$ of $\omega_Y$ on the indicated opens. Hence $f^*\gamma_A$ is, up to that scalar, the connecting class of $A\lambda_D$ in
$$
             H^1(Y,p_*\omega_{\widetilde Y})
                 =H^1(\widetilde Y,\omega_{\widetilde Y}).
$$
The equality follows by Grauert–Riemenschneider vanishing and finiteness of normalization. The global sections of $\omega_Y$ lift to $S_d$ by the complete intersection restriction sequences. This proves the first equivalence. The second follows by the open cover where the $F_i$ are nonzero.

For a nonzero protected label the class is in $V^{3,1}$. The pullback is nonzero precisely when the projected Gysin is nonzero, by duality and the [full unprojected image](cyclic-prym-single.md#the-projected-rank). Indeed a nonzero pullback pairs with a holomorphic two-form after conjugation, and any nonzero projected image contains the whole protected space even before projection. By the [normal crossings support argument](cyclic-prym-single.md#one-irreducible-component), this is equivalent to support on $Y$. Thus for the specified $A$ success means **failure** of the linear system in (1).

## 2. Starting from a center

Let $W\subset X$ be an integral surface. For a fixed $d$ solve the homogeneous linear conditions
$$
         D\in S_d,\qquad \lambda\in H^0(W,\mathcal O_W(d-6)),\qquad
                        D_i|_W=\lambda F_i|_W\quad(0\le i\le5).        \tag{2}
$$
It suffices that some solution have $A\lambda$ outside the image of $S_d$ on $W$. In particular this can be checked by linear algebra with the section spaces and restriction maps of the center.

Euler gives $D|_W=0$. The derivative condition means $D|_X$ vanishes at least doubly at the generic point of $W$. If $Y$ is reduced, blowing up the smooth generic center of codimension two gives discrepancy one and order at least two. Hence the adjoint ideal vanishes there and $W\subset\Sigma$ as a reduced subscheme. Now use (1).

One need not assume reducedness in this **sufficiency** test. A multiple of $F$ gives polynomial interpolation immediately. Otherwise factor on $X$ and lift, writing
$$
                  D=FQ+\prod_j D_j^{m_j}
$$
up to a nonzero scalar on the product, with the $D_j$ cutting prime divisors. Such lifts exist by Lefschetz for $\operatorname{Pic}(X)$ and the restriction sequences. If two factors through $W$ occur, counting multiplicity, the derivatives on $W$ give $\lambda=Q|_W$. Otherwise exactly one simple factor $D_1$ contains $W$. The remaining product $R$ is generically nonzero on $W$, so $D_1|_X$ is singular along $W$ and $W$ lies in its adjoint scheme. Then $\lambda=Q+R\lambda_{D_1}$ on $W$ by differentiation and equality on a dense open. Interpolation for $A\lambda_{D_1}$ on the adjoint scheme of $D_1$ would give interpolation for $A\lambda$. Thus a failure discovers a prime support.

If $W$ is smooth, (2) modulo the obvious polynomial sections has the following formulation with $\mathcal I_W$ in $\mathbb P^5$. Find a class in
$$
 \ker\left[H^1(\mathcal I_W(d-6))
        \xrightarrow{\ F\ } H^1(\mathcal I_W^2(d))\right]
$$
whose product by $A$ is nonzero in $H^1(\mathcal I_W(d))$. Indeed multiplication by $F$ embeds $\mathcal O_W(d-6)$ in $\mathcal O_{\mathbb P^5}/\mathcal I_W^2$ twisted by $d$, since $W$ and $X$ are smooth. A lift of $F\lambda$ on this first infinitesimal neighborhood is exactly a $D$ in (2), by the conormal sequence. Apply the connecting maps to the two ideal sequences.

More generally, for a reduced divisor $Y$ and a smooth center of codimension $c\ge2$ in $X$ of multiplicity $m\ge c$ in $Y$, the same blowup shows that $\Sigma$ contains the subscheme of $X$ defined by the $(m-c+1)$st power of the ideal of the center. One may use ratios $D_i/F_i$ on this smaller scheme in (1) for a sufficient test.

## 3. Saturation and the Jacobian ring

Set
$$
 \mathcal M_t=H^1(\mathbb P^5,\mathcal I_\Sigma(t))
       =\operatorname{coker}\big[S_t\longrightarrow
                         H^0(\Sigma,\mathcal O_\Sigma(t))\big],
 \qquad e_D=[\lambda_D]\in\mathcal M_{d-6},
$$
with $S_t=0$ for $t<0$. These are graded pieces of a module under multiplication by polynomials. In particular
$$
                I_\Sigma+J(F)\subset \operatorname{Ann}_S(e_D)        \tag{3}
$$
since $F_i\lambda_D$ are polynomial restrictions. One also has $\dim\mathcal M_d=h^{2,0}(\widetilde Y)$ and $\mathcal M_t=0$ for $t>d$. For the first assertion use Section 1 and $H^1(Y,\omega_Y)=0$. For the second use
$$
 0\to\mathcal O_X(t-d)\to\mathcal I_{\Sigma/X}(t)\to
                 p_*\omega_{\widetilde Y}(t-d)\to0 .
$$
Apply Kawamata–Viehweg vanishing to the pullback of the positive twist to each resolution, using Grauert–Riemenschneider and the vanishing of the intermediate cohomology of the line bundles on $X$.

Suppose now that $Y$ contributes. In degree six the annihilator in (3) consists of the polynomial kernel of $f^*$ in (1). **Every element of this kernel has zero projection to $V^{3,1}$ in the Jacobian quotient.** Indeed it pairs trivially with the conjugates of all Gysin images and these include $V^{3,1}$ itself. The diagonal projector is self-adjoint and the pairing on $V$ is nondegenerate. This implication also applies to mixed-character elements of the kernel.

Write $R=S/J(F)$, $V_6\subset R_6$ for the label space and $V_{18}\subset R_{18}$ for its dual summand under the degree-24 socle pairing. By dual summand we mean the annihilator under the pairing of the complementary characters in degree six. Then
$$
 \frac{I_\Sigma+J(F)}{J(F)}
   \ \subset\ \frac{\operatorname{Ann}_S(e_D)}{J(F)}
   \ \subset\ \operatorname{Ann}_R(V_{18}).                         \tag{4}
$$
In fact multiply an annihilator element of degree $j\le6$ by all degree $6-j$ elements, then use perfect pairing. Higher degrees kill $V_{18}$ automatically. This is complementary to the [denominator condition](cyclic-prym-single.md#the-jacobian-ideal-and-the-octic-direction) $[D]\in\operatorname{Ann}_R(V_6)$. Condition (4) concerns **all equations of the saturated adjoint scheme**, with the dual degree in place of six.

The resulting lower bounds for **both** $\dim\mathcal M_{d-6+j}$ and the Hilbert function $\dim(S/I_\Sigma)_j$ are
$$
 \begin{array}{c|rrrrrrr}
 j&0&1&2&3&4&5&6\\\hline
 \text{lower bound}&1&6&21&56&121&156&67 .
 \end{array}                                                        \tag{5}
$$
Indeed each is at least the dimension of $R_j/\operatorname{Ann}_R(V_{18})_j$, by the cyclic submodule generated by $e_D$. To compute that dimension use the map multiplying by all monomials of degree $6-j$ and projecting to $V_6$. At the Fermat reduction modulo five this map sees exactly the box monomials dividing some box label. Distinct visible monomials have disjoint supports in the matrix, giving the displayed ranks. The [regular sequence and box argument](cyclic-prym-single.md#the-jacobian-ideal-and-the-octic-direction) allows reduction and gives lower bounds in characteristic zero. Equality for the map follows because every remaining box monomial has a weight which cannot reach a label weight by adding **any** monomial of the complementary degree. The replay checks both counts. In particular $I_\Sigma$ has no equations through degree three, and the only possible quartics lie in
$$
                       T^2\langle u^2,ux,uy,wx,wy\rangle .
$$

If $\Sigma$ is finite, its length is at least $312+(d-6)$ for $d\ge8$. Indeed the Hilbert function at $d-1$ is at least $156+(d-6)$ by (5) at degree five and strict growth until saturation. Its deficit from the length there is at least 156 by the other half of (5). For strict growth take a general linear nonzerodivisor on the saturated coordinate ring. Its Artinian reduction has Hilbert function the first differences and cannot have a gap.

## 4. One surface over the singular locus

Let $S_0=\operatorname{Sing}(Y)_{\mathrm{red}}$ and take a resolution isomorphic off $S_0$ with $E=f^{-1}(S_0)_{\mathrm{red}}$ a simple normal crossings divisor on $\widetilde Y$. If $Y$ contributes, at least **one** of its smooth surface components $E_j$ must satisfy
$$
                             h^{2,0}(E_j)\ge67 .                     \tag{6}
$$
Here and below components refer to the exceptional or boundary divisor $E$, including the surfaces over a conductor.

Indeed $H^2(Y)=H^2(X)$ by weak Lefschetz. One proof uses that $X\setminus Y$ is smooth affine of dimension four, so its compactly supported cohomology vanishes below degree four. In particular $F^2 H^2(Y)=0$. The mixed Hodge exact sequence for the proper modification square contains
$$
      H^2(Y)\longrightarrow H^2(\widetilde Y)\oplus H^2(S_0)
                     \longrightarrow H^2(E).
$$
It follows by strictness that $H^{2,0}(\widetilde Y)$ injects by restriction into the sum of the $H^{2,0}(E_j)$. Here the kernel of restriction from $H^2(E)$ to the components has weights at most one by the normal crossings spectral sequence, so contributes no $F^2$.

Filter the source $H^2(\widetilde Y)$ by the successive kernels of restriction to $E_1,\ldots,E_j$. On the $(2,0)$ pieces the projected Gysin rank starts at 67 and ends at zero. At every step it is either zero or 67. For precision, the [projected rank proof](cyclic-prym-single.md#the-projected-rank) applies with the images of these kernels included among the constructed subspaces. The operations added are kernels of algebraic pullbacks between smooth projective sources followed by a correspondence image. Spread the finite diagram to a smooth connected parameter base and specialize to a number field as in that proof. Kernels and images of the local systems commute with specialization, with constant final image in the target. Over the number field the comparison isomorphisms commute with the morphisms and their kernels, and the filtrations are strict. Thus the same conjugate-span, minimal-rank and projection arguments apply. No inverse Lefschetz correspondence on a threefold is needed.

At the first drop the quotient on $(2,0)$ has dimension at least 67 and embeds into $H^{2,0}(E_j)$. This proves (6). For example if the only singularities are isolated ordinary multiple points with smooth projective tangent cones, at least one point has multiplicity **at least ten**. Indeed the individual exceptional surfaces in the single blowups have $h^{2,0}=\binom{m-1}{3}$ for multiplicity $m$, by adjunction in $\mathbb P^3$. Even many ordinary points of multiplicity at most nine cannot suffice.

## 5. A congruence for the normalized numerator

If $Y$ contributes, each protected label $A$ admits an ordinary normalized numerator $N=(N_i)$ of degree $d+1$ with the simultaneous properties
$$
 \boxed{\qquad
 N(F)=DA,\quad D\operatorname{div}N-N(D)\in(F),\quad
          Z_iN_j-Z_jN_i\in I_\Sigma\quad\text{for all }i,j .
 \qquad}                                                             \tag{7}
$$
The last inclusion imposes radiality on the full adjoint scheme. This statement requires no equivariance of $Y$.

Choose $\theta\in H^{2,0}(\widetilde Y)$ with Gysin equal to the desired class, possible by the [unprojected image](cyclic-prym-single.md). Pullback of a one-form followed by wedging with $\theta$ gives a morphism
$$
             \Omega_X^1|_Y\longrightarrow p_*\omega_{\widetilde Y}
                      \ \subset\ \omega_Y=\mathcal O_Y(d),\qquad
             \alpha\longmapsto \theta\wedge f^*\alpha .
$$
Thus we have a section of $T_X(d)|_Y$. View it in $T_{\mathbb P^5}(d)|_Y$ and lift by the Euler sequence to six degree-$(d+1)$ polynomials $N_i$. The obstruction vanishes since $H^1(Y,\mathcal O_Y(d))=0$, and the sections on $Y$ lift to polynomials by the complete intersection sequences. Pairing with $Z_i\,dZ_j-Z_j\,dZ_i$ proves the last condition of (7). Tangency to $X$ on $Y$ gives $N(F)=D A'+FB$ for some sextic $A'$ and degree-$d$ polynomial $B$. Subtract $(B/6)$ times the Euler field to eliminate the $F$ term.

Here is the identification of $[A']$ in $R_6$. Delete $\operatorname{Sing} Y$ from $X$ and use the local lifts $n_i=(A'/F_i)\partial_i$. On each such chart
$$
                 \alpha_i=\iota_{N/D-n_i}\Omega_X
$$
is a three-form with at most simple pole on the smooth divisor. The field is tangent to $X$. The numerator along $Y$ is tangent also to $Y$, since $dD$ pulls back to zero in the wedge morphism. Hence $\alpha_i$ is logarithmic, and its residue is $\theta$ up to a common sign by the construction via adjunction. The differences give the double-pole cocycle for $A'$ up to sign. The log residue connecting map is the Gysin map up to the common normalization. Equivalently, in Dolbeault cohomology the Gysin is represented by integration of $\theta$ over the divisor and this description restricts to the smooth open. This calculation determines the class already on $X$ because $H^1(X,\Omega_X^3)$ injects upon removing a closed subset of codimension at least two, by local cohomology for a locally free sheaf.

Consequently after scaling $N$ the difference $A'-A$ lies in $J(F)_6$. Subtract $D$ times a linear field realizing that difference on $F$. This preserves the residue and the radiality, and achieves the first equality in (7). From now on use $A$ also in $n_i$.

It remains to check the divergence. Closedness of the holomorphic two-form $\theta$ makes $d\alpha_i$ regular across the smooth part of $Y$ by the log residue sequence. On the cone $N/D-n_i$ has degree-one components and kills $F$ identically. Its divergence against $\Omega_X$ is ordinary divergence restricted to $X$, by commuting with the Euler field and taking residue of the ambient volume divided by $F$. Thus $\operatorname{div}(N/D)$ is regular on $X$ outside codimension at least two. It is a constant $c$ on the smooth projective $X$. By the [key differential identity](../../docs/01-certificates.md#the-key-equation), the double-pole class of $A$ on $X\setminus Y$ is now $c[\Omega_X]$ there. It vanishes there since it is a Gysin image and the protected character has no $(4,0)$ part. The restriction of a nonzero $(4,0)$ class to this open cannot be zero by the Gysin support description. Thus $c=0$, which proves the second equation of (7).

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_adjoint.py
~~~

The finite calculation checks the weights and ranks in (5), the quartic list and the ordinary point threshold in (6). The adjunction, Hodge, comparison and numerator arguments require mathematical review.

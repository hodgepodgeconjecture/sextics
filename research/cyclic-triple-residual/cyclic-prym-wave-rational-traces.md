# Rational traces on the wave curve

**Theorem for review at the protected coefficients.** Set $K=\overline{\mathbb C(x,a)}$, leaving $z$ rational. The part of the Jacobian of the [wave curve](cyclic-prym-wave-moment.md#the-field-and-the-moment) in the two primitive sixth-root characters has
$$
 \boxed{\displaystyle
 \Pi_6\operatorname{Pic}^0(C)(K(z))\otimes\mathbb Q
       =\mathbb Q(\zeta)\,p^*(e_0-O).}                                  \tag{1}
$$
Here $p:C\to E$ is the degree twelve map after adjoining the reference scales. The generator is the [boundary product](cyclic-prym-wave-base-factor.md#the-two-curves) and descends. In particular the contribution in the rank-nine kernel is torsion. The proof uses an auxiliary threefold, its second derivatives and the three sections at infinity of a plane cubic.

Two consequences matter for a construction.

* After the full unweighted field trace over $K(z)$, **all five absolute tests are zero**, before the extra parity sum. This applies to arbitrary moving points.
* In [wave equation (8)](cyclic-prym-wave.md#the-moving-term), we can explicitly identify the correction for a whole trace with one common closed weight. It is a connection derivative, hence absorbed by the wave and seven third-order adjoints. For a trace of elliptically balanced triples the correction uses a single principal divisor up to a multiple.

Thus we can remove the common weight on each such trace. A successful construction must retain a varying part across the sheets over $K(z)$. In particular the $u$-dependent weights in the boundary product play an essential role. This statement allows arbitrary finite extensions in $x,a$ and does **not** dispose of weights on general covers in $z$. The [replay](cyclic_prym_wave_rational_traces.py) checks rational identities and the two derivative tests. The [protected certificate](../../data/cyclic-triple-residual/instance.rec) remains open. Prepared with OpenAI Codex assistance.

## Setup

Use the notation of the [moment calculation](cyclic-prym-wave-moment.md#the-field-and-the-moment), writing $n=1+ak^2$, $k=5/7$, $D=z^2-4n$, $h=a^4(1+4a)^5$. In particular
$$
 \begin{gathered}
 q=-zR^3+mR^2+b uR+u^6+c u^2+1+x^6,\qquad \Delta=\operatorname{disc}_R q,\\
 m=kx+ak^2(z^2-4)/D,\quad b=k+2ak^2(z^2-4+2k)x/D,\quad
 c=k^2(1+a(z^2-4+4k))x^2/D,\\
 C\colon W^6=hD^3\Delta,\qquad Z^3=z,\quad \theta=h^{1/6}\sqrt D,\quad Y=W/\theta,\\
 I=m^2+3zbu,\qquad J=2m^3+9zmbu+27z^2(u^6+c u^2+1+x^6),\\
 p=(I/(Z^2Y^2),J/(zY^3)),\qquad E\colon V^2=4U^3-27,\quad \omega=dU/V .
 \end{gathered}                                                         \tag{2}
$$
Take the smooth complete model of $C$ and a primitive sixth root $\zeta$. Put $\tau W=\zeta W$ and $\Pi_6=\sum_{i=0}^5(\zeta^i+\zeta^{-i})\tau_*^i/6$. The action on $E$ induced by $\tau$ is $A_\zeta:(U,V)\mapsto(\zeta^{-2}U,\zeta^{-3}V)$ with $A_\zeta^*\omega=\zeta\omega$. Scale changes also act by these automorphisms. Consequently the complementary projector
$$
                   Q=1-p^*p_*/12
$$
descends over $K(z)$ and commutes with $\Pi_6$. Both its actions on divisors and on cohomology will be used. The main task is to show that $Q\Pi_6$ gives zero in (1).

## A flat section test

At general $x,a$ consider the smooth weighted threefold
$$
 \begin{aligned}
 \mathcal Y &: B^3=F\ \subset\mathbb P(1,1,1,1,2),\\
 F &= U_0^6+v^6+(1+x^6)y^6+w^6\\
   &\quad + k(x U_0^3v y^2+x U_0^2 w^2 y^2+ U_0 v y^3w)
           + a k^2(U_0^3+U_0 y w+x v y^2)^2 .
 \end{aligned}                                                         \tag{3}
$$
Smoothness follows already at $x=a=1$ modulo five by the diagonal equation. Write $\epsilon$ for a primitive cube root. Let $\gamma$ multiply $U_0,w$ by $\epsilon,\epsilon^{-1}$ respectively and $\rho$ multiply $B$ by $\epsilon$.

**Lemma.** In $H^3(\mathcal Y)$, $\gamma$-invariant and with $\rho^*=\epsilon$, there is no nonzero flat local section of type $(2,1)$ as $x,a$ vary.

Use the hypersurface residue description with $P=F-B^3$, suppressing the weighted projective volume. This description also follows by taking the ordinary smooth sextic with $B=s^2$ and the invariants for $s\mapsto-s$. Indeed the volume then has a factor $s$, the map lifting $\rho$ multiplies $s$ by a square root of $\epsilon$, and the exponent of $s$ for the indicated character is exactly one in the ordinary Jacobian box $0,\ldots,4$. The hypersurface has no ambient third cohomology.

Let $\mathcal J$ be the Jacobian ring of $F$ in its four variables. The graded pieces for poles one through three are $\mathcal J_{0,6,12}$ respectively, restricted to $\gamma$-invariants, of dimensions $1,24,13$. These counts follow by the equivariant complete intersection Hilbert series or specialization to the smooth diagonal equation. A local section in filtration two can be written
$$
                      G/P^2+l/P
$$
in residue notation with $G$ in a fixed monomial complement in degree six. For $t,r\in\{a,x\}$ use subscripts for parameter derivatives, and $i$ for spatial derivatives. Flatness at pole three first gives
$$
                     G F_t=\sum_i H_{t,i} F_i .                          \tag{4}
$$
Choose the degree seven lifts locally. At pole two we then have
$$
                   G_r=\operatorname{div} H_r + l F_r \quad\text{in }\mathcal J_6,
$$
since reducing $2\sum_i H_{r,i} F_i/P^3$ gives $\operatorname{div}H_r/P^2$. Differentiating (4) and substituting now gives
$$
   (\operatorname{div} H_r + lF_r) F_t + G F_{tr}
                  -\sum_i H_{t,i} F_{ir}=0 \quad\text{in }\mathcal J_{12}. \tag{5}
$$
The choice of lifts makes no difference. Koszul syzygies give zero for the last term and their divergence vanishes in the ring by symmetry of the Hessian.

At $(x,a)=(2,1)$ and again at $(4,3)$ modulo $1009$ the first test has rank twenty on the 24 coefficients. The second has rank five on the four remaining coefficients and $l$. For the lift to characteristic zero, choose independent gradient multiples and pivot columns as in the replay. The complementary dimensions in degrees six and twelve agree with the generic counts. The same minors therefore define a monomial complement, quotient coordinates and a linear lift by the pivot columns even off the kernel of (4). This lift is exact on that kernel. Using it in (5) gives a combined linear test of rank 25 by specialization. No assumption that the first rank stays twenty is needed. This proves the lemma.

## Recovering a divisor from the threefold

Let $S$ be a smooth projective model of the wave surface over the $z$-line at general $x,a$. Retain the proper curve family over a sufficiently small base open. Start with a divisor over $K(z)$, take its closure, and write $\delta$ for the $\tau^*=\zeta^{-1}$ component of its cohomology class on $S$. Use equivariant models throughout. We will show
$$
        Q\delta=0\quad\text{on the proper family over a }z\text{-open}.  \tag{6}
$$

These are fiberwise cohomology arguments over the complex numbers. The divisor and the constructions spread over an open of a generically finite cover of the $x,a$-plane. Take smooth projective models and closures of the correspondences over a smaller open. Algebraic correspondences then act on flat sections and preserve Hodge type in the degrees used below. In particular the divisor class is flat. One may work with a countable algebraically closed field of definition for any given data and take algebraically independent complex values of $x,a$ over that field. This realizes the geometric generic parameters while allowing variation for the lemma.

### The incidence of a root in a pair

On $y=1$ put $u=v$, $R=U_0 w$, $\alpha=\sqrt n U_0^3$ and
$$
 \ell=k(xu+2ak(R+xu)),\qquad M=u^6+1+x^6+k(xR^2+uR)+ak^2(R+xu)^2 .
$$
Equation (3) gives
$$
              \alpha^4+(\ell/\sqrt n)\alpha^3+(M-B^3)\alpha^2+nR^6=0.
$$
For a pair of roots take $j$ to be their product divided by $\sqrt n R^3$. Set $z=\sqrt n(j+j^{-1})$, $\sqrt D=\sqrt n(j-j^{-1})$. By the [quadratic factorization](cyclic-quartic-pairs.md#the-six-pairs) the pair space is
$$
              B^3=M-zR^3+\ell^2/D=q(R).
$$
The involution $\iota:j\mapsto j^{-1}$ exchanges complementary pairs. Work first on the open $\mathcal B$ where $j$ ranges over a suitable open with $zD\ne0$, $u$ is finite with $\Delta\ne0$, and $R,B$ are affine. This is smooth over the open in $j,u$.

Compactify smoothly to $\bar{\mathcal B}$ with a morphism to the weighted base $[v:y:R:B]$, of weights $1,1,2,2$, retaining $\mathcal B$. The map from $\mathcal Y$ is finite since the displayed coordinates have no common zero there and pull back $\mathcal O(2)$ to an ample bundle. The pair map on $\mathcal B$ is quasi-finite off $R=\ell=M-B^3=0$ by the equation in $z$. This exceptional set has codimension at least two since then $u=0$ and $B^3=1+x^6$.

Let $\mathcal A$ be the closed incidence from $\bar{\mathcal B}$ to $\mathcal Y$, precomposed with $(1-\iota)/2$. On the product with the second factor restricted to the quasi-finite open we have
$$
                          \mathcal A^t\mathcal A=3(1-\iota).
$$
Indeed the composition is supported on the fiber product over the weighted base, quasi-finite over the first factor after restriction. Its dimension-three components dominate that factor, so the calculation on the finite étale locus suffices. Each common quartic root gives three choices on (3). The matrix of common-root counts on pairs is $1-\iota$ plus the all-ones matrix. This is the same [incidence argument](cyclic-prym-wave-descent.md#the-pair-space-back-to-the-sextic) one dimension lower. Removal of codimension at least two is injective on degree three by purity. Thus for an anti-invariant class killed by $\mathcal A$ we get vanishing on $\mathcal B$.

### The plane cubic and localization

Over the open of $j,u$ above, complete $B^3=q(R)$ to a smooth plane cubic. On the finite étale cover adjoining $W$ we have a degree three map $\varphi$ to $E$ by the [binary cubic identities](cyclic-prym-wave-lines.md#the-extra-elliptic-map),
$$
 \begin{gathered}
  H=q_R^2-3q q_{RR}/2,\quad N=2q_R H-3q H_R,\quad N^2=4H^3-27\Delta q^2,\\
  \varphi=\left(\frac H{B^2Y^2},\frac N{B^3Y^3}\right).
 \end{gathered}
$$
The three simple zeros of $B$ map to $O$ with multiplicity one and there are no other poles. The map extends at infinity by homogenization. The differential $\varphi^*\omega$ has factors $\zeta,-1,\epsilon$ under $W\mapsto\zeta W$, $\iota$ with $W$ fixed, and $\rho$ respectively.

Pull back $\delta\boxtimes[\omega]$ from $S\times E$ on this cover by the projection to $S$ and the map $\varphi$. Trace it to $\bar{\mathcal B}$, using the closure of the graph correspondence, then project to the anti-invariant part for $\iota$ and eigenvalue $\epsilon$ for $\rho^*$. The projections preserve the indicated trace on $\mathcal B$. The resulting compact class has type $(2,1)$ and is flat as $x,a$ vary. Its image under $\mathcal A$ is $\gamma$-invariant by the root choices, and has $\rho^*=\epsilon$ by equivariance. The lemma makes that image zero. By incidence the trace vanishes on $\mathcal B$.

Now adjoin $Z$ to the base, writing $\Gamma$ for the complete curve of $Z,\sqrt D$ over $z$ and $A$ for the open of $\Gamma\times\mathbb A^1_u$ over which we work. On the **complete** cubic over $A$ take the trace of the same product via the finite étale $W$-cover. This is a class of weight three by functoriality from the pure product. It vanishes off the three disjoint sections
$$
                            B/R=-\epsilon^i Z\quad(R=\infty).
$$
By localization it is a sum of Gysin images from $H^1(A)(-1)$ on the sections. By strictness for weights it suffices to take the weight-one part of $H^1(A)$, which comes from $H^1(\Gamma)$ by compactification. Here it matters that we localize **before** pulling the equation back to the $W$-cover.

Pull back to this cover. On the left we have six times the product since the two characters cancel. Push forward by $\varphi$ over the covered base, giving eighteen times $\delta\boxtimes[\omega]$ there. On the right each section gives the graph of $p$ up to an elliptic automorphism, multiplied by the class from $\Gamma$. Indeed the leading coefficients of $H,N$ are $I,-J$ in degrees two and three. Cup with a class in $H^1(E)$ pairing to one with $[\omega]$ and integrate over $E$. On a graph this just pulls back the chosen class by the graph map. We conclude that $\delta$ on the open wave surface after base change lies in the span of
$$
                           H^1(\Gamma)\smile p^*H^1(E).                \tag{7}
$$

Extend back to the proper curve family over the open of $\Gamma$. The maps $p$ extend there by (2) and the [regularity calculation](cyclic-prym-wave-moment.md#regular-one-forms-on-the-family). The difference in degree two is supported on the missing divisors. At finite $u$ these are fixed by $\tau$ since $W=0$. The six sections at $u=\infty$ have leading values
$$
                   (W/u^2)^6=-27z^2hD^3.
$$
Over $\Gamma$ the six values are constants times $Z\sqrt D$ and are transitive under the Galois group over $z$ with $W$ fixed. Average the equality over this group and project to the primitive character. The sum of the six sections is $\tau$-invariant, so all boundary terms disappear. The space (7) is preserved, and is killed by $Q$ by the projection formula for the degree twelve map to the family of elliptic curves. Trace down to obtain (6). The conjugate argument gives the other primitive character.

## From cohomology to linear equivalence

We need to exclude an ambiguity from $\operatorname{Pic}^0(S)$. On $C$ the character $\zeta^{-1}$ has holomorphic line $du/W$, already killed by $p_*$ since $\omega$ has the opposite character. The full character has dimension ten by the count of forms $du/W$ and the nine conjugates from $u^i du/W^5$, $0\le i\le8$. Thus the kernel of elliptic trace has dimension nine.

The line and its first eight $z$ derivatives span this kernel. Here is the curve derivative test of the replay, now with $x,a$ fixed. Use $P_0=D^3\Delta$ and write $f=P_0|_{z=3}$. For $i=0,\ldots,7$ form
$$
        g_0=1,\qquad g_{i+1}=6P_0\partial_z g_i-(6i+1)g_i\partial_z P_0 .
$$
At $x=2,a=1,z=3$ modulo $1009$, $f$ has degree twelve and is squarefree. In degrees zero through 96 take the columns
$$
 \begin{aligned}
       6(u^j)' f -43u^j f' &\qquad(0\le j\le86),\\
       (g_i|_{z=3}) f^{8-i}&\qquad(0\le i\le8).
 \end{aligned}
$$
Their rank is 96. With common factor $du/(W f^8)$ the first columns are exact and the others represent $6^i$ times the successive derivatives. As in the [wave basis](cyclic-prym-wave.md#the-ten-relative-classes), a primitive can only have the form of a polynomial of degree at most 86 divided by $W f^7$, by projection to the character and pole orders at the branches and infinity. This proves independence over the function field.

The image of $H^1(S)$ in $H^1(C)$ consists of flat sections in $z$, with holomorphic and antiholomorphic parts separately flat because they come from the fixed surface. This remains true after $Q\Pi_6$, as this is a flat Hodge projector. A flat holomorphic section in the opposite character pairs to zero with $du/W$ and hence with all its derivatives. By the perfect pairing on the kernels it is zero. A flat holomorphic section of character $\zeta^{-1}$ would make the line itself flat, also impossible. Conjugation handles the rest. This shows that restriction from $\operatorname{Pic}^0(S)$ followed by $Q\Pi_6$ is zero up to isogeny, by the corresponding map on tangent spaces.

Now take the rational divisor obtained by applying $Q\Pi_6$ to the original divisor on the proper family. The operations can be performed over the open by finite pullback and trace after scale extension, then descent. By (6) its closure has cohomology class a rational sum of vertical divisor classes on $S$, by localization. Subtract those classes using the vertical divisors themselves. A multiple is then in $\operatorname{Pic}^0(S)$. Restricting and applying the idempotent again gives zero up to torsion on the generic curve. The argument over complex values used above suffices over $K(z)$ as well. Triviality of a given integral multiple on the curve descends under field extension by base change for global sections of a degree zero line bundle. Apply this over the common field of definition of the data, using norms if a finite extension was made. For Jacobian points without specified representatives one can take a multiple by tracing a divisor representative from a finite extension.

### The elliptic part

Since $p_*p^*=12$, the remaining group up to isogeny is given by the equivariant maps $\Gamma\to E$. Choose $d^6=n$ and set $t=Z/d$, $y_1=\sqrt D/d^3$. Then
$$
  y_1^2=t^6-4,\qquad
  e_0=\left(3/t^2,3\mathrm i\sqrt3\,y_1/t^3\right).
$$
A generator acts by $(t,y_1)\mapsto(\epsilon t,-y_1)$, changing both $p$ and $e_0$ by $A_{-\epsilon}$. There is no constant contribution up to torsion, since $A_{-\epsilon}-1$ is an isogeny. Pullback of $H^1(E)$ is faithful on the maps modulo constants. The image of $\omega$ has to lie in the $-\epsilon$ line generated by $dt/y_1$, since the other holomorphic form $t\,dt/y_1$ has eigenvalue $-\epsilon^2$. Including the conjugate gives an upper bound of two over $\mathbb Q$ on equivariant Hodge maps. Indeed the complexified rational space of such maps injects into the space given by the two allowed entries. The two independent maps from $e_0$ and its complex multiplication attain the bound. These constant curves and any finite list of maps can again be studied over complex values of a field of definition. This proves (1).

## Application to moving poles

Let $\mathcal D$ be the sum of the conjugates of an allowed finite mark over $K(z)$, or any integral combination of such traces. By (1) and the action of the deck group, evaluation of any of the [five tests](cyclic-prym-wave-moment.md#five-tests-on-the-proper-curves) on $\mathcal D$ gives zero. Indeed these regular absolute one-forms transform by $\zeta$, so only $\Pi_6\mathcal D$ contributes. Evaluation respects linear equivalence by the [projective line argument](cyclic-prym-wave-triples.md). The trace of each test to $E$ is zero even as an absolute form. Its relative part vanishes by definition, so it is from the base, where the character is trivial. Thus evaluation on a pullback by $p$ gives zero. This includes variation in $x,a$, even though $K$ was held fixed for the surface argument.

There is a corresponding identity for the full connection. Write $\pi_-$ for the projector to $\tau^*=\zeta^{-1}$ using **pullback**, including on divisors. Use the notation
$$
       \nu_P=\frac{W_P}{u-u_P}\frac{du}{W},\qquad \phi=\frac{du}{W}
$$
for relative forms. The residue divisor of $\nu_P$ is $6\pi_- P$ since the residues at $\tau^i P$ are $\zeta^{-i}$. Choose a positive integer $m_0$ and a function $f_0$ with
$$
             \operatorname{div} f_0=m_0 Q\Pi_6\mathcal D,
$$
which exist by the proof above. On $E$ take a differential $\lambda$ with at most simple poles and residue divisor $\pi_- p_*\mathcal D$, using the induced action on $E$. This divisor has degree zero, so such a differential exists and can be projected to the indicated eigenvalue. Then
$$
    \boxed{\displaystyle
       \sum_{P\in\mathcal D}\nu_P=
       \frac{6}{m_0}\pi_-d_{\rm rel}\log f_0
           +\frac12 p^*\lambda+c_0\phi .}                              \tag{8}
$$
Sum with multiplicities. Indeed the right side without $c_0\phi$ has residue divisor
$6\pi_- Q\mathcal D+p^*\pi_-p_*\mathcal D/2=6\pi_-\mathcal D$. The remaining differential is holomorphic of character $\zeta^{-1}$, giving the scalar $c_0$. For a divisor with elliptic images summing to $O$ one may use $m_0\Pi_6\mathcal D$ itself as principal divisor and omit the elliptic term. In fact the elliptic projection has trivial class in this case, as the sum of the images and its translates by the group automorphisms are zero.

Differentiate (8) in the connection on relative forms modulo exact forms, with poles allowed. The logarithmic derivative contributes zero by the absolute $d\log$. The derivative of the elliptic term is a proper class pulled back from $E$ since the residues are locally constant, and is removed by $Q$. For every common closed two-form $\sigma$ this gives
$$
             \sum_{P\in\mathcal D}\Theta(P)\wedge\sigma
                         =\nabla\big(c_0[\phi]\sigma\big)
$$
with the [moving differential convention](cyclic-prym-wave-wedge.md#the-moving-differential). Affine changes of $u$ and rescaling $W$ for the wave normalization preserve $\nu_P$ and just rescale $\phi$. Hence this whole term belongs to the full adjoint image upon taking scalars. All these identities can be traced further with the physical reference scales held in common. They do not require the weights to be exact. For a general closed weight on a finite extension the mean over $K(z)$ is closed. Subtracting it leaves precisely the part to use for a construction modulo adjoints.

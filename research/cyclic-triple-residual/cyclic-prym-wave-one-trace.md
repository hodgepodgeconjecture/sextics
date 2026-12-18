# Rational closed weights on the 18 positions

**Result for review at the protected coefficients.** Use the [one-polynomial construction](cyclic-prym-wave-one-polynomial.md), with
$$
                         F=1+Q(u^6+x-1).
$$
The 18 moving positions alone generate the entire space of connection corrections, **including the elliptic direction**. They also carry a class surviving every adjoint after full physical trace. We give an approximation result combining these two properties with the formal solution.

Take any positive integer $N$. There are closed meromorphic two-forms on these positions, given over the finite position algebra with the sixth root. Use the projection off elliptic pullbacks. They give all of the following at once.

1. The moving class after full field trace and parity is nonzero modulo the wave operator and all seven third-order adjoints.
2. The projected physical moments for powers $0,1,2$ are exactly $0,0,\Omega/(9 Z^2\theta)$ over the field.
3. The scalar they supply in the full wave quotient is $B+e$ in the physical units $du\wedge\Omega/W$, with $e$ **rational** in $x,z,a$ and divisible by $(z-3)^N$ at the generic point of that plane. This can be done at once on any finite list of general planes $z=c$. The weights themselves agree with the formal ones through prescribed orders, with corresponding projected terms when taking the projection.

The moment with $u^2$ and the nonzero class already use the 18 positions. To implement the projection by literal additional poles, one may subtract one twelfth of the elliptic fiber of each position with the same weight. This kills the unweighted moment exactly. In that implementation the count including the original positions is at most $18\cdot12$ since each belongs to its own fiber.

The distinction between the rational and completed tests matters. Here the logarithmic seed certifies **noncompact** origin of the moving class. In particular the error does not disappear in the wave quotient, at any order. The scalar can depend on $N$. The construction gives no [protected certificate](../../data/cyclic-triple-residual/instance.rec). [Finite replay](cyclic_prym_wave_one_polynomial.py). Prepared with OpenAI Codex assistance.

## Connection corrections with no missing direction

Use the notation of [equations (1)–(3)](cyclic-prym-wave-one-polynomial.md#the-equation), $\phi=du/W$ and $\tau W=\zeta W$. Write $H$ for the ten-dimensional proper curve cohomology of pullback character $\zeta^{-1}$ and $H_0$ for its rank-nine kernel under trace to $E$. Use the projector $\pi=1-p^*p_*/12$ with the [degree twelve map](cyclic-prym-wave-moment.md#the-field-and-the-moment). We use $t$ for a moving root of $F$, with value $W_t$, and write
$$
       \nu_t=\frac{W_t}{u-t}\phi,\qquad \Theta_t=\nabla[\nu_t].
$$
In this note $\Theta_t$ takes values in **all** of $H$. It is proper and closed since the residues are constant, as in the [wedge calculation](cyclic-prym-wave-wedge.md#the-moving-differential). Unless otherwise indicated sum over roots, averaging the six $W_t$ choices. All evaluations use common reference scales $Z,\theta$.

The map from one-forms $v_t$ on the positions
$$
            (v_t)\longmapsto\sum_t\Theta_t\wedge v_t
              \quad\text{onto }\Omega^2_{\rm base}\otimes H             \tag{1}
$$
is surjective already with $v_t$ a base vector of one-form coefficients in the root algebra divided by $W_t$. Indeed use numerators through degree eleven against $du/(QW)$ with the two exact columns $Q',12uQ-u^2Q'$. This describes $H$ by the same pole argument as the [order-one representation](cyclic-prym-wave-triple-rank.md#the-primitive-map). The possible degree twelve term is eliminated by the derivative of $u/W$. In direction $i$ the numerator for $\Theta_t$ is
$$
          \frac{W_t}{6}\frac{(d_i\log Q(t))Q-Q_i-Q't_i}{u-t}.           \tag{2}
$$
Here $d_i$ includes the motion of $t$. All base factors of $W$ cancel when differentiating the ratio.

Divide (2) by $W_t/6$ and extract its 18 coefficient vectors in the root algebra in powers of $t$. Wedge each with the three coordinate one-forms. Together with the two exact columns for each output component these span all 36 entries at $(2,3,1)$ modulo $1009$. The exact columns have rank six. Coefficient extraction is equivalent to pairing with arbitrary multipliers by the perfect trace on the separable algebra. This proves (1). In particular any proper connection derivative can be supplied using the **same positions** with exact weights, by
$$
              \sum_t\Theta_t\wedge dv_t=-\nabla\sum_t\Theta_t\wedge v_t .
                                                                         \tag{3}
$$
After projection this is an explicit way to include every adjoint term in a search on this divisor.

### The projection on positions

Use the same reference scales to evaluate the twelve points in each fiber. At general base values these are finite, away from the branches, and $p(t)$ is distinct from the infinity images with $U=0$. In fact $I(t)\ne0$ generically, also checked by a gcd in the replay. For the fiber sum of the third-kind forms we have
$$
                \sum_{P\in p^{-1}(p(t))}\nu_P=p^*p_*\nu_t .           \tag{4}
$$
Indeed both have simple poles with the same residue divisor, including the translates by the deck action. The difference is a multiple of $\phi$. It vanishes at infinity since each $\nu_P$ does and the elliptic map is ramified there. In local coordinate $1/u$ the elliptic coordinate $U$ has order three. The regular line $\phi$ is nonvanishing there. Taking connection derivatives proves the claimed implementation of the projection. Multiplicities in a fiber are understood throughout. The weighted moments for powers one and two are unaffected, since the two corresponding absolute forms have zero elliptic trace. This operation descends under changes of the reference scales, which act on the target by automorphisms.

We will also use the vanishing of $p_*(u^j\phi)$ for $0\le j\le2$. The only possible poles upstairs are of orders at most two at infinity. With ramification three, the pushed differentials have at most simple poles. For $j=2$ the residue is zero by the missing subleading term of $Q$, and for $j=1$ the three residues over each infinity image sum to zero by the order-three rotation on the sheets. Hence the pushforward is holomorphic, and the elliptic holomorphic line has the opposite character. This computation concerns rational differentials, allowing residues before taking the trace.

## A logarithmic class on this divisor

Choose $\kappa^6=872$ and take
$$
          \sigma_t^0=d\log(z^2-1)\wedge d\log(W_t-\kappa).
$$
Project the weight to pullback character $\zeta^{-1}$ on the mark. This does not change a sheet average against $\Theta_t$ or $u^j\eta_t$, which have character $\zeta$. It preserves the logarithmic property.

The $u^2$ moment has a pole. Indeed before projection the factor in $\eta_t$ proportional to $W_t$ pairs with $d\log(W_t-\kappa)$. The sheet average replaces the factor $W_t^2/(W_t-\kappa)$ multiplying $d\log W_t$ by $\kappa/(1-\kappa^6/W_t^6)$, by polynomial division and the roots of unity. At the sample $(2,3,1)$ modulo $1009$ one root is $102$ and
$$
 \gcd(F,T^6 Q-872)=u-102 .
$$
There the coefficients in cyclic base order of the two-form
$$
         (2I(t)\,dJ(t)-3J(t)\,dI(t))\wedge d\log W_t^6
$$
are $(123,455,735)$. In particular $W_t^6$ varies transversally to $z$. The root lifts at the sample in characteristic zero by simplicity, and one may take $\kappa^6$ to be its exact $W_t^6$ there, reducing to 872. Alternatively **with 872 fixed**, hold $x,z$ fixed and lift the two equations in $t,a$ or hold $z,a$ fixed and lift in $t,x$, choosing the unit partial of $W_t^6$. The two-form test ensures one of these choices works. The implicit solutions are algebraic. Nonvanishing and separation of the pole persist by the same reduction. Thus the pole from this sheet cannot cancel. The data are invariant under simultaneous $u,z$ negation, with the scales evaluated in common.

For a logarithmic input, the [open Hodge argument](cyclic-prym-wave-triples.md) gives zero $u^2$ moment if the projected moving class vanishes modulo the full adjoints, and a constant multiple of $\Omega/(Z^2\theta)$ if the class is in the compact image. The pole violates both conclusions. The same holds for the class of any modification by exact weights by (3). The moment of a modified meromorphic representative can change, since the representative need no longer be logarithmic.

## The polynomial part of the primitive

Take the formal solution with normal $z$ and zero initial data from [the construction](cyclic-prym-wave-one-polynomial.md#a-solution-with-18-moving-positions-in-a-completion). Let $\sigma_t$ denote its restricted forms. Separate the part containing $du$ in $d\log F\wedge\sigma$ and take polynomial and partial fraction parts in $u$. The polynomial vector $U=U_0+uU_1+u^2 U_2$ is the polynomial part of
$$
                      (F'Y-\partial F\times A)/F .
$$
In particular $U_2=18Y_3$, $U_1=18Y_2$, by the gap of four at the top of $F$. Write
$$
       \mathcal H(U)=\left[\,\phi\wedge\iota_U\Omega\,\right]
$$
for the connection input, with the fiber factor written first. The simple fractions give precisely $[\nu_t]\wedge\sigma_t$. Indeed $dt=-d_BF(t)/F'(t)$ where the numerator differentiates just the coefficients, so the residues include the $du\wedge A$ term evaluated at the moving root. Consequently
$$
  \sum_t \pi\Theta_t\wedge\sigma_t+\nabla\mathcal H(U)=B\,\Omega\otimes[\phi],
  \qquad \delta U_2=\delta U_1=0,\qquad \lambda(U_2)=3z .              \tag{5}
$$
For the sign, apply $-d$ with the fiber factor first. The remaining horizontal three-form contributes only a relative exact form. The last conditions follow from (6)–(7) of the construction, and $\nabla\mathcal H(U)$ is proper since the only possible residues come from $u\phi$ with closed scaled coefficient. It has zero elliptic trace by the differential calculation after (4).

We record a useful fact about (5). Replace $B$ by **any scalar** and keep the three conditions on $U$. Then the projected moments are still those in the statement. To see this put $G_u=2IJ'-3JI'$ and $G_i=2I J_i-3J I_i$ for the base coordinates. For a proper numerator $f$ against $du/(QW)$ use the functionals
$$
             \mathcal P_j(f)=\sum_{Q(\alpha)=0}
                       \frac{\alpha^j G_u(\alpha) f(\alpha)}{Q'(\alpha)^2}
                  \qquad (j=1,2).
$$
They vanish on the three exact columns $6r'Q-rQ'$ for $\deg r\le2$ by interpolation, on $[\phi]$ by evaluation, and on the elliptic line by the [relative trace computation](cyclic-prym-wave-moment.md#five-tests-on-the-proper-curves). At a root of $Q$ we have $G_u Q_i=G_i Q'$. Thus by partial fractions (2) pairs to the $i$ component of
$$
                     -\frac{\theta G^2}{2Z}\, t^j\eta_t .
$$
Indeed the evaluation before inserting $\eta_t$ is $W_t t^j(G_i(t)+G_u(t)t_i)/(6Q(t))$. The polynomial numerator of $\nabla\mathcal H(U)$ is $Q\delta U-U\cdot\partial Q/6$. It pairs to
$$
        -\frac16\sum_{Q(\alpha)=0}
           \frac{\alpha^j\sum_i U^i(\alpha)G_i(\alpha)}{Q'(\alpha)} .
$$
Here $U^i$ denotes a vector component. Since $\deg G_i\le7$ with coefficient $-3G\lambda_i$ in degree seven, we obtain zero and $G\lambda(U_2)/2$ respectively. This proves the claim by (5). For power zero use the elliptic projection.

## Interpolating the formal solution over the field

First work at a general plane $z=c$ where the formal construction works and the mark algebra is generically étale, including the $W_t$ sheets. Require also $c^2\ne1$ and the logarithmic seed regular at the generic points there. The plane $z=3$ is allowed. For regularity of the seed there, the simple separated pole found above is transverse to the plane and the other sheets are units at that point.

Both $\sigma_t$ and $\sigma_t^0$ restrict to zero on the initial plane. The difference is closed and is formally exact over the residue fields of the marks. Indeed trivialize the finite étale algebra formally by lifting the initial roots and integrate the normal part term by term with zero initial value. Closedness supplies the tangential part. Take rational approximations to the resulting one-forms to sufficiently high order, using the power basis in $t,W_t$ over the rational base. This is possible because the discriminants are units at the generic point of the plane. Project to the stated character. We obtain rational closed weights $\widetilde\sigma_t$, equal to the seed plus exact forms, agreeing with the formal weights to arbitrary prescribed order.

We also approximate $U$ rationally while preserving the three conditions in (5). Take ordinary coefficient approximations for $U_0$. The form $\iota_{U_1}\Omega$ is $d_*$-closed with zero restriction on the plane. It has a formal $d_*$-primitive by the same integration, using the unit factor $1/T$. One can use just the ratio of $T$ to its initial value, or solve the normal first-order equation with zero initial data. The coefficients of the primitive are rational over the initial field. Approximate this primitive and apply $d_*$.

For $U_2$ take $U^*=(1/b_x,0,0)$. We have $\lambda(U^*)=3z$ and $\delta U^*=0$. Locally
$$
             \iota_{U_2-U^*}\Omega=d_*(R\lambda)                       \tag{6}
$$
for a formal scalar $R$ with rational coefficients. Indeed $\lambda=z^{4/3}d(Lz^{-4/3})$. The left side is divisible as a form by $\lambda$, is $d_*$-closed and restricts to zero at $z=c$. Use $Lz^{-4/3},z,a$ as coordinates since $L$ is affine with nonzero slope in $x$. After division by $T$, integrate the coefficient of $dz\wedge d(Lz^{-4/3})$ with zero initial data. Closedness and the initial condition give the other component. Equivalently the normal derivative holding $Lz^{-4/3},a$ fixed and the logarithmic derivative of $z^{4/3}/T$ are rational in $x,z,a$, so the recursion for $R$ is rational. Take rational approximations to $R$ and use (6) to obtain $\widetilde U_2$. The three constraints are now exact. For several planes use weak approximation on the scalar coefficients in all these procedures, for instance interpolation in $z$ over $\mathbb C(x,a)$. Poles away from the chosen generic points are allowed.

### Leaving only a scalar error

Substitute the approximations into (5) and subtract its right hand side. The resulting rational proper column in $H_0$ vanishes to arbitrarily high prescribed order along the planes. In this statement the rational data can always be chosen to higher initial precision. All matrices are fixed and taking a derivative costs at most one order.

Decompose the error by the [nine derivative basis](cyclic-prym-wave.md#the-ten-relative-classes) as
$$
                       e\,\Omega\otimes[\phi]+\nabla\Psi .
$$
Indeed undo the shape change on the base and use $[\phi]$, its three first derivatives and five of its second derivatives as a basis. One may either use the scaled shape derivations there, or choose independent derivatives in the physical coordinates. Rescaling the generator adds only lower terms and the coordinate change is nonsingular at the generic point. Integrate by parts through order two. The decomposition can be taken over the rational base by trace. Both $e$ and $\Psi$ still vanish to prescribed orders by starting far enough out, since only fixed rational operations and bounded differentiation were used.

Use a fixed right inverse in (1) to realize $\Psi$ by one-forms $v_t$ still vanishing to high order. Add $dv_t$ to $\widetilde\sigma_t$. By (3) this cancels the connection derivative and proves (5) over the field with $B+e$ in place of $B$. It proves all the stated moment claims as well. The total change from the logarithmic seed is exact on each position. Hence the nonzero, noncompact projected class detected above is preserved. In the full scalar quotient $\nabla\mathcal H(\widetilde U)$ contributes zero after the moving infinity term is accounted for as follows.

The $u\phi$ component in $\mathcal H$ has residues at infinity. Here $\iota_{\widetilde U_1}\Omega$ was chosen $d_*$-exact. Thus its scaled coefficient is exact after adjoining $T$. By the [moving infinity convention](cyclic-prym-wave.md#the-moving-term), this contribution with an exact weight is itself a proper connection derivative by the product rule. The other two components are already proper. This establishes the scalar assertion without any unlisted moving weight contributing to its class. The physical parity average can be taken throughout by including the reflected planes and using reflected germs. The logarithmic seed is unchanged. In particular the construction does not rely on a nonzero class that disappears at the last field trace.

The remaining problem is to change the **class**. Exact corrections and increasing the jet order preserve the detected noncompact class here. One possibility is to seek a rational state for (6)–(7) of the [one-polynomial construction](cyclic-prym-wave-one-polynomial.md) with different initial data or with moving lower coefficients in $g$. The test (4) there also allows a regular correction and unrestricted degree.

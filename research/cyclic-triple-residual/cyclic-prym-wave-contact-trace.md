# A coefficient test for 24 related moving poles

**Construction criterion for review, on the fixed member.** Use the [moving osculation correspondence](cyclic-prym-wave-contact.md) (1)–(3) with $K=\mathbb C(x,z,a)$. The following test is **necessary and sufficient** for the [protected certificate](../../data/cyclic-triple-residual/instance.rec). It allows a single moving contact with an arbitrary finite field of definition. Only a four-by-four linear solve and a coefficient of a quartic are needed at the contact. No individual positions among the 24 need be computed. We have a fourth-order example for the coefficient, but no compact weight passing the test. Prepared with OpenAI Codex assistance.

## The test

Take a point $(d,r,W_*)$ of $\mathcal D$ over a finite extension $L/K$ in the open of (3). Use $W_*\ne0$, $q_R\ne0$, $\delta\ne0$ and finite $r,d$. Let $\sigma$ be a holomorphic two-form on a smooth projective model of $L$ over $\mathbb C$. In the notation of (3), $S,L(s),M,N$ refer to the four coefficients of the shifted cubic. Below we write $L_1$ for $L(s)$ to avoid confusion with the field.

Use any base derivative $X$, including the motion of the chosen contact, with $s$ held fixed. Solve for $v=v_0+v_1s+v_2s^2$, $e=e_0+v_2s$ by
$$
          \delta_X S=0,\qquad
              \delta_X f=X f+v f'-3e f.
$$
The determinant is up to sign three times the binary cubic discriminant. Form the quartic
$$
             B_X(u)=(u-d)^4\big(\delta_X M-2g\,\delta_X N\big)
                                     \big|_{s=1/(u-d)} .
$$
Define the absolute one-form $\mathcal B$ on $L$ by $\mathcal B(X)=[u^3]B_X$. Write $\beta$ on the base for $z\mapsto -z$ at fixed $x,a$. The test is
$$
 \boxed{\quad T_0-\beta^*T_0\ne0,\qquad
           T_0=\operatorname{Tr}_{L/K}\big(W_* \mathcal B\wedge\sigma\big) .\quad}       \tag{1}
$$
This is an even projection on the coefficient of $dx\wedge dz\wedge da$, since the volume changes sign. In fact the difference is a constant multiple of this volume. It suffices to find a nonzero value including all conjugates. One may require $L=K(d,r,W_*)$ by tracing down the holomorphic form.

## Computing the absolute trace

Use $Y=W/\theta$, $Y_*=W_*/\theta$ with the same reference scales throughout. Let $\eta$ be the absolute [elliptic differential](cyclic-prym-wave-moment.md#the-field-and-the-moment) there. For the group (3) we have
$$
 \begin{aligned}
       \sum u^2\eta(X)&=\frac{2Y_*}{3Z^2}[u^3]B_X ,&
       \sum u\eta(X)&=\frac{2Y_*}{3Z^2}[u^4]B_X .                    \tag{2}
 \end{aligned}
$$
All 24 positions move in these identities.

To verify this use $s$, $\widetilde Y=s^2Y$, $\widetilde\phi=ds/\widetilde Y$. The [elliptic primitive calculation](cyclic-prym-wave-osculation.md#an-elliptic-primitive) applies to $S+L_1 b+M b^2+N b^3$ over the contact field. In its notation the velocity polynomial is
$$
             \widetilde G=\delta_X L_1+b\,\delta_X M+b^2\,\delta_X N .
$$
The proof there uses the degrees $3,4,2,0$ as upper bounds, the binary cubic rule, and the indicated open conditions. In particular the sheets have $\widetilde Y=Y_*\kappa$. At the poles the two auxiliary elliptic points agree for this choice, giving residue $1/6$. One can also check directly by $6U/F'=\kappa$ at the roots using the formula for $U$ there. For a cubic $S$ of degree two in the affine chart, use specialization from the degree-three identity where $\delta$ stays a unit and the 24 roots remain simple and finite.

For a variation $G$ of $q$ denote by $T_q(G)$ the proper first variation of $\phi=du/Y$. In the $s$ calculation the summed connection derivative of the 24 simple-pole forms is $6Y_*$ times the first variation of $\widetilde\phi$ for $\widetilde G$. Transport back using
$$
        G=(u-d)^6\widetilde G(s^2 R-g,s),\qquad s=1/(u-d).
$$
The discriminant transformation gives a minus sign because $\widetilde\phi=-\phi$ relatively. The polynomial $G$ has weight at most six for weights $2,1$ in $R,u$, and its $R$ coefficient is $B_X$. The simple-pole lift at $s_\lambda=1/(\lambda-d)$ changes by a multiple of the regular line,
$$
 \frac{\widetilde Y(s_\lambda)\widetilde\phi}{s-s_\lambda}
       =\frac{Y(\lambda)\phi}{u-\lambda}
                          +\frac{Y(\lambda)}{\lambda-d}\phi .
$$
The derivative of the last term pairs to zero against $u^j\eta$ for $j=1,2$ by the [regular absolute lift conditions](cyclic-prym-wave-moment.md#five-tests-on-the-proper-curves). Gauss–Manin differentiation in the two coordinates agrees in relative cohomology, so the motion of $d$ causes no other term.

For precision, use on coefficient variations the functional
$$
      T_q(G)\longmapsto\sum_{\Delta(\alpha)=0}
         \frac{\alpha^j G_E(\alpha)\dot\Delta(\alpha)}
                                      {\Delta'(\alpha)^2},
      \qquad \eta_{\rm rel}=G_E(u)\,du/Y^5 .
$$
It gives $[u^{5-j}]B_X/(9Z^2)$ by [coefficient extraction (9)](cyclic-prym-wave-moment.md#two-coefficient-extractions). On a moving term it gives minus the absolute evaluation $-\lambda^j\eta(X)$ by [partial fractions](cyclic-prym-wave-moment.md#using-the-test-on-an-elliptic-construction). These are the same normalizations on both sides. Applying it to the transferred identity gives (2). This computation works first on the full contact curve with derivatives including its vertical derivative. It therefore pulls back along moving contacts. The formulas also specialize on smaller loci wherever the displayed operations are regular.

Under the lifted $\beta$ in (3), $M$ is even and $g,N$ are odd after replacing $s$ by $-s$. The velocity changes by the same coordinate substitution with negation of the vector component. Thus $B_X(u)$ changes by $u\mapsto -u$ when transporting $X$. Its indicated cubic coefficient is odd. Formula (2) now identifies the parity-summed [moment](cyclic-prym-wave-moment.md) with
$$
                  \frac{2}{3Z^2\theta}(T_0-\beta^*T_0).
$$
The constant-line assertion and sufficiency in (1) follow from that theorem. In particular this is a test after all seven third-order adjoints as well as the wave operator. The residues use the **same** form $\sigma$ on all 24 positions in the group.

## Why one such group suffices

Let $\omega=u^2\eta$ on $\mathcal C$. It is regular as an absolute differential on the proper curve over the field of the reference scales, including over $u=\infty$. It has nontrivial sixth-root character and zero relative elliptic trace by the [regularity and trace calculation](cyclic-prym-wave-moment.md#regular-one-forms-on-the-family). The [propagation argument](cyclic-prym-wave-contact.md#propagation) gives
$$
                               T^\dagger T\omega=c\omega ,\qquad c>0 . \tag{3}
$$
This holds for **absolute forms**. Trace preserves regularity on proper curves in characteristic zero, also with the base differentials included. Locally after passing to an algebraic closure of the coefficient field one may use a parameter $t=v^m$ and sum over the $m$ choices of $v$. The invariant terms in a regular differential have nonnegative order in $t$ for both the base and $dt$ coefficients. The kernel of restriction from regular absolute to relative one-forms consists of base one-forms since the curve is proper and geometrically connected. These have trivial character. Thus the relative equality in (3) suffices.

Suppose a certificate exists. Start with a closed point of $\mathcal C$ with a holomorphic weight and nonzero parity-summed moment, supplied by the [moment theorem](cyclic-prym-wave-moment.md). We may move its divisor on the curve over its field of definition to avoid any prescribed finite bad set, allowing signed sums with the same weight pulled back. Indeed after adding a sufficiently positive divisor away from the bad set, Riemann–Roch gives a base point free system and a representative avoiding that set. Subtract the added divisor. Evaluation with trace of a regular absolute one-form is unchanged by linear equivalence. For a principal divisor trace the form along its rational function to the projective line. The resulting regular absolute one-form comes from the coefficient field, so has equal values at zero and infinity. At a branch value the trace evaluates with the ramification multiplicities, by the same local parameter calculation. This works also after adjoining the reference scales. All weights still extend holomorphically by resolving the maps of models.

Move away from the branch values of the transpose correspondence and the images of the exceptional points in (3) of the contact construction. Apply (3) above to each resulting point. The left side first sums over its lifts to the normalized correspondence, then evaluates $T\omega$ at the associated points of $\mathcal D$. Each evaluation is a group (2). Tracing back, taking parity and wedging with the pulled-back weight thus recovers $c$ times the original nonzero moment. Some individual closed point of $\mathcal D$, with trace over its defining extension, must work. This proves necessity. It does not assert that a prescribed contact or prescribed subfamily works.

## Two finite fourth contacts

For the normalized shape $q=-R^3+A R^2+B u R+u^6+C u^2+1$, set
$$
        (A,B,C)=(7/4,5/2,11/12),\qquad d=0,\quad r=2 .
$$
Then $q_R=-5$ and $(r_1,r_2,r_3,r_4)=(1,-1/6,0,11/144)$. This gives a moving section of $r_3=0$ locally since $\partial_d r_3=4r_4\ne0$. In the three shape directions the contact moves with velocities $(-3096/6875,-72/125,216/275)$. Formula (2) gives
$$
        \mathcal B=-\frac{27006991488}{898500625}\,dA
                   -\frac{625898016}{16336375}\,dB
                   +\frac{1881970848}{35940025}\,dC .
$$
The [replay](cyclic_prym_wave_contact.py) checks this at the rational point in the degree-24 algebra, also by differentiating the roots and using the absolute elliptic map.

Independently, at $(A,B,C)=(1,2,3)$ modulo 1009 take $d=468,r=709$. The next two Taylor coefficients after the quadratic are $r_3=0$, $r_4=791$. Since $\partial_d r_3=4r_4$, this gives an étale point of the order-four contact locus over the shape parameters. The quadratic $S$ here is separable as a binary cubic with one root at infinity. For the three shape velocities the derivatives of $d$ and the three values of $\mathcal B$ are
$$
             (154,152,482),\qquad (830,689,106).
$$
These are nonzero before any field trace. The same checks pass at this point, and (2) is also checked along the vertical derivative at eight ordinary contacts. The tests lift nonvanishing on the corresponding characteristic-zero opens. These examples concern the local mechanism. Neither holomorphicity of a suitable weight nor nonzero output after all conjugates follows from these local values.

# One weighted elliptic trace tests the protected certificate

**Theorem for review, at the fixed member.** On the [actual wave cover](cyclic-prym-wave-descent.md#the-space-and-the-trace) use the original fiber coordinate $u$. At a proposed moving point let $\eta_e$ be the pullback of the holomorphic differential of the elliptic curve already present in the wave calculation. Seek a holomorphic two-form $\sigma$ on a smooth projective model of the point field. There is a [protected certificate](../../data/cyclic-triple-residual/instance.rec) **if and only if** one can get
$$
                      \boxed{\quad
                   \operatorname{Tr}\big(u^2\eta_e\wedge\sigma\big)\ne0 .
                           \quad}                                      \tag{1}
$$
Here the trace includes parity as specified below. This tests the output as a differential form, with no derivatives of $\sigma$ and no adjoint equations to solve. The trace with $u$ or $1$ in place of $u^2$ always vanishes. The output in (1) is a **constant multiple of one prescribed form**. For a successful point the multiple can be made one just by rescaling $\sigma$.

The statement concerns holomorphic input on proper models and includes the full trace. The [logarithmic test](cyclic-prym-wave-log.md) also covers individual contributions before trace and a larger class of residue forms. The new step is a calculation of the compact image by absolute one-forms on the proper curves. It uses the [26 compact variations](cyclic-prym-wave-targets.md) and the [specialization argument on moving lines](cyclic-prym-wave-lines.md#the-proper-cup-product). The [replay](cyclic_prym_wave_moment.py) checks the coefficient identities and ranks. I have no point and form meeting (1) yet. Prepared with OpenAI Codex assistance.

## The field and the moment

Put $k=5/7$, $n=1+x^6$, $w=z^2-4$, $D=w-4ak^2$, $h=a^4(1+4a)^5$. Use
$$
 \begin{aligned}
 q&=-zR^3+mR^2+b uR+u^6+c u^2+n,\qquad \Delta=\operatorname{disc}_R q,\\
 m&=kx+ak^2w/D,\quad b=k+2ak^2(w+2k)x/D,\quad c=k^2(1+a(w+4k))x^2/D,\\
 &\hspace{12mm}W^6=hD^3\Delta,\qquad Z^3=z,\qquad \theta^6=hD^3,\qquad Y=W/\theta .
 \end{aligned}                                                         \tag{2}
$$
The point is given by $u,W$ over a finite extension of $\mathbb C(x,z,a)$, finite in $u$ with $\Delta(u)\ne0$. Allowing a larger extension carrying $\sigma$ makes no difference by proper trace. Use
$$
 \begin{aligned}
 I &=m^2+3zb u,\qquad J=2m^3+9zmb u+27z^2(u^6+c u^2+n),\\
 4I^3-J^2&=27z^2\Delta,\qquad
 e=(U,V)=\left(\frac I{Z^2Y^2},\frac J{zY^3}\right),
        \qquad \eta_e=e^*(dU/V),\qquad V^2=4U^3-27 .
 \end{aligned}                                                         \tag{3}
$$
In (1) evaluate the **absolute differential** at the point, including the changes of all its coordinates. Sum over all embeddings of the point and form over $x,z,a$. Add the translates of the data by $\beta:(u,z,W)\mapsto(-u,-z,W)$, including the action on $\sigma$. Evaluate all terms with the **same** $Z,\theta$ after this operation. Thus $Z,\theta$ are reference scales, even if their values also enter the data. The possible outputs in (1) lie in
$$
             \mathbb C\,\frac{dx\wedge dz\wedge da}{Z^2\theta}.           \tag{4}
$$
Changing reference scales multiplies both sides by the same constant. Under $W\mapsto\zeta W$ over the fixed base, $\eta_e$ transforms by $\zeta$ for a primitive sixth root $\zeta$. The trace therefore already pairs with just the $\zeta^{-1}$ part of the Gysin class. At a branch point that part is zero. The two positive powers in the theorem give zero on a section at infinity, as verified next.

## Regular one-forms on the family

Work over a smooth base open after adjoining $Z,\theta$. Use the full proper curves $Y^6=\Delta(u)$ there and let $f$ denote their projection. Write
$$
        G=\frac{Z}{81 z^2}(2I J'-3I'J),\qquad
                         (\eta_e)_{\rm rel}=G\,du/Y^5 ,
$$
where a prime means $u$ derivative. The elliptic map extends on the smooth family, also seen in projective coordinates at a branch by clearing the poles of $U,V$. At infinity $U$ is of order at least three in $1/u$ and $V$ is a unit since $I$ has degree one. Hence $u\eta_e$ and $u^2\eta_e$ are **regular absolute one-forms** over the base open. Their restrictions along the infinity sections are zero. They need not be closed.

Both have zero relative elliptic trace. At a general point of the elliptic curve the values of $u$ are the twelve roots, with multiplicities, of $J^2-\lambda I^3$ for the prescribed ratio $\lambda=V^2/U^3$. In fact $Y^2,Y^3$ are both determined and compatible by (3). The coefficients in degrees eleven and ten vanish. Thus the sums of the roots and of their squares vanish. For power zero the absolute trace in (1) vanishes by a different argument. The unweighted $\eta_e\wedge\sigma$ is holomorphic on a smooth proper model after adjoining the reference scales, by resolution of the elliptic map and pullback of $\sigma$. Trace is holomorphic on a proper model of the scaled base. This base is birational to a product of the $x$-line with a surface, so has no holomorphic three-forms.

### Five tests on the proper curves

Here is the whole space of regular one-forms in the opposite character with zero relative elliptic trace, allowing further shrinking on the base. Start with $g(u)du/Y^5$ of degree at most eight in the numerator. For $s_i=x,z,a$ use
$$
 \omega_g=\frac{g\,du+\sum_i g_i\,ds_i}{Y^5},\qquad
         g_i=\frac{g\,\partial_i\Delta}{\Delta'}\pmod\Delta              \tag{5}
$$
with the representatives of degree less than twelve. Regularity at the branches forces these congruences by implicit differentiation. At infinity one needs $\deg g_i\le10$. This gives three linear conditions
$$
       \sum_{\Delta(\alpha)=0}
          \frac{g(\alpha)\partial_i\Delta(\alpha)}{\Delta'(\alpha)^2}=0
                                                                         \tag{6}
$$
by interpolation. There is no further choice in (5), since a base differential times a regular function on the proper curve is invariant. The conditions are independent. They pair the three first shape derivatives of the regular line with opposite holomorphic forms, up to an invertible coordinate change and scaling. Indeed these first derivatives are independent modulo the line by the [wave basis](cyclic-prym-wave.md#the-ten-relative-classes), and the map from $x,z,a$ to the shapes has nonzero Jacobian. The pairing is the principal part calculation below. Changing shape normalization only changes the base frame and the generator of the line.

Remove one further dimension by requiring zero trace to $E$. Equivalently pair with $e^*(U\,dU/V)$ and require zero. Its relative coefficient is $I G/Z^2$ with common differential $du/(\Delta Y)$. This condition is independent of the three previous ones since $\eta_e$ itself extends and has nonzero trace. Thus (5) with the four conditions has dimension five. At the generic point these tests are dual to the proper rank-nine kernel modulo the form and its three first derivatives. Indeed the quotient by the regular line in the full character pairs perfectly with the nine opposite holomorphic forms. The extra elliptic summand is removed by the fourth condition. This also identifies what is tested by the five linear entries of the [logarithmic calculation](cyclic-prym-wave-log.md).

## Why the tests factor through the compact wave image

Use the [inverse theorem](cyclic-prym-wave-inverse.md) with its compact space $U_{\rm comp}$ of $(3,1)$ classes in the designated characters and map $r$ to the proper connection quotient. For each $\omega_g$ as above consider the three-form
$$
                        f_*(\alpha\wedge\omega_g),\qquad
                             \alpha\in U_{\rm comp}.                    \tag{7}
$$
Use the pullback of the compact class to the open family and its Dolbeault component. Proper integration over the curve gives a holomorphic three-form on the open, since $\omega_g$ is holomorphic. This is also algebraic by coherent cohomology and trace. A Dolbeault coboundary gives zero in (7), since the output would be a coboundary in type $(3,0)$.

If $r(\alpha)=0$, pass to a finite base extension and a smooth affine open on which a proper connection primitive for the projected restriction is defined. In this nontrivial character Leray identifies $H^4$ of the proper curve family with degree three of the base with coefficients in relative $H^1$. Only the elliptic part can remain. Consequently on the open the ordinary cohomology class of $\alpha$ is pulled back by the elliptic map over the base from the product with $E$. One can take the elliptic pushforward divided by the degree, which preserves the Hodge filtration.

For clarity, equality of these classes in $F^3 H^4$ gives equality of their images in $H^1$ of absolute three-forms on the open. Use $\operatorname{gr}^3_F$ and the logarithmic Hodge to de Rham sequence on smooth proper compactifications with normal crossings boundary. The first page degenerates there. Restrict the resulting classes of logarithmic forms to the open. This procedure is compatible with pullback by resolving the graphs, and for a compact $(3,1)$ input gives just its restricted Dolbeault class. On the product with $E$ the part in this character in degree one of absolute three-forms can only come from base three-forms times $H^1(E,\mathcal O_E)$, by affineness of the base and trivial action on $H^1(E,\Omega^1_E)$. Such a pullback gives zero in (7) by the relative trace condition. This proves the factorization.

For a class from a proper threefold by Gysin, (7) is computed simply by restricting $\omega_g$, wedging with the two-form and tracing. One may shrink to a finite étale multisection and use the projection formula. Thus for $u^j\eta_e$, $j=1,2$, these are the traces in the theorem, up to common nonzero normalization. This also proves already that a nonzero value in (1) suffices by the [compact criterion](cyclic-prym-wave-descent.md#the-space-and-the-trace).

## Computing the image on the fixed member

We detail the comparison with the compact classes, since an arbitrary field representative of a connection class cannot be paired directly with a nonclosed absolute form.

Use all 26 deformations $F_\epsilon=F+\sum_N\epsilon_N y N/T$ of the [compact target calculation](cyclic-prym-wave-targets.md#the-deformation-family). For $N$ denote by $\dot\Delta_N$ the variation of $\operatorname{disc}_R q$ there, with $q=Q/D$ and $\dot q_N=\dot Q_N/D$. We claim that there is one algebraic correspondence $B'$ from the sextic to the compact wave space giving on the central $(3,1)$ classes $\alpha_N$ the values
$$
 f_*(B'\alpha_N\wedge\omega_g)
     =\mathrm{const}\ \frac{dx\wedge dz\wedge da}{\theta}
              \sum_{\Delta(\alpha)=0}
              \frac{g(\alpha)\dot\Delta_N(\alpha)}{\Delta'(\alpha)^2} .  \tag{8}
$$
The same nonzero constant works throughout. Use the designated projections on the two signs, with the primitive pair of sixth-root characters and parity on the wave side. One may sum the conjugate projectors for a rational correspondence.

### Absolute lifts and specialization

Use the finite incidence on the dense charts giving the [simple-form transfer](cyclic-prym-wave-targets.md#the-simple-form-on-the-pencil), from the wave curves to the sextic. Over general deformation parameters the trace of the logarithmic simple residue with numerator $T/y$ is a fixed nonzero constant times
$$
                     \frac{dx\wedge dz\wedge da\wedge du}{\theta Y}.
$$
Use both sheets of the auxiliary quadratic parameter of that calculation. For a partial derivative in any of the 26 directions, take local absolute lifts with prescribed residue on the fixed section $y=0$ as in [the absolute lift calculation](cyclic-prym-wave-lines.md#why-this-is-a-compact-trace). Their differences divided by the deformation differential give the compact double-pole class in $H^1$ of three-forms, by contraction with the normal lifts. In this case every point mapping to $y=0$ also has $x_{\rm orig}=0$ by $x_{\rm orig}=xy$. This fixed locus in the sextic has dimension two, including for the image in the constant section during the deformation. The prescribed absolute residue therefore pulls back to zero.

Consequently the transferred local lifts are regular over the whole proper curve on a dense open of the parameters and base. In detail, resolve the incidence over the deformation space. It is generically finite over the wave space. Its non-quasi-finite image has codimension at least two there, so can be avoided on general curves. Work where the relevant total spaces and their fibers over the deformation parameters are smooth. The trace of a regular differential across a finite map is regular, checked at general points of divisors. For a logarithmic differential the possible residues after pullback are ramification indices times pullbacks of residues, zero here. The same finite pullback and trace act on the differences of the lifts, and give proper pushforward on Hodge cohomology. This can be checked by integrating against test forms on the finite locus off the branch set.

Compute the resulting boundary by lifting with $u$ fixed away from the branches and $Y$ fixed near them. In the latter chart use $6\,dY/\Delta'$ against the base volume. The difference divided by the parameter differential gives the principal part $\dot\Delta_N/(Y\Delta')$ times the base volume divided by $\theta$, up to sign. There is no infinity term, since $du/Y$ is regular there in the fixed coordinate $1/u$. Pairing with (5) uses only the relative part since all three base differentials are present. With $du=6Y^5dY/\Delta'$ on the fiber, the Serre residues give (8).

To specialize, extend each of the five central test forms over nearby deformation parameters **as absolute forms at fixed parameter**. Use (5)–(6) with the varying discriminant and its three base derivatives. The three conditions still have full rank near the generic central point. Solving a nonzero minor extends $g$, and the elliptic condition away from the center is unnecessary. These forms vary regularly on all the curves over a neighborhood of a general central base point.

Now specialize the total incidence along a general parameter line through zero as in [the proper cup calculation](cyclic-prym-wave-lines.md#the-proper-cup-product). Take the cycle fiber with multiplicities, including any additional components, and close on the product of the central compact models. This gives a common $B'$ for the 26 computations. The limit in (8) includes the entire specialized cycle. To recall the argument, pair with smooth test forms compactly supported in a base chart. The double-pole Hodge components have smoothly varying representatives on the smooth projective sextics. Multiply by the pullbacks of the extending one-forms and the test forms. Integration over the cycles is continuous under specialization by the divisor current calculation on a resolution, using local $L^1$ continuity of $\log|\epsilon-e|$ at $e=0$ for the line parameter $\epsilon$. The argument only requires smooth extension of the multipliers. For general parameters the pushed current of type $(3,0)$ is holomorphic by $\bar\partial$-closedness, which suffices here even for the nonclosed one-forms. Thus the equality passes to the limit. All algebraic choices of the correspondence can be made over a number field.

The pullback character of $\omega_g$ already extracts the desired sign on the wave curves. The parity projection preserves (8). Indeed in the original variation the discriminant and its velocity are invariant under $(u,z)\mapsto(-u,-z)$ by the [velocity table](cyclic-prym-wave-targets.md#the-26-right-sides) with $R\mapsto-R$. The simple form is invariant too. Equivalently apply the comparison also to the transformed test and change variables. On the sextic side all the $\alpha_N$ already have the desired sign.

### Two coefficient extractions

For $\dot q=\sum_{i=0}^3 H_i(u) R^i$ of weight at most six, the sum in (8) for $g=u^jG$ is particularly simple,
$$
 \sum_{\Delta(\alpha)=0}\frac{\alpha^j G(\alpha)\dot\Delta(\alpha)}
                                      {\Delta'(\alpha)^2}
       =\frac{[u^{5-j}]H_1}{9 Z^2},\qquad j=1,2 .                      \tag{9}
$$
At a simple branch, $G\dot\Delta/\Delta'=Z(2I\dot J-3J\dot I)/(81 z^2)$ by (3). Use interpolation on the twelve roots. One needs the coefficient of $u^{11}$ in $u^j(2I\dot J-3J\dot I)$ modulo $\Delta$, divided by the leading coefficient $-27 z^2$ of $\Delta$, with the displayed prefactor. The polynomial has degree at most twelve and $\Delta$ has no degree-eleven term. The coefficient in question comes only from $-3J$ times $3z H_1$ in $\dot I$. It is $-243 z^3[u^{5-j}] H_1$, proving (9).

For the 26 velocities $H_1$ never has a degree-four term. The only label giving the degree-three term is $(1,3,1,0,0,1)$ in record order, giving exactly $R u^3$. This proves a nonzero value of (7) on $B'$ and singles out the line (4).

### Why these inputs suffice for the whole image

Use the map $A_{\rm tr}$ from the compact wave model to the sextic in the [inverse theorem](cyclic-prym-wave-inverse.md#the-two-maps), with $\ker r=\ker A_{\rm tr}$ in the indicated type and signs. By factorization of (7), the endomorphism on the protected negative sign given by $A_{\rm tr} B'$ is nonzero. Take the indicated sign projections over the field of cube roots of unity. This is an algebraic correspondence defined over a number field with algebraic character coefficients. The [absolute irreducibility at 37](cyclic-prym-global.md) applies after passing to a finite field of definition, using an embedding of the character field in $\mathbb Q_{37}$. Comparison therefore makes this endomorphism invertible. In particular the $r(B'\alpha_N)$ span the 26-dimensional compact image. This argument avoids any identification of possible additional specialized components with a preselected inverse.

It follows that every compact value of the first weighted trace is zero and every value of the second belongs to (4). If a certificate exists, [the compact inverse theorem](cyclic-prym-wave-inverse.md#how-to-use-the-result) gives a single closed point for which the holomorphic two-forms, with the full trace and parity operation, map onto this entire compact image. Some such form must give a nonzero value in (1), proving necessity. The same applies to **each** point with a nonzero compact output in the proper quotient, as the form varies.

## The other directions and a construction constraint

Over the base function field the five tests together on the compact image have rank **four**. Over the constants their combined image has dimension **seven**. Here is a calculation in the coefficient quotient by the regular line and its first derivatives. Use $[R^i u^j]_{\rm var}$ to mean the first variation in that direction, with a common scale. A basis of the five-dimensional quotient is given by
$$
                         u,\quad u^3,\quad u^4,\quad Ru^3,\quad Ru^4 .
$$
Indeed in the [order-one rules](cyclic-prym-wave-system.md#slots-and-rules) undo the scalings of the two variables. The directions $1,R^2,uR,u^2$ vanish there, and
$$
     [R]_{\rm var}=-\frac b{2m}[u]_{\rm var},\qquad
     [Ru^2]_{\rm var}=-\frac{2n}{b}[u]_{\rm var}-\frac{4c}{3b}[u^3]_{\rm var}.
$$
These are translation in $R$ and the projective rule using $[R^2u]_{\rm var}=0$. They also exhibit the basis by elimination. The other nonzero entries in the velocity table besides $Ru^3$ arise from exactly six labels.

* $(0,4,1,p,1-p,0)$ for $p=0,1$ gives $x^p u^4$.
* $(0,0,1,p,2-p,3)$ for $0\le p\le2$ gives $-zk x^p[(1+2ak)x u+2ak R]/D$. These are a common nonzero field multiple of $x^p[u]_{\rm var}$.
* $(0,2,1,0,0,3)$ gives the preceding velocity for $p=0$ times $u^2$, with nonzero $[u^3]_{\rm var}$ coefficient.

The two nonvanishings also follow by taking $a=0$ in the coefficient formulas. This proves both dimensions and identifies the four directions as exactly the space through weight five modulo the regular line and its first derivatives. The [three osculating quadratics](cyclic-prym-wave-osculation.md#rank-and-the-full-adjoints) span this space at the level of unrestricted coefficient matching.

For any proposed point field, group the traced terms by distinct finite values $u_i$ after parity. Write $\tau_i$ for the sum of $\eta_e\wedge\sigma$ at that position. Then
$$
             \sum_i\tau_i=0,\qquad \sum_i u_i\tau_i=0,\qquad
             \sum_i u_i^2\tau_i=c_0\frac{dx\wedge dz\wedge da}{Z^2\theta},
             \qquad c_0\in\mathbb C .                                  \tag{10}
$$
A successful construction needs at least three distinct finite values. With exactly three, (10) prescribes the individual weights as the last right side divided by $\prod_{j\ne i}(u_i-u_j)$. This gives a concrete target for constructing a family. The equations alone do not imply that the weights come from holomorphic two-forms.

## Using the test on an elliptic construction

Consider the [24 moving points](cyclic-prym-wave-osculation.md#the-prescribed-trace) in the raw coordinates (2). Write $S_*$ for the second cubic, $Y_*^6=\operatorname{disc} S_*$ and $r_2(X)$ for the quadratic coefficient of the velocity $r$ solving $X S_*+r S_*'=3e_0 S_*$, where here $e_0$ is affine in $u$ with slope $r_2$. Before the last trace over choices of $Z$ the points with their specified sheets satisfy the one-form identity
$$
                    \sum_\lambda \lambda^2\eta_{e(\lambda)}
                                 = 2Y_*\, r_2 .                        \tag{11}
$$
Indeed apply the functional in (8) to the [first-variation identity (4)](cyclic-prym-wave-osculation.md#the-resulting-first-variations). On a moving term it gives $-\omega_g|_\lambda$. To see this, express its numerator as an effective discriminant velocity. At a branch it is $Y_\lambda(\partial_i\Delta+\lambda_i\Delta')/(\alpha-\lambda)$ with the polynomials evaluated at $\alpha$. Apply partial fractions to $(g_i+\lambda_i g)/\Delta$ using (5). This gives the claimed negative evaluation. Here $Y_\lambda$ is the value of $Y$, so the chosen $W$ is $\theta Y_\lambda$.

On the right of that identity the shift is $g_*=u^2/Z+m/(3z)$, the quadratic and cubic coefficients are $M=-3Z^2 u^2$, $N=-z$. The coefficient of $R u^3$ after undoing the shift is $[u^3](\delta M-2g_*\delta N)=-3Z^2r_2$. Thus (9) gives (11). In fact $Y_* r_2$ itself is a multiple of the second elliptic differential evaluated at infinity, by restriction of $-Y_*(du-r\,ds)/(3S_*^{2/3})$ in a base direction with coordinate $s$.

This points to the main issue with using the fixed osculation at infinity. The required holomorphic two-form on **that** base in the character of $1/(\theta Y_*)$ does not exist. To check this take
$$
     l=aw/D,\qquad L=1+4(1+k^2/w)l,\qquad F=lL\operatorname{disc}_u S_* .
$$
Now $m,b,c$ in (2) are affine in $l$ and $hD^3=w^3 l^4 L^5 (w/(w+4k^2l))^{12}$. Remove the sixth power. The branch in the $l$-line consists of $F$, squarefree of degree eleven, and the total degree with multiplicities is eighteen. Indeed the replay tests squarefreeness and degree at $x=2,Z=3$ modulo $1009$.

Write the two-form as contraction of $dx\wedge dZ\wedge dl$ with a field $(U,V,H)$ divided by the reduced sixth root. At a general point of each finite branch the coefficients have no pole and the field must be tangent, by the [local order argument](cyclic-prym-wave-coefficients.md#a-tangency-condition-for-constructing-positions). Everywhere else in the finite line they must also be regular. At infinity the root has a pole of order three and $dl$ one of order two. Thus the degrees are bounded by $1,1,3$ respectively. But
$$
                   U F_x+V F_Z+H F_l=0\pmod F
$$
on these eight coefficients has an eight-row minor $205$ at the test point, taking the first eight coefficients in ascending powers of $l$. This proves the claim. It is specific to using the same two-form for the 24 points coming from this second cubic. Formula (11) suggests varying the marked point of osculation, or constructing the weights directly by (10).

## Replay

~~~sh
d=research/cyclic-triple-residual
for t in wave wave_system wave_descent wave_inverse wave_targets wave_lines wave_moment; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

The new calculation checks (9) on the sixteen monomials over the rationals, the seven labels and the residue matrix at $x=a=1,Z=2$ modulo $1009$. The three shape rows have rank three. Adjoining the elliptic row gives four, the compact rows bring the rank to eight, and the last basis direction gives nine. The program uses the protected velocity table, Python 3.10 or later, SymPy, NumPy, PyYAML and python-flint. The Hodge arguments are for mathematical review.

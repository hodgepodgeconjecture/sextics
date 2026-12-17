# A moving line on the wave cover and one coefficient at infinity

**Theorem for review at the protected coefficient.** There is a second elliptic map on a family of curves on the [wave cover](cyclic-prym-wave-descent.md). It detects a compact target even after removing the first elliptic map. The family uses seven scalar equations for seven unknowns, with three free parameters. A single first derivative of the leading coefficient of a quadratic gives the resulting holomorphic three-form. The construction works for **all 26 compact targets**, including the original scalar $M$ of [equation (8)](cyclic-prym-wave.md#the-moving-term).

This gives a product test and a particular moving elliptic point to use in a construction. The test still requires a relation. The nonzero trace proved here is a map **out of** the compact classes, and does not yet give a supporting divisor or a certificate. The [replay](cyclic_prym_wave_lines.py) verifies the two seeds and compares the traces in three ways. Prepared with OpenAI Codex assistance.

## The seven equations

Keep $k=5/7$, $w=z^2-4$, $D=w-4ak^2$, $h=a^4(1+4a)^5$. Use $t=v_{\rm orig}/y$ and $x=x_{\rm orig}/y$. Put
$$
\begin{aligned}
 q(R)&=Q/D=l R^3+mR^2+nR+o,\qquad l=-z,\\
 m&=kx+ak^2w/D,\qquad n=(k+2ak^2(w+2k)x/D)t,\\
 o&=t^6+x^6+1+k^2(1+a(w+4k))x^2t^2/D .
\end{aligned}
$$
Over three independent parameters $s,z,a$, take a scalar $c$ and two quadratics $r,b$ in $t$. Equate coefficients in
$$
          x=st+c,\qquad q(r(t))=b(t)^3.                                \tag{1}
$$
This is a weighted line on the threefold $b^3=q(R)$ over the spatial plane with coordinates $t,x$. The two variables $R,b$ have weight two. Write $r_i,b_i$ for coefficients in increasing order, $d=q_R(r)$, and $f=q_x(r)$ before substituting $x=st+c$. Require the following seven polynomials to form a basis through degree six,
$$
             f,\quad t^i d,\quad -3t^i b^2\quad (0\le i\le2)
$$
with the three $d$ rows first after $f$. Take one irreducible component over $\overline{\mathbb Q}$ as specified below. Adjoin $j+1/j=z$ and $\theta^6=hD^3$. Write $\mathcal B$ for a smooth projective model, choosing a component throughout.

Take $\Delta=\operatorname{disc}_R q$ after substitution of the line, so $P=D^3\Delta$. The curve over $\mathcal B$ is
$$
                    C\colon\quad Y^6=\Delta(t),\qquad W=\theta Y .          \tag{2}
$$
Here $W$ is the variable of the actual wave cover. We require degree twelve, simple roots, $b_2\ne0$ and coprimality of $b$ with $\Delta$ and $d$. Additional open conditions used in the proof are given below.

For a [negative label](cyclic-prym-wave-targets.md#the-26-right-sides) $N$ vary the **original** sextic by $F_\epsilon=F+\epsilon yN/T$. Thus $\dot q=\dot Q_N/D$ at fixed $x,t,z,a$ with $\dot Q_N$ from that table. We use both the variation of the curves (2) with the line held fixed and the unique first variation of (1) at fixed $s,z,a$,
$$
               f\,\dot c+d\,\dot r-3b^2\dot b=-\dot q(r).              \tag{3}
$$
The small formula is
$$
          S_N=-\frac{\dot r_2}{3 b_2^2},\qquad
          \Omega_N=S_N\,\frac{ds\wedge dz\wedge da}{\theta}.           \tag{4}
$$

**Product test.** The forms $\Omega_N$ extend holomorphically and are linearly independent over the constants. On $E\colon V^2=4U^3-27$ put $\eta=dU/V$, $\nu=U\,dU/V$. For any nonzero constant combination $\Omega$ of (4), existence of the protected certificate is equivalent to exactness of
$$
                  \Omega\wedge\nu\qquad\text{on }\mathbb C(\mathcal B\times E).
                                                                         \tag{5}
$$
The elliptic variable of (5) is independent. The [wedge test](cyclic-prym-wedge.md) is available on this threefold too, as explained below.

## Two seeds

Take $N=T v_{\rm orig}^4 x_{\rm orig}$, so $\dot q=xt^4$. Both rows work separately.

| prime | $(z,a,s,c)$ | $r$ coefficients | $b$ coefficients | determinant | $c_s$ | $\dot r_2$ | $S_N$ |
|---:|---|---|---|---:|---:|---:|---:|
| 13 | $(3,1,9,5)$ | $(7,0,4)$ | $(11,12,7)$ | 10 | 9 | 7 | 8 |
| 19 | $(3,1,1,8)$ | $(13,17,11)$ | $(15,6,12)$ | 9 | 16 | 3 | 12 |

For $c_s$ use the same linear system with right hand side $-tf$. The replay checks (1), the unit determinant, the nonvanishings for (2) and (4) and the extra coprimality in the next section. Fixing $z,a,s$ at the displayed integers gives an étale lift by the Jacobian criterion and Hensel's lemma. This gives a characteristic-zero point with algebraic coordinates and the indicated open conditions. Take the component through such a point. In particular it dominates the three free parameters, and $S_N$ is nonzero on it. The map of the curve family to the wave cover is dominant since $x_s=t+c_s\ne0$ in the function field.

## The extra elliptic map

Use the binary cubic covariants with the coefficient variables fixed under $\partial_R$,
$$
           H=q_R^2-3q q_{RR}/2,\qquad J=2q_R H-3qH_R,\qquad
           J^2=4H^3-27\Delta q^2 .
$$
In formulas with no argument evaluate $H,J$ at $R=r(t)$. Require $H$ coprime to $\Delta$. Use
$$
          e_r:C\longrightarrow E,\qquad
          U=\frac{H}{b^2Y^2},\qquad V=\frac{J}{b^3Y^3}.
$$
With primes denoting the total $t$ derivative on the line,
$$
       e_r^*\eta=G\,dt/Y^5,\qquad
       G=\frac{b\Delta H'-2b'H\Delta-bH\Delta'/3}{J}.                  \tag{6}
$$
The map extends on the smooth complete curve. Hence $G$ is a polynomial of degree at most eight by the pole orders at the branch points and infinity. Formula (6) is also valid for the first elliptic map $e_\infty$ using the leading coefficients in $R$ of $H,J$, of degrees two and three respectively in $R$, and a fixed cube root of $l$ for $b$. This is the map of the [wave calculation](cyclic-prym-wave.md#the-ten-relative-classes) up to the normalization of the cubic and an elliptic automorphism.

Put $L=t+c_s$ and let $\dot\Delta$ use the deformation of $q$ **without moving the line**. Then
$$
            \sum_{\Delta(\alpha)=0}
           \frac{L(\alpha)G(\alpha)\dot\Delta(\alpha)}{\Delta'(\alpha)^2}
                = S_N .                                               \tag{7}
$$
For $e_\infty$ the left side is zero. This distinguishes the contribution from the elliptic line already removed in the wave quotient.

### Reduction of the twelve residues

On the smooth trigonal curve $q(R,t)=0$ use
$$
      \omega=\frac{L\,b\,\dot q(R)}{(r-R)q_R(R)^2}\,dt .
$$
The curve is taken in the line bundle of degree two on the $t$-line. It is smooth since every finite discriminant root is simple and the polynomial at infinity is $1+s^6-zR^3$ in the rescaled coordinate. Indeed a simple discriminant root gives a double root with nonzero transverse derivative. At infinity $\omega$ is regular by weights $1,2,5$ on the three numerator factors and $2,8$ on the denominator factors. Here $\dot q$ has weight at most five by the factor $y$ in the sextic variation. The leading coefficient of $r$ is disjoint from the three roots at infinity since $b_2\ne0$.

At $t=\alpha$ write $q=l(R-A)^2(R-B)$, $A\ne B$. Then $H=l^2(A-B)^2(r-A)^2$ and $J=-2l^3(A-B)^3(r-A)^3$. Consequently
$$
           \frac{G}{\Delta'}=\frac{b}{6l(A-B)(r-A)},\qquad
           \frac{\dot\Delta}{\Delta'}=\frac{\dot q(A)}{q_t(A)} .
$$
The second equality follows by following the double root. Using $dt/q_R=-dR/q_t$, the residue of $\omega$ at this ramification point is $-3$ times the summand in (7).

The other poles can occur only at $R=r$ above $b=0$. There $d$ is a unit and $r-R=b^3/d+O(b^6)$. The residues equal those of
$$
                        \frac{L\,\dot q(r)}{b^2 d}\,dt .
$$
This calculation allows a multiple root of $b$. By (3) and $L f+d r_s-3b^2 b_s=0$, at those roots the last differential has the same principal parts as
$$
                        \frac{-L\dot r+\dot c\,r_s}{b^2}\,dt .
$$
The sum of its finite residues is $-\dot r_2/b_2^2$ by the coefficient at infinity. The residue theorem gives (7). For the map at infinity in $R$ replace $b/(r-R)$ in $\omega$ by $\sqrt[3]{l}$. The ramification computation takes the same limit, and there are no other poles. This proves the vanishing.

The replay compares (7), the remainder giving the sum at $b=0$, and (4) for all 26 variations at each seed. It also tests the zero sum for $e_\infty$. It calculates the discriminant derivative by interpolation, independently of the implicit derivative in (3).

## Why this is a compact trace

We give the extension argument. A field identity on the moving line would leave a possible error from its punctures. The following argument computes a proper correspondence on $(3,1)$ classes.

Write $X_\epsilon=V(F_\epsilon)$ and $D_X=X_\epsilon\cap\{y=0\}$. The section $D_X$ is constant and smooth, as seen at five. On $X_\epsilon$ use the logarithmic form
$$
                 \sigma_\epsilon=\operatorname{Res}
                             \frac{T\Omega_5}{y F_\epsilon}.
$$
Here $\Omega_5$ is projective volume. Its residue on $D_X$ is constant in $\epsilon$. Use the following refinement of the ordinary boundary for the deformation. Take local absolute four-form lifts on the total family, logarithmic along $D_X$, with their **absolute** residue prescribed to be the pullback of that fixed three-form on $D_X$. The differences are $d\epsilon$ times regular relative three-forms. Their Čech class on the fiber is, up to a common sign, the $(3,1)$ component of
$$
                  \alpha_{N,\epsilon}=\operatorname{Res}
                              \frac{N\Omega_5}{F_\epsilon^2}.
$$
Indeed in affine charts take the horizontal lifts of $\partial_\epsilon$ given by $\partial_\epsilon-y(N/T)\xi_i$ where $dF_\epsilon(\xi_i)=1$ in the spatial directions. They have no spatial part on $D_X$. Contract the absolute volume with the lift to obtain the prescribed lifts of $\sigma_\epsilon$. The differences use $y(N/T)(\xi_i-\xi_j)$ against the relative volume with numerator $T/y$. This is precisely the normal-lift formula for a double pole, with numerator $N$, by the [normal sequence calculation](../../docs/03-geometric-support.md#two-forms-on-curve-families).

### Pullback and trace on the line family

Work first over a dense open of $\mathcal B$ and generic $\epsilon$. Here vary the line **as well**, by (1) for $q_\epsilon$. Its invertible differential gives étale coordinates $s,z,a,\epsilon$ on the resulting parameter space. Use $C_\epsilon$ as in (2) with $x=st+c_\epsilon$. Write $\Delta_\epsilon$ for the resulting discriminant including this line motion. Use the correspondence from this family to $X_\epsilon$ given in [the compact target calculation](cyclic-prym-wave-targets.md#the-simple-form-on-the-pencil). Thus take the finite Prym algebra from the wave curve to the pair, then the root incidence to the sextic. The trace of the logarithmic four-form is a nonzero constant times
$$
                \frac{L\,dt\wedge ds\wedge dz\wedge da}{\theta Y}.      \tag{8}
$$
Indeed the trace there is a constant times $dx\wedge dz\wedge da\wedge dt/W$. At fixed $\epsilon$ the derivative $x_s$ is $L=t+(c_\epsilon)_s$. One can use the indicated $j$ sheet since both sheets give the same trace, or their average. The rational correspondence uses the full finite incidence, including all three lifts of the opposite cube rotations. All these calculations are on the dense chart for now.

Take the closures and resolve over the deformation parameter. For generic $\epsilon$ we may shrink the base of the curves so the correspondence over the entire proper curve is finite with smooth source, keeping the open where the curves are smooth. Indeed a proper generically finite morphism of equal dimension from an integral component can fail to be quasi-finite only over codimension at least two in the smooth target. These loci can be avoided on general curves since their dimension is one. Use the same argument on the total family, retaining general parameter values, and use generic smoothness for the sources over the parameter spaces. Components, if needed, are taken with the given multiplicities.

Pull back the local lifts above and trace to the curve family. Locally analytically one can choose a lift near each of the finitely many preimages. These local traces compute the ordinary pullback and pushforward on the Čech class of the differences. To recall the trace rule, on a finite map between smooth spaces the trace on regular forms is regular, as may be checked at a general point of each divisor in coordinates with one map $v\mapsto v^e$. It induces proper pushforward on Hodge cohomology, for instance by pairing with test forms and integrating off the branch set. It commutes with the factor $d\epsilon$. A pulled-back logarithmic form has at most logarithmic poles at generic points of divisors, with residue the pulled-back residue times the order of the divisor. The finite trace has at most logarithmic poles there, with residue the sum of the traces of the residues. These assertions also follow in the same coordinates. For the differences of the lifts there are no such poles. We check the absolute residues of the lifts themselves.

* At finite $t$, any component mapping into $D_X$ has $x_{\rm orig}=v_{\rm orig}=0$ there since both ratios to $y$ are finite. Its image in the fixed $D_X$ has dimension at most one, so pullback of the prescribed three-form is zero.
* At $t=\infty$, the relation $x_{\rm orig}=s v_{\rm orig}+c y$ handles $v_{\rm orig}=0$ in the same way. Otherwise use $v_{\rm orig}=1$. We claim every limiting point in $D_X$ is algebraic over $(s,z,a)$ **without** $\epsilon$. Thus its absolute residue has no $d\epsilon$ term. We justify the claim just below.

It follows that the traced lifts have only the pole at infinity and there have the prescribed absolute residue of (8), pulled back from the three-dimensional base. Indeed the relative residue of (8) there depends only on $s,z,a$ and the root choices since the leading coefficient of $\Delta_\epsilon$ is unchanged. The divisorial checks suffice for extension as logarithmic forms along the disjoint infinity sections, after an étale change to separate them. Thus the boundary on the proper curve family is the one computed using **any** absolute lifts of (8) with that residue.

### The limiting point

Use $R=u_{\rm orig}w_{\rm orig}$ in homogeneous coordinates and write the pair equation as in [the deformation family](cyclic-prym-wave-targets.md#the-deformation-family),
$$
             A_T T^6+B(R)T^3+C(R)=0,\qquad
             q=C+\lambda B^2,\qquad A_T=1+k^2/w,\quad\lambda=aw/D.
$$
Here we include the $\epsilon$ dependence in $B,C,q$. The following unnormalized equation holds for the $R$ supplied by the Prym correspondence,
$$
          q(J+Q_*q)^2-4\lambda B^2 H^3=0,\qquad
                   Q_*^2=\frac{-27\operatorname{disc}_R q}{1+4A_T\lambda}.
                                                                         \tag{9}
$$
In this equation the covariants are evaluated at the unknown $R$, independently of the quadratic $r$ of (1).

To verify (9), use [the normalized variables](cyclic-prym-wave-descent.md#the-correspondence-between-the-surfaces), writing $d_0$ for the normalizing length and $r_0=(R-R_0)/d_0$ for the translated coordinate. The cubic in [the degree-nine algebra](cyclic-prym-traces.md#the-two-algebras) is $q/g$. Its covariants are $d_0^2 H/g^2,d_0^3 J/g^3$, and its discriminant is $d_0^6\operatorname{disc}_R q/g^4$. The normalized $U r_0^2$ equals $-\lambda B^2/g$, and the auxiliary scalar called $Q$ there is $d_0^3 Q_*/g^2$. Substitution gives (9).

In the chart $v_{\rm orig}=1$ at $y=0$ the coefficient $B$ vanishes and $q=1+s^6-zR^3$. This uses the factor $y$ in every perturbation. The limiting $Q_*$ is algebraic over $s,z,a$ and finite. The polynomial $J+Q_*q$ does not vanish identically there, since at a simple zero of $q$ one has $J=2q_R^3$. Equation (9) is homogeneous with $R$ of weight two, so it holds in the new chart and forces the asserted algebraicity of $R$. The pair equation now gives it for $T$. Finally the two homogeneous incidence equations of the compact target calculation are finite in $u_{\rm orig},w_{\rm orig}$ and at $y=0$ are independent of the deformation. This proves the claim.

### The proper cup product

Compute the boundary of (8) near a branch point by lifting with $t$ fixed on the punctured chart and with $Y$ fixed on the branch chart. In the latter use $6\,dY/\Delta_\epsilon'$ for $dt/Y$ against the base volume. At infinity the first lift already has the prescribed absolute residue. The difference on overlaps, divided by $d\epsilon$, gives up to sign the principal part
$$
           \frac{L\,\partial_\epsilon\Delta_\epsilon}
                     {\theta\,Y\,\Delta_\epsilon'}\ ds\wedge dz\wedge da .
                                                                         \tag{10}
$$
Cup with the absolute one-form from the varying elliptic map and trace along the proper curve over the line parameters. Only its relative part (6) enters. Since $dt=6Y^5dY/\Delta'$ on the central curve, the Serre residues at the center would give six times the sum in (7) against $ds\wedge dz\wedge da/\theta$, with one apparent change. The derivative of the cubic now includes $q_x\dot c$. This change contributes **zero**. Indeed the same trigonal residue proof works with $\dot q=q_x$. The principal parts at $b=0$ use $Lf/(b^2d)$ and agree with those of $-r_s/b^2$, with zero total residue. Equivalently the variation of the cubic evaluated on the moving line uses just $-d\dot r+3b^2\dot b$. The formulas hold at general $\epsilon$ with the corresponding data and take this value at zero.

Here are details ensuring specialization also for the proper correspondence, without any finiteness assumption on the central incidence. Use the local parameter space of (1) over a disc about zero. Work near a general central line, so the curves remain smooth proper and the elliptic map is defined on their whole family. For the latter, the rational map to a fixed elliptic curve on a smooth variety extends, for example by elimination of indeterminacies and constancy on the rational curves of the blowup fibers. Close the finite incidence in the product of the family of curves with the projective sextic family over $\epsilon$. Keep the components dominating the parameter disc, with multiplicities. Specialize this cycle by the divisor of $\epsilon$. The result is an algebraic correspondence on the central fibers over the line open, possibly with additional components.

The fiber integral just computed is continuous in this specialization, as a current on the line open. In fact represent the $(3,1)$ component by smoothly varying forms on the smooth projective sextics, using harmonic representatives. Pull back, multiply by the pullback of $\eta$, and test against compactly supported forms on a small base chart with coordinates $s,z,a$. The incidence is proper over this chart and the disc. Integration over the cycle slices tends to integration over the specialized cycle. To see this on a resolution of each component, the slice currents are given up to normalization by $\partial\bar\partial\log|\epsilon-e|$ for varying $e$. The logarithms converge locally in $L^1$ at zero. This follows also by resolving the zero divisor to normal crossings and integrating first in one coordinate of the monomial, using local $L^1$ continuity of translates of $\log|v|$ and the integrable logarithms of the other coordinates. Push the divisor at zero down to obtain the specialization, by the projection formula. Thus the limit includes every component that could affect the answer. For general $e$ the integral is the holomorphic three-form computed by the Čech calculation. Indeed proper integration of these closed forms gives a closed current of type $(3,0)$, and equality in Dolbeault cohomology in that type is equality of forms. Passing to the limit proves the same formula on the central base. This also explains why using a moving line in this step avoids any extension problem for an elliptic map on a deformed curve.

## The product and the converse

Push the central incidence by the elliptic map over the base, then close it on $X\times(\mathcal B\times E)$. It gives a rational algebraic correspondence $A$ from $X$ to $\mathcal B\times E$. Use its equivariant average for the rotation of $T$ if necessary. In the [Prym incidence](cyclic-prym-wave-descent.md#the-correspondence-between-the-surfaces), rotation of $T$ by $\omega$ corresponds to rotation of $W$ by $\omega$. The latter rotates $Y$ by $\omega$ with $\theta$ fixed, hence acts on $E$ by $(U,V)\mapsto(\omega U,V)$. This equivariance holds on the families and is preserved by specialization. In particular averaging keeps the calculated component. Thus
$$
                  A\alpha_{N,0}=\mathrm{const}\,\Omega_N\otimes[\nu]    \tag{11}
$$
with the same nonzero constant for all labels, if one takes a common deformation family. Indeed the eigenvalue $\omega^{-1}$ forces the elliptic factor to be of type $(0,1)$, and cup with $\eta$ and proper projection to the base computes the other factor. The differential $\nu$ represents the nonzero opposite class by its double pole at infinity and character. The output on the compact base is holomorphic and agrees on the open with the form in (4), so this proves extension.

For precision about the common correspondence in (11), one can use the simultaneous deformation by the 26 parameters of the [compact calculation](cyclic-prym-wave-targets.md#the-deformation-family). On a common dense open do the calculation with each of the 26 partial derivatives in turn, holding the other coefficients fixed. The leading homogeneous terms at infinity, the section $D_X$ and $A_T$ are constant throughout. Indeed each perturbation vanishes at $y=0$, and the [degree bounds](cyclic-prym-wave-targets.md#the-deformation-family) include all cross terms. Now take a general line through the origin solely for specialization of the cycle and the 26 integrals. This gives (11) with one $A$. The computations can be made over number fields by choosing the direction over $\overline{\mathbb Q}$.

The seed test shows that $A$ is nonzero on the protected negative sign. The [fixed irreducibility result](cyclic-prym-global.md) at 37 gives injectivity on that sign, by comparison and the finite field of definition of the construction. This proves independence in (4), and by conjugation gives injection on the other sign as well.

For (5), the image of (11) for a nonzero combination is primitive in the middle cohomology of the product for a product polarization. Indeed its base factor is a top holomorphic form and the other factor has degree one. Hence its pairing with its conjugate is nonzero. Applying the transpose of $A$ and projecting to the protected pair gives a nonzero $(3,1)$ class on $X$ by this pairing. Classes vanishing on the function field are supported on proper subsets, and such degree-four classes here stay supported under these correspondences. For example use resolution and the weight sequence to express them by Gysin maps from degree two with twist, then compose the correspondences. The resulting cycles from threefolds still have dimension three. Thus exactness on the product gives a [nonzero protected relation](cyclic-prym-fixed.md) and hence a certificate. Conversely a certificate gives generic vanishing of every $\alpha_{N,0}$ and so exactness in (5).

One can replace the frame threefold by $\mathcal B$ in the [wedge criterion](cyclic-prym-wedge.md). The inputs to that argument are the injection of the protected pair, the specified two elliptic characters, the irreducibility and tensor obstruction at 37, and a nonzero holomorphic component in the negative sign. All hold here by (11) and the same fixed-member theorem. In particular a sufficient construction would express $[\Omega]$ on the algebraic closure of $\mathbb C(\mathcal B)$ as a sum of products of closed one- and two-form classes.

## One moving point for the prescribed scalar

Use the [nine-term label](cyclic-prym-wave-targets.md#locating-the-prescribed-scalar) $N_9$ representing $-M/25$ before this new transfer, with
$$
             V_0=-3z\partial_z-6(a+1/k^2)\partial_a .
$$
Since $V_0D=-6D$, the identity for $\dot Q$ becomes $\dot q=V_0 q+R q_R$ at fixed $x,t,R$. Uniqueness in (3) gives
$$
           \dot c=V_0c,\qquad \dot r=V_0r-r,\qquad \dot b=V_0 b .
$$
Adjoin $m_0^3=1+s^6$ and $Z^3=z$. The leading coefficient equation in (1) gives the moving elliptic point
$$
         e=(Zr_2/m_0,b_2/m_0)=(p_0,p_1),\qquad p_0^3+p_1^3=1 .
$$
Set
$$
 \eta_0=dp_0/p_1^2,\qquad
 \beta=\frac{\iota_{V_0}(ds\wedge dz\wedge da)}{m_0 Z\theta}.
$$
Then
$$
               \Omega_{N_9}=-\tfrac13 e^*\eta_0\wedge\beta .           \tag{12}
$$
This uses $V_0 Z=-Z$. It shows in particular that $e$ moves even along the lift of $V_0$. The formula is close to the wedge criterion but has a specific defect,
$$
               d\beta=\frac{400a^2+1739a+196}{25a(1+4a)}
                            \frac{ds\wedge dz\wedge da}{m_0 Z\theta}.
$$
Indeed the logarithmic divergence here is $-5+(a+1/k^2)h'/h$. One constructive question is whether one can correct the two-form without changing its wedge class, possibly by combining markings or taking traces from a different cover. In searching for a correction one must allow variation of the seven line coefficients. The displayed two-form only uses $s,z,a$ and the radicals.

## Checks

~~~sh
d=research/cyclic-triple-residual
for t in traces pairs wave_system wave_descent wave_inverse wave_targets wave_lines; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy, NumPy, PyYAML and python-flint. The computational inputs are the protected sextic, the earlier trace and variation identities and the two displayed small seeds. The geometric arguments, including the proper trace, are for mathematical review.

# The reciprocal elliptic point on a weighted line

**Results for review.** The [elliptic point](cyclic-prym-frame-mark.md#formulas-without-solving-for-the-frame) of a moving direction has a second elliptic point after a quadratic extension. In the [chart at five](cyclic-prym-frame-surface.md#one-wedge-after-completion) its differential is proportional to $\eta/\xi$. For this second point we give a test on the unframed field and a uniform estimate for the frame volume at **all** divisorial valuations. The test has a single interpolation condition along the polar fiber.

The new point gives zero pairing for the endpoint $y=0$. More generally it gives zero for every direction on any fixed spatial quadric with a nonzero coefficient of $uw$, $vx$ or $vy$. This includes all fixed spatial hyperplanes. The same argument extends to some hyperplanes involving $T$. A separate argument applies to the moving part of **any linear pencil of direction equations** at a general parameter. Special members can behave differently.

The [fixed instance](../../data/cyclic-triple-residual/instance.rec) remains open. Prepared with OpenAI Codex assistance.

## Two elliptic points

Use the [frame and product correspondence](cyclic-prym-frame-product.md). In a basis of the spatial line write the cubic as $Z=9(S^3+R^3)$, with $S,R$ the rows of the inverse frame. Its determinant is $r$, with $r^6=\Delta/(-27\cdot9^4)$ for $\Delta=\operatorname{disc} Z$. All fields are over $\mathbb C$. Take any algebraic direction $q$ over the unframed incidence field. Use a vector representative, and put
$$
 a=S(q),\quad c=R(q),\quad U^3=a^3+c^3=Z(q)/9,\quad
 h=H(q)=81r^2ac,\quad G=G(q)=729r^3(a^3-c^3)
$$
using the [binary covariants](cyclic-prym-frame-mark.md#formulas-without-solving-for-the-frame). Fix $\epsilon^3=-4$ and set
$$
 X_E=\epsilon ac/U^2,\quad Y_E=(a^3-c^3)/U^3,\qquad
 (X_-,Y_-)=(1/X_E,Y_E/X_E^{3/2}).
$$
Assume $X_E$ nonconstant, as otherwise the elliptic points are constant on each component. Both points are on $E\colon Y^2=1+X^3$. Use the full framing, cubic and square-root algebras, taking smooth projective models of their components. We have
$$
 \eta_-=\frac{dX_-}{Y_-}=-X_E^{-1/2}\frac{dX_E}{Y_E}
                 \ \propto\ \frac{r^2\chi_q}{U\sqrt h}.                 \tag{1}
$$
Here and below proportionality omits nonzero constants. Indeed $dX_E/Y_E=\epsilon(a\,dc-c\,da)/U^2$ and $r\chi_q=a\,dc-c\,da$. In the [surface chart](cyclic-prym-frame-surface.md#a-chart-near-a-triple-cubic) at $y=0$, $a=A,c=B$ and $U^3=1/9$, so $\sqrt{X_E}$ is proportional to $\xi$ with $\xi^2=3AB$. The two points arise from the two elliptic quotients of $Y^2=1+s^6$, by using respectively $(s^2,Y)$ and $(s^{-2},Y/s^3)$.

A successful marked pairing means that on some component, with pullbacks understood,
$$
      [\Omega]\smile[\bar\eta_-]\ne0\quad\text{in } H^1(\omega),
               \qquad \Omega\propto D\beta/r^5
$$
for $D,\beta$ of the [fixed quadratic $vx$](cyclic-prym-frame-mark.md#formulas-without-solving-for-the-frame). This suffices for a protected certificate by the [wedge criterion](cyclic-prym-wedge.md). For example, over the unframed field with $[q]$ adjoined one may seek a **rational** two-form $\zeta$ satisfying
$$
 \boxed{\quad
 d\zeta+\left(\tfrac13 d\log Z(q)+\tfrac12 d\log h
                       -\tfrac16 d\log\Delta\right)\wedge\zeta=0,\qquad
                 \Delta\,\chi_q\wedge\zeta=D\beta .
       \quad}                                                        \tag{2}
$$
Then $(U\sqrt h/r)\zeta$ is closed, and wedging with (1) gives a nonzero constant multiple of $\Omega$. The [field argument](cyclic-prym-wedge.md#necessity-and-arbitrary-poles) with this one-dimensional holomorphic input gives the nonzero pairing, by strictness and positivity. No extension check is necessary in (2).

There is no loss in using reciprocal marks if $q$ can vary over the algebraic closure. A successful point in the original criterion gives a point on $E$ via the nonconstant map from the Fermat cubic used in (1). Inverting again after adjoining the square root gives that original point up to a sign. Lift the once-inverted point back to the Fermat cubic and then to a spatial direction via the inverse of the chosen frame. This involves only finite extensions. The nonzero pairing persists under generically finite pullback by trace.

## A sixth-root algebra

Define
$$
            \lambda=rU^2\sqrt h,\qquad
            \lambda^6=\text{const}\cdot\Delta Z(q)^4 h^3 .
$$
The obstruction belongs to one character of this single algebra. The elliptic cochain $Y_-/X_-=Y_E/\sqrt{X_E}$ on the overlap of the opens $X_E\ne0$ and $X_E\ne\infty$ represents a generator of $H^1(E,\mathcal O_E)$ on the **second** elliptic curve, using $X_E=1/X_-$. Indeed at infinity on that elliptic curve its product with $dX_-/Y_-$ is $d\log X_-$ with residue $-2$. On the covering threefold the cochain for the obstruction is therefore proportional to
$$
                     \lambda^{-1}\frac{D\beta G}{\Delta}.              \tag{3}
$$
A choice of sign for the square root does not affect nonvanishing.

More precisely, denote the Plücker class by $H_{\rm Pl}$ and the evaluated spatial hyperplane class by $\mathcal L$ on a smooth projective model $Y$ of the field with $[q]$ adjoined. Resolve the maps to the unframed incidence and to the marked spatial point. Then $\Delta,Z(q),h$ are sections in classes $6H_{\rm Pl},3\mathcal L,2H_{\rm Pl}+2\mathcal L$ respectively, by binary covariance. In the following expressions the same symbols denote their effective divisors. Success forces
$$
\begin{aligned}
 h^1\big(Y,\mathcal O(K_Y+2H_{\rm Pl}+3\mathcal L)
       \otimes\mathcal J(\Delta/6+2Z(q)/3+h/2)\big)&\ge26,\\
 h^1\big(Y,\mathcal O(K_Y+6H_{\rm Pl}+2\mathcal L)
       \otimes\mathcal J(5\Delta/6+Z(q)/3+h/2)\big)&\ge41 .
\end{aligned}                                                         \tag{4}
$$
In particular a trivial first multiplier ideal is impossible since $H_{\rm Pl}$ is big and nef and $\mathcal L$ is nef.

Here are details of the characters. Work over the full product of torsors for the frame, $U$ and $\sqrt h$. Its group may permute components. Use the same letters $r,U,\sqrt h,\lambda$ for their transformation characters. A frame change acts on the holomorphic differential of the fixed Fermat curve by $r$, so on the $H^3$ factors of the two signs of the transpose correspondence it acts by $r$ and $r^{-1}$ respectively. Indeed evaluation is unchanged under the simultaneous transformations, and the elliptic factors have characters $r^{-1}$ and $r$, in order of signs $-,+$. Now use the [marked-fiber injection](cyclic-prym-mark-fiber.md#a-whole-copy-of-the-pair-at-every-value) on the covering threefold, composing the reciprocal mark with an isogeny $E\to E_f$ dual to the map from the Fermat cubic after choosing origins. Take the Lefschetz class invariant by averaging on a smooth equivariant model. A nonzero pairing makes the resulting map on the protected pair injective, even if only one component gives nonzero pairing. The character of $\eta_-$ is $r^2/(U\sqrt h)$ by (1). Consequently the two characters on the image in $H^{2,0}$ are
$$
            r\left(\frac{r^2}{U\sqrt h}\right)^{-1}=\lambda^{-1},
               \qquad r^{-1}\frac{r^2}{U\sqrt h}=\lambda ,
$$
of dimensions at least 26 and 41 respectively.

After complex conjugation the two structure-sheaf characters are generated generically by $rU^2\sqrt h$ and $r^5 U\sqrt h$. This follows even for split algebras from the regular group action on the generic torsor. One can compute the cohomology on the quotient by the kernel of $\lambda$ since holomorphic two-forms descend to a smooth quotient model by normalized trace. On a log resolution take the normalization of the sixth-root algebra. The valuations of these generators have fractional expressions $\Delta/6+2Z(q)/3+h/2$ and $5\Delta/6+Z(q)/3+h/2$ using the pulled-back divisors, before taking floors. The line-bundle classes of the generators are those in (4). The [normal crossings and Serre duality argument](cyclic-prym-frame-mark.md#a-singularity-condition-on-the-cubic-cover) works with sixth roots as well, giving (4). This includes the case of coincident divisor components.

## A uniform volume estimate

Work at a divisorial valuation on any smooth model of a finite extension of the framed field. Use a uniformizer $\pi$ and the integer-normalized valuation $v$. For a rational top form $\beta$, put $b=v(\beta)+1$, its order in a logarithmic frame using $d\pi/\pi$. This order scales by the ramification index in finite extensions. Indeed the residue field extensions are separable, and the normal logarithmic differential transforms by that index up to regular terms.

In an integral basis of the spatial line let $\sigma,\rho$ be the minima of the orders in the rows $S,R$, respectively. Put $s=\min(\sigma,\rho)$ and $u=v(r)$. Thus $u\ge\sigma+\rho$ and $u\ge0$ by integrality of the cubic and its discriminant. We claim
$$
           \boxed{\qquad b>0,\qquad
                        b\ge3u+3\max(-s,0).\qquad}                   \tag{5}
$$
Here $\beta$ uses this basis. Under an integral basis change it changes by a unit.

To see the geometric meaning of $\beta$, consider the incidence of marked points on the weighted lines in $W\colon Z^2+L Z+M=0$. On an affine spatial chart $W$ has a regular volume generator
$$
                \frac{dx_1\wedge\cdots\wedge dx_4}{2Z+L}
$$
by the residue convention. Smoothness follows from that of the fixed fourfold off $Z=0$ and of $M=0$ there. The latter sextic is smooth by reduction at five. Pull back the generator along the incidence, contracting first with the derivative along the affine line parameter. With line basis $p_0,p_1$ in homogeneous spatial coordinates, $p_0$ in the affine chart and $p_1$ the affine direction, its value at parameter zero is up to sign
$$
              \beta(\delta_1,\delta_2,\delta_3)
            =\frac{\det[p_0,p_1,\delta_1p_0,\delta_2p_0,\delta_3p_0]}
                         {2Z(p_0)+L(p_0)} .
$$
This is the form of the [frame identity](cyclic-prym-frame-product.md#a-normalized-frame) before division by $r$. Indeed a frame change contributes its determinant to the first two columns, and varying the basis adds only combinations of those columns to the variations. The ratio is independent of the point on the line by that identity. It can be evaluated even at zeros of the displayed denominator by the regular residue description. Thus $b>0$.

Interchange the two rows if necessary so that $\sigma=s$. Use an integral affine parameter $t$ with
$$
                  S=\pi^s t,\qquad R=c_0+d_0 t,\qquad v(c_0)=u-s .
$$
For this choose the spatial affine chart by a constant linear form nonzero at the reduction of the kernel of $\pi^{-s}S$, then scale the direction column by a unit. Since $v(d_0)\ge s$, after at most a quadratic extension choose
$$
       \kappa^2=-d_0/\pi^{3s},\qquad
       t_*=\frac{\kappa c_0}{1-\kappa d_0}
$$
with $1-\kappa d_0$ a unit, choosing the sign if necessary. Indeed $v(\kappa d_0)\ge0$, and $v(t_*)\ge u-2s\ge0$. The same formula works with $d_0=\kappa=0$. At this point the affine derivative of $Z$ is zero. Both $S(t_*),R(t_*)$ have order at least $u-s$, so $v(Z(t_*))\ge3(u-s)$.

For $u-s=0$ the claim follows from $b>0$ since $u\ge 2s$. Otherwise use $Z$ as one local coordinate on $W$ at the reduction of this point, together with three affine spatial coordinates. This is possible by smoothness of $M=0$. Evaluate the pulled-back volume on the line derivative and three logarithmic base derivatives. These latter derivations preserve all powers of $\pi$. The $dZ$ row vanishes on the line derivative and has order at least $3(u-s)$ on each base derivative.

If $s>0$ there is an additional factor of order at least $3s$ in **every** remaining three-column determinant. Indeed, modulo $\pi^{3s}$ the entire spatial line lies on $M=0$, since all coefficients of $Z$ vanish there. Over this Artin ring each logarithmic variation of the line gives a section of its normal bundle in the smooth sextic $M=0$. Concretely, differentiate the linear parametrization of the line and use the differentiated equation $M=0$, valid modulo the same power. A variation of the selected parameter point adds only a tangent vector. In the normal sequence
$$
             0\longrightarrow N_{\ell/M}\longrightarrow
                  \mathcal O_\ell(1)^3\longrightarrow
                              \mathcal O_\ell(6)\longrightarrow0
$$
the last arrow is surjective by smoothness, already on the residue line. The wedge of any two such sections is zero because $H^0(\ell,\mathcal O_\ell(-3))=0$ over this Artin ring. Their evaluations wedged with the line tangent therefore vanish. This proves the extra divisibility. Together the two estimates give (5).

We also have $b>3u$ when $s=0$. This is immediate if $u=0$. When $u>0$ the two reduced frame rows are dependent, so the reduced cubic is zero or a pure cube. In the first case use the same normal bundle argument modulo $\pi$. In the second case the special endpoint selected by $t_*$ is the unique zero of this cube. It comes from the unique $T=0$ point of an ordinary line on the fourfold, by choosing the cube root of the reduced cubic as the linear $T$ coordinate. This set of points has dimension at most one by the [ordinary line bound](cyclic-line-dimension.md#dimension-and-replay). Thus the two spatial base derivatives in each remaining determinant are dependent modulo $\pi$. Indeed the normal logarithmic derivative reduces to zero, and derivatives along the divisor have rank at most one at the generic point. This gives the strict bound in both cases.

## The interpolation test

For a spatial quadratic $P$, write its restriction in frame coordinates as
$$
                      p_0 S^2+p_1 S R+p_2 R^2.
$$
The [compact trace calculation](cyclic-prym-frame-product.md#compact-trace-of-the-same-quadratic) works unchanged for $T(2T^3+L)P$. Its top form is proportional to $p_1\beta/r$. The corresponding reciprocal cochain is proportional to
$$
           F=\frac{\beta}{r U^2\sqrt{ac}}\,p_1(a^3-c^3).
$$
The next test concerns a smooth projective model with the maps and radicals defined, resolving $X_E$ as a map to the projective line. Set
$$
       F_1=\frac{\beta}{r U^2\sqrt{ac}}
                 \big(p_1(a^3-c^3)+2p_2a^2c-2p_0ac^2\big).
                                                                    \tag{6}
$$
Then $F-F_1$ is regular above finite $X_E$. The obstruction vanishes if and only if there is a rational top form $J$ regular off $X_E=\infty$ such that $F_1-J$ is regular above $X_E=\infty$.

To check this, use an integral line basis with first vector a primitive representative for $q$. Formulas for $F,F_1$ are unchanged by scaling $q$, using compatible radicals. Write $\alpha=v(a),\gamma=v(c)$. Above $X_E=0$, after interchanging $S,R$ take $\alpha<\gamma$. Then $v(U)=\alpha\ge0$ by integrality of the cubic. The inverse matrix gives $v(p_2)\ge2\sigma-2u,\ v(p_0)\ge2\rho-2u$. Hence the two terms of $F_1-F$ have logarithmic orders at least
$$
       b-3u+2\sigma+\tfrac12(\gamma-\alpha),\qquad
       b-3u+2\rho+\tfrac32(\gamma-\alpha)
$$
respectively, both strictly positive by (5). Over the overlap with $X_E$ a unit we have $\alpha=\gamma=v(U)$, so the same lower bounds apply without the last terms. They are still strictly positive by (5) and the strict bound for $s=0$. This proves the regularity on the whole first open by the divisorial criterion. On the two opens the cochain $F$ may now be replaced by $F_1$. Vanishing is exactly the stated splitting since the first Čech cohomology of a cover injects into the first sheaf cohomology, or directly by Mayer–Vietoris.

In the chosen integral basis write $P',Z'$ for derivatives along the second basis vector at $q$. The binary Jacobian of $Z,P$ gives
$$
             F_1=\frac{\beta}{27 r^2 U^2\sqrt{ac}}\,
                            \big(3Z(q)P'-2P(q)Z'\big).              \tag{7}
$$
Above $X_E=\infty$ we have $\alpha=\gamma<v(U)$. The term with $Z(q)$ has logarithmic order at least
$$
                          b-2u+v(U)-\alpha>0 .
$$
Thus only the term with $P(q)Z'$ needs interpolation there. For example if that term also has positive logarithmic order everywhere above infinity then $J=0$ works. The formula uses any integral completion of $q$ to a basis. A change of the second column only changes the separation in (7) by regular terms after allowing for the determinant unit.

## The excluded quadrics

Suppose $P(q)=0$ and $P$ has at least one nonzero coefficient in the slots $uw,vx,vy$. The preceding argument gives vanishing of the reciprocal pairing for the top form of $P$. To see why this excludes the protected pairing, compose the evaluation transpose on $H^4(X)$ with pullback along the map to the product using the reciprocal mark and the isogeny as above. The kernel is given by a finite diagram of smooth projective varieties, so the [full projection argument](cyclic-prym-centralizer.md#removing-every-other-character-at-the-same-prime) applies. It contains the class $[T(2T^3+L)P]$. In the protected character its projection is the same expression using just the three specified slots, by the monomial weights. This is nonzero by the [independent quadratic numerators](cyclic-prym-dual.md#a-single-differentiation-in-the-original-coordinates). Therefore the kernel contains all of $V$. This proves the claimed vanishing for the fixed $vx$ pairing. The argument holds on every further finite extension by pullback.

For any nonzero spatial linear form $\ell$ one can take $P=\ell p$ for some coordinate $p$, pairing a nonzero coefficient with a partner from the three slots. Thus every spatial hyperplane mark fails. The vanishing applies without any transversality condition on the intersection with the spatial hyperplane.

### A bound with the exact cost of the frame determinant

In fact let $z=v(U)$ and work above $X_E=\infty$, so $\alpha=\gamma<z$. With the second column of the frame denoted by $(b_1,d_1)$ we have
$$
 \frac{Z'}{27}=\frac{U^3 b_1+c^2r}{a}.
$$
The logarithmic order of the second term in (7) is therefore at least the smaller of
$$
       b-u+v(P(q))-2z,\qquad b-2u+v(P(q))+z+s-2\alpha .
$$
The second bound is strictly positive. Indeed $u\ge\alpha+s$ and (5) give the lower bound $2s+3\max(-s,0)+z-\alpha>0$. Thus for a successful reciprocal mark, **for each** $P$ with nonzero projection there must be a divisor with
$$
             2z \ \ge\ b-u+v(P(q))\
                    \ge\ 2u+3\max(-s,0)+v(P(q)).                    \tag{8}
$$
More precisely the first inequality implies the polar term has exactly the first indicated logarithmic order, since the other summand has positive order. Such a pole may still be removed by interpolation. For necessity it suffices to use the components of the polar fiber on a fixed resolved model for each component giving a pairing.

In particular if $v(P(q))\ge2z$ everywhere above infinity then $J=0$ works, since $b>u$ by (5). For example impose $Z(q)=g(q)^3$ with $g$ a spatial linear form such that $g^2$ has a nonzero coefficient in one of the three slots. This is the mark given by an ordinary hyperplane involving $T$. Take $P=g^2$ to obtain vanishing for **every** such $g$. When $g$ is supported on a subset containing none of the three pairs, the projection argument with this square gives no conclusion.

## A linear test on the direction line

Resolve the framed model with $[q]$ adjoined, before taking the radicals $U,\sqrt h$. Use the map $f$ given by $t=c/a$, assumed nonconstant. In this chart
$$
                 \eta_-\ \propto\ \frac{dt}{(1+t^3)^{1/3}t^{1/2}} .
$$
The covering curve has weights $1/3$ at the three roots of $t^3=-1$ and $1/2$ at $0,\infty$ in the [fiber test](cyclic-prym-period-fibers.md#a-finite-test-for-every-rational-power). Their sum is two. With the notation of that test, nonvanishing for this mark is equivalent to the existence of a map $\phi\colon F\to\mathcal O_{\mathbb P^1}$ satisfying
$$
 \phi(\Omega)=1,\qquad
 \phi(a_0)(V_{a_0}(1/3))=0\quad(a_0^3=-1),\qquad
 \phi(a_0)(V_{a_0}(1/2))=0\quad(a_0=0,\infty).
$$
Indeed the space of differentials of this character on the curve is one-dimensional, and the dual pairing with its conjugate is nonzero. Use the full base change, even if disconnected. In particular the mark cannot succeed if at even one of the five values the section lies in the indicated flag. The ordinary elliptic point uses three weights $2/3$ instead.

## General members of direction pencils

Let $Y$ now be any fixed smooth projective generically finite cover of the frame threefold. On $Y\times\mathbb P^1_t$ take any nonconstant rational function $s$, and on $Y\times C$ pull it back by a finite curve map $C\to\mathbb P^1_t$. For every $\eta_C\in H^{1,0}(C)$, on smooth fibers of a resolution of this pencil the class
$$
                        \Omega\boxtimes\bar\eta_C
$$
restricts to zero. This also holds on each component separately. In particular for a linear pencil of rational direction equations, after removing common factors, neither elliptic point can work at a general scalar. This includes $Z(q)=\lambda G(q)$ for a fixed spatial cubic $G$ whenever the quotient varies. Only moving components dominating the threefold are candidates, and the assertion for a general scalar leaves finitely many special values for any one pencil.

In detail, take $\pi$ from the resolved fourfold to $Y\times C$ and write $i$ for inclusion of a full smooth fiber $D$. By the [invariant cycle and hard Lefschetz argument](cyclic-prym-pencils.md#global-invariant-cycles-for-a-pencil),
$$
                  i_* H^{2,0}(D)=[D]\smile\pi^*H^{2,0}(Y\times C)
$$
using birational invariance of holomorphic forms. The class $\pi_*[D]$ has no $H^1(Y)\otimes H^1(C)$ part. For a general fiber its divisor is pulled back from $Y\times\mathbb P^1$, by flatness of the finite map and removal of the base locus of codimension at least two. The cohomology class is the same for every fiber. In the integral against $\bar\Omega\boxtimes\eta_C$ both parts of $H^{2,0}(Y\times C)$ now give zero. For $H^{2,0}(Y)$ the degree on the curve cannot be two, and for $H^{1,0}(Y)\otimes H^{1,0}(C)$ the two holomorphic one-forms wedge to zero on the curve. This proves the claim by duality. To pass to the direction equation, a general fiber has no entire component over the base locus and gives a smooth model of the moving incidence. Further finite extensions preserve zero pullback. The argument does not treat arbitrary nonlinear variations of the equation or restrictions to resolved components of singular fibers.

## Replay

From the repository root with Python and SymPy, run

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_reciprocal_mark.py
~~~

The [replay](cyclic_prym_reciprocal_mark.py) checks the elliptic, covariant and stationary-point formulas, and the linear arithmetic of the divisorial estimates. The volume bound, character descent and interpolation proof require geometric review.

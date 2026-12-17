# The pole fiber of the elliptic mark on weighted lines

**Results for review over $\mathbb C$ at the protected member.** Over general $z,a$ the full moving line family has slope degree **891** and, after adjoining the slope radical, elliptic degree **2376**. We describe every branch above one elliptic point at infinity. For the [marked pairing](cyclic-prym-mark-fiber.md) on the threefold, its possible contributions reduce to

* the [66 finite cusp pairs](cyclic-prym-wave-secants.md), with the explicit slope derivative there,
* components over **individual points** on $a=0,-1/4$ in $\mathbb P^1_z\times\mathbb P^1_a$.

In particular a different set of 30 moving branches with divergent intercept can give a local relative form, but the character in which a supporting two-form is needed has dimension **at most 20** there. This reduction is for the specified elliptic mark on the line space and the stated radical extensions. The local formulas give neither a global two-form nor the [protected certificate](../../data/cyclic-triple-residual/instance.rec). [Replay](cyclic_prym_wave_fiber.py). Prepared with OpenAI Codex assistance.

## Line space and degrees

Use the notation $q,g,I,J$ of [the secant calculation](cyclic-prym-wave-secants.md#twelve-cusps), homogenized by $y$, so $g=m/(3z)$ and $q(g+U)=-z(U^3+IU+J)$. The coefficients are
$$
 m=kxy+A y^2,\quad n=(k y+Bx)t y^2,\quad
 o=x^6+t^6+y^6+Cx^2t^2 y^2 .
$$
Over the algebraic closure of $\mathbb C(z,a)$ normalize and complete the curves of solutions of
$$
           q(r)=b^3,\quad x=st+cy,\qquad
                      r,b\ \text{binary quadratics in }t,y .
$$
Take all components dominant over $s$. Count their degrees together. Write $r_2,b_2$ for their coefficients at $t^2$. Adjoin $m_0^3=1+s^6$ taking all sheets, and fix $Z^3=z$. The mark is $e=(p_0,p_1)=(Zr_2/m_0,b_2/m_0)$ on $p_0^3+p_1^3=1$.

Fix $\kappa^3=-z$ and the infinity point $p_1/p_0=\kappa/Z$. Here is its fiber. Counts before adjoining $m_0$ are for the chosen $\kappa$. Orders refer to the uniformizer $1/p_0$ **after** adjoining $m_0$.

| Branch | Count before | Sheets above each | Order | Degree contribution |
|---|---:|---:|---:|---:|
| Two finite cusps | 66 | 3 | 1 | 198 |
| Diverging intercept and varying slope | 30 | 3 | 2 | 180 |
| One finite cusp and one point at infinity | $6\cdot12$ | 1 | 4 | 288 |
| Double point at infinity | 6 | 1 | 1 | 6 |
| Bounded quadratics at a special slope | $6\cdot284$ | 1 | 1 | 1704 |

Each branch in the last three rows is unramified over its slope $s=\xi$, $\xi^6=-1$, **before** the radical. They exhaust that slope for the three choices of $\kappa$. Thus the slope degree is $3(12+1+284)=891$ and the last column sums to 2376. As a consistency check, $r_2$ as a rational section of the pullback of $\mathcal O_{\mathbb P^1}(2)$ has total pole degree $3(66+2\cdot30+6\cdot12)=594$. It has $2\cdot891+594=2376$ zeros counted with orders, all away from the six special slopes. On the radical cover this gives three times as many zeros of $p_0$, whose degree on the elliptic curve is three.

For the slope at infinity use $t=s'x+c'y$, $s'=1/s$, $c'=-c/s$. The leading coefficients then transform by $s^{-2}$, as does $m_0$. Thus $e$ is unchanged.

## Finite intercept

For unbounded quadratics use [equations (2) of the secant calculation](cyclic-prym-wave-secants.md#resolving-the-leading-pole) in binary forms,
$$
 r=g+X/\epsilon,\quad b/\kappa=X/\epsilon+\epsilon L,\qquad
 I=3XL+3\epsilon^2 L^2-\epsilon W,\qquad J=XW+\epsilon^3 L^3 .            \tag{1}
$$
Normalize one unit coefficient of $X$ and allow any quadratic $X$ with nonzero reduction. The Gauss valuation argument applies without requiring that $r_2$ have a pole. For a nonspecial slope the limit gives precisely two finite cusps. The lifting and variation in $s$ hold by the secant calculation. For the vertical line use $s'=0$ and the same argument. Generic cusps have different $t$ coordinates, ruling out a vertical secant.

At $s=\xi$ the limiting $J$ vanishes at $y=0$. The limiting $I$ is divisible by $y^2$, with
$$
 (I/y^2)(1,0)=-\xi(k^2\xi+3zB)/(3z^2)\ne0
$$
in the order $t,y$. There are no finite secants of slope $\xi$, and no cusp has $x-\xi t=0$. We verify these open conditions below.

* For a mixed pair, $c$ is fixed by the finite cusp and is nonzero. Write $X=(t-vy)(y-dt)$ near the limit $d=0$. The root at infinity of $J$ is simple since $J_y(1,0)=-6\xi^5 c/z$. Thus $W(1,0)\ne0$. Use $d$ as parameter, solving (1) for $\epsilon,s,c,v,L,W$. In the differential with $d$ fixed, evaluation of the first equation at infinity forces $\delta\epsilon=0$. The second forces $\delta s=0$. Evaluating at the finite root then fixes $c,v$ by transversality. Division fixes the remaining coefficients. Along the lift, evaluation at $(1,d)$ gives $\epsilon$ of order two and $s-\xi=-cd+O(d^2)$ using the limiting $c$. Hence $r_2=-d/\epsilon$ has a simple pole. After the cubic ramification the pole order of $p_0$ is four.
* For $X=y^2$ in the limit, $c=0$ and $W(1,0)=-C\xi^2/z\ne0$. Use $X=y^2+h t y+l t^2$ and parameter $\epsilon$. Modulo $y^2$ the linearizations read
$$
     (I/y^2)\,\delta X=W\,\delta\epsilon,\qquad
     -6\xi^5 t^5(t\delta s+y\delta c)/z=W\,\delta X .
$$
Here $I,W$ on the right or in a multiplier are their limiting forms. The first determines $l,h$ to first order, the second $s,c$, and division again fixes $L,W$. Both $l_\epsilon$ and $s_\epsilon$ are nonzero. Thus $r_2=l/\epsilon$ is a unit and $1/p_0$ has order one after the radical.

In these charts the limiting equations give the full lifts by the Jacobian criterion. The changes away from the boundary are invertible locally, allowing étale root choices. Each $\kappa$ is the limit of the ratio of the leading quadratic parts in (1). It also gives the limiting ratio $b_2/r_2$ in both special charts.

When $r,b$ are bounded at $s=\xi$, the leading entries are both nonzero. Otherwise the coefficient of $t^5 y$ forces $c=0$ and that of $t^4 y^2$ then forces $C\xi^2=0$. Set $y=1$, $b=\kappa(r+D_1 t+D_0)$ with this unique $\kappa$. The remaining six equations are the coefficients through degree five of
$$
       o+mr^2+nr+z\big((r+D_1t+D_0)^3-r^3\big)=0 .                  \tag{2}
$$
Below we check that the algebra has length 284 and is reduced. Its Jacobian with the leading equation restored is invertible, as the derivative of the leading equation in $b_2$ is nonzero. Thus each solution gives a single branch with $s-\xi$ a parameter, and again $1/p_0$ has order one after the radical.

## Diverging intercept

For $c\to\infty$ keep the binary coordinates $x,t$ and write $y=\rho(x-st)$ with $\rho=1/c$. Use $\rho(t-s'x)$ in the other slope chart. For a finite slope,
$$
 I=\rho^2 I_*,\quad I_*(0)=-\frac{x(k^2x+3zBt)(x-st)^2}{3z^2},\qquad
 J=G+O(\rho^2),\qquad G=-\frac{x^6+t^6}{z} .
$$
Boundedness now refers to coefficients in $x,t$. Leading entries in the former chart are obtained by evaluation at $(s,1)$.

**Unbounded case.** Apply (1). The reduced $X$ is a quadratic factor of $G$ and is prime to $W=G/X$ there. Write $X=(x-\alpha t)(x-\beta t)$ at the limit with $\alpha\ne\beta$. One has $\operatorname{ord}\epsilon=2\operatorname{ord}\rho$. Indeed $L$ has order at least the minimum of these two orders by the first equation. Smaller order of $\epsilon$ would imply $X\mid W$ on reduction after division by $\epsilon$, impossible. Larger order would require $X\mid I_*(0)$, also impossible for general $z,a$ since $\alpha,\beta$ are distinct roots of $x^6+1$ and neither equals $-3zB/k^2$.

Put $\epsilon=\rho^2\lambda,\ L=\rho^2 H$. The limiting equations are $XW=G$ and $3XH=I_*(0)+\lambda W$. The exact equations follow by substitution into (1) and division of the first equation by $\rho^2$. Equality of the two ratios determining $\lambda$ at $\alpha,\beta$ gives
$$
 \alpha^2(\alpha+R)(\alpha-s)^2+\beta^2(\beta+R)(\beta-s)^2=0,
           \qquad R=\frac{3zB}{k^2}=\frac{6az(w+2k)}{D}.               \tag{3}
$$
Here $D=w-4ak^2$, and $R$ denotes a scalar in this calculation. Indeed $W(\alpha,1)=-6\alpha^5/(z(\alpha-\beta))$ and $\alpha^6=-1$. For a projective slope homogenize (3) in $s$. There are two simple solutions for each pair, both finite and nonspecial generically. In fact $R$ is a nonconstant function of the base and (3) fixes a squared cross ratio. The values $s=\alpha,\beta$ are excluded and $\lambda\ne0$.

The lifted system is étale over $\rho,z,a$. At $\rho=0$ coprimality fixes the monic $X$ and $W$ from $XW=G$. Evaluation at the two roots fixes the slope and $\lambda$ by simplicity of (3), and division recovers $H$. To see that the slope actually varies with $\rho$, note $J_\rho=0$ at zero. The first variation of the compatibility equation with slope held fixed is proportional by a nonzero factor to
$$
   \alpha(2A\alpha+3z)(\alpha-s)^3+
   \beta(2A\beta+3z)(\beta-s)^3 .
$$
This follows from the terms $2kAxy+3zky t$ in $-3z^2 I/y^2$. At fixed general $R$ the ratio $A/z=k^2Rw/(6z^2(w+2k))$ varies, and the two coefficients cannot both vanish since $\alpha\ne\beta$. Thus the 30 branches are present on the slope-dominating locus. Since $X(s,1)$ is a unit, $r_2$ has pole order two and the mark has the stated pole order on each sheet.

**Bounded case.** A nonspecial slope gives no elliptic pole. At $s=\xi$ use the following order-two test. At $\rho=0$ we have a decomposition
$$
                 P^3+zU^3=b_*(x^6+t^6),\qquad b_*\ne0,
$$
with $b=P h$, $r-g=U h$ there, $b_*h^3=1$. The three factors $P-iU$ for $i^3=-z$ are coprime quadratics. They partition the six roots into three pairs. For each ordered partition the three monic quadratics must be linearly dependent. Conversely in that case the two coefficients $P,U$ are fixed up to common scale by the three proportionalities, since every two of the monic quadratics are independent. The replay checks 24 ordered partitions passing this test out of 90. It enumerates all common scales by a norm.

The differential in the six quadratic coefficients has image $P^2 S_2+U^2 S_2$ of dimension six in binary sextics, where $S_2$ denotes the binary quadratics. The first change in the depressed equation is at order two in $\rho$. Consequently
$$
          (x-\xi t)^2\big(Cx^2t^2+h(k^2x^2/(3z)+Bxt)U\big)
                         \in P^2 S_2+U^2 S_2                           \tag{4}
$$
is necessary. Indeed the changes in the two quadratics have order at least twice that of $\rho$ by injectivity of the differential. The displayed term follows from $n+mg$ and $o+ng+2zg^3$, so the test also applies for $s$ merely tending to $\xi$. Below, (4) fails for every decomposition at the test values. This proves failure generically, as the partitions use fixed roots and can be checked after finite étale extension near the samples. For the partitions rejected by independence, nonzero minors at reduction already give independence in characteristic zero.

## The finite checks and specialization

Use $z=8$ and each of $a=0,-1/4$. At both primes 1009 and 1021 all six slopes lie in the prime field. Use representatives for the two rational orbits given by $\xi^4-\xi^2+1=0$ and $\xi^2+1=0$, respectively $160,469$ at 1009 and $171,374$ at 1021. The following checks are made.

1. The degree-12 cusp polynomial is separable with invertible denominator. In its algebra $t$ and every $x-\xi t$ are units separating the twelve points, checked by their first twelve powers starting at exponent zero. Also $C\ne0$, no $\xi+R$ vanishes and (3) has two simple projective roots away from the special slopes for every pair.
2. For every partition above, either the quadratics are independent or (4) fails. In the latter case take the determinant after the six image columns. For the last column in (4) write this determinant as $d_0+h d_1$. Test $b_* d_0^3+d_1^3\ne0$. The choice of sample matters. At $z=1,a=0$ modulo 1009 and $\xi=160$, three ordered partitions have zero norm in this test.
3. For (2) the replay computes a Gröbner basis in degree reverse lexicographic order, in the variables $r_2,r_1,r_0,D_1,D_0,c$. In all eight computations the quotient dimension is 284 and adjoining the Jacobian determinant gives the unit ideal.

Here is the upper bound argument for (2). Specialize the characteristic-zero parameters to the indicated residue point keeping $s=\xi$. One can use a valuation on the field of parameters reducing $z$ to 8, $a$ to the chosen value and $\xi$ to its indicated root, with the parameters otherwise independent. For example use Gauss valuation after replacing $z$ by $8+pZ'$ and $a$ by $a_*+pA'$. It also suffices to vary $z$ alone on each of the two divisors $a=a_*$. Extend the valuation to algebraic solutions.

There is no escape with $c$ unbounded by (3), (4) and checks 1–2. For $c$ bounded and a quadratic unbounded, the reduction of (1) is either the mixed or the double chart, since a finite pair has been ruled out at this slope. In the mixed chart the evaluation at the moving root gives $s-\xi$ equal to $d$ times a unit. In the double chart it is $\epsilon$ times a unit. These divisibilities hold over the local parameter base as well, since at $d=0$ or $\epsilon=0$ respectively the section has $s=\xi$ identically, and the linear coefficients are units. They are incompatible with $s=\xi$ and unbounded quadratics. Thus every solution of (2) reduces to a finite one in check 3. By its unit Jacobian, over a henselian extension each reduced geometric point has just one lift, and every point lifts. This proves the asserted length and simplicity in characteristic zero. The argument uses only one representative in each orbit, by conjugation. The other open conditions also hold at the generic points of both $a$ divisors. This finishes the degree calculation.

## Localizing the marked pairing

Return to a smooth projective model $Y$ of a component over the complex variables $s,z,a$ with the [line correspondence](cyclic-prym-wave-lines.md#the-product-and-the-converse), adjoining precisely
$$
    j+1/j=z,\qquad \theta^6=a^4(1+4a)^5D^3,\quad Z^3=z,\quad m_0^3=1+s^6.
$$
Use $N_9$ giving the [prescribed scalar](cyclic-prym-wave-targets.md#locating-the-prescribed-scalar), and $H=\Omega_{N_9}$. We analyze
$$
              \int_Y H\wedge\bar\eta_e\wedge\bar\beta,\qquad
                  \eta_e=dp_0/p_1^2,\quad \beta\in H^{2,0}(Y).        \tag{5}
$$
A nonzero value suffices for the protected certificate by the wedge criterion. We prove that if (5) can be nonzero, a two-form coming from the full protected pair must restrict nontrivially either to a finite secant component or to a component lying over a point $(z_0,a_*)$, $a_*=0,-1/4$. The latter points may include $z_0=\infty$. Take resolutions throughout, including the map to the product of the two parameter lines.

### Divisors over the parameter surface

Use the [principal part observation](cyclic-prym-wave-secants.md#a-way-to-use-the-special-fiber) at the fixed point of ratio $\kappa/Z$, and call a divisor relevant if $\operatorname{ord}H$ is less than its multiplicity in the fiber. Write $q_*=(a+1/k^2)/z^2$. The [factorization of the volume](cyclic-prym-wave-critical.md#the-weighted-lines-and-the-pole-of-the-proposed-correction) gives, up to a constant,
$$
 H=g_*(a)\,\frac{ds}{m_0}\wedge
 \frac{dq_*}{q_*^{5/6}\sqrt{1-4k^2 q_*}}\wedge\eta_e,\qquad
              g_*^6=\frac{(a+1/k^2)^5}{a^4(1+4a)^5}.                \tag{6}
$$
One can check orders on a further finite cover adjoining the roots. The two differentials before $\eta_e$ are holomorphic on their respective complete curves. At ramification index $h$ of a divisor, the top order increases from $v$ to $hv+h-1$ and the multiplicity from $m$ to $hm$, preserving $v<m$. Therefore where $g_*$ has no pole, relevance requires it to be a unit and $s,q_*$ to remain algebraically independent on the divisor. Indeed $\eta_e$ alone supplies order $m-1$ and the other two differentials must still give a nonzero wedge tangentially.

In this case $a$ cannot tend to $-1/k^2$ or infinity because $g_*$ vanishes there. Also $z$ is finite nonzero and $D$ is a unit by the varying $q_*$. If the image in $(z,a)$ is a curve, its field cannot account for this independent slope, as follows.

* For $c$ finite a pole of the mark forces $r_2$ unbounded. The limit in (1) gives a common quadratic of $I,J$ on the line. Over the indicated parameter field the common **affine** zeros are always finite. For $k+Bx$ prime to $m$, substitute $t=-m^2/(3z(k+Bx))$ into $J=0$. If $B\ne0$ it has a pole from $t^6$ at the denominator root. If $B=0$ the term of degree twelve survives. If the two linear polynomials are proportional, $I=0$ is the union of a vertical line and a line of nonzero intercept ($A\ne0$). On the latter $J$ is nonzero by the leading sextic or the degree-five term, and it is nonzero on the former by $t^6$. Nor can a common zero have both gradients zero. A singular point of $I$ requires $k+Bx=m=t=0$, where a common zero has $x^6=-1$ and nonzero $J_x$. Thus even a common double root on a line gives just a tangent direction. Every possible slope is algebraic over the curve field.
* For $c$ divergent, the argument for (3) still works for the independent slope. At most one root of $x^6+1$ is $-R$. Consequently $X$ cannot divide $I_*(0)$ and (3) is a nonzero polynomial in $s$, again impossible.

Thus these relevant components must dominate the surface, and are in the first two rows of the table.

At a pole of $g_*$ over general $z$, use the local charts at $a=0,-1/4$ just checked. Every limit with $e$ at the chosen point lies in a chart smooth over local base coordinates after the radical adjunctions. Indeed at a nonspecial slope a finite secant uses (1), with its transverse cusps, or else the chart (3) applies. This includes its projective roots using $s'$ when necessary. At a special slope the last three rows give smooth charts, since $s-\xi$ is a local parameter before adjoining $m_0$. In them one replaces this parameter by $m_0$, and independently uses the normal parameter of the $\theta$ cover in place of $a-a_*$. The other radicals are étale after trivializing at poles of $s$ by $m_0/s^2$. The locus $a=a_*$ with $e$ the specified point has codimension two in each chart. Any divisor above this locus has zero restriction of every global holomorphic two-form. Indeed these forms extend on the smooth charts by birational invariance, and restriction there factors through a locus of dimension at most one. Equivalently take a common resolution over the charts. This leaves only individual points of the two parameter divisors besides the two dominant rows.

### The dimension bound on (3)

For (5) choose $\beta$ by the [ample inverse argument](cyclic-prym-mark-fiber.md#a-whole-copy-of-the-pair-at-every-value). In detail, pull back the compact correspondence on the product along the graph of the mark, identifying the two elliptic curves by an isomorphism, then use inverse hard Lefschetz for an ample class on $Y$. This gives a rational cohomological map $V\to H^2(Y)$ lowering both indices by one. On the 26 protected $(3,1)$ directions of the negative sign it gives, up to common scale,
$$
                \beta_N=L^{-1}[\Omega_N\wedge\bar\eta_e].
$$
Here $L$ is cup with the ample class. If (5) is possible, $\beta_{N_9}$ is nonzero and works by positivity of the ample pairing. Moreover on any resolved component on which it restricts nontrivially the 26 restrictions must be independent. Indeed the restriction map composed with the above construction then has zero kernel on $V$ by [simplicity for finite cohomological constructions](cyclic-prym-middle.md). We show that this cannot happen on (3).

Use the simultaneous cube rotation $Z\mapsto\omega Z,\ b\mapsto\omega b$ fixing the chosen point at infinity. The two other rotations act by $m_0\mapsto\omega m_0$ and $\theta\mapsto\zeta\theta$, where $\omega,\zeta$ have orders three and six. Include also $j\mapsto1/j$. The corresponding characters of $\beta_N$ are
$$
                           \omega^{-1},\quad\omega^{-1},\quad
                           \zeta^{-1},\quad1.                         \tag{7}
$$
In fact $\Omega_N$ has multipliers $\omega,1,\zeta^{-1},1$ by the line formula, and $\eta_e$ has multipliers $\omega^{-1},\omega,1,1$. Choose an equivariant resolution and an ample class averaged over the stabilizer. If these operations permute components, first take the character on the stabilizer of the chosen component and extend the forms to its translates by (7), with zero elsewhere. This gives the required character on the disjoint union. For the dimension bound this procedure only uses equivariance of the displayed classes, so it does not require identifying separate incidence cycles.

Fix $\{\alpha,\beta\}$ in (3), using $\beta$ here only for the second root. Write
$$
 \begin{aligned}
 F&=-\alpha^3(\alpha-s)^2-\beta^3(\beta-s)^2,\qquad
 G=\alpha^2(\alpha-s)^2+\beta^2(\beta-s)^2,\\
 T&=6z(w+2k),\qquad P=4k^2 F+TG,\qquad Q=P+4wF .
 \end{aligned}
$$
Since $R=F/G$, the surface before the radicals is rational in $s,z$, with $a=wF/P$ and $D=wTG/P$. The unique lift in the intercept chart shows there are no further choices at its generic point for the specified $\kappa/Z$. Thus on the full radical algebra a form of character (7) has the shape
$$
      H_0(z,s)\frac{dz\wedge ds}{v},\qquad
      v=Zm_0\theta P^2/w,\qquad
      v^6=z^2(1+s^6)^2 w F^4 Q^5 T^3G^3 .                            \tag{8}
$$
Indeed multiplying the form by $v$ gives invariance under the entire radical group, also for a split algebra. In particular $H_0$ is rational over $\mathbb C(z,s)$.

For a holomorphic form $H_0$ has to be polynomial. A pole on an affine divisor would persist since pulling back the base volume gives order $h-1$ at a ramification index $h$ and $v$ has nonnegative order. The right side for $v^6$ has degrees at most 28 in $z$ and 36 in $s$. At a generic infinity divisor of one variable let $d$ be this degree and $e_0$ the degree there of $H_0$ in the variable. Holomorphy requires
$$
                h(d/6-e_0-2)+h-1\ge0,\qquad e_0<d/6-1 .
$$
One may always test divisorial orders on smooth models dominating the two parameter lines. This gives degrees at most 3 and 4 respectively. Hence at most **20** independent forms of (7) occur even on the full radical algebra of (8). This contradicts the required 26 if the chosen restriction is nonzero. Together with the principal part observation this proves the localization claim.

## Verification and use

~~~sh
d=research/cyclic-triple-residual
for t in wave_lines wave_targets wave_secants wave_fiber; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with python-flint 0.9, SymPy, NumPy and PyYAML, and Singular 4.4 on `PATH`. Expect eight rows of length 284 and singular length zero. The arguments about models, specialization and cohomology require review.

The [finite secant chart](cyclic-prym-wave-secants.md#the-relative-two-form-on-the-secant-surface) provides a surface on which to seek a constant period of a compact variation. One can use an affine open of that surface with the displayed étale lift, integrate on a compact cycle in the open and test constancy to all orders, or test the derivatives modulo exact forms. A vanishing initial collection of derivatives alone would need a bound or a recurrence. This construction would give a sufficient test without having to separate the remaining point contributions.

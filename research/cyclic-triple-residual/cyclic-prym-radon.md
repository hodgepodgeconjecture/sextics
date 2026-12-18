# A fixed elliptic curve and inversion at a moving tangency

**Construction for review, in characteristic zero.** The [surface test](cyclic-prym-flag.md) suggests matching the critical values of two maps. Here is a kernel doing more. It recovers both sheets of the original sextic by a pair of maps to a fixed elliptic curve. It has a second description on each line in the parameter plane. Locally at ordinary tangencies one can recover the **whole vanishing period** of the protected surface form, with an explicit analytic weight built from the spatial sextic.

The maps are algebraic. The local weight is given by a period and we have no algebraicity assertion for it. The construction has yet to give a supported class, a solution of the [wave equation](cyclic-prym-wave.md#the-moving-term) or a protected certificate. The use of elliptic quotients is related to the [finite convolution](cyclic-prym-parabolic.md#two-explicit-elliptic-quotients). The calculations and [replay](cyclic_prym_radon.py) were prepared with OpenAI Codex assistance.

## One form on two families of curves

As in the [flag calculation](cyclic-prym-flag.md#the-flag-and-the-surfaces), put
$$
 c=vxb,\quad k=5/7,\quad r=k(b+c),\quad
 e=v^6+x^6+b^6+k(xb+vb^3).
$$
In slope and intercept coordinates $m,z$ put
$$
 \begin{gathered}
 L=r-m,\quad P=e-mc,\qquad Q=P-L^2/4,\quad
 M=P-z,\quad N=Q-z,\quad H=\Theta(m)-z ,\\
 K=L M^{-5/6}N^{-2/3},\qquad Y^6=MN^2H,\qquad
 \Xi=\frac{L Y}{MNH}\,dm\wedge dz
       =K H^{-5/6}\,dm\wedge dz.                                      \tag{1}
 \end{gathered}
$$
All fractional powers in an equality are chosen compatibly. Work on ordinary opens where denominators and discriminants do not vanish. Allow finite extensions. Use the smooth projective models for curves. On the physical graph
$$
                  m=-kt,\qquad \Theta=-t^2-t^{-2},
$$
the [triangle equation](cyclic-prym-triangle.md#shape-variables) is $T^6+LT^3+P-\Theta=0$. Independently, for the lines $\Theta=V-mU$, the relevant surface equations are $U=c+T^3,\ V=e+rT^3+T^6$.

The kernel is harmonic for the quadratic operator in the [potential calculation](cyclic-prym-potential.md#keeping-the-adjoints). In $L,M$ this reads
$$
         K_{LL}+\tfrac L2 K_{LM}+\tfrac16 K_M=0 .
$$
It also satisfies $2\,du/(u^{1/2}(1-u)^{2/3})=K\,dz$ at fixed $m$ with $u=L^2/(4M)$. For the **twisted** form (1) use a fixed elliptic curve
$$
                  W^6=\xi^4(1-\xi)^5,\qquad \eta=d\xi/W .
$$
Indeed the ramification indices are $3,6,2$ at $0,1,\infty$ and $\eta$ is regular and nonvanishing. For $d=h^3$, put
$$
 J=M+dL+d^2,\qquad B=2M+dL,\qquad
 \xi=-4d^2N/B^2,\qquad 1-\xi=4JM/B^2,\qquad
 W=\frac{8h^4MNJ}{Y_0 B^3},\qquad Y_0^6=MN^2J .                         \tag{2}
$$

### Fix the slope

Over $m$ take the two roots $d_i$ of $d^2+Ld+P-\Theta=0$. Then $J=H$ and take $Y_0=Y$. We have maps from the curve in $z,Y$ to the fixed curve, one for each choice of $h_i^3=d_i$. With $\eta_i$ the two pullbacks,
$$
        \boxed{\quad \Xi=2\,dm\wedge\sum_{i=1,2}
                         \frac{\eta_i}{h_i^2(2d_i+L)} .\quad}           \tag{3}
$$
In fact at fixed $m$ differentiation of $\xi$ in $z$ gives $4d^2(L^2+dL-2M)/B^3$. The sum of $(L^2+d_iL-2M)/(2d_i+L)$ is $L$. The two holomorphic differentials on this fiber are independent by their distinct linear numerators in $M$. They span the character of $Y$ in $H^1$. The branch exponents are $1,2,1,2$ modulo six with sum six. The genus is four by ramification. The character has dimension two by the Euler characteristic on the four-punctured sphere with nontrivial inertia at each puncture. In particular the two independent pullbacks are flat there in families after labeling. The factors in (3) are three times the simple-pole residue coefficients of $dt\wedge dT/F$ with $dt$ stripped off. Differentiation in $e$ gives the double-pole coefficients up to sign.

### Fix an intercept along a line

Now take $\Theta=V-mU$, and set
$$
 \tau=z+mU,\qquad d=U-c,\qquad E=e+rd+d^2,\qquad
 J=E-\tau,\qquad H=V-\tau,\qquad \lambda^6=H/J .
$$
Use $Y_0=Y/\lambda$ in (2). This time $d$ is fixed and $M=e-\tau+md$. Differentiating $\xi$ with respect to $m$ at fixed $\tau$ gives $-4d^2JL/B^3$. It follows that
$$
        \boxed{\quad
        \Xi=-2 h^{-2}\eta\wedge \frac{\lambda\,d\tau}{H}
             =-12 h^{-2}\eta\wedge\frac{d\lambda}{\lambda^6-1} .\quad}   \tag{4}
$$
Here all differentials are on the two-dimensional fiber in $m,z$. In particular this is an **algebraic separation** into an elliptic differential and a rational logarithmic differential. The coefficient $h^{-2}$ is the factor $T^{-2}$ of the physical surface. The change in (4) degenerates at $V=E$, exactly its equation. Equation (3) works also for the physical graph. Equation (4) uses linearity of the graph.

## Inverting a shrinking line integral

Use complex analytic germs. Write
$$
 U=c+T^3,\quad V=e+rT^3+T^6,\quad
 \chi=x^3\,dv\wedge dx\wedge db\wedge dT,\qquad \beta=\chi/(dU\wedge dV).
$$
Thus $\beta$ is the holomorphic form (5) of the flag calculation up to scale. Use a critical graph $V=f(U)$ with $f''\ne0$ at an ordinary point and $x\ne0$. Let $F(U,V)$ be a local vanishing period of $\beta$, on a branch with nonzero leading coefficient. In the two cases below it has the form
$$
 F(U,f(U)+s)=s^\nu\sum_{n\ge0}a_n(U)s^n.
$$
Let $f'(U_*)=m$ and $g(m)=f(U_*)-mU_*$. Then $g'=-U_*$ and $g''=-1/f''(U_*)$. Use the shrinking paths between the two solutions of the indicated equations and compatible orientations, with a common nonzero constant allowed for choices of cycles. Define
$$
 J_1(m,z)=\int_{f(u)-mu=z} F(u,z+mu)\,du .
$$
The subscript specifies **endpoints**. Then
$$
       \boxed{\quad \int_{g(m)+mU=V}
            (\partial_z J_1)(m,V-mU)\,dm=\pm 2\pi i\,F(U,V).\quad}       \tag{5}
$$

Here is a local proof fixing the contours. First omit $\partial_z$. Choose square-root Morse coordinates
$$
 X^2=f(u)-mu-g(m),\qquad Y_1^2=g(m)+mU-f(U).
$$
Each square on the right has a double zero with unit quadratic coefficient in the respective variable. Use the disk $X^2+Y_1^2\le s$ for $s=V-f(U)$ small positive on a chosen ray, with the coordinates made real on the disk by the choices of paths. Put
$$
 R=u-U,\qquad S=m-\frac{f(u)-f(U)}{u-U}.
$$
We have $du\wedge dm=dR\wedge dS$ and $RS=-X^2-Y_1^2$. Thus $R$ is $X+iY_1$ or $X-iY_1$ times a holomorphic unit, by factorization at the origin. Each sufficiently small circle winds once in $R$ up to sign. Since $dR\wedge dS=(dR/R)\wedge d(RS)$, integrate first along such a circle. Its integrand against $dR/R$ is $F(U+R,f(U+R)+s+RS)$ with $RS$ fixed. Cauchy's formula gives the value at $R=0$ times $\pm 2\pi i$. Radial integration now gives $\pm 2\pi i\int_0^s F(U,f(U)+w)\,dw$. Differentiating in $V$ proves (5), since $J_1$ vanishes at the moving endpoints. All integrals here converge for the exponents below. The identities continue as germs.

## The weight determined by the physical critical point

The function cutting out the line section is
$$
 \ell_m=V-mU=P+LT^3+T^6=Q+(T^3+L/2)^2 .
$$
Take a Morse critical point of $P$ or $Q$ in $v,x,b$ with critical value $g(m)$. Require $L\ne0,\ x\ne0,\ g''\ne0$. Also take $m\ne0$ for the position $t=-m/k$. In case $p$ require $dc\ne0$. Use the following table. The label refers to the two [critical branches](cyclic-prym-flag.md#choosing-a-replacement-from-the-physical-geometry).
$$
\begin{array}{c|c|c|c|c|c|c}
 & T^3 & \nu & \alpha=\nu+1/2 & \mu & l & a=1-l/6\\ \hline
 p &0&1/3&5/6&5/6&2&2/3\\
 q &-L/2&1/2&1&2/3&1&5/6
\end{array}
$$

Indeed along the critical section $U=-g'$ and $V=g+mU$. In case $q$ the Hessian of $\ell_m$ is nonsingular. Its inverse on $dU,dU$ gives $-g''$ by differentiating the critical equations. Thus its restriction at fixed $U$ is nonsingular. In case $p$ the same argument works on $T=0$ in the spatial variables. At fixed $U$ use $c=U-T^3$, and apply the Morse lemma with parameter $T^3$ in the two other variables. The linear coefficient in $T^3$ of the remaining function is $L$ at the critical point. A unit change of $T$ commuting with cubic rotation gives two squares and a cube. The exponents $\nu$ follow by integrating the nonvanishing form over vanishing cycles in these coordinates. In case $p$ take the difference of two cubic lifts, with the other variables on the shrinking real disk. The coefficient against $dT$ depends on $T^3$ by the rotation character. Odd powers of square coordinates integrate to zero in both cases. The leading beta integrals are nonzero.

The first integral in (5) is the vanishing period of $\chi/d\ell_m$ obtained by sweeping these cycles. Write $h_0=z-g(m)$. Then
$$
 J_1=h_0^\alpha\sum_{n\ge0} j_n(m)h_0^n,\qquad j_0\ne0 .
$$
This follows also by using the first square coordinate of (5). For $s'=z'-g(m)$ define an amplitude $A=\sum A_n(m)(s')^n$ by
$$
 A_0=\frac{\alpha j_0}{\mathrm B(a,1/6)},\qquad
 \frac{A_n}{A_0}=\frac{(\alpha+1)_n}{(a)_n}\frac{j_n}{j_0},              \tag{6}
$$
using rising factorials. The multiplier has polynomial growth and the series converges locally. Since $a+1/6=\alpha$, direct beta integration gives
$$
 (\partial_z J_1)(m,z)=
       \int_0^{h_0}\! A(m,s') (s')^{-l/6}(h_0-s')^{-5/6}\,ds'.          \tag{7}
$$
The factors are exactly those of the [shifted surface](cyclic-prym-flag.md#translating-the-four-lifts) in the coordinate $4(z'+t^2+t^{-2})$, with a root of multiplicity $l$ at $4(g+t^2+t^{-2})$. Other noncolliding factors are units. The two integrations in (5),(7) give the local period up to a nonzero constant. Indeed in the cyclic cover use the difference of two lifts related by the square of a primitive deck rotation. It fixes both endpoints on normalization for $l=1,2$ and acts nontrivially on the form. This cycle shrinks at the endpoints in $m$. Equivalently the two paths define the local integral without a global compactification. For $l=2$ one must allow a repeated branch, beyond the distinct-root construction.

## An algebraic integrand for the analytic amplitude

The weight in (7) before the last factor is, up to a nonzero constant,
$$
  (h_0)^{-l/6} A(m,h_0)\ \sim\
  \partial_z\int x^3 K\,dv\wedge dx\wedge db .                          \tag{8}
$$
Here $\sim$ means proportional **as germs**. Use the shrinking spatial thimble of $P$ or $Q$, ending on that polynomial equal to $z$. The corresponding exponent of $K$ is $-\mu$, which is integrable. The other factor is a unit. Differentiate the resulting period.

To prove (8), first convolve $J_1(m,z')$ from $g$ to $z$ with $(z-z')^{-1/6}$ and differentiate twice in $z$. This gives the left side of (8) up to a constant by (6), since $\alpha-1/6=a$. Now do the same convolution before the spatial integration. In local coordinates one uses a shrinking ball for the spatial quadratic and the remaining interval for $T$. Indeed the change to $T(T^3+L)^{1/3}$ in case $p$, or $T^3+L/2$ in case $q$, separates $\ell_m$. The vanishing classes agree up to nonzero scale in the chosen character. This follows from the one-dimensional vanishing space for four squares and the two cubic characters for three squares and a cube, or directly from the suspended spheres. In the latter case the rotation cyclically permutes the three sheets and their differences have one dimension per nontrivial character.

At fixed spatial coordinates let $w$ denote the intercept minus $P$ or $Q$ respectively. The normalized $T$ residue density, omitting a constant, is
$$
 L^{-i/3} w^{r_0-1}
 \sum_{j\ge0}\frac{(-1)^{ij}(i/3)_{2j}}{j!(r_0)_j}
                \left(\frac w{L^2}\right)^j ,
 \qquad (i,r_0)=(1,1/3),\ (2,1/2)
$$
in the two cases. For $p$ invert $w=LT^3+T^6$ at zero by Lagrange inversion, which gives the ratio $(-1)^j(j+1/3)_j/j!$ for the derivative coefficients after scaling out $L$. For $q$ take the difference of the inverse cube roots in the sense of the two branches $T=(-L/2\pm\sqrt w)^{1/3}$, and differentiate. The binomial series and $(2j)!=4^j j!(1/2)_j$ give the stated ratios.

Convolve this density with the same power $-1/6$ and differentiate **once**. The coefficient ratios acquire the multiplier $(r_0)_j/(1-\mu)_j$ since $r_0-1/6=1-\mu$. Duplication of the rising factorial now gives exactly $K$ up to constant. In case $p$ the remaining binomial is $(1+4w/L^2)^{-2/3}$, and in case $q$ it is $(1-4w/L^2)^{-5/6}$. The first differentiation has no spatial boundary term since $1-\mu>0$. Fubini and the differentiation can also be checked termwise after scaling the shrinking ball to a unit ball. The one remaining outer differentiation proves (8). Thus (5)–(8) make a local inverse with the very kernel of (1).

## Checks at actual tangencies

There is a rational section for $q$ on the coefficient line, at
$$
     (v,x,b)=(1,1,-1),\quad m=-6-2k,\quad
     L=6,\quad g=-12-4k,\quad U=-4,\quad V=12+4k .
$$
The spatial Hessian determinant is $2D_0$ and $g''=-2D_1/D_0$, where
$$
 D_0=k^4+54k^3-1935k^2-2808k+11664,\qquad
 D_1=k^3+39k^2-2088k+3888 .
$$
Both are nonzero at $5/7$. These values concern the dual line section. One need not have $g=\Theta(m)$.

As a size test for the amplitude, the replay computes the first three corrections of $A/A_0$ and its inverse sixth power at this section and at two modular $p$ points for $k=5/7$.

| Prime | Branch and $(v,x,b,m)$ | $A/A_0$ after the constant | $(A/A_0)^{-6}$ after the constant |
|---|---|---|---|
| 43 | $p,\ (1,5,21,9)$ | 30, 30, 6 | 35, 15, 19 |
| 109 | $p,\ (2,2,1,73)$ | 14, 101, 86 | 25, 22, 38 |
| 43 | $q$, section | 27, 11, 12 | 10, 21, 32 |
| 109 | $q$, section | 82, 12, 44 | 53, 86, 11 |

Here is the algorithm. Take $Z=P$ or $Q$ and write $Z_j$ for its homogeneous Taylor terms at the critical point. In the Laplace integral at parameter $\epsilon^{-2}$, scale the three spatial displacements by $\epsilon$. Use centered Gaussian moments with covariance the inverse Hessian. With $x,L$ evaluated at those displaced coordinates and $x_*,L_*$ their central values, take the coefficient of $\epsilon^{2n}$ in the expectation of
$$
 \left(\frac{x}{x_*}\right)^3
 \left(\frac{L}{L_*}\right)^{-i/3}
 \exp\left(-\sum_{j=3}^6\epsilon^{j-2}Z_j\right)
 \sum_{j\ge0}\frac{(-1)^{ij}(i/3)_{2j}\epsilon^{2j}}{j!L^{2j}} .
$$
It is $(\alpha+1)_n j_n/j_0$. Indeed integrating the preceding $T$ density against the exponential gives the displayed sum by the gamma integral. Integrating the expansion of $J_1$ against the same exponential gives the other expression. This local asymptotic comparison is valid after choosing the positive quadratic contour in Morse coordinates. Equivalently expand on the tangent plane with positive quadratic part, truncating to a small ball. The homotopy from the Morse contour has exponentially small outer boundary since the two agree to first order. Taylor expansion after scaling is justified to any fixed order by restricting to scaled radius $\epsilon^{-1/10}$ and using Gaussian decay outside. Division by $(a)_n$ gives (6).

The replay checks all required units, in particular both Hessians and $g''$ by implicit differentiation. Thus the $p$ samples lift locally with the displayed integer $m$ by simple-root lifting, and the coefficient ratios are reductions of characteristic-zero expressions. For the literal weight with just a cubic product and a scalar depending on $m$ the last column would stop at degree $3-l$. These examples require more freedom. They do not decide algebraicity, a sum of weights, or equivalence modulo the full adjoints.

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_radon.py"
~~~

Use Python 3.10 or later with SymPy and python-flint. The replay checks the two pullbacks, kernel, inverse-branch series through order six, critical section and table. The period and geometric arguments are for review. The next question is how to use (3) with the nonlinear physical graph, including moving poles and the full compact correction. A restriction of (4) to a tangent line alone would miss the variation of the graph.

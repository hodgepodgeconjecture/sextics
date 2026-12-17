# An elliptic leading period at slope zero

**Construction for review at the protected coefficient.** On the [threefold of weighted lines](cyclic-prym-wave-lines.md) the slope-zero fiber contains the 27 lines of a cubic surface varying over the two parameters. Along an explicit curve in this fiber the slope vanishes to order three. The cubic tangent cone gives a new elliptic curve. After a cubic base change, the first nonzero coefficient of the relative volume on this chart is a product of an elliptic differential with a differential on a finite cover of
$$
                              2u^3=1+c^6 .
$$
For two of the 26 targets this gives holomorphic differentials on the complete curve and a nonzero leading period. For the original moving elliptic mark the [determinant trace](cyclic-prym-curve-test.md#on-the-wave-equation) on this curve alone vanishes. The calculation gives local period data, with no assertion of algebraicity of a whole period or of a protected certificate. [Replay](cyclic_prym_wave_flex.py). Prepared with OpenAI Codex assistance.

## A cubic surface on the line chart

Work over the complex numbers. Write
$$
 k=5/7,\quad w=z^2-4,\quad D=w-4ak^2,\quad
 A=ak^2 w/D,\quad B=2ak^2(w+2k)/D,\quad C=k^2(1+a(w+4k))/D .
$$
The equation is
$$
 b^3=-zr^3+(kx+A)r^2+(k+Bx)t r+t^6+x^6+1+Cx^2t^2,\quad x=st+c.       \tag{1}
$$
Here $r,b$ are quadratics in $t$, with leading coefficients $R,Q$. Adjoin $Z^3=z$, $m_0^3=1+s^6$, $\theta^6=a^4(1+4a)^5D^3$ and $j+1/j=z$. Use the sheet $m_0=1$ at zero. The line mark is $(ZR/m_0,Q/m_0)$ on the Fermat cubic. Use open loci with all indicated denominators and discriminants nonzero unless discussing limits.

Set $s=0$, $c=-k/B$, $m=kc+A$, $J=Cc^2$, $f=1+c^6$. Seek $r,b$ even. With $T=t^2$, $U=Z(r-m/(3z))$, $\lambda=m/Z^2$, $l=\lambda^2/3$, $h=f+2\lambda^3/27$ the equation becomes
$$
                      U^3+b^3-lU=T^3+JT+h .                          \tag{2}
$$
These are lines on a smooth cubic surface for general $z,a$. Projection away from $b$ realizes it as a cyclic cubic cover branched over the plane cubic in $U,T$. On a projected line the cubic must be a cube, so the line is a flex tangent. Conversely each flex tangent gives three lifts. Smoothness and the ordinary nine flexes here can also be seen by plane cubic adjunction and the nine solutions of $3P\sim\mathcal O(1)$ in the group law. The line at infinity meets the branch cubic in three distinct points. A finite line with $T$ constant cannot give a cube since $l\ne0$. The parameters $J/\lambda^2,f/\lambda^3$ are independent by the exact Jacobian at $z=1,a=3$ in the replay.

Explicitly, with $p=ZR$,
$$
 \begin{aligned}
 U&=pT+Q^2d,\qquad b=QT-p^2d,\qquad p^3+Q^3=1,\\
 3pQd^2&=J+lp,\qquad
 3pQh=d\big((1-2p^3)J-lp(2-p^3)\big).
 \end{aligned}                                                       \tag{3}
$$
This follows from the cubic, quadratic, linear and constant terms in turn. The unmultiplied constant equation is $h=(1-2p^3)d^3-lQ^2d$. Thus $p=0$ or $Q=0$ would constrain $J/\lambda^2$. For general parameters the leading coordinate alone satisfies
$$
 (J+lp)\big((1-2p^3)J-lp(2-p^3)\big)^2=27p^3(1-p^3)h^2 .
$$
In units of $\lambda$ the universal incidence on the open is parametrized by $(p,Q)$ and $d/\lambda$, since (3) recovers the two parameters. This works after our base change as well for checking generic open conditions on **every** sheet, by dominance of the map to the two parameters.

The derivative of the right side of (1) in $r$ at the even solution is $d_r=r(2m-3zr)$. In the linearization at fixed $s,z,a$, the even columns from $r,b$ span through degree three in $T$ by coprimality of $d_r,b$. After division by $t$ the odd block has columns proportional to $d_r,b^2,Br$. They are independent since $r$ is linear in $T$ and prime to $b$. The even part of the intercept column does not affect this test. The discriminant in $r$ of the right side is proportional to
$$
 (T^3+JT+f)(T^3+JT+f+4\lambda^3/27).
$$
It has twelve simple roots in $t$ generically. At the zero of $b$ the value of $U$ is $d/Q$, generically different from $\pm\lambda/3,\pm2\lambda/3$. This gives the coprimalities just used, including that with the discriminant. At its simple roots the cubic covariant $H$ of the line calculation can vanish only at the double root, which would require $b=0$. Thus these solutions deform to the open line chart. The replay checks the 26 line residues in two such deformations using the central points modulo 17 and 19.

## The common root curve

Let $\mathcal D$ be the following curve, using the full radical algebra and normalizing. On each component the letter $u$ now denotes a root in the $T$ coordinate, unrelated to the first variable of the protected sextic. Put
$$
 \begin{gathered}
 2u^3=1+c^6,\qquad B=-k/c,\qquad C=-3u^2/c^2,\qquad
 w=2k(k+B)/(2C-B),\qquad a=Bw/(2k^2(w+2k+2B)),\\
 z^2=w+4,\qquad R^2=-3u/m,\quad Q^3=1-zR^3,\qquad
 r=R(T-u),\quad b=Q(T-u).                                             \tag{4}
 \end{gathered}
$$
The first polynomial in the discriminant is $(T-u)^2(T+2u)$. Equation (1) follows immediately. These are limits of the even family. For example, in (2) keep $p,Q$ fixed and vary $d/\lambda$ in the incidence. More intrinsically the even equations on the original base are four equations in four coefficients, with finite fibers at the general point of (4). Indeed the plane cubic in (2) has just one ordinary node there. It has no line component, since it has no other singular point and a line meets a conic in length two. Lines giving cubes away from the node are isolated flex tangents by the Hessian criterion in characteristic zero, and those through the node must be tangent there. Finiteness and the dimension bound for four equations force a component dominant over the two parameters through such a point.

At a general point of (4) the whole threefold has coordinates $R,z,a$. Write
$$
 X=6c^5-6u^3/c=3(c^6-1)/c,\qquad v=zR^3,\qquad H_0=u(2v-1)/v^2 .
$$
In the linearization with $z,a$ fixed, evaluating at $t=\pm\sqrt u$ forces $\delta s=\delta c=0$ since the $x$ derivative is $X$ there. The remaining kernel consists precisely of
$$
 \delta r=(T-u)\delta R,\qquad
 \delta b=\frac{R(2m-3zR(T-u))}{3Q^2}\delta R .
$$
This gives the coordinate assertion. Near the curve continue $u$ by $3u^2=-Cc^2$, with $c$ the actual intercept. Define
$$
                n=k+Bc,\qquad h_0=b_0+uQ,\qquad h_1=b_1
$$
using the constant and linear coefficients of $b$. Then $c,h_0,h_1$ also give coordinates near a general point. In the following calculation $O(i)$ denotes order at least $i$ in the ideal of the curve.

Indeed the evaluations at the two roots first give $s=O(2)$ and $1+c^6-2u^3=O(2)$. Division of the first variation by $T-u$ and comparison of its odd terms gives
$$
        r_1=-n/(2m)+O(2),\qquad h_1=zR^2n/(2mQ^2)+O(2).
$$
The even term at $T=u$ gives $r_0+uR=O(2)$. For the coordinates one may now use $c,n$ instead of $z,a$ to first order. Indeed
$$
 j_0=\tfrac12\det\frac{\partial(w,a)}{\partial(B,C)}
     =\frac{k(2C+k)}{(B-2C)^2(B-2C-k)^2},\qquad
                  dz\wedge da=\frac{j_0 X}{z c^3u}\, dc\wedge dn
$$
on the curve as ambient covectors, using $du=c^5dc/u^2$ there. Together with the kernel calculation this gives
$$
          dR\wedge dz\wedge da=
       \frac{3Q^4 j_0 X}{z^2 R^3 c^3u}\,dh_0\wedge dc\wedge dh_1 .   \tag{5}
$$

At both roots $r=-nt/(2m)+O(2)$. Hence $m r^2+nt r=-n^2u/(4m)+O(4)$ and $-zr^3=zn^3t^3/(8m^3)+O(4)$. All corrections using $s$ in these two terms are $O(4)$. Taking the odd part in (1) at the two roots now gives
$$
                    Xs=h_1(3h_0^2+H_0 h_1^2)+O(4).                 \tag{6}
$$
In fact the cubic correction to $u h_1^3$ is $-uQ^6 h_1^3/v^2$. The three distinct tangent lines in (6) include $h_1=0$ from the even surface.

## Leading volume and periods

Use the [target table](cyclic-prym-wave-targets.md#the-26-right-sides). For a direction $\dot q$ in the right side of (1) let $\dot s$ now use **fixed $R,z,a$**. By changing coordinates in the [line volume](cyclic-prym-wave-lines.md#the-seven-equations),
$$
                 \Omega_N=\frac{\dot s}{3 Q^2\theta}\,dR\wedge dz\wedge da .
$$
The identity holds first where both systems of coordinates work. Evaluation at the two roots computes $\dot s$ on (4) by taking minus the odd part of $\dot q$ divided by $tX$. The only contributing labels, in record order, are
$$
 (0,0,1,i,2-i,3)\quad (i=0,1,2),\qquad (0,2,1,0,0,3).
$$
For them $\dot s=zk c(1+2ak)L/(D X)$ with $L=1,c,c^2,u$ respectively. In particular (5) gives
$$
 \Omega_N|_{\mathcal D}=
    \frac{L Q^2}{v u}\frac{\mathcal A}{\theta}\,dh_0\wedge dc\wedge dh_1,
 \qquad \mathcal A=\frac{k(1+2ak)j_0}{Dc^2}.                           \tag{7}
$$
This is restriction as a section. The nonzero value proves nontriviality of the compact transfer on the components used here, by the [same argument](cyclic-prym-wave-lines.md#the-product-and-the-converse) as for the original seeds.

Use $s=\rho^3$, and in the blowup chart put $h_0=\rho d_0$, $h_1=\rho d_1$. The exceptional equation is $d_1(3d_0^2+H_0 d_1^2)=X$. Write
$$
 d_1=(X/H_0)^{1/3}x_1,\quad d_0=X^{1/3}H_0^{1/6} y_1/\sqrt3,\qquad
                       x_1(y_1^2+x_1^2)=1 .
$$
This is a smooth affine open of an elliptic curve with differential $\eta_1=dx_1/(x_1y_1)$. Its projective equation is a cyclic cubic branched at three points, so it has $j$-invariant zero. Take compatible roots on a finite cover of the open curve. On the exceptional fiber modulo $dc$ one has
$$
              d_0\,dd_1-d_1\,dd_0=\tfrac{\sqrt3}{2}X^{2/3}H_0^{-1/6}\eta_1 .
$$
Consequently $\Omega_N/(\rho\,d\rho)$ extends on this chart over the open, with initial relative two-form, up to a fixed nonzero constant and compatible roots,
$$
 \boxed{\qquad
     \eta_1\wedge\omega_L,\qquad
     \omega_L=
       L\,\frac{Q^2}{p^2}\frac{\mathcal A}{\theta}\,
          \frac{X^{2/3}}{(u(2v-1))^{1/6}}\,\frac{dc}{u}.
       \qquad}                                                       \tag{8}
$$
Here $p=ZR$ and $p^3=v$. The division by $\rho$ uses the Jacobian of the blowup. It is important for the order of the period.

### Extending the differential

The two entries $L=1,c$ give independent holomorphic differentials on the complete cover. To check orders put
$$
 L_0=42u^2-5c,\quad M_0=42u^2-5c^2,\quad N_0=M_0+9c,\quad P=v^2 .
$$
Direct simplification gives
$$
 \left(\frac{\mathcal A}{\theta}\right)^6
    =-\frac{7^{11}}{500000}\frac{c^2 M_0^3}{L_0^3N_0^5},\quad
 m=\frac{5(84cu^2-10c^3+5c-5)}{14M_0},\qquad
                      P=(w+4)(-3u/m)^3.
$$
The replay checks disjointness of the indicated finite supports by resultants on $2u^3=1+c^6$. In particular $P=1$ and $4P=1$ each have 66 simple finite points. The orders in the table refer to the coefficient of a regular parameter differential downstairs for $\omega_1$, allowing fractional orders before ramification.

| Place | Order |
|---|---:|
| $c=0$ | $-1/3$ |
| $u=0$ | $-1/6$ |
| $c^6=1$ | $2/3$ |
| $L_0=0$ | $-5/12$ |
| $M_0=0$ | $-1/2$ |
| $N_0=0$ | $-5/6$ |
| $w+4=0$ | $-1/3$ |
| $m=0$ | $1/4$ |
| $v=1$ | $2/3$ |
| $2v=1$ | $-1/6$ |
| $c=\infty$ | $1/4$ |

For instance at $u=0$, $dc/u$ has order one and $p^2$ has order one. At the three points over infinity the pole orders of $c,u,m,p$ are $1,2,1,1/2$. There $Q/p$ is a unit, $\mathcal A/\theta$ has order three and $dc/u$ is a unit. All unlisted places have order zero. For a coefficient of order $r$ the order upstairs is $e(r+1)-1$ at ramification index $e$. Thus $r>-1$ suffices. Multiplication by $c$ is allowed, while $c^2$ and $u$ give poles at infinity.

For each of the two holomorphic entries choose a compact one-cycle with nonzero period on the curve cover and one on the elliptic curve. These exist by positivity and can avoid the finitely many omitted points. The product maps to the smooth locus of the exceptional chart. Transport this compact cycle in the nearby fibers by smooth local lifting, possible since the chart is smooth over the $\rho$-disc along it. Integration of $\Omega_N/ds$ then gives a **nonzero leading term of order $s^{-1/3}$**, since $ds=3\rho^2d\rho$. This is a statement about a branch of an actual period. Neither finite monodromy of the whole solution nor a global wedge is proved. In particular the product appearing at the boundary cannot by itself carry the protected pair, by the [tensor obstruction](cyclic-prym-global.md).

## What happens in the original elliptic trace

Here use $e=(ZR/m_0,Q/m_0)$, separate from the elliptic curve in (8). At every point of the complete curve over $Q=0$ we have $v=1$. All occur in the finite chart with the displayed denominators nonzero, $X\ne0$ and the base radicals unramified. For $j$ this uses $w\ne0$, clear from (4) since $c=0,1$ are disjoint from $P=1$. The parameter $Q$ is uniformizing by the simple zero of $1-P$ and the map to $e$ is unramified there.

In fact the three coefficients of $b$ are local coordinates on the threefold at these points. To check the Jacobian fix $b=0$ to first order. As before $s=0$ and $1+c^6-2u^3=0$ to first order. In the odd block after division by $t(T-u)$ the coefficient of $T$ first forces $r_1=0$, then the constant forces $n=0$. In the even part $r_0+uR=0$ to first order. Substitution now gives $mR^2=-3u$ and $zR^3=1$. The simple-root test forces all variations to be zero. This calculation also shows that every boundary point in question has a smooth neighborhood on the line space.

The coordinates $R,z,a$ are constant modulo the cube of the ideal of the point in the $b$ chart because (1) uses $b^3$. Formula (7) gives the precise vanishing along $\mathcal D$ for the four entries. In that chart use $h_0,h_1,Q$ as coordinates. Along the curve $dc/dQ$ has order two by simplicity and $dc$ is a local frame downstairs. Thus $\Omega_N$ as a top section restricted to the curve has order **four** at each such point. All other entries vanish identically on the curve. On a smooth proper model retaining these charts, contraction with any regular normal determinant on the curve has trace zero to $e$. Indeed the trace is holomorphic, and evaluation at a point $Q=0$ gives zero since every branch there is unramified and the differential vanishes. The same argument applies on a resolution of the graph of the curve if it is unchanged at these points. A construction using the curve would have to provide further contributions, for instance through other branches meeting it or a different mark.

## Verification and next use

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_wave_flex.py"
~~~

Use Python 3.10 or later, python-flint, SymPy, NumPy and PyYAML. In addition to the symbolic tests and two open seeds, the replay solves the original seven equations through degree three on four transverse arcs at each of four points. The primes are 101 and 1009, with $Q$ respectively 70, 0 and 764, 0. Expect determinants 25, 56, 216, 499. The four directions interpolate a binary cubic. At $Q\ne0$ the replay also compares (5) with the implicit Jacobian. The characteristic-zero argument uses the symbolic identities and the local geometry. The period and compact trace arguments need mathematical review.

For a moving construction using the slope pencil, (8) gives initial values for two independent targets. One can test a proposed period or a decomposed volume against compact cycles here before working on the rest of the fiber. For the determinant method seek curves where the line mark has a preimage of $Q=0$ with a nonzero lower coefficient of $b$, or include the matching of principal parts when using several curves. The global construction in [equation (8) of the wave test](cyclic-prym-wave.md#the-moving-term) is open.

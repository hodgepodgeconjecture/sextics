# A full common fiber at infinity

**Result for review.** On the [fixed sextic](../../data/cyclic-triple-residual/instance.rec), use the [triple-root plane](cyclic-elliptic-triple.md) and suppose the elliptic source has smooth reduction at five. Write $D$ for the degree-four common divisor of the reduced $u,q$, let $x=u/q$ be the residual degree-two pencil and require $v$ to be a unit on $D$. If $D$ contains the full fiber over infinity, **there is no characteristic-zero lift**. This allows arbitrary coefficient ramification, either fiber of the pencil to be branched, and projections factoring through the pencil.

The key is a correction section $C$. At infinity the equation forces a particular nonzero coefficient in $C$. At zero this makes a local cubic have a prescribed nonzero value. Only one configuration allows the cubic to attain this value to the required order. Its next derivative contradicts the equation at infinity. See the [polynomial checks](cyclic_elliptic_triple_infinity.py).

## 1. Local coordinates and bounds on the correction

Write $K_0,I$ for the fibers over zero and infinity. Use $e=5$, $\nu(e)=1$, $\Psi=7F_* /(2e)$ and the integral rows
$$
               (u,v,K(u+eA),j(v+eC),q,j(q+eB)).
$$
Integrality of the corrections follows as in the [rank-three argument](cyclic-elliptic-drop.md#1-the-rank-three-equation). On reduction
$$
  3u^3q v^2+(3u^2q^3+2u q^4)v+u^4q^2=2(u^5A+q^5B+v^5C).             \tag{1}
$$
Hence $C=0$ on reduction by vanishing on $4D$. Removing the common factor of order four in (1) gives $D\le3K_0+I$. Here $D=J+I$ with $J$ of degree two over zero. Either $J=K_0$ or $J=2P$ for one of two distinct points $P,P'$ over zero.

In the meromorphic frame dividing by the reduced $q$, the degree-six bundle is $\mathcal O(J+2I)$, $q=1,u=x$. At $I$ use the local frame multiplying these functions by $x^{-2}$, giving reduced $u=1/x,\ q=1/x^2$. At $J$ multiply by $x$ if $J=K_0$ and $x^2$ if $J=2P$. Thus on reduction
$$
           (q,u)=(x,x^2)\quad\text{or}\quad(x^2,x^3)
$$
there. Take arbitrary lifts of these local frames, and use actual sections for the notation below. At $I$ expand in $u$ with a free pair of coefficients. At $J$ expand in $q$, also with a free pair. At distinct points these are simply the two series. At a double point at $J$ choose a parameter $z$ giving
$$
                               z^2=q+H
$$
with $\nu(H)>0$, possibly infinite. Indeed translate to the critical point by the unit second derivative and take a square root of the unit quadratic factor, extending the valuation ring as needed. Use coefficients in $1,z$. For $J=2P$ choose $z$ reducing to $x$. The same construction works at a double point of $I$ with $u$ instead of $q$.

Take the largest $0<\delta\le1$ such that

* at $I$ the constant and linear coefficient pairs of $q$ in $u$ have orders at least $2\delta,\delta$,
* at $J$, with $q$ of weight $\delta$, all terms of $u$ have order at least $\delta$. At a double point give $z$ weight $\min(\nu(H),\delta)/2$.

Such a scale exists by the reduced forms. Reduction of products in the pair bases preserves lower bounds, using weight zero on the second basis element at $I$. In $\Psi$ the pure $v$ difference is $C$ times a unit. At $I$ with $u$ of weight $\delta$ all other terms have weight at least $5\delta$. Indeed the leading mixed terms contain $q$ and three factors of $u$ or $u+eA$. The remaining mixed terms have factors $u^2 q(q+eB)^2$, $u q^3(q+eB)$ and $u(u+eA)^3 q(q+eB)$. The pure $u$ difference after the cancellation using $K$ has at least five factors of $u$ or $u+eA$. The pure $q$ difference has the corresponding bound. Hence at $I$ the first three coefficient pairs of $C$ have orders at least $5\delta,4\delta,3\delta$. At $J$ modulo $q$ only the pure differences contribute, giving weight at least $5\delta$ on $C$ modulo $q$, or at least $9\delta/2$ on both entries without weights.

Write
$$
                             C=cq+du+E
$$
with $c,d$ scalars and $E$ in a complementary four-dimensional summand detected by restriction to the two length-two divisors $q=0$ near $J$ and $u=0$ near $I$. This is possible by a unit minor, since on reduction the kernel of restriction is precisely the residual pencil. Let $h$ be the minimum order of the four coordinates of $E$. The restrictions, then the linear and quadratic coefficients at $I$, give
$$
 \begin{aligned}
 h&\ge\min(9\delta/2,\nu(c)+2\delta,\nu(d)+\delta/2),\\
 \nu(d)&\ge\min(4\delta,\nu(c)+\delta,h),\\
 \nu(c)&\ge\min(3\delta,h).
 \end{aligned}
$$
Here the quadratic coefficient of $q$ at $I$ reduces to 1. Substitution yields
$$
               h\ge9\delta/2,\qquad \nu(c)\ge3\delta,\qquad \nu(d)\ge4\delta.       \tag{2}
$$

## 2. The forced coefficient at infinity

Take $\nu(T)=\delta$, with $T=e$ if $\delta=1$. Put $u=TZ$ at $I$ and write the initial $q/T^2$ as $Q=Z^2+l Z+b$. Set $W=\bar v$ on $I$, a unit in the two-dimensional fiber algebra. Put $c_*=\overline{c/T^3}$ and $d_*=\overline{d/T^4}$. By (2) and the constant estimate at $I$ the initial $C/T^5$ is $c_*Q+d_*Z$ plus a constant pair.

If $\delta<1$, the equation at weight $5\delta$ is
$$
             -W^2 Z^3 Q-\bar A Z^5-W^5(c_* Q+d_* Z+\text{constant})=0.
$$
Degrees four through two give $l=b=c_*=0$. At $J$ put $q=TX$. For a double point divide $z$ by a scalar of its assigned weight, choosing its square to be $H$ if $\nu(H)<\delta$ and $T$ otherwise. The new variable $y$ satisfies $y^2=1$ or $y^2=X+\zeta$ on reduction. Both algebras are reduced, and $X$ is a non-zero-divisor. The initial $u/T$ is just the constant pair $U$ since the coefficient of $q$ vanishes at the reduced points. The equation at weight $4\delta$ gives $-\bar v^2 X U^3=0$, by (2) and $c_*=0$. Thus $U=0$. All possible tight inequalities are now strict, contradicting maximality.

Consequently $\delta=1$. Put $a_\infty=\bar A$ on $I$. The polynomial through weight five is now
$$
 W^2Q\big(Z^3+3(Z+a_\infty)^3\big)
 -a_\infty Z^5-a_\infty^5 Z-a_\infty^6-\bar B^6
 -W^5(c_*Q+d_*Z+\text{constant})=0.
$$
The pure terms use $K^6=-1$ on reduction. Degrees five through one give successively
$$
      a_\infty=-W^2,\qquad l=-a_\infty,\qquad b=0,\qquad
                    c_*=W^3,\qquad d_*=2W^5 .
$$
In particular $W=(c_*)^2/(d_*/2)$ is a nonzero scalar in the fiber algebra. Denote it by $\lambda$. This holds also for the double fiber.

## 3. Decreasing the weight at zero

At $J$ take the smallest $1/2\le r\le1$ with $u$ of order at least one when $q$ has weight $r$, again using $\min(\nu(H),r)/2$ on $z$ at a double point. The bounds just obtained allow $r=1$. Write $X$ for the scaled $q$ and $U$ for the initial $u/e$. Use the same pair rule as above with this new weight. Set $V=\bar v$, $a=\bar A$ at the point, working separately at distinct points. These are scalars in each local calculation. At a double point the positive weight on $z$ makes them scalar even when $y^2=1$.

The following two consequences of $\Psi=0$ will be useful. Put $\phi(b,a)=b^3+3(b+a)^3$.

1. For $r>1/2$,
   $$
                     \phi(U,a)=V^3 c_*\pmod {X^3}.                  \tag{3}
   $$
   Indeed, modulo $q^4$ the terms through weight $3+r$ are $v^2q\phi(u,eA)-v^5 cq$. In particular $du$ and $E$ in (2) have strictly greater weight. The two possible additional terms at $r=1/2$ are $-v u^2 q^3$ and $v u q^3 eB$.
2. If $r<2/3$, then $U$ is divisible by $X$. Indeed $1+4r<3+r$. At weights through $1+4r$ only $v u q^4-q^5 B$ can occur. First this gives weight at least $1-r$ for $B$, then $V U=X M$ with $M$ the initial $B$ at that weight. In particular at $r=1/2$ the two additional terms in the previous comparison vanish modulo $X^4$ after scaling, so (3) still holds.

These bounds follow by expanding the pure $q$ difference as well as the mixed terms. The replay checks the affine weight inequalities at their endpoints.

If $r=1/2$, then $J=K_0$ since the other case has a unit coefficient of $qz$ in $u$. Now (3) and $X\mid U$ force $a\ne0$ and then $X^3\mid U$ since $\phi_b(0,a)\ne0$. But the scalar coefficient of $X^2$ in $U$ is a unit, impossible.

For $r>1/2$, the initial $U$ has the shape $b_0+b_1 y+(g_0+g_1 y)X$ at a double point and is affine in $X$ separately at distinct points. The cubic $\phi(b,a)-V^3 c_*$ has no triple root, since its critical points are distinct for $a\ne0$ and its constant shift is nonzero when $a=0$. Thus on two separated sheets or two distinct points (3) forces both linear coefficients to vanish. This contradicts minimality of $r$ since the weights on the constants are then locally unchanged.

For $y^2=X+\zeta$ with $\zeta\ne0$, $U$ has degree at most three in $y$. At each of the two zeros of $X$, (3) requires contact of order at least two with a root of the cubic, and at least three with a simple root. A nonconstant cubic or lower polynomial cannot have these contacts. If either root is simple, the derivative would have at least three zeros counted with multiplicity. Otherwise the two values coincide at the unique double root, requiring at least four zeros of $U$ minus this value. A scalar $U$ again contradicts minimality.

For $y^2=X$, the required contact at zero is at least three. Thus
$$
               U=b+\gamma y^3,\qquad \gamma\ne0,\qquad
               \phi_b(b,a)=0,\qquad \phi(b,a)=V^3 c_* .
$$
In particular $a,b\ne0$. Hence $r\ge2/3$ by the second comparison. The $qz$ term can be tight only at $r=2/3$ with unit coefficient, forcing $J=2P$ over an unramified zero. Here $z$ reduces to $x$, so $\gamma=1$ on taking $T=\pi^2$ for $\pi^3=e$ and scaling $z=\pi Z$.

## 4. One derivative at the remaining double point

Write $q/\pi^2=Q=Z^2-h$ with $h$ of positive order. The leading $B/\pi$ is integral since $q^5 B$ has required order at least $11/3$. Now use actual scaled coefficients, allowing arbitrary further ramification. Through order one in $\pi$ write
$$
 \begin{aligned}
 u/e&=\widetilde U=b+g Z+l Z^2+k Z^3,\qquad B/\pi=m+m_1 Z+\pi m_2 Z^2,\\
 v&=V+\pi p Z,\qquad A=a+\pi D_1 Z .
 \end{aligned}
$$
Here $k$ reduces to 1 and $h,g,l$ to zero. Higher terms of $u/e$ vanish to this precision since the reduced $u$ is exactly $z^3$. Use $c/e^3$ for the actual lift of $c_*$. After division by $\pi^{11}$ and cancellation of the monic $Q$, (2) and the original polynomial give through this precision
$$
 v^2\phi(\widetilde U,A)+v\widetilde U Q^3-(B/\pi) Q^4
            -v^5(c/e^3)-\pi v\widetilde U^2 Q^2=0.                  \tag{4}
$$
Indeed $E$ has order at least $9/2>4$ and $du$ order at least five. The replay verifies the other terms directly.

On reduction degrees nine and eight give $m_1=V-V^2,\ m=0$, while degree six gives $a=(2+1/V)b$. In particular $V\ne1$ since $\phi_b(b,3b)=2b^2$. At $\pi=0$ the coefficients in degrees $4,7,5,8$ vanish identically at $h=g=l=m=0$ for arbitrary other coefficients. Their derivative in these four variables on reduction has determinant
$$
                             4V^3 b^2(3V+2)\ne0.
$$
Hence all four vanish modulo $\pi$ by comparison at any smaller positive order. In degree one the linear term in $g$ on reduction is zero by criticality, and no other one of the four variables contributes linearly there. Dividing degree one by $\pi$ and reducing gives
$$
           2V p\,\phi(b,a)+V^2 D_1 \phi_a(b,a)=0 .
$$
Euler's identity at the critical point gives $a\phi_a=3\phi$, so
$$
                                 D_1/a=p/V.                        \tag{5}
$$

## 5. Global incompatibility

Take $Y^2=H(x)$ on the reduced elliptic curve, $Y(P)=y_0\ne0$ and $Y=y_0+y_1 x+\cdots$ there. Here $H(x)$ denotes the global binary quartic. In the meromorphic presentation multiply sections by $x^2$ to obtain hats. They have poles bounded by $4I$ and vanish to order at least two at $P'$. In particular
$$
       \widehat v=P(x)+R(x)Y,\qquad \deg P\le4,\quad\deg R\le2 .
$$
Since $W$ is scalar on all of $I$, $P_4=\lambda$ and $R_2=0$, including when $I$ is branched. Since $V$ is nonzero and $\widehat v(P')=0$, normalize $R=1+\beta x$ by scaling $Y$. Then $P_0=y_0,\ P_1=y_1+\beta y_0$, and $V=2y_0,\ p=2P_1$.

Multiplying the meromorphic form of (1) by $x^2$ gives
$$
      2(x^5\widehat A+\widehat B)
          =3x\widehat v^2+(3x^2+2x)\widehat v+x^6.
$$
The coefficient of $Y$ on the right is $x(P+3x+2)R$. Degrees five and six give the constant and linear coefficients of the odd part of $\widehat A$. As $\widehat A$ also vanishes twice at $P'$, taking its value and derivative at $P$ gives
$$
           a=y_0(\lambda+\beta P_3),\qquad
           D_1=y_1(\lambda+\beta P_3)+y_0\beta\lambda .
$$
Substitution in (5) forces $\beta^2 P_3=0$. Hence $a=y_0\lambda$. Now $c_*=\lambda^3$ gives $\phi(b,a)=8a^3$, whereas criticality gives $\phi(b,a)=-ab^2$. Thus $s=a/b$ satisfies both $s^2=3$ and $(1+s)^2=3$ in characteristic five. These two polynomials are coprime, completing the contradiction.

## Replay

With Python, NumPy and SymPy from the repository root, keep assertions enabled and run

~~~sh
d=research/cyclic-triple-residual
python "$d/cyclic_elliptic_triple_audit.py"
python "$d/cyclic_elliptic_triple_infinity.py"
~~~

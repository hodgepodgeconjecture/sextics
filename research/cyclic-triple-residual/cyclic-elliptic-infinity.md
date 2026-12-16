# A marked branch at infinity and two marks in the same finite fiber

**Result for review.** In the [paired plane](cyclic-elliptic-drop.md#1-the-rank-three-equation) take a smooth elliptic source on reduction at five, three distinct common zeros of $u,q$ with $v$ a unit there, and residual map of degree three. One mark is a simple branch of this map over infinity. Suppose the other two marks lie over the **same finite sign**. On the [fixed member](../../data/cyclic-triple-residual/instance.rec) the dimension of an actual family through such a lift is **at most one**. This allows arbitrary coefficient ramification and includes the [isolated eighth-root lifts](cyclic-elliptic-eighth.md). If the finite marks instead lie over zero and are both unramified, there is **no lift**. The [replay](cyclic_elliptic_infinity.py) verifies the identities and the dimension calculation over the algebraic closure.

## 1. Recovering the cubic from the pencil

Write $u/q=\sigma x$, $v/q=\sigma V$, $B/q=\sigma W$, with $\sigma=\pm1$ chosen so the finite marks lie over $x=j$, where $j=1$ or $0$. The fiber at infinity is $I=2P+Q$, with $P$ selected. Denote the two finite marks by $D$, so $\Delta=P+D$ and $\mathcal L=\mathcal O(I+\Delta)$. The three points of $\Delta$ are noncollinear in the embedding by $I$ since $P$ is off the line through $D$. Hence the six values and first derivatives at the marks detect sections of $\mathcal L$.

The [local estimates](cyclic-elliptic-eighth.md#4-why-every-lift-has-the-indicated-scale) through the bound on $\tau$ apply to the sign case. They force the reduction of $A$ to vanish on $\Delta$, and $C=0$. For the zero case all three intercepts are $O(5^2)$ by the [three-point estimates](cyclic-elliptic-three.md#3-local-estimates-for-three-marks). The six first jets still give $C=O(5^4)$. At each finite mark $B$ is a unit on reduction, since after removing the five common factors the $v^2$ term has a unit coefficient by unramifiedness. Thus the [quadratic coefficient at zero](cyclic-elliptic-compatibility.md#1-divisibility-at-the-moving-centers) gives the same vanishing of $A$. At $Q$ the reduced equation gives $A(Q)=0$ since $q=0$ and $u$ is a unit there.

Choose $z$ with poles bounded by $P+Q$ such that $w=x+z$ vanishes at $Q$. The principal part and constant term at $Q$ determine $z$ uniquely, by Riemann–Roch. Its pole at $P$ is simple. As in the [marked chart](cyclic-elliptic-eighth.md#1-a-marked-branch-at-infinity), the cubic has form
$$
 F=z^3+(x+h)z^2+((h-c)x+e)z-cx^2+f x+g,\qquad c\ne0 .
$$
Here $e$ is a cubic coefficient in characteristic five. We impose no normalization on the third point above $j$. As $w$ has unique pole $2P$, we have $A/q=\lambda w+\mu$. The reduced equation is
$$
                2W=x^3-x^4 V+(x^3-x)V^2-2x^5(\lambda w+\mu).          \tag{1}
$$

## 2. Imposing only the pole bounds

Put $Z=z+h$, $H=cx-e$, $R=(e-f)x-g$, $m=x-j$ and $n=(x^3-x)/m$. Both $mV$ and $mW$ have pole bound $5P+2Q$. A basis is $1,x,x^2,w,xw,wZ,xwZ$. These functions satisfy the bound, are independent in the monic cubic basis and have the right count. Write
$$
 mV=U+w(p+CZ),\qquad \deg U\le2,\quad \deg p,\deg C\le1 .
$$
From now on $C$ is a **polynomial coefficient**, unrelated to the vanished sixth row. Since $v$ is a unit at $P$, $mV$ has pole exactly five there. Write
$$
       y=x+s,\qquad C=\ell y,\qquad p=\ell(P_0 y+t),\qquad \ell\ne0 .
$$
The cubic gives $wZ^2=R+Hw+h wZ$. In the basis $1,w,wZ$ the three components $N,X,J$ of $2mW$ are
$$
\begin{aligned}
 N&=n(U^2+R(2p+hC)C)-x^4U+mx^3-2\mu m x^5,\\
 X&=n(2Up+(x-h)p^2+2HpC+(R+xH)C^2)-x^4p-2\lambda m x^5,\\
 J&=n(2UC+p^2+2xpC+(H+hx)C^2)-x^4C.
\end{aligned}                                                       \tag{2}
$$
Their respective degrees must be at most $2,1,1$. We may ignore the extra vanishing required over the finite fiber for an upper bound.

Divide $J$ by $nC$ and expand at infinity. Then
$$
  2U=\frac{x^4}{n}-\frac{p^2}{C}-2xp-(H+hx)C+O(x^{-2}).
$$
The $1/x$ coefficient gives $\ell t^2=-j$. With $k=p/C$, the other high coefficients satisfy
$$
   \frac{X-kJ}{n}
     =C^2\big(R+(x+k)(H-(h+k)k)\big)-2\lambda\frac{mx^5}{n}
     =O(x^{-1}).                                                    \tag{3}
$$
In particular $2\lambda=c\ell^2$. If $j=0$, then $t=0$, so $k$ is constant. The polynomial part of $mx^5/n$ is $x^4+x^2+1$. Equation (3) makes it divisible by $(x+s)^2$, impossible since it is squarefree at five. This settles the zero case.

## 3. Three conics for the two signs

Now $j=1$, $t\ne0$ and $\ell=-1/t^2$. Define
$$
\begin{gathered}
 T=x^4-2x^3+2x^2-2x+2=\sum_{i=0}^4 T_i y^i,\qquad
 b=P_0-s,\quad a=c/t^2,\\
 d=h+2P_0,\qquad K=-cs-e-(h+P_0)P_0,\qquad R=r y+v_0 .
\end{gathered}
$$
Thus $T$ is the polynomial part of $mx^5/n$. In (3), $x+k=y+b+t/y$ and $H-(h+k)k=cy+K-dt/y-t^2/y^2$. Comparing the coefficients of degrees zero to three in $y$ gives
$$
 \begin{aligned}
 d&=-b-aT_0,& K&=t+bd+atT_1,\\
 r&=c(T_3-b)-K,& v_0&=cT_2+(d-c)t-bK .
 \end{aligned}
$$
This recovers all five cubic coefficients. The polynomial part in the $J$ equation gives
$$
 2U=x^2-x+1+S/t^2,\qquad
 S=(c+d)y^2+(K+db+2t)y+2tb .
$$
The leading coefficient in $N$ gives $8\mu t^4=(c+d)^2-t^4$. Finally put
$$
 E=S^2-(c+d)^2 T+t^4(3x^2-6x)+2t^2(c+d)x+4(r y+v_0)(d y+2t)y .
$$
The replay checks directly that $4t^4 N-nE$ has degree at most two. Thus the coefficients of $y^3,y^2,y$ in $E$ vanish. Each is quadratic in $b,a$ for fixed $s,t$, after cancellations. For example both eighth-root reductions give $(s,t,b,a)=(-1,3,4,1)$ in the residue field.

## 4. Bounding even the exceptional fibers

Work over the algebraic closure at five. Let $M$ be the three coefficient rows in the order $b^2,ba,a^2,b,a,1$ and $H_0$ its first three columns. Write $D_0=\det H_0$ and $J_0=\operatorname{adj}(H_0)$.

* At $(s,t)=(2,1)$, $D_0\ne0$, excluding a projective solution at infinity. The affine ideal is the unit ideal. Projection of the three homogenized conics from the projective plane to the parameter base is closed. Hence the locus of parameters admitting a solution has dimension at most one.
* A positive-dimensional affine fiber has a common point at infinity in its projective closure. Thus $D_0=0$. The last column $u$ of $J_0$ is either zero or a multiple of $(b^2,ba,a^2)^t$ at this direction. In particular $u_1u_3-u_2^2=0$, using indices starting at one. The gcd of this expression with $D_0$ is $t^3(s+1)(s^2-2s-2)$. In the replay both expressions are powers of $t$ times polynomials in $s$. Therefore $s$ is one of three values for $t\ne0$.
* The last row of $J_0M$ now gives an affine linear equation $l_1 b+l_2 a+l_3=0$. The direction must also satisfy $l_1u_2+l_2u_3=0$, which holds automatically for $u=0$. The left side at $t=1$ is coprime to $(s+1)(s^2-2s-2)$. This leaves only finitely many pairs $s,t$ with a positive-dimensional fiber. Every fiber has dimension at most one since the coefficient of $b$ in the first row is $-2t\ne0$.

It follows that the entire incidence has dimension at most one. The data recover $V$ and the cubic, and the finite marks are the finite poles of $V$. The section $q$ is fixed up to common scale by its divisor and the remaining rows are determined. Thus the bound applies to reduced image data as well.

To pass to the generic fiber use the [horizontal closure argument](cyclic-elliptic-compatibility.md#5-passing-back-to-actual-curves). The marked centers persist by the [jet block](cyclic-elliptic-eighth.md#6-a-screen-for-two-motions). At any generic special-fiber divisor through the chart the slope over infinity still has zero linear coefficient in $q/u$ by the local relation $g_0=42\tau+O(5)$ and $\tau^4=O(5)$. The branch therefore remains ramified, and simple ramification is open within that locus. The sign assumptions, or the unramified zero assumptions, also persist. The dimension formula after removing the presentation choices gives the claimed bound for actual curves.

~~~sh
python research/cyclic-triple-residual/cyclic_elliptic_infinity.py
~~~

This leaves, in particular, two separate finite fibers, total ramification over infinity and repeated common zeros to investigate.

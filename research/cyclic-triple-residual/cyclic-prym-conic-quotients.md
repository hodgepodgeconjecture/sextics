# Excluding both intermediate maps on a conic

**Theorem for review.** On any smooth conic over $K=\overline{\mathbb C(Z,a)}$ in the [Prym plane](cyclic-prym-plane-covers.md#the-plane-and-the-relevant-character), suppose $U$ has six distinct zeros and $U,W$ are coprime after restriction. Then over any finite parameter extension the space of holomorphic two-forms of character $\zeta^{-1}$ on the threefold $Y^6=4U^3-W^2$ has dimension **at most six**. Consequently the primitive pair has zero protected projection by any rational algebraic correspondence of bidegree $(1,1)$. We use the [critical value theorem](cyclic-prym-conic-critical.md), and here exclude both of its possible factorizations by the actual coefficients of $U,W$. No protected certificate is claimed. Prepared with OpenAI Codex assistance.

Use the following normalization throughout, at $k=5/7$.
$$
 \begin{gathered}
 q=\frac{k^2}{6cZ^3},\quad s=\frac{kb}{6cZ^3},\quad
 o=\frac{k}{2c},\quad j=\frac{b^2}{6cZ^3},\qquad
 u=qx^2+xv+(2sx+ov)y+jy^2,\\
 U=(6c/Z)y^2u,\qquad
 w=W/27=x^6+v^6+y^6+d x^2v^2y^2+(2c/(3Z))A u y^2-A^3/27,
 \qquad A=y(kx+b y)/Z^2 .
 \end{gathered}
$$
All finite checks below are in the [replay](cyclic_prym_conic_quotients.py) at $(Z,a)=(2,1)$ and independently $(3,2)$ modulo 1009. We specify degree bounds so that the upper bounds on gcd degrees transfer to the geometric generic point. For two univariate polynomials whose upper degrees are attained at the specialization, the nullity of the Sylvester matrix equals the degree of their gcd and cannot increase on passing to the generic point.

## Inner degree two

The involution $\sigma$ of the conic exchanges the two points of $y=0$, since the pole of order six downstairs has two unramified preimages. It extends linearly to the projective plane by the action on binary quadratics, and preserves the affine chart $y=1$. On this chart the rational functions $u,w$ on the conic are invariant. Their zero and pole divisors are preserved, so each could only change sign. The fixed points of $\sigma$ are away from poles of $R$. There $u$ is a unit, and every zero of $w$ at a fixed point has even order since the zeros of $R_0$ are even and the inner map ramifies there. An anti-invariant function has odd order at a fixed point.

Use the affine coordinates
$$
            P=x+o,\qquad Q_0=v+qP+2(s-qo).
$$
Then $u=P Q_0+qo^2-2so+j$. In fact $\sigma$ preserves $u$ on the whole plane. Its difference with its transform is anti-invariant and divisible by the conic equation. That equation is invariant, since otherwise the fixed line of the affine reflection would be a component. Here the involution is a reflection because it acts nontrivially on the line at infinity, exchanging the two given points. Thus the difference of quadratics is zero. The involution fixes the unique critical point of $u$ and exchanges the two axes of $P Q_0$, since an involution preserving them separately would act trivially at infinity. Write $Q_0=TQ$ with $T\ne0$ so that $\sigma$ exchanges $P,Q$.

In the variables $S=P+Q$ and $p_0=PQ$, the invariant conic has equation
$$
                    p_0=\alpha S^2+\beta S+\gamma .
$$
The coefficient of $p_0$ before normalization must be nonzero by irreducibility. Form the symmetric polynomial
$$
    \frac{w(P,Q)-w(Q,P)}{P-Q}=\sum_{i=0}^5 S^i H_i(p_0/S^2),
$$
where $w(P,Q)$ means evaluation at $x=P-o$, $v=TQ-qP-2(s-qo)$, $y=1$. Each $H_i$ has degrees at most $i+1$ in $T$ and $\lfloor i/2\rfloor$ in its argument. Invariance on the conic makes the displayed sum zero after substitution of $p_0$. We will only need the coefficients in degrees $5,4,3,1,0$ of $S$.

Evaluate the $H_i$ at $\alpha$, and use primes for differentiation in $\alpha$. Write
$$
 f=H_5,\quad D=f',\quad c_2=f''/2,\quad g=H_4',\quad
 w_2=H_4''/2,\quad m=H_3',\quad z=H_2' .
$$
The first two coefficients require $f=0$, $D\beta+H_4=0$. The resultants of $f$ with $D,H_4$ in $\alpha$ have degrees at most 18 and 22 in $T$ and attain these degrees with gcd one. Thus $D\ne0$. The first three equations give
$$
 \beta=B/D,\quad \gamma=L/D^3,\qquad B=-H_4,\qquad
                    L=-(c_2 B^2+gBD+H_3D^2).
$$
The last two, after multiplication by $D^6$, require
$$
 \begin{aligned}
 E_1&=D^6H_1+D^5zB+D^3mL+2D^2w_2 BL+c_2L^2=0,\\
 E_0&=D^6H_0+D^3zL+w_2L^2=0 .
 \end{aligned}
$$
Their bidegree bounds in $(T,\alpha)$ are $(38,8)$ and $(37,8)$. The corresponding resultants with $f$ have degrees at most $124,122$ in $T$, attained in the replay. Their gcd has degree at most 12.

Here all 12 degrees are already accounted for. The leading coefficient $c_2$ of $f$ has six simple roots and is coprime to the linear coefficient, again by specialization. At each such root, using $c_2$ as local parameter, one solution $\alpha$ is regular and the other has a simple pole. On the latter branch $D$ is regular, $B$ has pole order at most two, $g$ at most one and $L$ at most three. Thus each $E_i$ has pole order at most six. Both resultants are $c_2^8$ times the product of two evaluations, so each vanishes to order at least two. A simultaneous solution at finite $\alpha$ would increase the common order there or give an additional common zero elsewhere, both impossible.

## Inner degree three

By the pole profiles, the pole of order two downstairs is totally ramified, with preimage one of the two $y=0$ points. The other $y=0$ point has index two over a pole of order three. Send the first to infinity and the second to zero in the parameter $t$. After choosing the intermediate coordinate and scaling $t$, the cubic map is
$$
                              \psi=t^2(t+1).
$$
Indeed it is a polynomial with a simple critical point at zero. The plane parametrization has the form
$$
          x=t^2+X t+M,\qquad v=r t^2+V t+N,\qquad y=H t .
$$
Here $H\ne0$ and the leading coefficient of $x$ can be normalized to one since $u$ is nonzero at the two $y=0$ points. Also $G_0=1+r^6\ne0$ there at infinity. By the pole profiles the polynomial $u$ equals $(q+r)(t+1)(\psi-\eta)$ for some $\eta$. Its four zeros are the simple point over zero and the three points over the remaining pole. Also $w$ is a quartic in $\psi$, since all zeros of $R_0$ are even and $\psi$ pulls back half of the zero divisor of $R_0$ to the zero divisor of $w$. Neither polynomial has a root at infinity in its indicated degree.

### Leading terms

Write $u_i,w_i$ for the coefficients of $t^i$. Then $u_3=2u_4,\ u_2=u_4,\ w_{11}=4w_{12},\ w_{10}=6w_{12}$. Equivalently put
$$
 \begin{gathered}
 a_1=2q+r,\qquad h_0=2s+or,\qquad D=1-a_1r^5,\\
 a_1 X+V=A_1=2(q+r)-h_0H,\qquad X+r^5 V=B_1=2G_0/3,\\
 a_1 M+N=f=q+r-qX^2-XV-(2sX+oV)H-jH^2,\\
 M+r^5N=g=G_0-5(X^2+r^4 V^2)/2-d r^2 H^2/6 .
 \end{gathered}                                                       \tag{1}
$$
Three more required residuals are
$$
                P=u_1-u_0,\quad E=w_8-3w_9+11w_{12},\quad
                               L=w_7-3w_9+12w_{12}.                   \tag{2}
$$
These follow by expanding $(t+1)(\psi-\eta)$ and the powers of $\psi$.

First take $D\ne0$. Solve (1) successively, so $X,V$ have denominator $D$, while $M,N$ have denominator $D^3$. Form the polynomials in $r,H$
$$
                          D^6 P,\qquad D^6 E,\qquad D^7 L .           \tag{3}
$$
Indeed for the terms of $w_{12-i}$ the reduction of the $t$-degree from the highest possible one is $i$, with $X,V,H$ costing one each and $M,N$ costing two. The denominator power needed is at most $\lfloor 3i/2\rfloor$. The degrees in $H$ in (3) are at most $4,4,5$ respectively. The total degrees are at most $38,42,48$. To see this, put $H=r h$ at generic $h$ and let $r$ go to infinity. Both $X,V$ grow at most linearly, hence $f=O(r^2),g=O(r^6)$ and $M=(g-r^5 f)/D,\ N=(f-a_1g)/D$ grow at most linearly as well. Thus $P=O(r^2)$ and $E,L=O(r^6)$.

Take resultants of the first polynomial in (3) with the other two in $H$. Their degrees in $r$ are at most $304$ and $362$. For example the first bound is $4\cdot38+4\cdot42-4\cdot4$, using the scaling of a resultant on substituting $H=r h$. Both bounds are attained and the gcd degree is at most 156.

### The full common factor

First, the six simple roots of $G_0$ contribute at least two each. These are disjoint from the roots of $D$. At $G_0=H=0$, equations (1) give $(X,V,M,N)=(1,r,0,0)$. The derivatives of $f,g$ in $H$ vanish there by the first two equations, so $M,N$ have zero first derivatives. Thus $P$ has zero constant and linear terms in $H$, as does the polynomial $w$ since $X_H+r^5 V_H=0$ and $y$ enters only to order at least two. Modulo $G_0$ both polynomials of each resultant are therefore divisible by $H^2$. At each root the Sylvester matrix drops rank by at least two, giving the stated multiplicity.

Next, $D$ has six simple roots. At each one the replay verifies by coprimality that
$$
       r h_0(q+r)\ne0,\qquad
          -5(1+r^4 a_1^2)/2-r^5(q+r)\ne0 .
$$
The leading coefficient of $D^6P$ as a quartic in $H$ is a unit there, also checked by coprimality. We claim that on all four local branches of this quartic the functions $X,V,M,N$ stay bounded, allowing Puiseux expansions. Indeed $H$ is bounded. Suppose $X$ has a pole. Then $V=A_1-a_1 X$ and the coefficient of $X^2$ in $g-r^5 f$ is the second nonvanishing expression above. Thus $M=(g-r^5f)/D$ has pole order strictly larger than twice that of $X$, with $N=f-a_1 M$. In $P$ the quadratic contribution $(q+r)M^2$ then strictly dominates every other term, impossible. Hence $X,V$ stay bounded and the same argument excludes a pole of $M$.

Consequently the evaluations of the last two polynomials in (3) have orders at least six and seven on each branch in the valuation with $D$ of order one. The two resultants have orders at least 24 and 28 respectively. Their gcd now has degree at least $6\cdot2+6\cdot24=156$. Thus no other common root is available. The roots of $G_0$ are forbidden, leaving just the separate test for $D=0$.

### Singular leading system

Work modulo $D$. The first two equations of (1) require
$$
                 H=\big(2(q+r)r^5-B_1\big)/(r^5 h_0).
$$
Use $V=A_1-a_1X$ and $N=f-a_1M$. Then $J_0=g-r^5f$ must vanish, a quadratic in $X$. Both $P$ and $E$ from (2) are quadratics in $M$ of weighted degree at most four with weights $1,2$ on $X,M$. Form their resultant in $M$ of degree at most eight in $X$, and take the resultant with $J_0$ in $X$. The replay verifies these degrees and checks that the last result is a unit modulo $D$. These are nonvanishing tests in the finite algebra defined by $D$, so they transfer to the generic parameters. This excludes the singular system and finishes the proof.

## Replay

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_conic_quotients.py"
~~~

Use Python 3.10 or later with SymPy and python-flint. The finite checks are exact. The geometric argument uses the separate [ordinary motion calculation](cyclic-prym-conics.md), [limit proposition](cyclic-prym-conic-limits.md) and [critical value theorem](cyclic-prym-conic-critical.md).

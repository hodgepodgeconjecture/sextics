# Moving ratios on the elliptic cubic, without poles

**Result.** The two systems of [equation (6)](cyclic-twisted-sections.md#varying-the-ratios) have dimension at most one on the fixed sextic, **including variation of $c$**. This holds for all $c\ne0,\infty$ and all the indicated square roots. It applies to the six- and nine-coefficient systems, after absorbing the constant in $\xi$. We include limits with repeated zeros of the leading section. The associated curves cannot supply a surface with nonzero trace.

The proof uses the behavior at infinity of an affine solution variety. A [rational replay](cyclic_twisted_limits.py) checks the chart, the exceptional tangent calculations and the final pencil identities. The argument is for review. It gives no bound for general meromorphic $\xi$, for ratios defined only on a further cover of $E_c$, or for curves along which $c$ varies.

## 1. The equations and the boundary

Write $\kappa=5/7$, $j^2=-1$ and
$$
 E_c:\ w^3+c(x^3+j y^3)=0,\qquad D=x^6+y^6+w^6 .
$$
Use $\mathcal H=\mathcal O_{E_c}(1)$ and a line bundle $\mathcal B$ of degree $l=2$ or $3$. Fix a nonzero section $\xi$ of $\mathcal H^2\mathcal B^{-2}$ with zero divisor $Z\le \operatorname{div}D$. The choices of $Z,\mathcal B$ are finite at fixed $c$. Fix the scale of $\xi$. For $U=(a,b,d)$ put
$$
\begin{aligned}
 H(U)&=a^6+b^6+d^6+\kappa a^3d^3,\\
 C(U)&=b(a^3+d^3),\qquad J(U)=ad^3,\\
 A(U)&=\kappa y(C(U)x+J(U)w),\\
 B(U)&=\kappa(a^2xyw^2+ab y^3w).
\end{aligned}
$$
The problem for $U\in H^0(\mathcal B)^3$ is
$$
             H(U)\xi^3+A(U)\xi^2+B(U)\xi+D=0 .                      \tag{1}
$$
Only triples with no common zero are sought. The scale of the triple now matters. We prove dimension at most one at every fixed $c$, and finiteness for general $c$. Since these are algebraic families with finite discrete choices, this suffices.

Compactify in the ordinary projective space of the coefficients and a homogenizing coordinate $\rho$. Only use the closure of the locus sought. On $\rho=0$ any point has the form $P h$, with $H(P)=0$ and $0\ne h\in H^0(\mathcal B)$. Indeed, after removing the base divisor a nonconstant map from an elliptic curve to the smooth plane sextic $H=0$ is impossible by Riemann–Hurwitz. Smoothness follows already at five. A positive-dimensional component must meet infinity, and a component of dimension at least two meets it in positive dimension.

Use an arc through a boundary point whose general point is in the affine locus. This follows by taking a curve section and normalizing. We continue to write $\rho$ for the homogenizing coordinate on the arc. All order comparisons allow ramification. In the homogeneous equation replace $A,B,D$ by $\rho^2 A,\rho^4 B,\rho^6 D$. Locally away from $Z$ we may take a square root of $\xi$ and work with the ordinary sextic on dividing the triple by $\rho$ and multiplying by that root.

## 2. Lines in a fixed direction of the last three coordinates

Let $Y=[x:y:w]$. Call a line vertical here if its last three coordinates have constant direction $Y$ and its first three are $Pz+Q$ in an affine parameter. Its equation is
$$
                  H(Pz+Q)+A(Pz+Q)+B(Pz+Q)+D(Y)=0 .                 \tag{2}
$$
A radial line has $Q=0$ after translation. Otherwise $Q$ is tangent to $H$ at $P$ by the fifth coefficient, and is determined up to scale and adding $P$.

We need the following precise facts.

* At each fixed $P$ there are only finitely many $Y$ on each $E_c$ giving lines.
* Apart from finitely many $P$, the only possibility is a radial line with $y=0$ and $D=0$.
* For general $c$ the only possibilities on $E_c$ are radial lines at $w=0$ with $C(P)=0$, or nonradial lines at $y=0$ with $b(P)=0$.

For radial lines impose $A(P)=B(P)=D=0$. If $y=0$ this gives the stated exception. If $w=0$ it gives $C(P)=0$ at the three base points. With $yw\ne0$, $a=0$ forces $x=0$. Otherwise normalize $a=y=1$. Then $b=-xw$ and $d^3(1-x^2)=x^2$. Substitution of $w^6=-1-x^6$ into $H=0$ gives a nonzero rational equation in $x$ (evaluate at zero). This leaves finitely many pairs. The fixed base points are the only $Y$ on more than one of the cubics.

For nonradial lines write $Q=\lambda Q_0$ with $Q_0$ a fixed tangent representative. Denote by $H_i$ the coefficient of $z^{6-i}$ in $H(Pz+Q_0)$. At a nonflex, the fourth coefficient fixes $\lambda^2=-A(P)/H_2$. Here $a(P)\ne0$, as seen from the flex calculation below. For $y\ne0$ divide the second coefficient by $y$ after this substitution. On $y=0$ the resulting polynomial restricts to $\kappa a(P)^2 xw^2$, whereas the constant coefficient restricts to $x^6+w^6$. Thus their common zero set misses a line in the projective plane and is finite. At a flex the fourth coefficient requires $A(P)=0$. Its two linear factors cannot contain a smooth cubic, since $C,J$ have no common zero on $H$.

To see that only finitely many $P$ can give nonradial lines at all, work generically with $P=(1,b,t)$, $V=b^6=-(1+t^6+\kappa t^3)$, $g=V'/(6V)$ and $Q_0=(0,bg,1)$. Absorb $\lambda$ by scaling $Y$ and changing the parameter. Coefficients four through one are linear in
$$
                 bxy,\quad yw,\quad xyw^2,\quad b y^3w .
$$
Their values $U_1,U_2,U_3,U_4$ must satisfy $U_3U_4=U_1U_2^3$. At $t=1$ the linear system is invertible and gives $(-39/8,0,-9/2,9)$, contradicting that identity. This proves the generic assertion.

It remains to check the flexes for general $c$. There are two kinds.

* With $b=0$ the tangent changes only $b$, and the contact order is six. The fourth and third coefficients require $yw=xy=0$ since $ad(a^3+d^3)\ne0$. On $E_c$ this leaves $y=0$.
* Every other flex has contact three. For $a=0$ or $d=0$ take the vanishing coordinate as tangent direction. Otherwise the formula above gives
$$
 H_2=-\frac{15t(28t^6+191t^3+28)}{196 V}.
$$
At the roots of the sextic factor the replay checks $V H_3 C(P)\ne0$. It also checks that the residual cubic $H(Pz+Q_0)$ at every contact-three point is coprime to $C(Pz+Q_0)$, an identity needed in Section 4. For $y=0$ the third coefficient is nonzero. For $y\ne0$, $A(P)=0$ forces $C(P)x+J(P)w=0$. When $a\ne0$ the same divided second and constant coefficient argument works after solving the third coefficient for $\lambda^2$ using $H_3\ne0$. The solution is again divisible by $y$. At $a=0$ take $P=(0,b,1)$ and $Q_0=(1,0,0)$. Then $x=0$ and the coefficient of $z$ is $\kappa\lambda b y^3 w\ne0$.

In particular there is no nonradial line at a base point $w=0$. At a nonflex this follows from the fourth coefficient if $C(P)=0$. If $C(P)\ne0$, with the last coordinates at a base point, homogenize (2) in the two variables $z$ and a new variable $s$ multiplying $Q$ and $Y$. On their binary span the form $H$ equals $-\kappa xy\,s^2 C$. The line in the first plane would then meet $H$ only at $P$ and at points of $H=C=0$. More precisely the two polynomials $H(Pz+Q_0)$ and $C(Pz+Q_0)$ would have to be proportional. The four minors using their leading coefficients and each lower coefficient have numerators with gcd one in $t$ by the replay. The nonflex is in this chart since the points with a zero coordinate are flexes.

## 3. The six coefficients

In degree two the pencil of $\mathcal B$ is a double cover of a line. Let $\sigma$ be its involution, acting on $\mathcal B$ as a pullback from the line. Every section of $\mathcal B$ is fixed. Denote subtraction of the translate by a superscript $-$. Divide (1) by $\xi^3$ and subtract the translate. The sextic part cancels identically. Comparing leading terms at infinity gives
$$
        C(P)(xy/\xi)^-+J(P)(yw/\xi)^-=0 .                           \tag{3}
$$
The two differences cannot both vanish since the function $x/w$ of degree three cannot factor through a double cover. Also $[C:J]$ is nonconstant on $H$ with no base points. Thus $P$ belongs to a finite set for each $c,Z,\mathcal B$.

If the affine set had dimension two at fixed $c$, its boundary would have to contain a whole pencil of $h$ for fixed $P$. A general such $h$ has simple zeros off $Z$. At either zero, translating and magnifying the source coordinate gives a vertical line there. Here are details valid for any simple zero in either degree. Choose a linear coordinate on the first triple with value one at $P$ and use its actual affine value as local parameter $z$, centered at its nearby zero. The other two entries are of the form
$$
             Q_s + z(P+o(1))+O(\rho z^2)
$$
in vector notation, with $s$ the arc variable. The intercept $Q_s$ need not be bounded a priori. If it diverges, divide the triple and $z$ by its size before passing to the limit. Taylor expansion is still valid since $\rho Q_s\to0$. This would give a line on the plane sextic $H=0$, impossible. Thus the limit gives (2). Equivalently one may use the coefficient estimates at a simple zero in the next section. Since the zeros in the pencil sweep out $E_c$, this contradicts Section 2.

### The exceptional pencil for general $c$

We now exclude even a curve of solutions at general $c$. Scale $X=x,\ Y=m y,\ W=w/\lambda$ with $m^3=j,\ \lambda^3=c$, so $X^3+Y^3+W^3=0$. Choose a flex on $W=0$ as the elliptic origin, and write $S$ for the sum of a divisor representing $\mathcal B$. Then $\sigma(R)=S-R$ and the sum of $Z$ is $-2S$. The support of $D$ consists of the three flexes on $W=0$ with multiplicity three, and nine simple nonflexes. These nine are the orbit of a varying point under independent cube-root scalings of two coordinates. No sum of two of them, or of one with a fixed flex, is constant for general $c$. Indeed the linear parts of those automorphisms in the elliptic group are cube roots of unity. The sum of two such endomorphisms is nonzero, and the points vary since $x^3/y^3=-\beta/\alpha$ with $\alpha=c+c^{-1},\ \beta=j(c-c^{-1})$.

Equation (3) requires a nonzero invariant meromorphic section $Y\ell(X,W)/\xi$ of $\mathcal B^2$, ignoring constant scales. Both its zeros and its poles are full fibers with multiplicities, since the section descends to the line. Its pole divisor is either zero or all of $Z$.

* With two poles, $S=-2S$, so both points of $Z$ are among the flexes on $W=0$. These three flexes form a subgroup of order three, and $S$ belongs to it since $3S=0$. The other two coordinate triples are its two nontrivial cosets in the flex group. For instance a diagonal order-three scaling with three distinct eigenvalues has no fixed point on the cubic and translates each triple transitively. Thus $\sigma$ exchanges the $Y=0$ and $X=0$ triples. The numerator has to vanish on $X=0$, forcing $\ell$ proportional to $X$.
* With no poles, $\ell$ cuts out $Z$ and a residual point $R$, since no point of $Z$ is on $Y=0$ for general $c$. Its three zeros form a fiber of $[X:W]$. These are three distinct points all on $W=0$ or all among the nine nonflexes, by the description of $D$. The zero divisor after cancellation is the $Y=0$ triple plus $R$. Pairing two of those three flexes forces $S$ to be in the coset of their sums. The third must then pair with another point of the same $Y=0$ coset. This contradicts the description of $R$.

In the first case relabel by a cube-root scaling of $X$ so that the point $R_0$ of the $W=0$ subgroup satisfying $2R_0=S$ is $[1:-1:0]$. This scaling leaves the cubic unchanged and only rescales $xy$ in the mixed terms. The involution exchanges $X,Y$ in these coordinates. To see this, the pencil of lines through $R_0$ has residual pairs of sum $-R_0=2R_0=S$. Put $L=X+Y$. Represent $a,b,d$ by linear forms in $L,W$ after including $\mathcal B=\mathcal H(-R_0)$ in $\mathcal H$. The factor $\xi$ in (1) is now $1$ for $Z=2R_0$ or $W/L$ for the other two flexes, since $\operatorname{div}L=3R_0$. We absorb any constant into the triple.

Subtract the exchanged equation and cancel $(Y-X)W$. With $Q=X^2+XY+Y^2=(2L^3-W^3)/(3L)$ this yields
$$
 \frac{\kappa\lambda}{m}ad^3\xi^2+
 \frac{\kappa\lambda}{j}abQ\xi+2QW^2=0 .                             \tag{4}
$$
At the three distinct zeros of $2L^3-W^3$ in the pencil the first term must vanish. Two nonzero linear forms cannot account for those three values. Since $a=0$ is impossible in (4), $d=0$ and $ab\xi=K W^2$ with $K=-2j/(\kappa\lambda)$. If $\xi=1$, the triple has a common zero on the pencil. Otherwise $a,b$ are proportional to $L,W$ in some order. Write $R=a^2\xi/W^2$. Equation (1) divided by $W^6$ becomes
$$
 R^3+K^6/R^3+1+\lambda^6+\gamma R\,XY/W^2=0,
$$
where $\gamma$ is constant. But $3XY/W^2=(L/W)^2+W/L$ and $R$ is proportional to $L/W$ or $W/L$. In the former case the power $-3$ of $L/W$ has a unique nonzero coefficient, and in the latter case the power $3$ does. This contradiction finishes degree two.

## 4. Repeated roots in the nine-coefficient system

Here $\xi$ has no zeros. We describe the limit of a normalized triple $U_s\to P h$ along the arc. We use absolute sizes to compare orders in a local complex parameter, equivalently the opposite valuation convention on a trait. Fix norms in each finite-dimensional space of sections. Products of two nonzero sections are nonzero, so the norm of a product is comparable to the product of the norms by compactness.

Choose a linear functional on $H^0(\mathcal B)$ taking $h$ to one. Separate the resulting vector of three coefficients from the two remaining columns. Near $P$ use a moving frame $P_s,Q_s,R_s$ with $P_s$ on $H$, $Q_s$ tangent and $R_s$ transverse. More explicitly, in an affine plane about $P$ project the distinguished coefficient vector to the smooth curve along a fixed transverse direction, after normalizing its scale. Use this vector on the curve as $P_s$ and complete it with the tangent and transverse directions. Then
$$
 U_s=P_s h_s+Q_s f_s+R_s n_s,\qquad h_s\to h,\quad f_s,n_s\to0 .
$$
The functional kills $f_s$, so any nonzero leading section of $f_s$ is independent of $h$. The normal coefficient $n_s$ includes the transverse part of the distinguished vector. At a contact-six point use $Q_s$ obtained by differentiating with respect to $b$ in the chart $a=1$.

For clarity let $r=|\rho|,\ F=\|f_s\|$ and $H_i(s)=[z^{6-i}]H(P_s z+Q_s)$. Set
$$
                       M=\max\big(r^2,\ |H_i(s)|F^i,\ 2\le i\le6\big).
$$
Expansion of the equation gives $n_s=O(M)$. Indeed its linear term has a unit coefficient times $h_s^5 n_s$ and the other terms involving $n_s$ are $o(\|n_s\|)$. In fact $M=O(r^2)$. If it were larger in order of magnitude, divide by $M$ and write $f$ for the leading section of $f_s$. The resulting sum of the terms $h^{6-i} f^i$ must be divisible by $h^5$. Let $i_0$ be the largest index achieving that size. At every zero of $h$ where $f$ has smaller multiplicity, this last term has strictly smallest vanishing order. Consequently
$$
          i_0\operatorname{ord}(f)\ \ge\ (i_0-1)\operatorname{ord}(h).
$$
This also holds at the other zeros. Since $\deg\mathcal B=3$, even $i_0=2$ forces $f$ proportional to $h$. For a double and a simple zero or for a triple zero the required common divisor has length at least two, and the remaining degree-one bundle has only one independent section. This proves the estimate.

If $F=O(r)$ we obtain a vertical line at **each** zero of $h$, including repeated ones. Locally choose points with $h_s=\rho z$ for each fixed $z$ tending back to the specified zero. The normalized transverse part tends to zero, and the tangent part divided by $\rho$ has a unique limiting value there after taking the leading coefficients. This gives equation (2), up to a common nonzero local scale. At a nonflex we also have
$$
                 h\mid A(P)/\xi + H_2(P)\,(f_s/\rho)_{\rm lim}^2      \tag{5}
$$
by dividing the equation by $\rho^2 h^4$ at leading order. Here $H_2(P)$ uses the chosen tangent. At a flex the same formula has zero second term.

### Can the tangent part be larger?

If $F/r$ tends to infinity, necessarily $P$ is a flex. At every zero of $h$, take a nearby zero of $h_s$ and divide the triple by $F$. If $H(Q_0)\ne0$, with $Q_0=\lim Q_s$, the equation forces $f$ to vanish there. We can arrange this condition at an ordinary flex by adding a multiple of $P_s$ to $Q_s$, which only changes $h_s$. At a contact-six point the limiting tangent representative is $(0,1,0)$ with nonzero $H$. Consequently $h$ must have a triple zero at some $R$, and $f$ has a simple zero there. At fixed $c$ there are only finitely many such $h$ since $3R$ represents a fixed divisor class.

For general $c$ the divisor of $A(P)$ has only simple zeros for every flex $P$. Indeed the two lines are $y=0$ and $C(P)x+J(P)w=0$. The latter meets the diagonal cubic in three distinct points disjoint from the former for general $c$, including when it is a coordinate line. If all the terms of indices $i\ge3$ are $o(r^2)$, equation (5) holds with a possible finite multiple of $f^2$ in place of its last term. A simple zero cannot cancel to order three against a section vanishing to order two. This is impossible.

At a contact-six point $P_s=(1,b_s,t_s)$ with $b_s\to0$ and $Q_s=(0,1,t_s')$ where $t_s'$ denotes the derivative with respect to $b_s$. Here $t_s'=O(b_s^5)$, $H_2(s)$ is $15b_s^4+O(b_s^{10})$, and $H_i(s)=O(|b_s|^{6-i})$ for $2\le i\le6$. If $|b_s|\gg F$ in the sense of a diverging ratio, all higher terms are smaller than the second. Otherwise $H_6(s)$ is a unit, and $F^6$ would have to be of order $r^2$. The leading equation is then impossible at $R$, since $f^6$ has vanishing order six and every other term has higher order there (the ambient perturbation contains $h^4$).

At an ordinary flex the remaining case has $F^3$ of order $r^2$ and $H_3(P)\ne0$. At $R$ the term $f^3h^3$ has vanishing order twelve. To cancel it against the perturbation $A(P)h^4/\xi$ the equation requires $A(P)(R)\ne0$. Use a local trivialization absorbing the square root of $\xi$. The simple zero of $f$ lets us use $f_s/\rho$ as magnified coordinate $l$. Each of the three nearby roots of $h_s$ has bounded $l$, since at such a root the normalized transverse term is $O(r)$ and $H(Q_0)\ne0$. By factoring $h_s$ at these roots, $h_s/\rho$ tends after a subsequence to a cubic $g(l)$ of degree exactly three. The coefficient is nonzero because $(r/F)^3/r$ is bounded above and below by positive constants. The limiting equation is
$$
           H(Pg+Q_0 l)+A(Pg+Q_0 l)+B(Pg+Q_0 l)+D(R)=0.               \tag{6}
$$
For a cubic with leading coefficient $g_3$, the degree-twelve equation reads $H_3 g_3^3 + A(P)(R) g_3^4=0$. Its nonzero root is simple. Degree eleven therefore kills the quadratic coefficient of $g$. Degree nine kills the constant coefficient, since the remaining terms for an odd $g$ have even degree and the same leading derivative is a unit. Thus $D(R)=0$ and $g=l(g_3 l^2+g_1)$.

The point $R$ belongs to a finite set in the constant Fermat coordinates as $c$ varies. Indeed $3R$ represents $\mathcal B$ and $2\mathcal B$ in additive notation represents $2\mathcal H$. Thus $R$ is a six-torsion point relative to a flex. For general $c$ the only such zeros of $D$ are the three base points $w=0$. There $B=0$ and $A$ is a nonzero multiple of $C$. Substituting $z=g_3 l^2+g_1$ in (6) now gives
$$
                 (z-g_1)H(Pz+Q_0)=-g_3\kappa xy\,C(Pz+Q_0).
$$
This contradicts the coprimality in Section 2. This completes the case $F/r\to\infty$ at general $c$.

## 5. The remaining simple zeros

At fixed $c$, the preceding section already bounds the boundary by a finite set unless $P$ varies. Indeed at each fixed $P$ the zero divisor of $h$ then has finite support by Section 2 or is one of the exceptional triples. For varying $P$ the only possible lines at general $P$ are radial at $y=0$, $D=0$. Hence $c^2=-1$. The first term of (5) vanishes simply there for general $P$. The tangent intercept is zero, so its square cannot cancel that simple zero at a repeated root. Thus $h$ has three distinct zeros, the zeros of $y$.

For general $c$, the remaining boundary points must also have simple zeros. At $w=0$ the line is radial and $C(P)=0$, so $J(P)\ne0$ and the same simple-zero argument applies. At $y=0$ we have $b(P)=0$, a contact-six point, and $h$ divides $yw$ by (5). The zeros are consequently among the flexes on these two coordinate lines. Their sum is a three-torsion point and also a two-torsion point because $\mathcal B^2=\mathcal H^2$. It is zero. Thus $\mathcal B=\mathcal H$ and the divisor is a line section. Three distinct zeros cannot mix the two triples since two on one line already determine it. In particular the three nontrivial square-root twists in degree three have no such boundary.

It remains to exclude actual arcs in the untwisted cases. We can take $\xi=1$ and $a,b,d$ linear in $x,y,w$. The following computations use only a local parameter on the elliptic cubic. A subscript on a coefficient of the arc will be suppressed. In each calculation $P=(1,b_0,t)$ in the limit.

### At a zero of $y$

Use $x=1$, $w=w_0+O(y^3)$ with $w_0\ne0$. Take $a=z$ as local coordinate after magnification. More explicitly, invert the coefficient of $y$ in $a$ and call it $\rho$, rescaling the homogenizing coordinate by a unit. Eliminate $y$ in $b,d$ using $a$. Then
$$
 \begin{aligned}
 y&=\lambda+\rho z+o(1)(w-w_0),\\
 b&=B_0 z+g+O(1)(w-w_0),\\
 d&=T_0 z+e+O(1)(w-w_0).
 \end{aligned}                                                       \tag{7}
$$
Here $B_0\to b_0,\ T_0\to t,\ e,\lambda\to0$. The residual coefficients in the last two lines are bounded because $F=O(r)$ and $n_s=O(r^2)$ in the frame of Section 4, where $r$ is comparable to $|\rho|$. Also $w-w_0=O((|\lambda|+|\rho|)^3)$ for bounded $z$. All comparisons of coefficients may be made on bounded $z$ by Taylor expansion.

First consider the exceptional fixed $c$ and general $P$. Then $g\to0$, and $D=O(y^3)$. Let $\epsilon$ be the maximum size of $\rho,\lambda,g,e$. At first order in $\epsilon$, coefficients two and three force $\lambda,\rho=o(\epsilon)$ since the only contributions in those degrees are $w_0^2 z^2\kappa(\lambda+\rho z)$. The fifth coefficient makes $(0,g,e)$ tangent to first order. The same comparison in degrees two and three now gives $\lambda,\rho=o(\epsilon^2)$, since quadratic corrections from $H$ first occur in degree four and mixed terms involving $y$ and an intercept are $o(\epsilon^2)$. Degree four then forces the nonzero limiting tangent to have contact at least three, contrary to general $P$. This proves the fixed-$c$ dimension bound.

For general $c$ we have $b_0=0$ and $g\to g_0$ with $g_0^6=-D(1,0,w_0)\ne0$. Put $s=t^3$, so $s^2+\kappa s+1=0$. Use the maximum size of $B_0,e,\lambda,\rho$. In degrees one through five the linear expression is
$$
 6 g_0^5 B_0 z+3t^2(2s+\kappa)e z^5
 +\kappa\big((1+s)g_0 z^3+s w_0 z^4+w_0^2 z^2\big)(\lambda+\rho z).
$$
Degrees one, two, three and five successively kill all four leading coefficients. This is impossible.

### At a zero of $w$ with $b_0\ne0$

Use $y=1$, $x=x_0+O(w^3)$ with $x_0^3=-j$. Use (7) with $w$ in place of $y$ and $x-x_0$ in place of $w-w_0$. Here $g,e,\lambda\to0$ by radiality. Write $s=t^3=-1$. Let $\epsilon$ be the maximum size of $\rho,\lambda,g,e$. Use $z=\epsilon Z$ and take leading coefficients. At order three, the coefficient of $Z^2$ comes from $\kappa abw$ and forces $\lambda=o(\epsilon)$ because $b_0\ne0$. Indeed $D=O(w^3)$ contributes only a constant at that order. The same comparison forces $\lambda=O(\epsilon^2)$, since for $\epsilon^2\ll|\lambda|\ll\epsilon$ with strict orders the term in $\epsilon^2\lambda$ would dominate.

Denote the limits of $g/\epsilon,e/\epsilon,\lambda/\epsilon^2,\rho/\epsilon$ by $G,E,L,M$. At order four we obtain the identity
$$
        (b_0 Z+G)\big[x_0(Z^3+(tZ+E)^3)+Z(L+MZ)\big]=0 .
$$
The second factor forces $E=L=M=0$. Now return to bounded $z$ in (7). The fifth coefficient at order $\epsilon$ is $6 b_0^5 G$ as all the other first variations in this coefficient have vanished. Thus $G=0$, another contradiction.

### At a zero of $w$ with $b_0=0$

Keep the same coordinates and set $s=t^3$ with $s^2+\kappa s+1=0$. Now take
$$
             \epsilon=\max(|B_0|^{1/2},|g|^{1/3},|e|,|\lambda|^{1/2},|\rho|).
$$
For $z=\epsilon Z$, write the scaled limits of $b,d,w$ after division by $\epsilon^3,\epsilon,\epsilon^2$ as
$$
         V=B Z+G,\qquad T=tZ+E,\qquad W=M Z+L .
$$
This uses $x-x_0=O(\epsilon^6)$. At least one of $B,G,E,M,L$ is nonzero. The coefficient of $w^3$ in $D$ is $D_3=2j/c$. At order six the polynomial in $Z$ is
$$
 Z^6+T^6+\kappa Z^3 T^3+
 \kappa\big[V(Z^3+T^3)x_0+ZT^3W+Z^2 x_0 W^2+ZVW\big]+D_3 W^3 .       \tag{8}
$$

If $M=0$, degree five forces $E=0$. Degrees four and two give
$$
                  (1+s)x_0 B+sL=0,\qquad L(B+x_0 L)=0 .
$$
Since $x_0^6=-1$, the first resultant in the replay rules out $x_0^2(1+s)=s$. Thus $B=L=0$, and degree three gives $G=0$.

For $M\ne0$ use $\rho$ itself as the scale so that $M=1$. Degree five gives $E=-\kappa t/(6s+3\kappa)$. Degree four determines $L$ affinely in $B$ with nonzero slope, independently of $D_3$. Degree three determines $G$ affinely in $D_3,B$. We show that (8) cannot be solved at general $D_3$. Otherwise take a branch over $D_3=\infty$ on a curve dominating this parameter. If $B$ has a pole, the term $D_3L^3$ dominates both $E^6$ and $\kappa G E^3 x_0$ in the constant coefficient. Hence $B,L$ are bounded and $G/D_3$ tends to $-1/(\kappa x_0(1+s))$. Divide by $D_3$ and write $l$ for the limiting value of $L$. The result is
$$
             (1+s)(Z+l)^3=Z^3+(tZ+E)^3+Z(Z+l)/x_0.
$$
Comparing the quadratic and constant coefficients, with $N=6s+3\kappa$, gives
$$
              (N-3\kappa s x_0)^3+27\kappa^3 s x_0^3(1+s)^2=0 .
$$
The second resultant in the replay proves this incompatible with $s^2+\kappa s+1=0$ and $x_0^6=-1$. This excludes the last general-$c$ boundary and proves the stated bound.

## Replay

From the repository root, run

~~~sh
python research/cyclic-triple-residual/cyclic_twisted_limits.py
~~~

The checks use exact rational polynomial identities, including the coefficient of every mixed term. The boundary arguments and the passage from the dimension bound to the absence of a two-parameter family in this chart are mathematical arguments.

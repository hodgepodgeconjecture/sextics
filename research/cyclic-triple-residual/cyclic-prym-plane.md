# A single rank-one relation on the arithmetic plane

Over $K=\mathbb C(\alpha,\beta)$ it suffices to find **one** rational primitive for
$$
 \boxed{\quad \frac{9AE-BC}{a+1/4}\,
             \frac{dr\wedge dc\wedge dd\wedge da}
                  {[a^2(a+1/4)\Delta^5]^{1/6}} .\quad}                 \tag{1}
$$
The simple numerator here comes from $T^3w^3$. The four independent variables are $r,c,d,a$. The letters $A,B,C,E$ in this note denote coefficients of a cubic. The [protected source](../../data/cyclic-triple-residual/instance.rec) remains $u^3x^3$ at $(\alpha,\beta)=(5/7,0)$. A primitive at this single parameter value for (1) would **not** by itself establish the desired result.

More generally the test below works for any nonzero combination over $K$ of the 41 first-layer labels in the [simplicity argument](cyclic-two-parameter-simplicity.md). There is no restriction on rational poles. This is a mathematical proof for review with [symbolic checks](cyclic_prym_plane.py), prepared with OpenAI Codex assistance. The generic primitive and the protected certificate remain open.

## The data and the test

Use $(u,v,T,x,y,w)$ in record order and write $F=F_0+\alpha S+\beta B_{\rm plane}$ with exactly the two velocities of the [arithmetic plane](cyclic-two-parameter-simplicity.md). Put $v=1$, $u=rw^2$, $x=cw^3$, $y=dw^3$, $s=w^6$. Then
$$
\begin{aligned}
 F&=T^6+L T^3+M,\\
 L&=\beta+\{\alpha(r^3+rd+cd)+\beta c^2\}s,\\
 M&=1+(1+\beta rc)s+
 [r^6+\alpha(r^3cd+r^2cd+rd^3)-\beta(c^3+c^4+r^2cd)]s^2+(c^6+d^6)s^3,\\
 P&=M+aL^2=A s^3+B s^2+C s+E,\qquad \Delta=\operatorname{disc}_s P,\\
 f&=a^2(a+1/4)\Delta^5,\qquad Y^6=f .
\end{aligned}
$$
If $R=R_0+R_1s+R_2s^2$ put
$$
 \mathcal H_P(R)=2(B^2-3AC)R_0+(9AE-BC)R_1+2(C^2-3BE)R_2 .
$$
Write $\partial_U$ for changing $P$ by $U$ while holding $R$ fixed. Use
$$
 \mathcal D_P(R,U)=\partial_U\mathcal H_P(R)
                -\tfrac56\mathcal H_P(R)\,\partial_U\Delta/\Delta.
$$

For a first-layer numerator $N$ write
$$
 w^3 N(rw^2,1,T,cw^3,dw^3,w)=U(s)+J(s)T^3 .
$$
The factor $w^3$ is essential. The Jacobian gives $w^8dw=w^3ds/6$ after the base differentials are wedged in. The $33$ labels without $T$ give $U$ of powers $1,2,3$ with counts $2,18,13$. The other eight give $J$ of powers $1,2$ with counts $4,4$. For instance $u^3x^3$ gives $U=r^3c^3s^3$, and $T^3w^3$ gives $J=s$.

**Transfer.** Exactness at the generic point of the projective double-pole residue for $N$ is equivalent to solvability of
$$
 \sum_{i=r,c,d,a}\left(\partial_i H_i-\frac{\partial_i f}{6f}H_i\right)
 =\mathcal D_P(L,U)-\frac{\mathcal H_P(J)}{12(a+1/4)},\qquad
 H_i\in K(r,c,d,a).                                                   \tag{2}
$$
All spatial derivatives are over $K$. A finite extension of the constants is allowed with the same trace descent as in the simplicity argument. For $J=s$ the common factor $-1/12$ is immaterial, giving (1). Another choice $T^3x^3$ gives the numerator $2c^3(C^2-3BE)$ in (1).

The [residue and homogeneous reconstruction](cyclic-quartic-pairs.md#why-field-exactness-is-the-required-test) applies in characteristic zero over $K$. Thus (2) for a nonzero combination of the 41 labels gives a nonzero generic relation of the [simplicity theorem](cyclic-two-parameter-simplicity.md). That theorem first generates the protected source on the plane and then specializes. These steps use only the original sextic family. The auxiliary equation does not change the target.

## Two finite traces in invariant coordinates

Work first over the coefficient field at the generic point of $(r,c,d)$. The [explicit trace formulas](cyclic-prym-traces.md) apply to $L=\ell s$, $M=1+s+ms^2+ns^3$. In this normalization
$$
 p=m+a\ell^2,\qquad b=m-\ell^2/4,\qquad
 (p-b)(m-p)^2=\ell^6 a^2(a+1/4),\qquad y_{\rm old}=\ell Y .
$$
In particular $dp/y_{\rm old}=\ell\,da/Y$ as relative forms. For affine $g=g_0+g_1s$ put
$$
 \eta_g=g\,ds/F_T,\qquad
 \xi_g=\mathcal H_P(Lg)\,da/Y .
$$
The last numerator is $\ell[(9n-p)g_0+2(1-3p)g_1]$. Thus the two pullback and trace maps give exactly
$$
 \mathcal T_R\eta_g=(\rho/6)\xi_g,\qquad
 \mathcal T_P\xi_g=(36/\rho)\eta_g,\qquad \rho^6=-432.                \tag{3}
$$

The same formulas hold for arbitrary affine $L$ and cubic $M$ on the open where the following normalization and the finite traces are defined. Take $s_0$ the root of $L$, $\tau^6=M(s_0)$, $q=M(s_0)/M'(s_0)$ and put
$$
 s=s_0+q t,\qquad T=\tau W,\qquad
 L'=\tau^{-3} L,\quad M'_{\rm norm}=\tau^{-6}M,\quad
 P'_{\rm norm}=\tau^{-6}P
$$
with the affine substitution understood. This gives the normalized model. Below, primes on a polynomial in a root sum mean ordinary differentiation. The moment identity
$$
 \mathcal H_P(R)=\Delta\sum_{P(\sigma)=0}\frac{R(\sigma)}{P'(\sigma)^2}
$$
follows from $\Delta/P'(\sigma)^2=A^2(\sigma'-\sigma'')^2$ with the other two roots and Vieta. Thus the normalized discriminant is $q^6\tau^{-24}\Delta$ and the normalized moment for $L'g(s_0+qt)$ is $q^4\tau^{-15}\mathcal H_P(Lg)$. Choose $Y_{\rm norm}=q^5\tau^{-20}Y$. Both $\eta_g$ and $\xi_g$ are $q\tau^{-5}$ times their normalized versions. In particular the constants in (3) are unchanged. This computation transports the trace identities before testing absolute exactness.

The open conditions hold at the generic point used here. At $(5/7,0)$ this normalization can be the identity and the parameter map to $(\ell,m,n)$ is dominant by the Jacobian $360/49$ at $(r,c,d)=(1,1,1)$ in the [original check](cyclic_prym.py). All the required nonvanishings and the dominance therefore persist over $K$, choosing the root $\tau$ near $1$ if needed. The simple branch at $a=-1/4$ gives geometric integrality of the sixth-root curve over the base field. We use no claim about singular fibers at the excluded parameters.

## The first variation with a quadratic term

Vary the fiber equation by $\epsilon(U+JT^3)$, where $\epsilon^2=0$. This is a calculation of the double-pole residue. In the normal coordinate $F$, with $s$ fixed, that residue has coefficient
$$
 \frac{1}{F_T}\partial_T\left(\frac{U+JT^3}{F_T}\right)
 =-\partial_\epsilon(1/F_{\epsilon,T})\big|_0
$$
where the last expression follows the implicit root of $F_\epsilon=0$. The sign and the common factor $1/6$ from the volume will be dropped on both sides. A variation with quadratic $J$ need not stay in the cubic model to all orders. Only its first jet is needed.

Write $L=L_0+L_1s$. Put $h=-2J_2/L_1$, $b_t=1+\epsilon h t$ and make the change
$$
 s=t/b_t,\qquad T=W/b_t^{1/2}.
$$
Multiply $F_\epsilon$ by $b_t^3$. The coefficient of $W^3$ becomes the affine polynomial
$$
 L(t)+\epsilon[J(t)+ht(3L(t)/2-t L'(t))] .
$$
Indeed its quadratic coefficient vanishes. The constant part
$$
 M(t)+\epsilon[U(t)+ht(3M(t)-t M'(t))]
$$
is still cubic. The differential satisfies
$$
 ds/F_{\epsilon,T}=b_t^{1/2}\,dt/\partial_W(b_t^3 F_\epsilon) .
$$
Here $b_t^{1/2}=1+\epsilon ht/2$ is affine, so both terms are covered by (3).

At fixed $a$, let $P_\epsilon=P+\epsilon(U+2aLJ)$. The transformed cubic is $b_t^3P_\epsilon(t/b_t)$. Its discriminant does not change under this determinant-one substitution. This also follows by multiplying out the root differences. At each transformed root the derivative of the cubic is $b_t$ times the old derivative, while the numerator $L_{\rm new} b_t^{1/2}$ is $b_t^2(L+\epsilon J)$ at the old root. The moment is therefore exactly $\mathcal H_{P_\epsilon}(L+\epsilon J)$. In particular omitting the factor $b_t^{1/2}$ in the differential would corrupt this calculation.

## Differentiating and reducing

The two finite trace identities can be differentiated in the first-order family. All simple roots and units used in the trace algebras lift uniquely once their reductions are specified. Equivalently, vary the normalized coefficients and affine differential along any regular arc with this first jet and differentiate at zero. At the central fiber the normalizations and the two trace maps are the same for every label. Changing a lift of the derivative on a relative differential $G\,dt$ adds the relative exact differential of $G$ times the change of velocity of $t$, by the product rule. This is the [change-of-lift calculation](cyclic-prym-traces.md#absolute-exactness-and-the-protected-density) and applies also to the infinitesimal change of fiber coordinate above. Thus the two derivatives correspond in both directions modulo relative exact differentials.

At fixed $a$ the derivative of $\xi_1$ has coefficient in $da/Y$
$$
 \mathcal H_P(J)+\mathcal D_P(L,U)+2a\mathcal D_P(L,LJ).
$$
A product identity makes the derivative exchange transparent. Set
$$
 H=(B^2-3AC)s^2+(BC-9AE)s+C^2-3BE,\qquad
 W=H(2P'H-3PH').
$$
For $\deg R\le2,\ \deg V\le3$ write $RV=\sum v_k s^k$. Then
$$
 6\Delta\,\mathcal D_P(R,V)
   =-20\sum_{k=0}^5 \frac{(-1)^k}{\binom5k}\,v_k\,[s^{5-k}]W .
$$
Indeed both sides are bilinear. Substituting $(R,V)=(s^i,s^j)$ in the definition on the left and expanding gives the coefficients of $W$ in descending order multiplied by $-20,4,-2,2,-4,20$, indexed by $i+j$. The replay checks all twelve polynomial identities over $\mathbb Q$. Hence
$$
                \mathcal D_P(L,LJ)=\mathcal D_P(J,L^2)
$$
because the products agree. Subtract the exact relative differential of $2a\mathcal H_P(J)/Y$. The surviving factor on $\mathcal H_P(J)$ is
$$
 1-2+\frac{2a}{6}\left(\frac2a+\frac1{a+1/4}\right)
 =-\frac1{12(a+1/4)} .
$$
This gives the right side of (2).

Finally wedge with $dr\wedge dc\wedge dd$. All relative exact errors become absolutely exact. Pullback and trace on each finite field factor preserve absolute exactness, also for primitives with arbitrary rational poles. This applies in both directions of (3) and to descent from adjoining $\tau$. Projection to the character of $1/Y$ gives the four coefficients $H_i/Y$ of a primitive three-form in the signed omitted-coordinate basis, hence (2). The order-six quotient and its inverse trace work as in the [fixed calculation](cyclic-prym-traces.md).

At the protected member the $n$-direction from $U=r^3c^3s^3$ gives
$$
 \mathcal D_P(L,U)=r^3c^3\ell
 \left(9-\frac{5(9n-p)\,\partial_n\Delta}{6\Delta}\right).
$$
This agrees with the earlier derivative before the integration by parts in $p$. In particular no factor of $\ell$ is missing from the change $p=m+a\ell^2$.

## Replay

From the repository root run

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_plane.py
~~~

The replay uses the label and velocity data of the [arithmetic-plane program](cyclic_two_parameter_simplicity.py). It checks the member, all 41 densities, the three cubic moments, the affine and first-order transformations, the twelve quintic identities, the integration by parts and the fixed-member comparison. The finite trace and simplicity arguments are separate inputs.

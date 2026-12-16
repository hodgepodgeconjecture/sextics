# Degree three with a moving simple pole

**Result on the two parameters.** A degree-three solution of [the lift equation](cyclic-twisted-sections.md#varying-the-ratios) with a single simple pole cannot exist at a general pair $(c,R)$ on the exact member. This addresses the dominance test of the [degree-two argument](cyclic-twisted-pole.md) without an involution. The [exceptional fiber calculation](cyclic-twisted-fibers.md) then bounds the full dimension by one. The key here is a degeneration in characteristic zero. A bounded limit would require a moving plane cubic with excessive contact. An unbounded one forces a degree-six function, or one of lower degree, with too much ramification.

## 1. The scaling

Use the notation of [equation (1)](cyclic-twisted-pole.md#1-the-three-dimension-tests) with $\deg\mathcal B=3$. The divisor of $\xi$ is $Z-R$ with $Z$ a single zero of $D$. On the constant cubic $X^3+Y^3+W^3=0$ let $\mathcal W$ denote the three flexes on $W=0$, and take an origin among them.

Suppose the pair $(c,R)$ is general and a solution exists. Keep $R$ general and fixed in these coordinates and take
$$
                 c=\epsilon^{-3},\qquad
             (x,y,w)=(\epsilon X,\epsilon Y/m,W),\quad m^3=j .
$$
This scales the last triple by a common factor relative to the previous convention. Scale the first triple accordingly. Work along a Puiseux branch, possible after finite extension by taking a closed point over the generic field. The choices are algebraic over the general $R$, so their specializations below can also be considered over that field. One may take orders in the branch parameter or use absolute sizes after choosing a general complex $R$.

The section $D$ tends to $W^6$. Every choice of $Z$ tends to some $Z_0\in\mathcal W$. The bundles $\mathcal B$ extend, with limit $\mathcal B_0$ of sum $b_0$ satisfying $2b_0=R-Z_0$ in the elliptic group. Normalize $\xi$ by a scalar to have no vertical divisor, obtaining $\xi_0$ with divisor $Z_0-R$. Set
$$
 Q=W^2/\xi_0,\qquad G=YW/(m\xi_0),\qquad
 \operatorname{div}Q=2A+2B+Z_0+R,\quad
 \{A,B,Z_0\}=\mathcal W .
$$
Both $Q,G$ are regular sections of $\mathcal B_0^2$. Every nonzero $h\in H^0(\mathcal B_0)$ has a zero outside the three coordinate triples and $R$. Indeed otherwise $b_0$ would be a flex plus an integer multiple of $R$, contradicting $2b_0=R-Z_0$ for general $R$.

In the divided equation $L\to Q^3$, $g/\epsilon\to G$, and $f,i,k$ are respectively $O(\epsilon^2),O(\epsilon^2),O(\epsilon^3)$. These estimates hold away from the limiting zero and pole, or globally after clearing denominators. They do not assume that the principal parts converge uniformly near $Z_0$.

## 2. Bounded coefficients

Take bases of sections extending over the limit. If the affine triple stays bounded its limit $V$ satisfies
$$
                         H(V)=-Q^3.                                  \tag{1}
$$
There is no such triple for general $R$.

* If the span has dimension one, the simple zero of $Q$ at $R$ contradicts divisibility of the orders by six.
* In dimension two remove the common divisor and map to a line. The fiber through $R$ is supported on $\mathcal W\cup\{R\}$ because $H$ vanishes there, and the common divisor misses $R$. There must be another intersection of that line with $H=0$, since a single root of multiplicity six cannot give order three at $R$. Its fiber is supported on $\mathcal W$. Equating the two divisor classes contradicts generality of $R$.
* In dimension three the complete series embeds the elliptic curve as a smooth plane cubic. Its intersection with the **fixed** smooth plane sextic $H=0$ consists of four points with multiplicities $6,6,3,3$. Such cubics cannot move. Indeed differentiate a family of cubic equations and restrict to the plane sextic. A moving zero of order $n$ imposes vanishing to order at least $n-1$ on this derivative. The derivative restricted to the cubic has at least the same vanishing there, since the two smooth curves agree modulo the $n$th power of a local parameter. This demands $14$ zeros in degree $9$. Thus the derivative is a scalar multiple of the cubic, ruling out a nonconstant family in characteristic zero. For a fixed image there are only finitely many possible markings here. The image of a fixed flex of $\mathcal W$ must be one of the four points, and isomorphisms of elliptic curves with a specified image of one point form a finite set. This would leave finitely many $R$.

## 3. An unbounded arc must approach a point of contact six

Multiply the affine triple by $\rho\to0$ to obtain a nonzero limit. It is $P h$, since it maps into $H=0$ after cancellation. Use the moving tangent frame of the [pole-free proof](cyclic-twisted-limits.md#4-repeated-roots-in-the-nine-coefficient-system) for the normalized triple
$$
         V_s=P_s h_s+Q_s f_s+N_s n_s,\qquad
         h_s\to h,\quad f_s,n_s\to0 .
$$
Here $Q_s$ denotes a tangent vector, distinct from the section $Q$. Any nonzero leading section of $f_s$ is independent of $h$. Choose $H(Q_0)\ne0$ by adding a multiple of $P_s$. Let $r=|\rho|$, $F=\|f_s\|$, $H_i(s)=[z^{6-i}]H(P_s z+Q_s)$ and
$$
                    M=\max(r^2|\epsilon|,r^6).
$$
Then
$$
                 \|n_s\|=O(M),\qquad |H_i(s)|F^i=O(M)
                                  \quad (2\le i\le6).               \tag{2}
$$
Indeed the perturbation is $O(M)$ on a fixed open away from the limiting poles. The transverse linear term is a unit times $h_s^5 n_s$. First bound $n_s$ by the maximum of $M$ and the higher tangent terms, absorbing the higher terms in $n_s$. If that maximum dominates $M$ strictly, divide through by it. With $f_*$ the leading tangent section, the sum of the surviving $h^{6-i} f_*^i$ terms is divisible by $h^5$. At any zero of $h$ of higher order than $f_*$ the largest surviving $i$ gives the unique smallest order, so $i\operatorname{ord}f_*\ge(i-1)\operatorname{ord}h$. Even $i=2$ forces a common divisor of length at least two and hence proportionality in degree three, a contradiction. The limiting identities on the open extend as meromorphic identities. The norms may be taken by evaluations away from the excluded points, since the regular section spaces admit bases through the limit.

Fix a zero $T$ of $h$ off the coordinate triples and $R$. In a local frame take a nearby root of $h_s$ as center. Rescale the local coordinate so $h_s/\rho$ tends to a **nonconstant polynomial** $p(z)$ on bounded disks. To do this, for multiplicity $e$ write the Taylor coefficients at the center as $a_i$, with $a_e$ a unit. Use radius $\min_{1\le i\le e,\ a_i\ne0}(r/|a_i|)^{1/i}$. The higher terms disappear. Pass to limiting coefficients after a base change or subsequence.

Then $n_s/\rho\to0$ by (2). Also $f_s/\rho$ is bounded on each bounded disk, since otherwise dividing the equation by its sixth power gives $H(Q_0)=0$. It too limits to a polynomial $q(z)$, by the same Taylor bounds for the terms beyond degree $e$. Thus
$$
                       H(Pp(z)+Q_0q(z))=-Q(T)^3\ne0 .
$$
Every binary linear factor on the left evaluates to a nonzero constant. Two distinct factors would force $p$ constant. Consequently the tangent has contact six. By [the flex calculation](cyclic-twisted-limits.md#2-lines-in-a-fixed-direction-of-the-last-three-coordinates), $P=(1,0,t)$, $J(P)\ne0$. Take $P_s=(1,b_s,t_s)$ and $Q_s=(0,1,dt_s/db_s)$ from now on. The estimate (2) holds for this frame too.

## 4. The fourth-order condition

If $r^4/|\epsilon|\to0$, the limiting perturbation after division by $\rho^2\epsilon$ is $\kappa J(P)G h^4$. Its order at $T$ is exactly $4e$. The transverse term vanishes to order at least $5e$.

At a nearby zero of $h_s$ the affine tangent component $f_s/\rho$ must be bounded away from zero and infinity since $Q(T)\ne0$. Thus $F$ is at least of order $r$.

* Suppose $F/r\to\infty$. Its leading section $f_*$ vanishes at $T$. If $|b_s|/F\to\infty$, only the second tangent term can survive. Indeed $H_2(s)\sim15 b_s^4$ and $H_i(s)=O(|b_s|^{6-i})$ for $i\ge3$. Its order at $T$ would be strictly greater than $4e$. If $b_s=O(F)$, the sixth term must survive since otherwise all tangent terms vanish in the limit. The order of $f_*$ at $T$ must be less than $e$ to cancel the perturbation. Hence the sixth term has strictly smallest order among the surviving tangent terms. This requires $6\operatorname{ord}_T f_*=4e$. The sole possibility is $e=3$ and $\operatorname{ord}_T f_*=2$, again impossible by independence.
* Suppose $F$ is of order $r$. The limit $f_*=\lim f_s/\rho$ is nonzero at $T$. For a tangent term to survive we need $|b_s|/r\to\infty$ and $|b_s|^4$ of order $|\epsilon|$ by the same second coefficient estimate. Work near $T$ **modulo $h_s^4$**. In the tangent expansion the term $H_3(s) h_s^3 f_s^3$ has coefficient $H_3(s)\sim20 b_s^3$. Divide by $b_s^3\rho^3$. All higher index terms tend to zero. Terms involving $n_s$ are negligible since $\|n_s\|=O(r^2|b_s|^4)$. The pure quartic perturbation at $P_sh_s$ vanishes modulo $h_s^4$ and its correction is $O(r^3|\epsilon|)$. The remaining terms are $O(r^4|\epsilon|^2+r^6)$. Thus $20 h^3 f_*^3$ would vanish modulo $h^4$, impossible at $T$. The reduction here is continuous, for instance by taking remainders by the fourth power of the monic Weierstrass polynomial at the cluster of $e$ zeros.

We have proved $|\epsilon|=O(r^4)$. Now (2) gives $F=O(r)$, and the same evaluation at $T$ gives $F$ of order $r$. The second coefficient estimate forces $b_s=O(r)$. Thus in the original affine triple the middle coordinate is bounded and has a limiting section $b$ of $\mathcal B_0$. Use $N_s=(0,0,1)$ in this chart. The expression $a^6+d^6+\kappa a^3d^3$ in the affine coordinates has limiting section divisible by $h^4$. Indeed $t_s-t=O(r^6)$, $dt_s/db_s=O(r^5)$ and $n_s=O(r^6)$, so $d-ta=O(r^5)$ in the affine triple, with $\rho a\to h$. Its limit after substitution in the binary sextic is therefore divisible even by $h^5$. The scaled quartic perturbation has limit divisible by $h^4$, since $G$ is regular. We obtain the necessary condition
$$
                              h^4\mid b^6+Q^3 .                    \tag{3}
$$

## 5. Ramification contradicts (3)

Set $p=b^2/Q$. It is nonconstant by the two simple zeros of $Q$ and $b(T)\ne0$. Its degree $d$ is at most six. A zero of $h$ outside the support of $Q$, with multiplicity $e'$, forces $p$ to take a cube root of $-1$ with ramification index at least $4e'$. Thus all such zeros are simple, and $d\ge4$ since at least one exists. A simple zero of $Q$ cannot be a zero of $h$, since the order of $b^6+Q^3$ there is at most three. At $A$ or $B$ a zero of $h$ forces $b$ to vanish, lowering $d$ by two. So at most one of $A,B$ occurs.

If $n$ is the number of zeros of $h$ outside $Q$, the ramification there contributes at least $3n$. The zeros of $p$ have at most three distinct points, and its poles at most four. For $n=3$ this gives at least $9+(d-3)+(d-4)>2d$, contradicting Riemann–Hurwitz. For $n=2$ there has been a cancellation at one double zero, say $A$, so $d=4$. There are at most two distinct zeros of $p$ and at most three distinct poles. This gives $6+2+1>8$.

For $n=1$ the divisor of $h$ is $2A+T$ up to exchanging $A,B$. Again $d=4$. The fiber through $T$ consists of $4T$ and the poles have divisor $\operatorname{div} Q-2A$. Thus the elliptic group gives
$$
                   4(b_0-2A)=2b_0-2A,\qquad 2b_0=6A=0 ,
$$
contrary to $2b_0=R-Z_0$ for general $R$. This finishes the dominance test.

## Replay

~~~sh
python research/cyclic-triple-residual/cyclic_twisted_cubic.py
~~~

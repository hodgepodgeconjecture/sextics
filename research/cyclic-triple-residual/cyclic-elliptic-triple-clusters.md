# The double cluster when both fibers are branched

**Result for review.** Under the [both-branched hypotheses](cyclic-elliptic-triple-both.md) on the [fixed sextic](../../data/cyclic-triple-residual/instance.rec), the [earlier double and simple pattern](cyclic-elliptic-triple-early.md) has **no characteristic-zero lift**. The result allows arbitrary coefficient ramification. We also exclude a later separation into a double and a simple cluster under the precise hypotheses below. The [replay](cyclic_elliptic_triple_clusters.py) checks the polynomial comparisons. The valuation argument is given here.

## 1. Data at separation

Use $e=5,\ \nu(e)=1$ and the centered coordinate and frame of the both-branched calculation. Orders of sections at a weight refer to the minimum of coefficient order plus index times weight. Use two numbers $p,b$ with
$$
                      0<p\le b<2p,\qquad b<2/5.
$$
At weight $b$ on $z$, suppose $q,u,B$ have orders $3b,4b+p,b+p$ and initial polynomials
$$
                  Q,\quad QT,\quad VT,\qquad V=\bar v(P)\ne0 .
$$
Use compatible scales for these expressions. Assume $Q$ has distinct double and simple roots $a,f$, respectively, $T(a)=0$, and $eA$ has strictly greater order than $4b+p$. The alternatives we treat are

1. $p=b<1/3$, $T$ monic quadratic. If $T(f)\ne0$, require $b>1/4$ and the initial of $eA$ at order $1+2b$ to be quadratic with distinct roots $a,f$.
2. $1/5<p<b<(1-p)/2$, $T$ linear and nonconstant, and the same quadratic initial of $eA$ at order $1+2b$.

The first alternative includes the entire earlier double and simple case. In particular the extra condition when $T(f)\ne0$ comes from the [three coefficient equations](cyclic-elliptic-triple-early.md#3-multiplicities).

Choose a center in the double cluster where $q_1=0$, using the simple root of the derivative of the scaled cubic at $a$. Write $z_s$ for the simple root of $q$ itself. The distance in valuation units between these centers is $b$. At the double center $\nu(q_2)=b$. Put $s=\nu(A_1)$ there. If $T(f)\ne0$, then $s=b$. In all cases $s>b$ implies $\bar A_1=0$ at the original point and $\bar A_2\ne0$ by the [odd equation](cyclic-elliptic-triple-both.md#3-the-reduced-cover). We use the original local frame throughout.

## 2. Comparisons inside the double cluster

Give the centered variable weight $\lambda>b$. Set
$$
 r=b+2\lambda,\qquad
 k=\begin{cases}
     p+\lambda & T'(a)\ne0,\\
     \min(\nu(B_1)+\lambda,2\lambda)&T'(a)=0,
 \end{cases}\qquad h=r+k,\qquad \tau=2k-r .
$$
In the second case $p=b>1/4$, $\nu(B_1)>b$ and $B_2$ is a unit. Require weights at least $r,h,k,h$ on $q,u,B,eA$ respectively. Increase $\lambda$ as far as these bounds allow, subject to the following caps.

* For $s\le b$ stop no later than $\lambda+k=1+s-b$, the order at which the linear term of $eA$ would enter. Thus $\lambda\le(1+s-b-p)/2\le1/2$.
* For $s>b$ we have $p=b$, $T$ simple at both roots. Stop no later than $\lambda=1/3$. Impose the same four bounds also at $z_s$ with variable weight $2\lambda-b$. Here $h=2b+3\lambda$.

There is room to increase past $b$. This follows at the double center from $Q,T$ and the strict bound for $eA$. When $T$ has a double zero use the order-four zero of $QT$ and the order-two zero of $T$. At the simple center in the second case $QT$ vanishes twice and $T$ once. All bounds vary continuously and only finitely many coefficients can limit them.

On the double disk write $Q_1,U,M$ for the new initials. Thus $Q_1$ is centered of degree two, $U$ has degree at most three for $T'(a)\ne0$ and at most four otherwise. In the latter case the fourth coefficient of $u$ has order $b$ by the previous initial. On the simple disk when imposed, $Q_1$ is linear and $U$ at most linear. For example the term with index two in $u$ there has order at least $3b+2(2\lambda-b)>h$. We have $k<1,\ k<r<2k$ and $\tau>0$.

We give the consequences of the quotient estimates of Section 3. At the ordinary comparison, $U=Q_1 T_1,\ M=VT_1$. Then $T_1$ is linear with nonzero slope on the double disk when $T'(a)\ne0$, and has degree at most two otherwise. On the simple disk it is constant. The initial $L_0$ of $eA$ at weight $h$ is zero on every disk used. Indeed
$$
                    (U+L_0)^3=\text{constant}\pmod{Q_1^3}.
$$
Here $L_0$ has degree at most one on the double disk, and is constant when $s>b$, since $1+b+\lambda>1+2b\ge h$ in that case. If the constant is nonzero, differentiating on the double disk forces $Q_1^2\mid (U+L_0)'$. This derivative has degree at most three, so vanishes. A constant $U+L_0$ is impossible since $U$ has degree at least two. Indeed $M$ has a nonzero linear or quadratic coefficient by the definition of $k$. The zero constant implies $Q_1\mid L_0$, as claimed. The simple disk uses the same zero constant.

Now give the scaled $q$ extra weight $\gamma$ equal to the smallest of

* $\tau$,
* the excess of the weight of $eA$ over $h$ on the disk or disks used,
* $1+2b-h$ if $s>b$.

If $s>b$ and $h=1+2b$, the vanishing of $L_0$ at both centers already contradicts their difference, whose order is exactly $1+2b$ by $\bar A_2\ne0$ and $s>b$. In every other case $\gamma>0$. Write $H=h+\gamma$. For $s\le b$ we have $H\le1+s+\lambda$. In particular
$$
                          3H<5+\lambda ,
$$
since $3s+2\lambda\le1+4s-b-p\le1+3b-p<2$. For $s>b$ we have $3H\le3+6b<5$.

Use the [extra weight construction](cyclic-elliptic-triple-early.md#2-giving-an-extra-weight-to-the-cubic), with variable $Y$ representing $q$ divided by the scale of order $r+\gamma$. The initial of $u$ at order $H$ is $T_1Y+R$. Here $R=0$ if $\gamma<\tau$, and $R=-VT_1^3\bmod Q_1$ at equality, choosing compatible scales as in Section 3. The initial $L$ of $eA$ is at most linear, or constant on both disks for $s>b$. The necessary equation is
$$
          (T_1Y+R)^3+3(T_1Y+R+L)^3=\text{constant}\pmod{Y^3,Q_1}.     \tag{1}
$$

## 3. Justifying the quotient estimates

This section treats the ordinary comparison as well, by using $\gamma=0,H=h$ there. For the extra comparison assume the remainder bound obtained at the ordinary comparison. Divide $\Psi$ by $v^5$ near $P$ and take the **global local quotient**, meaning Weierstrass quotient by all three zeros of $q$ near $P$, with degree below three for the remainder. This convention keeps $cq$ in $C=cq+du+E$ exactly scalar after division. In particular we must control what the separated simple root contributes on the double disk.

### Terms with a factor of q

The terms through weight $3H$ after division coming from the specialization at $C=0$ with an explicit factor of $q$ are
$$
        v^{-5}\big(q^3(vu-Bq)+v^2\phi(u,eA)\big),
        \qquad \phi(X,L)=X^3+3(X+L)^3 .                               \tag{2}
$$
Use $R_q=r+\gamma$, so $H=R_q+k$ and $k<R_q\le2k$. The replay checks the weight triangle with vertices $(k,R_q)=(0,0),(1,1),(1,2)$. The linear lower bounds for discarded terms are strict in the interior. On the edge $R_q=2k$ they are also strict for $0<k<1$ by the explicit terms, or by testing the midpoint. The coefficient changes from replacing $j,K^3$ by their residues gain one, exceeding $2k-R_q$. Mixed terms containing $eC$ are strict since $\nu(C)>3$. The pure $v$ difference after division by $v^5$ gives $-21C$ plus terms globally of order at least seven. The remaining pure $q$ term $e^5 B^6$ times a unit has quotient of global order at least five, and variation on the double disk of order at least $5+\lambda$.

### The complementary section

We may use $\nu(E)>13/3$ and, if $\nu(c)\ge4$, $\nu(d)\ge\min(5,\nu(E))$. For the strict first estimate, in the [single-mark argument](cyclic-elliptic-triple-single.md#4-necessary-vanishing-at-a-branched-infinity-point) on every disk of weight one for $q$, $u$ has order at least one and in fact strictly greater. At equality the term $-v^2qu^3$ would be alone at weight four, since $A$ vanishes on reduction and $\nu(c)>3,\nu(d)>4,\nu(E)\ge13/3$. Thus the pure differences modulo $q$ have weight strictly greater than five there since $B$ also vanishes on reduction. The [remainder bound](cyclic-elliptic-triple-single.md#1-estimates-on-disks) loses at most $2/3$ and the term from $du$ has order greater than $4+1/3$ on restriction. This gives the strict estimate. The [second infinity comparison](cyclic-elliptic-triple-branched.md#2-recovering-the-linear-coefficient-at-infinity) now works because $\nu(E)+2w>6w-1$ throughout $1\le w\le4/3$.

Put $n=\min(3H,\nu(c),5)$, $m=\min(\nu(u(z_s)),1+\nu(A(z_s)))$. We have $m>2b$. Also
$$
                5(1+\nu(A(z_s)))-3b>3H.                             \tag{3}
$$
For $s\le b$ use $1+\nu(A(z_s))\ge\min(H,1+s+b)$ by translation from the double center. For $s>b$ use the imposed simple-disk bound, including the bound at extra weight on $eA$.

Write $P_2$ for the monic quadratic at the double cluster. The pure $u$ terms after division by $v^5$ are integral sums with at least five factors of $u,eA$. For their sum $f$, its remainder modulo $P_2$ has centered coefficients of orders at least $5H,5H-\lambda$. Indeed the scaled $q$ on this disk is a unit times the scaled $P_2$, and the constant coefficient in division in powers of the scaled $q$ gives these bounds even at extra weight. The full remainder is
$$
      R_2+\xi P_2,\quad R_2=f\bmod P_2,\quad
      \xi=(f(z_s)-R_2(z_s))/P_2(z_s).
$$
Hence $\nu(\xi)\ge\min(5m-2b,5H-\lambda-b)$. The same estimates apply with an integral unit multiplying the pure terms. Restricting $C$ modulo $q$ using the unit in its pure difference, and at infinity as before, gives for some $\epsilon>0$
$$
           \nu(E)\ge\min(5,5m-2b,5H-\lambda-b,\nu(d)+\epsilon).
$$
The positive gain on $du$ uses just divisibility of the reduction of $u$ by $q$ near $P$.

We claim
$$
          \nu(E),\nu(d)\ge n\quad\text{strict if }n<5,\qquad
                         5m-3b>\min(3H,\nu(c)).                     \tag{4}
$$
For the first assertion a failure would force $5m-2b\le\nu(E)\le n$ by the previous inequalities. For the second, after the first, a failure gives $5m-3b\le\min(3H,\nu(c))$. In either case $m=\nu(u(z_s))<1+\nu(A(z_s))$ by (3), and
$$
          3m<\min(3H,5,\nu(c),\nu(d),\nu(E),4+5(p+b)).
$$
Indeed $m>2b$ and $3m\le3(3H+3b)/5<3(5+\lambda+3b)/5$. In the first case also use $\nu(d)\ge\min(5,\nu(E))$ if $\nu(c)\ge4$.

Evaluate the quotient at $z_s$. The pure $u$ quotient there has order at least
$$
                \min(4m-2b,5H-\lambda-2b,5m-3b)>3m
$$
by differentiating $f-R_2-\xi P_2$ and dividing by $q'(z_s)$ of order $2b$. The term $e^4 B(z_s)^5$ has order at least $4+5(p+b)$. Thus the cubic in $u(z_s)$ would be alone, proving (4).

### Completing the comparison

On the double disk the pure $u$ quotient has weight at least
$$
                       \min(5H-R_q,5m-3b,5H-\lambda-2b).
$$
This follows by first dividing by $P_2$, subtracting $\xi$ and dividing by the remaining simple factor of order $b$. This bound exceeds $\min(3H,\nu(c))$. On the simple disk when used, the same strict inequality follows by local division there. More explicitly the full remainder $R_2+\xi P_2$ has weight at least $5H-\lambda+b$ there because $m\ge H$. Subtracting and dividing by $q$ loses at most $R_q$, and $5H-\lambda+b-R_q>3H$.

The quotient of $C$ contributes only a scalar through $3H$. Indeed if $\nu(c)<\min(5,3H)$ the other terms outside (2) are strict at its order. The multiple of $q^3$ cannot cancel a scalar, by reduction modulo $Q_1^3$ at ordinary weight or in degrees below three in $Y$ at extra weight. Thus $\nu(c)\ge\min(5,3H)$. Now apply (4). When $3H\ge5$, all nonconstant terms from $C$ and the remaining pure $q$ quotient have weight at least $5+\lambda>3H$. In this case the estimate for the pure $u$ quotient still needs $5m-3b>3H$ if $\nu(c)<3H$. The same evaluation at $z_s$ proves this directly since then $\nu(c),\nu(d),\nu(E)\ge5$ and $3(3H+3b)/5<5$.

At ordinary weight, (2) first gives $U=Q_1T_1,\ M=VT_1$. The lower term has weight $3h-\tau$, and any cancellation inside that term preserves divisibility by $Q_1^3$. The scalar therefore has order at least $3h$. Take scales $q_*,k_*$ of orders $r,k$, and use $q_*k_*$ for $u$. The actual scaled remainder of $u$ on division by scaled $q$ has order at least $\tau$, by multiplicativity of the disk valuation in (2). When $L_0=0$, the scalar at $3h$ vanishes. Dividing the resulting row by $Q_1^3$ and taking its remainder modulo $Q_1$ gives $-VT_1^3$ for this scaled remainder divided by $k_*^2/q_*$. At extra weight the term with $q^3$ drops out in degrees below three in $Y$. This proves (1).

## 4. A possible double zero of T

Only when $T$ has a double zero at $a$ can $T_1$ be quadratic. Then $p=b>1/4$ and $T(f)\ne0$. We need the following additional test at the simple root. In the original disk of weight $b$ use coordinate centered at $z_s$ and scales of orders $3b,5b,2b$ for $q,u,B$. The scaled $u$ has unit slope there. Its constant $R_s$ has order exactly $b$ by [the first remainder](cyclic-elliptic-triple-early.md#1-the-first-remainder), since $T(f)\ne0$. The scaled $eA$ has all coefficients of positive order. Denote its constant by $L_s$.

Divide the global quotient equation by the scale of order $15b$. In degrees two and one the cubic $\phi$ times a unit is the only contribution through order $b$, and through $2b$ for $b<5/16$. To verify this, $q^3$ terms vanish in these degrees. The terms $u^2(q+eB)^2$ of possible order $16b$ have their $q^2$ coefficient increased by the two small constants of $u$ when taking degree two. The terms involving $eB$ instead of $q$ gain $1-b>2b$. The pure $u$ quotient has order at least $22b$. The remaining divided pure $q$ terms have orders above $17b$ in degrees below three, using $4+10b>17b$. For $du$ the quotient has order at least $\nu(d)+2b$. For $b\le4/15$ use $\nu(d)>4$ and $\nu(E)\ge\min(23b,5,\nu(d)+3b)>17b$. For $b>4/15$, $\nu(c)>15b>4$ by the ordinary first comparison, so $\nu(d),\nu(E)\ge5$ by the same estimates. The nonconstant terms of their quotients and of the remaining pure $q$ term have order at least $5+b$, as needed. Division by $v^5$ keeps the $c$ term constant.

Degree two now forces $L_s$ to have order at least $b$ and initial $2R_s$ at that order, from $4R_s+3L_s$. All other contributions from the cubic have an extra small factor. For $b<5/16$ degree one then forces the initial of $R_s^2+3(R_s+L_s)^2$ to vanish at order $2b$. It is $3$ times the square of a unit, impossible.

For $b\ge5/16$ the constant of the quotient terms outside the cubic and the explicit $q^3$ multiple at $z_s$ is of order at least $18b$ after combining them, by the bound on $L_s,R_s$. The divisible terms outside (2) at $z_s$ have order at least $18b$ there since $4+10b>18b$. The pure $u$ quotient has order at least $22b$. The terms from $C$ and the remaining pure $q$ quotient vary by order at least $5+b$ between the centers. In particular **the scalar in (1) is zero whenever $3H<\min(18b,5+b)$**.

## 5. Excluding the split

At $\gamma=\tau$ every root of $Q_1$ is a root of $T_1$ by the two positive coefficients in (1), as in the [earlier calculation](cyclic-elliptic-triple-early.md#3-multiplicities). When $T_1$ is quadratic this endpoint cannot occur. In that case $k=2\lambda,\ s=b=p>1/4$, so
$$
                 \gamma\le1-3\lambda<2\lambda-b=\tau .
$$
The strict inequality uses $5\lambda>1+b$.

At $\gamma<\tau$ we have $R=0$. If the scalar in (1) is nonzero, $L$ is a unit modulo $Q_1$, so $Q_1\mid T_1$ by the linear coefficient. This is impossible for linear $T_1$. For quadratic $T_1$ we have $\lambda\le1/3,\ H\le1+b+\lambda$. Section 4 excludes $b<5/16$ and otherwise $3H\le4+3b<\min(18b,5+b)$, also impossible. Therefore $Q_1\mid L^3,\ T_1^2L,\ T_1 L^2$. For $s\le b$, $L$ is a nonzero polynomial of degree at most one in this case. It follows that $Q_1$ has a double root and $T_1$ vanishes there. For $s>b$ the two constant initials $L$ must both vanish, which contradicts the choice of $\gamma$, including the difference test at $H=1+2b$.

In all surviving cases $Q_1$ in the double cluster has a double root at zero by centering and $T_1(0)=0$. On the simple disk when imposed, $T_1$ must vanish identically at $\gamma=\tau$. Thus no lower coefficient of $q,u,B$ limits $\lambda$. For example, on the double disk $Q_1T_1$ starts at degree three and $M$ at degree one. When $k=2\lambda$ the possible linear coefficient of $M$ needs care. Here $\gamma<\tau$ since $s=b=p>1/4$ and $\lambda>b$, so if the linear coefficient is nonzero it is a tie with $\nu(B_1)+\lambda$ in the definition of $k$. The corresponding cubic term of $u$ is also allowed by this tie. Both remain admissible past the tie because $k$ then grows at rate one. All terms of $eA$ were strict at ordinary weight. Reaching either cap was already excluded by that strictness or the difference test. This contradicts maximality and proves the assertion.

## Replay

From the repository root with assertions enabled, run

~~~sh
d=research/cyclic-triple-residual
python "$d/cyclic_elliptic_triple_early.py"
python "$d/cyclic_elliptic_triple_clusters.py"
~~~

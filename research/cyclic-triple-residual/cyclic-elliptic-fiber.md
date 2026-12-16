# Three shared zeros in a single fiber

**Result.** In the [paired plane](cyclic-elliptic-drop.md#1-the-rank-three-equation), suppose a smooth elliptic source reduces with $u,q$ sharing exactly three distinct zeros $\Delta$, with $v$ a unit there. Suppose $\mathcal L=\mathcal O(2\Delta)$ and $\Delta$ belongs to the residual pencil. No elliptic normal sextic on the fixed member can have this reduction. The result covers arbitrary valuation extensions at five.

The first divided equation has two four-dimensional branches of birational projections. A quadratic coefficient at the three marks excludes them even with fractional corrections. For projections factoring through a conic, the equations in the direction away from the conic have two exceptional cases over the algebraic closure, each a conjugate pair. Their quadratic terms prevent an embedding. The [replay](cyclic_elliptic_fiber.py) checks the identities, examples and rank calculations. The valuation arguments are for mathematical review.

## 1. First equation on the cubic

Use the notation of [the three-mark calculation](cyclic-elliptic-three.md#1-the-normalized-cubic-and-its-equations), except that now $d$ is in the span of $s,t$. The complete system of $\mathcal K=\mathcal O(\Delta)$ presents a plane cubic in $s,t,z$, monic in $z$ since $s,t$ have no common zero. We have $u=ds,\ q=dt$ and $\mathcal L=2\mathcal K$ in additive notation. On the reduction $C=0$ as before. With $R=st(s^2-t^2)$ we must have $d\mid R$, so up to common scale $d=s,t,s-t,s+t$. Put $J=R/d$. The equation is
$$
                     2(s^5 A+t^5 B)=J v^2-s^4t v+d s^3t^3.        \tag{1}
$$
All of $v,A,B$ are ternary quadratics. If $v$ has a linear but no quadratic term in $z$, comparison of $z^2$ gives $J$ times the square of a nonzero linear form in the span of $s^5,t^5$. This is impossible since $J$ has three distinct zeros and a nonzero fifth power has only one.

Suppose the $z^2$ coefficient of $v$ is nonzero. By an affine change of $z$ over $s,t$ put $v=z^2+P$, with $P$ binary quadratic. Let the monic cubic be $z^3+H z^2+H_2 z+H_3$. The $z^2$ coefficient in (1) gives
$$
                J(H^2-H_2+2P)-s^4t=2(s^5 A_2+t^5 B_2).
$$
At the three roots of $J$ we must interpolate $-s^4t$ by a combination of $s^5,t^5$. Only $d=s$ works. For $d=t$, the value at zero forces the coefficient of $t^5$ to vanish and the two signs require opposite coefficients for $s^5$. For $d=s\pm t$ both coefficients vanish by the values at zero and infinity.

## 2. Two branches with all marks over zero

For $d=s$ we have $A=tL$ by restriction to $t=0$ in the coordinate ring, or directly by monic division in $z$. The remaining equation factors:
$$
                 2(s^5 L+t^4 B)=(v-s^2)((s^2-t^2)v-s^2t^2).        \tag{2}
$$
Put $E=s^2+t^2$, $Z=P+H^2=p s^2+r st+k t^2$ and let $l$ be the coefficient of $z$ in $L$. Comparing $z^2$ and $z$ gives
$$
                H_2=H^2+2P-E,\qquad
                (z+H)(z^2+H_2)=2l s E .
$$
In particular $l\ne0$ by smoothness. The scalar coefficients at $s^4t^2,s^3t^3$ give
$$
              r^2+2pk-p^2-k+1=0,\qquad r(k-p)=0.
$$
The other coefficients determine
$$
 \begin{aligned}
 2L&=(p^2-p)s+(2p-1)r t+2l(z-H),\\
 2B&=-z^2+(k^2-r^2-2pk)s^2-2rk st-k^2t^2+H^2-2ls(z-H).
 \end{aligned}
$$
Thus $H$ and $l$ give three parameters, and we can take either $r=0,\ k=(p^2-1)/(2p-1)$ or $k=p,\ r^2=-p^2+p-1$. Both branches have smooth examples over $\mathbb F_{25}$ with three distinct geometric marks and $v$ a unit there. With $g^2=3$, take $H=t,\ l=1$ and $(p,r,k)=(g,0,4g+2)$ or $(2,2g,2)$. The point $s=t=0$ is off the cubic. The replay checks the two affine charts, the marks and the coefficient identities.

The ratio $s/t=u/q$ has degree three. The function $v/q$ is outside this subfield because of its nonzero $z^2$ coefficient in the cubic basis. The map is therefore birational. From the normalized image one recovers the pencil and the common divisor, and then $s,t$ up to scale. Normalizing $v$ fixes $z$ up to a finite choice, so these parameters really move the projected images.

### A local obstruction with the same slope at all marks

Write $e=5$ with valuation one, and suppose the original coefficient equations lift through $5^5$, so $\Phi=7F_*/5$ vanishes modulo $e^4$. Use a local frame $v=1$ and center $h=q$ at its moving simple zero. All three reduced slopes are zero. Write $u=c_0+c_1 h+\cdots$. The [three-point jet bounds](cyclic-elliptic-three.md#3-local-estimates-for-three-marks) give $C=O(e^3)$, $c_0=O(e^2)$ and $c_1=O(e)$. In brief, the nine jets up to order two detect $C$, and the cubic coefficient has a unit linear term in the intercept at each mark. They first give $C=O(e^2)$ and $c_0=O(e)$. The quartic gives the slope bound, then the cubic improves the intercept. The values, slopes and quadratic terms now give $C=O(e^3)$. These estimates do not require integral correction steps.

In the order-$e^3$ error the constant and linear terms outside $C$ vanish. Thus $C_3=\overline{C/e^3}$ vanishes on $2\Delta$, giving $C_3=\xi s^2$ globally. The quadratic coefficient in the same order gives
$$
                -42[h^2](C_3/v)-3(A/v)(0)(B/v)(0)^2=0.             \tag{3}
$$
Indeed the mixed contribution is from $-e A q(q-eB)^3$, and the pure quadratic has an extra factor five from $\binom62$. In the chart $t=1$ put $\gamma_i=v(0,1,z_i)\ne0$ at the three marks. Since $h=s/v$ on reduction, the first coefficient in (3) is $\xi\gamma_i$. Also $(A/v)(0)=L(0,1,z_i)/\gamma_i$ and $(B/v)(0)=-\gamma_i/2$ by (2). Cancelling $\gamma_i$ gives
$$
                  42\xi+\tfrac34 L(0,1,z_i)=0
$$
at all three distinct $z_i$. This forces $l=0$, contradicting smoothness. This upper bound on precision makes no assertion that every earlier digit is attainable.

## 3. Binary projections

Suppose $v=a s^2+b st+c t^2$ with $v$ nonzero on $d=0$. By (1), $A,B$ are also binary because all $z,z^2$ coefficients on the left must vanish. In addition the coefficients at $s^3t^4,s^4t^3$ on the right must vanish. The three sections $u,q,v$ span the full binary quadratic space. The reduction can be a triple cover of a conic, and the question is whether it can open into an embedding.

Write $G=u^3q^3-u^4vq+u q(u^2-q^2)v^2$. The six derivative columns in the divided equation modulo five are
$$
                      G_u,G_q,G_v,-2u^5,-2q^5,-2v^5 .
$$
They are binary forms of degree ten. Variations of the cubic do not affect a binary expression. For a coefficient of $z$ in a frame change, multiply the columns by $s,t$. The last three columns then span exactly the monomials with $s$ exponents $0,1,5,6,10,11$. Delete these rows and columns to obtain a $6\times6$ matrix $J_1$. Likewise in the $z^2$ coefficient use the columns themselves and remove rows $0,5,10$ to obtain $J_2$ of size $8\times3$.

The rank of $J_1$ is at most four. The two infinitesimal basis changes $s\mapsto s+\epsilon z,\ t\mapsto t+\epsilon' z$ account for two kernel vectors. The replay adjoins the inverse of $v$ evaluated at the chosen root of $d$ to the two scalar conditions and imposes the $4\times4$ minors. The resulting rank-drop loci over the algebraic closure are as follows.

| $d$ | Conditions for rank below four | Extra kernel direction in $(u,q,v)$, before multiplication by $z$ |
|---|---|---|
| $s$ | $a=c,\ b=0,\ c^2-c+1=0$ | $(0,0,s)$ |
| $t$ | $a=-2c,\ b=1,\ c^2+2=0$ | $(0,0,s-ct)$ |
| $s-t$ or $s+t$ | Empty | |

At the exceptional points the ranks are three for both $J_1,J_2$. In the rank-four case $J_2$ must also have rank three. A nonzero constant kernel direction, multiplied by $s$, would be a $J_1$ kernel direction whose three entries have a common linear factor. No nonzero derivative of the full binary quadratic basis in a constant direction has this property, since the derivatives span all binary linear forms.

### Leaving the conic

Lift the cubic presentation and all six rows to the valuation ring, allowing any ramification. This chart is locally complete by the étale square-root choice for the degree-six bundle. By basis changes adding multiples of $z$ to $s,t$, set two coordinates of the linear-in-$z$ variation to zero using a nonsingular minor of the two basis directions. In the exceptional cases set the two coefficients for the $st$ row to zero, which preserves the extra kernel direction displayed in the table.

Write the six rows as binary parts plus $z$ times linear forms plus $z^2$ times constants. Let $m,n$ be the maximum absolute values of these last two sets of coefficients. Both are less than one. The binary parts alone never produce any $z$ or $z^2$ coefficients, even when the cubic varies. After reduction by the current monic cubic, the linearized $z^2$ block is injective with a unit minor by the rank of $J_2$ and the three independent fifth powers. Thus $n\le\max(m,n)^2$, so $n\le m^2$. In the rank-four case the $z$ block is also injective on the slice, which forces $m=n=0$.

In an exceptional case, if $m>0$, divide the linear-in-$z$ entries by a scalar of absolute value $m$ and reduce. Their leading direction is the one in the table up to a nonzero scalar, with the last three entries determined uniquely. Divide the $z^2$ equation by the square of the scalar and reduce. The linear block is still the one just computed. The only quadratic contribution modulo five is
$$
                         d^4 st(s^2-t^2)\,h^2 ,
$$
where $h=s$ or $s-ct$ is the change in $v$. The fifth-power terms have zero second variation. The replay shows that adjoining this column to $J_2$ increases its rank from three to four in both cases. This is impossible. Thus all lifted rows remain binary after the basis change. They cannot form an elliptic normal embedding.

## Replay and scope

~~~sh
python research/cyclic-triple-residual/cyclic_elliptic_fiber.py
~~~

The result assumes a smooth elliptic source with the specified paired-plane reduction and three distinct common zeros in a single degree-three fiber. It leaves repeated zeros, other planes and other projected systems open. No characteristic-zero trace or protected certificate follows from the positive reductions.

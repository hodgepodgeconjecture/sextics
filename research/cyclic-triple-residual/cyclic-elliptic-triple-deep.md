# The last triple cluster when both fibers are branched

**Result for review.** On the [fixed sextic](../../data/cyclic-triple-residual/instance.rec), use the [both-branched configuration](cyclic-elliptic-triple-both.md), with smooth elliptic reduction at five and $v$ a unit on $D=3P+O$. Suppose $K_0=2P,\ K_\infty=2O$. The [earlier triple pattern](cyclic-elliptic-triple-early.md) has **no characteristic-zero lift**, allowing arbitrary ramification of coefficients.

Combined with the [double cluster](cyclic-elliptic-triple-clusters.md), this rules out every first scale below $1/3$. At $1/3$ the [previous dimension bound](cyclic-elliptic-triple-both.md#5-the-dimension-bound) applies. Thus this configuration has at most one motion. These are local exclusions on one plane. They do not supply the protected certificate.

The [symbolic replay](cyclic_elliptic_triple_deep.py) checks the divisible terms against the original polynomial, five unit ideals, both endpoints and the last three coefficient tests. The main issue with a single triple cluster is that its quartic coefficient is small. Two comparisons force its order to be $1/7$. At that order a third coefficient would have to equal the negative cube of a unit and vanish.

## 1. From the first scale to the tie

Keep the notation $e=5,\ \nu(e)=1,\ \Psi=7F_* /(2e)$, the parameter $z$ and frame
$$
                 q_2=q_4=u_6=0,\quad q_3=u_5=1
$$
at $P$. Write $v_0=v(P)$ for the actual constant in this frame, $V=\bar v_0$. Set $p=\delta$, the first scale, with $0<p<1/3$. The case considered here has $Q=Z^3,\ T=Z(Z-a),\ a\ne0$. Hence
$$
           \kappa=u_4,\qquad \nu(\kappa)=p,\qquad
                  B_1/(v_0\kappa)\equiv1
$$
where congruence without a modulus means on reduction. The weight of $eA$ is strictly greater than $5p$ there. Whenever $\bar A_1=0$, we have $\bar A_2\ne0$ by the [odd equation of the reduced cover](cyclic-elliptic-triple-both.md#3-the-reduced-cover), which uses only the indicated vanishings of $\bar A$.

Increase the weight $\lambda$ of $z$ as far as possible with
$$
 \lambda\le\min(2p,(1-p)/2),\quad
 r=3\lambda,\quad k=\lambda+p,\quad h=r+k,\qquad
 \mathrm{wt}(q,u,B,eA)\ge(r,h,k,h).
$$
There is room past $p$ by the displayed initials. The inequalities are closed with finitely many limiting coefficients. Put $\tau=2k-r=2p-\lambda$.

Suppose first $\lambda<2p$. The ordinary comparison gives
$$
                 U=Q T_1,\qquad M=V T_1,\qquad L_0=0                   \tag{1}
$$
for the initials of $u,q,B,eA$ at their stated orders, with $Q$ monic centered cubic and $T_1$ linear of nonzero slope. Here and below use compatible scales for $u$ and $qB$. Now put
$$
 \gamma=\min(\tau,\mathrm{wt}(eA)-h)>0,\qquad H=h+\gamma .
$$
We have $\gamma\le 1-p-2\lambda$ by the first or second coefficient of $A$. Give scaled $q$ the extra weight $\gamma$ as in the [earlier comparison](cyclic-elliptic-triple-early.md#2-giving-an-extra-weight-to-the-cubic). In the residual ring with $Q=0$ we obtain
$$
 \phi(T_1Y+R,L)=\text{constant}\pmod{Y^3,Q},\qquad
                         \phi(X,L)=X^3+3(X+L)^3.                     \tag{2}
$$
Here $L$ is the initial of $eA$ at order $H$, of degree at most two. The remainder $R$ vanishes if $\gamma<\tau$, and equals $-VT_1^3\bmod Q$ at equality with the scales specified below.

### Quotient estimates for (1) and (2)

Work with the Weierstrass quotient of $\Psi/v^5$ by $q$ at $P$. There is just one disk containing all three roots. At ordinary weight use $\gamma=0,H=h$. At extra weight use the remainder bound obtained at ordinary weight. The terms of the quotient with explicit $q$ before division are, through weight $3H$,
$$
                v^{-5}\big(q^3(vu-Bq)+v^2\phi(u,eA)\big)              \tag{3}
$$
by the [weight triangle](cyclic-elliptic-triple-clusters.md#3-justifying-the-quotient-estimates), since $k<r+\gamma\le2k,\ k<1$. Pure $u$ terms have weight at least $5H$ before division since they have at least five factors of $u,eA$ and $A$ is integral. Division loses at most $r+\gamma$. The remaining pure $q$ quotient is globally of order at least five. The pure $v$ difference after dividing by $v^5$ gives $-21C$ and errors of global order at least seven before taking the quotient.

Write $C=cq+d_Cu+E$. As in the same estimates $\nu(c)>3,\ \nu(d_C)>4$, and $\nu(d_C)\ge\min(5,\nu(E))$ if $\nu(c)\ge4$. Restricting at $O$ and modulo $q$ at $P$ gives, for some $\epsilon>0$,
$$
              \nu(E)\ge\min(5,5H-2\lambda,\nu(d_C)+\epsilon).         \tag{4}
$$
Indeed the remainder at extra weight is the degree below three part in $Z$ at power zero of scaled $q$, so the loss on its individual coefficients is at most $2\lambda$. The gain on $d_Cu$ follows from reduced divisibility by $q$ at $P$. Consequently $d_C,E$ have orders at least $\min(5,3H,\nu(c))$, strictly if that minimum is below five. For $\nu(c)<4$ use $\nu(d_C)>4$ directly. Otherwise combine (4) with the bound on $d_C$.

Thus $\nu(c)\ge\min(5,3H)$, since an earlier scalar cannot cancel a multiple of $Q^3$ at ordinary weight, or of $Y^3$ at extra weight. Integral quotients of global order five have nonconstant terms of weight at least $5+\lambda$. Here
$$
                     3H\le3+6\lambda<5+\lambda
$$
since $\lambda<2/5$. This proves that the correction outside (3) contributes at most a scalar.

At ordinary weight $q^3(vu-Bq)$ first occurs at $3h-\tau$, forcing the first two identities in (1). At $3h$ reduce modulo $Q^3$, keeping the entire lower multiple together. This gives $(U+L_0)^3$ constant modulo $Q^3$. A nonzero constant would give $Q^2\mid(U+L_0)'$, impossible for a quartic with unit leading coefficient. Thus $Q\mid L_0$ and $L_0=0$. The scalar at $3h$ vanishes. With scales $q_*,k_*$ of orders $r,k$, use $q_*k_*$ for $u$. The scaled remainder of $u$ modulo scaled $q$ has order at least $\tau$ by (3) and multiplicativity of ordinary disk weight. Dividing the row at $3h$ by $Q^3$ and taking its remainder modulo $Q$ gives $-VT_1^3$ for that remainder divided by $k_*^2/q_*$. At extra weight the multiple of $q^3$ disappears in degrees below three of $Y$. This proves (2).

### Consequences of (2)

At $\gamma=\tau$ all roots of $Q$ are roots of $T_1$, by the two positive coefficients as in [the multiplicity test](cyclic-elliptic-triple-early.md#3-multiplicities). At $\gamma<\tau$ we have $L\ne0$ and $R=0$. A nonzero scalar would force $Q\mid T_1$, so $Q\mid L^3,T_1L^2,T_1^2 L$. Thus either $Q$ has a triple root where $T_1$ vanishes or $Q$ has a double and a simple root and $T_1$ vanishes at the double root. In the latter case $L$ is quadratic with those two roots and
$$
            1-p-2\lambda=\gamma<2p-\lambda .
$$
This implies $\lambda>1-3p$, hence $p>1/5$. The [second split case](cyclic-elliptic-triple-clusters.md#1-data-at-separation) with $b=\lambda$ rules this out.

In every other case centering gives $Q=Z^3$ and $T_1(0)=0$. All lower coefficients in the defining inequalities are strict by (1). The cap $(1-p)/2$ is impossible since it forces $L_0\ne0$. This contradicts maximality. We have proved $\lambda=2p,\ p\le1/5$.

## 2. The comparison at twice the first scale

Now $r=6p,\ h=9p,\ k=3p$ and the two terms of (3) tie. The same ordinary estimates apply, except $3h=27p\le5+\lambda$ permits an affine correction at $p=1/5$. Set $s=v_0\kappa^2$, $z=sZ$, and divide $q,u,eA,B$ by $s^3,\kappa s^4,\kappa s^4,v_0\kappa s$ respectively. In these scales the initial equation is
$$
                     \phi(U,L)+(U-MQ)Q^3=\text{constant}              \tag{5}
$$
with an affine right side allowed at equality. Translate $Z$ to kill the cubic coefficient of $U$. Then
$$
 Q=Z^3+r_0Z^2+dZ+b,\quad U=Z^4+gZ^2+h_1 Z+w,\quad
 L=JZ^2+aZ+l,\quad M=Z-r_0-1 .
$$
The last constant follows from degree twelve. Degrees eleven through eight solve successively for $g,h_1,w,b$ by unit coefficients. The remaining tests over $\mathbb F_5$ are as follows.

| Rows of (5) | Additional equation | Result |
|---|---|---|
| 7 through 2 | $Jx=1$ | unit ideal |
| 7 through 1 with $J=0$ | one of $r_0 x=1,\ dx=1,\ ax=1,\ lx=1$ | four unit ideals |

The [small polynomial reducer](cyclic_elliptic_triple_deep.cpp) obtains the constant one using only additions of monomial multiples and scalar normalizations. No assertion about completeness of a basis is needed. This works over the algebraic closure. At $p=1/5$ the quadratic coefficient is a unit because the weight of $eA$ forces $\bar A_1=0$. Thus only $p<1/5$ occurs, and the second row applies. Substituting back gives $g=h_1=w=b=0$. Centering of the original $q$ makes the translation zero. In particular
$$
    Q=Z^3,\quad U=Z^4,\quad L=0,\quad
                   -B_0/(v_0^2\kappa^3)\equiv1 .                    \tag{6}
$$

## 3. The two possible endpoints

Increase $\lambda$ again, now with
$$
        2p<\lambda\le\min(\lambda_B,\lambda_A),\quad
        \lambda_B=4/9+p,\qquad \lambda_A=(1-p)/2,
        \qquad \mathrm{wt}(q,u,eA)\ge(3\lambda,h,h),\quad h=4\lambda+p .
$$
Take the largest such value, possible by (6). The weight of $B$ is $3p$ with constant initial. For any $s$ of order $\lambda$ set $z=sZ$ and write $Q,U,L$ for the scaled series in the first three scales of Section 2, or their reductions as specified.

Use the quotient of $\Psi$ by $q$ without dividing first by $v^5$. Its explicit divisible terms of interest are
$$
 v^2\phi(u,eA)+q^3(vu-Bq)+e v u q^2 B-15 e^3 q B^4-21e^4 B^5 .     \tag{7}
$$
The $-15e^3$ coefficient here agrees with the actual $-(7/2)15e^3$ to the required precision since $7/2\equiv1$. The other terms needed are
$$
              -21 c v^5-\tfrac72 e^5[B^6]_{\rm quo}
                     -21[v^5(d_Cu+E)]_{\rm quo}.                     \tag{8}
$$
The brackets denote ordinary Weierstrass quotient by $q$ at $P$.

### Precision of (7) and (8)

The replay checks the remaining terms with an explicit factor $q$ in $2\Psi$ at the vertices of the closed region for $(p,\lambda)$, including $(0,0)$. It uses weights $h,3\lambda,h-1,3p,3$ for $u,q,A,B,C$. All omitted terms are strict above $3h$ after division for positive $p$. At $\lambda_B$ the check includes the extra order $\xi=1-p-2\lambda_B$ when nonnegative. At $\lambda_A$ it includes $3\min(p,\lambda_A-2p)$ by subdividing at $p=1/7$. The inequalities are affine on each segment. Pure $u$ terms have order at least $5h-3\lambda$ after division. Higher pure $v$ terms have global order at least seven. Both are strict through these comparisons.

The proof of (4) still works with $H=h$. Consequently
$$
                      \nu(c)\ge \min(3h,4+15p,5)
$$
by (7) and (8), using the same strict bound for $d_C,E$ below five. At $3h\ge5$ we have $\nu(c)>4$ and $\nu(d_C),\nu(E)\ge5$. For the last two bounds use (4) and the inequality on $d_C$ for $\nu(c)\ge4$. Put $\alpha=\lambda-2p>0$. The variation of $B/B_0$ in degree $i\ge1$ has scaled order at least $i\alpha$, by (6) and the bound on $B_1$. Thus in degrees at least two the $e^4B^5$ term has weight at least
$$
                 4+15p+\min(1+2\alpha,5\alpha) .
$$
For $cv^5$ use $\nu(c)+\min(1+2\lambda,5\lambda)$. These bounds exceed $3h$, also through the extra order $\xi$ on the $B$ edge and through $2p$ on the $A$ edge. For the latter edge in degrees at least three replace $2\alpha,2\lambda$ by $3\alpha,3\lambda$ in the minima when needed at $p=1/7$. The two bracketed terms in (8) are strict in degrees at least two since $5+2\lambda>3h$, including through $\xi$ on the $B$ edge. On the $A$ edge there is equality $5+2\lambda=3h+2p$ at the extra order $2p$. Section 4 treats this coefficient separately.

### Initial polynomials

After division by $v_0^2\kappa^3s^{12}$, degrees at least two require
$$
                      \phi(U,L)+Q^4-\bar\mu Q=\text{affine},\qquad
            \mu=\frac{3 e^4 B_0^4}{v_0^2\kappa^3 s^9}.              \tag{9}
$$
Here $\nu(\mu)=4+9p-9\lambda$ and $L$ is at most linear before $\lambda_A$. Translate the reduced coordinate to eliminate $[Z^3]U$. With $L$ linear or constant the [quartic comparison](cyclic-elliptic-triple-branched.md#3-a-second-scale-at-the-triple-point) uses only degrees eleven through three. It gives $[Z^2]Q=0$, so the translation was zero, and
$$
        U=Z^4-2(a+b)Z,\quad Q=Z^3+b,\quad L=aZ,\quad
                         b=\pm a,\quad a^3=-\bar\mu .
$$
Strictly below both caps all limiting coefficients become strict, which is impossible.

If $\lambda=\lambda_B<\lambda_A$, then $a\ne0$ and $\bar A_1=0$ since $3\lambda+p>1$. The quadratic term of $L$ enters at order $\xi>0$ with nonzero initial $K_2$. Through this order (9) holds in degrees at least two with actual varying coefficients of $Q^4,Q$, since $\alpha,\lambda-p,1+p-2\lambda$ are all greater than $\xi$. These are the orders of the mixed $u q^3$ term, the fifth coefficient of $U$ and the $e v u q^2 B$ term. Translating to remove $[Z^3]U$ through this precision is allowed and does not change the quadratic initial. Apply the [first correction block](cyclic-elliptic-triple-branched.md#4-the-two-extra-ninths) with the explicit mixed forcing set to zero. The equations in degrees ten and seven solve for $[Z^2]U,[Z]Q$ at order $\xi$. Degrees eight and five force the constant terms of $U,L$ to have higher order. Degree four gives $2K_2 a^2=0$ for either sign, a contradiction. As in that block, the degrees modulo three allow arbitrary small variation of $a,b$ and the two scalar coefficients.

This leaves $\lambda=\lambda_A$. We have $\bar A_1=0$, so choose $s^2=eA_2/\kappa$ and obtain $J=1$. Use the shapes of Section 2 after translation. Degrees eleven through eight of (9) solve for $r_0,g,h_1,w$. In the remaining variables the ideal of degrees $7,6,5,4,2$ has basis
$$
                           d^2,\quad a,\quad d+l+2,\quad b .
$$
Thus $r_0=0$ and the translation is again zero. Degree three forces $\bar\mu=0$, excluding equality of the two caps. In summary
$$
         1/27<p<1/5,\qquad Q=Z^3,\quad U=Z^4+3Z^2+1,\quad
                     L=Z^2+3 .                                      \tag{10}
$$

## 4. Removing the quadratic term from infinity

Here $\lambda=(1-p)/2,\ h=2-p,\ \alpha=(1-5p)/2$. Use the global section
$$
                         D_1=(C-cq)/e^5 .
$$
It is integral by Section 3. It reduces to zero on $3P$ by restriction modulo $q$, since $5h-2\lambda>5$ and $\bar B$ has order two at $P$. Write $\ell=\bar B(O)/\bar v(O)$. The [second infinity comparison](cyclic-elliptic-triple-branched.md#2-recovering-the-linear-coefficient-at-infinity) applies with $\overline{c/e^4}=0$, giving
$$
                     \bar D_1=-\ell^5\bar B\pmod{u^2}
$$
at $O$. In the meromorphic frame at reduction the functions with pole at most $3O$ have basis $1,x,Y$, where $x=u/q$ and $Y$ is the odd coordinate of the [reduced cover](cyclic-elliptic-triple-both.md#3-the-reduced-cover). Thus
$$
                 \bar D_1/\bar q=\eta+\eta_1 x+\eta_2 Y.
$$
Here $x$ starts with $z^2$ and $Y$ has unit slope at $P$.

Use degree one in (7) and (8) at weight $5+\lambda=3h-\alpha$. Only the combined quotient
$$
                 -\tfrac72 e^5 [B^6+6v^5D_1]_{\rm quo}
$$
can enter. Indeed $cv^5$ has linear term of order at least $\nu(c)+1+\lambda$, and the fifth power of $B$ contributes at order at least $5+13p+\lambda$. All the other terms are at or above $3h$. The reduced quotient of $B^6$ starts in degree nine, so the coefficient is a nonzero scalar times $\eta_2$. Therefore $\eta_2=0$. This makes $\bar D_1(O)=0$, forcing $\ell=0$. The infinity congruence now gives vanishing twice at $O$. Since $\bar q$ vanishes three times there and $x$ has a double pole, $\eta_1=0$ as well.

Consequently the reduced quotient of $v^5D_1$ is $\eta\bar v^5$, whose quadratic coefficient vanishes. The bracketed terms of (8) are strict in degree two through relative order $2p$. In degree at least three they have relative order at least $5+3\lambda-3h$, greater than $3p$ at $p=1/7$. We will have no further need of the linear or constant coefficients.

## 5. The last three coefficients

Work in the original centered coordinate at (10), with the actual scaled series. Use
$$
 \begin{aligned}
 t&=s/(v_0\kappa^2), & y&=s/\kappa, & P_0&=e v_0\kappa/s^2,\\
 m&=-B_0/(v_0^2\kappa^3), & f&=t(1-B_1/(v_0\kappa)), & d&=q_1/s^2 .
 \end{aligned}
$$
Thus $\nu(t)=\alpha,\ \nu(y)=\alpha+p,\ \nu(P_0)=2p,\ \nu(f)>\alpha,\ \bar m=1,\ \bar d=0$. Set
$$
                \rho=\min(p,\alpha,\nu(d),\nu(\mu)/2)>0 .
$$
Letters for scaled coefficients below denote their actual values. In degrees at least two through relative order $2\rho$, (7) and (8) give
$$
 \begin{aligned}
 Q&=Z^3+dZ+b,\quad U=Z^4+r_1 Z^3+g Z^2+h_1 Z+w+yZ^5,\quad
 L=Z^2+aZ+l,\\
 G&=\phi(U,L)+mQ^4+t(U-ZQ)Q^3+fZQ^4-P_0UQ^2-\mu Q=0 .              \tag{11}
 \end{aligned}
$$
Indeed $[Z^4]Q=0$ and higher corrections to $Q$ start at order $2\lambda$. The cubic term of $L$ and variation of $v$ have order at least $\lambda=\alpha+2p$. Quadratic and higher terms of $B/(v_0^2\kappa^3)$ have order at least $2\alpha+p$. The factor $m$ multiplying $P_0$ can be replaced by one here. The changes in $B^4/B_0^4$ multiplying $\mu$ have positive order.

The eight equations in descending degrees twelve through five have invertible derivative in
$$
             (m,r_1,g,h_1,w,a,b,l)
             \quad\text{at}\quad (1,0,3,0,1,0,0,3).
$$
Use a formal grading with $d,t,f$ of grade one and $P_0,y,\mu$ of grade two. This gives lower bounds in units of $\rho$. The [implicit calculation](cyclic_elliptic_triple_deep.py) subtracts the inverse derivative times the eight residuals at each grade. This works for arbitrary valuation increments. Indeed two tuples reducing to the indicated point have differences of their eight rows given by a matrix times their difference, and the matrix reduces to the same invertible derivative. A tuple solving the rows through any precision therefore agrees with the actual tuple through that precision. Through the grades used here the coefficient ring has characteristic five, since $3\min(p,\alpha)\le3/7<1$.

The remaining rows in grades through two are
$$
           [Z^4]G=-2d^2+t^2,\quad [Z^3]G=-\mu,\quad
                       [Z^2]G=2d^2+t^2+2P_0 .                       \tag{12}
$$
The first grade correction of $m$ is zero. The term $-\mu Q$ contributes only $-\mu$ in these three rows. In particular $\nu(\mu)>2\rho$ and $\rho$ cannot be attained solely by $\nu(d)$. Adding the even rows gives $P_0+t^2=0$ through order $2\rho$. Both terms must attain this order since otherwise neither $p$ nor $\alpha$ attains $\rho$, and then (12) excludes the other two choices. Hence
$$
                  p=\alpha=\rho=1/7,\qquad \lambda=3/7 .
$$

Finally use only degrees at least three through relative order $3p$. Here $\nu(\mu)=10p$ and $\nu(y)=2p$. The extra terms to add to (11) are
$$
      2H_1 Z\phi(U,L)+9K_1 Z^3(U+L)^2
           +N_1 Z^2Q^4+P_0t\,UZQ^2,                               \tag{13}
$$
where $H_1=s v_1/v_0,\ K_1=s A_3/A_2,\ N_1=-s^2 B_2/(v_0^2\kappa^3)$ all have order at least $3p$. They come from $v^2$, the cubic coefficient of $L$, the quadratic coefficient of $B$ and the linear coefficient of $B$ in $e v u q^2 B$. In particular the sign of the last term is positive. The omitted factor $m-1$ times $P_0$ is now strict since $m$ has zero first grade correction. The error bound in Section 3 and $5+3\lambda>3h+3p$ control all other terms. The quadratic coefficient of the global quotient need not be known through grade three.

After solving the same eight high rows, degree three through grade three is
$$
                      4P_0 t-2d^2 t-t^3 .
$$
Terms involving $f$ in grade three are strict since $\nu(f)>p$. No smaller grade in this row remains. Substituting $P_0=-t^2,\ 2d^2=t^2$ through grade two gives $-t^3$ in characteristic five. Its order is exactly $3p$, a contradiction. This completes the exclusion.

## 6. Check in a ramified integer ring

The [separate replay](cyclic_elliptic_triple_direct.py) works modulo $\pi^{52}$ with $\pi^7=5$ and $D^2=3$. It lifts $j,K^3$ in the original equation through $5^8$. For each $V=1,2,3,4$ choose $v_0=V,\ \kappa=-V\pi,\ s=\pi^3$, so $(t/\pi)\bmod\pi=V$ and $P_0+t^2$ vanishes through grade two. Use both signs for the leading term of $d=\pm VD\pi+O(\pi^2)$. The inputs include variation of the slopes of $v,B$, a cubic term of $A$ and a scalar correction to $C$ with higher terms.

This time evaluate $2\Psi$ before selecting any terms, take its quotient by the actual monic scaled $Q$, and recompute the derivative by perturbing each of the eight variables by $\pi$. The common order is $48$ in $\pi$ since $q$ contributes $9$ and the cube contributes $39$. After solving the high rows through order $51$, the normalized degree-three coefficients at order $51$ are respectively $4,2,3,1$ for both signs, exactly $-V^3$. This tests the signs and scales in the general calculation. The local inputs are test data only. Existence of global sections extending them is not assumed.

## Replay

From the repository root, use Python with SymPy, NumPy and a C++17 compiler. Keep assertions enabled.

~~~sh
d=research/cyclic-triple-residual
for t in branched both early clusters deep direct; do
    python "$d/cyclic_elliptic_triple_$t.py" || exit 1
done
~~~

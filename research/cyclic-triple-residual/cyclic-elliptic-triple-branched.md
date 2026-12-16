# Three zeros at an unramified point and one at branched infinity

**Result for review.** On the [fixed sextic](../../data/cyclic-triple-residual/instance.rec) use the [triple-root plane](cyclic-elliptic-triple.md) and assume smooth elliptic reduction at five. Suppose the common divisor of the reduced $u,q$ is $3P+O$, with $v$ a unit on that divisor. For the residual pencil $x=u/q$ suppose
$$
                       K_0=P+P',\quad P\ne P',\qquad K_\infty=2O.
$$
Then **there is no characteristic-zero lift**, allowing arbitrary coefficient ramification. This requires no birationality assumption. It leaves the distributions $2P+P'+O$ and $3P+O$ with $K_0=2P$ to investigate.

The key term comes from $\binom64=15$ in a divided sixth power. It forces a second scale of $4/9$ at $P$. One of the two signs fails by local coefficients alone. For the other, a global identity on the reduced elliptic curve prevents cancellation of the last local coefficient. The [replay](cyclic_elliptic_triple_branched.py) uses the original polynomial and checks the weight inequalities and polynomial reductions.

## 1. The first scale at the triple point

Use $e=5,\ \nu(e)=1,\ \Psi=7F_* /(2e)$, the rows $A,B,C$ and the decomposition from the [single-mark calculation](cyclic-elliptic-triple-single.md#4-necessary-vanishing-at-a-branched-infinity-point):
$$
          C=cq+du+E,\qquad
          \nu(c)>3,\quad \nu(d)\ge4,\quad \nu(E)\ge13/3 .
$$
Here $E$ is in a complementary four-dimensional summand detected by restriction to $q=0$ near $P$ and $u=0$ near $O$. Both $\bar A(P)$ and $\bar A(O)$ vanish. At $O$ take $u$ as local parameter. The coefficients $q_0,q_1$ there have orders strictly greater than $2,1$ respectively, and $q_2$ vanishes on reduction.

At $P$ use the reduced local frame obtained by multiplying the meromorphic frame $q=1,u=x$ by $x^3$. Choose a parameter $z$ lifting $x$. Translate to make $u_3=0$ and rescale the parameter and frame by units reducing to one to set $u_4=q_3=1$. The translation has unit derivative and the two scaling weights differ by one. Put $V=\bar v(P)$, so $\bar B(P)=-V^2$.

Apply the [triple-mark calculation](cyclic-elliptic-triple-split.md#3-a-necessary-cubic-at-the-triple-mark) with its minimum $\delta\le1/3$. Its only required input from the other point is that the initial $C$ through weight $15\delta$ has degree at most five. This holds here since $\nu(C)>3$ and $3+6\delta\ge15\delta$. The unit ideal calculation gives $\delta=1/3$ and at this scale
$$
  \operatorname{in}(u)=Z^4,\quad \operatorname{in}(q)=Z^3,\quad
  \operatorname{in}(eA)=0,\qquad
  \overline{C_3/e^4}=-\bar B(P)^5/V^5=V^5 .
$$
Initial forms here are taken at the prescribed orders $4/3,1,4/3$. In particular $\bar A$ vanishes to order at least two at $P$. Since $u_3=0$,
$$
                      \nu(c)=4,\qquad c_4=\overline{c/e^4}=V^5.        \tag{1}
$$

We need a strict improvement of the error bound. Division by $q$ with $z$ of weight $1/3$ gives remainders of degree at most two without decreasing weight. Indeed the initial monomial is $Z^3$ and all lower terms have strictly higher weight. Equivalently divide in the scaled power series ring by the prepared monic cubic. The loss on the individual coefficients of a remainder is at most $2/3$. Thus $u$ modulo $q$ has coefficients of order at least $2/3$. Modulo $q$, $C$ is a unit times the pure $u$ difference and the term in $e^5B^6$. The former has weight at least $5(4/3)+1/3=7$ and the latter is already divisible by $e^5$ before taking the remainder. Thus $C$ modulo $q$ is divisible by $e^5$. At $O$ its value has order at least five by the first scale there. Consequently restriction of $E$ gives
$$
                         \nu(E)\ge\min(5,\nu(d)+2/3)\ge14/3.          \tag{2}
$$

## 2. Recovering the linear coefficient at infinity

In this section subscripts denote powers of $u$ at $O$. Set
$$
 s=\min\left(4/3,\ 1+\nu(A_0),\ 1+\nu(q_2),\
                   (1+\nu(q_1))/2,\ (1+\nu(q_0))/3\right)>1.
$$
Take $\nu(T)=s$, choosing $T^3=e^4$ at the endpoint. Put $u=TZ$ and reduce $eq/T^3$ to $Q=b+lZ+mZ^2$ and $eA/T$ to $a$. Write $W=\bar v(O)$, $M=\bar B(O)$ and $\theta=\overline{e^4/T^3}$. Then after division by $T^6/e$ the coefficients of degrees five through two in the following polynomial must vanish:
$$
        W^2 Q\big(Z^3+3(Z+a)^3\big)-a Z^5
                    -\theta(M^5+c_4 W^5)Q.                          \tag{3}
$$
Here and below the coefficient operations are independent of whether smaller terms in other degrees vanish separately. To check (3), give $u,q,A,C$ weights $s,3s-1,s-1,5$. The replay expands $2\Psi$ and checks the discarded terms have order greater than $6s-1$ at the two endpoints, hence throughout by linearity. Among the retained terms, $-e^4 A^5u-e^5 A^6$ only have linear and constant initial terms. In $e^5 B^6$ the degrees at least two have order at least $5+2s>6s-1$. For $v^5 C$ the $E$ terms of these degrees have order at least $14/3+2s>6s-1$ by (2). For $du$ the linear coefficient of $v^5$ is divisible by five, so the quadratic term has order at least $5+2s$ and higher degrees at least $4+3s$. The constant and linear estimates on $C$ from the first scale give the indicated weight five.

The successive rows give
$$
        W^2m=-a,\quad l=-am,\quad b=0,\quad
        m\big(W^2a^3+\theta(M^5+c_4W^5)\big)=0 .
$$
Below $4/3$ this makes every small coefficient strict, impossible. We need only the resulting bounds
$$
             \nu(A_0)\ge1/3,\quad \nu(q_0)>3,\quad
             \nu(q_1)\ge5/3,\quad \nu(q_2)\ge1/3 .
$$
Now the linear coefficient of $\Psi$ gives $\nu(C_1)\ge5$. In fact the linear pure $u$ term has order at least $4+5/3$, the mixed terms have order greater than five by the bounds on $q$ and $eA$, and the pure $q$ term of possible order five comes from $e^5 B^6$. Thus $\nu(d)\ge\min(5,\nu(E))$. Applying (2) again gives $\nu(E),\nu(d)\ge5$. Put
$$
                 k=c/e^4,\qquad D=(C-cq)/e^5 .
$$
This is an integral global section. The constant and linear coefficients at $O$, divided by $e^5$, give
$$
                     \bar D\equiv-(M/W)^5\bar B\pmod{u^2}.          \tag{4}
$$
Indeed $cq$ has both entries of order greater than five, and $B^6$ has the same two entries on reduction as $M^5 B$.

## 3. A second scale at the triple point

Return to $P$ and take the minimum
$$
 \Delta=\min\left(\frac49,\frac{\nu(u_0)}4,\frac{\nu(u_1)}3,\frac{\nu(u_2)}2,
  \frac{\nu(q_0)}3,\frac{\nu(q_1)}2,\nu(q_2),
  \frac{1+\nu(A_0)}4,\frac{1+\nu(A_1)}3\right).
$$
Section 1 gives $\Delta>1/3$. Give $z$ weight $\Delta$. Then $u,q,eA$ have weights at least $4\Delta,3\Delta,4\Delta$. We now take the **quotient** in power series division by $q$. Denote this linear operation by $[\,\cdot\,]_{\rm quo}$. The quotient loses at most $3\Delta$ in weight. In scaled coordinates $q$ divided by the scale of weight $3\Delta$ reduces to a monic cubic. Division of restricted series by this polynomial with integral higher corrections preserves integrality, by polynomial division on reduction and iteration. This is the same quotient as ordinary local Weierstrass division since the remainder degree is less than three and all three roots lie in the disk. The quotient of an integral series is integral before scaling as well.

Set
$$
 \begin{aligned}
 H &= B^5+k v^5,\qquad J=[B^6+6v^5D]_{\rm quo},\\
 G &= v^2\big(u^3+3(u+eA)^3\big)-Bq^4-3e^4 q B^4
                      +e v u q^2 B-vu^2e^2 B^2 .
 \end{aligned}
$$
The quotient equation through weight $12\Delta$ is
$$
                        G-21e^4 H-\tfrac72 e^5 J=0.                \tag{5}
$$
At $\Delta=4/9$ this holds through weight $12\Delta+2/9$. The replay checks the difference before division using $u,q,A,C$ of weights $4\Delta,3\Delta,4\Delta-1,5$. In particular the term $-3e^4 q B^4$ comes from $-(7/2)\binom64 e^3 q B^4$ in the quotient, using $\binom64=3e$. Dropping this term would change the scale.

Use only positive degrees in (5). The nonconstant terms of $e^4H$ have weight at least $4+\min(1+\Delta,5\Delta)$ and those of $e^5J$ at least $5+\Delta$. Both bounds exceed $12\Delta$. At $\Delta=4/9$ only the linear coefficient can contribute through the two extra ninths, and it can first contribute at the first extra ninth.

Take initial polynomials at the prescribed weights, and use $t^9=e$, $z=t^4 Z$ at the endpoint. We have
$$
 \begin{aligned}
 U&=Z^4+gZ^2+hZ+w,\quad Q=Z^3+rZ^2+dZ+b,\quad L=aZ+l .
 \end{aligned}
$$
The letters here are local and independent of (3). Dividing the leading equation by $V^2$, the following polynomial must be constant:
$$
          U^3+3(U+L)^3+Q^4-\lambda Q,\qquad
          \lambda=0\ \text{below }4/9,\quad \lambda=3V^6\ \text{at }4/9.
$$
Degrees 11 through 8 give $r=0,\ g=-2d,\ h=-2(a+b),\ w=-2(l+d^2)$. Degrees seven through five give
$$
                bd=0,\qquad a^2-b^2-2d^3=0,\qquad al+bd^2=0.
$$
For $d\ne0$ these give $b=l=0,\ a^2=2d^3$ and degree four gives $-6d^4=0$, impossible. For $d=0$ degree four gives $l^2=0$. Then degree three gives $\lambda=-a^3$. Below the endpoint this contradicts the minimum, and at the endpoint exactly the two possibilities
$$
                         a^3=-3V^6,\qquad b=\pm a                 \tag{6}
$$
remain. In particular $a\ne0$.

## 4. The two extra ninths

Let $K_2=[z^2]\bar A$ at $P$. Use the actual scaled $U,Q,L$ through order two in $t$, with the same letters for their coefficients. Work modulo elements of order strictly greater than two in $t$. This quotient has characteristic five. The rows from $G$ in (5) after scaling and division by the square of the actual constant of $v$ have the following features.

* The constants of $v,B$ can vary with arbitrary positive orders from their displayed residues. Their nonconstant terms have $t$ order at least four. Thus the coefficients of $Q^4,Q$ can have small variations from $1,-3V^6$. Allow them throughout. The last two mixed terms in $G$ give $-t V UQ^2$ and $-t^2 V^3 U^2$ at their respective initial orders.
* $U,Q$ have the displayed shapes and $L=aZ+l+tK_2 Z^2$ up to variation of the quadratic coefficient by $o(t)$. Degree 11 gives $r=0$ through order two. Degrees $10,7$ and $8,5$ have invertible triangular linearizations respectively in $g,d$ and $w,l$ at (6). Thus all four are $O(t)$ by comparison at any smaller order. In fact $w,l=O(t^2)$.
* To justify the last improvement and use of residues, with $g,d,w,l,r$ zero the degrees of the unperturbed expression are all zero modulo three, for arbitrary values of the other coefficients. Inserting $g,d$ or the quadratic term of $L$ shifts degrees by one modulo three, and inserting $w,l$ shifts by two. The explicit terms with $t,t^2$ shift by one and two respectively. Thus in degrees $8,5$ any forcing term independent of $w,l$ has order at least two. The same minimum argument gives the improvement. In degrees one modulo three at the first order and two modulo three at the second, all coefficients multiplying the relevant terms can now be taken on reduction. No integral-power expansion of the unknowns is needed.

In the replay substitute
$$
 U=Z^4-2(a+b)Z+tG_1 Z^2+t^2W_2,\qquad
 Q=Z^3+b+tD_1 Z,\qquad L=aZ+tK_2 Z^2+t^2 L_2 .
$$
Solve in degrees $10,7$ at the first order and $8,5$ at the second. The remaining coefficients from $G$ are as follows, after division by the indicated factors and the common normalization.

| $b$ | degree 4 at order one, divided by $a^2$ | degree 2 at order two, divided by $a^2$ | degree 1 at order one, divided by $a^3$ |
|---|---|---|---|
| $a$ | $2K_2$ | $-2K_2^2$ | $-V$ |
| $-a$ | $2K_2-V$ | $2K_2 V+V^2$ | $-2K_2-V$ |

The last two terms of (5) do not enter the first two columns. Thus $b=-a$ is impossible since the first column forces the second to be $2V^2$. For $b=a$ we have $K_2=0$ and must evaluate the extra terms in degree one.

## 5. The missing linear term

On reduction $\bar A$ now vanishes on $3P+O$ since its value, first derivative and quadratic coefficient vanish at $P$. Hence $\bar A$ is in the span of $\bar u,\bar q$. We claim that
$$
                      \bar B+V\bar v\in\langle\bar u,\bar q\rangle. \tag{7}
$$
In the meromorphic frame $q=1,u=x$ on reduction the bundle is $\mathcal O(3P+3O)$. Multiply by $x^3$ to get hats with poles bounded by $9O$, vanishing three times at $P'$. Use $Y^2=f(x)$ with $f$ a squarefree cubic. Write
$$
        \widehat v=P_4(x)+R(x)Y,\quad T=P_4+3x^2+2x,
        \qquad \deg P_4\le4,\quad \deg R=3.
$$
The last equality follows from $v$ being a unit at $O$. Also $P_4(0)=V/2$ by the zero at $P'$. The reduced equation gives
$$
    2(x^5\widehat A+\widehat B)=3\widehat v^2+(3x^2+2x)\widehat v+x^7 .
$$
Its odd part is $2\widehat B_Y=TR$ since $\widehat A$ is scalar. The left side has degree at most three, so $T=V/2$ is constant. It follows that $\bar B+V\bar v$ in the meromorphic frame depends only on $x$. It cannot have a pole at zero since it is regular at $P'$, and the bound at $O$ permits at most a linear polynomial. This proves (7).

At $O$, (7) gives $M/W=-V$. Hence (4) says $\bar D-c_4\bar B$ vanishes to order at least two there. At $P$ reduce the original equation modulo $q$ and divide by $e^5$. The pure $u$ difference has weight at least $24\Delta-1$ and the remainder loses at most $2\Delta$ in individual coefficients, so it disappears. The higher pure $v$ terms disappear too. Thus $\bar B^6+\bar v^5\bar D=0$ modulo $z^3$. By (7) and (1), $\bar D-c_4\bar B$ vanishes at least three times at $P$. The sections vanishing on $3P+2O$ form a line generated by $\bar q$, by Riemann–Roch. Therefore
$$
                              \bar D=c_4\bar B+\mu\bar q.
$$

It follows that $[z]H/e$ reduces to zero, since it reduces to $\bar B(P)^4 [z](\bar B+V\bar v)$ by differentiation of fifth powers. Also $\bar J$ is the quotient by $z^3$ of
$$
         (\bar B+V\bar v)^5\bar B + \mu\bar v^5 z^3 .
$$
Its linear coefficient vanishes by (7). Thus neither of the other terms of (5) contributes to degree one at the first extra ninth. The surviving coefficient $-Va^3$ is nonzero, a contradiction.

## Replay

With Python, SymPy and NumPy from the repository root, keeping assertions enabled, run

~~~sh
d=research/cyclic-triple-residual
python "$d/cyclic_elliptic_triple_infinity.py"
python "$d/cyclic_elliptic_triple_single.py"
python "$d/cyclic_elliptic_triple_branched.py"
~~~

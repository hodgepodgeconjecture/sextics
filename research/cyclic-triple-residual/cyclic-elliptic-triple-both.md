# A triple common zero when both fibers are branched

**Result for review.** In the [triple-root plane](cyclic-elliptic-triple.md) on the [fixed sextic](../../data/cyclic-triple-residual/instance.rec), suppose the elliptic source has smooth reduction at five, with $v$ a unit on the common divisor. Consider
$$
                     D=3P+O,\qquad K_0=2P,\qquad K_\infty=2O .
$$
The following four local bounds suffice for **at most one motion in characteristic zero**. Use $e=5,\ \nu(e)=1$ and the centered coordinate at $P$ below:
$$
            \nu(q_0)\ge1,\qquad \nu(q_1)\ge2/3,\qquad
            \nu(B_0)\ge2/3,\qquad \nu(B_1)\ge1/3.                    \tag{1}
$$
They include unramified coefficients. No bounds on the splitting rates of the roots of $u$ or the coefficients of $A$ are assumed. The later [double](cyclic-elliptic-triple-clusters.md) and [triple](cyclic-elliptic-triple-deep.md) comparisons exclude [both earlier patterns](cyclic-elliptic-triple-early.md). Together these results remove (1) as an extra hypothesis.

The main calculation uses a cubic modulo the cube of a polynomial. Its derivative forces a fifth power, and then the next derivative gives an equation between the two branches of the cover at zero and infinity. See the [replay](cyclic_elliptic_triple_both.py).

## 1. Coordinates and a common scale

Use the [integral sections and divided polynomial](cyclic-elliptic-triple-infinity.md#1-local-coordinates-and-bounds-on-the-correction) $\Psi=7F_* /(2e)$. At $O$ take $u$ as local parameter. By the [single-mark argument](cyclic-elliptic-triple-single.md#4-necessary-vanishing-at-a-branched-infinity-point), $\bar A$ vanishes at $P,O$. We have
$$
 C=cq+du+E,\qquad \nu(c)>3,\quad \nu(d)>4,\quad \nu(E)\ge13/3,
$$
with the strict bound on $d$ from the [linear coefficient at infinity](cyclic-elliptic-triple-mixed-marks.md#1-simultaneous-bounds). Restriction to $q=0$ near $P$ and $u=0$ near $O$ detects $E$.

At $P$ choose a parameter $z$ and frame giving on reduction $q=z^3,u=z^5$, so $x=u/q=z^2$. Then $\bar B$ has order two with coefficient $V=\bar v(P)\ne0$. On a lift we use the normalizations
$$
                q_2=0,\quad q_3=u_5=1,\quad q_4=u_6=0 .
$$
They can be imposed étale locally. Translation controls $q_2$ with derivative three. The two constant scalings have weights differing by two. The linear frame change and quadratic parameter change give the same invertible block for the next two coefficients. These five conditions are all we use, so on reduction the initial coordinate specifications need only hold through the indicated orders.

Let $\delta\le1/3$ be largest such that with $z$ of weight $\delta$ one has
$$
            \mathrm{wt}(u,q,eA,B)\ \ge\ (5,3,5,2)\delta .             \tag{2}
$$
One can also use this definition without (1). There is a positive scale by the reductions. The pure $v$ difference is a unit times $C$, hence $\mathrm{wt}(C)\ge17\delta$ from the other terms of $\Psi$. Modulo $q$ the pure $u$ and $q$ terms have weights at least $25\delta,5+12\delta$. The remainder loses at most $2\delta$ on individual coefficients, by division in the scaled disk where $q$ has monic cubic initial polynomial. At $O$ the evaluation of $C$ has order at least five and $q_0$ has order greater than two. Thus
$$
                 \nu(E)\ge\min(23\delta,5,\nu(d)+3\delta)\ge15\delta .
$$
Taking the quotient by $q$ at $P$ gives $\nu(c)\ge14\delta$. Indeed the quotient of $C$ has weight at least $14\delta$, that of $du$ at least $\nu(d)+2\delta$ and that of $E$ has integral coefficients after division by an element of its global order.

In fact $\nu(d)>13\delta$. This is immediate below $4/13$. At or above it $\nu(c)>4$ and $\nu(E)\ge14/3$, so the [second infinity comparison](cyclic-elliptic-triple-branched.md#2-recovering-the-linear-coefficient-at-infinity) applies with $c_4=0$. It gives $\nu(C_1)\ge5$ at $O$, so $\nu(d)\ge\min(5,\nu(E))$, as needed. At $\delta=1/3$ this gives $\nu(d),\nu(E)\ge5$, and the same comparison gives
$$
             \nu(q_0)>3,\quad \nu(q_1)\ge5/3,\quad
             \nu(q_2),\nu(A_0)\ge1/3                                  \tag{3}
$$
at $O$. There are finitely many leading values of $q_2$ at order $1/3$ for given reduced data, by the equations for $m,a$ in that comparison.

## 2. A fifth power

Take $\nu(t)=\delta$ and $z=tZ$. Write $U,Q,L,M$ for the initials of $u,q,eA,B$ at (2), and $T$ for a monic quadratic to be determined. Then $Q$ is monic centered cubic, $U$ monic quintic and $L$ at most quadratic, of degree at most one below $1/3$.

In the quotient by $q$ through weight $15\delta$, the leading terms of weight $14\delta$ are $q^3(vu-Bq)$, apart from the correction involving $c$. The remaining mixed and pure terms at the next weight are $v^2\phi(u,eA)$, where $\phi(Y,L)=Y^3+3(Y+L)^3$. Here the quotient of $v^5E$ contributes at most a constant at that weight by integrality. The quotient of $v^5du$ is strict by Section 1. These comparisons follow also by using the replay before division. In particular $\nu(c)\ge15\delta$, since below that weight a nonzero constant from $v^5 c$ cannot cancel a multiple of $Q^3$. For this last comparison keep the whole multiple of $q^3$ together, so any cancellation within it preserves divisibility of its initial by $Q^3$.

Consequently the first weight gives
$$
                       U=QT,\qquad M=VT .
$$
At the next, reducing modulo $Q^3$ leaves
$$
                      (U+L)^3=\text{constant}\pmod{Q^3}.             \tag{4}
$$
Here $U^3$ disappears. If the constant is zero then $Q\mid L$, hence $L=0$. Otherwise $U+L$ is a unit modulo $Q$. Differentiation gives $Q^2\mid(U+L)'$, which forces this derivative to vanish by degree. Thus $U+L=Z^5+n$. The three distinct values of the cube root of the constant each have just one preimage, of multiplicity five. A repeated root of $Q$ would require at least six, so $Q$ consists of all three distinct preimages. Equivalently $Q=(Z+n^{1/5})^3-\xi$ for a nonzero $\xi$. Centering forces $n=0$, giving
$$
           Q=Z^3+b,\qquad T=Z^2,\qquad L=-bZ^2,\qquad b\ne0.          \tag{5}
$$

In particular **at any first scale below $1/3$, $L=0$ and $U=QT,\ M=VT$**, even without (1). Under (1) the only possible $Q,T$ below $1/3$ are $Z^3,Z^2$, so every potentially tight bound becomes strict. This proves $\delta=1/3$ under (1).

## 3. The reduced cover

At this endpoint $\bar A$ vanishes at least twice at $P$ by (2). Work in the meromorphic frame $q=1,u=x$ and multiply by $x^3$ to give hats. They have poles bounded by $9O$ and vanish on $3P$. Write $Y^2=I x+Jx^2+N x^3$ with $I N\ne0$, and
$$
 \widehat v=3x+2x^2+T_0(x)+S(x)Y,\qquad
 S=x(x^2+r x+d_0),\quad T_0=2x+g x^2+h x^3+k x^4 .
$$
Indeed the even part starts in degree two and the odd coefficient has degree three by the unit at $O$. Normalize its leading term by scaling $Y$. Put $Y=y z+O(z^3)$ with $y^2=I$. Then
$$
                V=d_0 y,\qquad v_1=[z]\bar v=2+g .
$$
The reduced equation is
$$
       2(x^5\widehat A+\widehat B)=3\widehat v^2+(3x^2+2x)\widehat v+x^7 .
$$
The odd part on the right is $T_0S$. The odd coefficient of $\widehat A$ is a multiple of $x^2$ since $\widehat A$ vanishes to order at least five at $P$, and has degree at most two since $\bar A(O)=0$. The odd coefficient of $\widehat B$ has degree at most three. Comparing degrees six through four gives
$$
             h=-kr,\qquad g=k(r^2-d_0),\qquad k r(r^2-2d_0)=-2.       \tag{6}
$$
Thus $k\ne0$ and $\bar A_2=ky/2\ne0$ at $P$ by degree seven. This excludes the zero case of (4), proving (5) with $b=-ky/2$. Also
$$
                     \ell=\bar B(O)/\bar v(O)=(2r+g d_0)/2 .
$$

## 4. The next coefficient at the triple point

Take $t^3=e$. Now $C/e^5$ is integral by Sections 1 and 2. Its reduction vanishes on $3P$ by the remainder estimate. In the meromorphic frame write
$$
         \overline{C/e^5}=\eta+\lambda x+\mu Y,\qquad \mu=-\ell^6.    \tag{7}
$$
These are the functions of pole order at most three at $O$, and the leading coefficient follows by evaluating at $O$ as in the [infinity comparison](cyclic-elliptic-triple-branched.md#2-recovering-the-linear-coefficient-at-infinity). In the local frame at $P$ write $D$ for the actual quotient of $C/e^5$ by $q$, and $G=v^3 D$. Its reduced first two coefficients are
$$
             G_0=V^3\eta,\qquad G_1=V^3\mu y+3V^2v_1\eta .
$$
The remainder of $C/e^5$ has coefficients of order at least $23/3-5=8/3$. Thus multiplication by $v^5$ before taking the quotient makes no difference at the orders used below.

Use the letters $U,Q,L,M$ also for the actual scaled sections before reduction. Work through order two in $t$, in characteristic five since $t^3=5$. By the normalizations, $Q$ has no degree four, and higher degrees are of order at least two in $t$. The quotient equation after division by $v^2t^{14}$ is
$$
 Q^3(U/v-Q M/v^2)+t\big(U^3+3(U+L)^3-G\big)
              +t^2 U Q^2(M-U)/v=0.                                 \tag{8}
$$
This follows by direct expansion. The error has order strictly greater than two in $t$. All quotient computations can use the monic preparation of the actual $Q$. In particular division by $Q$ or its powers preserves integrality in the scaled variable. Higher terms of $Q$ need not be set to zero.

Write $U=QT+tR$ by division, with $R$ of degree below three. To see divisibility of the remainder by $t$, (8) gives $U-QM/v=O(t)$ by multiplicativity of the Gauss valuation. Reduce (8) after dividing by $t$. Modulo the reduced $Q^3$ we get $G_0=-3b^5$. Since $Z^{15}+b^5=Q^5$ on reduction, the full row then gives
$$
                  \bar R\equiv -V T^3\pmod Q,\qquad T=Z^2 .
$$
Indeed divide the reduced row by $Q^3$ before taking this last remainder.

Set $W=U+L$. Now divide (8) by $t$ and reduce modulo the actual $Q^3$ through order one in $t$. The last term drops out since $Q$ divides the reduction of $U$. This gives
$$
                    3W^3-G+3t Q^2 T^2 R=0\pmod{Q^3}.
$$
Differentiate in $Z$ modulo $Q^2$. Since $W$ reduces to $Z^5$ and $b\ne0$, it is a unit there. Also $G'=tG_1$ through order one. Thus $W'=O(t)$ modulo $Q^2$. Through order one $W'$ has degree at most three by $u_6=0$ and characteristic five, so the estimate holds on all its coefficients. After division by $t$ and reduction,
$$
          9 Z^{10}\overline{W'/t}=G_1+6 V Q Q' Z^{10}\pmod{Q^2}.
$$
Here all polynomials on the right are reduced. Since $Z^{15}=-b^5$ modulo $Q^2$, the unique remainder for $9 b^5\overline{W'/t}$ is $-G_1 Z^5+6V b^5 Q Q'$. Its degree-five coefficient must vanish. Therefore
$$
                G_1=3 V b^5,\qquad
       (2+g-3d_0^2 I)(-k/2)^5=d_0^4\ell^6.                         \tag{9}
$$
The second equation substitutes $G_0=-3b^5$ and (7). The calculation uses divisibility, so variations of intermediate positive order smaller than one in $t$ are allowed.

## 5. The dimension bound

Equations (6) and (9) determine $k,h,g,I$ in terms of $r,d_0$. Write $d_0=D_0$ in the display below. The even part divided by three has zero coefficients in degrees five through seven. In degree seven this uses vanishing of the scalar degree two of $\widehat A$ by the double zero of $\bar A$ at $P$. Thus
$$
\begin{aligned}
 D_0^2 N+2rD_0 J+(r^2+2D_0)I+4k+2gh &=0,\\
 2rD_0 N+(r^2+2D_0)J+2rI+2gk+h^2 &=0,\\
 (r^2+2D_0)N+2rJ+I+2hk+2 &=0 .
\end{aligned}
$$
The first two have determinant $2D_0^2(D_0+r^2)$ in $N,J$. Off the zero set they give a unique pair. Substitution in the third gives a nonzero rational function, since at $r=D_0=1$ we have $I=1,J=4,N=1$ and the last left side is one. Its vanishing gives dimension at most one over the algebraic closure.

On $D_0=-r^2$, solve the first equation for $N$. The last left side is again a nonzero rational function in the two remaining parameters $r,J$. At $r=2,D_0=1$ the first equation gives $N=4+J$ and the last left side is one. This suffices also on the exceptional divisor. All remaining reduced data follow up to finite choices since the even and odd equations separate $x^5\widehat A$ from $\widehat B$ by degree. In particular these two finite-field computations are witnesses against identities, not point counts used to estimate dimension.

To pass to actual motions use the [graph argument](cyclic-elliptic-triple-mixed-marks.md#6-counting-parameters) over a base with $t^3=e$. In the normalized chart at $P$ adjoin all coefficients of
$$
       u_i/t^{5-i}\ (0\le i<5),\quad q_i/t^{3-i}\ (0\le i<2),
       \quad A_i/t^{2-i},\ B_i/t^{2-i}\ (0\le i<2).
$$
At $O$ adjoin $q_0/t,q_1/t,q_2/t$. These coordinates are integral on the lift, and the graph keeps the given divisor and fibers on reduction in the open set of the indicated units. Every lift to this chart satisfies (1). The extra graph values have only finitely many possibilities over the reduced data by (3), (5) and $U=QT,M=VT$. The graph is unchanged over the generic fiber, so no horizontal surface passes through such a lift.

## Replay

From the repository root, keeping assertions enabled, run

~~~sh
d=research/cyclic-triple-residual
python "$d/cyclic_elliptic_triple_both.py"
~~~

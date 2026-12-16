# One unramified common zero at infinity

**Result for review.** On the [fixed sextic](../../data/cyclic-triple-residual/instance.rec), assume the [triple-root plane](cyclic-elliptic-triple.md), smooth elliptic reduction at five, degree-four common divisor $D$ of $u,q$ and $v$ a unit on $D$. If $D$ contains a point over infinity of the residual pencil $x=u/q$ and this fiber is unramified, **there is no characteristic-zero lift**. This includes arbitrary coefficient ramification and nonbirational projections. [Section 4](#4-necessary-vanishing-at-a-branched-infinity-point) gives a necessary condition when the fiber at infinity is branched.

The [full infinity fiber](cyclic-elliptic-triple-infinity.md) has already been excluded. Here let $D=J+O$ with a single point $O$ in that fiber. Then $J$ has degree three over zero by (1) of that note. Keep $e=5$, $\nu(e)=1$ and the same frames and scale notation. The main point is to control the three local roots of $q$ even if two of them are closer to each other than to the third.

## 1. Estimates on disks

At any point of $J$ use a local frame and parameter $z$ in which $q$ reduces to $z^n$, with $n\le3$ the multiplicity. After a finite extension the actual $q$ is a unit times $\prod_{i=1}^n(z-z_i)$ by preparation, and $\nu(z_i)>0$. For $r>0$ the locus $\nu(q)\ge r$ consists of disks about these roots. The disk at $z_i$ has radius in valuation units $\rho_i$ determined by
$$
                  \sum_j\min(\rho_i,\nu(z_i-z_j))=r .
$$
Indeed take a nearest root to any point. Coincident disks count once. On each disk use the minimum term valuation after translating to the center and scaling by an element of valuation $\rho_i$. This is the Gauss valuation. Products add valuations by reduction to polynomials over the residue field. We have $\rho_i\ge r/n$ and the initial polynomial $Q$ of $q$ has degree $m$ equal to the number of roots in that disk, with multiplicity. The initial polynomial of any integral series of order $s$ has degree at most $\lfloor s/\rho_i\rfloor$. If its reduction vanishes to order $d$, its initial polynomial has degree at most $d$ by preparation.

Two estimates will be used.

* If an integral series $f$ has order at least $L$ on all these disks, its remainder modulo $q$ has every coefficient of order at least $L-r+r/n$. To see this write $P$ for the monic product. The remainder in variable $X$ is the sum at the roots of $P$ of the residues in $z$ of
  $$
                  \frac{f(z)}{P(z)}\frac{P(z)-P(X)}{z-X}\,dz.
  $$
  For polynomials this follows by division and the coefficient of $z^{-1}$ at infinity, including repeated roots. It extends to integral power series by truncation since the roots have positive valuation. The sum over a disk is the Laurent coefficient of exponent $-1$ about its center just outside that disk, by partial fractions. This coefficient has order at least $L-r+\rho_i$, by taking the limit of the Gauss estimates from outside. The difference quotient has integral coefficients, and the last summand in this bound is the scaling of $dz$.
* If $u$ reduces to order $d$, some disk has $u$ of order at most $dr/n$. Indeed start at radius zero in valuation units and follow the disks as they split. Along each interval the derivatives with respect to the radius of the valuations of $u,q$ are the counts of their roots inside. This follows by factoring the two prepared polynomials. At each split follow a child with positive $q$ count and ratio of counts at most the parent ratio. Such a child exists by summing counts, including children with only $u$ roots. Starting with $d/n$ and stopping at $q$ valuation $r$ proves the assertion.

## 2. Forcing the nonzero cubic value

In the meromorphic frame $u=x,q=1$, multiplication by $x^{-2}$ at $O$ gives reduced $u=1/x,\ q=1/x^2$. Thus $u$ is a local parameter there. As in [the two-fiber estimates](cyclic-elliptic-triple-infinity.md#1-local-coordinates-and-bounds-on-the-correction), take the largest $0<\delta\le1$ such that the first two coefficients of $q$ at $O$ have orders at least $2\delta,\delta$ and $u$ has order at least $\delta$ on all the disks at $J$ for $r=\delta$. Small positive scales work because $u/q$ vanishes at the reduced points. The conditions are closed by continuity of the disk valuations.

Again write $C=cq+du+E$, with a four-dimensional complement detected by restriction to $q=0$ near $J$ and $u=0$ near $O$. The first three coefficients of $C$ at $O$ have orders at least $5\delta,4\delta,3\delta$. For its restriction at $J$ use the pure differences, since all other terms have a factor $q$. More precisely modulo $q$, $C$ is the restriction of an integral series of order at least $5\delta$ on the disks, by the five factors of $u$ or $u+eA$, the term in $e^5 B^6$ and inversion of the unit multiplying $C$. Thus the coefficients of the restriction have order at least $13\delta/3$. Those of $u$ modulo $q$ have order at least $\delta/3$.

The three inequalities of the linked estimates apply with $9\delta/2$ replaced by $13\delta/3$ and $\delta/2$ by $\delta/3$. Thus
$$
                      \nu(E)\ge13\delta/3,\quad \nu(c)\ge3\delta,\quad
                      \nu(d)\ge4\delta .
$$
For $\delta<1$ the infinity comparison still gives strict inequalities on both small coefficients of $q$ and $\nu(c)>3\delta$. On each disk of $J$ the equation at weight $4\delta$ now forces the initial $u$ at weight $\delta$ to vanish, since $Q$ is nonzero and $v$ is a unit. All the inequalities can be continued past $\delta$, impossible. At $\delta=1$ the same [infinity calculation](cyclic-elliptic-triple-infinity.md#2-the-forced-coefficient-at-infinity) gives
$$
                                c_*=\overline{c/e^3}=\bar v(O)^3\ne0.
$$
All these comparisons need only one point at infinity.

If $J$ has a simple point, the fiber over zero is unramified and there $q$ is a parameter with reduced $u=q^2$ in the local frame. The [simple point argument](cyclic-elliptic-triple-infinity.md#3-decreasing-the-weight-at-zero) applies just at this point since $\nu(E)>4$. Explicitly, at the smallest $1/2\le r\le1$ giving $u$ order at least one, an affine initial $U$ for $r>1/2$ would have to be constant by cubic contact of order three. At $r=1/2$ the initial $U$ is divisible by the scaled $q$ and then by its cube, inconsistent with its quadratic coefficient.

## 3. A triple point

It remains that $J=3P$. The reduced $u$ has order $d_0=4$ or 5 according as the pencil at zero is unramified or ramified. Take the smallest $r$ for which $u$ has order at least one on every disk of $q$ at $P$. Then
$$
                              3/d_0\le r\le1
$$
by Section 1. On at least one disk the initial $U$ of $u/e$ is nonconstant. Otherwise slightly enlarging each disk preserves the lower bound by continuity and strictness on every nonconstant term. There are finitely many disks and the higher terms have orders tending to infinity uniformly near these positive radii.

Put $V=\bar v(P), a=\bar A(P)$ and
$$
             H(Y)=Y^3+3(Y+a)^3-V^3c_*.
$$
It has no triple root, so there is at most one double root. Use the [two weight comparisons](cyclic-elliptic-triple-infinity.md#3-decreasing-the-weight-at-zero), now on each disk. When taking the initial polynomial divide $q$ by an element of valuation $r$ to obtain $Q$. At $r=2/3$ use $\pi^2$ with $\pi^3=e$. A scalar unit in the definition of the initial polynomial $M$ for $B$ can be absorbed in $M$.

**For $r>2/3$**, $B$ has order at least $3-4r$ since otherwise the pure $q^5B$ term is alone. The equation at weight $3+r$ gives
$$
                           V^2 H(U)=M Q^4
$$
with $\deg M\le1$ since $2\rho_i\ge 2r/3>3-4r$. Use a disk with $U$ nonconstant. Its degree is at most four, and comparing degrees gives just $(\deg Q,\deg U,\deg M)=(2,3,1)$ or $(3,4,0)$. In the first case a double zero of $Q$ needs contact at least four with a root of $H$. Two distinct zeros would both require the unique double value, with total contact at least four. Both alternatives are impossible for degree three. In the second case take any simple root $b$ of $H$. Then $U-b$ must be a fourth power up to scale. But the fiber over a different root must have all multiplicities at least two, impossible since $U'$ vanishes only over $b$.

**For $r=2/3$**, $B$ has order at least $1/3$ by the same argument, and
$$
                       V^2 H(U)+V U Q^3-M Q^4=0,\qquad \deg M\le1 .
$$
Again use a disk with $U$ nonconstant of degree at most four. The [degree check](cyclic_elliptic_triple_single.py) uses $3\deg U\le\max(\deg U+3m,1+4m)$ with $m=\deg Q$. At a root of $Q$ of multiplicity $k$, contact with the corresponding root of $H$ of multiplicity $l$ is at least $\lceil 3k/l\rceil$. The sum of contacts minus one per point is bounded by $\deg U-1$ by the derivative. Those going to the unique double value also have sum at most $\deg U$. Enumerating the partitions of $m\le3$ leaves only a quadratic $Q$ with a repeated root, and $U$ of degree three taking the double value $b$ of $H$ there.

There is a second disk with $m=1$, so its $U$ must be constant. The same equation forces this constant to be zero, first by $H(U)=0$ modulo $Q$, then by $V U=M Q$. Consequently $H(0)=H(b)=H'(b)=0$. Here $a,b\ne0$, and for $s=a/b$ the last two comparisons give $1+3s^2=1+3(1+s)^2=0$, impossible.

**For $r<2/3$**, $B$ must have order at least $1-r$ and $Q$ divides $U$ by the comparison at $1+4r$. The terms through weight $3+r$ modulo $q^4$ imply $Q^3\mid H(U)$. In using this comparison one can keep all the multiples of $q^4$ together. Their sum has order at least $3+r$ by the equation, so its initial polynomial is divisible by $Q^4$, even if lower terms canceled. Thus $H(0)=0$ and $H'(0)\ne0$, forcing $Q^3\mid U$.

On the nonconstant disk $\deg U\le5$, so $m=1$. Preparation shows that at least three of the five $u$ roots lie inside this disk. Take a nearest other $q$ root at distance of valuation $\xi<\rho_i$. Its disk has radius in valuation units at most $\rho_i$, since the sum defining that radius is at least $r$ at $\rho_i$ by the ultrametric inequality. Moving to that disk decreases the contribution of each of these three roots to the order of $u$ by $\rho_i-\xi$. Each of the other at most two roots can increase its contribution by at most the same amount. This makes the order strictly less than one, a contradiction.

## 4. Necessary vanishing at a branched infinity point

Suppose instead the fiber at infinity is $2O$ and $D=J+O$, still with multiplicity one at $O$ in $D$. Then **on any actual lift the reduction of $A$ vanishes at every point of $D$**. This asserts pointwise vanishing only. The reduction of $A$ vanishes at $O$ by (1) since $u$ has order one and $q$ order three there. We give the argument at $J$.

Keep the same decomposition $C=cq+du+E$ and include $\nu(c)\ge3\delta$ among the conditions defining $\delta$. A positive scale exists because $C$ reduces to zero. The quadratic coefficient of $q$ at $O$ now reduces to zero, so the third inequality used to deduce this bound on $c$ in Section 2 is unavailable. With the bound imposed, the first two inequalities still give $\nu(E)\ge13\delta/3,\ \nu(d)\ge4\delta$. At weight $5\delta$ at $O$ the initial $q/T^2$ is $l Z+b$, where $u=TZ$ and $\nu(T)=\delta$. The coefficients in degrees four and three still give $l=b=0$ since $\bar A(O)=0$ and $\bar v(O)\ne0$.

Temporarily divide all valuation units by $\delta$ so $T$ has order one and $e$ order at least one. Put $c_*=\overline{c/T^3}$. If $c_*\ne0$, repeat Sections 2 and 3 at $J$ with $a=\overline{eA/T}$ at each mark. The weight comparisons remain valid since increasing the order of $e$ can only suppress error terms. In the two terms involving $u+eA$ this simply replaces $a$ as indicated. In the comparison at $r=2/3$ use a cube root of $T$ for the scales. All contradictions there only use $c_*\ne0$. Hence $c_*=0$. If $\delta<1$ then $a=0$, and the disk comparison at $r=\delta$ in the original units makes the remaining bounds on $u$ strict as in Section 2. This contradicts maximality. Thus $\delta=1$ and $\nu(c)>3$.

Now if $\bar A$ is nonzero at one point of $J$, work just at that point. The cubic $H(Y)=Y^3+3(Y+a)^3$ has three simple roots since $a\ne0$, and $H(0)\ne0$. The simple point comparison of Section 2 still rules out a simple mark. For a triple mark all the degree arguments in Section 3 still apply. In the case $r<2/3$ there is already a contradiction from $H(0)=0$ being necessary. At $r=2/3$ the only exceptional pattern needs a double root of $H$.

Finally a double mark must be over an unramified zero, so $q,u$ reduce to orders two and three. Here $r\ge2/3$ by the ratio of root counts. On a disk with $U$ nonconstant its degree is at most three, and $\deg M\le1$. For $r>2/3$ even a simple root of $Q$ would need contact at least four. For $r=2/3$ the contact enumeration already covers disks of degrees one and two, and again the exceptional pattern requires a double root. This proves the claimed vanishing.

The remaining problem is whether a family with two motions can actually pass through these branched configurations. Higher multiplicities of the vanishing of $A$ and the first nonzero order of $c$ are not settled by this argument.

## Replay

Run with assertions enabled from the repository root using Python, NumPy and SymPy.

~~~sh
d=research/cyclic-triple-residual
python "$d/cyclic_elliptic_triple_infinity.py"
python "$d/cyclic_elliptic_triple_single.py"
~~~

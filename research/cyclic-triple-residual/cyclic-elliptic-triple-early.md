# Earlier scales at the triple point with two branched fibers

**Necessary conditions for review.** Use the [both-branched configuration](cyclic-elliptic-triple-both.md), dropping all four bounds (1). Suppose the largest $\delta$ in (2) there is below $1/3$. Then the first cubic $Q$ has a repeated root over the algebraic closure, and the quadratic $T$ vanishes at that root. More precisely:

* If $Q$ has a triple root then $Q=Z^3$ and $T=Z(Z-a)$ with $a\ne0$.
* If $Q=(Z-a)^2(Z-b)$, $a\ne b$, then $b=-2a$ and $T(a)=0$. Either $T(b)=0$ too, or the first nonzero term of the scaled $eA$ is quadratic with simple roots $a,b$ and enters strictly before the next order $\delta$. The latter requires $\delta>1/4$.

Thus three distinct roots cannot be the first separation even with arbitrary coefficient ramification. The later [double](cyclic-elliptic-triple-clusters.md) and [triple](cyclic-elliptic-triple-deep.md) comparisons exclude both alternatives, including further separation. See the [polynomial checks](cyclic_elliptic_triple_early.py).

## 1. The first remainder

Take $\nu(t)=\delta$ and $z=tZ$. Put $\mathcal Q=q/t^3,\ \mathcal U=u/t^5$. By [the first two comparisons](cyclic-elliptic-triple-both.md#2-a-fifth-power) their reductions are $Q,QT$ with $Q$ monic centered cubic and $T$ monic quadratic. Also $B/t^2$ reduces to $VT$ and $eA/t^5$ reduces to zero. Define
$$
              \rho=\mathrm{wt}(eA)-5\delta,\qquad \gamma=\min(\rho,\delta)
$$
where the weight is in $z$ at $\delta$. Here $0<\rho\le1-3\delta$. Indeed if $\bar A_1\ne0$ we have $\rho\le1-4\delta$. Otherwise the [odd equation of the cover](cyclic-elliptic-triple-both.md#3-the-reduced-cover) gives $\bar A_2\ne0$. Only $\bar A(P)=\bar A_1=\bar A(O)=0$ is needed for that argument.

Divide $\mathcal U=\mathcal Q\mathcal T+\mathcal R$ on the scaled disk with remainder degree below three. Then
$$
                 \mathcal R=O(t),\qquad
                 \overline{\mathcal R/t}=-VT^3\bmod Q.                \tag{1}
$$
For details, write $\Psi$ as its specialization at $C=0$ plus a unit times $C$, whose unit reduces at $P$ to $-V^5$. Use the ordinary quotient by $q$. The term $q^3(vu-Bq)$ has weight at least $14\delta$. At weight $15\delta$ the other terms give $V^2(QT)^3$ and possibly a constant from $c$. Here $\nu(E)>15\delta$ by the restriction estimate since $\delta<1/3$, and $\nu(d)>13\delta$ as before. Reduction modulo $Q^3$ forces the constant to vanish. Divide by $t^{15}$ and reduce, so the first term contributes $Q^3$ times the reduction of $(v\mathcal U-(B/t^2)\mathcal Q)/t$. This last ratio is integral by multiplicativity of the Gauss valuation. Dividing through by $Q^3$ gives (1) after taking the remainder modulo $Q$.

## 2. Giving an extra weight to the cubic

In the integral ring of restricted series in $Z$, expand in powers of the actual $\mathcal Q$ with coefficients of degree below three by successive division. Give $\mathcal Q$ weight $\gamma$ and retain the ordinary minimum coefficient valuation on those coefficients. Equivalently, choose $\nu(s)=\gamma$ with $s=t$ if $\gamma=\delta$, substitute $\mathcal Q=sY$ and reduce using the monic preparation in $Z$. The residual algebra is
$$
                  \big(\overline{\mathbb F}_5[Z]/Q\big)[Y] .
$$
This calculation only uses lower bounds on products. Division by the monic cubic on reduction, iterated at increasing precision, keeps coefficients integral. In a product of two coefficient polynomials, any carry to the next power of $\mathcal Q$ increases weight by $\gamma$. Thus multiplication of initial expressions takes place in the displayed algebra even for nonreduced $Q$. Taking the quotient by $q$ drops the constant coefficient in $\mathcal Q$, shifts the rest down one place and loses at most $3\delta+\gamma$ in weight.

Write $R,L$ for the reductions of $\mathcal R/s,eA/(t^5s)$ respectively. They have degree at most two by (1) and $\gamma\le1-3\delta$. In particular if $\gamma=\rho$ then $L$ is nonzero, with degree two possible only for $\rho=1-3\delta$. We have
$$
       \frac{u}{t^5 s}\ \longmapsto\ TY+R,\qquad
       \frac{eA}{t^5s}\ \longmapsto\ L .
$$

Apply the quotient by $q$ and use degrees below three in $Y$ through weight $15\delta+3\gamma$. All terms with $q^4$ before division disappear in this comparison. At $C=0$ the only remaining contribution is from $v^2 q\phi(u,eA)$, with $\phi(X,L)=X^3+3(X+L)^3$. The replay checks the other terms before division through $18\delta+4\gamma$ at the vertices of $0\le\gamma\le\min(\delta,1-3\delta)$, subdividing at $5\delta+\gamma=1$ for the bound on $A$. The coefficients are affine in the weights on each polygon, and the inequalities are strict at positive $\delta$.

For the unit times $C=cq+du+E$, the quotient from $E$ still has global coefficient bound $\nu(E)$, by ordinary integral division before scaling. This exceeds $15\delta+3\gamma\le3+6\delta$ by $13/3$ below $2/9$, and at or above $2/9$ by $\min(23\delta,5,4+3\delta)$. The quotient from $du$ has weight at least $\nu(d)+2\delta$. This exceeds the smaller of $\nu(c)$ and $15\delta+3\gamma$:

* For $\nu(c)\le4$ use $\nu(d)>4$.
* For $\delta\le1/4$ use $13\delta+3\gamma\le16\delta\le4$.
* Otherwise $\nu(c)>4$ and $\nu(E)>14/3$, so the [infinity comparison](cyclic-elliptic-triple-branched.md#2-recovering-the-linear-coefficient-at-infinity) gives $\nu(d)\ge\min(5,\nu(E))>13\delta+3\gamma$.

Consequently $\nu(c)\ge15\delta+3\gamma$ and the only possible contribution at equality is a scalar. We obtain
$$
                     \phi(TY+R,L)=\text{constant}\pmod{Y^3,Q}.          \tag{2}
$$

## 3. Multiplicities

If $\gamma=\delta$, (1) gives $R=-VT^3\bmod Q$. At any root of $Q$ where $T$ is nonzero, the coefficients of $Y^2,Y$ in (2) require
$$
                   4R+3L=0,\qquad R^2+3(R+L)^2=0.
$$
The first gives $L=2R$ and the second gives $3R^2=0$, contrary to (1). Hence every root of $Q$ is a root of $T$. There are at most two distinct roots.

If $\gamma<\delta$, then $R=0$ and $L\ne0$. The positive coefficients imply $Q\mid T^2L,\ TL^2$. If the scalar in (2) is nonzero then $L$ is invertible modulo $Q$, forcing $Q\mid T$, impossible. Thus also $Q\mid L^3$. Again $Q$ has at most two distinct roots. With two distinct roots $L$ is quadratic and has a simple zero at each, so $T$ vanishes at the double root by $Q\mid T^2L$. Here $\rho=1-3\delta<\delta$, giving the claimed lower bound on $\delta$. At a triple root $L$ has order at most two so $T$ must again vanish there.

Centering gives the stated forms of $Q$. For $Q=Z^3$ the case $T=Z^2$ would make every potentially limiting coefficient in the definition of $\delta$ strict, a contradiction. This proves the two alternatives.

## Replay

From the repository root with assertions enabled, run

~~~sh
d=research/cyclic-triple-residual
python "$d/cyclic_elliptic_triple_both.py"
python "$d/cyclic_elliptic_triple_early.py"
~~~

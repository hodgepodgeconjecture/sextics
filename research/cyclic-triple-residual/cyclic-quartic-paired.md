# Higher lifting on the 108 paired planes

Together with the [plane calculation](cyclic-quartic-planes.md), the following proves that **any surface of degree-two sections must reduce entirely to a rank-one system of projected rows**. This concerns the pair cover of the protected sextic, not arbitrary curves. We use the [section equations](cyclic-quartic-sections.md#equations), including the two marked evaluations. All valuations and estimates below allow arbitrary ramification.

Write $z=\alpha T+\sigma$, $i=\beta j+\omega$ for the two paired coordinates, with $\alpha^6=\beta^6=-1$ lifted exactly. Use $\nu(5)=1$ until the last calculation. Put
$$
 D=s^2t^2(s^2+t^2),\quad A=s^2-t^2,\qquad k=5/7.
$$
The central term of $v T^3 xy$ on the plane is $\alpha\beta T^4 j^2$. Here $v,x,y$ refer to the three base coordinates other than $T$. The remaining open reductions have $T=A$ after scaling. Throughout, $O(\lambda)$ denotes a multiple of $\lambda$ in the valuation ring, and $o(\lambda)$ a multiple of strictly higher valuation.

## Below one third

Let $b=\nu(B)$ with $0<b<1/3$. By the preceding calculation the reduction has
$$
                 T=A,\qquad j=cA+d st,\quad d\ne0 .
$$
Let $\tau$ denote the $st$ coefficient of $B$. The other two coefficients have valuation at least $1-2b$. The transverse changes $\sigma,\omega$ are $O(\tau^3)$. In the lift the marked equations $T^3+vxy=0$ at $s=\pm t$ force $T=O(\tau^3)$ at those evaluations. Indeed $vxy=(\alpha T+\sigma)(\beta j+\omega)j$ and $j$ is a unit there. Normalize the $s^2$ coefficient of $T$ to one and write
$$
              T=A+O(\tau^3),\qquad j=c A+d st+f t^2 ,
$$
using actual lifts for $c,d$ and $f$ of positive valuation or zero.

For a degree-twelve form $E$ let $E_i$ be its coefficient of index $i$ in $t$. Choose the exact relation $n=(n_0,n_1,1)$ killing the two coefficient rows of $T,j$. We have $n_0=1+O(\tau^3)$ and $n_1=-(f+O(\tau^3))/d$. Apply the projections
$$
            \pi_i(E)=n_0^5 E_i+n_1^5 E_{5+i}+E_{10+i},
                 \qquad i=0,1,2 .
$$
Each projection kills $T^5 S_2$ and $j^5 S_2$ modulo five by the fifth power identity. In particular their values on the linear terms of the transverse changes have valuation at least $1+3b$.

First compare the equation in valuation $3b$. Only the two linear changes and $\tau^3(st)^5(s^2+t^2)$ contribute. Since $T,j$ reduce to $A,cA+d st$, it follows that $\omega/\tau^3$ reduces to $w(s^2+t^2)$ with $\beta^5d^5 w=1$. Likewise $\sigma/\tau^3$ reduces to a multiple of $s^2+t^2$.

We claim $15b>1$. Otherwise compare $\pi_1$ at order $15b$. Of the pure sixth powers the terms of orders two to four in $\sigma,\omega$ have a factor five. The terms of order six have higher valuation too. The fifth terms, after division by $\tau^{15}$, give $2\beta d w^5\ne0$ in the residue field. The contribution involving $T$ is zero. The mixed sextic at order one has zero reduced $\pi_1$, since the indices 1 and 11 of $A^4(cA+d st)^2$ cancel. The terms involving $kR,kR^2,k^2$ have higher valuation. For $D B^3$ the outside indices 1 and 11 vanish and index 6 has valuation at least one, since it needs at least one outside coefficient of $B$. Its multiplier $n_1^5$ is in the maximal ideal. This is the required contradiction.

Now apply $\pi_0$ at order one. The left side $M$ has valuation exactly one there, since the indices 0 and 10 of $A^4(cA+d st)^2$ sum to $d^2$. On the right, index 10 of $D B^3$ has valuation at least $3(1-2b)>1$, index 0 vanishes, and index 5 has valuation $3b$. Hence
$$
               \nu(n_1)=\nu(f)=h=(1-3b)/5<3b .
$$
Finally add indices 3 and 9 and divide by $k$. In these positions all the pure sixth powers before division have coefficients divisible by five, so their paired contributions after division are $O(\tau^3)$. The mixed sextic gives $4\alpha\beta d f+O(\tau^3)$. The leading $\tau(st)^2 M_1$ contributions cancel when $f=0$ and $T=A$, since the two required terms of a quartic in $A,st$ are opposite. The error has valuation greater than $h$. The leading $(st)^4 M_2$ misses these indices, and every term using an outside coefficient of $B$ in $R M_1$ or $R^2M_2$ has valuation greater than $h$. The two indices of $D B^3/k$ have valuation at least $1-3b=5h$. Also $k(st)^2J^2$ has valuation at least one. This leaves the sole term of valuation $h$, a contradiction.

## At or above one third

In the reduction write $j=c A+d K$, with $d\ne0$ and $K=s^2+z_0 st+t^2$ or $K=st$. This exhausts the lines modulo $A$. Use (4) of the plane calculation with basis $A,K$, absorbing the nonzero coefficient $\alpha\beta d^2$ into the scale of the reduced cubic root. Thus for some $B'=a s^2+b st+c' t^2$,
$$
               E=D B'^3-A^4 K^2\in A^5 S_2+K^5 S_2 .
$$
For finite $z_0$, set the four missing coefficients of $E$ to zero and impose $z_0^5(E_i+E_{10+i})-2E_{5+i}=0$ for $i=0,1,2$. The [replay](cyclic_quartic_paired.py) finds in this ideal
$$
 (z_0^2+1)^4,\quad a-b(z_0^7+z_0^5+z_0^3),\quad
 c'-b(z_0^7+z_0^5+z_0^3),\quad b^3-z_0^7+z_0^5+z_0.
$$
For $K=st$ the analogous ideal contains one. Thus $z_0=\pm2$, $B'$ is a nonzero multiple of $K$, and $\nu(B)=1/3$. After $t\mapsto-t$ if necessary we have $K=(s+t)^2$. Only the two free coordinates $c,d$ remain on each such reduction. Excluding a lift over their general point suffices to rule out a surface. This argument uses dimension of the special fiber of a horizontal closure, as in the degree-one proof.

### The common zero of the two base forms

Take $\epsilon^3=k$ and now normalize the valuation by $\nu(\epsilon)=1$. Set $x_0=s+t$, $y_0=s-t$, and work with $y_0=1$, $x_0=X$. Then $st=(X^2-1)/4$, $D=(X^2-1)^2(X^2+1)/32$. The other marked point $y_0=0$ has unit $j$ so $T$ there is $O(k)$ as before. Write the actual lifts as
$$
\begin{aligned}
 T&=X+r+O(k)X^2, & j&=cT+d(X^2+p),\\
 B&=\epsilon(a X^2+b X+c_0), &
 \sigma&=k\sigma_0,\qquad \omega=k\omega_0 .
\end{aligned}
$$
Here $r,p,b,c_0$ reduce to zero, $a,d$ are units, and the reductions of $c,d$ can be taken general. Coefficients are indexed in increasing powers of $X$.

Divide the section equation by $k$. The pure sixth powers contribute
$$
   6\alpha^5 T^5\sigma_0+6\beta^5 j^5\omega_0
$$
plus terms of order at least two in $\sigma,\omega$ before division. In the reduction, positions 5, 8 and 10 give respectively
$$
 \alpha^5\sigma_0(0)+c^5\beta^5\omega_0(0)=0,\qquad
 a^3/32=-\alpha\beta d^2,\qquad
 d^5\beta^5\omega_0(0)=-a^3/32.                               \tag{6}
$$

Here are the estimates for the next terms. Take $\lambda$ of valuation $\min(1,\nu(p),\nu(r))$. We will use only $\nu(\lambda)\le1$.

1. At index 9 the right side from $D(B/\epsilon)^3$ is $b(2a^2+ac_0+b^2)/32$ modulo five. The pure linear changes have no index 9 modulo five. The term $\alpha\beta T^4 j^2$ has degree at most eight up to $O(k)$, and all other contributions are $O(\epsilon)$. Hence $b=O(\epsilon)$.
2. At index 4 the same cubic expression has linear term $3a^2 c_0/32$, with the rest in $(b^2,c_0^2)$. The ordinary mixed sextic has coefficient $O(\lambda^2)$ since two constant factors are required. In $RM_1$ the term with $c_0$ can be absorbed and the other contributions have valuation at least $2\nu(\lambda)$. The term $R^2 M_2$ has at least that valuation. Thus $c_0=O(\lambda^2)$.
3. At $X=0$, compare modulo $o(\lambda^5)$. The ordinary mixed term and the cubic right side are $O(\lambda^6)$. The $R$ terms have higher valuation than $\lambda^5$ by $R(0)=O(\epsilon\lambda^2)$. The marked quotient $J=\ell/X$ has $J(0)=O(\lambda^2)$ by taking the first coefficient of the cubic. The higher pure terms also disappear, by their powers of $k$ and the remaining powers of $T(0),j(0)$. In the two linear pure terms use (6) and $j(0)=cr+dp$. Only the nonzero multiple $-a^3 p^5/32$ can remain at this order. Hence $p=o(\lambda)$. Now $\ell(0)=0$ gives $(1+\alpha\beta c^2)r^3=o(\lambda^3)$. The prefactor is a unit at general $c$, so $r=o(\lambda)$ too. This forces $\nu(\lambda)=1$.

At index 9 the first-order term on the left now comes just from $R M_1$. After removing the unit $a/4$, it is the ninth coefficient of
$$
 (X^2-1)X^6\left(v_0 y_0'^3+y_0'\right),
$$
where $(v_0,y_0')$ is the pair of original coordinates $(v,y)$ on the plane after factoring out $X$. Up to nonzero constants these slots are $(1,c+dX)$, $(c+dX,1)$ or $(c+dX,c+dX)$. In every case the coefficient of $d$ in degree zero in $c$ is nonzero, as checked in the replay. Thus $\nu(b)=1$ at the general point. Returning to index 4, the other side has order greater than two because $p,r=o(\epsilon)$ and $T,j$ have constant terms of order greater than one. We obtain
$$
                       c_0=-b^2/a+o(\epsilon^2).
$$

Now take index **one**. The right side from $D(B/\epsilon)^3$ has coefficient $3 b c_0^2/32$ of valuation exactly five. Every other term has valuation greater than five. For the pure linear changes this follows from the fifth powers of the constant terms and the factor five on their first derivatives. The next pure terms have at least the powers of $k$ from the changes and the binomial coefficients. In the ordinary mixed term five constant factors are needed, all of order greater than one. In $RM_1$ and $R^2M_2$ use $R(0)=O(\epsilon^3)$ and $[X]R=O(\epsilon^2)$. Finally $J(0)=O(\epsilon^2)$ and $[X]J=O(\epsilon)$, giving order at least six in $k(st)^2 J^2$. This contradiction finishes the exclusion.

## Replay and remaining boundary

~~~sh
python research/cyclic-triple-residual/cyclic_quartic_paired.py
~~~

The replay checks the coefficient identities and finite ideals used above. The valuation and dimension arguments are given here. What remains for this section degree is the rank-one boundary $X=pH(s,t)$ with $H$ quadratic. It cannot be discarded merely because the projected map has collapsed in the reduction.

# Two tangent directions at rational points over the field of 25

For a possible surface of [degree-two sections](cyclic-quartic-sections.md) of the protected member, the [exceptional point calculation](cyclic-quartic-points.md) leaves 126 possibilities with $X=pH$ in the reduction, $p$ fixed and $[H]$ general. **All 108 with $T$ nonzero are excluded.** The other 18 have two coordinates zero. For these the argument below also restricts the small-valuation case to a single isotropic direction at both ends.

## The tangent plane

Write $p_j=1$, using $j=T$ if possible. Use the pairing $[u,v]=u^{[5]}\cdot v$ and the norm $F_0(u)=[u,u]$. Let $d=e_j-p/2$, so $[p,d]=[d,p]=1$ and $[d,d]=0$. Take the complement $N=\langle p,d\rangle^\perp$. It consists of the vectors orthogonal to $p$ with coordinate $j$ zero. The form on $N$ is nondegenerate. All these choices are over the field of 25, and the same formulas define the semilinear pairing on arbitrary extensions.

Use an unramified lift of this basis and the coefficient of $p$ in that basis as the actual lift of $H$. In the [ordinary endpoint notation](cyclic-quartic-collapsed.md#estimates-at-the-two-roots) we have
$$
 X=P lm+Y l^2+Z m^2,\qquad s=l+m,\quad t=x l+y m,\quad A=s^2-t^2 .
$$
Use a common scaling to normalize $H=lm$ after rescaling the two axes. The letters $x,y$ in the binary substitution denote the two general endpoints. The lifted $p$ coefficient of $P$ is one and those of $Y,Z$ are zero. The ordinary estimates use only that normalization and the leading term $p$ of $P$. Write $e=\nu(Y)\le f=\nu(Z)$, $h=\nu(b_1)$, $B=b_0l^2+b_1lm+b_2m^2$. In particular
$$
 \nu(b_0)\ge 2e,\qquad \nu(b_2)\ge 2f,\qquad
 h> f,\qquad h\ge\min(2e,e+1/3).
$$
Let $\nu(\lambda)=e$ and $n,m'$ be the reductions of $Y/\lambda,Z/\lambda$. Both belong to $N$ by indices 5 and 7, and $m'=0$ is allowed. At the marks first obtain $\ell(P)=O(\lambda)$, then
$$
 d\ell_p(n)l^2+u lm+d\ell_p(m')m^2\in\langle A\rangle,\qquad
 u=\overline{\ell(P)/\lambda}.
$$
The derivative on $N$ is nonzero. For $p_T=0$ it is proportional to the missing coordinate other than $T$. For $p_T=1$ see the explicit formula below.

## Small valuation, independent directions

Let $e\le 1/4$ and take $n,m'$ independent. For $B_*=\overline{B/\lambda^2}$ and $E_i$ the coefficients of $DB_*^3$ in these axes, at indices $0,2,10,12$ we get the matrix
$$
 \begin{pmatrix}E_0&E_2\\E_{10}&E_{12}\end{pmatrix}
 =
 \begin{pmatrix}[n,n]&[n,m']\\ [m',n]&[m',m']\end{pmatrix}.
$$
This is invertible, so $B_*\ne0$. Also $E_3=E_9=0$. We need one more equation using the two positions next to the ends.

Write $P=\widetilde p+V$ with the chosen lift. We claim $\nu(V)\ge e$. Indeed index 6 gives $p^{[5]}\cdot\bar V_{\rm lead}=0$ if $\delta=\nu(V)\le e$. The terms besides the linear term in $V$ have higher valuation than $\delta$, including the constant lifted norm of valuation at least one. Thus this leading vector belongs to $N$. Indices 5 and 7 give $P^{[5]}\cdot Y,P^{[5]}\cdot Z$ of valuation at least $\min(1+e,6e)$. Replacing $P$ by $\widetilde p$ changes these products by terms of valuation at least $e+\min(1,5\delta)$. On raising to the fifth power we get
$$
 \nu(\widetilde p\cdot Y^{[5]}),\ \nu(\widetilde p\cdot Z^{[5]})>5e+\min(\delta,e).
$$
Indeed the fifth-power cross terms and the change from $\widetilde p^{[25]}$ back to $\widetilde p$ have valuation at least $1+5e$. If $\delta<e$, indices 1 and 11 at valuation $5e+\delta$ now force $[n,\bar V_{\rm lead}]=[m',\bar V_{\rm lead}]=0$, impossible. At order $6e$ the same two positions give $E_1=[n,V_*]$, $E_{11}=[m',V_*]$, for $V_*=\overline{V/\lambda}\in N$. Here $u=d\ell_p(V_*)$, since $\ell(\widetilde p)$ has valuation at least one.

Consequently the two coefficient rows $(E_0,E_1,E_2),(E_{10},E_{11},E_{12})$ span the coefficient vector of $A$. Indeed $[n,-],[m',-]$ span $N^*$, and applying the nonzero marking derivative to $n,V_*,m'$ gives a nonzero multiple of $A$.

For general endpoints the resulting determinant condition and $E_3=E_9=0$ force $B_*\propto st$. To see this, use projective quadratic coefficients and specialize $x^3+x+1=0$, $y=x^2$. In the chart $B_*=l^2+q lm+r m^2$ the [replay](cyclic_quartic_tangents.py) obtains exactly $q=x+1,r=x$ over that field, with reduced scheme structure. The other chart with zero first coefficient is empty. Thus the general fiber has length at most one by properness and upper semicontinuity of the dimension of sections of the structure sheaf near this finite fiber. The section $st$ always solves these equations, as $D(st)^3=(st)^5(s^2+t^2)$. Its outside matrix has rank at most one, a contradiction.

## Small valuation, dependent directions

For $F_0(n)\ne0$ the second [ordinary endpoint test](cyclic-quartic-points.md#two-general-endpoint-tests) applies verbatim, allowing $m'=0$. Suppose then that $F_0(n)=0$. The plane spanned by $p,n$ is totally isotropic and defined over the field of 25. The marking cubic has simple roots there. Hence $d\ell_p(n)\ne0$, so $m'=g n$ with $g=(1-y^2)/(1-x^2)$ by the marked evaluations. Both outside coefficients of $B$ have valuation greater than $2e$.

Put $b'=\nu(B)\ge2e$. If $3b'\le1+2e$, use the four outside products at order $3b'$ as in the exceptional point calculation. Choose a basis $n_0,n_1$ of $N$ over the field of 25 consisting of isotropic vectors paired to one, with $n_0$ proportional to $n$. Such a basis follows by taking a dual vector and subtracting half its norm times $n_0$. Write the two vectors $Y,Z$ in unramified lifts of $n_0,n_1,d$. Their first coefficients have valuation $e$, the others strictly greater. In $Y^{[5]}\cdot Y$ modulo terms of valuation at least $1+6e$, the only terms are $c_0^5 c_1+c_1^5 c_0$ for its first two coefficients. The first has strictly smaller valuation whenever $c_1\ne0$. Thus $\nu(c_1)\ge3b'-5e$ by index 0, and likewise for $Z$ by index 12. The two outside rows at this order are therefore proportional with multiplier $g^5$, using the same expansion for the cross products. Positions 3 and 9 vanish at this order, contradicting test 1 of that calculation.

Hence $3b'>1+2e$. Index 4 divided by $k\lambda^2$ forces $Q_p(n)=0$, with $Q_p(n)=[u^2]M_0(P+u n)/k$ reduced modulo five. The [plane census](cyclic-quartic-planes.md) now gives $p_T=0$ and a paired plane with radical $p$. This is the remaining small-valuation case.

## Higher valuation with nonzero T

Use $p_T=1$ and $e>1/4$. Of the three remaining slots, one has $p_i^6=1$ and the others have $p_i^6=-1$. In that order the three relative variations $n_i/p_i$ are $r+s',r,s'$ for $n\in N$. Write $C_p(n)=[u^3]M_0(P+u n)/k$ reduced modulo five. Directly,
$$
\begin{aligned}
 d\ell_p(n)&=-2(r+s'), & F_0(n)&=r^5s'+r(s')^5,\\
 Q_p(n)&=-(r^2+rs'+(s')^2), & C_p(n)&=3rs'(r+s').
\end{aligned}
$$
Indeed $15/k,20/k$ reduce to $1,3$ and $vxy=-1$. For a nonzero $n$, vanishing of $Q_p$ implies both $F_0$ and $C_p$ are nonzero. With $w=\overline{R(1,0)/\lambda^2}$ in $l,m$ coordinates, indices 0 and 4 give
$$
 F_0(n)=(x+1/x)w^3,\qquad Q_p(n)+w M_1(p)=0.
$$
Thus $w\ne0$ and $\nu(b_0)=2e$. The direction $r+s'=0$ would force $x+1/x$ fixed by these equations since $Q_p$ is then nonzero. Consequently $d\ell_p(n)\ne0$, $e=f$ by the marks, and the same equations hold at the other end.

Index 2 improves the bound to $h\ge\min(2e,e+1/2)$. Otherwise $3D_0 b_0 b_1^2$ is the sole term at valuation $2e+2h$. The pure sixth powers have valuation at least $\min(6e,1+4e)$, the mixed terms at least $1+4e$, and all other terms of the cubic have higher valuation. Here $D_i$ is the index $i$ coefficient of $D$.

### Above one third

For $e>1/3$ the cubic at index 3 has valuation greater than $1+3e$. Dividing that position by $k\lambda^3$ gives
$$
 C_p(n)+w\,d(M_1)_p(n)=0 .
$$
The higher coefficients of $R$ require at least two factors of $Y$ in $M_1$, and $h>e$. The quadratic term in $R$ has valuation greater than $1+3e$ there, as does the $J^2$ term using the unit $A$ at the end. For $M_1(p)\ne0$, elimination of $w$ gives a nonzero homogeneous cubic in $r,s'$, since $Q_p$ does not divide $C_p$. This leaves finitely many directions, each fixing $x+1/x$. When $M_1(p)=0$, use $Q_p=0$ first, and $C_p\ne0$ then determines $w$ for each choice of representative if the equation is soluble. Again $x$ cannot be general.

### From one quarter to one third, including one third

Here $1/4<e\le1/3$, so $h\ge2e$. At positions 2 and 10 the mixed terms have valuation at least $1+4e>6e$. We retain both cross products at order $6e$. Write $a=1-x^2,b=1-y^2$. By rescaling $\lambda$ choose
$$
 (r,s')=a(d_0,1-d_0),\qquad (r',s'')=b(d_2,1-d_2)
$$
for the two vectors, using the marking condition. Set $V(t)=1-t+t^2$, $N(t)=t+t^5-2t^6$, $m_1=M_1(p)^3$. Multiply the reduction of $B/\lambda^2$ by $M_1(p)$ if nonzero, otherwise leave it unchanged, and call the result $c l^2+q lm+c' m^2$. For $m_1\ne0$ the first endpoint gives
$$
 \frac{m_1}{x+1/x}N(d_0)=V(d_0)^3,\qquad c=a^2 V(d_0)/x .
$$
For $m_1=0$ we have $V(d_0)=0$, $N(d_0)=-1$, $c^3=-a^6/D_0$. Use the reversed equations at the other end. Put $\mu=m_1$ when nonzero and $\mu=1$ otherwise. Index 2 now reads
$$
 3D_0 c q^2+3D_1 c^2 q+D_2 c^3+3D_0 c^2 c'
       -\mu a^5 b (d_0^5+d_2-2d_0^5d_2)=0.
$$
Index 10 gives its reversal.

The replay takes $x=2+\sqrt 2,y=3+\sqrt 2$ over the field of 25 and checks all nine values of $m_1$ from the 108 points. In the eight nonzero cases take the tensor product of the two degree-six endpoint algebras. In the zero case use all four choices of roots of $V$ and the two cubic algebras. All leading coefficients stay nonzero, and $c,c'$ are units. The quadratic resultant in $q$ acts invertibly in each tensor product, verified by exact elimination in dimensions 36 and 9. This proves the assertion for general endpoints. Indeed on the open where the leading coefficients are units these algebras are finite free in their power bases. The determinant of multiplication by the resultant is nonzero at the test point, hence generically, without any separability requirement.

This excludes all 108 nonzero-$T$ points. The 18 points at $T=0$ still need a higher comparison. For those points $Q_p$ and $C_p$ vanish on the whole tangent complement, so the last argument does not apply.

~~~sh
python research/cyclic-triple-residual/cyclic_quartic_points.py
python research/cyclic-triple-residual/cyclic_quartic_tangents.py
~~~

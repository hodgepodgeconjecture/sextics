# At the 18 coordinate points the valuation is at least one half

Continue the [tangent calculation](cyclic-quartic-tangents.md) with $p_T=0$ at a fixed point and $H$ general. Use $z$ for the other missing slot, one of $v,x,y$ in the base coordinates. For the two nonzero slots take
$$
 j=H=lm,\qquad i=\beta H+\omega,\quad \beta^6=-1,
$$
lifting the ratio exactly. This time the actual $j$ row defines the two axes. All formulas below use this normalization, without requiring the same choice of axes in earlier tests. The [ordinary estimates](cyclic-quartic-collapsed.md#estimates-at-the-two-roots) apply. Write $X=Yl^2+P lm+Z m^2$ as before, and set
$$
 e=\nu(Y)\le f=\nu(Z),\quad h=\nu(b_1),\quad b=\nu(B),\quad w=\nu(\omega).
$$
We show **$e\ge1/2$**. In particular this eliminates the small-valuation possibility of a paired plane with both marked evaluations in its radical on this collapsed boundary.

## Three tests at general axes

Use $s=l+m,t=x l+y m$ where $x,y$ here are the general endpoint parameters. Put $a=1-x^2,c=1-y^2$, and use indices in increasing powers of $m$. For an arbitrary nonzero quadratic $B'$ write
$$
 E=D(B')^3,\quad L=H^3 A st B',\quad K=H^2 A^4,\quad
 \pi_j(F)=a^5 F_{10+j}-c^5 F_j\quad(0\le j\le 2).
$$
Recall $A=s^2-t^2,D=(st)^2(s^2+t^2)$. The projections and indices $3,4,8,9$ kill $H^5 S_2+A^5 S_2$ in characteristic five. Here $S_2$ denotes binary quadratics.

1. The four values $E_0,E_2,E_{10},E_{12}$ cannot be a nonzero multiple of $1,g,g^5,g^6$ for $g=c/a$.
2. If the columns of $E,L$ on $3,4,8,9$ have rank at most one, then $B'\propto st$.
3. Modulo $H^5 S_2+A^5 S_2$, the form $E$ belongs neither to the span of $K,L$ nor to the span of $K$ and all $H^4 st S_2$.

Here are the details of the [finite replay](cyclic_quartic_axes.py). Take $x^3+x+1=0,y=x^2$. In test 1 use the three proportionality equations in the chart $B'_0=1$. Care is needed at the boundary since $E_0=E_{12}=0$ would give $B'\propto H$, and this last point satisfies the homogeneous equations trivially. To exclude a limit to it, use $E_{12}=g^6E_0$ in the chart $B'_0=1$. The last coefficient of $B'$ satisfies a monic cubic, and then $E_2=g E_0$ gives a quadratic with unit leading coefficient for the middle one. Thus the projection in this chart is finite on the open, and a single empty fiber suffices.

For test 2 the minors give exactly the reduced point $st$ in the first chart and no point with first coefficient zero and last nonzero. For $B'\propto H$ the entries $E_3,L_4$ are nonzero and $L_3=0$. The projective family therefore has general length at most one as in the determinant test, and $st$ is always a solution.

For test 3 use the three projections and the four single indices. We have $\pi_0(K)=a^5 c^4\ne0$ and all projections of $L$ vanish. The four single indices of $L$ cannot all vanish. Indices 3 and 9 would force $B'\propto H$, and then index 4 is nonzero. Thus membership in the projected span of $K,L$ is closed. For the other assertion discard indices 4 and 8 to remove $H^4 st S_2$ entirely. Eliminate $K$ by $\pi_0$ in both tests. The replay gets unit ideals even using just indices 3 and 9 after the projections in both outside charts. For $B'\propto H$, $\pi_0$ forces the coefficient of $K$ to vanish and index 3 is impossible. This proves test 3 by properness.

## Initial estimates below one half

Suppose $0<e<1/2$. Take $\nu(\lambda)=e$. Use $n,m'$ for the leading vectors of $Y,Z$ at that scale, allowing $m'=0$. Both are in the two slots $T,z$ by indices 5 and 7. Their $z$ coordinates have ratio $c/a$ if the first is nonzero, by the marks. We have
$$
 \nu(b_0)\ge2e,\quad \nu(b_2)\ge2f,\quad
 h>f,\qquad h\ge\min(2e,e+1/3).
$$
At positions 2 and 10 the mixed terms and all pure terms with a binomial factor divisible by five have valuation at least $1+4e>6e$, using $h>e$. The two remaining cross products have order at least $6e$. If $h<2e$ this implies $\nu(b_0),\nu(b_2)\ge6e-2h$, since the term $3D_0 b_0 b_1^2$ has strictly lower valuation than all other cubic terms at index 2 whenever $b_0\ne0$. Use reversal for the other end. In particular any nonisotropic $n$ forces $h\ge2e$ by the constant coefficient. When $h<2e$ the direction $n$ is isotropic, so both of its slots are nonzero, $f=e$ and $m'$ is isotropic as well.

The coefficient $P_T$ must have valuation at least $e$. Otherwise put $\delta=\nu(P_T)<e$. The marks give $\ell(P)=O(\lambda)$ and hence $\nu(P_z)\ge\min(e,3\delta)>\delta$. The coefficient of $\omega$ at the first end has valuation at least
$$
             \min(5\delta+e,1+e,3b)
$$
by index 5, since the coefficient of its linear term is a unit. The reversed estimate holds at the other end. Thus their fifth powers have valuation greater than $5e+\delta$. At index 1 the cubic has valuation at least $6e$ by the bounds on $b_0,h$, including when $h<2e$. The terms with a factor of five have valuation at least $1+5e$. Consequently $n_T=0$ by comparison at $5e+\delta$, and likewise $m'_T=0$. This gives proportional nonisotropic directions in the $z$ slot and $h\ge2e$. The four outside positions at $6e$ contradict test 1, with $B'=\overline{B/\lambda^2}$.

Hence $T,z=O(\lambda)$ coefficientwise, and the marks give $z$ proportional to $A$ at scale $e$, possibly zero. From $(\beta H+\omega)^6+H^6$, of valuation exactly $w$ when nonzero, the equation gives
$$
                        w\ge \min(6e,1+b,3b).
$$
In particular all its terms after the linear one have valuation greater than $6e$ since they have order at least $\min(1+2w,5w)$.

## The initial form must lie on a paired plane

First $h\ge2e$. Otherwise $e>1/3$, $b=h$ and both slots of $n$ are nonzero. For $z=x$ the leading form of $M_1$ is a unit times $H^4$ and the error has order at least $\min(w,3e)$. For $z=y$ the whole form has order at least $3e$. In either case index 3 of $DB^3$ at order $3h$ cannot cancel. Indeed $1+h+\min(w,3e)>3h$, $1+2h>3h$, and $2+2e>6e$. In the case $z=v$ the leading term of $kR M_1$ is a unit multiple at its scale of $st H^4 A$. Its index 4 is nonzero at order $1+h+e<6e$. All other terms there have higher valuation, in particular $3h>1+h+e$.

At scale $6e$ the two pure sixth powers of $T,z$ have no terms at $3,4,8,9$ after reduction. For $z=x,y$ the indices 3 and 9 of the cubic must vanish at that scale. Indeed $kR H^4$ misses them and its error has higher valuation by the estimates just given. The three entries at each end $0,1,2$ and $10,11,12$ are the two pairing rows of $n,m'$ on the three columns of the reduction of $(T,z)/\lambda$. Those rows together with $A$ have determinant zero. If the $z$ row is nonzero it is proportional to $A$, and if zero the pairing rows already have rank at most one. Thus if $b=2e$ the [determinant test](cyclic-quartic-tangents.md#small-valuation-independent-directions) forces $B'\propto st$.

For $z=v$ the extra term up to order $6e$ outside $H^5 S_2$ can only come from $kR z H^3$ times a unit constant. This follows from $M_1=vy^3+T^3y$ and $1+2e+\min(3e,w+e)>6e$. If the term contributes then $\nu(z)\le4e-1<3e$, so the marks force its leading quadratic to be proportional to $A$. It cannot contribute below $6e$ since $L$ has a nonzero entry on $3,4,8,9$. If $b=2e$ apply test 2 at $6e$ to get $B'\propto st$ again.

But $D(st)^3=(st)^5(s^2+t^2)$ gives a rank-one outside matrix with nonzero first entry. The endpoint vectors must therefore be proportional $m'=g n$, since the pairing on the two slots is nondegenerate. Comparing positions 2 and 10 to position 0 gives both $g=(1+y^2)/(1+x^2)$ and $g^5=(y/x)^5$, impossible at general endpoints. Thus $b>2e$. The outside products now force $n$ isotropic and all three columns to lie on its line. In particular for some exact $\alpha^6=-1$,
$$
                 z=\alpha T+\sigma,\quad \nu(\sigma)>e,\quad
                 \overline{T/\lambda}\propto A\ne0 .
$$

## The next comparison

Use
$$
 \rho=\min(1+4e,3b,\gamma),\qquad
 \gamma=\begin{cases}1+b&z=x,\\1+b+e&z=v,\\+\infty&z=y.\end{cases}
$$
All these orders exceed $6e$ except possibly $\gamma$. For $z=x$ even if $\gamma\le6e$, the exact $kR M_1$ term in $H^4 st B$ may affect index 4. The following comparison accommodates it. Up to order $\rho$ the first mixed sextic $k T^3 z i j$ contributes a nonzero multiple of $K$ if $\rho=1+4e$, and $kR M_1$ contributes the indicated $H^4 st B'$ or $L$ at $\gamma$, taking $B'$ at order $b$. Indeed the error for $z=x$ has valuation at least $1+b+\min(w,3e)>1+4e$, using $w>2e$. For $z=v$ only the leading term is needed. The other terms have order at least $1+2b$ or $2+2e$, both greater than $1+4e$.

In the two paired pure sums the first transverse terms are $6\beta^5 H^5\omega$ and $6\alpha^5 T^5\sigma$. Their valuations are at least $\rho$. If a lower one occurred, the leading sum would have to vanish. This is impossible since $H^5 S_2$ and $A^5 S_2$ have zero intersection, and every higher transverse power has strictly larger valuation than its own linear term. Thus at order $\rho$ project away these two spaces.

If $3b=\rho$, test 3 is a contradiction. Otherwise $K$ cannot occur by $\pi_0$, and $L$ cannot occur by its four single indices. This leaves only $z=x$, $1+b<\min(1+4e,3b)$, $B'\propto H$, since the indices 4 and 8 of $H^4 st B'$ must vanish.

In this last case omit the part $b_1 H$ of $B$ **only in the leading term of $kR M_1$**. That part lies exactly in $H^5 S_2$. Repeat with $\rho'=\min(1+4e,3b,1+\nu(b_0),1+\nu(b_2))$. The linear term in $\omega$ always belongs to $H^5 S_2$ and its nonlinear remainder has valuation greater than $1+4e$ since $w>2e$ and here $b>1/2$, $w\ge1+b$. The same transverse estimate for $\sigma$ holds modulo $H^5 S_2$. Test 3 again precludes a cubic at $\rho'$, and $\pi_0$ precludes $K$. Any remaining contribution has a nonzero index 4 or 8 by construction. This contradiction proves the bound.

~~~sh
python research/cyclic-triple-residual/cyclic_quartic_axes.py
~~~

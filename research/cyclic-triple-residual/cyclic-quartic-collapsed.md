# Two ordinary roots on the collapsed boundary

This continues the [rank-two exclusion](cyclic-quartic-paired.md) for the sections of degree two. Write $A=s^2-t^2$, $D=s^2t^2(s^2+t^2)$ in the [section equations](cyclic-quartic-sections.md#equations). Call a root ordinary here if $AD$ is nonzero there. There are six excluded parameter values over the algebraic closure.

Suppose the special point has $X=pH$, $R=0$, where $H$ is a binary quadratic with two distinct ordinary roots. The marks force $\ell(p)=0$. For $p$ in a dense open of **each** component of the resulting Fermat curve $C_0$, only finitely many such $[H]$ can occur as reductions of actual degree-two sections. Thus no surface can have general reduction of this kind. We use presentations of minimal degree, removing any factor of all four rows whose square divides $R$.

The finite limits on $H$ are of two kinds. In the first, a polynomial elimination constrains the two roots independently of $p$. In the second each root value $a=s/t$ satisfies an equation prescribing $a+1/a$ in terms of $p$.

## Ordinary points of the Fermat curve

Let $F_0(p)=\sum p_i^6$. As above $F_0(p)=\ell(p)=0$ and we may take $p_T=1$. We require that $p$ is not defined over the field of 25, lies on no totally isotropic line of the Fermat surface, and has $M_1(p)\ne0$. Let $n$ generate the solutions modulo $p$ of
$$
                  p^{[5]}\cdot n=p\cdot n^{[5]}=0 .
$$
The two linear conditions after taking a fifth root in the second are independent by the first requirement. Fix $n_T=0$. Then $F_0(n)\ne0$ by the second requirement. We also require $d\ell_p(n)\ne0$. These conditions miss just finitely many points on the curve. The [fifth-coefficient calculation](cyclic-quartic-sections.md#the-fifth-coefficient-at-a-collapsed-line) verifies the assertion about $M_1$ and the last derivative on every component. The finitely many isotropic lines are not contained in the marking cubic.

## Estimates at the two roots

Take an integral lift over a DVR allowing arbitrary ramification and normalize $\nu(5)=1$. Use the actual $T$ row as the quadratic lifting $H$. Its simple roots lift, so choose integral binary coordinates $l,m$ with $T=lm$ and write
$$
 X=P lm+Y l^2+Z m^2,\qquad B=b_0 l^2+b_1lm+b_2m^2 .
$$
Here $P$ reduces to $p$ and $Y_T=Z_T=0$. Write $e=\nu(Y)>0$, $f=\nu(Z)>0$ for the minimum coefficient valuations. Neither vector can be zero. Otherwise at that ordinary root the identity forces $R$ to vanish to order at least two, giving a lower-degree presentation. Indeed $D$ is a unit there, and a simple zero of $B$ would give order three from $D B^3$ while all other contributions have higher order.

At $m=0$ work in $l=1$ with increasing indices in $m$, and use the reversed indexing at $l=0$. At either end $st$, $s^2+t^2$ and $A$ are units. In particular the term involving $k^2 J^2$ is locally a unit factor times $k^2\ell(X)^2$. Use the following estimates.

* The constant coefficient forces $\nu(b_0)\ge2e$. If it were smaller, $D B^3$ would be the only term at its valuation. The other end gives $\nu(b_2)\ge2f$.
* Write $h=\nu(b_1)$. Then $h>\max(e,f)$. For instance, if $h\le e$, index 3 of $D B^3$ has the unique leading term $D(1,0)b_1^3$ in these coordinates. The coefficients from pure sixth powers at this index have the extra factor five and at least three factors of $Y$. Terms from $kRM_1$ have valuation at least $1+\min(3e,h+2e)$ and those from $kR^2M_2$ at least $1+\min(3e,h+2e,2h+e)$. All exceed $3h$. Apply the same argument at the other end.
* Divide index 1 by an element of valuation $5e$ and index 5 by one of valuation $e$. In index 1 the only possible leading term is $6 P\cdot Y^{[5]}$. For example the cubic has valuation at least $\min(6e,4e+h)>5e$. In index 5 the only possible leading term is $6 P^{[5]}\cdot Y$. Terms using the opposite vector $Z$ in the pure powers need at least two factors of $Y$, and the cubic still needs $b_0$ or $b_1$. Thus the leading vector of $Y$ is proportional to $n$. So is that of $Z$.

Take $e\le f$ by exchange. If $\lambda$ has valuation $e$, the reduction of $(X-P lm)/\lambda$ is $n$ times a diagonal quadratic $G$ in $l,m$. Evaluating $\ell$ at the two marks first shows $\ell(P)=O(\lambda)$, and then shows
$$
                u lm+d\ell_p(n)G\in\langle A\rangle
$$
for the reduction $u$ of $\ell(P)/\lambda$. Since neither end is a mark and $d\ell_p(n)\ne0$, both diagonal coefficients of $G$ are nonzero and proportional as a pair to those of $A$. Hence $e=f$. Rescale the common leading vector so these coefficients agree exactly with the outside coefficients of $A$.

## Small displacements in valuation, $e\le1/4$

Index 3 now forces $h\ge2e$. Otherwise $3h<6e<1+3e$ and the same argument applies, since both outside coefficients of $B$ have valuation at least $2e$. The constant coefficients imply both have valuation exactly $2e$, since $F_0(n)\ne0$. Write $B_*$ for the reduction of $B/\lambda^2$.

Compare positions $0,2,3,9,10,12$ after division by $\lambda^6$. All mixed terms disappear there. For instance at indices $2,3$ their valuations are at least $1+4e,1+3e$ respectively. In the pure sixth powers, at index 2 the term with four $Y$ and two $P$ has valuation at least $1+4e>6e$. Only $6Y^{[5]}\cdot Z$ contributes. Thus in these six positions $D B_*^3$ agrees with $F_0(n) A^6$, after the indicated common normalization. The middle coefficient of $A$ cannot affect any of these six positions in a sixth power at five.

For clarity, the [finite elimination](cyclic_quartic_collapsed.py) works in coordinates $s=l+m,\ t=x l+y m$, rescaling $l,m$ as needed. These ordered endpoint parameters are finite and distinct. The two outside coefficients of $A$ are $a=1-x^2,b=1-y^2$, both nonzero. Normalize the leading quadratic to $l^2+q lm+r m^2$ up to scale. If $E_i$ denotes index $i$ of $D(l^2+q lm+r m^2)^3$, the necessary equations are
$$
 E_3=E_9=0,\quad a E_2=bE_0,\quad b E_{10}=a E_{12},\quad
 a^6 E_{12}=b^6 E_0 .
$$
Solve the equation with $E_2$ linearly for $r$ using the unit $3a x^2(1+x^2)$. Clear denominators in the other four equations. The first now has the form $u q^2+v q+w$. Reduce each of the last three by pseudo-division to $i q+j$ and use the necessary equation $u j^2-v i j+w i^2=0$. This only takes polynomial combinations, so leading-coefficient drops lose no solutions. Divide each result by $(y-x)^6$, with exact divisibility checked.

Use all three resulting polynomials and their reversals in $x,y$. Their $y$ degrees are $23,29,29,140,138,158$. At $x^3+x+1=0$ all degrees persist and the six polynomials have no common affine root, as verified by a unit Gröbner basis. Hence the common locus projectivized in $y$ misses that fiber. By properness its image in the affine $x$-line is finite. Reversal gives the same bound on $y$. This proves the first finiteness statement.

## Higher valuation, $e>1/4$

Index 3 strengthens the bound to $h\ge\min(2e,e+1/3)$. Indeed below this minimum the term $D(1,0)b_1^3$ again leads since $h>e$ and $3h<1+3e$. In particular $h>e+1/4$.

At each end the constant coefficient gives a nonzero ratio $r_*$ of the leading $R$ value to the square of the scale of the leading $X$ vector, using the same representative $n$ at both ends. It obeys
$$
                         F_0(n)=(a_*+1/a_*)r_*^3,
$$
where $a_*$ is the value of $s/t$ there. Index 4 gives a second equation
$$
                       Q_p(n)+r_* M_1(p)=0,
$$
where $Q_p(n)$ is the reduction of the coefficient of $u^2$ in $M_0(P+u n)/k$. This coefficient is integral independently of the lifts of $p,n$, since the pure quadratic multiplier is $15/k$. Indeed divide index 4 by $k$ times the square of the endpoint scale. Any extra occurrence of the opposite vector raises valuation. The leading coefficient of $RM_1$ comes from its constant $R$ value. The other terms have higher order. In particular the cubic at index 4 has valuation at least $3\min(h,2e)>1+2e$, using $e>1/4$ and the strengthened bound. At this index the pure sixth powers have an extra factor five.

Since $M_1(p)\ne0$ and $F_0(n)\ne0$, the second equation either precludes a lift or fixes $r_*$, so the first allows at most two values of $a_*$. This completes the proof for ordinary roots and general $p$.

## Remaining specializations

A surface on this boundary could still specialize over exceptional points of $C_0$, over quadratics with a repeated root or with a root among the six excluded values, or into the case $H\propto A$ where $p$ need not lie on $C_0$. The ordinary-root argument does not use a genericity assumption on the ramification index.

~~~sh
python research/cyclic-triple-residual/cyclic_quartic_collapsed.py
~~~

## Extension to one special root

We can also rule out a two-dimensional special component with $p$ general on a curve component, **one fixed root among the six excluded values and one general root**. The same initial comparison bounds the valuation range at a general double root. We continue to use the open conditions on $p$ above. Thus $H$ is not proportional to $A$.

Use the actual $T$ row as the lift of $H$, and split the rows as $X=P H+N$, with every row of $N$ in a fixed binary complement of $H$. Write $e=\nu(N)$, $b=\nu(B)$. Here $e$ is the smaller endpoint valuation when the roots are distinct, using a complement adapted to those endpoints. A presentation with $N=0$ would force $\ell(X)=0$ by the marks, outside the correspondence. Since $H$ is nonzero at some mark, $\ell(P)=O(N)$ in valuation and $\nu(J)\ge e$.

### The first comparison without separating the roots

Take the quotient of the binary forms of degree twelve by
$$
                  H^5 S_2+H\langle G_1^5,G_2^5\rangle,
$$
where $G_1,G_2$ form an integral basis of the complement just chosen. This is a direct summand calculation because the five generators are independent in the reduction. Indeed if $H^4$ divides a fifth power of a quadratic, then $H$ divides that quadratic, also for a double root. In the reduction the quotient identifies with the quotient by $H^5 S_2+H S_2^{[5]}$. The nine products of a fifth power of a quadratic basis monomial and a quadratic basis monomial are independent, so on their span this is simply quotienting each tensor factor by the direction of $H$ (or its fifth power).

Below order $\min(1+2e,1+b)$ the only possible contributions in the quotient are $F_0(N)$ and $D B^3$. In fact the constant and linear terms in $N$ lie in $H^5 S_2$, and $H\sum P_i N_i^5$ is zero in the quotient up to order at least $1+5e$ by the fifth power identity. The intermediate binomial coefficients have a factor five. The other estimates follow directly from (1).

If $b<\min(2e,1/2)$, the leading $D B^3$ would have to vanish in this quotient. Its indices $3,4,8,9$ force the leading quadratic proportional to $st$. The resulting tensor $(st)^5(s^2+t^2)$ can vanish only for $H$ proportional to $st$ or $s^2+t^2$. Both give fixed root pairs.

Suppose $e\le1/4$ and $b\ge2e$. Before taking this quotient, comparison at order $e$ gives $p^{[5]}\cdot N_{\rm lead}=0$ by independence of the complement from $H$. Then, modulo $H^5 S_2$ alone, order $5e$ gives $p\cdot N_{\rm lead}^{[5]}=0$ by the same divisibility argument. Thus $N_{\rm lead}=n G$ with $G$ a nonzero quadratic in the complement. The marked equations imply that $G$ is proportional to $A$ modulo $H$ by $d\ell_p(n)\ne0$.

For $e<1/4$ compare at order $6e$. The nonzero tensor of $F_0(n)A^6$ up to scale would have to equal a multiple of the tensor $(st)^5(s^2+t^2)$, again by the four missing indices. This is impossible. In the two-dimensional quotient by $H$, the images of $st$ and $s^2+t^2$ would both be proportional to the nonzero image of $A$, although the three original quadratics are independent.

At $e=1/4$, comparison at order $6e$ gives, up to a nonzero scalar $c$ and for some $B_*$,
$$
               D B_*^3-c A^6\in H^4 S_4+H S_2^{[5]}.
$$
Here the extra terms from the ordinary quadratic change and $kRM_1$ are divisible by $H^4$. The following checks apply.

* A root of $D$ is impossible by evaluation, since it is not a root of $A$.
* With one marked root and one ordinary root, $B_*$ vanishes at the mark. In coordinates based at the marked root, index 3 now forces a double zero of $B_*$ there. From the other end, index 2 forces the coefficient of index 2 in $D$ to vanish, since the opposite outside coefficient of $A$ is zero. This coefficient is nonzero for a general second root. The replay checks the polynomial for each mark.
* For a double root put $s=1,t=x+u$ with $x$ general. Now $H$ is proportional to $u^2$. Only indices $2,7,12$ occur in $H S_2^{[5]}$, and $H^4 S_4$ starts in degree eight. Normalize $B_*=1+qu+ru^2$ and denote $D B_*^3$ by $E$. The equations $(1-x^2)E_1+2x E_0=E_3=E_4=0$ generate the unit ideal over $\mathbb F_5(x)$ in the replay.

### Higher valuations

It remains to consider $e>1/4$ and $b\ge1/2$. If $b=1/2$, comparison at order $3/2$ gives
$$
                    D B_*^3\in H^4 S_4+H S_2^{[5]}
$$
for a nonzero leading quadratic $B_*$. At a simple ordinary root this forces a double zero of $B_*$ by evaluation and index 3. At the other end the left side thus has the same first four coefficients as a nonzero multiple of $D$, using the two endpoints as coordinate axes. Only index 1 is allowed among those four on the right. This fails at a mark in index 0 and at a double root of $D$ in index 2. At a simple root of $D$ the coefficient of index 3 is a nonzero polynomial in the varying ordinary root, checked in the replay. If instead $H$ has a general double root, the left side there has order 0, 3 or 6, whereas the right side has order 2 or at least 7. Thus $b>1/2$ in all remaining generic cases.

With distinct roots, use the ordinary endpoint proof at just the general end. Write $E$ for its displacement valuation and $f$ for that at the other end. Both exceed $1/4$. The opposite coefficient $b_2$ of $B$ has valuation greater than $1/2$. The constant coefficient still gives $\nu(b_0)\ge2E$. At index 3 we have
$$
             \nu(b_1)\ge \min(2E, E+1/3,E+\nu(b_2)/2)> E+1/4.
$$
Below the minimum the cube of $b_1$ would lead, since $2\nu(b_1)<\nu(b_0)+\nu(b_2)$. The index 1 and 5 comparisons are unchanged. In index 4 the possible cubic terms have valuation bounded below by the minimum of $3\min(2E,\nu(b_1))$, $2E+2\nu(b_2)$ and $2\nu(b_1)+\nu(b_2)$. All exceed $1+2E$. The remaining estimates for that coefficient use only the positive valuation of the opposite displacement. Hence the ordinary root still belongs to a finite set for each $p$ by the same equation prescribing $a+1/a$. This finishes the one-special-root case.

For $p$ general on $C_0$ the only remaining possibility for a surface is therefore a general **double root** with $e>1/4$ and $b>1/2$. The two separate possibilities involving a fixed exceptional $p$ or $H$ proportional to $A$ remain as above.

## A general double root

Here we close the higher-valuation case of the preceding paragraph, still for $p$ in the indicated open of $C_0$. The conclusion is again a finite set of possible root values for each $p$. The order of separation of the two roots is arbitrary.

On $s=1$ translate the parameter so that $t=t_0+x$, where $t_0$ lifts the double root value and the actual row $T$ is $x^2+\delta$ after scaling. Here $\nu(\delta)>0$. The four rows and the quadratic of $R$ have the form
$$
 X=P(x^2+\delta)+U_0 x+V_0,\qquad B=b_0+b_1 x+b_2 x^2 .
$$
The two transverse vectors have zero $T$ slot and valuation greater than $1/4$, and $\nu(B)>1/2$. The factors $t$, $1+t^2$, $1-t^2$ are all units at the center. In particular the last term in (1) involving $J$ can be treated locally as $k^2$ times $\ell(X)^2$ times a regular unit.

Choose $\theta$ with valuation
$$
 \lambda=\min\big\{\nu(\delta)/2,\nu(U_0),\nu(V_0)/2,
                     \nu(b_0)/4,\nu(b_1)/3,\nu(b_2)/2\big\}>1/8 .
$$
Put $x=\theta y$, divide the rows by $\theta^2$, $B$ by $\theta^4$, and the equation by $\theta^{12}$. Write the new rows as $P H+U' y+V'$ where $H=y^2+\delta/\theta^2$, and the new quadratic as $B'$. At least one normalized quantity in the minimum is a unit. The coefficients of index $j$ in $t=t_0+\theta y$ and $D=t^2(1+t^2)$ have valuation at least $j\lambda$.

One useful consequence of the original marks survives rescaling. Whenever $U'=\rho U,V'=\rho V$ with $U,V$ integral and $\rho$ integral and nonzero, we have
$$
                         d\ell_P(U)=O(\theta).
$$
Indeed at the original marks $x_1=1-t_0,x_2=-1-t_0$ divide the cubic equation by $(x_i^2+\delta)^3$. Subtract the two equations and divide by $\theta\rho$. The coefficient of the derivative reduces to $1/x_1-1/x_2$, a unit.

### Reduction in the rescaled coordinate

At five the equation reads
$$
 F_0(pH+U' y+V')=D(0)B'^3
$$
with residues understood. Its coefficients at 11, 10 and 7 give the two tangent equations for $U'$ and the first tangent equation for $V'$. The derivative at the marks forces $U'=0$ in the reduction. Now indices 6 and 3 force the two nonconstant coefficients of $B'$ to vanish. Index 2 gives the other tangent equation for $V'$, using $F_0(p)=0$. Consequently either $V'$ is a nonzero multiple of $n$ and $B'$ is a nonzero constant in the reduction, or both vanish there and $\delta/\theta^2$ is a unit.

In the first alternative set $\rho=1$ and $e=0$. In the second, $H$ has two distinct roots in the reduction. We can apply the two ordinary endpoint comparisons above to the rescaled equation. They use only that $D,t,1-t^2$ are units at the ends and that the transformed coefficients are integral there. If both displacement valuations exceed $1/4$, the higher-valuation argument already prescribes the original root parameter $a_*=1/\overline{t_0}$. Otherwise let $e\le1/4$ be the minimum of the endpoint valuations, and take $\nu(\rho)=e$. The linear and constant coefficients of $U'y+V'$ have the same minimum valuation because the endpoints are distinct. Their leading vectors lie in the line of $n$ by the two endpoint tangent comparisons. The derivative at the original marks makes $U'/\rho$ reduce to zero. Thus $V'/\rho$ has nonzero reduction, the two endpoint valuations agree, and $B'/\rho^2$ is integral by the index 3 comparison. The endpoint constants of this last quadratic are nonzero.

### Controlling the eighth coefficient

We are left with
$$
 X'=P H+\rho (U y+V),\qquad B'=\rho^2(b+c y+d y^2),
 \qquad 0\le e=\nu(\rho)\le1/4 ,
$$
where $U$ reduces to zero and $V$ to a nonzero multiple of $n$. We claim
$$
              w=\min(\lambda,\nu(U),\nu(c),\nu(d)/2)
                 \ \ge\ \min\big(\lambda,(1-4e)/6\big).       \tag{4}
$$
Here and below the coefficients of the formal power series with denominator $(1-t^2)^2$ are integral. Let $N=Uy+V$. Apart from the cubic right side, the equation has the expansion
$$
 M_0(P)H^6+\rho\,dM_{0,P}(N)H^5+
 6\rho^5 H\sum P_i N_i^5+\rho^6 F_0(N)+O(k\rho^2).
$$
The estimate follows from the middle binomial coefficients and $R=tB'$. At indices 12, 11 and 10 it gives $M_0(P),\rho\,dM_{0,P}(U),\rho\,dM_{0,P}(V)=O(\rho^6)$, by monicity and $1+2e\ge6e$.

Suppose (4) fails. At index 11 the cubic right side has valuation at least $6e+11w$, since each index in the rescaled factors costs at least $w$. The term in $H^6$ has no odd coefficients. Thus $p^{[5]}$ kills the leading vector of $U$ at scale $w$, since $1+2e>e+w$. At index 7 the leading term to test is $6\rho^5 P\cdot U^{[5]}$. The terms from $H^5$ in index 7 have a factor five. All errors have higher valuation than $5e+5w$, using $5w<1-3e$ and the cubic bound $6e+7w$. Together with the marked derivative this forces $\nu(U)>w$.

At index 6 the constant and linear terms of the expansion have a factor five on their relevant powers of $H$, and the fifth powers of $N$ have the same extra factor for their intermediate indices. The term $\rho^6 F_0(U)$ now has valuation greater than $6e+6w$. Since $1+2e>6e+6w$ and $\lambda>w$, the only possible term left at this order is $\rho^6 D(0)d^3$. Thus $\nu(d)>2w$. Finally at index 3 the same expansion has no term at order $6e+3w$. For the pure powers this follows from the missing index 3 with the factor five, and the lower bound $1+2e$ handles the errors. The right side now forces $\nu(c)>w$. This contradiction proves (4).

In particular the coefficient at index 8 of $D B'^3$ has valuation at least
$$
                      6e+6w+2\lambda>1+2e,
$$
since the quadratic cubed reaches only index 6, $\lambda>1/8$, and (4) holds. If $e<1/4$ then $c,d$ vanish in the reduction. At equality we will allow either coefficient to survive.

Compare index 8 at order $1+2e$. The constant and linear terms have an extra factor five on the relevant powers of $H$, and the preceding estimate on their coefficients makes these contributions negligible for $e>0$. For $e=0$ their coefficients already vanish in the reduction by $F_0(p)=p^{[5]}\cdot\bar V=0$. In the expansion in $N$, the only surviving ordinary mixed change is the quadratic one. Indeed $N$ reduces to a constant, so the cubic and higher changes of $M_0$ that have a factor $k$ have degree at most six in the reduction. The two pure terms of orders five and six in $N$ have degree at most seven even before reduction. The $k R^2 M_2$ term is negligible by valuation for $e>0$, and by degree for $e=0$ because then $B'$ reduces to a constant.

Put $h=\overline{\delta/\theta^2}$. In $k R M_1$, after removing $k\rho^2$, we get the coefficient of $y^8$ in $\overline{t_0}(b+cy+dy^2)M_1(p)(y^2+h)^4$, namely $\overline{t_0}(b-hd)M_1(p)$ in characteristic five. At $e=0$ terms using $\bar V$ in $M_1$ have lower degree. Thus
$$
                  Q_p(\bar V)+\overline{t_0}(b-hd)M_1(p)=0 .
$$
All letters in this equation are residues. If $e>0$, the two endpoint values $r_\pm=\overline{t_0}(b-hd\pm c\sqrt{-h})$ satisfy $F_0(\bar V)=(a_*+1/a_*)r_\pm^3$ by evaluation at the two roots of $H$. When $e=0$ the same assertion follows from the rescaled reduction with $c=d=0$. Their average is $-Q_p(\bar V)/M_1(p)$, and their ratio is a cube root of unity. No two cube roots of the same nonzero value sum to zero. These two facts allow only finitely many values of $a_*+1/a_*$ for each $p$, since scaling $\bar V$ scales the average quadratically and $F_0(\bar V)$ by the sixth power. This proves the double-root bound.

**Remaining boundary.** A surface of sections would now have to specialize over a fixed exceptional $p$ of $C_0$ with general $H$, or have $H$ proportional to $A$ and general $p$ on the Fermat surface. The proof bounds dimension and does not preclude isolated lifts or curves of sections.

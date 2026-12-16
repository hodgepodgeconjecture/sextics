# Alternative valuations when four zeros merge

**Result for review.** Use the [triple-root plane](cyclic-elliptic-triple.md) on the [fixed sextic](../../data/cyclic-triple-residual/instance.rec). Assume smooth elliptic reduction, a birational projection, and common divisor $4P$ of $u,q$ on reduction, with $2P$ the ramified fiber over zero of the residual pencil $x=u/q$. Use the reduced frame $u=x^3,q=x^2$. Assume
$$
                                  v(P)=3 .
$$
This includes the ramified specializations of the [original family](cyclic-elliptic-triple.md#1-a-different-pairing) with smooth source. Then **every actual family through such a lift has dimension at most one**, allowing the branch to move and allowing arbitrary ramification of coefficients. In fact the constant term of the lifted quartic has valuation at least one in the normalized coordinates. The two exponents for the scalar and odd coefficients differ by one half.

The earlier [dual-number test](cyclic-elliptic-triple-dual.md) required the ordinary bounds separately on both entries of a pair. Here we derive bounds from the equation, including where those hypotheses fail. The argument uses three finite-field tests, a second use of the [three-plus-one obstruction](cyclic-elliptic-triple-split.md) inside a rescaled disk, and a dimension argument. It gives no trace or certificate. The condition on $v(P)$ matters.

## 1. The scale of the moving branch

Set $e=5$, $\nu(e)=1$, $\Psi=7F_*/(2e)$ and use the integral transverse sections $A,B,C$ in the frame
$$
                   (u,v,K(u+eA),j(v+eC),q,j(q+eB)).
$$
Use the [five normalizations of the pencil and frame](cyclic-elliptic-triple-projection.md#5-where-the-weights-come-from). In the lifted model $Y^2=H(x)$ the scalar coefficients are $u_2=q_3=0,u_3=q_2=1$. The reduced quartic has $H_0=0,H_1\ne0$. On reduction $C=0$ and
$$
                2(x^5A+B)=3xv^2+(3x^2+2x)v+x^6.                   \tag{1}
$$
If the odd part of $v$ is $\beta xY$ with $\beta\ne0$, the odd degrees two through four force its scalar part to be $3+2x+d x^3$. The scalar coefficient at degree four then forces $\beta^2 H_1=0$. Thus we may normalize $[Y]v=1$. With $v(P)=3$, (1) gives $v=3+2x+(1+\beta x)Y$ on reduction, $B_0=0$ in both entries and $B_1=4$ with no odd part.

Put $\eta=\nu(H_0)$ on the lift, possibly infinite. Take the **largest** $0<\delta\le1$ for which, giving $x$ weight $\delta$ and $Y$ weight $\sigma=\min(\eta,\delta)/2$, all individual terms of $u,q,eA,B$ have orders at least $3\delta,2\delta,3\delta,\delta$ respectively. This exists by the reduced rows. At a smaller scale than one, some term other than the prescribed $x^3,x^2$ and slope of $B$ must be tight. All nonautomatic inequalities give closed intervals since $\sigma$ increases at rate at most $1/2$.

Take $\nu(T)=\delta,\nu(S)=\sigma$, and put
$$
 X=x/T,\qquad y=Y/S,\qquad \epsilon=e/T,\qquad
 U=u/T^3,\quad Q=q/T^2,\quad L=eA/T^3,\quad M=B/T,\quad N=C/T^{11}.
$$
Reduction by $Y^2=H$ never lowers weight. The mixed terms, divided pure $q$ difference and combined $u$ terms in $\Psi$ all have weight at least $11\delta$, as in the [two-point estimate](cyclic-elliptic-triple-projection.md#5-where-the-weights-come-from). The pure $v$ difference is $C$ times a unit for this weight since the initial $v$ is 3. Hence $N$ is integral, including its odd coefficients. This works directly in the free pair basis even when the initial algebra splits.

If $\eta<\delta$ take $S^2=H_0$. On reduction $y^2=1$. If $\eta\ge\delta$ take $S^2=TH_1$, so $y^2=X+z$ with $z$ the residue of $H_0/(TH_1)$. At infinity $q$ in the cubic frame has order at least $\delta-\sigma$ and $u$ is a unit. Hence $A_3,[xY]A$ have order at least $\delta-\sigma$ by the divided pure $u$ term. At $\delta=1$ take $T=e$. All of $A_0,A_1$ reduce to zero in (1). Then $\beta\ne0$ by smoothness, and (1) gives the [original formulas](cyclic-elliptic-triple.md#1-a-different-pairing) for $H$ with $h=0$ and $\lambda=A_2=4\beta^2H_4$ on reduction. At infinity the leading odd equation after division by $e/S$ gives $[Xy]L=\lambda[Xy]Q$. Indeed the two terms are $3\beta^2 H_4[Xy]Q-2[Xy]L$. At $\delta<1$, $[Xy]L$ and $[X^2]L$ both reduce to zero.

Thus on reduction, with $\lambda=0$ understood if $\delta<1$, we have
$$
 \begin{aligned}
 U&=X^3+u_1 X+u_0+(u'_1 X+u'_0)y,\\
 Q&=X^2+q_1 X+q_0+(q'_1 X+q'_0)y,\\
 L&=\lambda Q+aX+b_0+b_1 y,\qquad M=4X+w_0+w_1 y,\\
 N&=n_3X^3+n_2X^2+n_1X+n_0+(n'_1X+n'_0)y .
 \end{aligned}                                                     \tag{2}
$$
These are initial coefficients. The equation in the two algebras is
$$
 {\cal T}=V^5N,\qquad
 {\cal T}= V^2Q\big(U^3+3(U+L)^3\big)+VUQ^3(Q+\epsilon M)
               -Q^5M-\epsilon^4 M^5(Q+\epsilon M),                \tag{3}
$$
where $V=3$ and $\epsilon$ in this formula is its residue, 0 or 1. This follows by the [direct expansion](cyclic_elliptic_triple_audit.py), retaining the ratio $e/T$. In particular when $\epsilon=0$ the constant and odd parts of $M$ still occur in $Q^5M$.

## 2. Separated values and the even locus

In the algebra $y^2=1$ evaluate (2) at both signs. When $\epsilon=0$, the top equations at $V=3$ in [Section 8 of the projection argument](cyclic-elliptic-triple-projection.md#8-coincident-values-for-a-birational-projection) have only the zero triple with $a=0$. Thus $U=X^3,Q=X^2,L=0,M=4X$ on both sheets. This contradicts maximality of $\delta$.

When $\epsilon=1$, the two sheets share $\lambda,a$ and the cubic and quadratic output comparisons. We strengthen the earlier separation in $a$ at generic $\lambda$ to separation in **all three shared outputs** at every $\lambda$. Center each quadratic as in the [first calculation](cyclic-elliptic-triple.md#3-two-sheets-and-nine-equations). Use the same six entries $E$ as in [the derivative test](cyclic-elliptic-triple-dual.md#1-one-value-and-one-derivative). After the three solves $W,g,c$, the first four entries vanish and $E_4,E_5$ are shared. Put $F_i=(V(2-V))^6 E_i$ at $V=3$.

In the single-sheet algebra over $\mathbb F_5[\lambda]$ the [extended driver](cyclic_elliptic_triple_dual.py) reduces the 84 products
$$
                        a^i F_4^j F_5^k,\qquad 2i+8j+9k\le32,
$$
in the 70 spanning monomials of that test. Repeated multiplication needs only the same reductions through weight 23. The [polynomial row reduction](cyclic_elliptic_triple_dual.cpp) gets 70 **constant** triangular pivots. In particular the three quantities $a,F_4,F_5$ determine the values of $f,D,b$ and hence of every solved variable. The two sheets coincide, including the determined entries of $N$.

In either algebra, an even point of (2)–(3) at $\epsilon=1$ cannot come from an actual lift. Here even means that all displayed odd parts vanish. To see this, divide the odd equations by the smallest order of $S$ and the odd coefficients of $U,Q,L,M,N$, and reduce. This means division by an element of that valuation. In the resulting linearization the odd parts of $U,Q,L,M$ have degree at most one in $X$. The slope variation of $M$ is zero, since $[xY]B$ reduces to zero and the coefficient in $M$ is $S[xY]B$. The $L$ slope is $\lambda$ times the $Q$ slope. The infinity equation above holds to this linearized order too. Its two leading terms are linear in the odd slope, and the pure $q$ error at infinity is of order at least $e^5$ before the division by $e/S$. The other terms involve the small $q$ or $A$ at infinity or $C$ of order at least eight. Equivalently one can first solve the scalar infinity equation for $A_3$ with unit derivative.

The variation of $V$ is the normalized $S$ because $[Y]v=1$. Multiplication of an odd variation by an even polynomial is independent of the relation for $y^2$. The odd output of $N$ has only degrees zero and one. Consequently the remaining equations give precisely the homogeneous version of [the four-column test](cyclic-elliptic-triple-dual.md#1-one-value-and-one-derivative) on the variations of the centered triple and $V$. The test has rank four for every $\lambda$. All variations vanish, including the solved ones and the normalized $S$, contrary to minimality.

We also use this linear argument for exact solutions of (3) in equal characteristic five with $V=3$ fixed, $y^2=1+\rho X$ with $\rho$ of positive valuation or zero, and arbitrary integral shared $\lambda$. For that application $\epsilon=1$ exactly, $L-\lambda Q$ has scalar slope and the slope of $M$ is fixed. Omit $S$ from the minimum, and take $V$ variation zero. Thus if the reduction is even, the actual odd coefficients are all zero. The same applies when $y^2=X+z$ with $z$ integral.

## 3. A polynomial on the ramified disk

In the remaining algebra $X=y^2-z$. Write (2) in the polynomial variable $y$:
$$
 \begin{aligned}
 U&=y^6+f y^4+g y^3+h y^2+i y+j,\qquad f=-3z,\\
 Q&=y^4+r y^3+d y^2+s y+m,\\
 L&=\lambda Q+a y^2+b y+c,\qquad M=4 y^2+p y+w .
 \end{aligned}                                                     \tag{4}
$$
Here $N$ runs through polynomials of degree at most six with coefficient of $y^5$ zero. The coefficient at 22 in (3) vanishes identically. Set degrees 21 down to 7 and also 5 equal to zero.

We need two exact facts over $\overline{\mathbb F}_5$.

1. **Top equation.** If $\epsilon=\lambda=0$, the possibilities up to dilation are the origin in the coefficient variables and the following two rows. In both rows $L=0$.
   
   | $U$ | $Q$ | $M$ |
   |---|---|---|
   | $(y^2+2)^3$ | $(y^2+2)^2$ | $4(y^2+2)$ |
   | $(y-2)^2(y+1)^4$ | $(y-2)(y+1)^3$ | $-(y-2)(y-1)$ |

   The first row has $U=X^3,Q=X^2,M=4X$ in (2). The second row is a triple and a simple mark on the rescaled disk.
2. **One fiber of the full equation.** At $\epsilon=\lambda=1$ every solution is even.

Here are details of the [symbolic driver](cyclic_elliptic_triple_branch.py) and [exact elimination](cyclic_elliptic_triple_branch.cpp). In the top case divide out the monic factor $Q$:
$$
                  R=9\big(U^3+3(U+L)^3\big)+3UQ^3-Q^4M.
$$
Then $\deg R\le2$ and $R_1+rR_2=0$. In both calculations six successive rows solve for $p,w,g,h,i,j$ with slopes $-1,-1,1,1,1,1$. The variables left are $c,b,a,m,s,d,r,f$ with weights $6,5,4,4,3,2,1,2$. The ten equations have weights $7$ through $15$ and $17$. The top test is homogeneous. In the full test terms of smaller weight have the same parity.

The program only needs identities in the quotient. Start from 1. In weight $k$ use as columns the products of each variable of weight $j$ with the surviving columns of weight $k-j$. In the full test include surviving lower weights of the same parity as trailing columns. Submit the defining equations at their assigned weights and rows expressing $x_i(x_j D)-x_j(x_i D)=0$ on earlier columns $D$. Using just a subset of these commutations is sufficient. Row reduction expresses each pivot product in the remaining columns, giving new multiplication tables. Induction expresses every monomial in the retained columns modulo the given equations. No assertion of independence is needed.

* In the homogeneous computation all retained columns at weights 30 through 39 have outer factor $f$. Thus at $f=0$ all monomials of weights 30 through 35 vanish, enough since the largest generator weight is six. At $f\ne0$ normalize $f=1$ by dilation. Multiplication by $f$ is the identity in the listed bases from weights 32 and 33 up to 39, of respective sizes 587 and 518. Thus products from those two weights can be returned to the corresponding basis of weight 32 or 33, with equality at $f=1$. Starting from $f^{16}$ the matrices give $c^8=b^5=a^8=s^{15}=0$. On the remaining locus, if $r=0$ keep $f=1$, otherwise renormalize $r=1$. Small polynomial ideal calculations in the driver give $d=m=-1$ in the first case and $(d,m,f)=(2,-2,-1)$ in the second. The two rows above follow by substitution.
* In the full computation a relation whose highest part cancels gives an identity in the old columns. Multiply these identities by variables within the computed range and use the same tables to reduce again. Through weight 31 this gives a triangular system killing **all 4932 retained odd coordinates through weight 29**. In particular $r=s=b=0$, and the six unit solves give an even solution. These are consequences of the equations, without a generic choice of pivots on the unknown locus.

## 4. Excluding the triple and simple marks after rescaling

We give the details for reuse both in mixed characteristic and in the no-poles argument below. The second row of the table cannot occur as a reduction when $\nu(\epsilon)>0$. Normalize this local valuation to $\nu(\epsilon)=1$.

In mixed characteristic take the actual scaled equation from Section 1, before reduction. In equal characteristic we will also use (3) exactly, with $V=3$, $\epsilon$ of positive valuation and $L=\epsilon\lambda Q$ plus a quadratic in $y$ for integral $\lambda$. In both cases the two marks on the reduced disk are $P_1$ at $-1$ and $P_2$ at 2, after a unit dilation. The following properties justify applying the [three-plus-one calculation](cyclic-elliptic-triple-split.md#3-a-necessary-cubic-at-the-triple-mark) there.

* The six functions for $U,N$ have initial span $1,y,y^2,y^3,y^4,y^6$. Local expansions at the two points are integral since $X$ is implicit in $y^2=H(TX)/(TH_1)$ with unit derivative in $X$. In equal characteristic they are just polynomials. Five jets at $P_1$ and one at $P_2$ detect all six coefficients. Indeed the monic product with those roots has nonzero degree-five coefficient. For four and two jets the product is the displayed $U$, so the rank is five. Deleting the last jet at either point leaves rank five by ordinary interpolation through degree four. All these rank statements persist as unit minors.
* $L$ lies in the integral span of $1,y,X$ modulo order one. In mixed characteristic the $Xy$ coefficient has order at least one in this valuation by the infinity estimate and the higher scalar terms have this bound directly. $L$ reduces to zero. Thus a lower bound of at most one on its value and first derivative at $P_1$ and its value at $P_2$ holds for the entire row, by quadratic interpolation. This replaces the assumption that $L/\epsilon$ is integral.
* The paired $q$ difference is $-7((Q+\epsilon M)^6-Q^6)/(2\epsilon)$ in the mixed case and $-Q^5M-\epsilon^4 M^5(Q+\epsilon M)$ in equal characteristic. The binomial coefficients at indices 2, 3 and 4 in the mixed case have valuation at least one. The paired $v$ difference is $N$ times a unit of initial value $-V^5$. Besides the two leading mixed products in (3), the other mixed products involving $Q$ have factors $U^2 Q(Q+\epsilon M)^2$ and $U(U+L)^3Q(Q+\epsilon M)$ with integral multipliers. Terms from the pure $u$ cancellation contain at least five factors $U$ or $U+L$ with integral multipliers, by factoring the original difference before rescaling. For example $u^5 A/T^{11}=T^4 U^5 A$. No division by a possibly nonintegral $L/\epsilon$ is needed. In the equal-characteristic calculation the additional products are absent.

For precision about the new bound on $L$, choose at $P_1$ a local variable killing the cubic term of $U$ and unit frame and parameter scales making $U,Q$ start with monic powers of degrees four and three. At $P_2$ use the $v$ frame and variable $X'=Q/v$, renaming the rows in this frame. There $U=c'+s'X'+\kappa X'^2+\cdots$ with $\kappa$ a unit. Denote the coefficients at $P_1$ by subscripts. Use the **joint** minimum
$$
 \begin{aligned}
 \Delta=\min\big(&1/3,\nu(U_0)/4,\nu(U_1)/3,\nu(U_2)/2,
               \nu(Q_0)/3,\nu(Q_1)/2,\nu(Q_2),\\
              &\nu(L_0)/4,\nu(L_1)/3,\nu(L(P_2))/3,\nu(c')/3,\nu(s')\big)>0 .
 \end{aligned}
$$
Then $L$ globally has order at least $3\Delta$ on the two disks. With the variable at $P_1$ of weight $\Delta$, the orders of $U,Q,L$ are at least $4\Delta,3\Delta,4\Delta$. Thus $\nu(N_i)\ge(15-i)\Delta$. At $P_2$ the value of $N$ has order at least $15\Delta$ by the pure differences. The five-plus-one jets give global order at least $11\Delta$ on $N$.

At $P_2$ use weight $2\Delta$ on $X'$. The degree-five coefficient gives $\nu(M(P_2))\ge\Delta$, since modulo order $\Delta$ the row $U$ starts in degree two and $L$ vanishes. At order $11\Delta$ we therefore have [the homogeneous simple-mark equation](cyclic-elliptic-triple-split.md#4-incompatible-coefficients-at-the-simple-mark)
$$
        Z\big(D^3+3(D+A)^3\big)+DZ^4-BZ^5=0,\qquad D=c_0+s_0 Z ,
$$
where $A,B$ are the scaled constants of $L,M$. The coefficient of $N$ in degree zero has the stronger bound just proved. Hence $c_0=s_0=A=0$ by degrees one through four. The three contributions of $P_2$ to the minimum are strict.

At $P_1$ only the constant and linear terms of $L$ remain at weight $4\Delta$. The leading equation is exactly [the triple-mark equation (3)](cyclic-elliptic-triple-split.md#3-a-necessary-cubic-at-the-triple-mark), with the ratio there formed using $\epsilon$. The slope solves and four unit ideal checks in the [earlier replay](cyclic_elliptic_triple_split.py) apply. This forces $\Delta=1/3$, with all scaled small coefficients zero. In particular $\nu(N_3)=4$ with nonzero leading coefficient from $-M^5 Q$, the lower three jets have order greater than four and $\nu(N_4)>11/3$. Here $M(P_1)$ is a unit by the table. Also $N$ has global order greater than $11/3$ by the five-plus-one jets.

For clarity, the last contradiction uses just the jet ranks above. In the four-plus-two map use $U$ as one basis vector. Its six jets have order greater than $1/3$. A primitive relation killing the other five columns uses the cubic at $P_1$ and the linear coefficient at $P_2$ with unit coefficients. It evaluates on $N$ to order greater than four. Thus $\nu([X']N)=4$ at $P_2$. Repeat the simple-mark test with
$$
        \min(4/9,\nu(s'),\nu(c')/3,\nu(L(P_2))/3).
$$
All derivatives of $L$ have order at least one. Only at $4/9$ can a linear right side contribute, and it is then nonzero. The same degree comparisons give $\nu(s')>4/9$, $\nu(c')>4/3$, $\nu(L(P_2))=4/3$. Degree two forces $\nu(s')\ge1$ by the unique lowest term proportional to $L(P_2)^2 s'$ if the slope has smaller order. Degree three now has the unique lowest term proportional to $L(P_2)^2\kappa$, impossible. The [simple-mark term check](cyclic_elliptic_triple_split.py) still applies with the additional mixed products multiplied by integral factors or omitted. Among the lower-degree coefficients, the $U^2 Q(Q+\epsilon M)^2$ product in degree one contains $(c')^2(\epsilon M(P_2))^2$, and the $U(U+L)^3 Q(Q+\epsilon M)$ product has still higher order. The pure paired terms satisfy the bounds in the earlier proof.

Thus $\delta<1$ is impossible in Section 1. In the first row of the table and at the origin all small coefficients vanish in the original $X,y$ basis, contradicting the definition of $\delta$. The only other row was just excluded.

## 5. Finiteness at the remaining scale

It remains to control the **noneven** locus of (3)–(4) at $\epsilon=1$, allowing both $z$ and $\lambda$ to vary. Work over the algebraic closure in characteristic five. We first show that on any curve in this locus, at any place where $\lambda$ is integral, **every coefficient is integral**.

Otherwise dilate $y$ by a factor $D$ with a pole of the least size bringing all coefficients of (4) into the valuation ring after dividing the rows $U,Q,L,M$ by $D^6,D^4,D^6,D^2$. One may make a finite extension of the valuation ring. The coefficients of $N$ are determined by (3) and become integral after dividing by $D^{22}$. The new equation is (3) with $\epsilon=D^{-2}$ and the new $L$ is $\epsilon\lambda Q$ plus a quadratic. The reduction is a nonzero point of the top equation. The second row of the table is impossible by Section 4. In the first row put $X=y^2+f/3$ with the **current** coefficient $f$ of $U$ after dilation, so $U$ has no scalar $X^2$ coefficient. Here $y^2=X-f/3$ has two distinct values over zero. The reduced polynomials are $X^3,X^2,0,4X$.

To exclude this last possibility, normalize the valuation of $\epsilon$ to one. Take the largest $0<\Delta\le1$ giving orders $3\Delta,2\Delta,3\Delta,\Delta$ on $U,Q,L,M$ as lower bounds, with $X$ of weight $\Delta$ and $y$ of weight zero. The two distinct values give the usual pair bounds on $N$. Scale $X$ by $T'$ of valuation $\Delta$ and divide the rows by the indicated powers of $T'$, and $N$ by $(T')^{11}$. The coefficient of $Q$ in the rescaled $L$ is now $\epsilon\lambda/T'$ and the remaining terms have scalar slope. If $\Delta<1$, the two-sheet top argument of Section 2 contradicts maximality. Otherwise take $T'=\epsilon$. The comparison and homogeneous linearization of Section 2 force all odd parts to vanish identically, after a unit rescaling of $y$ to make its square have constant one. The changes preserve parity, contrary to the chosen curve. This proves the no-poles claim.

On a smooth projective model of a putative curve, constant $\lambda$ now makes all functions constant. Nonconstant $\lambda$ gives a place over 1. No coefficient has a pole there. The full equation test in Section 3 gives an even specialization. The homogeneous linearization in Section 2 with $y^2=X+z$ again gives an even generic point, impossible. Hence the noneven locus is **finite**.

## 6. Dimension of actual lifts

Section 2 excludes $\eta<1$ and even leading data. We now have $\delta=1$, $\eta\ge1$. To see the dimension count directly, take $T=e$ and use $S^2=eH_1$, an étale unit choice of square root after adjoining $\sqrt e$. The orders on the actual coefficients are as follows. Blanks use the original integral variables or the five normalizations.

| Row | $1$ | $x$ | $x^2$ | $x^3$ | $Y$ | $xY$ |
|---|---:|---:|---:|---:|---:|---:|
| $u$ | 3 | 2 | | | $5/2$ | $3/2$ |
| $q$ | 2 | 1 | | | $3/2$ | $1/2$ |
| $A$ | 2 | 1 | | | $3/2$ | $1/2$ |
| $B$ | 1 | | | | $1/2$ | |
| $C$ | 11 | 10 | 9 | 8 | $21/2$ | $19/2$ |

Also scale $H_0$ by $eH_1$, leaving $z$. These changes are invertible after inverting five. Keep the 13 high rows of $\Psi$ unscaled, use the remaining odd infinity equation divided by $e/S$, and take both entries of $\Psi/e^{11}$ at $x=eX,Y=S y$ through degree ten in $X$. These are integral on the chart. In the high rows the special-fiber solves are those of [the original high block](cyclic-elliptic-triple.md#3-two-sheets-and-nine-equations). They leave $\beta,\lambda$ free, determine the scalar cubic of $v$, the three positive scalar coefficients of $B$, its $xY$ coefficient, $H_1,\ldots,H_4$ and $A_3$. The odd infinity row makes $a$ scalar. The remaining 22 rows are equivalent to (3): the coefficient in scalar degree 11 cancels by $B_1=4$, and there is no odd degree 11 in (2)–(3). In (4) the 15 variables including $z$ and $\lambda$ therefore have finitely many possibilities on the required open. All six coefficients of $N$ are determined.

Only $\beta$ remains free. The normalized chart has removed the five model freedoms, so the dimension formula on horizontal closures over a DVR gives the claimed upper bound of one on actual embedded curves. This argument needs no simplicity of the isolated leading solutions.

## Replay

From the repository root run the following with NumPy, SymPy and g++ with C++17, keeping assertions enabled.

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python "$d/cyclic_elliptic_triple_audit.py"
python "$d/cyclic_elliptic_triple_equal.py"
python "$d/cyclic_elliptic_triple_dual.py"
python "$d/cyclic_elliptic_triple_split.py"
python "$d/cyclic_elliptic_triple_branch.py"
~~~

The new compiled test works with scalar arithmetic and optionally accelerates row additions by byte shuffles on supporting processors. The optional path changes no field operations. The two drivers invoking g++ build executables in temporary directories.

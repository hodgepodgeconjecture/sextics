# Two double zeros at the triple root

**Result for review.** On the [fixed sextic](../../data/cyclic-triple-residual/instance.rec), use the [triple-root plane at five](cyclic-elliptic-triple.md#1-a-different-pairing). Suppose the elliptic source has smooth reduction, and the common divisor of the reduced $u,q$ is **twice the fiber over zero** of their residual degree-two pencil $x=u/q$. Assume the fiber is unramified and $v$ is a unit there. Assume the reduced projection is **birational**. The values of $v$ in the frame $u=x^3,q=x^2$ may coincide.

**Every family of elliptic normal sextics through such a lift has dimension at most one.** The coefficient field may have arbitrary ramification. This includes all reductions in the [three-parameter family](cyclic-elliptic-triple.md), even at singular leading data. There are no compatible leading data in the original scaled system at either $h=1$ or $h=2$. A second possible scaling, with two primitive cube roots as values of $v$, gives dimension zero.

The central calculation proves finiteness of the normalized equations over the algebraic closure. It does not require a classification of their singular points. This rules out the required two motions in this chart. It gives no protected relation and leaves other reductions open.

## 1. The normalized system

Use the notation of [Sections 1–4 of the first calculation](cyclic-elliptic-triple.md#3-two-sheets-and-nine-equations), working over $k=\overline{\mathbb F}_5$. First put $V_\pm=3\pm s$, $h=s^2\ne0,4$. Allow $\lambda=0$. On each sheet use
$$
 \begin{aligned}
 U&=Z^3+fZ^2+gZ+c,&Q&=Z^2+D,\\
 L&=\lambda Z^2+aZ+b,&M&=B_1 Z+W,\qquad B_1=V-V^2,\\
 P&=2V^2 Q\big(U^3+3(U+L)^3\big)+2VUQ^3(Q+M)
                -2\big(Q^5 M+M^5(Q+M)\big).
 \end{aligned}
$$
Require $P_i=[Z^i]P=0$ for $10\ge i\ge4$ and compare the two values of each of
$$
                  P_3/V^5,\qquad (P_2-fP_3)/V^5.                      \tag{1}
$$
The parameters $s,\lambda,a$ are shared. For $V\ne2$ solve $P_{10},P_9,P_8$ for $W,g,c$ with slopes $-2,S,S$, $S=V(2-V)$. At $V=2$ solve the same rows for $W,D,b$ with slopes $-2,3,2$.

For $h\ne1$ and $\lambda\ne0$ the [corrected resultant argument](cyclic-elliptic-triple.md#4-a-finite-projection-over-the-algebraic-closure) gives a **finite morphism** from either single-sheet system through $P_4$ to $(s,\lambda,a)$ on this open. Indeed locally one of the two leading resultant coefficients in $f$ is a unit, then the cubic leading coefficient in $D$ is a unit, then one of the two quadratic leading coefficients in $b$ is a unit. This includes the locus $L_7=0$ in that argument. The correction removes terms of too low weight from the top calculation, changing the gcd to $(V+2)(V-2)^{12}$ and preserving the bound 162.

At $\lambda=0$, the same argument fixes $f,D$ up to finitely many choices. Both quadratic coefficients in $b$ can vanish only at $V^2+V+1=0$. The other value $1-V$ is then not primitive, so its triple is finite. On the exceptional sheet the slope of $c$ in $b$ is $\xi=2V/(2-V)$. The coefficient of $b^3$ in $P_2-fP_3$ is
$$
                  2V^2(\xi^3+3(\xi+1)^3)\ne0,
$$
since $(2V)^3+3(V+2)^3$ reduces to $2-2V$ modulo $V^2+V+1$. Thus the second comparison in (1) leaves finitely many $b$ here too.

It remains to control the **three shared parameters**. The steps below are exact polynomial tests. In particular the finite fields used for interpolation impose no field of definition on the unknowns.

## 2. Determinants on one sheet

For $h\ne1$ start with
$$
           P_7,P_6,P_5,P_4,P_3,P_2-fP_3.
$$
After the three solves multiply by $S^6$, then divide by $V^8(V-2)^{k_i}$ with $k_i=4,3,2,2,1,0$ respectively. Call the resulting polynomials $F_0,\ldots,F_5$. The quantities in (1) are $F_4/d_4,F_5/d_5$ with
$$
                   d_4=V^3(V-2)^5,\qquad d_5=V^3(V-2)^6 .
$$
At $h=1$ use $S^6$ times the six entries without division on the $V=4$ sheet and the raw entries on the $V=2$ sheet, with their respective solves. Then $d_4=d_5=1$ at four and $d_4=d_5=2$ at two.

Give $f,D,b$ weights $1,2,3$ (use $f,g,c$ at $V=2$) and $\lambda,a$ weights $1,2$. Each $F_i$ has weight at most $4+i$. Use the 204 monomials in the three sheet variables of weight at most 16 as columns. Take monomial multiples of $F_0,F_1,F_2$ in each weight through 16, retaining a basis of the top rows by Gaussian elimination at a single test value of $V$, $\lambda=1,a=0$. Use the 20 nonpivot monomials as multipliers of $F_3$. The selected counts are $102,52,30,20$. Move the unshifted $F_3$ row to the end. **Freeze the row list** before any interpolation. The [matrix program](cyclic_elliptic_triple_matrix.cpp) specifies the ordering and checks the weights and counts.

Call the determinant $H$ in this calculation only, and denote its versions ending in $1,F_4,F_5$ by $U_0,K_0,R_0$. At a solution
$$
                   H=0,\qquad K_0=U_0 F_4,\qquad R_0=U_0 F_5.
$$
Indeed the column of evaluated monomials annihilates the first 203 rows and starts with one. The last-row cofactor functional is proportional to evaluation, or zero if the first rows drop rank. There is no division by $U_0$.

For monomials $a^i\lambda^j$ the bounds on $2i+j$ are $140,133,141,142$ respectively, by subtracting the total column weight from the total row weight. For the usual $F_p$, $0\le p\le3$, the [driver](cyclic_elliptic_triple_projection.py) checks that the $V$-degree of a coefficient of weight $w$ is at most
$$
                 c_p+2(4+p-w),\qquad (c_0,c_1,c_2,c_3)=(2,3,4,4).
$$
Thus in $H$ the $V$-degree at $a^i\lambda^j$ is at most $560+2(140-2i-j)$, using the four row counts.

## 3. Varying the sheet separation

First select rows at $V=t$ with $t^4=2$ in $\mathbb F_{625}$. Two further inequalities on the support of $H$ hold identically:
$$
                        i+j\le113,\qquad i+2j\le214 .
$$
A violation requires $2i+j\ge108$, so the coefficient has $V$-degree at most 624. The program reconstructs the triangle $2i+j\le140$ at all 625 values of $V$ (165 Frobenius representatives) and checks both inequalities. The coefficients of the fixed determinant belong to the prime field. The pivot choice selected row indices only.

Now specialize $s=t$. Both determinants have nonzero coefficients at all four outer vertices
$$
                  (0,107),\quad(12,101),\quad(27,86),\quad(70,0).
$$
On each of the three connecting edges take the polynomial in one variable with coefficients along the edge, stepping by the primitive lattice vector. For each edge the two sheet polynomials have gcd one.

Suppose there is an irreducible curve of solutions with $s$ nonconstant. On its smooth projective model take a place over $s=t$. If either $a$ or $\lambda$ has a pole, the minimum valuation from the indicated support occurs at one vertex or along one of these three edges. This also covers a zero or identically zero value of the other coordinate, using the endpoint on its coordinate axis. The vertices remain units. A vertex cannot cancel. An edge would require a common nonzero root, the same ratio of leading units on the two sheets. Hence $a,\lambda$ are finite there.

The following test excludes even finite values at $s=t$. It will also handle $h=1,2$ directly. For each fixed pair form the 140-column Sylvester matrix in $a$ of $H_+,H_-$, with shifts $0$ through $69$ for each. In addition to its determinant compute two more by replacing the last row $a^{69}H_-$ with
$$
     d_{4,-}K_{0,+}U_{0,-}-d_{4,+}K_{0,-}U_{0,+}
$$
or the corresponding expression with $d_5,R_0$. All three vanish at any finite compatible pair, by evaluation at the common $a$. For $h=1,2$ choose rows at the actual $V$ of each sheet. Here are the degrees in $\lambda$.

| $s$ | Sylvester | Cubic comparison | Quadratic comparison | Gcd of first two |
|---|---:|---:|---:|---:|
| $t$ | 8999 | 9002 | 9003 | 1 |
| $t^2$ | 8984 | 8984 | 8988 | 1 |
| $1$ | 8999 | 9002 | 9002 | 1 |

The bounds are 9800 and at most 9797 for the replacements. The total coefficient index in $a$ is 4900, increasing by 69 when the last shift is removed. In particular all the polynomials used here have degrees at most the stated bounds, with the [comparison program](cyclic_elliptic_triple_compare.cpp) using 12,207 distinct nodes. In all three tests both $a^{70}$ coefficients in $H$ are nonzero. The gcd test excludes the finite specialization even if some sheet variables had poles. This proves that $s$ cannot vary, and excludes $h=1,2$ altogether.

## 4. Fixed separation

Use a new fixed selection at $V=t$, now $t^5=t-1$ in $\mathbb F_{3125}$. Reconstruct $H$ at $\lambda=1,2$ in $s,a$, with $\deg_s [a^i]H\le840-4i$. Its $a^{70}$ coefficient is independent of $\lambda$ by the weight bound. The gcd of this coefficient in $s$ and its reflection under $s\mapsto-s$ is
$$
                   (s+2)^{10}(s-2)^{10}s^{44}(s^2-2)^2 .
$$
For all remaining $s$ this makes $a$ finite over $\lambda$. In particular a curve with $\lambda$ nonconstant specializes to finite $a$ over both $\lambda=1$ and $\lambda=2$. The sheet variables are finite there by Section 1.

For each fixed $\lambda=1,2$ divide $H$ by the degree-470 common factor in $s$ specified in `fixed_lambda` of the driver. We justify its removal, since some factors have roots in the allowed open. In the single-sheet incidence with variables $s,a,f,D,b$, four equations give every irreducible component dimension at least one. At a root of the removed factor a component lying over that constant $s$ would map finitely onto the entire $a$-line, by Section 1, and have a point over $a=0$. The linear factors have only excluded roots. For every other listed factor $y(s)$ the driver checks at $a=0$ full column rank of the matrix of **all** shifts of $F_0,\ldots,F_3$ through weight 16 modulo $y$. This is a $305\deg y$ by $204\deg y$ calculation after restriction to the prime field. The rows therefore span even the constant polynomial, precluding that point. Consequently the quotient determinant vanishes identically on every component, including its points above removed factors.

The quotient has $\deg_s [a^i]\le350-4i$. Its Sylvester determinant with the reflection in $s$, eliminating $a$, has degree at most $140\cdot350-4\cdot4900=29400$ in $s$. Both determinants are even of degree 14665 in $h=s^2$. Their monic gcd is
$$
                              h^{35}(h-2)(h-4)^{792}.
$$
This excludes a varying $\lambda$ for every remaining $s$. With both constant, $a$ has finitely many choices, then so do all sheet variables. A positive-dimensional component would contain a curve on which one coordinate varies. Thus **the entire normalized system is finite**.

The two outer interpolations use multiplicative subgroups of orders 12,207 and 48,828 in $\mathbb F_{5^8}$ with $u^8=2$, embedding the first $t$ as $u^2$. Both orders exceed the respective degree bounds. The comparison program checks the period of the generator, uses Frobenius orbits and an inverse finite Fourier transform, and returns coefficients to the driver for the gcd tests.

## 5. Where the weights come from

First take distinct values on the two sheets. Section 8 deals with equal values. Write $e=5$ and $\nu(e)=1$. The [rank-three argument](cyclic-elliptic-drop.md#1-the-rank-three-equation) gives integral $A,B,C$ in the ambient frame
$$
             (u,v,K(u+eA),j(v+eC),q,j(q+eB)).
$$
The reduced degree-six bundle is three times the pencil, since its fixed divisor for $u,q$ is twice a fiber. Lift that cube root locally, an étale choice since three is a unit. Use a smooth binary quartic $Y^2=H(x)$, allowing a simple branch at infinity. Normalize the reduced rows to $u=x^3,q=x^2$ and
$$
          v=P(x)+(1+\beta x)Y,\qquad H(0)=h\ne0.
$$
The factor at $Y$ can be normalized by the distinct values hypothesis. Use the five model freedoms on the lift to set the **scalar** coefficients $u_2=q_3=0$, $u_3=q_2=1$ and $[Y]v=1$. Translation and the opposite projective change of pencil have slopes 3 and 1 on the two zero conditions up to signs. Pencil dilation and common frame scale have weight pairs $(3,1),(2,1)$ on the two unit conditions. Scaling $Y$ gives the last pivot. Thus these are étale local normalizations, leaving 36 variables in place of the 41 direct variables.

In the reduced equation $C$ vanishes on at least four times the common divisor and hence is zero. Removing $x^{10}$ gives
$$
               2(x^5 A+B)=3xv^2+(3x^2+2x)v+x^6.                    \tag{2}
$$
The odd coefficients at degrees two through four imply
$$
 P=3+2x+d(1-\beta x+\beta^2x^2-\beta^3x^3).
$$
In particular $B_0=0$, $[Y]A_0=-d\beta^4/2$, $[Y]A_1=0$. Here subscripts 0 and 1 in a section refer to pairs of coefficients in $1,Y$, and their valuation is the minimum. Write $V_\pm=3+d\pm\sqrt h$. The scalar part on the right of (2) is $3xJ+x^6$ with
$$
 J=(1+\beta x)^2H+(P-3-2x)^2-(3+2x)^2 .
$$
Thus $J_3=0$. If $\beta=0$ and $A_0=0$ then $h_3=h_4=0$, impossible for a smooth binary quartic.

For an actual lift define
$$
 \delta=\min\left(1,\frac{\nu(u_0)}3,\frac{\nu(u_1)}2,
 \frac{\nu(q_0)}2,\nu(q_1),\frac{1+\nu(A_0)}3,
 \frac{1+\nu(A_1)}2,\nu(B_0)\right)>0 .
$$
Give $x$ weight $\delta$. Then $u,q,eA,B$ have orders at least $3\delta,2\delta,3\delta,\delta$. In $\Phi=7F_*/e$ all terms away from the pure $v$ pair have order at least $11\delta$. Indeed the mixed terms have this bound directly, the pure $u$ pair after the cancellation using $K$ has order at least $15\delta$ by factoring off $A$, and the pure $q$ difference has the factor $B$. The pure $v$ difference is $C$ times a unit at both points. Evaluating in the two series $Y_\pm(x)$ preserves the minimum order of a coefficient pair by the unit determinant at zero. Hence
$$
                    \nu(C_i)\ge(11-i)\delta .
$$
At infinity in the cubic frame $u$ is a unit and $q$ has order at least $\delta$, since its scalar cubic part is zero. The coefficient of $A$ from the pure $u$ difference is a unit, and the remaining errors have order at least $\delta$. This works in the free rank-two algebra with $(Y/x^2)^2=h_4$ on this fiber, including $h_4$ nonunit. In particular $\nu(A_3),\nu([Y]A_1)\ge\delta$.

Suppose $\delta<1$ and take $t$ of valuation $\delta$. At $x=tZ$ reduce $u/t^3,q/t^2,eA/t^3,B/t,C/t^{11}$ to $U,Q,L,M,N$. On each sheet
$$
 \begin{aligned}
 U&=Z^3+u' Z+c',& Q&=Z^2+rZ+D',\\
 L&=aZ+b',& M&=(V-V^2) Z+W',\\
 0&=2V^2 Q\big(U^3+3(U+L)^3\big)+2VUQ^4-2Q^5M-2V^5N .              \tag{3}
 \end{aligned}
$$
Here $a$ is common by the bound at infinity, and $N$ is a cubic with common quadratic and cubic coefficients. The slope in $M$ follows from (2). In (3), $eB/t^2$ vanishes, while the first divided pure difference still contributes $Q^5M$. Center the quadratics as before, obtaining $f=-3r/2$. These are exactly the top equations used above, with $\lambda=0$ and $a$ of weight two. The slope of $M$ affects only degrees 11 and 1 after centering.

* If $a\ne0$, then $\delta\ge1/2$, so $A_0$ reduces to zero. Consequently $\beta\ne0$ and $d=0$. Scale to $a=1$. On each sheet the determinant of the top system through degree four is the $a^{70}$ coefficient of $H$ from Sections 2–4. Indeed only the top weight can contribute to this coefficient and all the $\lambda$ terms disappear. Both would have to vanish. Section 4 excludes this outside $h=1,2$ and the two direct tests in Section 3 cover these values.
* Suppose $a=0$. At $f\ne0$ scale to $f=1$. The corrected top resultant gcd excludes every $V\ne0,2,3$. At $V=2,3$ solve the three top rows as in Section 1. The four remaining equations through degree four generate the unit ideal, checked in the [short replay](cyclic_elliptic_triple_ramification.py).
* Hence $f=0$ on both sheets. For $V\ne2,3$ the coefficient of $D^2$ in $P_7$ forces $D=0$, then $P_5$ forces $b=0$ unless $V$ is a primitive cube root. At $V=3$ the rows at seven through five are $0,Db,D^3-b^2$. At $V=2$ they are $g^2,2cg,c^2+2g^3$. Both cases give the zero triple. A lone primitive sheet is excluded as a source of nonzero $b$ by the cubic coefficient of Section 1 and the common quadratic coefficient of $N$.

If all these triples vanish, so do $W,g,c,r$ and all the leading small coefficients, contradicting the minimum defining $\delta$. Thus only two primitive values can escape. They give $d=-1$, $h=3$. If $\beta=0$ the reduced $A_0$ must be nonzero by smoothness, so $\delta=1/3$ with the same nonzero $b$ on both sheets. This contradicts the quadratic comparison $2V_+^2 b_+^3=2V_-^2 b_-^3$ derived below. If $\beta\ne0$, $[Y]A_0$ is nonzero, so again $\delta=1/3$.

## 6. Dimension in the ordinary scaling

When $\delta=1$, $A_0,A_1$ both reduce to zero, so $\beta\ne0$ and $d=0$. Equation (2) gives precisely the original formulas with $\lambda=A_2$ on reduction, now allowing $\lambda=0$ or $h=1$. The leading comparison of $C$ is still (1).

Here are details ensuring that fractional valuations of other coefficients cause no loss. Use the **actual** $\beta=[xY]v$, $h=H(0)$ and $\lambda=A_2$ in the integral representatives of [the first note](cyclic-elliptic-triple.md#2-rescaling-all-36-equations). The 13 high variables are the three scalar coefficients of $B$ in degrees 1–3, $h_1,\ldots,h_4$, $A_3$, $[xY]B$ and the four scalar coefficients of $v$. They agree with these representatives modulo the ideal $(e)$, even in a ramified ring. Indeed all remaining differences already have order at least one by the definition of $\delta$ and the normalizations. The high equations have a unit 13 by 13 derivative in these variables by [the high pivots](cyclic-elliptic-triple.md#3-two-sheets-and-nine-equations), using only $\beta\ne0$. A smaller positive order in any of the 13 differences contradicts invertibility at the first such order.

Thus all the indicated divisions give integral coordinates in the 36-variable normalized chart. In the original table fix the five normalizations and set the corrections of $\beta,h,\lambda$ to zero. On the special fiber the 13 high solves, the common $a$, six sheet solves, and six coefficients of $C$ leave $\beta$ and the nine normalized unknowns. The infinity equation making $a$ common uses $3\beta^2h_4=2\lambda$ and holds also at $\lambda=0$. Sections 1–4 leave **at most one dimension**, without any Jacobian hypothesis at the normalized zero.

After inverting five the rescaling is a change of coordinates on the normalized chart. For each horizontal component through a lifted point the local dimension of the special fiber at its reduction is at least the dimension of the generic family, by the dimension formula over a DVR and the principal ideal theorem. One may extend the DVR to contain the point and split the sheets. The normalized presentation has removed the five model freedoms as in Section 5. This proves the asserted bound in this case.

## 7. Two primitive cube roots

Take $\pi^3=5$ and $\delta=1/3$. In (3) the two sheets have $f=g=D=W=0$, $c=(2V-1)b$, $V^2+V+1=0$. Dividing (3) by two, the quadratic coefficient before subtracting $V^5N$, divided by $V^5$, is $2V^2 b^3$. Thus both $b$ are nonzero, since one is, and with $V=V_+$, $V_-=V^2$,
$$
              z=b_-/b_+,\qquad z^3=V,\qquad z^6+z^3+1=0.
$$
As shown above, $\beta\ne0$. Put $y=V-2=\sqrt3$. Since $[Y]A_0=\beta^4/2$ we have
$$
        b_+=y\beta^4/(1-z),\qquad [1]A_0=(1+z)b_+/2.
$$

We give the next equations and explain their use even with additional ramification. Use the normalized 36 variables of Section 5. Scale the pairs $u_0,u_1,q_0,q_1,B_0$ by $\pi^3,\pi^2,\pi^2,\pi,\pi$ respectively and $C_i$ by $\pi^{11-i}$. Leave $A,v,H$ and the rest of $B$ unscaled. At $x=\pi Z$ use the two series of $Y$ and the same letters $U,Q,A,v,M,N$ for $u/\pi^3,q/\pi^2,A,v,B/\pi,C/\pi^{11}$. The coefficients of $\Phi/(2\pi^{11})$ through degree ten in $Z$ are integral. Combine them with the 14 original high coefficients of $\Phi$ at $x^i$, $i\ge11$. This uses invertible triangular combinations at zero after scaling.

On the special fiber the high coefficients are exactly (2) in degrees 1 through 8 of the scalar part and 1 through 6 of the odd part. They solve for 14 variables, leaving in this block $d,h,\beta,h_1,h_2,[1]A_0$. Indeed the odd equations determine $[xY]B$, three coefficients of $P$ once its constant is fixed, and $[Y]A_0,[Y]A_1$. The scalar equations determine $B_1,B_2,B_3$, then $h_3,h_4$ by $J_3,J_4$, then the scalar coefficients $A_1,A_2,A_3$. All pivots are units.

The low equations in degrees ten through five have unit derivative on each sheet in the constant of $M$, the linear coefficient and constant of $U$, the linear coefficient and constant of $Q$, and the value of $v$ at zero. The two values of $v$ replace $d,h$. To see invertibility, degree ten solves the constant of $M$. Degree seven solves the linear coefficient of $Q$ with nonzero slope proportional to $Vc$. Degrees nine and six solve the linear coefficient of $U$ and the constant of $Q$, with determinant $-V-1$ after dividing degree six by $b$. Degrees eight and five give $c=2Vb/(2-V)$ and a simple zero of $V^2+V+1$ times a unit. These solves hold with $b$ varying, since the primitive value is independent of $b$. In degrees three through zero use six pivots on $C$, saving the cubic and quadratic comparisons. The quadratic comparison solves $[1]A_0$ since $z\ne1$ and both $b$ are units. This gives 33 unit pivots. Write the remaining three coordinates as $\beta,m,n$ where
$$
                  Y_\pm(x)=\pm y(1+mx+nx^2+\cdots)
$$
on reduction.

Work on this smooth local 33-equation chart, or in its completed local ring. The displayed initial values hold **modulo $(\pi)$** on the chart by the unit solves. In particular the linear coefficient of $U$, the linear coefficient and constant of $Q$, and the constant of $M$ vanish modulo $(\pi)$. This permits expansion in $\pi$ without assuming that free parameters vary in integral powers of $\pi$.

Through order two in $\pi$, the [replay](cyclic_elliptic_triple_ramification.py) checks the original polynomial gives
$$
 v^2Q\big(U^3+3(U+A)^3\big)+vUQ^4-MQ^5-v^5N
                  -\pi vU^2 Q^3+\pi^2 vUQ^3 M .                      \tag{4}
$$
Work modulo $\pi^3=5$. To compute the remaining conditions write $b,c,V$ for the actual constants of $A,U,v$ at zero in this expansion. Use
$$
 \begin{aligned}
 U&=Z^3+c+\pi g_1 Z+\pi^2 f_2 Z^2,& Q&=Z^2+\pi(r_1 Z+D_1),\\
 A&=b+\pi a_1 Z+\pi^2 L_2 Z^2,& v&=V+\pi p Z+\pi^2 q_2 Z^2 .
 \end{aligned}
$$
The coefficients can include higher corrections. In $U$ the possible quadratic correction begins at order two by the normalized $u_2$ and the vanishing linear pair modulo $\pi$. In $Q$ the quadratic correction from the linear pair can be omitted after $r_1=0$ on reduction, by degree seven below. Contributions to the cubic comparison from the lower pairs of $N$ start at order two and to degree four at order three. The term $MQ^5$ contributes nothing to degrees three through nine at these orders.

Degree seven at first order gives $r_1=0$ on reduction. Degrees nine and six give
$$
          g_1=(2V-1)a_1-Vbp-Vb+2b,\qquad D_1=Vbp+b .
$$
For these first-order equations the initial degrees seven, nine and six vanish identically at zero linear coefficients and zero constant of $Q$, for arbitrary $b,c,V$. Likewise the initial degree three vanishes. Comparing the cubic after division by $\pi$ requires equal sheet values of
$$
                b^2\big(-(V+1)a_1-Vbp\big).                         \tag{5}
$$
Degree four vanishes through first order. Its linear term in the slope of $Q$ has zero coefficient on the primitive locus, and that slope is already divisible by $\pi^2$. No other first-order term there requires a correction of $b,c,V$. Dividing by $\pi^2$ and removing the unit $b$ gives on each sheet
$$
          Vb L_2+V a_1^2+2V b^2p^2+2a_1bp
                           +b^2(p^2+2p-q_2-1)=0.                    \tag{6}
$$
The $f_2$ coefficient vanishes as well. Thus these three divided equations are necessary on the horizontal closure.

For clarity, compute the entries of (5)–(6) entirely on reduction. Start $H$ with $3+mx+3(m^2+2n)x^2$, then impose $J_3=0$, $J_4=4[1]A_0$. For $Y_0=\pm y$ on that sheet take
$$
 \begin{aligned}
 p&=2+\beta+(\beta+m)Y_0,& q_2&=-\beta^2+(\beta m+n)Y_0,\\
 a_1&=4J_5+3+\beta^4Y_0m/2,& L_2&=4J_6+\beta^4Y_0 n/2 .
 \end{aligned}
$$
In $\mathbb F_5[z]/(z^6+z^3+1)$ subtract (5) after removing $\beta^8$. Its coefficient of $n$ is a unit times $\beta^3$ and it is linear in $n$. After substitution into (6), clearing powers of $\beta$ and stripping all common powers of $\beta$ from each equation, both are quadratic in $m$ with leading coefficient a unit times $\beta^3$. Their resultant in $m$ has degree 16, order 6 and leading coefficient $z^5+z^2-z-1$ in $\beta$. This leaves at most ten nonzero choices of $\beta$ for each $z$, then finitely many $m,n$. The special fiber of the horizontal closure is locally zero-dimensional, proving the stronger bound here.

## 8. Coincident values for a birational projection

It remains to justify the assertion when $v$ is a unit with equal values on the two points. Birationality means its odd part is nonzero because $u/q=x$. Use the normalization $[xY]v=1$ on the lift, so the odd part is $(\gamma+x)Y$ and $\gamma$ reduces to zero. Keep $h=H(0)$ a unit. On reduction the odd part of (2) gives $P=3+2x+d x^3$, so both values of $v$ are 3. The estimates of Section 5 apply unchanged. For $\delta<1$ the top system (3) has $V=3$ on each sheet.

Here is a single graded calculation covering both $a=0$ and $a\ne0$ at $V=3$. In the ordinary equations $P_7,\ldots,P_4$ after solving $W,g,c$, give $f,D,b,a$ weights $1,2,3,2$ with $\lambda$ fixed. Their top forms of weights $4,5,6,7$ are exactly the corresponding equations of (3), up to a unit. Their monomial multiples span the entire graded pieces in weights 15, 16 and 17 by the [equal-value replay](cyclic_elliptic_triple_equal.py). They span every higher weight by induction since the variable weights are at most three. Thus the only common zero of the top forms is the origin. In (3) this also kills the remaining coefficients, contradicting minimality of $\delta$. Hence $\delta=1$.

In the ordinary scaling use the 36 normalized variables. Scale $u_0,u_1,q_0,q_1,B_0,C_i$ as in Section 7 with $e$ replacing $\pi$, and additionally $A_0,A_1$ by $e^2,e$. Use the low coefficients of $\Phi/e^{11}$ at $x=eZ$ through degree ten, the high coefficients of $\Phi$ unchanged except for $x^{16}Y$, which is divisible by $e$ identically and is divided by $e$. Keep $\gamma,h,\lambda=A_2$ free. The 13 high solves work near $\gamma=0$. Indeed the four odd equations in degrees two through five of (2) determine the scalar cubic of $v$ since the odd factor is $\gamma+x$. Degree one determines $[xY]B$. In the scalar part use $B_1,B_2,B_3$, then $h_1,\ldots,h_4$ with coefficient 3 on the diagonal at $\gamma=0$, then $A_3$. In particular at $\gamma=0$ we have
$$
         P=3+2x,\qquad (h_1,h_2,h_3,h_4)=(0,0,3,4\lambda).
$$
In the odd row at infinity after division, the same comparison as in [the original chart](cyclic-elliptic-triple.md#3-two-sheets-and-nine-equations) makes $a$ common, now using $3h_4=2\lambda$. At $\gamma\ne0$ on the special fiber we can rescale $Y$ by $\gamma$ and Sections 1–4 apply with separation $\gamma\sqrt h$. This part has dimension at most one.

At $\gamma=0$ the two sheets have identical equations in $f,D,b,a$ at fixed $\lambda$. The graded calculation proves finiteness over the $\lambda$-line by reduction of every monomial of weight above 14. At $\lambda=1$ the replay uses the 903 multiples through weight 17 on 726 columns. The 70 remaining monomials have weight at most 14. Multiplication by the four variables on these monomials uses just the same rows. The matrices commute, satisfy the defining relations and send the vector of 1 to the given basis under its 70 monomials. This verifies the quotient algebra. The first 70 powers of $a$ span it and the degree-70 relation is squarefree. In particular $a$ alone determines the triple there. Generation by these same powers persists on a nonempty open of the $\lambda$-line by finiteness and Nakayama's lemma.

A component of dimension at least two on this part of the special fiber would have to vary $\lambda$, since the only other free parameter is $h$. Thus generically on such a component the triples coincide because $a$ is shared. Undo the common centering. The scaled polynomials $U,Q,L,M$ then have zero odd parts. We show that the next odd equations preclude this component from being horizontal.

Write
$$
     T=V^2Q\big(U^3+3(U+L)^3\big)+VUQ^3(Q+M)-Q^5M-M^5(Q+M).
$$
Take the ten columns
$$
                 T_X,\quad ZT_X,\qquad X=U,Q,L,M,V,                 \tag{7}
$$
differentiating before substitution. Use rows in degrees 2 through 11. These columns have degree at most 11, since the leading coefficient in $T_V$ vanishes at $V=3$. The rank test is unchanged by common centering, which preserves linear variations and polynomials of degree at most one in the output. At $\lambda=1$ the block matrix of multiplication by these entries in the 70-dimensional algebra has **rank 700**. Thus (7) is invertible on every point of that fiber and hence generically over $\lambda$, again by finiteness.

To explain why (7) is the necessary test, work locally on a putative horizontal closure at a generic point of the component. Let $I$ be generated by the eight odd constant and linear coefficients of the actual scaled $U,Q,L,M$ (using $Y$ as basis element), and $\gamma,e$. These all vanish at the point. In the scaled $v$ the odd part is exactly $(\gamma+eZ)Y$. The odd rows in degrees 2 through 11 of $\Phi/(2e^{11})$ at $x=eZ$ lie in $I$, and modulo $\mathfrak m I$ for the local maximal ideal their expressions on the ten generators are (7). Indeed at $e=0$ the scaled polynomial is $T-v^5N$. The odd part of $N$ has degree at most one, and the derivative of the fifth power vanishes. Even keeping $e$ to first order, $(v_{\rm even})^5$ has no varying $Z$ coefficient to this order, since $5=e$. Other terms with an extra $e$ at the diagonal have only even inputs, except for $N$, whose nonlinear occurrences in the pure difference and occurrences in the mixed terms carry at least $e^2$. Reduction by $Y^2=H(eZ)$ preserves parity. These observations also justify using the degree-eleven row without an additional division.

The ten equations therefore give $I=\mathfrak m I$ and hence $I=0$. This would kill $e$ on the horizontal closure, a contradiction. The dimension bound of Section 6 follows also for coincident values. The argument has used birationality to normalize one of the two odd coefficients of $v$.

## Replay

Use Python with NumPy and SymPy, and g++ with C++17 and OpenMP. Keep assertions enabled. From the repository root run

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python "$d/cyclic_elliptic_triple_audit.py"
python "$d/cyclic_elliptic_triple_finite.py"
python "$d/cyclic_elliptic_triple_projection.py"
python "$d/cyclic_elliptic_triple_ramification.py"
python "$d/cyclic_elliptic_triple_equal.py"
~~~

The projection driver builds both C++ programs in a temporary directory. It defaults to six OpenMP threads if `OMP_NUM_THREADS` is unset. All determinant and interpolation computations are in finite fields.

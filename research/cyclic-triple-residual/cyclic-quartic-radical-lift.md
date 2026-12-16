# Two-dimensional lifting at 25 and a second obstruction

The [local calculation](cyclic-quartic-radical.md) leaves 126 exceptional flags on each symmetric pattern. For these the divided error vanishes on the entire length-twelve divisor $4\Delta$. The two remaining global equations really do admit a two-dimensional family through precision 25 on the protected member. There is a new obstruction at precision 125. It excludes all 126 exceptional flags on the eight symmetric patterns for which $\Delta$ avoids the marks. On the other four symmetric patterns, the 120 exceptional flags supported on $v,x$ are excluded as well. The other flags and the skew patterns are outside this exclusion.

## The two remaining equations

Take the unmarked equation on the actual member in the form
$$
 M_0+5R M_1+(5/7)R^2xy-DB^3+(5/7)^2(st)^2H^2=0,
 \qquad dH=T^3+vxy.
$$
Use the notation of the [common divisor calculation](cyclic-quartic-radical.md). For the 120 exceptional flags supported on $v,x$ write
$$
 v=N,\quad x=\eta N,\quad \eta^6=-1,\qquad
 T=A V+A'J,\qquad y=C V+C'J.
$$
Indeed the tangent-plane quotient has coordinates $T,y$ in this case. The six remaining flags have $x=N,y=\eta N,T=A V,v=C'J$.

At the first divided order the five transverse columns cannot help cancel an error vanishing on $4\Delta$, as proved previously. The other 21 independent columns lie in
$$
 H^0(\mathcal L^6(-4\Delta))=J^2 H^0(\mathcal L^4),
$$
where equality denotes the subspace in $H^0(\mathcal L^6)$. Its dimension is 23. The replay uses a basis for this subspace, checks containment and takes two left-kernel rows independent on it. Denote the resulting projection by $P$.

For support $v,x$ lift $\eta$ as a sixth root of $-1$. With $g=\operatorname{diag}(g_1,g_2)$ in the positive sign convention use the lift $Z=p^2-\kappa V^2$ and set
$$
 e_0=\frac{g_1 V^6+g_2 J^6-D(lJ)^3}{5}\pmod5 .
$$
Here $J=p+z$ and the numerator is reduced in $1,z$ before division. The signed data have $B=\epsilon lJ$, $\epsilon=\pm1$, with quotient Gram matrix $\epsilon g$. Because $P$ kills all seven monomials $V^{6-i}J^i$ as verified for each pattern, any lifts of the two linear combinations $T,y$ give the same projected Fermat error $\epsilon P e_0$. Indeed their difference from the diagonal expression has coefficients divisible by five. The other contributions give the two equations
$$
 P\left(\epsilon e_0+
 3(\eta N^2 T^3 y+R T^3 y+R N y^3+\eta R^2 N y)\right)=0.           \tag{1}
$$
The factor three is $1/7$ in characteristic five. These terms all vanish on $4\Delta$. In the six cases supported on $x,y$, the marks alone will suffice in the eight patterns considered below.

## A pair of conjugate examples

Use a generator $\theta$ with $\theta^4=3$ and put $\lambda=\theta^2$. In the replay the field element $a+b\lambda+c\theta+e\lambda\theta$ has code $a+5b+25c+125e$, with prime-field digits. Binary rows are again written in increasing $t$-degree. Take
$$
 \begin{aligned}
 Z&=(2,2,4,0,4,2,2),& V&=(1,3,1,2),\\
 p&=(3,4,0,0),& J&=p+z,\qquad B=(s+t)J,\\
 T&=2((3+\lambda)V+J),&y&=\lambda(V+(4+2\lambda)J),\\
 v&=N,&x&=2N,\\
 N&=[19]s^3+[17]s^2t+3z+d([i]s+[j]t).
 \end{aligned}
$$
Brackets here decode integers in the preceding basis. The two pairs $(i,j)$ are $(356,359)$ and $(406,409)$, exchanged by the 25th power. Both have $g=\operatorname{diag}(1,2)$ and $p^2-Z=2V^2$. The four marks have nonzero $N,y$ and satisfy $T^3+2N^2y=0$. The cubic $V$ is irreducible over five and stays irreducible over the field of 625 elements. The computed restriction of $N$ to $\Delta$ is nonzero, hence a unit everywhere there.

The two tests (1) vanish at both points. Holding $V,J$ and the marks fixed, their derivatives in the two coefficients of $d(is+jt)$ have rank two. The replay uses symmetric differences, exact for quadratics in characteristic five. Here is the deformation argument for the resulting family.

* In the smooth eight-dimensional unmarked special fiber, the four marks are independent. Infinitesimally write the quotient rows as the fixed stripped rows times a varying common factor $h$. The derivative of $T^3+\eta N^2y$ at a mark is $2\eta Ny$ times $\delta N-N\,\delta h/h$. As the divisor and $N$ move these variations give $H^0(\mathcal L(\Delta))$. Simple principal parts at the three points are arbitrary since $N$ is a unit there, and regular sections of $\mathcal L$ are free. This degree-nine bundle evaluates onto the four marks by Riemann–Roch. Here $\Delta$ is reduced and avoids the marks.
* After imposing the marks we have four parameters in characteristic five. Eliminate the independent equations in the full relative presentation, including these four. The remaining nine equations vanish identically on the special fiber, so they are divisible by five. Their quotients modulo five are the first obstruction in the unmarked cokernel, since adjustments along the eight motions can always restore the marks.
* Over the full moving-divisor family the error lies in the rank-23 subbundle of sections vanishing on $4\Delta'$ for the moving divisor $\Delta'$. To see this, lift the stripped triple and the divisor as in the [DVR comparison](cyclic-quartic-radical.md). The divided Fermat error contains the sixth power of the moving factor. Each mixed term contains at least the fourth power, since $T,y$ contain the factor and $R$ contains its square. The 21 columns from changes inside the tangent plane, changes of $B$, the branch sextic and the bundle remain in this subbundle and have constant rank 21 near the point. The five transverse columns stay independent modulo the subbundle. Thus the first obstruction factors through a rank-two quotient over the family. Its two coordinates at the fixed divisor are exactly (1).
* The two derivatives just verified lie in the kernel of the four marked evaluations. The zero locus of this first obstruction on the marked four-dimensional base is consequently smooth of dimension two. It lifts through precision 25. For instance lift the four parameter series from the resulting formal surface arbitrarily to the length-two unramified coefficient ring and solve the eliminated equations there. The remaining equations are five times functions zero modulo five. This produces a family with two independent reductions of the motions.

This is a result on the pair chart at finite precision. It supplies no characteristic-zero pairing.

## An obstruction at 125, including ramified lifts

Assume that the divisor avoids the marks and that we are in the $v,x$ case. Work near $\Delta$ on a putative DVR lift with $5$ of valuation $e$. The following calculation only needs precision $\varpi^{2e+1}$, in particular precision 125 in the unramified case. The moving-divisor description modulo five allows a lift of that divisor with local equation $h$ reducing to $V$. Locally
$$
 T=h T_1+5T_2,\qquad y=h y_1+5y_2,\qquad B=h^2 b_1+5B_2 .
$$
On the central divisor $T_1=A$, $y_1=C$, $b_1=b_0=l\kappa/(2p)$ in the positive sign convention, with the sign changed if necessary. Thus $D b_0^3=\epsilon g_1$. Throughout these eight cases $D,p,l,d$ are units along $\Delta$.

First, $x-\eta v$ is divisible by 25 globally. Modulo $(25,h^4)$ the equation reduces to $x^6+v^6=0$, using the displayed expansions. Since $v$ is a unit there and $\eta$ is lifted as a sixth root of $-1$, this forces $x-\eta v=0$ on the lifted fourth thickening modulo 25. Restriction is injective for the degree-six bundle on a length-twelve divisor, also over the truncated base by induction through the uniformizer filtration. Write $x-\eta v=25Y$.

At order five in the coefficient of $h^4$ the equation is
$$
 -3D b_0^2 B_2+\frac{\eta N^2 A^3 C}{7}=0\qquad\text{on }\Delta .
$$
At order 25 the constant and linear terms force $Y$ to vanish on $2\Delta$ in the special fiber, so $Y=mJ$ there as a global section on the curve. In the coefficient of $h^2$ one now gets
$$
 \eta^5 N^5 m\,\frac{\kappa}{2p}
 -3D b_0 B_2^2
 +\frac{(st)^2}{49d^2}\eta^2 N^4 C^2=0 .
$$
Indeed the last term uses the linear coefficient $\eta N^2 C/d$ of $H$. The mixed terms at order 25 have at least three powers of $h$, since varying one of $T,y,B$ drops their order by at most one for $T^3y$ and by at most two for the terms of order at least five. The pure sixth powers of $T,y$ contribute nothing at this order in $h$. Lower-order motions of the divisor are included by using $h$ before taking the coefficients.

Consequently for $C\ne0$ a necessary condition is
$$
 \left.p\left((st)^2-\frac{A^6}{3\epsilon g_1}d^2\right)\right|_{\Delta}
     \quad\text{proportional to}\quad
 \left.d^2 N\right|_\Delta .                                    \tag{2}
$$
For the two displayed examples the first remainder modulo $V$ is $(1,2,4)$, whereas the second has codes $(15,198,187)$ or $(15,598,587)$. Neither is proportional. This is the obstruction to continuing those two lifts.

## Combining the tests for all exceptional flags away from the marks

For eight of the twelve symmetric patterns $V$ is irreducible and misses both marks. For support $v,x$ write $T=\mu(kV+J)$ and $y=\xi(V+hJ)$ whenever $T$ is not parallel to $V$. The orthogonality of the rows with respect to $g^{-1}$ gives $h=-k^5 g_2/g_1$ and
$$
 \mu^6=\epsilon\left(k^6/g_1+1/g_2\right)^{-1},\qquad
 \xi^6=\epsilon g_1-\mu^6 k^6.
$$
Test the 25 choices of $k$, excluding isotropic rows, and the direction at infinity separately. The latter has $T$ parallel to $V$ and $y$ parallel to $J$. It also gives the marked test for the six flags supported on $x,y$, after exchanging $v,y$ in the cubic.

At each mark the normalized row $n=N/\rho$ for $\rho^2=-\mu^3/(\eta\xi)$ must satisfy $n^2=(kV+J)^3/(V+hJ)$. A zero denominator with nonzero numerator is impossible. The difference of the two values over each mark divided by the difference of the two $z$ values must be the same at both marks. This is the single linear relation among the four evaluations. The replay enumerates square roots over the field of 625 elements and finds exactly four consistent tuples per pattern, none with $k=0$ or the direction at infinity. Thus $C\ne0$ in every case still to test.

These values determine $n$ up to $d$ times a linear form. Equation (2) gives a nonsingular three-by-three system for its two coefficients and the proportionality scalar, as checked by taking remainders modulo $V$. A zero restriction of $N$ is disallowed. All remaining scalar choices for both signs are then tested in (1). None pass. The enumeration is over the algebraic closure for the rows under the field hypotheses on $Z,B$. All remaining roots and linear solutions are accounted for by the two finite fields just used.

## When the common divisor meets a mark

In each of the other four symmetric patterns the divisor $\Delta$ consists of three distinct points, with exactly one point $P_0$ at a mark. The replay verifies that the cover is unramified above all three values and $D,l$ are units there. For the 120 flags supported on $v,x$ the argument giving $x-\eta v=25Y$ still applies. It uses only regularity of $H$, since its square has coefficient divisible by 25. At the two unmarked points $Y$ again vanishes at least twice. Consequently
$$
 Y\in H^0(\mathcal L(-2\Delta+2P_0))\simeq H^0(\mathcal O(2P_0)).
$$
This space has dimension one by Riemann–Roch. Indeed $P_0$ is not a ramification point of the canonical double cover, so $2P_0$ is not canonical. Hence $Y=mJ$ also at the marked point.

If $C\ne0$, $T^3+vxy$ vanishes simply at $P_0$ since $N$ is a unit there and $y=C V+C'J$. Thus $H$ is a unit there. At order 25 the constant coefficient forces a nonzero $Y(P_0)$ from the square of $H$, a contradiction.

If $C=0$, the order-five equation gives $B_2=0$ on $\Delta$. At the two unmarked points $H$ vanishes at least twice, so the order-25 coefficient of $h^2$ forces $m=0$. At $P_0$, $y=C'J$ has order two with $C'\ne0$, so $H$ has order exactly one. The order-25 coefficient of $h^2$ is then nonzero from the square of $H$ alone. This proves the exclusion in this case. These two arguments use $v=N,x=\eta N$. When $x=N,y=\eta N$ the terms $R^2xy$ and $R v y^3$ affect the same jets and require a different calculation.

## Replay

~~~sh
d=research/cyclic-triple-residual
python "$d/cyclic_quartic_radical.py"
python "$d/cyclic_quartic_radical_lift.py"
~~~

The [second replay](cyclic_quartic_radical_lift.py) verifies the rank-23 subspace, projects the divided error using integer arithmetic modulo 25 and finite-field arithmetic, checks both conjugate points and runs the combined test. The deformation and valuation arguments are mathematical proofs subject to review. No Lean proof of the protected certificate follows from these computations.

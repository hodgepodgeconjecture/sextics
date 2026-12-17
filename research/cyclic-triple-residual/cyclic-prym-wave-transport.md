# Moving poles that give the full scalar in a spatial completion

**Construction for review.** There is an exact solution of the divergence equation for the [prescribed scalar $M$](cyclic-prym-wave.md#the-moving-term) over
$$
                   \mathbb Q(a)((z-8))(x,u).                         \tag{1}
$$
In particular the two plane variables $x,u$ remain **rational**, with one common denominator of degree at most 372 in them. Its factors come from 31 moving complete intersections of type $(2,6)$. The solution works for every one of the [26 compact targets](cyclic-prym-wave-targets.md) as well. One can take convergent germs at $(z,a)=(8,1)$. On a small bidisc the residue two-forms are closed and holomorphic on the families of **complete** curves.

The missing step is serious. The completed variable $z$ is a **spatial variable**. Nothing here makes these germs algebraic in $z,a$. This does not give a protected certificate or prove membership over the algebraic field of (8). What the calculation adds to termwise integration in $z$ is a single family of moving denominators over the entire plane and an explicit first-order system for their coefficients. A finite algebraic solution of the system would suffice, by trace. There is no restriction on its degree over the base. The [replay](cyclic_prym_wave_transport.py) checks the two tangent matrices, the transport determinant and 62 direct divergence identities. Prepared with OpenAI Codex assistance.

## Where to place the poles

Use $x,u,z,a,q,I,J,W,\theta$ from the [elliptic moment calculation](cyclic-prym-wave-moment.md#the-field-and-the-moment). In this note set
$$
 \gamma=27z^2,\qquad P=4I^3-J^2,\qquad Q=\theta^6/\gamma,
             \qquad W^6=QP .
$$
Thus $P$ is $\gamma$ times the discriminant of $q$. Here
$$
 \begin{aligned}
 w&=z^2-4,\quad k=5/7,\quad D=w-4ak^2,\quad \theta^6=a^4(1+4a)^5 D^3,\\
 m&=kx+ak^2w/D,\quad b=k+2ak^2(w+2k)x/D,\quad
 c=k^2(1+a(w+4k))x^2/D,\\
 I&=m^2+3zbu,\qquad J=2m^3+9zmbu+\gamma(u^6+x^6+1+cu^2).
 \end{aligned}
$$

Here is motivation that applies to the **global** [moment test](cyclic-prym-wave-moment.md#the-other-directions-and-a-construction-constraint). Nonzero output requires contributions at infinity from at least three different slopes $\rho$ with $\rho^6=-1$. Put
$$
       s=1/x,\quad v=su,\quad i=s^2 I,\quad j=s^6J,\quad Y_*=s^2W/\theta.
$$
On each branch write $\tau=\eta_e\wedge\sigma$ with $\sigma$ holomorphic on a proper model. This three-form is regular after adjoining the scales and resolving the elliptic map. For the trace with factor $v^l$, $l=0,1,2$, take the constant coefficient against $ds\wedge dz\wedge da$. Only branches with $v\to\rho$ and
$$
                  3/2\le\operatorname{ord}_s j\le4                  \tag{2}
$$
can contribute.

Indeed take a local parameter $t$ with $s=t^e$ over an algebraic closure of the residue field. Only the coefficient in degree $e-1$ against $dt$ enters. The elliptic coordinates are $U=s^2 i/(Z^2 Y_*^2)$, $V=j/(zY_*^3)$ with $Z^3=z$ and $\gamma Y_*^6=4s^6 i^3-j^2$. At a pole of $v$, $U$ has order at least $2-3\operatorname{ord}_s v$ and $V$ is a unit. Even $v^2dU/V$ then has order greater than $e-1$ in $t$. At any finite limiting value other than the six slopes, $U$ has order at least two in $s$. At a slope, $i$ is a unit generically. If the order $h$ of $j$ is less than $3/2$, $U$ has order $2-2h/3>1$. For $h>4$, $V$ has order $h-3>1$ and one can use $dV/(6U^2)$. These tests prove (2). Since $j=\gamma(v^6+1)+O(s^2)$ for bounded $v$, on the remaining branches $v-\rho$ has order greater than one. Thus $v^l$ can be replaced by $\rho^l$ in the constant coefficient. The [three traces](cyclic-prym-wave-moment.md#the-other-directions-and-a-construction-constraint), including parity, give zero for $l=0,1$ and a nonzero value for $l=2$ since $s^2dx=-ds$. This requires at least three slopes.

## All six slopes at once

Choose a function $d=d(z,a)$, $d(4-d^2)\ne0$. Write
$$
 \begin{aligned}
 E&=r^2-I,\qquad G=J-dr^3,\qquad F=J^2-d^2I^3,\\
 C_d&:\quad E=G=0,\qquad
             W=\ell r,\quad \ell^6=Q(4-d^2).                          \tag{3}
 \end{aligned}
$$
Away from $I=0$ the projection to $F=0$ has inverse $r=J/(dI)$. At each slope there are two points at infinity with $r/x$ tending to opposite nonzero values, and $j$ has order three. This choice also makes the elliptic point in the moment test depend only on the base, since $U=\theta^2/(Z^2\ell^2)$ and $V=d\theta^3/(z\ell^3)$.

All plane and space degrees below give $x,u,r$ weight one. Homogenize (3) to degrees two and six in projective three-space. In the open used here $C_d$ is smooth of genus 25. To see generic smoothness, the quadric is smooth since $m$ and the homogenization of $b$ as a linear form in $x,1$ are independent. At infinity the six slopes are simple and the quadratic part of $I$ is nonzero at each. The finite base points of the pencil on the quadric have $r=I=J=0$ and are smooth points of all members by transversality of $I,J$. Indeed the resultant in $u$ has degree twelve and is squarefree at $z=8,a=1$ modulo $1009$, with leading coefficient $803$. The degree also rules out a common direction at infinity, or one can use the two leading forms directly. The coefficient of $u$ in $I$ cannot vanish at a common zero because of the same independence. Apply Bertini away from the base points in characteristic zero. Connectedness and the genus follow from the complete intersection and $K_{C_d}=\mathcal O_{C_d}(4)$. We may choose general rational initial values of $d$ in any of the residue classes used below. All computations with $F$ need only separability in $u$ and coprimality with $P$, checked also by the replay.

## One pole factor

Write $L_n$ for normal polynomials of degree at most $n$ with $r$ exponent at most one and $u$ exponent at most five. Reduce by $E$ first and remove powers $u^6$ using $G$ and repeating the reduction by $E$. These are normal forms by the relatively prime leading monomials $r^2,u^6$ in graded lexicographic order $r,u,x$ (reduce $G$ by $E$ first). We have
$$
                   \dim (L_4,L_6,L_7,L_{11})=(25,48,60,108).
$$
Use a vector $v=(v_r,v_u,v_x,v_z,v_a)$ on the five variables with first three entries in $L_6$ and last two in $L_4$. Require
$$
             vE=\alpha E+\beta G,\qquad vG=\chi E+\epsilon G.           \tag{4}
$$
Use the division above so $\beta,\epsilon$ are reduced in $r$, of degrees at most one and five. The derivatives of $G$ include $d_z,d_a$. For a polynomial reduced in $r$ use subscripts 0 and 1 for its constant and linear coefficients in $r$. Put $t=v(d)=v_zd_z+v_a d_a$. Define
$$
 \begin{aligned}
 A&=-\beta_0-\frac{2t_1}{3(4-d^2)},\\
 B&=\epsilon_0-3(v_r)_1+\frac{d t_0}{4-d^2},\\
 H&=\operatorname{red}\left(
       \operatorname{div}_5 v-\alpha-\epsilon
               -\frac16 v\log\big(Q(4-d^2)\big)\right).               \tag{5}
 \end{aligned}
$$
Here $v\log f=v(f)/f$. In particular $A,B$ have degrees at most three and five in $x,u$. For any normal polynomial $f$ put $[f]=Jf_0+dI^2 f_1$. Define the **four-variable** vector and operator
$$
       U=\frac{([v_u],[v_x],[v_z],[v_a])}{F},\qquad
       \mathcal T(U)=U(P)-6P\operatorname{div}_4 U+P U\log Q
$$
in order $u,x,z,a$. Thus $\operatorname{div}_4(U/W)=-\mathcal T(U)/(6PW)$. The identity is
$$
       \boxed{\quad \mathcal T(U)=12I^2A-2JB-6P\,\frac{[H]}F .\quad}   \tag{6}
$$
We first show $H\in L_4$ and explain its geometric meaning.

### Regularity on the complete curves

Let $L=2rJ_u-3dr^2 I_u$. On the family (3) consider
$$
 \Omega=\frac{dx\wedge dz\wedge da}{L},\qquad
                   \sigma=\frac{\iota_v\Omega}{\ell}.
$$
These expressions are on the curve family after adjoining $\ell$. The three-form $\Omega$ is a complete intersection residue, up to choice of orientation. By (4) its divergence for $v$ is $\operatorname{div}_5v-\alpha-\epsilon$. This follows by taking the Lie derivative of the ambient volume and subtracting the trace on the two normal coordinates. Consequently
$$
                         d\sigma=H\Omega/\ell .                         \tag{7}
$$
The two-form is regular on the proper family over a sufficiently small base open with good reduction and $\ell$ a unit. This assertion concerns the curve direction, without a condition at the boundary of the base. At finite points it follows from the residue description. At infinity $1/x$ is a parameter and $\Omega$ has a zero of order four there, since $L$ has pole order six. The components of $v$ in $1/x,z,a$ have pole orders at most four. This proves regularity and hence $H$ has pole orders at most four. Its normal polynomial has degree at most five by division. If the degree-five part vanishes on all twelve directions at infinity it is zero. Indeed, at $x=1$ in that part, the two signs of $r$ separate polynomials of degrees at most five and four in $u$, each vanishing at six different values. This proves $H\in L_4$. The argument works for variable jets by taking an arbitrary local family with those jets satisfying (4).

### Proof of (6)

Write $V=FU$. On $F=0$ away from $I=0$, $V$ is $Jv$ in the four coordinates. In particular $F$ divides $VF$ by (4) and squarefreeness. Therefore $F\mathcal T(U)$ is polynomial. Modulo $P$ it equals $VP$. To compute this, the two equations (4) give
$$
 \begin{aligned}
 VI &=2I\big(J(v_r)_1+d I(v_r)_0\big)-\beta_0 F,\\
 VJ &= I^2(Jt_1+d I t_0)+3dI[v_r]+\epsilon_0 F .
 \end{aligned}
$$
Indeed apply the bracket after reduction by $E$ alone, using $[fG]=f_0 F$ in that calculation. Substituting $J^2=4I^3$ now gives $VP\equiv F(12I^2A-2JB)\pmod P$.

Modulo $F$ compute
$$
 F\mathcal T(U)=-6P\left(\operatorname{div}_4 V-
                  \frac{VF}{F}-V\log W\right).
$$
The displayed equality uses $V\log W=V\log(QP)/6$. The parentheses restrict to the divergence of $Jv$ against $dx\wedge dz\wedge da/(F_u W)$ by the same residue rule. On (3) we have $F_u=JL/r$ and the volume is $\Omega/(J\ell)$. Its divergence for $Jv$ is $JH=[H]$ there. Thus after multiplying (6) by $F$ the difference is divisible by $P$ and $F$. Its degree in $x,u$ is at most 23, since $V_u,V_x$ have degree at most twelve and $V_z,V_a$ at most ten. Coprimality and $\deg(PF)=24$ prove the identity.

## Transport of the 31 coefficients

First prescribe $f=v_z\in L_4$. To solve (4) impose the single normalization $[ru^5]v_x=0$. The $168$ unknowns are the remaining coefficients of $v_r,v_u,v_x,v_a$ in that order. The rows are the coefficients of the normal forms of $vE,vG$ in $L_7,L_{11}$. The matrix depends on $z,a,d,d_a$. The right side is linear in $f$ and affine in $d_z$. Thus, wherever the matrix is invertible, $A,B$ are also affine in $d_z$.

Use the monomial order of increasing total degree and within each degree increasing $r$ exponent then increasing $u$ exponent. Use the same order without $r$ for the ten coefficients of $A$ followed by the 21 of $B$. Here are the exact tests at $z=8,a=1,d_a=0$ modulo $1009$.

| $d$ | determinant of (4) after normalization | choices of $f$ |
|---:|---:|---|
| 3 | 22 | all 25 monomials of $L_4$ |
| 4 | 310 | $1,x,u,r,x^2,ux$ |

Form the 31 rows of coefficient differences of $(A,B)$ between $d_z=1$ and $d_z=0$. Their determinant is **967**. In particular it is possible to prescribe *all* of the output
$$
                      \sum_{j=1}^{31}(A_j,B_j)=(A_*,B_*)             \tag{8}
$$
by solving for the 31 derivatives $d_{j,z}$. Each row uses its own level $d_j$ and initial polynomial $f_j$. Take distinct positive integer lifts of the displayed values of $d$ avoiding the finitely many bad members at the center. We may also take the $d_j^2$ distinct. Invertibility persists since the tests have nonzero reductions. Each denominator then supplies twelve distinct moving positions, disjoint across levels on the generic curve in $u$.

### Evolution and closure

Use rational functions of $z,a$ regular at the center for the coefficients of the desired pair. Set $h_j=d_{j,a}$ and let $D_j$ be the solution for $d_{j,z}$ in (8). This determines $v_a$ and all other components rationally from the state $(d_i,h_i,f_i)_i$ and $z,a$. In $H_j$ the only derivatives of vector coefficients in base directions are $\partial_z f_j+\partial_a v_{j,a}$. Indeed $\alpha,\epsilon$ in (4) use no derivatives of those coefficients. Denote the remaining terms of $H_j$ by $C_j\in L_4$. Impose
$$
 \begin{aligned}
 \partial_z d_j &= D_j,\qquad \partial_z h_j=\partial_a D_j,\\
 \partial_z f_j &=-\partial_a v_{j,a}-C_j .                           \tag{9}
 \end{aligned}
$$
The right sides are rational in $z,a$, the state and its first $a$ derivatives. All are regular at the chosen initial values along $z=8$ near $a=1$, with $d_j,f_j$ constant in $a$ and $h_j=0$. This proves formal existence recursively over $\mathbb Q(a)$ since at each order we divide by the next positive integer. Also $h_j=\partial_a d_j$ by the first line. The analytic Cauchy–Kowalevski theorem gives convergence near the center. Thus $H_j=0$ and by (6)
$$
               \mathcal T\left(\sum_j U_j\right)=12I^2A_*-2JB_* .     \tag{10}
$$
In particular (7) gives closed two-forms on the complete curves over the bidisc. The vector field has denominator dividing $\prod_j F_j$ in (1). There is no Taylor truncation in the identity.

## The fixed targets and equation (8) of the wave test

For any of the [26 velocities](cyclic-prym-wave-targets.md#the-26-right-sides) take $A_*=\dot I,\ B_*=\dot J$ for the variation of $q$. Indeed $\dot q$ has weight at most five with weights $1,1,2$ on $x,u,R$ and no cubic term in $R$. Thus $\dot I,\dot J$ have the required degrees and the right side of (10) is $\dot P$. For instance $\dot q=Ru^3$ gives $(3zu^3,9zmu^3)$.

Here is a direct formula for the prescribed scalar itself. Set
$$
 \begin{aligned}
 V_0&=-3z\partial_z-6(a+49/25)\partial_a,\qquad
 B(a)=\frac{400a^2+1739a+196}{a(1+4a)},\\
 A_*&=V_0 I+4I,\qquad B_*=V_0 J+6J .
 \end{aligned}
$$
The degree-six part of $B_*$ cancels. The right side of (10) is $V_0 P+12P$. Since $\operatorname{div} V_0=-9$, $V_0 D=-6D$, the [scalar calculation](cyclic-prym-wave-targets.md#locating-the-prescribed-scalar) gives
$$
       \mathcal T(V_0)-(V_0 P+12P)=-6B(a)P/25 .
$$
Hence
$$
                \operatorname{div}_4\left(
                 \frac{25(V_0-\sum_j U_j)}W\right)=\frac{B(a)}W .      \tag{11}
$$
After the [shape change](cyclic-prym-wave.md#normalization) this is the required density $M$ with the relative form, up to volume orientation. It gives the full field identity prior to passage to the seven third-order adjoints. The moving terms can also be read off directly. In the three base directions $x,z,a$ the numerators $[v_i]$ have $u$ degree less than twelve by normal form. Thus their partial fractions against $F$ have only simple finite poles, with residue two-forms from (7) on the marked sheets. Along a pole the normal velocity is the one prescribed by tangency. The remaining base vector $V_0$ acts on the regular relative line. The [relative reduction](cyclic-prym-wave.md#the-moving-term) applies with the derivations extended to the completion.

## What remains

The input to (9) can vary. One can use additional levels, fix some of their velocities and use any nonsingular 31 rows. There is also no need for (8) to be imposed on the literal pair if one compensates the difference by an ordinary divergence. The strongest immediate objective is an **algebraic** moving solution of (4)–(5), (8) with $H_j=0$, or an algebraic sum of the four-vector contributions. The trace can be taken on that sum. Individual levels need not be rational. A useful intermediate test is to look at the dependence on the level parameter of the linear maps in (4)–(6) and combine closed residues using algebraic correspondences or traces in that parameter.

Specialization as in the [off-paired proof](https://github.com/hodge-computer/sextics/pull/325) by `fqlx` works with a primitive rational in the spatial variables over a coefficient extension. In (11) it would be invalid to specialize the spatial $z$ as if it were such a coefficient. Nor does the [global moment theorem](cyclic-prym-wave-moment.md) apply to holomorphic germs without control at the boundary. This is the open algebraization problem.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_transport.py
~~~

Use Python 3.10 or later with SymPy and python-flint. The test differentiates the original coefficients before specializing. For each tangent calculation it takes $\partial_a v_a=0$ at the test point and solves for $\partial_z v_z$ by (5). This is a pointwise test of (6), independent of the subsequent choice of these two derivatives in (9). It checks the ordinary quotient rule in four variables after clearing $F^2$, then checks both sample target solves. The determinants in the table and 967 are modulo $1009$. The argument for all orders is mathematical.

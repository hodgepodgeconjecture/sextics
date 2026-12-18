# Algebraic motions with one divergence left

**Construction for review on the original wave equation.** We give an algebraic choice of the moving points and their velocities, and of a correction by the **full adjoints**, for the actual coefficient $M$. It matches the source in proper relative cohomology after elliptic projection. The moving residues and the residue at infinity are closed. At zero just **one divergence** remains, given by a single $C$ derivative. We give the free inputs and the equation for changing them below.

There are two checks on what this achieves.

* Removing the third-order adjoints from this prescription fails on the actual source, even if the second-order wave operator and arbitrary numbers of the indicated moving poles are allowed. A double residue gives the nonzero multiple $143$.
* There are algebraic solutions of **all** the equations here for a family of nonzero sources, by a differential operator identity. Those sources are already in the proper adjoint image. For $M$ we have no solution of the remaining divergence. The [protected problem](../../data/cyclic-triple-residual/instance.rec) stays open.

Prepared with OpenAI Codex assistance. See the [polynomial checks](cyclic_prym_wave_balance.py) and [cyclicity replay](cyclic_prym_wave_cyclic.py).

## Setting

Use $A,B,C$ for $\alpha,\beta,\gamma$ of the [wave equation](cyclic-prym-wave.md#normalization), with field $K$, volume $\Omega$, $Y^6=p(v)$, $\phi=dv/Y$ and $H=I(2IJ'-3I'J)$ as there. Write $\mathcal I$ for the combined image of the wave operator and the seven third-order adjoints. Recall the test (8) for the coefficient $M$ from (2) of that note. For a finite pole at $t$ write $R_t=Y_t b_t$, so the residue is $\sigma_t=\iota_{R_t/Y_t}\Omega$. Its closedness means
$$
         6\operatorname{div} R_t=R_t\log p(t)
$$
where $R_t\log p(t)$ means $R_t(p(t))/p(t)$ and includes velocity. The polynomial numerator $r_t$ is given by [logarithmic interpolation](cyclic-prym-wave-interpolation.md#the-test). Use the same formula also for $t=0$, and $6r_\infty=vR_\infty p$ with $Y_\infty^6=-27$ and $\operatorname{div} R_\infty=0$ for infinity. The numerator calculation makes sense before imposing closedness. Passing to (8) requires closedness.

Use
$$
\begin{gathered}
 X=-\tfrac{2A}3\partial_B-\tfrac B3\partial_C,\qquad
 E=3B\partial_B+4C\partial_C,\qquad U=2A\partial_A+E,\qquad
 T=\tfrac{12C}{B}\partial_A,\\
 S=4A^3+27,\qquad D=8AC-3B^2,\qquad w=-\tfrac{8AC}{3B^2}.
\end{gathered}
$$

## Two stationary marks and free moving marks

Allow any number of the [two-point directions](cyclic-prym-wave-poles.md#a-system-for-two-points) with $tp(t)\ne0$,
$$
 \begin{aligned}
 X_t&=X+t\partial_A,\qquad Z_t=6\partial_C-2AtX+t^2E,\\
 R_t&=\mu_t X_t+\lambda_t Z_t,\qquad R_t(t)=\lambda_t t^3,\qquad
                  \operatorname{div}R_t=2\lambda_t t^2 .
 \end{aligned}                                                        \tag{1}
$$
They give closed residues since $R_t\log p(t)=12\lambda_t t^2$. Do **not** impose cancellation of the $\lambda_t$. Define
$$
             P=\sum\mu_t,\quad Q=\sum\lambda_t,\quad
             L=\sum t\lambda_t,\quad N=w L.
$$
For a free scalar $c$ use
$$
 \begin{aligned}
 V&=-\frac{S D}{12ABC}\partial_A-\frac{5AD}{6C}\partial_B
                              -\frac{BD}{3C}\partial_C,\\
 R_0&=NV-PX+6(c-Q)\partial_C,\qquad R_\infty=NT-cU,\\
 u(v)&=-\frac{AD N}{12BC}+\sum t^2\lambda_t-Nv+c v^2 .
 \end{aligned}                                                        \tag{2}
$$
Then
$$
       6\left(r_0+r_\infty+\sum r_t\right)
              =6Np-6u'p+up'-\frac{DN}{162BC}H.                        \tag{3}
$$
The terms in $u$ are relatively exact after multiplication by $\phi/p$ and the last term lies on the elliptic line. The identity follows by substitution for one point using $6(v-t)r_t=12\lambda_t t^2p-R_t p-\lambda_t t^3p'$, then by addition and linearity in $c$.

Conversely (2) gives **all** stationary completions of (1) matching a multiple of $\phi$ modulo exacts and the elliptic line, with that multiple forced to be $N$. Subtract (3). For the stationary points take the three coordinate velocities at each, together with the three exact rows $6(v^j)'p-v^jp'$, $j=0,1,2$, and $H$. The ten columns have rank nine and adjoining $p$ gives rank ten at $(1,2,3)$ over the rationals. These are lower bounds at the generic point. The $c$ variation in (2)–(3) already supplies one relation and the three exact rows account for all possible exacts by the [numerator proof](cyclic-prym-wave-interpolation.md#including-all-proper-derivatives). This proves the assertion.

## Prescribing the moments by algebraic points

Take **arbitrary** $G,F\in K$ and put
$$
      g=(U+7)G,\qquad j=(U+6)F,\qquad f=w(XG+\partial_A F).
$$
We can prescribe the sums in (2) by
$$
 \begin{array}{ll}
 P=2A Xg-(E+6)j, & Q=\partial_A g,\\
 L=Xg+\partial_A j,& N=(U+8)f .
 \end{array}                                                          \tag{4}
$$
Indeed $[U,X]=-X$, $[U,\partial_A]=-2\partial_A$ and $Uw=0$. At every point in the following groups use
$$
  \lambda_t=\epsilon\,X_t(t)/t^9,\qquad
  \mu_t=\epsilon\,(t^3-Z_t(t))/t^9 .
$$

* For $g$ take $t^7=-2/(7g)$, using **one** root $t$ and the point $-t$, with $\epsilon=1,-1$ respectively.
* For $j$ use all six $t^6=-1/j$ with $\epsilon=1$.

A zero input can be omitted. If necessary split an input into two summands adding to it, for instance by adding and subtracting a general constant multiple of $B$. This avoids stationary and branch positions since only finitely many constants can give a zero, a constant position or a root of the fixed $p$ in either group. Use linearity in $g,j$ after taking the sums.

These are solutions of (1) by the [first integrals](cyclic-prym-wave-poles.md#a-system-for-two-points). The residue forms here are exact. In the two first integrals $I(t)/t^4,J(t)/t^6$ of that calculation the two-form is a constant times the coordinate area divided by the sixth root of the discriminant. It is exact by Euler contraction. Summing powers of the roots gives (4). In particular the first group realizes $Xg$ and the second realizes $\partial_A j$ in the same position of the formula.

Take
$$
                           c=T f+c_0,\qquad (U+9)c_0=0 .               \tag{5}
$$
Then $\operatorname{div} R_\infty=0$ since $[U,T]=-T$ and $\operatorname{div}U=9$. For $c_0=0$ even $\iota_{R_\infty}\Omega=-d\iota_T\iota_U(f\Omega)$.

There is just **one closure left**. Since $p(0)=-S$ it reads
$$
         \boxed{\displaystyle
         \mathcal D_G G+\mathcal D_F F+6\partial_C c_0
             :=\operatorname{div}R_0-\frac{2A^2}{S}R_0^A=0 .}          \tag{6}
$$
The superscript denotes the $\partial_A$ component. The operators on $G,F$ are linear of order three. A solution of (6) with $N-M\in\mathcal I$ gives (8) by (3). Additional closed moving residues can be used as well, first subtracting their scalar contributions from $M$.

## Fitting the actual source by the full adjoints

The constraint $N-M\in\mathcal I$ alone can always be solved algebraically in (4). In fact with composition in the indicated order put
$$
                     \mathcal N=(U+8)\,w X\partial_C^2 .
$$
There is an explicitly computable linear differential operator $\mathcal P$ of order at most two such that
$$
                   m-\mathcal N\mathcal P^* m\in\mathcal I
                        \qquad\text{for every }m\in K.                 \tag{7}
$$

Here is the inverse matrix prescription. In the proper rank-nine kernel of elliptic trace take
$$
       \Phi=\mathcal N^*[\phi]=\partial_C^2 X\big(w(U+1)[\phi]\big).
$$
The nine derivatives of $\Phi$ in orders zero through two, omitting $BB$, form a basis. Express $[\phi]=\mathcal P\Phi$ in this basis. Then $1-\mathcal P\mathcal N^*$ annihilates $[\phi]$. Taking adjoints gives (7) by the [connection quotient](cyclic-prym-wave.md#operators-from-the-curve). If individual inputs to the seven adjoints and the wave operator are desired, reduce the annihilator by their monic leading derivatives, starting with the highest order and replacing $BB$ by $AC$. No remainder survives by independence of the original nine derivatives.

For the basis calculation use denominator $p^6$ against $\phi$. First take the 63 exact rows $6(v^i)'p-31v^i p'$, $0\le i\le62$. Take the nine derivatives in increasing order of length then lexicographic order. For a derivative with word $s$ and $b$ occurrences of $B$, multiply the numerator for $\partial^s\Phi$ over this denominator by $9\cdot6^{4+|s|} B^{3+b}$. Finish with $Hp^5$. At $(A,B,C)=(1,2,3)$ this determinant of size 73, using increasing powers of $v$, reduces to $982,533$ modulo $1009,1013$. The exact rows are exhaustive by the same pole count as for [wave reduction (4)](cyclic-prym-wave.md#the-ten-relative-classes). The proper character dimension is ten and the elliptic direction is independent of the generated trace kernel. This proves the basis assertion.

For the actual prescription choose $m=M$, set $F=c_0=0$ and take $G=\partial_C^2 b$ with $b=\mathcal P^*m$. The moving points and their velocities are now algebraic. In particular $N\ne0$ by the [nonvanishing of the protected scalar modulo the adjoints](cyclic-prym-wave-targets.md). For more flexibility choose $G_1,F$ freely, replace $m$ by
$$
                    M-(U+8)w(XG_1+\partial_A F)+m_0
                      \quad(m_0\in\mathcal I)
$$
and use $G=G_1+\partial_C^2\mathcal P^*m$. This parametrizes all solutions of the source constraint in (4), since one can also make the replacement input zero when that constraint already holds.

### A single derivative measuring the defect

For the initial prescription with $G=\partial_C^2 b$ put
$$
 L_* = X(U-1)b,\qquad
 a=\frac{2SD}{9B^3},\qquad b_1=\frac{20A^2D}{9B^2}+\frac{4A^2}3 .
$$
Then $L=\partial_C^2 L_*$ by (4). Both $a,b_1$ are affine in $C$, and
$$
 \begin{aligned}
 R_0^A&=a L=\partial_C s_A,& s_A&=a\,\partial_C L_*-(\partial_C a)L_*,\\
 R_0^B&=b_1 L=\partial_C s_B,& s_B&=b_1\,\partial_C L_*-(\partial_C b_1)L_* .
 \end{aligned}
$$
Consequently the entire left side of (6) is
$$
       \partial_C\left(R_0^C+
             \left(\partial_A-\frac{2A^2}{S}\right)s_A+\partial_B s_B\right).       \tag{8}
$$
This identifies the correction to the $C$ velocity that would close the residue. Changing only that velocity also changes (3), by a multiple of $p_C/v$. A useful correction must preserve the matching condition as well.

## A family where the last equation closes algebraically

There are rational differential operators $P_1,P_2$ of order at most ten such that with
$$
                  G=P_1 b,\quad F=P_2 b,\quad c_0=0
$$
equation (6) holds for **every** algebraic $b$. Moreover the scalar operator giving $N$ from $b$ is nonzero. This supplies full algebraic motions for nonzero inputs. Here is a construction without expanding denominators.

Take any nontrivial left relation of order at most ten on the adjoints,
$$
                L_1\mathcal D_G^*+L_2\mathcal D_F^*=0.
$$
Indeed over $\mathbb Q(A,B,C)$ this is homogeneous linear algebra with $2\binom{13}{3}=572$ unknowns and at most $\binom{16}{3}=560$ equations. Expand both products with coefficients on the left and the commuting derivatives on the right. Put $P_i=L_i^*$.

For the nonvanishing use cotangent variables $\alpha,\beta,\gamma$, with $x,e,u$ the symbols of $X,E,U$. If $d_G,d_F$ denote the order-three symbols of the two closure operators then
$$
             d_G\alpha-d_F x=-u(6\alpha^2\gamma+u x^2)\ne0 .
$$
In fact the terms from $NV$ and $6Tf\,\partial_C$ in (2) factor through $f$ and cancel. The rest gives $-(2Ax^2+6\alpha\gamma)u$ in $d_G$ and $xeu$ in $d_F$. Taking symbols of $P_i$ at their common maximum order, they cannot annihilate both rows $(d_G,d_F)$ and $(x,\alpha)$. The second row, multiplied by $uw$, gives the leading scalar of $N$. A nonzero operator acts nontrivially on some polynomial by testing polynomial jets at a regular point.

There is a limitation to this particular free-input construction. The residue at zero is exact too. Indeed the three components $B_i$ of $R_0/Y_0$ as operators on $b$ satisfy $\sum\partial_i B_i=0$. Thus $\sum B_i^*\partial_i=0$. In normal order with the derivatives on the right, this is an ordinary polynomial syzygy of the three derivative variables. It is generated by skew pairs by the Koszul resolution. Taking adjoints back expresses $B_i=\sum_j\partial_j B_{ij}$ with $B_{ij}=-B_{ji}$, proving exactness of the residue. Exact residues give proper connection derivatives by the [wedge formula](cyclic-prym-wave-wedge.md#replacing-connection-derivatives-by-moving-terms). Hence the free-input sources just constructed lie in $\mathcal I$. This explains the need for a further mechanism producing a non-exact residue.

## A test that forces use of the third-order corrections

Suppose the source were matched by (1) and the stationary points with only a wave correction, so $M=N+\mathcal W b$ for $\mathcal W=\partial_A\partial_C-\partial_B^2$ and some algebraic $b$. Here one may use arbitrary solutions of (1) and arbitrary $c$ in (2). Since $U(AB^2/C^2)=0$ and $T(AB^2/C^2)=12B/C$, the closedness at infinity makes $(B/C)N\Omega$ exact by taking the divergence of $(AB^2/C^2)R_\infty$. The wave operator is self-adjoint and kills $B/C$, so $(B/C)M\Omega$ would be exact.

Use the original $x,z,a$ of the [wave normalization](cyclic-prym-wave.md#normalization), with $k=5/7$, $w_0=z^2-4$, $D_0=w_0-4ak^2$, $\theta^6=a^4(1+4a)^5D_0^3$ and $L(a)=(400a^2+1739a+196)/(a(1+4a))$. Then this three-form is
$$
     \frac{(kD_0+2ak^2(w_0+2k)x)L(a)}
          {k^2(1+a(w_0+4k))x^2 z^{2/3}\theta}\,dx\wedge dz\wedge da .
$$
The $x=0$ residue has multiplier $2a(w_0+2k)/(1+a(w_0+4k))$ against $L(a)\,dz\wedge da/(z^{2/3}\theta)$. Take the next residue along $a=-1/r$, $r=w_0+4k$. There $D_0=(w_0+2k)^2/r$, so up to a nonzero constant the result is
$$
          L(-1/r)\omega,\qquad \omega=\frac{dz}{z^{2/3}(z^2-d)^{5/6}},
             \qquad d=36/7 .
$$
These operations can be made in the displayed radical fields by normalized trace of an alleged primitive first. Residues of exact forms are exact by Laurent expansion. But
$$
 \begin{aligned}
 L(-1/r)&=1179-196z^2+3420/(z^2-d),\\
 L(-1/r)\omega&=143\,\omega-
       d_z\!\left(\frac{294 z(z^2-d)+399z}{z^{2/3}(z^2-d)^{5/6}}\right).
 \end{aligned}
$$
Here $\omega$ is nonzero and regular on the smooth complete curve of the radicals, by the orders at zero, the two square roots of $d$, and infinity. It cannot be exact. This proves the obstruction for the stated direct matching scheme. It places no restriction on the use of (7) or on general moving terms outside (1).

# Seven coefficients and the two critical values of a cubic

**Construction and test for review.** In the [smaller wave system](cyclic-prym-wave-seven.md) one can match moving terms to the protected targets using just the sixteen coefficients of a weighted sextic. A determinant for the change of basis is $248832\,b^2(b^2-c)$. In particular the projection off the two extra elliptic directions needs no choices of roots. For a specific moving construction, the six points associated to the critical values of $w^3+w$, together with one other point, [generate every adjoint correction](cyclic-prym-wave-wedge.md). We also find a constraint on using these same six positions for a **holomorphic** residue on the cover with the actual twist.

The [coefficient replay](cyclic_prym_wave_coefficients.py) and [branch replay](cyclic_prym_wave_branch.py) check the identities and finite ranks. The protected certificate remains open. Prepared with OpenAI Codex assistance.

## A polynomial quotient

Keep $a,b,c,v,R,Y,\phi$ of [the second pencil](cyclic-prym-wave-seven.md#the-smaller-system). Write
$$
 Q=lR^3+mR^2+d_1R+o=-aR^3+(1+R)^2+2bvR(1+R)+cv^2R^2-v^6,
 \qquad p=\operatorname{disc}_R Q .
$$
For a polynomial $H$ of weight at most six, with $R,v$ of weights two and one, use the class
$$
        T_1(H)=\left[-\frac{\partial_H p}{6p}\phi\right],
 \qquad \partial_H p=[\epsilon]\operatorname{disc}_R(Q+\epsilon H).
$$
Thus changing a coefficient always means a variation of the binary cubic, with $v$ fixed. These classes are proper by the pole count of the wave calculation. Project to the seven-dimensional kernel $T$ of the three elliptic traces. The following nine polynomials give zero after projection, with $E=R\partial_R+(v/2)\partial_v$,
$$
 \begin{gathered}
      Q_R,\ v Q_R,\ v^2 Q_R,\ 2R Q_R-3Q,\ Q_v,\ 2v Q_v-3Q,\
                                      2v(EQ-3Q),\\
      P_j=(R+3)R^{2-j}v^{2j},\qquad j=0,2 .
 \end{gathered}                                                        \tag{1}
$$
Append the seven polynomials
$$
       Q,\quad -R^3,\quad 2vR(1+R),\quad R^2v^2,\quad
                  vR^2,\quad v^3R,\quad v^4 R.                         \tag{2}
$$
These form a basis modulo (1). In the sixteen monomials $R^i v^j$ ordered by increasing $i$, then increasing $j$, the determinant for the full list is the one above. The first four of (2) represent $-2[\phi]/3$ and the three first derivatives. In particular all four targets of the second pencil use **just the second column** of (2).

Here are the details of the projection. The first seven rows of (1) are zero already in proper cohomology. Translation of $R$ preserves $p$, scaling gives $T_1(RQ_R)=-[\phi]$ and $T_1(Q)=-2[\phi]/3$. A $v$ derivative is exact after multiplication by its differential, using the product rule. For the last of these rows one gets $d_v(v^2/Y)$ before taking the class.

For the last two rows consider a second derivative $T_2(H_1 H_2)$ of $\phi$ in the coefficient directions $H_1,H_2$. Dependence on just the product follows from the [binary cubic identities](cyclic-prym-wave-system.md#slots-and-rules), also checked in the replay. The rules are
$$
 T_2(S Q)=-\tfrac53 T_1(S),\qquad
 T_2(S Q_R)=-T_1(S_R),\qquad T_2(S Q_v)=-T_1(S_v)
                                                                \tag{3}
$$
in relative cohomology, for weights of $S$ at most six, eight and seven respectively. The first follows by homogeneity. The second is the binary cubic derivative identity, checked for $S=R^i$, $0\le i\le4$. The third follows by differentiating the first variation as a function of $v$ and discarding its total derivative. These formulas give the entire connection on (2), since the order-two numerators of weight at most twelve have dimension 49 and the products on the left span them by the rank check. One adds $T_1$ of the coefficient derivative of the chosen representative. The projection is horizontal.

Set $\kappa=c-b^2$ and differentiate in $b$ keeping $a,\kappa$ fixed. The sections $T_1(P_j)$ are horizontal along this line. Indeed for $S=R^{3-j}v^{2j+1}$ one has
$$
           P_j(Q_b+2b Q_c)=-2 S(EQ-3Q).
$$
Use (3), first treating the expressions before passing to relative cohomology. The result for $T_2$ of the right side is $-d_v(v\,T_1(S)/dv)$, using the displayed differential representative of $T_1$. Here $S$ has weight seven and $R$ degree at most three. The homogeneity and $R$ identities apply coefficientwise also at this weight. For the $v$ term inside $E$, the factor $v S$ has weight eight but $R$ degree at most three. One uses the ordinary product rule on rational functions before cancellation, so no claim of properness is needed for the separated terms.

Along this same line the orders zero through six of $[\phi]$ span $T$. At $(a,b,\kappa)=(8,5,-22)$ modulo $1009$ the seven columns together with the 63 exact columns for denominator $p^6$ have rank 70. To see the implication for horizontal classes, take general complex $a,\kappa$ and spread the curve family and the three elliptic maps over a smooth open of a finite cover of the $b$-line. By the fixed part theorem for a smooth proper family, the invariant part is a constant Hodge substructure. Use the full weight-one group and intersect with the indicated character after complexification. There is no invariant holomorphic line in this character, since $[\phi]$ spans its holomorphic part and has first derivative independent of itself. Thus $[\phi]$ lies in the orthogonal complement of the fixed part for the polarization, and so do all its derivatives. The invariant part in this character has dimension at most three by the rank check. It already contains the three elliptic pullbacks, so the two displayed horizontal sections are killed by projection. This reasoning works after any finite cover used to define the sections.

Finally $T_1$ of the two $P_j$, the seven polynomials of (2) and the opposite elliptic class from infinity give ten independent classes before projection. The order-one check uses the three exact columns, the nine $\partial_H p$ columns and $I(2IJ'-3I'J)$ with the invariants below. The determinant is $266$ at the same test point. Thus (1) gives exactly the required kernel on the sixteen coefficients.

## From a moving position to a polynomial

Write
$$
 I=m^2-3l d_1,\qquad J=2m^3-9l m d_1+27l^2o,\qquad D=4I^3-J^2=27l^2p.
$$
Take a finite moving position $t$ with $p(t)\ne0$. For one of the three shape derivatives $\partial_i$ put $\dot H=\partial_i H+(\partial_i t) H'$ where the prime differentiates $v$. Use
$$
 \begin{aligned}
 \lambda&=\dot D(t)/D(t),\qquad \rho=(3J\dot I-2I\dot J)(t)/D(t),\\
 A&=\frac{\dot I-\lambda I/3+\rho J/3}{v-t}-\rho J'/18,\\
 B&=\frac{\dot J-\lambda J/2+2\rho I^2}{v-t}-\rho I I'/2,\\
 H_t&=-\frac{A R}{3l}+\frac{B-3mA}{27l^2}.
 \end{aligned}                                                        \tag{4}
$$
Reduce $H_t$ by (1)–(2). The resulting seven entries are the $i$ component of the [moving differential](cyclic-prym-wave-wedge.md#the-moving-differential) divided by $Y_t$, in the new basis. Indeed (4) has exact divisions and the derivative terms cancel the possible degrees five and seven. Under the variation $H_t$ the two invariants change by $A,B$, and
$$
   12I^2A-2JB=\frac{\dot D-\lambda D}{v-t}
                      -\frac{\rho}{3}I(2IJ'-3I'J).
$$
The logarithmic difference in the first term is unchanged on replacing $D$ by $p$ since $l$ is independent of $v$. The last term gives the discarded elliptic line at infinity. This proves the assertion by the moving formula. This is a version of [the first wave calculation](cyclic-prym-wave-system.md#moving-term-with-the-elliptic-projection-already-taken) allowing the leading coefficients to vary.

On the $R=1$ chart of the weighted polynomial, $w^3+w$ has its critical points at $w^2=-1/3$. Returning to (2) of the [second pencil](cyclic-prym-wave-seven.md#the-smaller-system) gives $R=-3$. Thus take the six positions defined by $Q(-3,t)=0$. They satisfy
$$
 6 Q_R(-3,t)=t Q_v(-3,t),\qquad
 p(t)=\frac{L^2}{27}
      \left(3(2bt+1+t^6)^2-4(1-t^6)L\right),\quad L=2bt+3ct^2-t^6 .
$$
To exhibit the ranks, at $(a,b,c)=(651,5,3)$ modulo $1009$ use these points in the order $941,894,760,719,512,210$ followed by $981$ from $Q(-1,t)=0$. Use the implicit velocities, for example $t_a=-Q_a/Q_v$ at the fixed $R$. The points are simple and unbranched. Their lifts can be taken simultaneously over the generic field. The columns from the first one, two and three points have ranks $3,6,7$. This is linear matching before the closure equations. The [wedge map](cyclic-prym-wave-wedge.md#a-square-matrix) with all seven points has determinant $542$ after removing the $Y_t$ factors, ordering inputs by point then coordinate and outputs by cyclic pair then basis element of (2). Thus they suffice for all exact corrections. We next check whether the six critical positions can themselves supply a holomorphic residue with the actual twisting character.

## A tangency condition for constructing positions

Here is a way to test a proposed marked field when its relevant part is given by
$$
      W^6=\prod_j D_j^{e_j}
$$
over $\mathbb P^3$, with squarefree pairwise coprime forms, $1\le e_j\le5$ and total degree $6m$. Assume the cover is integral. Any holomorphic two-form on a smooth proper model in pullback character $\zeta^{-1}$ is $\alpha/W$, where $\alpha$ is a section of $\Omega^2_{\mathbb P^3}(m)$ satisfying $dD_j\wedge\alpha=0$ along the smooth part of each branch component in local trivializations.

Indeed a downstairs pole of $\alpha$ cannot occur in codimension one. At a branch of index $q$ use $z=u^q$ as normal parameter, so division by $W$ costs $q e_j/6$ and $dz$ supplies $q-1$. Even a simple pole in a coefficient of $dz$ would give negative order. A component without $dz$ must vanish there. Extension on the smooth base across codimension two gives the assertion. Write $\alpha$ as contraction of the four-variable volume with the Euler field and a polynomial vector field of coefficient degree $m-3$. This follows from Koszul exactness for the coordinates. The field is defined up to adding a multiple of the Euler field. It must be tangent to each $D_j$. By subtracting such a multiple one may make it annihilate **one chosen factor** exactly. Thus a nonzero form requires a nonzero gradient relation on that factor in degree $m-3$.

For the actual cover use (1) and (5) of the [second pencil](cyclic-prym-wave-seven.md#pairing-over-a-different-base), with $Q_0=C+\lambda B^2$ there. In coordinates before the normalization of the cubic the sixth root for the volume, up to a constant, is
$$
         W_0^6=d^3(f-1)^4\chi^5\operatorname{disc}_\rho Q_0.
$$
This follows directly from the simple-form transfer, with $ds=dd/(2s)$. Use the critical condition $Q_0(-3/P)=0$ and the finite extension $S^2=-P/3,\ V=S t_0$ where $t_0$ is the old coordinate $t$ in (5) there. We have $d=-3S^2-kx$ and the critical condition determines $f$ rationally. The free coordinates are $S,x,V$. Conversely these coordinates reconstruct the incidence on the open of nonzero denominators. In particular there is no selection of a single rational root among six in this parametrization.

For this calculation alone homogenize by $y$ and write
$$
\begin{aligned}
 d&=-3S^2-kxy,\quad n=x^6+y^6,\quad e=1-4/k^2,\\
 M&=-2S^3+kxyV,\quad U=-2S^3+(k-2)xyV,\quad B=dU-k y^4V,\\
 F&=M^2-4(V^6+n),\quad C=d F-k^2 y^6 V^2,\quad
 E=(B^2-(ed-y^2) C)/d,\\
 J&=(B^2-d C) S^6,\qquad H=BM-C,\\
 X&=2S^3H+4B(n-2V^6),\\
 D&=(-J+2S^3BH-4B^2 V^6)^2-16B^2 n(J-4B^2 V^6).
\end{aligned}
$$
Here $E$ is polynomial. On $y=1$ the mark gives $f-1=-Cd/B^2$, $\chi=d E/B^2$. With $r=S^2\rho$ the cubic factors as
$$
 B^2 S^6 Q_0=(1-r)
        \left[J(1-r)+2S^3BH r+4 B^2(nr^2-V^6(r+1))\right].
$$
The quadratic in brackets takes the value $BX$ at $1$ and has discriminant $D$. Hence $\operatorname{disc}_\rho Q_0=S^{-12} B^{-6} X^2 D$ and, after removing a sixth power, the actual marked field has
$$
                         W^6=C^4 E^5 X^2 D .                           \tag{5}
$$
The factors have degrees $8,8,11,32$ and their product has degree 59 and simple roots on $S=z,\ x=3z+1,\ V=z+6,\ y=S+2x+3V$ modulo $1009$. Thus the factors are squarefree and pairwise coprime in characteristic zero and the exponent one makes the cover integral.

Here $m=21$. But the four derivatives of $D$ have no relation in degree 18. Restrict the derivatives to the plane $y=S+2x+3V$, keeping all four derivatives from the ambient space. Multiply each by all degree-18 plane monomials. The 760 resulting rows have rank 760 in the 1275 columns of degree 49 modulo $1009$. This proves independence there in characteristic zero. Any ambient relation has all four entries divisible by the plane equation. Dividing gives a lower degree relation, impossible by repetition since independence on the plane also holds in smaller degrees.

Consequently there is **no holomorphic two-form in this character** on (5), nor on the marked cover before adjoining $S$, by pullback. The same vanishing holds for the indicated component of a trace of a holomorphic two-form from a further finite cover, since proper trace preserves holomorphic forms. The conclusion concerns these six positions and this character. It does not rule out contributions from other positions or describe all closed meromorphic residues. For new constructions this calculation suggests arranging a low-degree gradient relation on a large branch factor, or changing the factorization of the marked cover.

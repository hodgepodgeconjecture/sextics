# A simultaneous smoothing of 1291 lines modulo 25

**Construction and obstruction for review.** On the Fermat reduction of the [fixed sextic](../../data/cyclic-triple-residual/instance.rec) there is a two-parameter configuration of one central line and **1290 other lines**, each meeting it at a different point of attachment. The central line by itself has a nonzero protected trace. All the shared smoothing equations have a simultaneous solution, with every smoothing coefficient a unit times five. This gives a map on a deformation of the nodal curve over a base modulo 25. It is the first-order test for an actual smoothing.

There are two limitations.

* The sum of the traces is **zero** in characteristic five. On a dense open of the parameter surface the family cycle agrees in the Chow group, up to ambient terms, with $-185$ times the central line family.
* The [next-order test](cyclic-prym-star-lift.md) leaves a nonzero residual modulo 125. It rules out an actual lift of this configuration over the general point of the indicated surface, including after ramification in the specified chart.

The construction uses all the lines with a prescribed mark through the points of a general line, then removes the six that coalesce with the central line on a special locus. It allows directions outside the [diagonal orbit](cyclic-prym-line-nodes.md#cancellation-on-graphs-of-diagonal-translates). The [replay](cyclic_prym_star.py) checks the 1290 lines and both surface derivatives in a single finite étale algebra. Neither their number nor their existence is inferred from just an expected dimension.

## Contact at an arbitrary point

Work over an algebraic closure of the field of five elements. Write $X_5$ for the Fermat sextic. As in the [single-node test](cyclic-prym-line-nodes.md#the-line-and-the-local-calculation), $H(C,D)=C^{[5]}\cdot D$. Write $F=\sum x_i^6+5G$, where $G$ for the protected member is the sum of the six mixed terms divided by seven. We will also vary $G$ as an auxiliary sextic in the residue field. For the direction $D$ and marked point $P$, the three divided rows are
$$
 E_j(D,P)=\frac{\binom6j}{5}\sum_i D_i^{6-j}P_i^j
                        +[U^{6-j}V^j]G(DU+PV),\qquad 2\le j\le4 .
$$
Take the [quadratic](cyclic-prym-frame-five.md#the-divided-equations)
$\Phi(D,P)=E_2 U^2+E_3 UV/2+E_4 V^2$. A contact line means a line on $X_5$ with an indicated point $P$ in the kernel of this quadratic, thus $E_3=E_4=0$ in this basis. In particular
$$
    H(P,D)=H(D,D)=E_3(D,P)=E_4(D,P)=0,\qquad H(D,P)=0 .               \tag{1}
$$
We always use $D$ modulo $P$, up to scale. The four equations before the comma separating the last condition will be useful even without $H(D,P)=0$.

Let $S$ be the tautological plane on the fourfold of lines, $h=c_1(S^\vee)$ and $x$ the hyperplane class of the mark on $\mathbb P(S)$. The contact scheme $W$ has class
$$
       x^2+5xh+6h^2+c_2(S^\vee)=6h(x+h).
$$
Indeed take just the rank-two condition in the [marked surface calculation](cyclic-prym-contact-pair.md#the-marked-surface-with-its-multiplicities), then use $x^2-hx+c_2(S^\vee)=0$. For the protected member the determinant of $\Phi$ is not identically zero and the zero locus of $\Phi$ has dimension at most one by that calculation. Thus $W$ has dimension three. For general $G$ the rank-two condition is generated at every point by varying the sextic and has the expected codimension. Both assertions use scheme multiplicities.

For each contact line pair its mark with any point of the line. Denote by $Z_W$ the resulting four-cycle on $X_5\times X_5$, in that order. Use the [relative diagonal computation](cyclic-prym-contact-pair.md#pairs-of-points-on-lines) there, with the $h_i$ the two point hyperplanes and $h=h_1+h_2-D_{\rm rel}$. It gives
$$
       Z_W=6(2h_1+h_2)(h_1+h_2)(5h_1+h_2)(h_1+5h_2)
                         -180[\Delta] \quad\text{in }\mathrm{CH}^4.   \tag{2}
$$
In particular the evaluation of $W$ by its mark has divisor class $1296h_1$. Multiply (2) by $h_2$ and push to the first factor, using $\int_{X_5} h_2^4=6$. This computes the divisor even when its map has degree greater than one.

## All returns on a general line

Take a general line $L$ with basis $A,B$ and write $P=B+tA$. For general $G$ there are 1296 simple contacts with marks on $L$, with no mark at infinity. We explain transversality, including the fifth powers. The open condition $L\cap L^{[25]}=0$ for vector planes is nonempty by the test below. It holds generally by irreducibility of the Fano fourfold. It excludes rational points over the field of 25 elements on $L$.

For any $P$ on this line the two cross equations cut out two independent hyperplanes set-theoretically in the projective four-space of directions modulo $P$. The norm $H(D,D)$ does not vanish identically there, since that would give a totally isotropic vector space of dimension four. Hence the incidence has dimension two with the parameter $t$. The exceptional condition $H(D,A)=0$ gives at most dimension one. Indeed in that case $D$ is in the four-dimensional left annihilator of $L$. The extra equation $H(P,D)=0$ still cuts it by one, since otherwise $P^{[25]}\in L$. The norm cannot vanish identically on this three-space containing $L$. A totally isotropic three-space in dimension six equals its double Frobenius transform by orthogonality, which would force $L\cap L^{[25]}\ne0$.

Off that exceptional set the incidence is smooth. The derivative of $H(D,P)$ in $t$ is $H(D,A)$ and its derivatives in $D$ vanish. The other two Hermitian equations have independent direction gradients. The rows $E_3,E_4$ impose two independent conditions on the auxiliary $G$ at each such line. Their derivatives in the two free direction variables can also be varied independently of those values. Use a linear form annihilating $D,P$, times a binary quintic in forms dual to $D,P$. Its two selected coefficients give arbitrary first variations. Thus the nontransverse incidence has smaller dimension over the parameter space of sextics, and the exceptional set and the point at infinity are avoided. This proves the count by proper intersection with the preceding divisor class. The count here is by contacts, without requiring distinct parameters on $L$.

For a line $DU+PV$ at $P=B+tA$, the [shared equation](cyclic-prym-line-nodes.md#the-line-and-the-local-calculation) determines the coefficient
$$
           \lambda=-\frac{E_2(D,P)}{H(D,A)} .
$$
The contribution on $L$ is $\lambda H(A,D)(U-tV)^2$, using the coordinates $AU+BV$ there. Call it the return. It is unchanged by rescaling $D$ or adding a multiple of $P$.

**Sum rule.** On the general line and for general $G$ the sum of all returns is zero as a quadratic.

To prove this, fix a linear form $y$ with $y(B)=1,y(A)=0$ and use $y(D)=0$. Over the rational parameter $t$ take the first four equations of (1) in projective direction coordinates and form
$$
       R(t)=\operatorname{Tr}
       \left(\frac{E_2(D,P)H(A,D)}{H(D,P)}\right).                    \tag{3}
$$
This is a trace on a finite separable algebra at the generic point. Indeed the direction hyperplane and norm there give a smooth surface for general $y$. For instance failure of gradient independence would put $D$ in the span of $P$ and the coordinatewise fifth root of the coefficients of $y$. The condition $H(P,D)=0$ forces the latter coefficient zero for general $y$, and $y(D)=0$ excludes the result. On the surface the other two rows are independently general forms of degrees three and two, by expanding $G$ in the splitting by $P$ and $\ker y$. They cut 36 simple points. All that is needed is separability and finiteness over the generic point.

At any finite $t$ a pole in (3) can come only from a solution of (1), by specializing projective directions along valuation extensions. At such a contact the four direction equations have invertible Jacobian by the transversality above, and the final denominator has derivative $H(D,A)$. Thus the residue of $R(t)\,dt$ there is the sum of the negatives of the scalar returns. Other branches contribute no pole, even if ramified.

At infinity use $s=1/t$, $P'=A+sB$. Choose a projective representative $D'$ in another fixed complement, now transverse to $A$, integral and nonzero on specialization. Up to overall scale the old representative is $D=D'-y(D')P'/s$. The four equations imply
$$
 \begin{gathered}
       H(P',D')=E_3(D',P')=E_4(D',P')=0,\qquad
       sH(D',D')=y(D')H(D',P'),\\
       E_2(D,P)=s^{-2} E_2(D',P'),\quad
       H(A,D)=-s^5 H(B,D'),\quad H(D,P)=s^{-1} H(D',P').
 \end{gathered}
$$
For the divided rows the shift by $P'$ uses only $H(P',P')=H(P',D')=0$ and the higher rows $E_4,E_3$ in turn. This follows by the binomial substitution $V\mapsto V+cU$, also when $H(D',P')$ is nonzero. If $H(D',P')$ specializes to zero then $H(D',D')$ must be a unit, since there is no contact at infinity. Consequently the reciprocal of $H(D',P')$ has growth at most $s^{-1}$. Each term in the trace has order at least three in $s$, so the differential has no residue there.

The residue theorem gives vanishing of the sum of returns at the point $A$ of the parameter line. The argument works with a general choice of this point. Under a basis change the return transforms as the same quadratic with determinant weight two, by the local smoothing calculation. This proves the sum rule.

## Six contacts merge

We now specialize $G$ to the protected polynomial. Use the chart
$$
    A_y=0,\quad A_T=1,\quad B_y=1,\quad B_T\ \text{variable},
$$
so $B$ is a freely marked point of $L$. Impose contact at $B$ with $E_2(A,B)=e\ne0$, giving six equations in nine variables, including the four Hermitian ones. For $P=B+tA$ solve the first four equations in (1) at $D=A,t=0$ with $D_T=1,D_y=0$. We require the Jacobian in the four remaining coordinates of $D$ to be invertible. Write $D(t)=A+t v+\cdots$ and $J_j$ for differentiation of $E_j$ in the first vector. Then
$$
 H(A,v)=H(B,v)=J_4(v)=0,\quad J_3(v)=e,\quad v_y=v_T=0.
$$
For $J_3$ use the variation $U\mapsto U+tV$ on the original line, giving $4e=-e$ in the mixed row. The final equation is
$$
              H(D(t),B+tA)=t^5 H(v,B)+t^6 H(v,A)+O(t^{10}).
$$
Take the **surface** $\Xi$ given by the additional equation $H(v,B)=0$ with $H(v,A)\ne0$. Use the component through the following point. In $k=\mathbb F_5[b]/(b^3+3b+3)$ encode $i+j b+l b^2$ by $i+5j+25l$ using digits 0 through 4. In record order,
$$
           A=(29,92,1,17,0,26),\qquad B=(39,72,20,70,1,43).
$$
The replay finds $v=(7,110,0,94,0,69)$, $e=106$, $H(v,A)=107$. It verifies the seven-row smoothness minor with free coordinates $B_w,B_T$. In addition it gives a direction $w$ with the same linear restrictions $H(A,w)=H(B,w)=w_T=w_y=0$ and $H(w,B)\ne0$. These two directions show $L\cap L^{[25]}=0$. Indeed a vector annihilated on the right by all vectors in the right annihilator of $L$ lies in $L^{[25]}$, and the two indicated pairings give an invertible matrix on $L$.

At this point the [replay](cyclic-prym-star-lift.md#exact-replay) produces 1290 further solutions of (1) at distinct finite nonzero $t$. Each has invertible four-row direction Jacobian, $H(D,A)\ne0$ and $E_2(D,P)\ne0$. They persist on an étale neighborhood. We may split and order all the lines by a further étale change. Each new component is attached only at the stated point, regardless of other intersections of the **images**. The abstract nodal curve is a tree.

To apply the sum rule, deform $L$ over a formal parameter $\epsilon$ with first variation $A\mapsto A+\epsilon w$, $B\mapsto B+O(\epsilon^2)$, and allow general changes of the auxiliary $G$ starting at order two. The four Hermitian equations are smooth in line coordinates, so the indicated tangent admits such a deformation. The higher terms may be chosen with independent coefficients over a larger field to reach the general case. The 1290 simple contacts persist. For the six at zero use the same implicit direction $D_\epsilon(t)$ and write $d=D_\epsilon(t)-A_\epsilon$. The last equation is
$$
                   H(d,B_\epsilon)+tH(d,A_\epsilon)=0 .
$$
We have $d(0)=-\epsilon w+O(\epsilon^2)$ since the first four equations for the direction at zero involve only $B_\epsilon,G_\epsilon$. Thus the constant coefficient has order five, the coefficient of $t$ has order at least five, the terms of degrees two through four vanish, the coefficient of $t^5$ has positive order, and that of $t^6$ is a unit. The six roots near zero all have order $5/6$ by the Newton polygon. They and the other 1290 exhaust the general count.

For each of the six, $d/t$ tends to $v$, so $H(D_\epsilon,A_\epsilon)$ has leading term $t^5 H(v,A)$. The sum of the two cross pairings between $D_\epsilon,A_\epsilon$ equals $-H(d,d)$, of order at least that of $t^6$. Hence their ratio tends to $-1$. Each return therefore tends to $eU^2$. Removing the six leaves the sum
$$
           \boxed{\quad\sum_{i=1}^{1290}\lambda_i H(A,D_i)
                             (U-t_iV)^2=-e U^2=-\Phi(A,B).\quad}      \tag{4}
$$
Indeed $6=1$ in the field. This identity holds on the surface open. The ordinary rows and the order beyond (4) are treated in the [lifting calculation](cyclic-prym-star-lift.md).

## Cancellation of the protected trace

Apply (2) to the family of central lines over the surface. Over its function field, the same deformation and specialization give the class of the 1290 lines plus **six copies of the central line**. More explicitly, intersect the universal pair correspondence on the general fiber with the central line in the first factor and push to the second. The contacts are transverse there, and the resulting curves are the corresponding lines. All six converging lines specialize to the central line by the above expansion. Specialization in Chow commutes with the hyperplane products and the diagonal action. The calculation can be made over a complete discrete valuation field with residue field a purely transcendental enlargement of the surface field. The resulting equality descends by injectivity for purely transcendental extensions, or by spreading and specializing the free coefficients. The Chow class of the actual star with its one central component is thus
$$
                (-180-6+1)[L]+\text{ambient terms}
                    =-185[L]+\text{ambient terms}.                   \tag{5}
$$
The ambient term over the function field is a multiple of the cube of the hyperplane class, since the first factor meets a line. This equality spreads on a dense open of the parameter surface by localization.

The cylinder trace on $H^1(X_5,\Omega^3)$ respects this Chow identity. Use [Chatzistamatiou and Rülling, *Higher direct images of the structure sheaf in positive characteristic*](https://arxiv.org/abs/0911.3599), Theorem 3.1.5 and Section 3.2.1, over the perfect field of constants. Both the fourfold and the surface open are smooth, and projection from their product to the surface is proper. The action for a smooth family of lines is pullback followed by trace, by the graph and composition rule there. The ambient term gives zero by bidegree. Thus **every** summed trace vanishes in characteristic five. This deduction does not require dividing a class by a degree divisible by five.

As a direct check at the point above, the trace of the protected source on the central line is $2b^2+1$ in the convention of the [line formula](cyclic-prym-line-trace.md#a-formula-on-the-surface). The other lines sum to $3b^2+4$. In these coordinates $F_T=U^5+B_T^5 V^5$, $F_y=V^5$, so use $\partial_T-B_T^5\partial_y$ and $\partial_y$. This gives exactly the same determinant formula. Both surface derivatives are used, including the variations of the points of attachment.

Equation (5) concerns an open and the characteristic-five fiber. It supplies neither a lift of the cycle nor control of the boundary of a proper parameter model. Prepared with OpenAI Codex assistance. No Lean proof of the protected instance is claimed.

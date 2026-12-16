# A limiting equation on the last six axes

Here we work in characteristic five. Use $s=l+m,t=\xi l+\eta m$, $H=lm$, $A=s^2-t^2$, $D=(st)^2(s^2+t^2)$. The endpoint pair $(\xi,\eta)$ is general. Put $a=1-\xi^2,c=1-\eta^2$. The following result allows an arbitrary sixth-power coefficient $d$.

**Lemma.** For quadratics $V,B$ and scalars $d,r$, the equation
$$
 V^6+d A^6 + r A H^2 V^3 + r^2(st)^2 H^4
                  = DB^3\pmod {H^5 S_2}                       \tag{1}
$$
requires $r=0$. Here $S_2$ denotes all quadratics. For $r=0$ the only nontrivial cases up to scaling are $B=0$ with $(V,d)=(A,-1)$ or $(H,0)$.

## The homogeneous boundary

Give $V,B,d,r$ weights $1,2,6,3$ respectively. First set $r=0$. The missing indices $3,4,8,9$ vanish on the left in any coordinates. In $s,t$ the [four equations](cyclic-quartic-sections.md#degree-two-at-five) imply $B$ proportional to $st$ or zero. If nonzero the two outside rows (positions $0,1,2$ and $10,11,12$ in $l,m$) have rank one with ratio $(\eta/\xi)^5$. If $d=0$ this is incompatible with the ratio $(1+\eta^2)/(1+\xi^2)$ of entries 2 and 0 for a sixth power. If $d\ne0$, the two outside columns of $V,A$ would have to be proportional, by the determinant of the two-by-two matrix of positions $0,2,10,12$. The row ratio would then be $(c/a)^5$, again impossible. With $B=0$, use the outside rows directly to get the two points stated. These arguments hold also at the sample below.

## An affine elimination

Take $\xi=\sqrt2,\eta=1+\sqrt2$ in the field of 25. For $r\ne0$ use weighted scaling to take $r=1$. Write $U=B^3$. On keeping the ten positions outside $H^5 S_2$ the columns of $D S_6$ and $A^6$ have rank eight. In the [replay](cyclic_quartic_limit.js) eliminate the seven coefficients of $U$ and the scalar $d$ linearly. This leaves two equations of degree six in the three coefficients of $V$. Add the following two identities of $U$, and their reversals, after substitution.
$$
 U_0 U_3+U_1 U_2=0,\qquad U_2^2+2U_0 U_4+2U_1 U_3=0 .
$$
The program verifies these by expansion in the three coefficients of a quadratic. Use monomial multiples of the six resulting equations through total degree 18. Elimination with columns ordered by total degree and the constant last gives a nonzero constant at row rank 1128. Thus there is no solution at this sample even over the algebraic closure.

An empty affine fiber alone would be insufficient. We next show that no arc with $r\ne0$ can approach either boundary point over the sample. This proves the lemma by taking a projective closure with the indicated weights, then a DVR specialization if a component dominates the endpoint open. The coordinates may be normalized after finite extensions. These arcs are in characteristic five and the endpoints can vary along the arc.

## Near the first point

Write $V=A+W,d=-1+u$, choosing the scale so $W_0=0$. At the smallest of the orders of $W,u,r,B^3$ the equation is
$$
             A^5(W_*+u_* A)+r_* H^2 A^4=D B_*^3\pmod {H^5 S_2}.
$$
A star denotes the contribution at that order, possibly zero. By [test 3](cyclic-quartic-axes.md#three-tests-at-general-axes), rechecked at this sample for the needed span, $B_*=0$. Projecting by $a^5 F_{10}-c^5 F_0$ now gives $r_*=0$. Since $A$ and $H$ are coprime we get $W_*+u_* A=0$, and both vanish by the chosen scale. This contradicts the choice of order.

## Near the second point

Write $V=H+W$ with $W_1=0$. Let $w,b,h,\delta$ be the positive orders of $W,B,r,d$ respectively, allowing infinity except for $h$. Modulo $H^5 S_2$ the left side is
$$
 HW^5+W^6+d A^6+
 r A(H^2 W^3+3H^3 W^2+3H^4 W)+r^2(st)^2 H^4 .
$$
Position 0 gives $\delta\ge\min(6w,3b)$, and positions 1 and 11 give $5w\ge\min(\delta,3b)$. Hence $5w\ge3b$ and $\delta\ge3b$. If $B=0$ these imply $W=d=0$ and position 4 is impossible.

Suppose first $h+\min(w,h)\ge3b$. At order $3b$ the outside four positions $0,2,10,12$ of $DB^3$ must be those of a multiple of $A^6$. [Test 1](cyclic-quartic-axes.md#three-tests-at-general-axes), checked at the sample, forces that multiple to be zero. Hence the leading $B$ is proportional to $H$. Position 3 is then impossible since $h+2w>3b$.

If $h+\min(w,h)<3b$, positions 4 and 8 force $w=h$ and
$$
            W_0/r\equiv-\xi^2/(3a),\qquad W_2/r\equiv-\eta^2/(3c)
$$
in reduction. Position 3 then requires $3h\ge3b$ since $3r A H^3 W^2$ contributes there. The outside four positions again force the leading $B$ proportional to $H$. Positions 3 and 9 now require $3h=3b$ and the ratio of their contributions must match $D_0:D_6$. This would give
$$
                    \xi^4 c D_6=\eta^4 a D_0,
$$
false at the sample. This completes the specialization proof.

~~~sh
node research/cyclic-triple-residual/cyclic_quartic_limit.js
~~~

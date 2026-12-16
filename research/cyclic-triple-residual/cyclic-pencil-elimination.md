# Elimination for the three cubic-line pencils

For the [fixed cyclic sextic](../../data/cyclic-triple-residual/instance.rec), **no finite complex value of $\beta$ in the three pencils gives a line pullback through which a two-dimensional family of embedded quartics passes**. At $\beta=\infty$ precisely nine pullbacks have reduced local dimension two. They are reducible rectangles in the $m=Y_1$ pencil. There is an explicit two-parameter component through each of them; its trace on the protected character is zero. The local dimension bound allows another component of the same dimension at these nine points.

The [original construction](cyclic-elliptic-quartics.md) defines the curves and the full 24-coordinate incidence, which allows moving both ambient planes and both quadrics. The estimates below therefore apply also to families leaving the original cubic-surface construction. The previously settled $\beta^6=-1$ fiber is used as a checkpoint.

## The line cover

Write $z=\beta^3,\ h=5/28$, and use $U=s^2,V=t_1^2,Y_0=m^2,W_0=w^2$. Here $Y_0,W_0$ denote binary-form variables inside the calculation only. The cubic is
$$
g(U,V)+W_0^3+(1+z^2)Y_0^3+hz(U-V)Y_0^2,\qquad
g(U,V)=(U+V)(U^2+14UV+V^2)/32.
$$
A non-graph line would have $W_0=cY_0$ or $Y_0=0$. The latter plane cuts a smooth plane cubic. In the former plane any line has $V=rU+eY_0$ at a simple root $g(1,r)=0$. Comparing $U^2Y_0$ gives $e=0$, and comparing $UY_0^2$ gives $hz(1-r)=0$. Thus there are no such lines at finite nonzero $\beta$.

Write the graph using $\mathbf b=(1,r)$, or $(0,1)$ on the omitted ratio chart. Let $G=g(\mathbf b)$, $(u,v)=\nabla g(\mathbf b)$, and $e=(v,-u)$. The graph has the form
$$
(U,V)=t eY_0+B_0\mathbf b W_0,\quad B_0^3=-1/G.
$$
The coefficient of $W_0^2Y_0$ gives the tangent direction $e$. Set
$$
M=\mathbf b\cdot\nabla g(e),\quad J=-h(b_1-b_2)/M,\quad H=Jg(e)+h(v+u).
$$
The remaining coefficients give $t^2=Jz$ and $1+z^2=-ztH$. Thus, with $k=z/t$, one has
$$
t=Jk,\qquad z=Jk^2,\qquad k^4+Hk^3+J^{-2}=0.
$$
Here and below take $z(1+z^2)\ne0$. For $\mathbf b=(1,r)$ the zeros of $M$ come from $(r+1)(r^2+14r+1)(5r^2+6r+5)$. The first two factors force $G=0$, and the coefficient of $W_0Y_0^2$ excludes $M=0$ at $r\ne1$. At $r=1$ that coefficient forces $t=0$, hence $1+z^2=0$. Thus the normalization loses no finite candidate. The line equation projected to $(r,z)$ is $(1+z^2)^2=JH^2z^3$, of degree nine in $r$ after clearing denominators. Its discriminant alone would miss obstructions involving the ambient planes.

## Tangent and quadratic elimination

For clarity use rescaled variables $Y=tY_0,\ W=B_0W_0$, and set $A=vY+W,\ B=-uY+rW$. The two derivatives with respect to $U,V$ on the graph are
$$
P=g_U(A,B)+(h/J)Y^2,\qquad Q=g_V(A,B)-(h/J)Y^2.
$$
Send their common-root resultant to the exceptional list. Otherwise the degree-two part of $\mathbb C[Y,W]/(P,Q)$ is one-dimensional, and the product pairing on degree one is perfect. Write $\phi$ for its coordinate normalized by $\phi(Y^2)=1$. The coefficient cross-product gives
$$
\phi(W^2)=0,\qquad \phi(YW)=
\frac{3(r^2-10r-7)(7r^2+10r-1)}{32(r-1)(5r^2+6r+5)} .
$$
The normalization minor is invertible away from the excluded ratio denominators. Changes of the two quadrics contribute $P$ and $Q$ times arbitrary quadratic residues. They have zero joint kernel because $P,Q$ are coprime. The graph ring is free over $\mathbb C[Y,W]$ with basis the squarefree monomials in $s,t_1,m,w$. This makes the remaining tests small.

The derivative with respect to $X_2$ is a nonzero scalar times $mD$ with $D=2zY^2+ht(A-B)Y$. Using the line equation gives $\phi(D)=(z^2-3)/(2z)$. Send $z^2=3$ to the exceptional list. Else these plane changes account for the three parity components $ms,mt_1,mw$ of degree six. The change proportional to $m$ gives the pencil tangent. Write $(l_s,l_t,l_m,l_w)$ for the other linear plane change, in $X_0$. Up to a constant the remaining ambient derivative is $w(X_1Y_1^3+zm^3Y_1)$. The four-variable parity component and the degree-two product tests give:

- For $m=Y_0$ (axis 3), the four-variable component gives $l_m=0,\ l_t=l_s$ since $1-r\ne0$. The $st_1$ component gives $\phi((A-B)W)l_w=0$ and the $sw,t_1w$ components give $\phi((A-B)^2)l_s=0$, up to nonzero factors. Include both zero factors in the exceptional list. Else the tangent dimension is one.
- For $m=X_1$ (axis 1), define $E=(A+3B)/8+kY/2$ and $F=-(3A+B)/8-kY/2$. In physical coordinates the derivative above is $wm(sE+t_1F)$. Independence of $E,F$ forces $l_s=l_t=0$. Perfect pairing with $Y$ then forces $l_m=0$. Include their determinant in the exceptional list.
- For $m=Y_1$ (axis 4), the derivative is $w[zm^4+(s+t_1)m^3/2]$. The four-variable component gives $l_t=-l_s$, and the $sw,t_1w$ components give $zl_s+l_m/2=zl_t+l_m/2=0$. Here $z\ne0$.

In the last two cases the unique remaining transverse tangent can be normalized to $l_w=1$. A nonzero quadratic obstruction on that vector suffices to bound local dimension by one, since the whole tangent space has dimension two. The [symbolic replay](cyclic_pencil_elimination.py) computes its $st_1$ coefficient, a component outside the first-order image. Here are details of that computation to fix signs and normalizations. Use $(E,F)$ above for axis 1, or $E=F=Y/(2t)$ for axis 4. For each $e=E,F$ solve
$$
L_e=\phi(We)/\phi(D),\qquad P R_e+Q S_e=We-L_eD .
$$
The two unknown scalars follow from the $W^2,YW$ coefficients. With $X_0=\epsilon w$, the first plane correction to $X_2$ is
$-4h\,t^2(L_Es+L_Ft_1)/(3\beta^2 B_0)$.
The $ms,mt_1$ terms in the first corrections to $U,V$ have respective coefficient vectors $-(4h/B_0)(R_e,S_e)$. The even terms in those corrections do not contribute to $st_1$ at second order.

After division by $(4h)^2/(B_0^2t)$ the $st_1$ obstruction is the sum of:

1. $\phi(Y (R_E,S_E)\operatorname{Hess}(g)(A,B)(R_F,S_F)^{\mathsf T})$.
2. For both ordered choices $(e,f)=(E,F),(F,E)$, the term $-\phi(YW)\nabla_{U,V} e\cdot(R_f,S_f)+ht L_e(R_f-S_f)$. In the gradient, keep $Y,W$ fixed and differentiate the indicated linear expression in $A,B$.
3. $L_E L_F t^3[10+2ht\,\phi((A-B)Y)/z]/3$, from the quadratic term in the $X_2$ change.
4. On axis 1 add $-t^2\phi(YW)(L_F-L_E)/2$, from the mixed $X_0,X_2$ derivative.

## Closing the finite exceptional list

The replay factors these necessary equations over the rationals and takes resultants against the quartic in $k$. After removing chart denominators, the distinct irreducible ratio factors have degrees
$$
1,\ 1,\ 1,\ 2,\ 2,\ 2,\ 2,\ 8,\ 18,\ 52,\ 74 .
$$
The degree-52 and degree-74 factors come from the transverse square on axes 4 and 1, respectively. The separate ratio $\mathbf b=(0,1)$ is checked directly. The replay constructs the polynomials from the fixed coefficients and verifies terminal Artinian linear sections for every remaining case. On the chosen reductions, 76 distinct axis/line tests suffice and the largest section length is eight.

For each irreducible ratio factor the code verifies a simple reduction with unit leading coefficient. Every complex conjugate case can be transported to that place. The monic quartic in $k$ and the candidate equation specialize there; the replay takes their gcd and checks **all** its geometric roots by dividing out their full multiplicities. All denominators used to reconstruct the lines are units. It suffices to pick one cube root for $\beta$ and one for $B_0$: the deck group changes the first, and $(X_0,w)\mapsto(\zeta_3 X_0,\zeta_3^2 w)$ changes the second. These are symmetries of the fixed polynomial. A finite one-linear-equation section of the full local incidence modulo the prime bounds the characteristic-zero local dimension by one. Equivalently the relative cut is quasi-finite in a neighborhood of the specialized point. The mod-prime calculations are certificates at places of the identified number fields, after the exact elimination, rather than parameter samples.

## The endpoints and the rectangle component

At zero and infinity (use $m/X_2$ as parameter near infinity), the surface in squared coordinates has equation $g(U,V)+W^3+Y^3=0$. There are 18 graph lines: their ratio satisfies $5r^2+6r+5=0$, and the two scale factors each have three choices. A graph with $b=0$ would have a nonzero mixed coefficient $M$ and cannot occur here. The other nine lines pair $g(U,V)=0$ with $W^3+Y^3=0$. They pull back to four-line rectangles. For the [endpoint replay](cyclic_pencil_endpoints.py) use the place $r=4$ at 109, all three first scale choices, and one second scale by diagonal symmetry. Non-graph ratios $U/V$ are $-1$ and the two conjugate roots of $r^2+14r+1$.

All 27 curves on each axis at zero have a finite one-equation section. At infinity the same holds except for the nine rectangles on axis 4. There two cuts have length 29, proving local dimension at most two. These calculations use 84 polynomial coefficient equations. The extra 60 variables express the restricted sextic in the two moving quadrics: use one monomial multiple for each nonstandard degree-six term. At the seed this is a unit triangular choice of nuisance columns, so it defines the same completed local incidence. To compute the finite sections efficiently, start with $R/I$ equal to the residue field in the free variables after pivot elimination and the chosen cuts. From a known quotient $R/I$ construct $R/\mathfrak m I$ with generators $1$ and $x_i b$ for basis monomials $b$. The relations between the latter are generated by the commutations $x_i(x_j b)=x_j(x_i b)$ evaluated using the old multiplication tables: the relations of the variables generating $\mathfrak m$ are their Koszul relations. The kernel to the previous quotient is killed by $\mathfrak m$. Lift the coordinates, solve the pivot equations there with the original unit minor, and quotient by the remaining residuals. This computes each successive maximal-ideal truncation. Equality of two consecutive lengths proves termination by Nakayama. The largest finite one-equation length at zero is 204.

For the lower bound write $(u,v,T,x,y,w)=(X_0,X_1,X_2,Y_0,Y_1,Y_2)$. At one of the nine seeds the span has $u=y=0$. Vary it by
$$
y=0,\qquad u=aT+bw .
$$
On the full span the protected sextic splits exactly as
$$
v^6+x^6+\big[(aT+bw)^6+\tfrac57(aT+bw)^3T^3+T^6+w^6\big] .
$$
Choose the prescribed two roots of the first binary sextic and two roots of the bracket near the seed. The roots are simple at $(a,b)=(0,0)$, so these choices extend after a finite étale base change on an open neighborhood. The four lines joining the two pairs form a complete intersection of two split quadrics and lie on the fixed fourfold. Their span recovers $(a,b)$, so the family has dimension two. The upper bound above makes it a component.

The two moving vertices are points of the fixed plane curve $u^6+\tfrac57u^3T^3+T^6+w^6=0$. After labeling the vertices, each joining line depends on only one such point and one fixed vertex. Its curve correspondence factors through a one-dimensional parameter space. Its trace as a two-form on the two-parameter base vanishes. Additivity gives zero trace for the whole rectangle. The nonzero trace required for the protected certificate remains open. To pursue these same nine points further would require distinguishing another surface component from the one just constructed.

# Elliptic quartics on the fixed cyclic sextic

The five-variable Pfaffian proposal has a trace obstruction. Write $T=X_2$, $Z=T^3$ and let $\gamma$ send $T$ to $\zeta_3 T$. A family cut out using only the other five variables and $Z$, with the whole pulled-back curve as its cycle, is invariant over its parameter space. Pullback and integration over the curve commute with $\gamma$. The protected numerator is fixed, while the ambient residue volume has eigenvalue $\zeta_3$. Its trace on the parameter space is therefore zero. This also holds for a family of conserved cycles with multiplicities. A family selecting a component permuted by $\gamma$ requires its own test. The [Pfaffian orbit calculation](cyclic-pfaffian-orbits.md) treats two such possibilities.

## An exact construction away from the quotient

Write $(u,v,T,x,y,w)=(X_0,X_1,X_2,Y_0,Y_1,Y_2)$ and $\kappa=5/7$. Pick $m$ from $v,x,y$, and call the remaining two $p,q$ in coordinate order. Impose $u=0$, $T=\beta m$. Direct substitution into the fixed sextic gives
$$
p^6+q^6+w^6+(1+\beta^6)m^6+\kappa\beta^3pq\,m^4 .
$$
Use coordinates $s=p+q,t=p-q$. With $U=s^2,V=t^2,Y=m^2,W=w^2$ the surface is the inverse image under coordinate squaring of the cubic
$$
g(U,V)+W^3+(1+\beta^6)Y^3+\tfrac14\kappa\beta^3(U-V)Y^2=0,\qquad
g(U,V)=(U+V)(U^2+14UV+V^2)/32.
$$
Each cubic-surface line $U=aY+bW,\ V=cY+dW$ pulls back to the complete intersection of two quadrics in the moving three-space. If $abcd(ad-bc)\ne0$, the four coordinate hyperplanes have distinct restrictions on the line. The two quadratic gradients then have full rank on the intersection. It is a smooth connected curve of degree four and genus one (the complete-intersection Hilbert polynomial is $4n$). The deck transformation takes the curve to the distinct plane $T=\zeta_3\beta m$ when $\beta\ne0$. Varying $\beta$ produces a one-parameter family after a finite cover selecting the line.

## The smooth members have local dimension one

The [full incidence replay](cyclic_elliptic_quartics.py) uses $\beta=158$ at the prime 577. It finds **27 distinct lines** and checks smoothness of every pullback. Projection forgetting $W$ sends a line on the cubic surface isomorphically to a flex tangent of the smooth plane cubic on the other three coordinates: its binary cubic restriction is the cube of a linear form up to sign. There are at most nine flexes by the Hessian intersection, and at most three lines above each. The replay checks the gradient and Hessian conditions and the invertible four-by-four incidence Jacobian at each line. Thus these are the full fiber, with simple roots that lift.

For each of the three choices of $m$, allow both ambient linear equations and both quadratic equations to move freely. This includes all embedded deformations of the smooth elliptic quartic. Indeed its linear span has dimension three, $h^0(\mathcal O_C(1))=4$, and inside that span its two quadrics form a regular sequence. Equivalently its conormal bundle in projective space is the sum with degrees $-1,-1,-2,-2$. Use four coefficients for each linear equation and eight independent residues for each quadratic. Restriction of the sextic gives 24 equations in these 24 normal coordinates. The replay substitutes the protected sextic itself and reduces every term in the moving quadratic quotient through second order.

| Plane relation | Number of curves at the test fiber | Tangent dimension modulo 577 | Test of the extra direction |
| --- | ---: | ---: | --- |
| $T=\beta X_1$ | 27 | 2 | Its square survives in the obstruction space |
| $T=\beta Y_0$ | 27 | 1 | Only the pencil direction survives |
| $T=\beta Y_1$ | 27 | 2 | Its square survives in the obstruction space |

In each two-dimensional tangent space the quadratic obstruction vanishes on the pencil direction and has zero mixed term in the cokernel. It is nonzero on the transverse square, even after all second-order normal corrections. Thus the reduced local dimension is at most one. The line family supplies the lower bound.

This dimension bound also holds in characteristic zero at $\beta=158$ and for general $\beta$ on each line component. The line incidence is proper and all 27 simple solutions lift étale locally. On each lifted sheet the certified nonzero Jacobian minors persist. If the normal rank increases, only the known pencil tangent remains. If it stays constant, elimination using its unit minor lifts a tangent basis and the nonzero quadratic cokernel entry. Either case bounds the local dimension by one. The same minors give an open neighborhood on each sheet, and a component dominating the parameter line must meet this complete fiber. The calculation concerns the Hilbert scheme of curves on the **fixed** fourfold. It does not exclude extra families at exceptional parameter values.

## An exceptional member moves out of the hyperplane to order four

Choose $m=Y_0$ and $\beta=i$. Change coordinates by
$$
(X_0,X_1,X_2,Y_0,Y_1,Y_2)=(u,v,T,iM,iY,iW).
$$
The special curve has $u=0,\ T=-M,\ vY=0,\ W^2=v^2-Y^2$. It is the union of four concurrent lines, with two on each of $v=0$ and $Y=0$. It comes from the cubic-surface line with $a=c=0,b=d=-1$ in the unscaled coordinates.

The [rational fourth-order replay](cyclic_four_line_jet.py) provides all coefficients of a flat complete intersection over $\mathbb Q(i)[e]/(e^5)$. The deformation starts
$$
u=eM-e^2W+\tfrac5{21}e^3Y+\tfrac{25}{294}e^4W,\qquad
vY=-eYW+O(e^2).
$$
All coefficients in the two linear and two quadratic generators are specified in the replay. They lift the special regular sequence, so the moving complete intersection is flat over this Artinian base. Ordinary multivariate polynomial division checks that the exact $F$ restricts to zero at **every** order from zero through four. On the same family the coefficient of $e^3$ in $X_0^3Y_0^3$ is $-iM^6$, nonzero in the special coordinate ring. This is a nonzero polynomial restriction. A trace pairing and an algebraic two-parameter family remain to be established.

For continuation, use the full local incidence at the four-line point. Let $vY$ and $W^2-v^2+Y^2$ vary in the eight standard quadratic residues each, and $u,T+M$ in the four linears each. Impose all 24 standard degree-six coefficients of $F$. Determine the reduced local dimension and whether a component leaving $u=0$ has dimension at least two. A local dimension bound or an algebraic component gives a decision on this seed. Extending a single series by further orders does not give that decision.

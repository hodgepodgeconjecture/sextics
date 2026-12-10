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

## The singular seed also has local dimension one

The [local dimension replay](cyclic_four_line_dimension.py) closes the four-line seed, including directions different from the displayed jet. Work at the prime 37 with $i=6$. Move both bounding planes and both quadrics. Even at the singular member these four equations are a complete intersection. Its homogeneous coordinate ring is Cohen–Macaulay; the linear and quadratic generators lift in embedded deformations by the vanishing of $H^1(\mathcal I_C(j))$ for $j=1,2$. Nakayama's lemma then gives the whole ideal. In the graph chart the eight standard degree-two monomials give the free changes of each quadratic, and the four linears give the changes of each plane. This is the full local incidence for embedded deformations in the fourfold.

First eliminate a maximal invertible block of the linearized 24 equations. In the free coordinates $z_0,\ldots,z_{n-1}$ impose the one linear equation $z_0=3z_1+7z_2+4z_3+11z_4+19z_5$, truncating at the actual number of coordinates. The replay solves the pivot equations recursively, then interpolates each remaining homogeneous coefficient on all multi-indices of the required degree. It verifies full rank of each interpolation matrix. In every degree take all polynomial multiples of the remaining equations modulo the next degree, order the columns by increasing degree, and compute independent rows. The following are dimensions of successive graded pieces of the cut local ring modulo 37:

| $m$ in $T=i m$ | Graded dimensions | Length |
| --- | --- | ---: |
| $X_1$ | $1,4,5,4,0$ | 14 |
| $Y_0$ | $1,5,9,8,5,2,0$ | 30 |
| $Y_1$ | $1,5,9,5,0$ | 20 |

The terminal zero implies the corresponding maximal-ideal power vanishes by Nakayama. Since one linear cut has finite length, the original local dimension is at most one. The lower bound comes from the moving cubic-surface line; the incidence Jacobian is invertible even for the line whose pullback consists of four concurrent lines. The degree-four jet and a nonzero raw numerator are therefore compatible with a one-dimensional local space.

The replay also checks the other 24 smooth members in each of the three pencils at this fiber. Each one-linear-equation section has finite length. For $m=X_1$ the lengths are 2 on 21 curves and 6 on three; for $m=Y_0$ all 24 lengths are 1; for $m=Y_1$ all are 2. The 27 simple line roots lift to characteristic zero, and local fiber dimension cannot increase on passing from their reductions to their lifts. Thus the dimension-one conclusion holds for the entire fiber at $\beta=i$. The three four-line roots $a=c=0,b=d$, $b^3=-1$ are equivalent under the diagonal symmetry $(u,w)\mapsto(\zeta_3 u,\zeta_3^2 w)$. Deck symmetry and complex conjugation transport the fiber at $i$ to every $\beta$ with $\beta^6=-1$.

The remaining question for these pencils is confined to exceptional parameter values outside this fiber and the open locus. An exact elimination on the line-incidence equations and the normal obstructions could identify them. A two-dimensional family elsewhere on the fourfold could also supply the missing trace.

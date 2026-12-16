# Grids of 36 lines with independent first-order cylinders

Work on the [original pencil](cyclic-prym-line.md) $F_0-tS$, starting at Fermat. Write $U=(u,v,T)$, $W=(x,y,w)$. The bidegree decomposition is
$$
\begin{aligned}
 S&=u^3T^3+\Phi_1(U)\psi_1(W)+\Phi_2(U)\psi_2(W)
             +\phi_1(U)\Psi_1(W)+\phi_2(U)\Psi_2(W),\\
 (\Phi_1,\Phi_2)&=((u^3+T^3)v,uT^3),&(\psi_1,\psi_2)&=(xy,yw),\\
 (\phi_1,\phi_2)&=(u^2,uv),&(\Psi_1,\Psi_2)&=(xyw^2,y^3w).
\end{aligned}
$$

**Result for review.** There are algebraic surface families of reduced connected curves on $X_0$, each curve a complete intersection of degrees $2,3,2,3$ in $\mathbf P^5$, whose embedded curves lift individually through first order in $t$. Their cylinder maps are jointly injective on the full **100-dimensional** space of double poles with numerator of bidegree $(3,3)$. This includes the protected $A=u^3x^3$ and 29 other protected labels. All 67 opposite-parity labels have zero cylinder.

The components of a grid meet six at a time, so the test does not require the 36 constituent lines to lift. Its first-order assertion is on a dense open of each parameter surface. The [jet calculation](cyclic-prym-grid-jets.md) rules out further motion of the general grids through second order, even with the corresponding increase of order after ramification. The image swept at Fermat is just the parity join. By the [central rank test](cyclic-prym-limit-rank.md), a flat family of threefolds supported there alone cannot supply a moving detection.

## 1. Six marked endpoints on a conic

In one of the two coordinate planes let $G$ be the Fermat sextic, $C=(G=0)$ and $(D_1,D_2)$ the quartics $\Phi$ or $\Psi$ from that plane. Choose a smooth conic $P=0$ meeting $C$ in twelve distinct points. Select six of the twelve, denoted by $E$. The parameter space of these data is finite étale over the indicated open of the five-dimensional conic space.

There are ternary cubics $R,H$ and a quartic $Q$ with
$$
                   E=(P=R=0),\qquad G=P Q+R H.                     \tag{1}
$$
Indeed on the conic factor the binary form of degree twelve into the two selected parts. Lift the factors to cubics, possible by the conic restriction sequence. The difference is divisible by $P$. The ideals $(P,R)$ and $(P,R,Q,H)$ are independent of the lifts. For example replacing $R$ by $R+P l$ changes $Q$ by $-lH$.

Impose the following two membership conditions in degree four.
$$
                 D_i\in(P,R,Q,H)_4,\qquad i=1,2.                    \tag{2}
$$
Use the open on which the four columns $Q$ and $H$ times the three linear forms have independent restrictions to $E$. There are two conditions per quartic, since $E$ has length six and $(P,R)$ is its saturated ideal. We verify below that **the four scalar equations are transverse at ten points on each side**. In characteristic zero this gives a collection of smooth algebraic curve germs. For the actual families take the corresponding irreducible curves with the singular points and the failed open conditions removed. Repetitions among the curves are allowed.

### Pairing the two choices

Take the product of any one curve on each side. Use the four equations $P_U,R_U,P_W,R_W$ in $\mathbf P^5$. They form a regular sequence since each pair does so in its own block. The corresponding curve consists of the 36 joining lines between the two sets of six points. Indeed each affine block is the reduced cone on its six points by saturation. Thus the product of the affine cones is reduced and projectivizing gives the grid. It is connected since lines with a common endpoint meet. Its degree is 36 and arithmetic genus 73 by adjunction. The construction is algebraic locally on the parameter surface and independent of the choices in (1), so gives a family on the indicated open.

Every such grid lifts to the first infinitesimal neighborhood. To see this, use the equation
$$
                F_0=P_UQ_U+R_UH_U+P_WQ_W+R_WH_W.
$$
A velocity of the four equations in their respective degrees gives the corresponding linear combination of $Q_U,H_U,Q_W,H_W$ modulo the ideal of the grid. Both mixed terms of $S$ are in this image by (2). In the first case use the constant and linear coefficients of $Q_U,H_U$ from (2) multiplied by the indicated quadratic in $W$. For the second case interchange the blocks. The pure term $u^3T^3$ also lies in this image since $H_U$ has no zero on $E_U$ and cubics evaluate onto the degree-three sections on $E_U$ by conic restriction. This yields the full velocity $S$ with a common sign chosen for $F_0-tS$. Lifting the regular sequence gives flatness over the dual numbers. The linear choices can be made algebraically after shrinking the parameter open.

## 2. The cylinder is a product of Abel–Jacobi differentials

On a plane Fermat sextic the canonical forms are the residues with cubic numerator. The six endpoints on each parameter curve define a morphism to the sixth symmetric power of $C$. On smooth projective completion this extends by properness. The induced trace on holomorphic one-forms is the sum of the six pullbacks on the open where the points can be locally ordered. Equivalently it is the pullback of the corresponding one-form on the Jacobian under the Abel–Jacobi map.

By the [join calculation](cyclic-surface-grids.md#1-curves-and-normalization), a single line has zero cylinder on a degree-six box monomial outside bidegree $(3,3)$. Inside that block its cylinder is a nonzero scalar times the exterior product of the two canonical monomial forms on the plane curves. The scalar can depend on the monomial and is independent of the endpoints. Summing over the grid gives the product of the two six-point traces, with the same scalar. This also computes the forms on the projective parameter surface. One can use the closure of the grid cycle or order the endpoints on finite covers and push down.

The replay gives an invertible evaluation matrix for the ten cubic forms on each side, using one tangent at each of the ten selected points. Consequently the evaluations on the 100 products give an invertible matrix on the 100 bidegree-$(3,3)$ monomials, by the tensor product and the fixed nonzero column scalars. In particular the first $U$ row and the seventh $W$ row detect $A$. The count of 30 protected labels uses $m_u-m_w=0\bmod 3$ and $m_T\bmod 3\in\{0,1\}$. The sum of the three $W$ exponents is odd, which excludes the opposite-parity directions.

## 3. Reproducing the local calculations

The [replay](cyclic_prym_endpoint_grid.py) lists the twenty inputs modulo 11. Each row gives a monic sextic $r(s)$ omitting its leading one, then three binary quadratics $L_i(s)$, all in ascending powers. Use coordinates $(X,Y,Z)$ in the plane with the original coordinates
$$
              a_i=L_{i,2}X+L_{i,1}Y+L_{i,0}Z,\qquad P=XZ-Y^2.
$$
The matrix is invertible at every input. On $(s^2,s,1)$ put
$$
                        g(s)=\sum_i L_i(s)^6=r(s)h(s).
$$
All twelve roots are simple and finite. To obtain the cubics in (1), lift $r,h$ by replacing $s^i$ with
$$
              X^{\lfloor i/2\rfloor}Y^{i\bmod2}Z^{3-\lceil i/2\rceil}.
$$
In these coordinates, $G$ denotes the transformed ternary sextic.

In the algebra of polynomials modulo $r$, the four columns testing (2) can be taken as
$$
              h,\quad sh,\quad s^2h,\quad G_X-R_X h .
$$
The last column is $Q$ on the six points since $P_X=1$ there. The replay also divides $G-RH$ by $P$ and verifies the two quartic identities in the ternary ring modulo $(P,R)$.

To compute the Jacobian vary the parametrization in its frame, taking $\dot Y=0$ and
$$
       (\dot X,\dot Z)=(1,0),(s,0),(s^2,0),(0,s),(0,s^2).
$$
The normal motions $B(s)=\dot X+s^2\dot Z$ are the five monomials of degrees zero through four. They form a tangent basis since conic normal sections identify with binary quartics. Use the frame change also in $G_X$ and the two quartics. In the factorization $g=rh$, monicity gives
$$
         \dot r=\dot g/h\bmod r,\qquad
         \dot h=(\dot g-h\dot r)/r .
$$
The derivative of a remainder $f\bmod r$ is the remainder of $\dot f-\operatorname{quo}(f,r)\dot r$. With $M$ the four-column matrix and $D_i=M z_i$ modulo $r$, project $\dot D_i-\dot M z_i$ to the two-dimensional cokernel. This gives the differential of (2). It has rank four at all twenty rows after taking both quartics.

### Evaluating the tangent

For a tangent $B$ in the one-dimensional kernel, the trace on a cubic $m$ is, up to a nonzero factor common to that row,
$$
     [s^5]\left(\frac{m(L_1,L_2,L_3)\,B(s)}{h(s)}\bmod r(s)\right).  \tag{3}
$$
Indeed at each marked point use the affine frame $Z=1$. For the actual moving point on the fixed plane sextic the affine velocities satisfy
$$
      \dot X-2s\dot Y=B(s),\qquad G_X\dot X+G_Y\dot Y=0.
$$
The first equation incorporates the changing affine scale and the motion of the root along the conic. Hence the differential $m\,dY/G_X$ evaluates to $-mB/g'(s)$, with the equivalent other chart if $G_X=0$. Returning to the original plane contributes only a fixed determinant factor. Since $g'=r'h$ on the marks, Lagrange interpolation gives (3) after summing.

The invertible minors lift the individual rows to characteristic zero by the Jacobian criterion and Hensel lifting, fixing a free coordinate on each local chart. All denominators used above are units at the given rows. The tangent kernel generators can be lifted compatibly by their nonzero minors. The two trace determinants therefore remain nonzero simultaneously. Equivalently one can take a common field of definition for the finitely many lifted data and embed it into $\mathbb C$.

## Replay

Use Python 3.10 or later with SymPy.

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_endpoint_grid.py
~~~

The normalized determinants in lexicographic exponent order are **3 and 7 modulo 11**. The normalized $u^3,x^3$ entries for the indicated pair are **1 and 3**. These are finite checks. The geometric arguments are for review. Prepared with OpenAI Codex assistance.

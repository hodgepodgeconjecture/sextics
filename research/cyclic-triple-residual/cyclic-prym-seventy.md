# Seventy directions from a smoothing of eight cubics

**Construction for review.** On the [fixed sextic](../../data/cyclic-triple-residual/instance.rec), there is one irreducible algebraic family of quadratic presentations by eight cubics with the following property. At each of two smooth points its alternating traces span a 35-dimensional space in primitive $H^{1,3}$. The two spaces together are the full **70-dimensional** part fixed by rotation of $T$. Averaging over the order-six group $G$ gives all 13 directions in $W^{1,3}$. The same construction works on a general sextic invariant under rotation of $T$ alone.

The useful motions **break the symmetry of the presentation** while the polynomial stays fixed. We smooth a singular point in the presentation space, using the quadratic obstruction there to find the limiting tangent space. Even for this limiting space it matters to compute the first derivative of the alternating products. The modular test starts at rank 34 and reaches 35 along the smoothing.

This uses the [matrix trace](cyclic-prym-matrix-trace.md) and an argument on Koszul complexes as in the [determinant test](cyclic-prym-determinant-pair.md) and the [off-paired proof](https://github.com/hodge-computer/sextics/blob/01e2d01b0cf5a2fba39c1446c5fc478a3decb18f/data/off-paired/solution.md) by `fqlx`. The [replay](cyclic_prym_seventy.py) uses only small matrices over the field of 17 elements. The lift to actual algebraic motions is explained below. Prepared with OpenAI Codex assistance.

The rotation of $T$ still fixes every cubic. The **67 protected directions** have nontrivial rotation characters. We have no protected certificate. The two points impose a useful constraint on attempts to [displace the family](#retaining-motions-after-displacement).

## Notation

Use record variables $u,v,T,x,y,w$, weights $2,0,0,3,3,1$ for $G$ modulo six, and the separate rotation $\delta$ of $T$ through a primitive cube root. Write $S$ for the polynomial ring over $\mathbb C$, $B=S^\delta$ and $B_j$ for its degree $j$ piece. For $k=5/7$ put
$$
 F=\sum X_i^6+k\big(u^3T^3+u^3vxy+u^2xyw^2+uvy^3w+uywT^3+vxyT^3\big).
$$
Take eight entries $Y_i\in B_3$, numbered from zero, with
$$
 \Phi(Y)=Y^t M Y/2=Y_0^2+kY_1Y_2+Y_3^2+Y_4^2+kY_5Y_6+Y_7^2.
$$
Write $D_Y V=Y^t M V$. The equation $\Phi(Y)=F$ has 246 rows in 288 variables. A regular solution where $D_Y$ is onto gives a smooth fiber of dimension 42. For linearly independent entries there are 28 dimensions of constant orthogonal changes of frame, leaving 14 motions on a local slice. All motions below are in a fixed fiber.

The [surface trace](cyclic-prym-matrix-trace.md#test) of two velocities $V,W$ is, up to a nonzero scalar,
$$
      R(V,W)=\det(\partial_u Y,\partial_v Y,\partial_T Y,\partial_x Y,
                      \partial_y Y,\partial_w Y,V,W) \bmod J,\qquad
                 J=(\partial_i F)_i .                                  \tag{1}
$$
Indeed take the Clifford factorization with odd generators having anticommutators $M_{ij}$ and matrix $\sum Y_i e_i$. In the graded spin representation the supertrace is a nonzero multiple of projection to exterior degree eight, as in the [matrix calculation](cyclic-prym-matrix-motion.md#the-matrix). Hence the alternating trace gives (1). Tangent planes at a smooth fiber point occur on smooth algebraic surface germs by transverse linear sections. The matrix trace theorem therefore gives supported classes.

## Two small rank tests

Let $I=(Y_0,\ldots,Y_7)$. The entries of (1) before taking the determinant are columns annihilated modulo $J$ by $Y^t M$. Multiplication by the adjugate proves $I R=0\bmod J$. The polynomial $R$ has degree 18 and $\delta$-exponent two. The residue volume contributes one more, giving a fixed class. The socle pairing in $S/J$ pairs this polynomial piece perfectly with degree-six polynomials of $\delta$-exponent two modulo $J$, since the Hessian has exponent one. These degree-six polynomials form $T^2 B_4$. In $B_4$, of dimension 75, the subspaces to factor out for $J$ and $I$ respectively are
$$
      E_*=(F_T/T^2) B_1,\qquad E(Y)=\sum_i Y_i B_1 .
$$
Indeed the other five gradients cannot acquire exponent two from a linear multiplier. Thus $\dim E_*=5$ and all the traces at $Y$ annihilate $E(Y)/E_*$. If $\dim E(Y)=40$, this leaves at most 35 independent traces.

To attain 35 use just six slots. Let $C(Y)$ be the matrix of the products of $Y_i$, $i\ne3,7$, by the 36 monomials of $B_3$ in the 246 rows of $B_6$. Its rank is at most $216-15=201$ for independent entries by the skew relations. For 14 velocities $V_i$ append to $C(Y)$ the 91 columns
$$
    (MV_i)_3(MV_j)_7-(MV_i)_7(MV_j)_3,\qquad i<j,                      \tag{2}
$$
and call the result $X$. Then at least $\operatorname{rank} X-\operatorname{rank} C(Y)$ traces are independent.

In fact use the Koszul complex on $Y$ over $S$. The coefficients $MV_i$ are cycles of degree one in the complex, and (2) is the coefficient of slots 3 and 7 of their exterior product. Boundaries have this coefficient in the ideal generated by the six other slots. In degree six and exponent zero this is exactly the column space of $C(Y)$. To see the injection of these homology classes into the Jacobian test, wedge successively with $M\partial_j Y$, each time passing to the quotient by the next spatial gradient. At each step the connecting map for multiplication by that gradient recovers the previous class up to sign. This uses regularity of the gradients by smoothness. In top exterior degree there are no boundaries and the resulting coefficient is (1) times a fixed nonzero scalar. This proves the lower bound, without requiring the six slots to be a regular sequence.

Thus ranks 40 for $E(Y)$ and at least 236 for $X$ give exactly the annihilator of $E(Y)/E_*$ in the 70-dimensional space. Two such points with $E(Y)+E(Y')=B_4$ give the whole space because $E(Y)\cap E(Y')=E_*$. All statements about projection to $G$ now follow by linear averaging, using the [character dimensions](cyclic-prym-cubic-locus.md#the-three-summands-on-the-line).

## Singular seed and lifting

Use the [eight rows in seed](cyclic_prym_seventy.py) over $\mathbb F_{17}$. The two blocks of monomials, in row order for coefficients, are
$$
  (u^3,uwx,uwy,v^3,vx^2,vxy,vy^2,T^3),\qquad
  (uvw,v^2x,v^2y,x^3,x^2y,xy^2,y^3,w^3).
$$
The first four cubics have weight zero, the last four weight three. The script checks $\Phi(Y)=F$, independence of the eight cubics and the six ranks
$$
                 49,\ 37,\ 39,\ 45,\ 38,\ 37                         \tag{3}
$$
of $D_Y$ in output weights zero through five. In particular all 49 invariant target coefficients are covered by motions within the two indicated blocks. Fix the free coefficients and use an invertible minor to lift $Y$ with $\Phi(Y)=F$ over the 17-adics by Hensel's lemma. Here and below all such lifts can be taken algebraic by fixing free variables to algebraic values and using simple isolated solutions.

At this lift the total rank stays exactly 245. Indeed the last four cubics have a unit norm coefficient vector at $w^3$ for the quadratic form. It is orthogonal to every other coefficient vector in the last block. For those involving $uvw$ compare the coefficient of $uvw^4$, and for the others compare $w^3$ times the monomial in question. No products of two entries from the first block reach these terms. Consequently the last four restricted to $w=0$ span at most three dimensions. Weight four in $B_6$ on $w=0$ has 11 monomials, namely $u^5v$ and $u^2$ times the ten quartics in $v,T,x,y$ with even total $x,y$-degree. In this restriction the first four entries have only the multiplier $u^2v$ and the last four have only $u^2x,u^2y$. This gives at most ten dimensions. Together with (3) this proves the rank assertion.

Write $D=D_Y$, and let $\ell$ span the left kernel, with nonzero reduction. In particular $\ker D$ and the left kernel reduce onto the computed kernels. We use a direction $A$ with
$$
            DA=0,\qquad \ell D_A A=0,\qquad
                    \ell D_A|_{\ker D}\ne0.                            \tag{4}
$$
The script uses the vector `z` of 43 free coefficients in the kernel and verifies (4). The last inequality makes the quadric smooth there. Lift (4) by solving for one free coefficient with nonzero derivative. Write $t=\ell D_A$.

Here are the required second coefficient $B'$ and initial velocities $V$ with derivatives $V'$ along a smoothing, one column at a time,
$$
\begin{aligned}
       D B'&=-D_A A/2,             &t B'&=0,\\
       D V&=0,                     &t V&=0,\\
       D V'&=-D_A V,               &t V'&=-\ell D_{B'}V .
\end{aligned}                                                        \tag{5}
$$
The 42-dimensional space for $V$ includes all constant orthogonal changes, since those extend along the smoothing. This also follows by differentiating $Y^t M L Y=0$ for $ML$ skew and applying $\ell$ with $DA=0$. Take the 14 columns selected in `velocities` modulo those 28 changes. All computations in (5) lift with their specified reductions. Indeed $\binom{D}{t}$ has rank 246, the rows of $D$ have only the relation $\ell$, and each right side satisfies this relation by (4) or $t V=0$. Use a minor nonzero modulo 17 and fix the free variables.

For clarity, (5) comes from an **actual** smoothing. Set $Y(s)=Y+sZ(s)$ and take 245 independent rows of
$$
                 D Z+s D_Z Z/2=0,
$$
together with $\ell D_Z Z/2=0$. At $s=0,\ Z=A$ the differential in $Z$ has rank 246 by (4). Thus the equations give a smooth algebraic germ with the parameter $s$, and we can prescribe $Z'(0)=B'$ by (5), using linear functions of $s$ for free coordinates. For $s\ne0$ these equations are equivalent to the original fixed fiber equations, so $Y(s)$ is then regular near zero. For the kernel defining velocities along this germ use the 245 rows of $D_{Y(s)}$ and the row $\ell D_{Z(s)}$. They have constant full row rank near zero. Their kernel at zero and its first derivative give exactly the last two lines of (5). Thus the velocities extend with the computed derivatives. Algebraic germs over the lifted coefficient field can be considered over $\mathbb C$ by embedding the finitely generated field of definition.

## Recovering the two ordinary points

Write $X_0,X_1$ for the value and first derivative of $X$ along the smoothing, using (5). The [script](cyclic_prym_seventy.py) checks the following ranks modulo 17,
$$
\begin{aligned}
  \operatorname{rank} C(Y)&=201, &
  \operatorname{rank} X_0&=235, &
  \operatorname{rank}\begin{pmatrix}X_0&0\\X_1&X_0\end{pmatrix}&=471,\\
  \dim E(Y)&=40, & \dim (E(Y)+E(A))&=75 .
\end{aligned}
$$
These are lower bounds at the lift. Over the power series ring each nonzero diagonal entry of a Smith form contributes at most two to the rank of the doubled matrix, which represents reduction modulo $s^2$. Hence the generic rank of $X$ is at least 236. We use **no upper bound** of 235 at the lifted seed.

For general $s$ the space $E(Y(s))$ has dimension 40 and together with $E(Y)$ spans $B_4$. Indeed one can subtract the central columns and divide the differences by $s$, obtaining the columns of $E(A)$ in the limit. This is an open rank condition on a pair of points. We can therefore take both points away from zero with the required ranks, on the same irreducible component through the smoothing. This proves the assertion at the fixed member. Both regular solutions can be varied with the polynomial in $B_6$ by surjectivity. The rank conditions are open and give the same two-point conclusion for general such polynomials. For the single-component assertion one can also deform a compact path joining the points inside the regular fiber locus, by local smooth triviality along that path, and retain the open conditions at the endpoints.

## Retaining motions after displacement

Suppose we add $\epsilon T^2 H_4$, $H_4\in B_4$, to $F$, with $\epsilon^2=0$. For a given point to lift, $H_4$ must belong to $E(Y)$ by degree and rotation character, even when all cubic entries can vary freely. Thus lifting both points found here forces $H_4\in E_*$. This is an infinitesimal change of $T$ by a linear form.

The analogous test for $\epsilon T H_5$ uses $\sum Y_i B_2$ in $B_5$. It is worth looking for smaller families on which one quintic belongs to all these spaces and the trace remains nonzero. It suffices to keep one useful two-plane of actual motions on a suitable [family escaping the cubic pullbacks](cyclic-prym-cubic-locus.md). This does not require retaining all 70 classes.

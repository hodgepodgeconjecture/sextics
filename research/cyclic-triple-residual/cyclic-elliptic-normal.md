# Smooth elliptic normal sextics on the fixed member

**Result.** There are at least 18 distinct smooth genus-one curves of degree six spanning $\mathbb P^5$ on the [exact sextic](../../data/cyclic-triple-residual/instance.rec). Each is isolated and reduced in its Hilbert scheme on this member. They lift with the ambient coefficients and have nonzero restriction of $A=u^3x^3$. They form one free orbit of the order-18 diagonal group below. Isolation prevents the construction from giving the required two motions on a fixed member.

The calculation also bounds the dimension by one through **any** smooth elliptic normal reduction at five. In the sign-stable case where the sign acts freely on the curve, there is no such reduction. This does not control families whose curves degenerate or cease to span the full space at five.

The [replay](cyclic_elliptic_normal.py) reads the fixed polynomial, checks two polynomial identities over $\mathbb F_5$, checks all coefficients through precision 125 and verifies the Jacobian and the orbit. The characteristic-zero conclusions use the arguments below.

## 1. Freeing the projected cubic

For the [ratio construction](cyclic-twisted-sections.md#varying-the-ratios), allow an arbitrary smooth plane cubic as the projection of the last three coordinates. In degree three with no pole or zero, the two degree-three bundles differ by a two-torsion class. In the nontrivial case the lift is connected and étale, hence again elliptic. When both triples are bases, the two eigenspaces together give the complete degree-six system on the lift. The sign acts as translation by a nonzero point of order two. The naive count is zero-dimensional. There are nine plane cubic parameters and nine frame coefficients, against 18 coefficients in the degree-18 bundle of the equation. These equations may be dependent.

We can test a larger class by allowing **any** elliptic normal sextic, including curves permuted by the sign. Write the abstract curve and an ordered basis as
$$
       Y^2=f(X)=X^3+aX+b,\qquad S=(1,X,X^2,X^3,Y,XY)^t .
$$
The coordinates in record order $(u,v,T,x,y,w)$ are $M S$ with $M$ invertible. Indeed every degree-six line bundle can be written $\mathcal O(6O)$ after choosing an origin, and the pole orders give this basis. There is a single modulus after rescaling $X,Y$, and 35 parameters in the projective frame. The sextic equation gives 36 coefficients, using $1,\ldots,X^{18}$ and $Y,\ldots,X^{16}Y$. The frame description is locally complete near every smooth elliptic normal sextic. In a deformation the origin can still be chosen by étale division by six. Use a short Weierstrass model and normalize a nonzero coefficient by extracting a fourth or sixth root. Only finitely many choices remain, étale in characteristics zero and five. Smoothness, genus and completeness of the embedding persist on an open neighborhood.

## 2. One universal relation at five

In characteristic five the fixed sextic reduces to the Fermat equation. Its restriction to the frame is
$$
                 S^{[5]t}(M^{[5]t}M) S=0 ,
$$
where $[5]$ is entrywise fifth power. For any smooth Weierstrass curve there is exactly **one** linear relation among the 36 products $S_i^5 S_j$, up to scale. Its matrix is invertible.

Put $d=a^3+3b^2\ne0$. In the 19-dimensional space of terms even in $Y$, the first four coordinates give 16 distinct powers of $X$ missing indices $4,9,14$. The other four products give $f^3$ times $1,X,X^5,X^6$. At index 14 only the $X^5$ column contributes. After eliminating that column the coefficients at 9 and 4 determine the constant and linear multipliers from the last one, since $d\ne0$. Explicitly
$$
                         P=X^6+abX-d
$$
has $P f^3$ zero at all three missing indices. The upper four-by-four block of the relation is $K_{ij}=-[X^{5i+j}]P f^3$ for $0\le i,j\le3$. Its determinant is $-d^4$. The lower block, in order $Y,XY$, is
$$
                         \begin{pmatrix}-d&ab\\0&1\end{pmatrix}.
$$
The mixed blocks are zero. In the 17-dimensional odd space eight columns give $Y X^{5i+j}$ for $i=0,\ldots,3$ and $j=0,1$. After removing those powers, the eight columns $Y f^2 X^{5i+j}$ with $i=0,1$ and $j=0,\ldots,3$ have rank eight. Omitting the first remaining row gives determinant $a^2d$, and at $a=0$ omitting the third instead gives $b^4$.

At any solution with invertible frame, differentiating $M^{[5]t}M$ in its second factor is an isomorphism of the 36-dimensional matrix spaces. Hence the frame derivative has rank 35 with only the scale in its kernel. Cutting out scale gives an invertible minor solving for all frame variables as functions of the modulus. This bounds relative dimension by one through this entire open of smooth reduction. Also, if the six rows of a limiting matrix become dependent on a smooth abstract model, then $M^{[5]t}M$ must vanish outright by invertibility of the relation. The column span is then totally isotropic, of dimension at most three.

### The translation test

To see what happens for a free sign, use $Y^2=X^3+sX^2+X$, putting the two-torsion point at $(0,0)$. Translation is $(X,Y)\mapsto(1/X,-Y/X^2)$. On the sections multiply the pullback by $X^3$. The two bases are
$$
                 1\pm X^3,\quad X\pm X^2,\quad Y(1\mp X).
$$
The sign may exchange the roles of these bases by a choice of scalar. For each basis take the nine products of a fifth power and a section in the same basis. The resulting 18-by-18 matrix in the coefficients of $1,\ldots,X^9$ and $Y,\ldots,X^7Y$ has determinant $(s^2-4)^2$ modulo five in the replay order. Thus the invariant products admit no relation at a smooth model. An invertible sign-adapted frame would provide one, a contradiction. The free action extends as translation under smooth good reduction, since the nonzero two-torsion section stays nonzero. Even with a collapsing equivariant frame on a smooth model the two three-by-three blocks must separately have totally isotropic column spaces. Thus each block has rank at most one.

## 3. A simple lift of an orbit permuted by the sign

Now take $a=t$, $b=1$ and work over the unramified integers at five with $r^2=3$. The following is a point modulo **125**, with $t=20r$. Each pair $(i,j)$ represents $i+jr$. The six rows correspond to the six record coordinates.

~~~text
(49,22)   (49,26)   (67,109) (39,38)  (111,73) (6,119)
(32,107)  (107,107) (103,74) (55,93)  (1,115)  (1,103)
(112,105) (53,42)   (54,104) (69,78)  (14,47)  (9,73)
(64,46)   (34,80)   (1,9)    (108,23) (60,57)  (20,22)
(122,110) (74,51)   (23,18)  (11,22)  (42,33)  (97,115)
(62,119)  (15,106)  (0,56)   (34,36)  (45,87)  (1,1)
~~~

To find the seed, start at $t=0$ modulo five with an isometry of the relation in Section 2 to the diagonal form. Vary the rows by unitary reflections. Keep a frame when the first error divided by five can be removed by a frame change. At the next order allow $t$ to vary as well, solving again in the frame for each candidate digit of $t$. The displayed point makes replay independent of this search.

Fix the last entry $1+r$ to remove scale. Let $E(M,t)$ be the 36 coefficients of **seven times** the fixed polynomial on $MS$. Let $J$ be their derivative in the other 35 entries followed by $t$. The replay checks
$$
 \det M\not\equiv0\pmod5,\qquad E(M,t)\equiv0\pmod{125},\qquad
                             v_5(\det J)=1.
$$
The four-point formula used for $E_t$ is exact since reducing the sextic by the Weierstrass equation gives degree at most three in $t$. For the determinant one can use 35 unit pivots, eliminating even entries divisible by five. The last pivot is zero modulo five and nonzero modulo 25.

An [independent audit](cyclic_elliptic_normal_audit.py) expands in $X,Y$ before reducing by the Weierstrass equation and differentiates the reduction itself. For the resulting Jacobian $U+rV$ it computes the **integer** determinant of the block matrix with rows of blocks $(U,3V)$ and $(V,U)$. This is the norm of the determinant modulo 125. Its value is $25\bmod125$, confirming valuation one in the unramified quadratic extension.

For clarity, start with any integral representatives of the displayed entries and iterate the Newton correction $-J^{-1}E$. If $E$ has valuation at least $n\ge3$ in all entries, the correction has valuation at least $n-1$ by the adjugate formula. The new error has valuation at least $2n-2>n$. The Jacobian stays unchanged modulo 25, hence its determinant retains valuation one. This proves convergence to an actual solution over the unramified extension, with Jacobian invertible over the fraction field. The solution belongs to an isolated reduced point of a finite-type algebraic system over the number field. Its coordinates are therefore algebraic, so we obtain a complex curve.

The full frame and the smooth cubic persist at this lift. By the completeness of the chart in Section 1 this is a reduced isolated embedded curve on the fixed member. The same Jacobian gives an étale local lift as the ambient sextic varies, including on the [arithmetic plane](cyclic-two-parameter-simplicity.md). Such variations are horizontal. They do not supply motions on any fixed fiber.

## 4. Distinguishing the curves

Act on $(u,v,T,x,y,w)$ by
$$
        (\zeta^i,1,\zeta^j,(-1)^k,(-1)^k,\zeta^{-i}(-1)^k),
        \qquad i,j\bmod3,\quad k\bmod2 ,
$$
where $\zeta$ is a primitive cube root. Each action preserves the polynomial. The restriction matrix of the 21 quadrics to the reduced curve has rank 12. For every nonidentity element, stacking the original and translated maps gives rank strictly larger than 12. Thus the spaces of quadratic equations differ, also at the lifts by the rank bound $h^0(\mathcal O(12O))=12$. This gives 18 distinct curves. The protected numerator restricts nontrivially to each since neither coordinate vanishes identically on an integral nondegenerate curve.

The orbit avoids the obstruction from a curve fixed by the deck action on $T$. Nonzero restriction is considerably weaker than nonzero two-form trace. The latter still requires a different construction.

## Replay

~~~sh
python research/cyclic-triple-residual/cyclic_elliptic_normal.py
python research/cyclic-triple-residual/cyclic_elliptic_normal_audit.py
~~~

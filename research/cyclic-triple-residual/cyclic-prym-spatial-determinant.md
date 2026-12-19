# A determinant curve on the branch and thirteen normal trace directions

**Construction for review.** The spatial threefold $R=(T=0)$ of the [protected sextic](../../data/cyclic-triple-residual/instance.rec) has a determinant curve whose Abel–Jacobi map accounts for an entire **32-dimensional** sector of $H^3(R)$. This sector has divisor support on every smooth member of the corresponding 17-coefficient family.

On the protected fourfold one can pair the curve motion with $T=t v$ through order two. The **full alternating matrix trace** on this infinitesimal family detects every one of the thirteen spatial probes of weight $(3,0)$ below, including $u^3x^3$. At a single specified point even that last pairing is nonzero. This is in the required rotation sector. The same variation of the hyperplane is obstructed in order three for the determinant presentation. We give the obstruction space along the curve and a test for changing the ambient displacement.

These are actual algebraic motions on $R$ and infinitesimal normal motion on $X$. The latter does **not** give a surface correspondence or solve the [wave equation](cyclic-prym-wave.md#the-moving-term). The construction develops the [determinant method](cyclic-prym-determinant-pair.md) and the moving relation idea in the [off-paired proof](https://github.com/hodge-computer/sextics/blob/01e2d01b0cf5a2fba39c1446c5fc478a3decb18f/data/off-paired/solution.md) by `fqlx`. This note and the [replay](cyclic_prym_spatial_determinant.py) were prepared with OpenAI Codex assistance.

## The family on the threefold

Work over $\mathbb C$ except for the specified reduction. In the notation $(u,v,T,x,y,w)$ of the [normal bundle test](cyclic-prym-bundle-lifts.md), put
$$
 \begin{aligned}
 F&=M+T^3(T^3+L),\qquad k=5/7,\\
 M&=u^6+v^6+x^6+y^6+w^6+k(u^3vxy+u^2w^2xy+uvy^3w),\\
 L&=k(u^3+uwy+vxy).
 \end{aligned}
$$
The fourfold $X=(F=0)$ and the spatial threefold $R=(M=0)$ are smooth by reduction at five. Use the group $H=\mu_6\times\mu_3$ acting on $z=(u,v,x,y,w)$ with weights
$$
              (2,0),\ (0,0),\ (3,1),\ (3,2),\ (1,0).
$$
The second factor acts on $R$ and generally fails to preserve $X$. It is distinct from the rotation of $T$. Write $o=(3,0)$, the character of the spatial volume. Let $S=\mathbb C[z]$, $S_{n,b}$ its part of degree $n$ and weight $b$. We use $0$ for the trivial character. Then $M\in S_{6,0}$, of dimension 17. The invariant part of $H^{3,0}(R)$ vanishes since $S_{1,o}=0$. The invariant $H^{2,1}$ corresponds by residues to degree seven of weight $o$ in the Jacobian quotient. Its dimension is 16, by the equivariant regular sequence of partials, or by counting exponents at most four at Fermat.

Consider presentations
$$
         M=\det N+h i,\qquad
         N=\begin{pmatrix} a_0&b_1&c_2\\ b_2&c_0&a_1\\ c_1&a_2&b_0\end{pmatrix}.
                                                                  \tag{1}
$$
The $a,b,c$ entries are quadrics in the spans of $(v^2,xy),(w^2,uv),(u^2)$ respectively. The two cubics $h,i$ are in $S_{3,o}$ with basis $uvw,x^3,y^3,w^3$. This gives 23 parameters. Here is a point modulo 13:
$$
 \begin{aligned}
 a_j&=-v^2-Z_j xy,\qquad b_j=-w^2-B_j uv,\qquad c_j=-C_j u^2,\\
 Z&=(4,12,10),\qquad B=(2,6,5),\qquad C=(3,2,11),\\
 h&=x^3+4 y^3+6uvw,\qquad i=x^3+10 y^3-6uvw .
 \end{aligned}
$$
The determinant has the three positive terms $a_j b_j c_j$ and three negative products of each letter separately. This gives a way of finding the seed. Take $h=x^3+r y^3+d uvw$ and $i=x^3+r^{-1}y^3-d uvw$ with $d(r^{-1}-r)=k$. Take the three $Z_j$ to be the roots of $Z^3=-(r+r^{-1})$ and $\prod C_j=1$. Matching the remaining terms gives
$$
 \sum B_j=0,\quad
 \sum C_j=\sum_{j<l}B_j B_l-d^2,\quad
 \sum C_j B_j=\prod B_j,\quad
 \sum C_j Z_j=\sum C_j B_j Z_j=-k .
$$

Order the nine entries by rows, then $h,i$, and use descending lexicographic order in $z$ within each slot. Freeze the coefficients of $v^2$ in $a_0,a_1$, of $w^2$ in $b_1,b_2$ and of $x^3$ in $h$. Vary the $y^3$ coefficient in $h$ by adding the local parameter $s$. The other 17 columns give a Jacobian determinant of 10 modulo 13. With the six specified coefficients at integral representatives at $s=0$, Hensel lifting gives an algebraic point above the exact $M$. Indeed the square system has an isolated simple point in the lift. Over characteristic zero we obtain an ordinary algebraic curve near this point by the same minor. Work on its component and use its smooth projective model $C$.

The four independent row and column scalings preserving the determinant, together with inverse scaling of $h,i$, account for the five frozen coefficients. For example the four specified positions in $N$ join all but one vertex in the bipartite row and column graph as a tree. The zero total weight condition fixes the last one up to the ineffective joint scaling. In particular the curve derivative is independent of these five directions.

## What the curve detects

Let $I=(I_2(N),h,i)$, where $I_2$ denotes the two-row minors, and put $A=S/I$. These depend on the point of $C$. Write $J_M$ for the five partials ideal. It lies in $I$. Take the graded tensor sum $D$ of the matrix factorizations $(N,\operatorname{adj}N)$ and $(h,i)$ with the first entry in each pair the upper block. Define $P$ by
$$
        \operatorname{str}((dD)^6)=dz_1\wedge\cdots\wedge dz_5\wedge P .
$$
It is a polynomial one-form on the open of the curve, of spatial degree 13 and weight $o$. Indeed up to a nonzero factor the left side is
$$
        \operatorname{tr}(dN\,d(\operatorname{adj}N)\,dN\,d(\operatorname{adj}N))
                              \wedge dh\wedge di .                     \tag{2}
$$
Products of forms here are exterior products. The determinant factor takes four derivatives and the cubic pair takes two, since an odd number or no derivatives in either factor gives zero supertrace and the cubic pair uses only two forms. The weights also follow from the row and column weights of $N$.

We will use the following test for $Q\in S_{7,o}$ at ordinary points on a neighborhood of the lift:
$$
           QP=0\bmod J_M
                  \quad\Longleftrightarrow\quad Q=0 \text{ in } A_{7,o}.
                                                                    \tag{3}
$$

Here are details. Use the [Gulliksen–Negård complex and homotopies](cyclic-prym-determinant-pair.md#a-complex-and-its-homotopies) with $N$ in place of the matrix there. Tensor with the two-slot Koszul complex on $(i,h)$, with the usual signs. The resulting $K$ has length six, $H_0=A$ and shifts $0,4,6,8,12$ on the matrix part and $0,3,6$ on the Koszul part. Each generator mapping to a polynomial has the weight of that polynomial. The top shift is 18 and its character is trivial. For any variation the degree-raising operator $L$ in the cited formula, plus exterior multiplication by the cubic variation, has anticommutator with the differential equal to the variation of $\det N+h i$. Thus $J_M$ kills homology. Since $M$ is smooth projectively, all homology has finite length. It follows that $H_j=0$ for $j>1$. Indeed descending from the top, $K_j/\partial K_{j+1}$ has a free resolution of length at most $6-j$ once the higher homology vanishes. It has positive depth for $j>1$.

The curve derivative gives a nonzero class $b=L_s(1)$ in $(H_1)_{6,0}$. Boundaries in this bidegree are precisely the two traceless constant matrix actions of weight zero, hence diagonal, and the scaling of the cubic pair. The other degree-two terms have shifts at least seven. The five freezing conditions and the nonzero derivative in the sixth slot prove the assertion. The dimension is exactly one by $23-17-5=1$.

For clarity, $H_1$ is dual to $A$ with complementary degrees adding to 13 and characters adding to $o$. Indeed the complex is self-dual up to the top shift. Pair the two matrix spaces by trace and the middle pair by the difference of trace pairings. These pair $d_1$ with $d_4$ and $d_2$ with $d_3$ in the linked complex by cyclicity. The weights pair oppositely, and Koszul duality gives the other factor. In $H^5(\operatorname{Hom}_S(K,S))$ only $\operatorname{Ext}^5_S(A,S)$ contributes, since finite length modules have Ext only in degree five against $S$. The self-duality identifies this with $H_1$ shifted by 18. Graded local duality with the canonical module generated by the five-volume of degree five and weight $o$ gives the indicated perfect pairing, compatible with multiplication by $S$. Thus $Q b$ is zero exactly for the right side of (3).

Apply the five spatial homotopies to $Q b$ successively, at each step reducing modulo the next partial of $M$. As in the [regular sequence argument](cyclic-prym-determinant-pair.md#detection-by-a-regular-sequence), the connecting homomorphism takes each new cycle back to the preceding one. This detects nonvanishing in the last term modulo $J_M$. The six operators anticommute on homology after reduction. The second derivative of the adjugate supplies the first null homotopy for each anticommutator on $1$ and the higher lifts use $H_j=0$ for $j>1$. Hence alternating the six operators changes the result by a nonzero scalar. The four matrix and two Koszul operators then give exactly (2) up to a nonzero factor by the [alternating trace calculation](cyclic-prym-determinant-pair.md#identifying-the-alternating-sum). This proves (3).

## The rank calculation and algebraic image

For each $(n,b)$ in the next table take $J_{n,b}$ with columns the nine cofactors and $i,h$ multiplied by every monomial giving the prescribed degree and weight. Its cokernel is $A_{n,b}$. Compute the curve modulo $s^{16}$ by the same 17-column inverse at each coefficient. For a fixed maximal minor of $J_{n,b}$ at the lift, normalize left kernel rows by the identity on the remaining row positions. Stack their coefficients at orders zero through fifteen. The [replay](cyclic_prym_spatial_determinant.py) gives the following ranks modulo 13.

| $n$ | $b$ | size | rank at zero | stacked rank |
|---:|---:|---:|---:|---:|
|7|$(3,0)$|$20$ by $31$|19|16|
|6|$(3,0)$|$13$ by $12$|12|13|
|6|$(0,1)$|$12$ by $10$|10|11|
|6|$(0,2)$|$12$ by $10$|10|11|

The first rank 19 persists by the duality and dimension of $(H_1)_{6,0}$ just proved. The others have full column rank. Thus the same normalizations and Taylor coefficients lift, and the stacked ranks are lower bounds in characteristic zero. This uses power series coefficients, with no division by factorials in the residue field. In each row the lower bound is sharp since every quotient annihilates the fixed Jacobian ideal and the corresponding Jacobian dimensions are $16,13,11,11$. In particular the common kernel on the first row is exactly $(J_M)_{7,o}$. Restricting that row to probes divisible by $v$ gives rank 13 already in the replay. At the center the normalized evaluation on $u^3v x^3$ is 10. As an independent check the replay forms (2) directly at the reduced point and multiplies by $u^3v x^3$. Appending that column to the degree-20 weight-zero Jacobian multiples raises the rank from 613 to 614.

To see the geometric meaning of the first row, the reduction of $P$ in the Jacobian quotient represents, up to a nonzero factor, the component of the second Chern character of the cokernel of the upper block in $H^{1,2}(R)\otimes H^{1,0}(C)$. We detail the dimension change from the [matrix trace proof](cyclic-prym-matrix-trace.md#identifying-the-supported-class). The regularity argument there uses six successive free covers here over the regular local base ring of dimension six, with one base derivative and five spatial derivatives. It extends $P$ modulo the partials over $C$. Off $M=0$ let $g=U^{-1}dU$ for the upper block $U$. Directly expanding with the lower block $M U^{-1}$ gives
$$
           \frac{\operatorname{str}((dD)^6)}{M^3}
                 =-6\,\frac{dM}{M}\wedge\operatorname{tr}(g^5).
$$
In contracting with the Euler field the [graded correction](cyclic-prym-determinant-pair.md#why-the-trace-gives-support) is exact, using $\iota_{\rm Euler}\operatorname{tr}(g^5)=5d\operatorname{tr}((U^{-1}A_0 U+B_0)g^3)$ for scaling $U(tz)=t^{A_0}U(z)t^{-B_0}$. The spatial fraction has pole order three. The circle calculation for residue now gives five positions for the vertical derivative and constant coefficient six in $(\zeta-1)^2(1-\zeta^{-1})^2$, giving the second Chern character up to a nonzero scalar. Pullback to the punctured cone has zero kernel on $H^3(R)$ by $H^1(R)=0$. A holomorphic one-form on $C$ is detected on the open by localization, and the bundle over the open can be extended as a coherent sheaf on $R\times C$.

By (3), the table and the perfect residue pairing, this correspondence from the curve surjects after projection onto the invariant $H^{1,2}$. The projection is algebraic by averaging. Complex conjugation gives the other half, proving the assertion on $H^3(R)^H$.

The same ranks hold near this member in $S_{6,0}$ by the invertible minor, the finite jet tests and openness. Here is one way to specialize the supported projector to any smooth member of that space. Over a dense open and after finite base change one can take the smooth projective curves and correspondences algebraically, by taking a component of the sliced family, normalizing and spreading from the geometric generic point. Write $B$ for the resulting projected cohomology map from $H^1(C)(-1)$. Then $BB^t$ is invertible on the invariant part in degree three, by the polarizations on the two Hodge types and surjectivity. The sign of the adjoint is immaterial. A polynomial with zero constant term in $BB^t$ gives the identity there and zero on the orthogonal complement, by Cayley–Hamilton. The correspondences giving it are supported on $D\times D$ for some proper closed subset $D$ of the threefold, by projecting the codimension-two cycles on the product with a curve. Only the action on $H^3$ is required. Specialize over a curve with general point in this open and special point the desired smooth member, taking finite base change as necessary. Taking closures over a discrete valuation ring and specializing preserves the cohomological action by compatibility of cycle class with specialization in the smooth proper family. The closure of the generic support is flat over the discrete valuation ring and its fiber still has dimension at most two. This proves divisor support of the invariant sector throughout the smooth family.

## The normal trace on the fourfold

Append one more graded tensor factor with entries
$$
           f=T-t v,\qquad g=(T^2+t v T+t^2 v^2)(T^3+L).
$$
This gives $F$ modulo $t^3$. At $t=0$ take the two derivatives in $s,t$ and the six spatial derivatives on the cone of the fourfold. In the eightfold supertrace, the new pair again takes exactly two derivatives. Since the old factors are independent of $T,t$, it contributes
$$
                 (df\wedge dg)(\partial_T,\partial_t)
                          =3 vT(2T^3+L) .
$$
Thus the full trace, omitting a common nonzero constant and the normal differential, is
$$
                         v T(2T^3+L)P .                            \tag{4}
$$
In particular all contractions of the matrix factors have been included.

Multiplication by $T(2T^3+L)$ embeds $S/J_M$ into the Jacobian quotient for $F$, with a degree shift of four. Indeed first divide by the five spatial partials $F_{z_i}$. In that ring $T$ and $T(2T^3+L)$ are non-zero-divisors since their product $F_T/3$ is, by smoothness and regularity of the six partials. Reduction modulo $T$ gives $S/J_M$ and cancellation gives the embedding. Consequently (4) pairs with the thirteen probes of $S_{6,o}$ with rank thirteen as $s$ varies. Each probe on $X$ has first weight three and $T$ exponent zero, so this tests the [protected rotation pair](cyclic-prym-cubic-locus.md#the-three-summands-on-the-line). This argument computes the infinitesimal matrix expression. It does not pass a class on a nonreduced parameter scheme to the cohomology of a projective surface.

### What would continue the motion

Restrict to $T=t v$. To third order one has to present
$$
                      M+t^3 v^3 L \pmod {t^4}
$$
on the threefold. Allow the entire matrix and cubic pair to vary, retaining just the first of the two symmetries. With the five scaling conditions fixed, the only infinitesimal freedom is the curve parameter, by the table and the invertible minor. This also gives the only lifts of the central presentation through order two up to changes of scale. In fact the shifts $(0,1),(0,2)$ have injective differentials, so these coefficients vanish at each of the first two steps and the remaining system is solved uniquely once the curve parameter is specified. Thus one can subtract the exact curve with that varying parameter. At order three the obstruction is the class of $v^3 L$ in $A_{6,(0,2)}$, the weight-zero part being automatically soluble. At the indicated center the normalized coordinates of $v^3uwy$ there are $(4,11)$ modulo 13. This prevents the lift at the characteristic-zero point as well. The same first nonzero error occurs at order $3m$ after a ramification of order $m$.

More generally a fixed spatial displacement $U$ of weight $(0,1)$ or $(0,2)$ lifts to first order along a dense open of the determinant curve if and only if it is a coordinate derivative in the Jacobian ideal. This follows from the last two stacked ranks. The criterion concerns a **common** change along this curve. It does not rule out changing the underlying family, using other normal endomorphisms, or varying the displacement with the point. The objective is a surface of actual motions still detected by the protected probes.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_spatial_determinant.py
~~~

Use Python 3.10 or later, NumPy and python-flint 0.9. Expect the slice determinant 10, the four rows above and the direct degree-20 ranks $613,614$. The geometric arguments, in particular the passage to the projective curve and specialization, require mathematical review.

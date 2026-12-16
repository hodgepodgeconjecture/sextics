# Lowering the exponent of the triple-cover coordinate

**Result for review.** All complementary coordinate triples on the [fixed sextic](../../data/cyclic-triple-residual/instance.rec) fail the two-endpoint test, in every degree and for arbitrary endpoint orders. More generally it works for both triples of the [two-curve test](cyclic-prym-two-curves.md) whenever their ideals are rotation-stable, allowing nonlinear equations. It uses a polynomial operator lowering the $T$ exponent by two. One can also test unstable ideals by intersections with their rotations or by restriction modulo $T^2$.

Use the polynomial ring $S$ in $u,v,T,x,y,w$, $R=S/(F)$, and
$$
 F=Z^2+L Z+M,\qquad Z=T^3,\qquad
 L=\tfrac57(u^3+uyw+vxy),\qquad G=2T^3+L .
$$
Thus $M$ is independent of $T$ and $F_T=3T^2 G$. Write $\sigma_\rho P=P(u,v,\rho T,x,y,w)$ for a nontrivial cube root $\rho$. These are **pullbacks**. A stable ideal is one preserved by this rotation. We use $\mathcal I^a=(1)$ when $a\le0$. This note and its [replay](cyclic_prym_rotation.py) were prepared with OpenAI Codex assistance.

## 1. A polynomial operator and the labels

For a quadratic $B$ put
$$
   \delta_{\rho,B}P=
       \frac{B}{3T^2}\left(T\partial_T P-
                         \frac{\sigma_\rho P-P}{\rho-1}\right).
$$
This is a degree-preserving linear operator on **polynomials**. The bracket on $T^n$ multiplies it by $n-(\rho^n-1)/(\rho-1)$, zero at $n=0,1$. Since $F$ is invariant,
$$
           \delta_{\rho,B}(FC)=F\delta_{\rho,B} C+T B G\, C .         \tag{1}
$$
In particular the difference uses just one of the two rotations.

A useful space of cubic multipliers is
$$
 \mathcal H=\langle uvw,\ uTw,\ v^2x,\ v^2y,\ vTx,\ vTy,\
                         x^3,\ x^2y,\ xy^2,\ y^3,\ w^3\rangle .
$$
The eleven classes of $H G$ for this basis of $H\in\mathcal H$ are independent in the protected space $V^{3,1}$. Indeed these are the cubic monomials of polynomial weights $(0,0,1),(1,0,1)$ in the [diagonal convention](cyclic-prym-single.md#removing-the-other-characters). At five the products reduce to distinct box monomials times two, and the gradient regular-sequence argument there lifts the rank. For an arbitrary cubic $H$ the protected projection of $H G$ is nonzero exactly when some coefficient in this list is nonzero. In particular for $H=TB$ this tests the three coefficients of $uw,vx,vy$ in $B$.

## 2. Stable graded ideals

For **every homogeneous stable ideal** $I\subset S$,
$$
                      \delta_{\rho,B}(I^a)\subset I^{a-2}.           \tag{2}
$$
Indeed decompose each factor into rotation eigenvectors, which stay in $I$ by the character projections. A product of $a$ factors has the form
$$
                   \prod_j T^{h_j}P_j(T^3),\qquad h_j\in\{0,1,2\},
$$
suppressing the other coordinates. The product rule for the derivative gives terms differentiating one $P_j$ with coefficient $TB$, keeping the other factors. The remaining term is a scalar times
$B T^{\sum h_j-2}\prod P_j$. It is zero when $\sum h_j<2$, and otherwise all but at most two of the original factors can be retained. This proves (2).

The same inclusion holds for the saturations of these powers by the irrelevant ideal. Multiply by a sufficiently high power of each coordinate other than $T$, which commutes with the operator. For $T$ take the power $T^{3m}$, for which the extra term is $mB T^{3m-2}P$ on a polynomial $P$. It belongs to $I^a$ for $m$ large if $P$ was in the saturation. One may also use (2) termwise in sums and intersections, with different exponents.

For a radical stable ideal one may use its symbolic powers, the intersections of the symbolic powers at its minimal primes. At a minimal prime not containing $T$, the numerator in (2) belongs even to the symbolic power of order $a-1$. Indeed the rotation permutes the primes, and differentiating lowers symbolic order by at most one by the localized product rule. Division by $T^2$ is harmless there. A prime containing $T$ has the form $(T,\mathfrak p)$ for a prime of the other-variable ring. Membership in its symbolic power of order $a$ means that the coefficient of $T^j$ belongs to $\mathfrak p^{(a-j)}$, as seen by localizing the other-variable ring at $\mathfrak p$ and using the primary power of the resulting maximal ideal $(T,\mathfrak p)$. The coefficient formula for $\delta_{\rho,B}$ gives the result there.

Consequently if $I,J$ are stable and $FC\in I^a+J^b$, then
$$
                TBG\, C\in I^{a-2}+J^{b-2}+(F)                      \tag{3}
$$
for every $B$. The algebraic statement includes the indicated saturated and symbolic versions. To conclude failure of a test for the **fixed label $A$** from (3), the all-label input in Section 3 is essential.

## 3. The two endpoint curves

Use the hypotheses and notation of the [two-curve test](cyclic-prym-two-curves.md), including the regular sequence and smooth integral curves. Write $I_X,J_X$ for the images of $I,J$ in $R$. Take homogeneous $FC=P+Q$ of degree $d$ with $P\in I^a$, $Q\in J^b$ and $a,b\ge3$. The divisor equation on $X$ is $D=P|_X=-Q|_X$. The endpoint test for a sextic $U$ is failure of
$$
                     U C\in I^{a-2}+J^{b-2}+(F).                     \tag{4}
$$
By the [pairing on the original powers](cyclic-prym-two-curves.md#the-obstruction-on-the-original-powers), failure for $A$ forces failure for **every** nonzero protected direction on this same pair. This includes all multiplicities in the divisor. If the ideals are stable, (3) with $B=vx$ precludes this failure. For the complementary coordinate triples the plane sections are Fermat or have just the additional term $(5/7)u^3 T^3$. Their smoothness follows, for instance, from smooth reduction at five.

## 4. Unstable ideals and cancellation of rotated values

Here is a criterion which only requires regularity of $T$ on the indicated quotients. For a presentation $FC=P+Q$ as above, set
$$
    K_I=I_X^{a-2},\qquad K_J=J_X^{b-2},\qquad N=K_I\cap K_J .
$$
Use $D=P|_X$ as an element of $R$. Suppose $K_I,K_J$ are saturated with respect to $T$, meaning $(K:T)=K$. This holds for the plane sections above whenever neither curve lies in $T=0$. The statements with these hypotheses also work for arbitrary homogeneous ideals in (4).

For any cubic $H$ the exact criterion is
$$
        HG\, C\in I^{a-2}+J^{b-2}+(F)
             \quad\Longleftrightarrow\quad
        H\,\partial_T P\in N+(T^2)\quad\text{in }R .                 \tag{5}
$$
Indeed in $R$, $H\,\partial_T P$ vanishes modulo $K_I$ and equals $3T^2 HG\, C$ modulo $K_J$. Membership on the right means that $H\,\partial_T P$ agrees with $3T^2 L'$ on both powers for one degree-$d$ polynomial $L'$. Cancelling $T^2$ on both gives (4), and multiplication recovers the converse.

In particular take two quadratics $B_\rho$, one for each nontrivial cube root, and put
$$
             B=\sum_{\rho\ne1} B_\rho,\qquad
             W_B=\sum_{\rho\ne1}\frac{B_\rho}{\rho-1}\sigma_\rho D .
$$
Then
$$
       TBG\, C\in I^{a-2}+J^{b-2}+(F)
                \quad\Longleftrightarrow\quad W_B\in N+(T^2).        \tag{6}
$$
In fact $W_B\equiv BT\,\partial_T P$ modulo $N+(T^2)$ by Taylor expansion, since $D\in N$. The right side allows cancellation between rotated values. It suffices that $D$ belong to $N\cap\sigma_\rho^{-1}N$ for **one** rotation, taking just its $B_\rho=vx$. More generally if $D$ belongs to each rotated ideal with order less than the original order by at most two, then the same choice works. The condition uses the divisor on $X$, independently of the ambient splitting of $FC$.

One may have a stable endpoint containing $T$, where this cancellation of $T^2$ is unavailable. Take $I$ stable there and assume $K_J$ is $T$-saturated. For the operators in (6), $H_0=\sum_\rho\delta_{\rho,B_\rho}P$ belongs to $K_I$ on $X$ by (2). The left side of (6) is then equivalent to
$$
                             W_B\in K_J+T^2 K_I .
$$
Indeed $3T^2(H_0-TBG\, C)\equiv-W_B\bmod K_J$ by applying the operators to $Q$. A correction of $H_0$ by an element of $K_I$ interpolates exactly when the last membership holds, using regularity just on the second power. The roles reverse in the same way. If neither saturation nor stability is available, (1) and the explicit polynomial operators still apply to decompositions satisfying the separate lowered ideal conditions. Division by $T^2$ in a quotient where it is a zero divisor would not justify (5).

### Integral surface centers

There is a direct version on any integral center $S'\subset X$ of the [center test](cyclic-prym-adjoint.md#2-starting-from-a-center) not contained in $T=0$. Suppose $\nabla P|_{S'}=\lambda\nabla F|_{S'}$. Let $N\subset R$ be the ideal of $S'$ and use $D=P|_X$. Then $HG\lambda$ interpolates on $S'$ precisely when $H\partial_T P\in N+(T^2)$, now by $H\partial_T P=3T^2 HG\lambda$ on the center. Formula (6) has the same interpretation with $TBG\lambda$. In particular a single rotation of $D$ vanishing on the entire center rules out success there. For any successful center, no hyperplane contains it by the [center Hilbert bounds](cyclic-prym-rigid.md#a-unique-divisor-at-a-successful-center), so this regularity hypothesis is automatic. Moreover neither the center nor its unique prime double divisor can be rotation-stable. Stability of the center would force stability of the divisor by uniqueness.

Thus in each of the exact tests (5) the eleven cubic multipliers must be independent after multiplication by $\partial_T P$ in $R/(N,T^2)$ if the corresponding endpoint test or integral center is successful. In (6) any relation must have zero coefficients of $uw,vx,vy$ in the **sum** of its two quadratics, by the zero-projection description of interpolation kernels in the intermediate pairing theorem.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_rotation.py
~~~

Use Python 3.10 or later with SymPy. The replay checks the polynomial identity and the endpoint-order loss with both rotations, enumerates the cubic labels and checks the cancellation formula. The proofs of the geometric implications require mathematical review. No successful support or Lean certificate is asserted.

# Endomorphisms after arbitrary finite local extension

**Result for review.** In the [fixed protected pair](cyclic-prym-fixed.md) of dimension 372 put $p=37$, and let $V_p$ denote its $p$-adic étale realization. For **every** finite extension $L/\mathbb Q_p$,
$$
 \boxed{\qquad
     \operatorname{End}_{G_L}(V_p)=
                  \mathbb Q_p\,\pi_-\oplus\mathbb Q_p\,\pi_+ .
       \qquad}                                                        \tag{1}
$$
Here $G_L$ is the absolute Galois group and $\pi_\pm$ are the two sign projectors on the pair. In particular the rational endomorphism algebra given by [finite expressions from algebraic correspondences and cohomological inverses](cyclic-prym-middle.md#algebraic-images-at-the-fixed-member) on the protected Betti space is **exactly $\mathbb Q(\omega)$**, with $\omega$ a primitive cube root of unity acting by the rotation of $T$.

This constrains maps that might give a certificate. It does not establish irreducibility of the local representation, nor does it classify Hodge endomorphisms without a comparison-compatible construction. The proof uses two small sets of rectangular matrices from the [middle Frobenius calculation](cyclic-prym-middle.md#the-divided-matrices). The [replay](cyclic_prym_centralizer.py) independently checks every coefficient used in those matrices.

## A semilinear commutation test

Use the crystalline and de Rham comparisons in the [first-slope proof](cyclic-prym-fixed.md#from-first-slopes-to-2). The representation has good reduction and is crystalline. Over $L$ its filtered Frobenius space is obtained from the one over $\mathbb Q_p$ by extending to the maximal unramified subextension $L_0$, with Frobenius acting on scalars by $\sigma$, the unramified Frobenius. The filtration is compared over $L$. This base change follows also from the crystalline comparison over $\mathbb Q_p$ by taking $G_L$ invariants, since the crystalline period ring has invariants $L_0$. The comparison is faithful on maps. A Galois-equivariant endomorphism therefore gives an $L_0$-linear matrix preserving the filtration and commuting with semilinear Frobenius. The filtration comes from $\mathbb Q_p$, so the corresponding matrix blocks already vanish over $L_0$.

Take the integral lattice of the [middle calculation](cyclic-prym-middle.md) extended to the integers of $L_0$. We may first multiply an endomorphism by a power of $p$ to preserve this lattice. Work in adapted row coordinates ordered by Hodge steps $1,2,3$, and within each step by signs $-,+$. Divide Frobenius rows in step $i$ by $p^i$, then reduce modulo $p$. The divisibility needed here is proved in the middle calculation. Write the resulting matrix as
$$
                \begin{pmatrix}
                   A & C & *\\
                   B & G & *\\
                   * & * & *
                 \end{pmatrix},
             \qquad D=G-BA^{-1}C .
$$
The blocks $A,B,D$ are exactly the direct sums of the matrices in [equation (3)](cyclic-prym-middle.md#the-divided-matrices). Indeed the first two row blocks project modulo the third step to the rows $U,R$ there. Multiplication by $M$ reads their first coordinates, and subtracting $BA^{-1}U$ from $R$ cancels them. All these blocks are over $\mathbb F_p$. Both $A$ and $D$ are invertible.

Write the reduced integral endomorphism, now over the residue field of $L_0$, as
$$
                     \begin{pmatrix}
                     X & N & P\\
                     0 & Y & Q\\
                     0 & 0 & Z
                     \end{pmatrix}.
$$
Here the letters are local matrix notation. In the commutation equation the endomorphism on the left of the Frobenius matrix has its coefficients acted on by $\sigma$. Dividing the respective row blocks by $p^i$ before reducing suppresses contributions from the higher input steps on that left side. Therefore
$$
 \begin{aligned}
         \sigma(X)A&=AX, & \sigma(X)C&=AN+CY,\\
         \sigma(Y)B&=BX, & \sigma(Y)G&=BN+GY .
 \end{aligned}
$$
In particular $\sigma(Y)D=DY$. Since $A,B,D$ are fixed by $\sigma$, iteration gives
$$
       \boxed{\quad \sigma(Y) C_j=C_j X,\qquad
                           C_j=D^j B A^{-j},\qquad j\ge0 .\quad}      \tag{2}
$$
Indeed $\sigma(Y)D^j=D^j\sigma^{1-j}(Y)$ and $\sigma^{-j}(X)=A^{-j} X A^j$. This removes the unknown residue-field degree from the test.

## Four linear ranks

For signs $h,k$ in that order, write $a_-=41,a_+=26$. Put $m=4$ for $k=-$ and $m=6$ for $k=+$. Denote by $C_{k,j}$ the corresponding $119$-by-$a_k$ block of $C_j$. Concatenate the first $m$ such matrices,
$$
                     T_k=[C_{k,0},\ldots,C_{k,m-1}].
$$
Both concatenations have rank 119 by the [successive block ranks](cyclic-prym-middle.md#algebraic-images-at-the-fixed-member), since each block was only multiplied by an invertible matrix on the right. Take 24 independent column relations in $T_k$ and stack their coefficient blocks $K_0,\ldots,K_{m-1}$, each of size $a_k$ by 24. By (2) the $a_h$-by-$a_k$ block $X_{hk}$ must satisfy
$$
                    \sum_{j=0}^{m-1} C_{h,j} X_{hk} K_j=0 .          \tag{3}
$$

| $h$ | $k$ | Entries of $X_{hk}$ | Rank of the equations used |
|---|---|---:|---:|
| $-$ | $-$ | 1681 | 1680 |
| $-$ | $+$ | 1066 | 1066 |
| $+$ | $-$ | 1066 | 1066 |
| $+$ | $+$ | 676 | 675 |

These ranks hold over every extension of the residue field. The replay checks the relations before using them and checks the same-sign identity solutions. Thus $X$ is scalar on each sign, with both off-sign blocks zero. The equations for $A$ force the two scalars into $\mathbb F_p$. Since $T_k$ has full row rank, (2) now gives exactly the same scalars on $Y$.

### The last step and the lattice

Take the adjoint under the cup product. This preserves the lattice, commutes with semilinear Frobenius and preserves the Hodge filtration. In detail, the pairing of the two signs is perfect integrally, and the graded pairings of steps $i,4-i$ are perfect. This follows by reduction and Serre duality on the opposite characters, using the [freeness and Hodge degeneration](cyclic-prym-fixed.md#good-reduction-and-the-first-graded-piece) on these signs and compatibility with cup product. Higher total steps pair to zero. Frobenius scales the pairing by $p^4$ with the same action of $\sigma$ on scalars. Thus the adjoint has the stated properties. Its middle block is adjoint to $Y$, so it has the same two scalars with signs exchanged. Apply the conclusion for the first two steps to the adjoint. Its first block is adjoint to $Z$, forcing $Z$ to have the original scalars.

Subtract those scalars times the sign projections. The diagonal blocks of the reduction now vanish. The first commutation equations imply $AN=0$, so $N=0$. The last columns of the first two divided row blocks then give
$$
                 AP+CQ=0,\qquad BP+GQ=0 .
$$
The invertible Schur complement $D$ and $A$ give $P=Q=0$.

Both sign projectors preserve the lattice since $p=1\bmod 6$ and $18$ is invertible. Subtract integer lifts of the two scalars times these projectors from the original integral map and divide by $p$. This is still integral, since $p$ is a uniformizer of $L_0$. The argument repeats. Completeness proves that the original map is a combination with coefficients in $\mathbb Z_p$ before undoing the initial scaling. Conversely both sign projections act on étale cohomology over $\mathbb Q_p$, since the diagonal groups and the character values are defined there. This proves (1).

For the rational consequence take any finite set of the indicated Betti endomorphisms. Spread the defining diagram and specialize over a number field preserving their action, as in the [middle proof](cyclic-prym-middle.md#algebraic-images-at-the-fixed-member). Complete at a place over 37. Comparison identifies the maps after scalar extension with local Galois-equivariant endomorphisms over a common finite extension. Rationally independent maps stay independent. Thus their rational span has dimension at most two. The rotation and the identity already give the quadratic field claimed above.

## Removing every other character at the same prime

**Consequence for review.** For every constructed rational Hodge subspace $W\subset H^4(X)$ as in the [middle proof](cyclic-prym-middle.md#algebraic-images-at-the-fixed-member), either $\pi_V W=0$ or
$$
                                  V\subset W .                       \tag{4}
$$
In particular a single contributing divisor supports the **whole** 372-dimensional pair, including the middle classes. This gives a second proof of the [single-support theorem](cyclic-prym-single.md), using just one good prime for the arithmetic.

First, any constructed subspace of $V$ has a constructed projector. Cup product polarizes primitive cohomology, so its restriction to a rational Hodge subspace here is nondegenerate. The orthogonal complement is available by duality and kernels, and we can invert the addition isomorphism from the direct sum. By (1) and its rational consequence there is no nontrivial idempotent. Thus a constructed subspace of $V$ is zero or $V$. This proof uses the matrices from the middle calculation, independently of its arguments with other primes.

Assume $\pi_V W\ne0$. The projection $W\to V$ is surjective and has a constructed right inverse. Indeed cut down to the orthogonal complement of its kernel in $W$ for a polarization on $H^4(X)$. Such a polarization uses only cup product and the Lefschetz decomposition, since the only nonprimitive summand is the line spanned by the square of the hyperplane class. Equivalently this line and the primitive part are orthogonal and have the same polarization sign in degree four. Every constructed map $V\to H^4(X)$ is zero or injective, by applying the projector argument to its kernel.

The [rational character sectors](cyclic-prym-single.md#removing-the-other-characters) besides $V$ have dimensions
$$
                    93,97,156,176,330,332,336,338,376
$$
including the ambient line in the first. Count box monomials in degrees $0,6,12,18,24$ with the volume shift, grouping inverse characters together. The replay does this directly. Thus the right inverse can have a nonzero component outside $V$ only in the last sector $O$, on which the parity involution acts by $-1$.

### A possible twist

Suppose $b\colon V\to O$ is a nonzero constructed map. All such maps have the same image. Indeed their images have dimension 372 in dimension 376 and their intersection pulls back to a nonzero constructed subspace of $V$. Consequently they differ by right composition with an element of $E^\times$ for $E=\mathbb Q(\omega)$. In particular the image is stable under rotation of $T$. Its action there, transported by $b$, is one of the two primitive cube roots in $E$. On type $(3,1)$ the sign dimensions in $O$ are also $41,26$ in that order, so these spaces are filled and the action cannot invert the signs. Thus $b$ preserves signs.

Spread and specialize as above. Take a common finite Galois field of definition for the diagram and the group actions, and a place over 37. For $\tau$ in the local absolute Galois group, the conjugate diagram again gives a rational constructed Betti map, and in the étale realization it gives $\tau b\tau^{-1}$. Thus
$$
                            \tau b\tau^{-1}=b\,c_\tau
                               \qquad (c_\tau\in E^\times).
$$
This uses the entire conjugate diagram, including the inverses, and compatibility of comparison with the algebraic maps. Since rotation of $T$ is defined over $\mathbb Q_{37}$, the local group acts trivially on $E$. The $c_\tau$ give a homomorphism with finite image. The only roots of unity in $E$ have order dividing six.

Pass to a finite Galois local extension $L$ over which the map is defined. Its crystalline matrix over $L_0$ intertwines semilinear Frobenius. It is fixed coefficientwise by $\sigma^6$. Indeed the comparison over $L_0$ is scalar extension on domain and codomain, equivariant for the Galois action on the map and on the coefficients. Take the sixth power of a lift of $\sigma$ to the local Galois group and use $c_\tau^6=1$. Hence the matrix also intertwines the sixth powers of the original **linear** Frobenii on $V^+$ and $O^+$. The matrix is injective by comparison.

### Two determinants

Neither positive sign has a step zero. For $V^+$ the reduction of $\varphi/p$ has exactly 26 nonzero eigenvalues with product 1. For $O^+$ the corresponding number is also 26 but the product is **14 modulo 37**. To check the second calculation use [the first-step formula](cyclic-prym-fixed.md#the-divided-frobenius-formula) with the 27 degree-six indices
$$
       m_T=1\bmod3,\quad m_u+2m_w=0\bmod3,\quad m_x+m_y+m_w=0\bmod2 .
$$
The term containing $P(Z^p)$ is excluded by $m_T$ in place of parity. There are 26 free coordinates after imposing the gradient equations. The characteristic polynomial on them has factor degrees $1,1,1,1,1,4,6,11$. The replay cross-checks the coefficients of $P^{2p-2}$ directly and by multiplying $P^{2p-3}$ by $P$.

An injection intertwining sixth powers would put the 26 unit eigenvalues of $(\varphi/p)^6$ on $V^+$ among those on $O^+$, with multiplicities, so the two products of units must agree. But
$$
                          1^6=1,\qquad 14^6=-1\bmod 37 .
$$
This rules out $b$ and proves (4). One may compare eigenvalues over an algebraic closure before reduction, so no integral injectivity of $b$ is required.

## Independent coefficient calculation

Besides the original expansion, the [second kernel](cyclic_prym_middle_check.cpp) uses the variables $(u,v,T,x,y,w)$ of the fixed member. For a coefficient of $(7F)^n$, $n=2p-3,2p-2,3p-3$, put $U=u^3,J=T^3$. Count $d$ copies of $5u^2xyw^2$, $N$ copies of $5uyw(J+vy^2)$, and $s$ copies of $5vxy(U+J)$. Take $r$ copies of $J$ in the middle binomial. Count $p_v,p_x,p_y,p_w$ copies of the four spatial pure terms in $v,x,y,w$ respectively. The remaining $k$ terms use $7U^2+5UJ+7J^2$. For target exponents $(u',v',t',x',y',w')$ we have
$$
\begin{aligned}
 w'&=6p_w+2d+N,& u'&=3i+2d+N,& t'&=3(j+r),\\
 v'&=6p_v+s+N-r,& x'&=6p_x+s+d,& y'&=6p_y+s+d+3N-2r,\\
 &&2k&=i+j-s .
\end{aligned}
$$
Here $i,j$ count the remaining powers of $U,J$ including the last binomial. The coefficient for these counts is
$$
   \frac{n!\,5^{d+N+s}7^{p_v+p_x+p_y+p_w}}
        {p_v!p_x!p_y!p_w!\,d!\,r!(N-r)!\,s!\,k!}
              [z^i] (7+5z+7z^2)^k(1+z)^s .
$$
The second kernel loops over $p_w,d,r,s$ with the indicated residue and nonnegativity conditions. It separates the power of 37 in each factorial from its unit, using $n<p^2$. The two methods agree modulo $37^3$ on all $392001$ protected entries, before the divided matrices and the four ranks are computed.

### Replay

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B research/cyclic-triple-residual/cyclic_prym_centralizer.py
~~~

Use Python 3.10 or later, NumPy, SymPy, PyYAML, python-flint (tested with 0.9.0) and a C++17 compiler. This includes the middle replay. The ranks and coefficient comparisons are exact finite calculations. The filtered comparison and endomorphism arguments require mathematical review. Prepared with OpenAI Codex assistance.

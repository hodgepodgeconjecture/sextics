# A cubic variation test excludes tensors of curve cohomology

**Result for review.** Take the [arithmetic plane](cyclic-two-parameter-simplicity.md) and write a line through Fermat as
$$
                      F_t=F_0-tG,\qquad G=S+\lambda B.
$$
Use this minus sign for the Taylor calculations. The line $\lambda=0$ contains the [protected member](../../data/cyclic-triple-residual/instance.rec) at $t=-5/7$. Let $H$ be the rational protected pair in primitive fourth cohomology, twisted by $(1)$ to weight two. Its complexification is $V\oplus\bar V$ in the earlier notation. The diagonal action has constant rational projector onto the pair, since the two characters are conjugate over the cyclotomic field of sixth roots. The Hodge numbers of $V$ after the twist are $(41,119,26)$, reversed on $\bar V$.

For **all but countably many smooth points** on each of the lines $\lambda=0,1$, there is no nonzero rational Hodge morphism from $H$ to a subquotient of any finite sum of tensor constructions on weight-one Hodge structures of types $(1,0),(0,1)$. Duals and Tate twists are allowed. The same statement holds on all but finitely many lines through Fermat. In particular it applies to constructions using cohomology of curves or abelian varieties. The argument works in characteristic zero. Its finite computations use exact integer sums and minors modulo two primes.

Here is a consequence for the moving-family search. For a smooth projective parameter surface $M$ and any curve cylinder $L$ at such a point,
$$
          \int_M L(a)\cup u\cup v=0
        \quad (a\in H,\ u,v\in H^1(M)).                              \tag{1}
$$
Indeed the pairing defines a Hodge morphism to $(\bigwedge^2 H^1(M))^\vee(-2)$. This test works even when the curve maps vary, the parameter surface has arbitrarily large irregularity, or the space of products in $H^2(M)$ has degenerate intersection pairing. It also holds after taking a parameter cover. A successful surface needs 67 independent holomorphic two-forms **orthogonal to all products of one-forms**, by the [injection test](cyclic-surface-test.md#4-why-one-correspondence-must-see-all-67-labels). The [boundary calculations](cyclic-surface-boundary.md) use (1) on a nearby surface even when the central surface is reducible.

The pointwise statement allows a countable exceptional set on a line. Fermat itself is exceptional. We do not determine membership of $t=-5/7$ in that set, and we obtain no certificate at that point.

## 1. Graphs of two filtrations

Identify fibers locally by flat transport. At a reference point decompose a weight-two space of types $(2,0),(1,1),(0,2)$ into three summands numbered $0,1,2$ in that order. Near this point write
$$
\begin{aligned}
 F^2(t)&=\{(x,A(t)x,B(t)x)\},\\
 F^1(t)\cap\{x=0\}&=\{(0,y,W(t)y)\}.
\end{aligned}
$$
The matrices vanish at the reference point. In this note $A(t),B(t)$ denote graph maps only. Define
$$
                         E(t)=2B(t)-W(t)A(t).                         \tag{2}
$$
It is a map from the first summand to the last. Graphs commute with flat Hodge maps using the induced maps on the three summands at the reference point. In particular, if (2) vanishes on a quotient variation, the kernel of the quotient contains the image of every Taylor coefficient of (2).

For intuition take a tensor of two weight-one variations with moving holomorphic spaces given by graphs $P,Q$. On the tensor, $A$ applies $P$ or $Q$ in one factor and adds the two terms. The map $B$ applies both. On the middle summand $W$ applies the missing map. Hence $WA=2B$. Section 4 handles arbitrary tensor degrees, subquotients, and even a Hodge realization given just at a point.

A useful interpretation uses the grading $Y$ acting by $(p-q)/2$ on type $(p,q)$. As a function of the base this operator is real analytic. In a local holomorphic coordinate, take the pure holomorphic Taylor terms by freezing the antiholomorphic coordinate at the reference value. Equivalently keep the conjugate filtration at the reference point and vary the holomorphic filtration. The two remain opposed nearby. The three spaces for the resulting grading are the two graphs above and the fixed last summand. The grading matrix is
$$
                   \begin{pmatrix}
                       1&0&0\\ A&0&0\\ E&W&-1
                    \end{pmatrix}.
$$
This follows by applying it to each of the three spaces. Thus (2) is precisely the block lowering the reference grading by two.

## 2. The cubic term at Fermat

Now use the sector $V$. Use the [factorial normalization of residue symbols](cyclic-two-parameter-simplicity.md#connection-and-reduction-at-fermat) in all layers. In flat coordinates the frame section labelled by $h$ has order-$k$ coefficient $[Z^hG^k]/k!$ at Fermat. In particular the columns for the first layer span $F^2$ and those for the first two span $F^1$. For a monomial in $Z^hG^k$ reduce $6a+b$ in each coordinate to $b$, discarding $b=5$ and multiplying by
$$
                        6^{-a}\prod_{j=0}^{a-1}(b+1+6j).
$$
Let $D_{ij}^{(k)}$ be the integer matrix from layer $j$ to layer $i$ computed with the numerators only, without $k!$. The coefficient matrix is $D_{ij}^{(k)}/(k!\,6^{k+j-i})$ when the block is possible. Put
$$
\begin{aligned}
 X&=D_{10}^{(1)}, &Y_1&=D_{21}^{(1)}, &
 U&=D_{00}^{(1)}, & V_1&=D_{11}^{(1)},\\
 X_2&=D_{10}^{(2)}-2XU, &&&
 Y_2&=D_{21}^{(2)}-2Y_1 V_1 .
\end{aligned}
$$
Normalization of the upper coordinates of the two graphs gives
$$
\begin{aligned}
 A(t)&=tX+t^2 X_2/12+O(t^3),\\
 W(t)&=tY_1+t^2 Y_2/12+O(t^3),\\
 B(t)&=t^2Y_1X/2+t^3(D_{20}^{(3)}-3Y_1XU)/36+O(t^4).
\end{aligned}
$$
For $W$ the first derivative from top to bottom is zero, so clearing the top coordinate of a middle column has no effect at order two in the bottom. The identity $D_{20}^{(2)}=Y_1X$ is also checked directly.

The quadratic terms of (2) cancel. Write $E_3$ for its cubic coefficient. Then
$$
 36 E_3
 =2(D_{20}^{(3)}-3Y_1XU)-3(Y_1X_2+Y_2X)
 =Y_1X_2-Y_2X.                                                       \tag{3}
$$
The second equality follows also from Griffiths transversality, which gives $B'=WA'$ on the graphs. The [replay](cyclic_surface_tensor.py) compares the two formulas on the entire matrix before reduction modulo primes.

**The rank of $E_3$ is 26**, the full dimension of the last layer, for both tested velocities. For $G=S$ the source $300300$ has just two nonzero entries in the scaled matrix $36 E_3$, both equal to six, at $313443$ and $423441$. For $G=S+B$ they are $-6,6,-6,-6$ in order $043443,423441,443304,443421$.

## 3. Why the full last layer suffices

In $\bar V$ take the 26 top frame sections and their Taylor coefficients through order seven. The rank of their span is 186. The cumulative ranks from the [replay](cyclic_surface_tensor.py) are the same for $G=S$ and $G=S+B$.

| Highest order | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Rank | 26 | 52 | 78 | 104 | 130 | 156 | 182 | 186 |

For order $k$ scale every column by $k!6^k$, so the block in layer $i$ is $6^i D_{i0}^{(k)}$. All ranks in Sections 2 and 3 reach the dimension bound modulo both 101 and 109, proving them over the rationals. The relevant minors depend polynomially on $\lambda$, so the two full-rank conditions hold except at finitely many slopes.

Suppose $K\subseteq H$ is a flat rational subspace which is Hodge throughout a neighborhood of Fermat, and the quotient has (2) identically zero at every reference point of the neighborhood. On $V$ the cubic coefficient is still onto at all sufficiently close reference points by continuity. Hence $K_\mathbb C$ contains the entire last space of $V$ at each of these points. By reality it contains the top space of $\bar V$ throughout that neighborhood. In flat coordinates it contains all the Taylor columns just computed. It therefore contains $\bar V$ and by reality $V$, so $K=H$.

This already treats a flat morphism into a product of two weight-one variations on an open set next to Fermat. One can take reference points on a punctured disk and use analytic continuation of the containment of the conjugate top space in a constant kernel. The next step removes the need for any varying realization of the weight-one structures.

## 4. Pointwise tensor realizations

Work on the connected universal cover of the smooth part of the chosen line. All rational spaces below use flat coordinates. For a fixed rational subspace $K$ in a pure variation of weight $m$, the locus where it is Hodge is a closed complex analytic subset. Indeed, for every $j$ impose
$$
 \dim(K_\mathbb C\cap F^j)+\dim(K_\mathbb C\cap F^{m+1-j})\ge \dim K.
$$
By reality the second dimension can use the conjugate filtration instead. The two resulting intersections are disjoint, and equality for all $j$ is precisely the induced Hodge splitting. The conditions are finite unions and intersections of holomorphic rank conditions. A proper such subset on the curve is countable.

Remove the proper loci for all rational subspaces of $H$. For each $K$ that is Hodge everywhere, also remove the proper loci for all rational subspaces of $\operatorname{End}(H/K)$ with its induced weight-zero variation. There are only countably many subspaces to test. The universal cover here is second countable, and the removed points have countable image on the line.

At a remaining point suppose there is a nonzero rational Hodge map from $H$ to a tensor subquotient as in the statement. Its kernel $K$ is Hodge throughout. Identify $Q=H/K$ at this point with a rational subquotient of the tensor space by taking the image. All weight-one inputs can be included in their direct sum $U_0$. Use the Lie algebra of rational endomorphisms of $U_0$ whose induced infinitesimal tensor actions preserve the subspaces specifying the subquotient. Such actions apply the endomorphism in one slot at a time and sum, use the negative transpose on duals, and act trivially on Tate twists. Let $\mathfrak l$ be its image in $\operatorname{End}(Q)$. This is a rational Lie subalgebra.

The grading on $U_0$ has eigenvalues $1/2,-1/2$. It preserves the Hodge subspaces defining the subquotient under the tensor action and induces the grading $Y$ of $Q$. Thus $Y\in\mathfrak l_\mathbb C$. Moreover on $\mathfrak l_\mathbb C$ the commutator $[Y,-]$ has eigenvalues only $-1,0,1$, since the same holds on $\operatorname{End}(U_0)$ and passes to subquotients. In particular $\mathfrak l$ is a Hodge subspace at this point. By the choice of point it is Hodge throughout. The ranks of its grading spaces are locally constant, so the restriction on eigenvalues holds throughout as well.

For clarity, the grading itself continues to belong to this **fixed** Lie algebra. At every point the grading lies in the normalizer
$$
                \mathfrak n=\{Z:[Z,\mathfrak l_\mathbb C]
                               \subseteq\mathfrak l_\mathbb C\}
$$
by the Hodge subspace property. Along a smooth path let $D=\operatorname{ad}Y$. The derivative $\dot Y$ has zero blocks within each eigenspace of $Y$, by differentiation of the constant eigenvalues. On the remaining blocks $D$ acts with eigenvalues $\pm1,\pm2$. Consequently
$$
          \dot Y=[Z,Y],\qquad Z=(D^3-5D)\dot Y/4 \in\mathfrak n .
$$
Indeed $(5D^2-D^4)/4$ is the identity there. The linear equation preserves $\mathfrak l_\mathbb C$ since $Z$ normalizes it. Starting at the given realization proves the claim along the whole path.

Finally at any reference point each nearby grading belongs to $\mathfrak l_\mathbb C$, which has no block lowering the reference grading by two. The same holds for the pure holomorphic Taylor terms. By Section 1 this makes (2) identically zero on $Q$. Section 3 gives $K=H$, contradicting the proposed nonzero map.

## 5. Use on degenerations

Given a family of correspondences along one of the good lines, (1) holds at the nearby fibers outside the countable exceptional set, also after any nonconstant base change. It then holds on all smooth nearby fibers by flatness of the correspondence and the cup pairing. No projector on the parameter surface, bound on its genus, or assumption about its monodromy is needed. One can test the resulting identity by topological specialization of any degree-one classes which actually extend across the gluing.

This excludes only the part of a cylinder detected by products. A surface with holomorphic forms outside that subspace can still carry a nonzero trace. In particular the argument does not rule out arbitrary families of curves on the arithmetic plane.

## Replay

Use the [arithmetic setup](cyclic-two-parameter-simplicity.md#connection-and-reduction-at-fermat) and run from the repository root with assertions enabled.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 research/cyclic-triple-residual/cyclic_surface_tensor.py
~~~

The integer matrices and ranks are computational checks. The Hodge-theoretic implications are written arguments and have not been formalized in Lean.

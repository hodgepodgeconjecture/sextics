# A first-order test for deforming a family of curves

**Sufficient criterion for review.** This gives a way to look for the entire construction on a different smooth sextic, including at Fermat. A smooth component of the Hilbert scheme, under the hypotheses below, moves with the [original pencil](cyclic-prym-line.md) if **41 first-order tests** hold at Fermat. A nonzero trace in one protected direction there would then suffice for the fixed problem. No component passing all these tests is supplied.

The principle is Gauss–Manin detection of curvilinear obstructions, as in [Clemens, *Cohomology and obstructions III*, Theorem 1.1](https://arxiv.org/abs/math/9809127). The variational result for threefolds in Theorem 5.1 there is not being assumed for fourfolds. Below we give the argument, including the compactness condition used to pass from cohomology to a differential form. This note and the [replay](cyclic_prym_obstruction.py) were prepared with OpenAI Codex assistance.

## The test

Work over $\mathbb C$. Take a smooth sextic $X_0$ defined by an equation invariant under $K$ and $\gamma$ of the [intersection test](cyclic-prym-intersections.md). Use a pencil from this equation to the protected equation, or any smooth one-parameter algebraic deformation by invariant equations. Work locally on the base near $0$. Let $W$ denote the cohomology character of the holomorphic volume form, and $V$ the protected pair. In the coordinates $(u,v,T,x,y,w)$ the **numerator** weights are
$$
 \begin{aligned}
       w(m)&=(m_T\bmod 3,\ m_u-m_w\bmod 3,\ m_x+m_y+m_w\bmod2),\\
       W&\longleftrightarrow (0,0,0),\\
       V&\longleftrightarrow (0,0,1),\ (1,0,1).
 \end{aligned}
$$
The distinction between numerator and residue includes the determinant of the ambient action. By [character counts](cyclic-surface-test.md#1-the-four-large-sectors) the dimensions in type $(3,1)$ are 41 for $W$ and $41+26$ for $V$. They are constant on the smooth locus of the invariant family, a connected open of a linear system.

Take a smooth projective integral $B$ of dimension $m\ge2$ with an open $U$ whose complement has codimension at least two. Assume the following.

1. $U$ is an open of the Hilbert **scheme** of $X_0$, smooth as a scheme there. The universal curves $p\colon M\to U$ are generically smooth and connected. Singular fibers elsewhere in $U$ may be arbitrary flat limits. Write $f\colon M\to X_0$ for evaluation.
2. At a general curve $C$, with $N=N_{C/X_0}$, assume
$$
       \bigwedge\nolimits^2 H^0(C,N)
                    \longrightarrow H^0(C,\bigwedge\nolimits^2N)
                    \quad\text{is onto}.                              \tag{1}
$$

Let $P\colon H^4(X_0)\to H^2(B)$ be the cylinder obtained by closure of the universal cycle in $B\times X_0$. On the smooth-curve open $U^\circ$ it is $p_* f^*$. The first-order condition is
$$
                              P(W^{3,1})=0.                            \tag{2}
$$
Equivalently, at the general curve each invariant sextic $A'$ has $A'|_C$ in the image of
$$
                  H^0(N_{C/\mathbb P^5})\to H^0(\mathcal O_C(6)).
$$
Indeed $W^{3,1}$ is the invariant numerator part of the degree-six Jacobian quotient. For the [curve trace formula](../../docs/03-geometric-support.md#two-forms-on-curve-families) one pairs the normal connecting class with wedges of two tangent sections and takes the Serre trace. By (1) the pairings detect the entire connecting class, since $\det N\simeq K_C$. A holomorphic two-form is zero if it vanishes generically.

**Conclusion.** Under (1) and (2) the relative Hilbert scheme is smooth over the parameter along $U$. For a pencil to the protected member, it suffices in addition that
$$
                           P(V^{3,1})\ne0.                             \tag{3}
$$
For (3) just one sextic in either indicated numerator weight outside the normal image at a general curve suffices. The original curve family need not have a group action.

## Why the criterion suffices

Apply the [variational criterion with its trace construction](cyclic-prym-variational-ext.md). In flat cohomology coordinates the Taylor coefficients of the holomorphic volume form belong to $W$, since the group acts on the whole family. Condition (2) thus kills the $(3,1)$ parts of **all** these coefficients. The hypotheses on $U$ and the wedge map are precisely what is needed there. In brief, the first nonzero lifting obstruction would produce a holomorphic two-form on $B$. Its class agrees off the boundary, up to a nonzero scalar, with the cylinder of the corresponding Taylor coefficient. Their difference on $B$ can only consist of divisor classes. By (2) the latter cylinder has no $(2,0)$ part. Hence the two-form vanishes, and (1) then detects the vanishing of the obstruction. The trace construction works even at singular curves inside $U$.

In fact the same argument gives smoothness over the **entire invariant family** at these points. Choose affine coordinates $s$ on the invariant linear system near the reference equation. At a point of $U$, the completed local presentation of the relative Hilbert scheme is a quotient of $\mathbb C[[s,z_1,\ldots,z_m]]$ with the $z_i$ lifting regular parameters on the central fiber. The surjection follows by completeness since $s,z$ generate the maximal ideal. On each line $s=t v$ the resulting quotient of $\mathbb C[[t,z]]$ is regular of dimension $m+1$ by the one-parameter result. Its ideal is zero. The homogeneous parts in $s$ of any original relation therefore vanish on every $v$, so the relation itself is zero.

For a pencil, a nonzero trace in (3) remains nonzero near a corresponding smooth curve by the trace formula in families. Here one can continue a numerator of fixed weight. Resolve a projective closure of the relative Hilbert component, preserving the smooth open. Cut by general ample sections to a family of parameter surfaces if necessary. On a smooth nearby fiber the nonzero two-form stays nonzero on a general such surface by weak Lefschetz. The surfaces and universal cycles can be used on a Zariski open of the pencil, allowing finite base change.

Specialize to the protected value as in the [surface specialization formula](cyclic-surface-test.md#5-degenerating-the-surface). In detail, take $v$ of protected type $(3,1)$ on a good fiber with $Pv\ne0$ there. The integral of $Pv$ against its conjugate is nonzero. Continue $v,\bar v$ flatly along a path through smooth fourfolds and smooth general parameter surfaces, allowing degeneration of the surfaces at the endpoint. The integral is constant on the smooth locus. The sum of the component integrals at the endpoint with multiplicities equals this same integral. Flat continuation need not preserve type but does preserve the protected **pair**. Hence some component cylinder is nonzero on the protected pair at the fixed member. The [fixed-member image theorem](cyclic-prym-middle.md) and the [support argument](cyclic-prym-single.md) give the required implication.

## Finite order on the original pencil at Fermat

For $F_0-tS$ with $F_0$ Fermat and $S$ the six mixed monomials with coefficients one, (2) is necessary even for smoothness through order 41. Indeed in that case the differentiable jets through order 41 already give zero [fiber-integral coefficients](cyclic-prym-variational-ext.md#identifying-the-cohomology-class) through order 41. Taking $(2,0)$ parts as above kills under $P$ the $(3,1)$ projections of the first 41 derivatives of the volume. They span all of $W^{3,1}$.

To check this last claim take the [factorial-normalized residues](cyclic-prym-line.md#computing-the-coefficients). The derivative of order $j$ has symbol $[S^j]$ at Fermat. Reduce each exponent $6a+b$ to $b$ with factor $6^{-a}\prod_{i=0}^{a-1}(b+1+6i)$, dropping any term with $b=5$. Keep the degree-six residues, which have pure type $(3,1)$ at Fermat. With rows in order $1,\ldots,41$ and columns in lexicographic order the determinant is **841 modulo 1009** and **991 modulo 1013**. The replay enumerates the six multiplicities as $b+6c$ coordinatewise, grouping by $b$ before expansion. Thus under the hypotheses either the component moves, or some equation appears by order 41. No optimality of this bound among actual components is claimed.

## A constraint on complete rational-curve families

For a smooth rational $C$ with $h^0(N)=2$ and rank-three evaluation along a general point of the universal curve, $N=\mathcal O^2\oplus\mathcal O(-2)$ by splitting, so (1) holds. Nevertheless a **complete** family of smooth rational curves over a projective surface with evaluation everywhere immersive is impossible on any smooth sextic fourfold.

Indeed let $p\colon M\to B$ be that smooth family with evaluation $f$, set $h=f^*H$, $t=c_1(T_{M/B})$, $K=K_B$, $d=c_2(B)$, and omit pullbacks. The class $t^2$ comes from the base by the projective bundle formula. For a smooth conic bundle take a generically finite smooth projective base change with a section, using a resolved multisection. On that base the family is a projective bundle. Push back and divide by the degree, using flat base change along $p$. The normal line of $f$ has first Chern class $K-t$. Using $c(T_X)=1+15H^2-70H^3+\cdots$ gives
$$
            15h^2=d-K^2+tK-t^2,\qquad 70h^3=tK^2.
$$
Thus for $P_2=p_*h^2$ we have $15P_2=2K$ and $\int h^3=K^2/35>0$. On a general hyperplane section of $M$ in class $h$, the Hodge index theorem gives
$$
     \int h^3\le P_2^2/e=4K^2/(225e),\qquad e=\deg(h|_C)\ge1.
$$
Indeed the squares of $h$ and $p^*P_2$ there are $\int h^3$ and $eP_2^2$, with mixed product $P_2^2$. The section is smooth and irreducible by Bertini since $h$ is base point free and the image is three-dimensional. This is a contradiction.

For a smooth family as in the test with $U=B$, write $\mathcal N=N_{M/(B\times X_0)}$. With $m=2$, all fibers smooth rational, and evaluation generically immersive, the failure of immersion occurs over a nonempty **divisor**. Put $L=c_1(R^1p_*\mathcal N)$. Along every fiber the splitting is either as above or $\mathcal O(1)\oplus\mathcal O(-1)\oplus\mathcal O(-2)$, since $h^0=2$ and $\deg N=-2$. In either case relative duality gives an everywhere surjective map
$$
              \mathcal N\longrightarrow
                  \omega_{M/B}\otimes p^*R^1p_*\mathcal N .
$$
It is projection to the $-2$ summand on each fiber. Its rank-two kernel has determinant of class $-L$. The tangent variations $p^*T_B\to\mathcal N$ land in this kernel, and their determinant cuts the pullback of an effective divisor of class $K-L$ on $B$. It is nonempty by the preceding contradiction. As a numerical check,
$$
                       70\int h^3+15L P_2=4L^2 .
$$
Indeed $c(\mathcal N)=f^*c(T_X)/(1+t)$ and the degree-three class of the kernel vanishes. This condition permits jumping splittings. The first-order test also permits singular curves away from the generic fiber.

### Verification

From the repository root with Python, NumPy and SymPy run
~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_obstruction.py
~~~
The finite checks cover the period minors and Chern identities. The deformation and specialization arguments are mathematical proofs for review. The protected certificate and Lean formalization remain open.

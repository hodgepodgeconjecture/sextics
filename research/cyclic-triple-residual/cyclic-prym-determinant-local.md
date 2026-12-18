# The local image of surfaces of determinant motions

**Result for review.** For the [four-motion construction](cyclic-prym-determinant-motion.md) at a general presentation in $E_0$, the nearby sextics with at least two free motions near this presentation are **exactly** the local cubic pullbacks. The dimension here is on the slice, after removing the six scalings. One can keep the four free motions on the cubic family. The simultaneous first-order displacements constructed there at tangent planes cannot persist along a surface near the general point.

Thus to change the cubic family by this method one needs a special presentation or a change of model. The [cone construction](cyclic-prym-cone.md) uses a different matrix, with two linear columns and a quartic column, and gives simultaneous first-order displacements along a whole surface. Neither result settles the [protected instance](../../data/cyclic-triple-residual/instance.rec). Prepared with OpenAI Codex assistance.

## The local criterion

Keep the spaces, map $\Phi$, slice, four-dimensional kernel $K$ and maps $J_e$ at $p$ of the four-motion note. Use a sufficiently general point near the [smooth cubic germ](cyclic-prym-cubic-locus.md#exactly-where-the-cubic-projection-stays-hodge). Work in complex analytic neighborhoods, allowing all three parts $E_e$ of the entries and $P_e$ of the output. Write the cubic germ as $\mathcal D$. The assertion is local on its branch through $\Phi(p)$.

Take four free coordinates on the slice fiber at $p$. Solve for the other coordinates by the implicit function theorem, using $P_0$ and full column minors of $J_1,J_2$. Let $R(y,F)$ be the remaining fourteen equations, spatial presentation coordinates $y$ varying in a four-ball and the ambient sextic $F$ in a neighborhood of $\Phi(p)$. For $F\in\mathcal D$ one has
$$
                              R(y,F)=0
$$
identically in $y$. Indeed the substitutions in the parametrization of $\mathcal D$ lift directly on the entries of a cubic presentation. Every nearby member with just $P_0$ has the smooth four-dimensional fiber by surjectivity of $J_0$. Apply the substitutions and restore the slice by scalings. At the reference point the parametrization has full tangent rank and the free coordinates of the lifted fiber are local coordinates. These statements persist on smaller neighborhoods. In detail, one can start with $\lambda(Z^2+D)$ in the cubic parametrization, or first complete the square at a general point of $P_0$ and use the changes relative to its own cubic. The parameters can be chosen by the 49 directions of $P_0$ and the six substitutions independent modulo $P_0$. This last description has identity substitution at the reference point.

Suppose conversely that surfaces occur off $\mathcal D$ arbitrarily near $(p,\Phi(p))$. Take smooth points of reduced surfaces converging there and pass to a limit of their tangent planes. Use local normal coordinates to $\mathcal D$ and divide the equations $R$ by the norm of the normal displacement for each sextic of this sequence. After taking a subsequence the unit normal vectors converge. The divided equations and their first two $y$-derivatives converge locally to the first variation of $R$ with respect to a fixed nontrivial displacement $H$. This follows by Taylor expansion in the normal variables, since the restriction to zero normal variables vanishes identically. We may take $H\in P_1\oplus P_2$, modulo the five and one trivial substitutions there.

At $y=0$ the first variation must vanish. Thus $H_e=J_e n_e$ for unique vectors $n_e$. Its derivative in $y$, up to overall sign and cokernel frames, is the direct sum in the target of the two maps
$$
             B_{n_e}\colon K\to C_e,\qquad
             v\longmapsto L_e J_{e,v} n_e .                           \tag{1}
$$
Here $L_e$ is a quotient onto $C_e=P_e/J_e E_e$ and $J_{e,v}$ denotes differentiation on the central fiber in direction $v$. The limit plane is in the kernel. Below we prove that this forces $n_2$ trivial and $B_{n_1}$ of rank exactly two. We can omit the trivial components altogether since they give identically zero variation of $R$.

Write $J=J_1$, $n=n_1$, $L=L_1$, $B=B_n$. Choose a left inverse $X$ of $J$ from the minor used in the solve, and a right inverse $X_0$ of $J_0$ in the slice. Put
$$
 \begin{aligned}
  a_{ij}&=-X_0\Phi''(v_i,v_j),\qquad n_i=-X J_{,v_i} n,\\
 Q_n(v_i,v_j)&=L\left((J''(v_i,v_j)+J_{,a_{ij}})n
                          +J_{,v_i}n_j+J_{,v_j}n_i\right).            \tag{2}
 \end{aligned}
$$
Here $J''$ in (2) differentiates in the entry space and $v_i$ are a basis of $K$. On $\ker B$ the formula is the second derivative of the first variation of $R$, up to the same sign and modulo $\operatorname{im}B$. Indeed the second derivative of the central fiber parametrization is $a_{ij}$ up to an element of $K$. In the solved output rows $J(y)n(y)$ agrees with the fixed $H_1$. Its derivative gives $n_i$, and in the remaining rows one differentiates twice and projects by $L$, killing $J n_{ij}$. Changing the coordinates on the central fiber adds an image of $B$. A trivial displacement can equivalently be subtracted before doing these calculations.

A necessary condition is
$$
                 Q_n(\operatorname{Sym}^2\ker B)\subseteq\operatorname{im}B .
                                                                         \tag{3}
$$
In fact the Jacobians of the divided equations at the chosen points have rank at most two, and the limit has rank two. Hence the ranks eventually equal two and their images converge. The second derivatives along the tangent planes belong to the corresponding images by twice differentiating the equations on each smooth surface. This proves (3) on passing to the limit. No bound on the accelerations of the approaching surfaces is needed.

## Ranks of the first derivatives

View (1) as a $7$ by $4$ matrix linear in $n_e$. By the [previous ranks](cyclic-prym-determinant-motion.md#moving-the-ambient-sextic-as-well) it uses 15 independent coordinates for $e=1$ and eight for $e=2$, after quotient by trivial displacements. Use independent columns for representatives. For $e=2$ the three-row minors span all 120 cubics in the eight coordinates by the finite rank calculation. Therefore rank at most two forces the zero vector in this quotient.

For $e=1$ consider the 13 independent linear equations defining the image of the 15 coordinates in the 28 entries. A nonzero rank-one matrix in the image would have entries $z_i h_j$ with $0\ne z\in\mathbb C^7$ and $0\ne h\in\mathbb C^4$. Its equations are a $13$ by $7$ matrix linear in $h$ applied to $z$. The maximal minors of that matrix span all 120 septics in $h$ by the replay. This proves the rank assertion used in deriving (3).

## A test in degree five

Let $I$ in the 15 variables of $n$ be generated by the three-row minors of $B$. The degree-five quotient has dimension **at most 4201**. To verify this, restrict to a ten-dimensional linear subspace. In degrees three, four and five, the ranks from the minors times monomials are at least $140,665,2002$ respectively. Thus the restricted quotient has dimension at most $1,10,55,80,50,0$ in degrees zero through five. Lift generators of these spaces and multiply by monomials in the five linear equations of the subspace. These products span in each degree by induction on the degree after subtracting lifts of the restriction. In degree five the resulting bound is
$$
               126+10\cdot70+55\cdot35+80\cdot15+50\cdot5=4201 .
$$

Fix volume coordinates on $K$. In exterior degree two view $\wedge^2 B$ as an array indexed by pairs in the target, with values in $\wedge^2 K$ using $\wedge^2 K^\vee\simeq\wedge^2 K$. Let $t_{ab,i}\in K$ be contraction of entry $ab$ by the $i$-th coordinate covector of $K$. These are quadratic in $n$. For rank two write the array as $h\otimes t$, with $h$ a bivector spanning the image plane and $t$ one spanning the kernel plane. Then $t_{ab,i}=h_{ab}t_i$ with $t_i$ the analogous contraction of $t$.

For each pair $a,b$ and each $i\le j$ form a three-vector with coordinates indexed by triples in the target. The component on $\alpha,\beta,\gamma$ is the cyclic sum
$$
             \sum_{\rm cyc}
                    Q_n(t_{ab,i},t_{\alpha\beta,j})_\gamma .
$$
These are quintics. At rank two each three-vector is exactly
$$
                    h_{ab}\, h\wedge Q_n(t_i,t_j) ,
$$
so (3) forces all these equations. There are $21\cdot10\cdot35=7350$ scalar columns.

Their evaluations give rank **at least 4201** at points of $I$. Hence they span the entire degree-five quotient. In particular they cannot vanish together at any nonzero point of $I$. This proves the local assertion.

### Evaluation and lifting

The [replay](cyclic_prym_determinant_local.py) uses the same integral coefficients as the four-motion test, at 1009 and 1013. All ranks above are lower bounds from ordinary evaluations, with one precaution for the final rank on $I$. To ensure that these evaluation points lift, take a plane given by rows of $[I_2\mid U]$ and impose that $B_n$ kill this plane. This gives fourteen linear equations in 15 variables. Use only planes with full row rank, so the kernel line lifts by minors. The plane bivector has first coordinate one, and the corresponding $h$ is the wedge of columns three and four of $B$. A simultaneous choice of the opposite sign on the duality of bivectors does not change the quintics. Thus these evaluations lift on the varying rank locus over the generic presentation in characteristic zero. Changes of kernel generators rescale the rows by units.

All frame choices use unit minors at the test points, including the choice of the 15 independent columns. The finite rank lower bounds thus transfer to a common nonempty Zariski open. Tests using products of two lists of columns use the entrywise product of their two row Gram matrices. It is the row Gram matrix for all products, and its rank is a lower bound for the rank of those products over the prime field.

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_determinant_local.py"
~~~

Use Python 3.10 or later with python-flint 0.9 and NumPy. The largest Gram matrix has 4216 rows. The geometric limit argument and the rank implications in characteristic zero are for review.

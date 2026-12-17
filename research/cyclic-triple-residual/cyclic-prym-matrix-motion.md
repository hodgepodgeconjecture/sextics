# Two motions on the fixed sextic through order two

**Construction and calculation for review.** We construct a cubic matrix factorization of the [protected polynomial](../../data/cyclic-triple-residual/instance.rec) scaled by seven. Two infinitesimal motions have a nonzero [surface supertrace](cyclic-prym-matrix-trace.md) in the protected sector. One comes from an algebraic curve on the fixed member. Together they solve all equations through total order two. On the second axis there is an unavoidable obstruction of order three. This leaves open changing the motions or the initial matrix. In particular there is no certificate here.

The idea is to supplement the vector motions in a quadratic presentation by **exterior degree five**. This uses the matrix method in the [off-paired solution by `fqlx`](https://github.com/hodge-computer/sextics/blob/01e2d01b0cf5a2fba39c1446c5fc478a3decb18f/data/off-paired/solution.md). The [replay](cyclic_prym_matrix_motion.py) is entirely over the rationals. Prepared with OpenAI Codex assistance.

## The matrix

Use record coordinates $u,v,T,x,y,w$. Set
$$
 \begin{aligned}
 P&=7\sum X_i^6+5\big((u^3+uyw+vxy)T^3+u^3vxy+u^2w^2xy+uvy^3w\big),\\
 Z&=(u^3,v^3,T^3,x^3,y^3,w^3,yw^2,xw^2,vy^2,vxy,uyw,u^2y)^t .
 \end{aligned}
$$
Number from zero. Let $M$ be symmetric, with diagonal $14$ in positions zero through five and zero elsewhere. Give it entries $5$ at the following pairs and their transposes,
$$
            (0,2),(0,9),(2,9),(2,10),(7,11),(8,10),(6,9).
$$
Use $-5$ at $(7,8),(8,7)$ and zero for remaining entries. The last two pairs with opposite coefficients use $Z_6Z_9=Z_7Z_8$. Then $M$ is invertible and $P=Z^tMZ/2$.

Put $N=M^{-1}$. Use the Clifford algebra with odd vectors $e_0,\ldots,e_{11}$, with
$$
                  e_i e_j+e_j e_i=N_{ij},\qquad
                  D=\sum (MZ)_i e_i,\qquad D^2=P .
$$
Identify exterior powers with the fully antisymmetrized products, normalized by the factorial. Work over the complex numbers for matrices. A split basis identifies the algebra with endomorphisms of the exterior algebra of a six-space, using exterior multiplication and contraction. These operators generate all matrix units, since one can project onto the vacuum by products of contractions and multiplications, then extract and insert arbitrary basis wedges. Thus the representation has size 64 with two parity blocks of size 32. Its supertrace is a nonzero multiple of projection to exterior degree twelve. Indeed in an orthogonal basis an even product of distinct basis vectors missing a vector commutes with that odd invertible vector, so its supertrace vanishes. Odd products have zero supertrace as well. The full supertrace functional on endomorphisms is nonzero.

Write $\iota$ for contraction by covectors and use $E=e_4\wedge\cdots\wedge e_{11}$. The graded commutator with $D$ acts on exterior powers by $\delta=\iota_Z$. In particular for an odd element $b$ we have $\delta b=Db+bD$. Use covectors supported on indices 4 through 11 for $L,Q$, and give $\lambda,\mu$ by columns of $N$,
$$
 \begin{aligned}
 L&=(0,w,y,x,0,0,0,0),& Q&=(y^2,0,0,0,vy,vx,uw,u^2),\\
 \lambda&=855 N_{\cdot,11},&\mu&=N_{\cdot,0}.
 \end{aligned}
$$
On this eight-space $Z=yQ+w^2L$, and $\lambda$ restricts to $(0,0,45,171,70,0,171,70)$. Our motions are
$$
        a=T^2(u e_{11}-y e_0),\qquad
        b=\iota_\lambda\iota_Q\iota_L E .                             \tag{1}
$$
Then $\delta a=\delta b=0$. The second equality holds because contraction twice by either $Q$ or $L$ gives zero.

## Detecting the pairing

Form the six spatial derivatives $d_i=\sum_j(M\partial_i Z)_j e_j$. The supertrace in the [surface test (1)](cyclic-prym-matrix-trace.md#test) evaluated on (1) is a nonzero constant times the top component
$$
                           d_0\wedge\cdots\wedge d_5\wedge a\wedge b . \tag{2}
$$
Indeed the total exterior degree of the eight factors is twelve. Only their exterior product can contribute, and the signs in all $8!$ terms agree since the factors are odd.

Use the degree-six label $A=uv^2x^2w$. In the Koszul complex for $Z$, the cycle $A a\wedge b$ is not a boundary. Set the first six exterior generators to zero and reduce coefficients modulo the six pure cubes, obtaining a chain map to a six-generator complex. In its top degree the image is
$$
                -70\, u^2v^2T^2x^2y^2w^2\, e_6\wedge\cdots\wedge e_{11}.
$$
There are no boundaries there and this term survives.

Here is the determinant argument in the present ranks. We have $\delta d_i=\partial_i P$. These six partials form a regular sequence since $P$ is smooth projectively, already by reduction at five. Over the ring modulo the preceding partials, let $c$ be a nonboundary cycle. If $d_i\wedge c$ were a boundary after imposing $\partial_iP=0$, write
$$
                 d_i\wedge c=\delta r+(\partial_iP)s .
$$
Applying $\delta$ and canceling the nonzerodivisor gives $c=\delta s$, a contradiction. Iterate on $A a\wedge b$. At the end (2) multiplied by $A$ is nonzero modulo the gradients. This proves detection over characteristic zero. For the [surface criterion](cyclic-prym-matrix-trace.md) one still needs two actual algebraic motions.

## The first direction integrates

Correct $D$ by vectors in the four slots $0,2,4,11$, with arbitrary ternary cubic coefficients in $u,T,y$. The change in its square is a ternary sextic, even though $D$ itself involves all six variables. The linear part is given by multiplication by
$$
                           u^3,\ T^3,\ y^3,\ u^2y .
$$
These generate all ternary sextics in degree six. Modulo the first three cubes only $u^2T^2y^2$ remains. Thus the equation fixing the square cuts out a smooth space of dimension $4\cdot10-28=12$ near the given point. The tangent $a$ belongs to it. Cutting by eleven linear equations transverse on a complement of that tangent gives the desired algebraic curve smooth at the point.

## The joint quadratic correction

Seek an odd matrix with homogeneous cubic entries and square $P$,
$$
            D+s a+t b+s^2 r+st c+t^2 q+\cdots .
$$
Here $s,t$ are deformation parameters. The squares of the two infinitesimal motions are scalar. In fact $b$ is decomposable over the polynomial fraction field by its expression using three contractions on an eight-volume. For a decomposable $k$-vector $h=\sum h_I e_I$ the square is
$$
              (-1)^{k(k-1)/2}2^{-k}\sum_{I,J}h_I h_J\det N_{I,J}.
$$
Use orthogonalization for a nondegenerate span and polynomial continuation for the identity. Both $-a^2$ and $-b^2$ belong to the ideal of $Z$, as the replay verifies term by term. Divide each monomial by its first divisor in the $Z$ list and assign the resulting term to that vector slot in $r,q$ respectively. Thus $\delta r=-a^2$, $\delta q=-b^2$.

For the mixed term take
$$
                        c=-T^2\iota_\lambda\iota_\mu\iota_L E.
$$
Indeed $ab+ba=\iota_{Na} b=-yT^2\iota_\mu b$. By $Z=yQ+w^2 L$ on the eight-space and anticommuting contractions, $\delta c=-(ab+ba)$. This verifies the full jet modulo $(s,t)^3$.

## An obstruction unchanged by every quadratic choice

Here the second velocity $b$ is fixed. On exterior degree four with spatial coefficients of degree six define
$$
     \Psi(f)=[v^2x^2yw]f_{6,7,8,10}+[v^2xy^2w]f_{6,7,9,10}.
$$
On all other exterior degrees take zero. Then
$$
  \Psi(\delta h)=0,\qquad
  \Psi(bq'+q'b)=0\quad\text{if }\delta q'=0,\qquad
  \boxed{\ \Psi(bq+qb)=63/200\ } .                                  \tag{3}
$$
Here $h,q'$ are arbitrary odd elements with homogeneous cubic coefficients, and $q$ is the particular vector above. Thus no choice of $q$ solving the quadratic equation can make the order-three equation $\delta h=-(bq+qb)$ hold. This includes general odd matrices of size 64 in this representation. The result concerns this prescribed derivative. It does not exclude adding other tangent directions to $b$ or changing the central matrix.

For clarity we describe the exact linear checks of (3).

1. Only exterior degree five in $h$ can contribute. For each five-index set $J$, collect the two requested terms of $\delta(m e_J)$ by the required cubic monomial $m$. The coefficients cancel for every $J$.
2. For $q'$ of exterior degree $k$, anticommutation with $b$ retains odd numbers $n$ of contractions. Grade four requires $5+k-2n=4$, so $(k,n)$ runs through $(1,1),(5,3),(9,5)$. For $e_I$ in $b$ and $e_J$ in $q'$ pick ordered sublists $A,B$ of length $n$ from $I,J$ respectively, each in the inherited order. Move them to the right of $I$ and the left of $J$, including the shuffle signs. The coefficient multiplying the wedge of the remaining lists is
   $$
                      (-1)^{n(n-1)/2}2^{1-n}\det N_{A,B}.
   $$
   This follows by moving a vector through a wedge using its exterior multiplication and contraction by $N/2$. Equivalently expand multilinearly in an orthogonal basis. Only paired equal vectors can contract there, with the indicated reversal sign. Swapping the two odd factors gives the same sign for odd $n$ and the opposite sign for even $n$.
3. Form the resulting row $q'\mapsto\Psi(bq'+q'b)$ on all cubic $k$-vectors. Partition the columns $m e_J$ by the exponent vector of $m\prod_{j\in J}Z_j$. In each block the matrix of $\delta$ simply deletes one index at a time with alternating signs, because the monomial of each output slot is determined by that vector. When the requested row is nonzero in a block, use **all** columns in it to check row-span membership by exact rank. There are $1,6,0$ nonzero blocks respectively. This proves the middle identity, allowing all syzygies.
4. For the last identity compute $\Psi(\iota_{Nq} b)$ with ordinary polynomial coefficients.

A constructive question left by (3) is whether there is a corrected fifth-degree motion with the same nonvanishing property. For example one can vary the vector and five-vector together, imposing the scalar and degree-four quadratic equations before attempting cubic lifting. Another approach is to use the [universal criterion](cyclic-prym-matrix-trace.md#test) over a family containing the fixed member. The coefficient parameters then have to be held constant during both matrix motions.

## Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_matrix_motion.py"
~~~

Use Python 3.10 or later and SymPy. Expect coefficient $-70$, block counts $1,6,0$ and obstruction $63/200$. The replay uses exterior powers and minors throughout and requires no construction of the 64-dimensional representation. The geometric implications in the surface test require mathematical review.

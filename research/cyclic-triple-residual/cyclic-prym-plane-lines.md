# All moving lines in the Prym plane

**Theorem for review.** Let $k=5/7$. Choose any line $L$ in the [plane with coordinates $(x,v,y)$](cyclic-prym-plane-covers.md#the-plane-and-the-relevant-character) over any finite extension of $\mathbb C(Z,a)$. On the resulting threefold $Y^6=G|_L$ take the full cover and a smooth projective model. Except at $L=(y=0)$, there is no holomorphic two-form transforming as $1/Y$. On the exceptional line the primitive pair of characters still gives zero protected projection, as explained below. This is a test for moving lines, leaving curves of higher degree available. Prepared with OpenAI Codex assistance.

## From a form to an infinitesimal motion

Write $K=\overline{\mathbb C(Z,a)}$. Use coordinates on $L$ over $K$, choosing the affine parameter $t$ so infinity is off the degree-twelve branch divisor. We verify below that $G|_L$ is never identically zero. A holomorphic form of the indicated character has the expression
$$
        \frac{A_1\,dt\wedge dZ+B_1\,dt\wedge da+C_1\,dZ\wedge da}{Y}.
$$
Here the coefficients are rational over $K$ by descent for the deck action. They have no finite poles. Indeed at a root $t_i$ replace $t$ by $t-t_i$ and use the order bounds of the [vertical calculation](cyclic-prym-plane-covers.md#vertical-limits-retaining-the-plane), now for absolute differentials. The coefficient without $d(t-t_i)$ in the numerator must vanish at the root. At infinity $Y$ has pole order two, so $A_1,B_1$ are constant in $t$ and $C_1$ has degree at most two. For every distinct root, regardless of multiplicity,
$$
                    C_1(t_i)-A_1\partial_a t_i+B_1\partial_Z t_i=0 .
$$

If $(A_1,B_1)\ne(0,0)$ the nonzero base velocity $B_1\partial_Z-A_1\partial_a$ thus moves the roots by a projective vector field on the line. If only $C_1$ survives there are at most two distinct roots, and **any** base velocity can be matched by a projective vector field. In both cases, after adjusting the binary coordinates on the line and then their common scale, the binary form $G|_L$ has zero derivative. Indeed the projective vector field matches all root velocities, leaving only a scalar change by the product rule with the given multiplicities. Common scaling has nonzero weight twelve.

Consequently there is a variation $V$ with
$$
              V(G)|_L=0,\qquad (\dot Z,\dot a)\ne(0,0).               \tag{1}
$$
Here $\dot x,\dot v,\dot y$ are binary linear forms. They must give the actual motion of $L$ along $(\dot Z,\dot a)$, up to changing its parametrization. We first relax this last condition to study a matrix with eight columns.

## Recovering the quartic and sextic

For $L\ne(y=0)$ we have
$$
              \deg\gcd(U|_L^2,W|_L)\le2
$$
where the gcd is taken **after** restriction. Also $W/\gcd(U^2,W)$ is prime to $y$ on $L$. Here are the details. The quartic $U$ factors as $y^2$ times a smooth conic. On $y=0$ the zeros of $W$ are six distinct points $H_i=(t_i,1,0)$ with $t_i^6=-1$, off the conic. At $H_i$ the tangent to $W=0$ is $x=t_i v$, with contact exactly two by the $27d v^2 x^2 y^2$ term. On the conic the zeros of $W$ are twelve distinct transverse points $Q_j$. No two $Q_j$ are collinear with any $H_i$. No line through two $Q_j$, or through a $Q_j$ and an $H_i$, is tangent to $W=0$ at either point. Two $H_i$ determine $y=0$. These facts give the gcd assertions. At a point $Q_j$ a line tangent to the conic is transverse to $W=0$, and otherwise the factor $U^2$ has order two. The incidences also exclude a line component of $W$, since it would meet both $y=0$ and the conic.

For the [exact check](cyclic_prym_plane_lines.py), specialize $Z=2,a=1$ modulo 1009. At $y=1$ write
$$
    A_0=(kx+b)/Z^2,\qquad B_0=3(k+2cx)/Z,\qquad
    v=-A_0^2/B_0
$$
on the conic. The degree-twelve polynomial $B_0^6 W$ after substitution is squarefree and prime to $B_0$. Let $X,N$ be multiplication by $x,v$ on its quotient algebra. For each $t_i$, $X-t_iN$ is invertible with distinct eigenvalues, and $t_i W_x+W_v$ is invertible there. This checks the assertions involving $H_i$. For the ordered pairs of conic points the matrix
$$
           W_x\otimes X+W_v\otimes N+W_y\otimes I
$$
has rank 132, with all partials evaluated on the first algebra. After splitting, its diagonal entries correspond to the 144 ordered pairs and vanish on the twelve equal pairs by Euler. Thus every other entry on that diagonal is nonzero. The checks are nonvanishings in finite étale algebras or of polynomial minors on the open of good parameters, so they hold at the geometric generic point.

In particular $4U^3=W^2$ identically on the line would contradict the bound, since $W$ would divide $U^2$. For (1) we have
$$
                   6U^2 V(U)=W V(W).
$$
But $V(U)$, of degree four, is divisible by $y$ and by $W/\gcd(U^2,W)$ of degree at least four. The factors are coprime. Thus
$$
                          V(U)=V(W)=0.                              \tag{2}
$$

## A test for rational curves of any degree

There is a second reason for (2), which dispenses with the incidence bounds even at a multiple root. Suppose the plane coordinates are base-point-free binary forms of degree $d_0\ge1$ parametrizing a nonconstant curve over $K$, with $G$ not identically zero on it. A nonzero holomorphic two-form of character $\zeta^{-1}$ on the corresponding family of covers forces a nonzero solution of (2) **along this parametrization** with
$$
 \deg(\dot x,\dot v,\dot y)\le3d_0-2,\qquad
 \deg(\dot Z,\dot a)\le 2d_0-2 .                                      \tag{3}
$$
These are degrees as polynomials of the affine parameter $t$. There is a further constraint that the velocities come from the moving parametrization, as follows.

Use the same expression for the form as above. Its coefficients $A_1,B_1$ have degrees at most $2d_0-2$ and $C_1$ degree at most $2d_0$, by the same argument. On the parameter field with $t$ define
$$
             L_1=C_1\partial_t-B_1\partial_Z+A_1\partial_a .
$$
Then $\lambda=L_1(G)/G$ is polynomial by the root conditions, including at roots of multiplicity greater than one by logarithmic differentiation. Take $(\dot Z,\dot a)=(-B_1,A_1)$, and for each of the three parametrizing polynomials $q_0$ take
$$
                   \dot q_0=L_1(q_0)-\lambda q_0/12 .
$$
The leading term of degree $3d_0-1$ cancels since $G$ has degree $12d_0$. Thus (3) holds, $V(G)=0$ by homogeneity, and these velocities cannot all be zero since the parametrization is nonconstant and separable.

The remaining condition comes from the map to the fixed elliptic curve
$$
           (I_0,J_0)=(U/Y^2,W/Y^3),\qquad J_0^2=4I_0^3-1 .
$$
Its regular differential $dI_0/J_0$ transforms as $\zeta$. Its wedge with our two-form is an invariant holomorphic three-form. This descends to a regular top form on the parameterized family of projective lines, by trace on smooth models. Such a form is zero by restriction of the canonical bundle to a general fiber. If $W$ is not identically zero this gives $L_1(I_0)=0$ on the cover, since the two-form is $\iota_{L_1}(dt\wedge dZ\wedge da)/Y$. Therefore $V(U)=L_1(U)-\lambda U/3=0$, and $V(G)=0$ forces $V(W)=0$. If $W$ vanishes identically then $V(W)=0$ by construction and $V(G)=0$ gives $V(U)=0$.

In particular, for smooth conics take quadratic velocities for the plane coordinates modulo the conic and linear velocities for the two parameters. The matrix for $V(U)/y,V(W)$ has 24 rows and 21 columns, by the dimensions of the restrictions to the conic in degrees four and seven for the equations, and two and one for the inputs. The actual motion of the conic must still agree with the solution. This gives a test for a construction beyond lines.

## The degeneracy scheme has length 31

Over the dual projective plane consider the matrix of (2) on the six coefficients of $\dot x,\dot v,\dot y$ and the two base velocities. Its rows are the five and seven binary coefficients. The ideal of maximal minors is independent of the basis of each line since the coordinate changes on the input and output are invertible. Its scheme has the following contributions.

* At $y=0$ each minor vanishes to order at least six. The two $\dot y$ columns vanish to first order and the two parameter columns to second order in the coefficients of $y$ on the line. This gives length at least 21 when the scheme is finite.
* At $v=0$ take $\dot x=\dot y=0$. With $B=vy^2(ky+2cx)/Z$, (2) reduces to $2A\dot A+3\dot B=0$. It is a binary quadratic after dividing by $y^2$, on four unknowns in $\dot v,\dot Z,\dot a$. This gives length at least one.
* For $L=(x=r y)$ put
$$
 C(r,Z,a)=
   \left(\frac{kr+b}{Z^2},\ \frac{k+2cr}{Z},\ 1+r^6,\ dr^2\right)^{\mathsf T},
 \qquad
 M=\left(C_r,C_Z,C_a,\operatorname{diag}(2,3,6,4)C\right),\quad p=\det M .
$$
  A kernel vector $(\dot r,\dot Z,\dot a,t_0)$ gives (2) by taking $\dot y=t_0y,\ \dot x=(\dot r+rt_0)y,\ \dot v=0$. This preserves each of the four corresponding terms. The determinant has degree at most nine by the row degrees, losing one degree in the first column. Its monic normalization at the specialization is
$$
              r^9-74r^8+333r^7+413r^3+307r^2-217r .
$$
  This has nine simple roots. Hence the same count holds generically, giving another nine points.

For the upper bound specialize as above. The replay computes maximal minors by expanding in successive columns. In each of the first two charts below multiply each nonzero minor by all monomials up to the indicated total degree bound **on the product**. Use descending total degree and then descending exponent of $b_1$ for the columns of the coefficient matrix. A pivot gives a leading monomial in the ideal. The chart variables $b_1,c_1$ are independent of the plane coefficients $b,c$.

| Chart in the dual plane | Degree | Matrix | Rank | Required leading monomials | Length at most |
|---|---:|---:|---:|---|---:|
| $v=b_1x+c_1y$ | 19 | $577\times210$ | 204 | $b_1,c_1$ | 1 |
| $y=b_1x+c_1v$ | 27 | $2205\times406$ | 369 | $b_1^i c_1^{6-i}$ for $0\le i<6$, and $b_1^{14}$ | 29 |

Indeed the second list leaves only the 21 monomials of degree below six and eight more powers of $b_1$. The two charts omit just $x=0$. There the linear terms in the chart $x=b_1v+c_1y$ have rank two, giving length one. This bounds the whole length by 31 in the special fiber. Projectivity and upper semicontinuity give the same upper bound generically. For instance, near the specialization the degeneracy scheme is proper with finite fibers, hence finite, and one can use the fiber dimensions of its finite module. The lower bounds therefore exhaust the scheme. In particular at the ten points outside $y=0$ the matrix has rank seven, since a rank of at most six would make every maximal minor vanish to second order.

## Enforcing actual motion

At $v=0$ an actual motion has $\dot v=0$. From (2) and $U=A^2$ we get $\dot A=0$, then $x^5\dot x+y^5\dot y=0$. Thus $\dot x=\dot y=0$, and $\dot A=0$ forces both parameter velocities zero from the coefficients $k/Z^2,b/Z^2$. This contradicts (1).

At each of the nine points of $p=0$ the vector from $M$ spans the kernel of (2) by rank seven. Actual movement of the line requires
$$
               p_r\dot r+p_Z\dot Z+p_a\dot a=0,
$$
because $r$ is an algebraic root over the parameter field. Replacing the fourth row of $M$ by $(p_r,p_Z,p_a,0)$ gives a determinant of degree 16 at the specialization, coprime to $p$ there. The derivatives in the replay are taken before specialization and before making $p$ monic. Equivalently one can use the augmented matrix on $p=0$. To see that coprimality persists, take the norm of this determinant in the degree-nine algebra with $p$ monic on the open where its leading coefficient is a unit. The norm is nonzero by the specialization. Thus the motion is impossible.

Finally, on $y=0$ the equation is $Y^6=-27^2(x^6+v^6)^2$. Its two components over the line are dominated by Fermat sextics. After taking a product with the parameter surface the two-forms from the surface alone use only characters of order dividing two. For the mixed two-forms use the [order-three alignment argument](cyclic-prym-cm.md#a-product-obstruction-without-varying-k) directly with the Fermat factor and the surface in place of the other curve. Project to the mixed Künneth term using the algebraic degree-one projector of the Fermat curve. Its holomorphic character lines and their conjugates split by the same rational projectors as in that calculation. Thus the primitive pair has zero protected image. This finishes the test on lines.

## Replay

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_plane_covers.py"
python3 -B "$d/cyclic_prym_plane_lines.py"
~~~

Use Python 3.10 or later, SymPy and python-flint. The numerical ranks, leading terms, finite incidences and polynomial gcds are exact. The transfer to the generic point and the holomorphic interpretation are arguments for review.

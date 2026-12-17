# Conics and the two plane invariants

**Theorem for review.** In the [plane coordinates](cyclic-prym-plane-covers.md#the-plane-and-the-relevant-character) at $k=5/7$, work over $K=\overline{\mathbb C(Z,a)}$. For every smooth conic $F=0$ the equations
$$
                    V(U)=V(W)=0\pmod F                              \tag{1}
$$
have only the zero solution with $\dot x,\dot v,\dot y$ homogeneous linear and $\dot Z,\dot a$ scalar. Here $V$ uses the three spatial and two parameter velocities, treating the latter as independent inputs. In particular, if $U,W$ restrict to coprime forms, the rational map $R=W^2/U^3$ on a moving conic has two independent parameter derivatives modulo changes of parametrization.

This concerns **ordinary parameter motions**. Holomorphic two-forms allow a further linear factor in the degree bounds on velocities. We give both matrices, and a [critical value restriction](cyclic-prym-conic-critical.md) for that larger problem. No protected certificate is claimed. Prepared with OpenAI Codex assistance.

## Why the assertion about the rational map follows

A smooth conic over $K$ is parametrized by a basis of the three binary quadratics. A base derivative and an infinitesimal change of binary coordinates thus give linear spatial velocities on the conic, uniquely represented by linear forms in the plane. If the derivative of $R$ vanishes, then
$$
                    2U V(W)=3W V(U)
$$
on the conic. By coprimality the two logarithmic derivatives are scalar there, with weights six and four, respectively. Subtracting a common spatial scaling gives (1). Thus no nonzero base velocity works. All these derivatives can be taken on finite extensions by separability.

## Linear pencils

Write $S_j$ for the ternary forms of degree $j$ with $S_j=0$ for $j<0$. Put
$$
 T_i\colon S_{i+1}^3\oplus S_i^2\to S_{i+3}\oplus S_{i+6},
                 \qquad V\longmapsto(V(U)/y,V(W)),\qquad M_i=\operatorname{coker}T_i .
$$
Division by $y$ is polynomial since $y^2\mid U$. The three maps $T_{-1},T_0,T_1$ are injective, checked at $Z=2,a=1$ modulo 1009 in the [replay](cyclic_prym_conics.py). For any quadratic $F\ne0$ consider multiplication
$$
         L_i(F)\colon M_{i-2}\longrightarrow M_i,\qquad
          i=0,1,\qquad
          \begin{array}{c|rr}
            i & \dim M_{i-2} &\dim M_i\\\hline
            0&18&27\\
            1&24&27
          \end{array} .                                               \tag{2}
$$
By construction the kernel equals the space of solutions of $T_i(V)=0\bmod F$, with velocities taken modulo $F$. Indeed if $T_i(V)=F P$, the class of $P$ is in the kernel. Changing $P$ by $T_{i-2}$ corresponds exactly to changing the velocity by a multiple of $F$. We keep the divided equation also at reducible quadratics. On a smooth conic it is equivalent to the undivided one. Thus $L_0$ tests (1), and $L_1$ tests the necessary [twisted equations](cyclic-prym-plane-lines.md#a-test-for-rational-curves-of-any-degree) even before imposing actual motion.

## Ten exceptional quadratics

Recall the nine distinct roots $r$ of the [line determinant](cyclic-prym-plane-lines.md#the-degeneracy-scheme-has-length-31). Each $F=y(x-r y)$ has nontrivial kernel in $L_0$. Indeed the associated line motion has $\dot x,\dot y$ multiples of $y$ and $\dot v=0$. Thus $V(U)/y,V(W)$ vanish on both lines. At $F=y^2$ take $\dot x=\dot v=0,\ \dot y=t y$. Then $V(W)$ is divisible by $y^2$ and in $V(U)/y$ the terms of first order in $y$ have coefficients only at $x^2,xv$. The two conditions on $t,\dot Z,\dot a$ allow a nonzero solution. These are ten distinct points of one projective line in the space of quadratics.

There is no other point with nontrivial kernel. To prove it let $F=\sum f_j m_j$ in the six monomials of degree two. Write $L_0(F)=\sum f_j L_j$ with input vectors as rows. For each multi-index $b$ of weight ten take an unknown row $u_b$ of length 18. Impose
$$
                   \sum_{j=1}^6 u_{c+e_j}L_j=0
                          \qquad (|c|=9).                             \tag{3}
$$
There are $18\binom{15}{5}=54054$ unknowns and $27\binom{14}{5}=54054$ equations. The replay proves nullity at most ten by good specialization. This is an upper bound generically, since bases of the quotients in (2) can be chosen on an open containing the specialization by the rank checks on $T_i$.

Each kernel row $u$ at a projective point $f$ gives a solution $u_b=f^b u$. At any eleven distinct points such solutions from nonzero rows are independent. For a chosen point, multiply ten linear forms vanishing at the others but nonzero at that point, and use the coefficients to isolate its row. Thus the ten known points exhaust the possibilities and there is no smooth conic with a solution.

## Replaying the large rank without a dense square matrix

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_plane_lines.py"
OPENBLAS_NUM_THREADS=1 python3 -B "$d/cyclic_prym_conics.py"
~~~

Use Python 3.10 or later with SymPy, NumPy and python-flint. The replay checks both quotient sizes and the following elimination modulo 1009. After an invertible linear change of the six coefficients, group the unknowns by their degree $d$ in the first three variables. For each fixed multi-index in the last three variables, use (3) with first degree $d-1$. The part multiplying the new unknowns has size
$$
             27\binom{d+1}2\ \text{by}\ 18\binom{d+2}2 .
$$
All other terms are known from the previous degree. At each $1\le d\le10$ the new matrix has maximal rank. It is square at $d=4$. The 4536 free entries from degrees zero through three are subject to 4536 remaining conditions from degrees five through ten. Their rank is **4526**.

The small matrices and final elimination pivots use modular arithmetic. For speed the rectangular products in the block substitution use binary64 as an exact integer carrier. Centered entries are at most 504 in absolute value. Before applying an inverse the right side is bounded by $54\cdot1008\cdot504+1008$. Each inverse entry is at most 1008 and the dot length at most 1188. Even the sum of absolute products is below $2^{46}$, hence exactly representable. The residual checks and products for the final elimination use smaller bounds. Rounding the quotient by 1009 only chooses a multiple to subtract, and the distance from a half-integer is at least $1/2018$, larger than the rounding error at these bounds.

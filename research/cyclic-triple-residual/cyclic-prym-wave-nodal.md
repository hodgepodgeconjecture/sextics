# Moving poles at the 37 critical levels

**Construction for review at the protected coefficients.** In the [elliptic pencil](cyclic-prym-wave-transport.md) use all 37 finite nonexceptional critical levels. The generic curve at each of these has one node. This supplies a fixed rational denominator of plane degree **444**. There are two constructions.

* With two-forms regular on the complete normalized curves over a base open, the [second elliptic moment](cyclic-prym-wave-moment.md) after **full trace** can be exactly $1/9$ in the usual units, with rational data and closedness through order **886** at the center. Alternatively the *whole* polynomial output can be prescribed exactly, allowing the three gradient corrections, with closedness through order **29** there.
* Allow logarithmic poles along the two branches over each node. Then all 26 targets admit solutions with closed weights over $\mathbb Q(a)((z-8))$ using that **same denominator over $\mathbb Q(z,a)$**. Only the numerator coefficients require completion. Over the uncompleted field, solvability in this model reduces to a top de Rham class for a flat connection of rank at most **47,973**. The last section gives a construction of the connection by linear algebra and differentiation.

The first construction gives identities of rational forms and finite jets. The second gives an actual divergence identity over a spatial completion. **Neither establishes a protected certificate.** The remaining task in the second case is vanishing over the rational function field. The new freedom comes from allowing residues at the nodes, and it is compatible with the field test where all seven adjoints and moving points are allowed. Compare the [two smooth levels](cyclic-prym-wave-reconstruct.md) and [transport with evolving levels](cyclic-prym-wave-transport.md).

[Exact replay](cyclic_prym_wave_nodal.py). Prepared with OpenAI Codex assistance.

## Selecting the poles

Use the [level-independent lift](cyclic-prym-wave-series.md#the-lift-independent-of-the-level) over $K=\mathbb Q(z,a)$, with $k=5/7$ and
$$
\begin{gathered}
 w=z^2-4,\quad D=w-4ak^2,\quad \theta^6=a^4(1+4a)^5 D^3,\quad
 \gamma=27z^2,\qquad Q=\theta^6/\gamma,\\
 m=kx+ak^2w/D,\quad b_*=k+2ak^2(w+2k)x/D,\quad
 c=k^2(1+a(w+4k))x^2/D,\\
 I=m^2+3zb_*u,\qquad J=2m^3+9zmb_*u+\gamma(u^6+x^6+1+cu^2),\\
 P=4I^3-J^2,\qquad W^6=QP .
\end{gathered}
$$
At each solution $o$ of
$$
          H_i=2I J_i-3J I_i=0\quad(i=u,x),\qquad I J\ne 0,
$$
take $\lambda=4-J(o)^2/I(o)^3$, $d^2=4-\lambda$. Subscripts on $I,J$ denote partial derivatives. In particular
$$
            \lambda_j=\left.\frac{J(3J I_j-2I J_j)}{I^4}\right|_o
                    \quad(j=z,a).                                      \tag{1}
$$
Differentiation does not require velocities of the points in this formula. They do enter in subsequent derivatives.

There are 37 such points, with distinct levels avoiding $0,4$. The replay works at $z=8,a=1$ modulo $1009$. The resultant of $H_u,H_x$ in $u$ is squarefree of degree 49 in $x$. The leading coefficient of $H_x$ in $u$ is a nonzero constant in the plane, in degree seven. Thus these are 49 simple intersections, the full Bézout count. The [twelve transverse base points](cyclic-prym-wave-transport.md#all-six-slopes-at-once) of $I,J$ account for twelve. Divide out their resultant and make the quotient monic, calling it $f$. In the algebra of $X$ modulo $f(X)$ the replay computes the $u$ coordinate by polynomial gcd, checks both equations, the units and the squarefreeness of the characteristic polynomial of multiplication by $\lambda$. These open conditions hold at the rational center in characteristic zero and generically. Write $L=K[X]/(f)$ for the resulting finite étale algebra. Use $\operatorname{Tr}$ for the sum over its 37 geometric points. No transitivity assumption is needed.

Use the complete intersections and plane equations
$$
       r^2=I,\qquad J=dr^3,\qquad F=J^2-d^2I^3,\qquad
                    W=\ell r,\quad \ell^6=Q\lambda .                    \tag{2}
$$
They have the same twelve smooth points at infinity and smooth points above $I=J=0$ as in the [smooth case](cyclic-prym-wave-transport.md#all-six-slopes-at-once). Elsewhere $r=J/(dI)$ on $F=0$. Every singularity there comes from the displayed critical equations. The simple intersection at the selected point gives a nonsingular Hessian since the gradient of $4-J^2/I^3$ is a unit times $(H_u,H_x)$ there. Thus there is just one ordinary node. On the smooth projective quadric the curve has type $(6,6)$. It is geometrically integral since any nontrivial effective splitting has intersection at least six, impossible with just one node. The arithmetic genus is 25 and the normalization has genus 24.

Consequently $F$ is irreducible over the geometric parameter field as a polynomial in the two plane variables. Indeed there is no other component at $I=J=0$, and it is reduced along its general point. It has degree twelve in $u$ with leading coefficient $\gamma^2$. Each of its positions moves with $x$, since a constant position would give a linear factor. Distinct levels give coprime polynomials also coprime to $P$. Thus
$$
                         \mathcal B=\operatorname{Norm}_{L/K} F
$$
has degree 444 in $u$ and the same total plane degree. It is invariant under $(u,z)\mapsto(-u,-z)$ by construction.

## The extra parameter at a node

Use the table of degrees and three polynomial identities (1) of the [linear lift](cyclic-prym-wave-series.md#the-lift-independent-of-the-level). In that notation, lower-case $b$ is an auxiliary polynomial. Write
$$
       f_z=(p_z,q_z),\quad f_a=(p_a,q_a),\quad Y=Jp+I^2q,\quad
                    U=\lambda Y/F .
$$
Here $p,q$ are vector fields and $p_z,q_z,p_a,q_a$ are their components. Each pair $f_j$ has 25 coefficients. First prescribe freely $f_z$ and the 31 output coefficients $(A,B)$ in degrees at most three and five. The 180 by 180 solve supplies all other slots. Impose the tangencies
$$
       E_1=p\lambda-2\lambda C+2B=0,\qquad
       E_2=q\lambda-3(4-\lambda)(A+\lambda b)=0 .                      \tag{3}
$$
These 31 equations now have a dependence
$$
                        (J E_1+I^2 E_2)(o)=0 .
$$
In fact $I^3-P/\lambda=F/\lambda$ and all its first derivatives vanish at $o$, including in both base directions by (1). Apply the identity for $Y(I^3-P/\lambda)$ in the linear lift. As $J(o)\ne0$ we can omit the constant coefficient row of $E_1$.

The other 30 equations are invertible for the 30 outputs left when fixing the **constant monomial of $A$**. Call this remaining input $g$. This is the first rank calculation in the replay, carried out in the power basis of $L$ as a square solve of size $30\cdot37=1110$. The omitted rows are checked too. Thus over $L$ there are 26 free entries $f_z,g$. Over $K$ they give matrices
$$
                     f_a=N(f_z,g),\qquad
                  \operatorname{Tr}(A,B)=O(f_z,g) .                    \tag{4}
$$
**Even at $f_z=0$ the 37 entries of $g$ give rank 31 in $O$.**

Here is the meaning of the new input. Take the tangent field $v$ with components in $u,x,z,a$ given by $\lambda(p+r q/d)$ on the curve, with the $r$ component from the [lift to two-forms](cyclic-prym-wave-reconstruct.md#full-trace-of-the-constructed-weights). Set
$$
     \Lambda=2rJ_u-3dr^2 I_u,\qquad
     \Omega=dx\wedge dz\wedge da/\Lambda,\qquad
                   \sigma=\ell^{-1}\iota_v\Omega .
$$
The same identities and bounds at infinity apply. At the node this gives at most logarithmic poles on the two branches of the normalization. Étale locally on a suitable open the node family has equation $st=0$ in relative coordinates, since its critical section persists with nonsingular Hessian. Equivalently one can work in the completed local ring by the Morse lemma with parameters. The dualizing volume pulls back to a unit times $ds/s\wedge dz\wedge da$ and its counterpart in $t$. A derivation preserves both branch ideals by differentiating $st=0$. Its normal coefficient on each branch vanishes at the origin. The contraction is regular precisely when $v_z,v_a$ vanish there. Equivalently impose
$$
               (Jp_z+I^2q_z)(o)=(Jp_a+I^2q_a)(o)=0 .                 \tag{5}
$$
The first fixes the constant term of $p_z$, the second then fixes $g$ by a further unit test. The regular version uses 24 free coefficients per level.

## Closedness and the full physical trace

Use $\delta v=\operatorname{div}v-v(\log Q)/6$ for the four-variable divergence, where $v(\log Q)=v(Q)/Q$. The two residual polynomials are
$$
 \begin{aligned}
  R_p&=\delta p-4s+\tfrac23 C-\tfrac{5}{3\lambda}B,\\
  R_q&=\delta q-h+6b+(10/\lambda-1)A .
 \end{aligned}
$$
Here $s,h$ are slots of the lift. With (3), the [rational identity](cyclic-prym-wave-series.md#a-single-level) gives
$$
 \mathcal T(U)=U(P)-6P\delta U
     =12I^2 A-2JB-6P\,\lambda(JR_p+I^2R_q)/F .                        \tag{6}
$$
On the smooth part of the curve $d\sigma=\lambda(R_p+rR_q/d)\Omega/\ell$, by the same residue computation as for [transport](cyclic-prym-wave-transport.md#proof-of-6). The degrees are at most four and three by the [highest-degree calculation](cyclic-prym-wave-reconstruct.md#algebraic-matching-and-closedness), which uses only the behavior at infinity and the lift. The normal monomials in these degrees are independent on (2). Therefore closedness is exactly $R_p=R_q=0$. If (5) holds, regularity of $d\sigma$ also forces $(J R_p+I^2 R_q)(o)=0$. In this version we omit the constant coefficient row of $R_p$.

For a target pair $D_*$ from the [26 prescribed variations](cyclic-prym-wave-targets.md#the-26-right-sides), solve
$$
             O(f_z,g)=D_*\pmod{\mathcal G},\qquad R_p=R_q=0,            \tag{7}
$$
where $\mathcal G$ is generated over $K$ by
$$
 (I_u,J_u),\quad(I_x,J_x),\quad(4I-\mathcal E I,6J-\mathcal E J),
                       \qquad\mathcal E=u\partial_u+x\partial_x.
$$
Indeed their outputs under $(A,B)\mapsto12I^2 A-2JB$ are $\mathcal T$ applied to $\partial_u,\partial_x,-\mathcal E$. Trace (6) and add these corrections. An actual field solution of (7) for a nonzero constant combination suffices for the [full wave equation](cyclic-prym-wave.md#the-moving-term). We require neither regularity at the nodes nor regularity over the base boundary for this implication. The first condition in (7) by itself has a rational right inverse even when we impose (5), by the order-zero calculation below.

For the absolute moment, use the same reference roots $Z^3=z,\theta$ throughout. At the twelve positions of a level sum $u^2\eta_e\wedge\sigma$ using the [elliptic differential](cyclic-prym-wave-moment.md#the-field-and-the-moment). Its value against $dx\wedge dz\wedge da$ is
$$
 -\frac Z{3\theta}\sum_{F=0}\frac{u^2(Ip\lambda+J(q\lambda)/d^2)}{F_u}
             =-\frac Z{\theta\gamma}[u^3]A .
$$
In the numerator $Ip\lambda$ denotes $I$ times $p(\lambda)$. This is [interpolation in the twelve roots](cyclic-prym-wave-reconstruct.md#full-trace-of-the-constructed-weights) over the generic $x$. The node lies over a special $x$ and affects none of the calculation. It uses just the algebraic conditions, without closedness. Changing $d$ changes the sign of $r$ with it. The choice of $\ell$ cancels on each sheet. Take all 37 levels, average over all six choices of $\ell$, and average with the parity translate of the data, transporting the forms before evaluating in the common scales. For the negative of the $Ru^3$ target,
$$
                   D_*=(-3zu^3,-9zmu^3),
$$
the traced coefficient $[u^3]A=-3z$ is unchanged by gradient corrections. Parity preserves the target and the two signs from $dz,\Lambda$ cancel as in the smooth case. Thus the full physical sum with these averages is
$$
                      \frac{dx\wedge dz\wedge da}{9Z^2\theta}.           \tag{8}
$$
The scalar row alone already suffices for this equality. In particular the calculation includes all embeddings even when the algebra of levels splits.

## Regular weights and finite jets

In the regular case use $b$ here for the stack of $37\cdot24=888$ remaining inputs in the power basis after (5). Dropping the same constant term in $f_a$ gives a matrix $C$ on this stack. Write $R$ for the resulting map of $b$ to the 31 traced coefficients and $\Pi$ for projection modulo $\mathcal G$. In this section $C$ is a matrix, independent of the use of the letter for a polynomial in (3). The closedness system has the form
$$
                   \partial_z b+C\partial_a b+K_1 b=0.                \tag{9}
$$
All derivatives of the matrices and of the power basis are included in the order-zero term. They are regular near the center by étaleness and the unit tests.

Let $M=\Pi R$, or just the row of $R$ for $[u^3]A$. With all lower jets fixed compatibly, derivatives of $M b$ in total order $j$ see the new input $\partial_a^j b$ by the rows
$$
                          M(-C)^i,\qquad 0\le i\le j .
$$
Indeed use (9) through order $j-1$ to determine all derivatives involving $z$ recursively. For 28 outputs the stacked ranks at orders $0,30,31$ are $28,868,888$. For one output the determinant with positive powers at order 887 is $483$ modulo $1009$. All are maximal, hence lift. Consequently one can prescribe every derivative through order 30 of all projected outputs. For the single scalar one can prescribe through order 887, even after prescribing the other components through order 30 consistently with it.

These jets are attained by rational inputs with exact matching of the specified rows. At $z=8,a=1$ solve as above using ordinary derivatives in characteristic zero. Interpolate the jets of the free coordinates by polynomials and apply a rational right inverse of the output map to the defect. A unit minor at the center makes this correction vanish through the prescribed order. For the scalar version repair just the scalar. For the version with all components repair the projected output, using $\mathcal G$ to correct the other three coefficients in (6). In either case give the transported jets also at $z=-8,a=1$ for the parity-compatible target. The free slots are preserved up to signs since the two critical systems are identified by $u\mapsto-u$ with the same $x$ power basis. A right inverse regular at both centers can be taken by averaging local choices with rational coefficients summing to one and vanishing to sufficient order at the other center, or by the transpose formula for a full row rank matrix over the reals in compatible frames. Average the repaired fields with parity. Closedness holds through order 886 for the scalar repair or 29 for all components. In particular (8) is exact in both cases. No conclusion about closedness over the field follows from these finite orders.

## Logarithmic weights and a fixed denominator

Without (5), first use 31 of the 37 entries of $g$ over $K$ to solve (4) for the literal output, using its rank at the center. One may freely prescribe the remaining six. The closedness equations have the form
$$
         \partial_z f_z+\partial_a f_a+K_2(f_z,g)=0                   \tag{10}
$$
on 925 slots over $K$, with derivatives of the power basis again absorbed in $K_2$. The only derivative of $g$ after substitution is in the $a$ direction. Starting with zero data at $z=8$ and setting the six extra inputs to zero, (10) therefore gives an exact solution by recursion in $z-8$ with rational coefficients in $a$. One may use convergent germs near the center by Cauchy–Kowalevski. The trace in (6) is rational in the plane with denominator dividing $\mathcal B$ even over the completion, since the algebra and all its levels were fixed over $K$. The solution for (8) can be transported to the second center for the parity average. Alternatively truncate at any finite precision and use the same interpolation and repair to have the algebraic matching over $K$ with (10) through that precision. This does not require any motion of the denominator other than its fixed algebraic dependence on $z,a$.

## Reduction to a finite rank connection

For this part solve just the 28 projected rows in (7) for 28 of the $g$ entries. Leave nine free. Substitute in (10) and put the known terms on the right. Call the resulting operator $\mathcal P$ and the right side $y$. We give the rank proof since an ordinary count of the equations misses a block of size 25.

Use coordinates $b_0=\operatorname{Tr}f_z$ of length 25, the remaining 900 coordinates $b_1$ on the trace kernel, and the nine free entries $b_2$. The trace splitting uses constants divided by 37. For coordinates on the kernel take all nonconstant powers of $X$, supplying the constant by zero trace. Split the equation rows by the same rule. In the 180 by 180 solve, before imposing (3), write
$$
                     f_a=C_0 f_z+D_0(A,B).
$$
These matrices are over $K$. For the three gradient pairs at $f_z=0$ one has $f_a=0$. Indeed for a partial derivative $\partial$ take $p=0,q=I\partial$ with all auxiliary slots zero. For the radial pair take $p=0,q=-I\mathcal E,h=-6I$ and the other auxiliary slots zero. Substitution in the lift verifies both prescriptions. In each case the parts of $R_p,R_q$ independent of $1/\lambda$ vanish as well.

Thus the trace equation has derivative part only in $b_0$, since trace commutes with derivatives and the homogeneous traced output lies in $\mathcal G$. Its order-zero dependence on $b_1,b_2$ comes only from
$$
 B_0=\left(-\tfrac53\operatorname{Tr}(B_{\le4}/\lambda),\
                      10\operatorname{Tr}(A/\lambda)\right).           \tag{11}
$$
Here the subscript takes degrees through four. This follows by summing the two residuals, using linearity of the 180 by 180 solve, and the gradient check above.

Give the equation rows weights $1,0$ for trace and kernel respectively, and the unknowns weights $2,1,1$. Count order in a column by adding row weight to the order of differentiation. The terms reaching the column weight give the matrix in the commuting symbols $\zeta,\alpha$ for $\partial_z,\partial_a$
$$
       \begin{pmatrix}
            \zeta+C_0\alpha & R_1 & R_2\\
            0 & \zeta+C_1\alpha & C_2\alpha
       \end{pmatrix}.                                                 \tag{12}
$$
The first block row uses (11). The second uses the nonconstant power coordinates of $f_a$. In both take zero right side, eliminate the same 28 controls and set $b_0=0$ to get the last two columns of blocks. Put
$$
       T=\begin{pmatrix} C_0&R_1\\0&C_1\end{pmatrix},
                 \qquad B'=\binom{R_2}{C_2}.
$$
The matrix with successive blocks $T^i B'$ starting at $i=0$ has ranks **918 and 925** for 102 and 103 blocks respectively. These too are maximal. The replay uses the first independent control columns at the center and eliminates by the inverse minor. A basis of rows annihilating $\mathcal G$ modulo the test prime can always be lifted locally by a unit pivot minor for the gradients.

Let $\mathscr D$ be the ring of differential operators in $z,a$ over $K$. Form the right module
$$
             \mathcal L=\mathscr D^{925}/\mathcal P\mathscr D^{934}.
$$
Filter it by the row weights just used. Its associated graded is a quotient of the cokernel of (12) over $K[\zeta,\alpha]$. Indeed right multiplication of a column by an operator gives the indicated product of leading symbols whenever that product is nonzero.

In degree zero at most 900 generators remain. In weighted degree $k\ge1$, eliminate every $\zeta$ by the first two block columns. This leaves a vector of size 925 on $\alpha^{k-1}$ in the first block and $\alpha^k$ in the second. Multiplying such a vector by $\zeta$ and reducing in the next degree acts by $-T$. Thus the last block column and its multiples remove at least the span of $T^iB'$ for $0\le i<k$. No generator remains from degree 103 on. The dimension bound over $K$ is
$$
                    900+\sum_{k=1}^{102}(925-9k)=47973 .
$$
The two right actions $v\mapsto-v\partial_j$ are commuting connection operators. To construct them one can first use leading relations to reduce to the finite spanning list, keeping lower-order terms throughout. Enforce the original relations and commutation on the list, closing the subspace of relations under both actions until stable. More explicitly, use representatives for the list in the free module and reduce their right derivatives to define provisional actions with the right Leibniz rule. Include the degree-zero free basis elements in the list, adjoining redundant entries if needed. Impose that each list element is obtained from these generators by its representative, that the columns vanish, and that the two actions commute on the list. All imposed relations map to zero in $\mathcal L$. On the stable quotient the actions give a right module generated by the original elements satisfying the presentation, hence the inverse map from $\mathcal L$.

There is now one exact test for this construction,
$$
                 [y]=0\quad\text{in}\quad
                 \mathcal L/(\mathcal L\partial_z+\mathcal L\partial_a). \tag{13}
$$
Indeed tensor the presentation on the right with the left module $K=\mathscr D/(\mathscr D\partial_z+\mathscr D\partial_a)$. Right exactness identifies the displayed space with $K^{925}/\mathcal P K^{934}$ as constant vector spaces. The same reasoning works with complex constants. Normalized trace allows finite algebraic extensions. The quotient in (13) is top de Rham cohomology **over the field**. The bound is on the connection rank, with no claim of such a bound on that cohomology.

## Replay and next calculation

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_nodal.py
~~~

Use Python 3.10 or later with python-flint 0.9, NumPy and SymPy. The replay handles all conjugates together by multiplication matrices, without choosing roots numerically. It checks the critical algebra, both tangencies including the discarded rows, node evaluations, trace matrices, regular output ranks, and the block ranks for (12). Products of large matrices use modular arithmetic. The integer arrays use reduced entries or short sums of products, all within signed 64-bit range. The geometric and differential arguments require review.

The next problem is to compute the part of $\mathcal L$ actually reached by the right sides. In particular compare with the relative cohomology of the resolved [plane surface](cyclic-prym-wave-slopes.md) with the critical curves removed. The critical levels were selected using the elliptic pencil, so a description by its periods could be much smaller than the filtered presentation. A single passing nonzero combination in (13) suffices. Failure there would concern only this construction.

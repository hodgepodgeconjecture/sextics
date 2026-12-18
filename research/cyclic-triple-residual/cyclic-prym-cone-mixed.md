# A cone with two motions on an enlarged family

**Construction for review.** There is an algebraic family of sextics, containing the protected line in its closure and leaving the cubic pullbacks, on which we construct **presentations over**
$$
                       \mathbb C[s_1,s_2]/(s_1,s_2)^3 .
$$
The two first derivatives have nonzero invariant trace. The ambient displacement is an ordinary algebraic parameter. We have a surface only through quadratic order in $s_1,s_2$. We give four remaining functions of two variables for the local extension problem. This falls short of the actual surface needed for [propagation](cyclic-prym-cubic-locus.md) and the [protected certificate](../../data/cyclic-triple-residual/instance.rec).

On the original sextic a general fixed first displacement lifts over an actual **fourfold** of presentations. On a dense open of this fourfold all six motion pairs give independent averaged traces in $W$. The second obstruction is a **closed two-form** on the fourfold. It must vanish as a tensor along a surface. Vanishing of its pullback to the surface alone is weaker.

This builds on the [parity surface](cyclic-prym-cone.md), the [two-motion test](cyclic-prym-determinant-pair.md) and the use of one moving presentation in the [off-paired proof](https://github.com/hodge-computer/sextics/blob/01e2d01b0cf5a2fba39c1446c5fc478a3decb18f/data/off-paired/solution.md) by `fqlx`. Prepared with OpenAI Codex assistance.

## A multiplication test for the cone

Use $V=w^2/u,\ B=u^2/w$ and a star for substitution $u^3=VB^2,\ w^3=V^2 B,\ uw=VB$. In the [cone presentation](cyclic-prym-cone.md#a-nonzero-trace-on-each-germ) now let $V,B$ be arbitrary linear forms in $v,x,y,T$. Suppose
$$
   F^*|_{V,B}=f_0 f_1+f_2 f_3
$$
for four cubics in these four variables forming a regular sequence. Assume $F$ defines a smooth complex sextic and is invariant under the opposite cube rotations of $u,w$. Use $M=[N,c]$ with
$$
       N=\begin{pmatrix} V&w\\ w&u\\ u&B\end{pmatrix}.
$$
As before the difference between $F$ and its restriction is a determinant with a quartic third column $c$. The lifts by the minors can be made polynomially in all the entries. Write $A=\mathbb C[v,x,y,T]/(f_0,f_1,f_2,f_3)$.

For two motions $X,Y$ fixing $F$ to first order put
$$
                  \Lambda(X,Y)=X_V Y_B-X_B Y_V.
$$
For any rotation-invariant sextic $P$, the product of $P$ with the two-motion trace survives in degree 24 of the Jacobian quotient **if and only if**
$$
                       P^*|_{V,B}\ \Lambda(X,Y)\ne0\quad\text{in } A_8.       \tag{1}
$$
This holds linearly on sums of products. It tests traces even before integrability is known.

To prove this, use the [homotopies and detection](cyclic-prym-determinant-pair.md#a-complex-and-its-homotopies) for the determinant plus two products. The complex, the regular sequence of spatial derivatives and the connecting maps apply without equal entry degrees. The grading for the trace is as in the cone presentation. The criterion also applies after multiplying the initial cycle by $P$, since all the homotopies are spatial polynomial-linear. By regularity of the four cubics it suffices to work in $R=A[u,w]$ with traceless cycles
$$
       S M=M U
       \qquad\text{modulo}\qquad ((M Z)_0,(Z M)_0).
$$
Here the subscript removes the scalar part. Map a cycle to the first two entries of the last row of $U$ in $\operatorname{coker}N^{\mathsf t}$. Boundaries map to zero.

This map is injective on homology. When the row class vanishes, subtract a boundary and add the same scalar matrix to both sides to make the last row of $U$ zero, keeping equal traces. Then $S N=N U_2$ with $U_2$ the top left block. The ideal $I$ of the three minors of $N$ contains $u^3-VB^2,w^3-V^2B$, a regular pair by monicity in separate variables. The Hilbert–Burch complex is exact, so $N$ is injective and $\operatorname{coker}N=I$ via signed minors. Every endomorphism of $I$ is multiplication by an element of $R$. Indeed for the regular pair $a,b$ one has $b\phi(a)=a\phi(b)$, giving $\phi(a)=ra$ and then $\phi(z)=rz$ by cancellation. Thus
$$
             S=rI_3+N D,\qquad U_2=rI_2+D N
$$
for a two by three matrix $D$. Subtract $(MZ,ZM)$ for $Z$ with first rows $D$ and last row zero. Equality of traces forces $r=0$. The remaining column in $U$ vanishes by injectivity of $N$. Project back to the traceless parts.

The cokernel of $N^{\mathsf t}$ is free over $A$ on $e_1,e_2,e_3=w e_1$. The relations imply the following actions, which conversely commute and satisfy the original relations on this free module.
$$
 \begin{array}{c|ccc}
        &e_1&e_2&e_3\\\hline
 u&-B e_2&-e_3&VB e_1\\
 w&e_3&-V e_1&-VB e_2
 \end{array}
$$
Thus $u^3,w^3,uw$ act by the starred substitutions. For the cycle of the two motions, $U=(Y'X)_0$ with prime denoting the derivative of the adjugate. Its calculation uses the last row of $Y'$, namely $(wY_B,-B Y_V-VY_B,uY_V)$. The resulting row class is $\Lambda(X,Y)e_3$. This proves (1).

## The first displacement

Let $k=5/7$ initially. Write the starred sextic on the [original line](cyclic-prym-cubic-locus.md) as
$$
 \begin{aligned}
 F_k^*&=(T^3+L/2)^2+C,\qquad L=k(VB^2+VBy+vxy),\\
 C&=V^4 B^2+V^2 B^4+v^6+x^6+y^6
       +k(VB^2vxy+V^2B^2xy+VBvy^3)-L^2/4 .
 \end{aligned}
$$
Take $V,B$ linear in $v,x,y$ and $D,f,g$ ternary cubics satisfying
$$
                         C=D^2+fg.                                    \tag{2}
$$
Use the cubics $T^3+L/2\pm iD,f,g$ in (1). Put $R_0=\mathbb C[v,x,y]/(D,f,g)$. At both [lifted seeds](cyclic-prym-cone.md#a-cone-and-eight-scalar-equations), the products of the three cubics by ternary cubics have rank 27. For regularity the replay checks that the products with ternary quartics span degree seven. This excludes any common projective zero. The rank in degree six follows by the three Koszul relations. Hence $R_0$ has Hilbert function $(1,3,6,7,6,3,1)$ and $A=R_0[T]/(T^3+L/2)$.

Use all 22 normalized $H$ and 15 possible $G$ of the [displacement calculation](cyclic-prym-cone.md#a-common-displacement-over-the-surface), writing $H,G$ also for their starred forms. Consider
$$
   F_k+\lambda T H+\lambda^2 T^2G,\qquad t=\lambda T .
$$
Write $c_0=(V,B,D,f,g)$ for the 36 central coefficients and $e=(b_1,b_2,Q,l,m)$ for 20 first coefficients, two scalars and three ternary quadrics. Set
$$
 \begin{aligned}
 V_t&=V+t b_1,\quad B_t=B+t b_2,\quad \partial=b_1\partial_V+b_2\partial_B,\\
 D_t&=D+tQ,\quad f_t=f+t l,\quad g_t=g+t m,\\
 \mathcal R&=(C+tH+t^2G)(V_t,B_t)-D_t^2-f_tg_t .
 \end{aligned}
$$
The first two equations are $[t^0]\mathcal R=[t^1]\mathcal R=0$. For $j=0,1,2$ take the matrices
$$
 J_j=(-C_V,-C_B,2D,g,f)
       \quad\text{on ternary forms of degrees}\quad
                (1-j,1-j,3-j,3-j,3-j)
$$
with negative degrees omitted. At both seeds the ranks are $28,20,9$, the maximal possible. Thus (2) gives a smooth fivefold after taking a slice by the three rotations preserving $D^2+fg$. Indeed their infinitesimal changes account for the entire kernel with $V,B$ fixed, and the tangent projects injectively on the slice to the six linear-form coefficients.

The first equation after (2) is $J_1 e=H$. Its one obstruction is
$$
               \rho_H=[H]\ \in\ (R_0)_5/\langle C_V,C_B\rangle .
$$
It vanishes at every nearby parity point by the [binary calculation](cyclic-prym-cone.md#a-common-displacement-over-the-surface). Parity negates $x,y,B,f,g$, with the indicated action on the target entries combined with substitution in the arguments. The even tangent space on the fivefold has dimension two, the odd one three. This follows also by counting the fixed variables and equations in (2) and removing the one fixed rotation. The differential $d\rho_H$ as $H$ varies spans the three odd covectors by the replay. Concretely if $q$ annihilates $J_1$ and $N_1$ is the matrix solving for the 22 first columns at the seed, compute
$$
                          q(dH-dJ_1 N_1).
$$

In particular for $H_*=v^2u^3$, starred $v^2VB^2$, and also for general $H$, the locus $Y_H=(\rho_H=0)$ is smooth of dimension four near the seed. All four parameters lift simultaneously through first order with the **same** $H$. The tangent on $Y_H$ has two even and two odd directions.

For $H_*$ the map
$$
                   \Lambda\colon \bigwedge^2 T Y_H\longrightarrow (R_0)_2
$$
has rank six at both seeds. At a seed the 13 box labels of $T$-exponent two in $W$, after dropping $T^2$ and restricting, span two dimensions of $(R_0)_4$. The 15 $G$ span four. These are the odd and even parts, respectively. The two same-sign motion pairs are detected independently by the 13 labels via (1). Along an odd tangent in $Y_H$ the ranks increase to six for each system at a general nearby point. For this test adjoin the restricted columns to $J_2$ to obtain a matrix $M_0$, then take its derivative from kernel to cokernel. The ranks of these derivatives are four and two, respectively. Nonzero minors in this test give the corresponding larger minors along an arc by taking their first possible Taylor coefficient. The two tests even work for the same odd tangent.

All these maximal ranks persist for general $H$ by openness, using the smooth incidence with the first equation. Since $A_8=T^2(R_0)_6$, the perfect multiplication pairing and (1) now give **six independent invariant traces** at a general point of $Y_H$. The 13 labels have the required parity including the spatial volume. The traces before averaging are fixed by the rotation of $T$ since the central presentation uses $T^3$. These are actual motions on the original fourfold and give support in $W$ by cutting parameter surfaces. The same assertion about support does not follow from a truncated displacement.

## The closed obstruction form

The second coefficient on $Y_H$ is
$$
            E=G+\partial H+\tfrac12\partial^2 C-Q^2-lm.
$$
Allow $t^2$ times three ternary linear forms in $D_t,f_t,g_t$. The obstruction to solving the second equation is exactly $[E]\in(R_0)_4$, of dimension six, since the new variables enter by $J_2$. Using the Grothendieck residue for $D,f,g$ in $v,x,y$, put
$$
                     \omega=\operatorname{Res}_{D,f,g}
                                      \big(E\,dV\wedge dB\big).       \tag{3}
$$
Here $d$ acts in the four parameters and the fixed ternary volume in the residue is implicit. The form vanishes at a point exactly when the second equation is solvable there, on the open where $\Lambda$ is invertible. This follows by complete intersection duality. In particular every $H$ with the above open conditions allows $G$ solving the equation at a general point. To move a surface one needs a single $G$ along the surface.

Here is a direct proof that $d\omega=0$. Change the three cubics by a fixed linear substitution so $D_t^2+f_tg_t=\sum h_i(t)^2$. This changes residue normalization by a constant. Write $\Xi_t=dV_t\wedge dB_t$. Because $C,H,G$ depend on the parameters only through $V_t,B_t$,
$$
 d\mathcal R\wedge\Xi_t=-2\sum_i h_i(t)\,dh_i(t)\wedge\Xi_t
                        = t^2 dE\wedge\Xi_0+O(t^3).
$$
Modulo $t^2$ the syzygy on the right before expansion is Koszul. Indeed reduce to $t=0$, subtract lifted Koszul relations and apply the same argument to the coefficient of $t$. Subtract those relations also before taking the next coefficient. It follows that $dE\wedge\Xi_0$ is in the ideal of the three central cubics. Also $dh_i(0)\wedge\Xi_0$ belongs to the ideal of the other two. Differentiating (3) in the residue integral now gives zero. The term with $dE$ vanishes by the first inclusion. Each term from the denominators has one squared denominator and cancels some other denominator by the second inclusion. Its residue is zero as well. Differentiating on a fixed local residue cycle is valid after shrinking around the point, since the three denominators stay nonzero there and the isolated complete intersection persists.

## Passing to ordinary displacements

For $H=H_*$ there is a stronger lift. The following construction also works for general $H$. Set $\mu=\lambda^3$. Use
$$
 (S')^2+(D_t+t^2d_1)^2+(f_t+t^2d_2)(g_t+t^2d_3)
$$
with $d_i$ ternary linear forms. Start with $S'=T^3+L(V_t,B_t)/2$ and add an arbitrary quaternary cubic correction. First eliminate the 20 coefficients of $T$-exponent at least three in the difference between the restricted sextic and the presentation. At $\lambda=0$ the correction is zero and its derivative for these equations is triangular and invertible by the term $2T^3$. This solves uniquely in the local algebraic implicit chart. The correction is $O(\lambda^3)$ since the uncorrected error has coefficients divisible by $\lambda^j$ at exponent $j$.

Keep the coefficients of exponents $0,1,2$, dividing by $1,\lambda,\lambda^2$, respectively. These are regular in the implicit chart. At $\lambda=0$ the 64 scalar equations are exactly
$$
 [t^0]\mathcal R=0,\qquad [t^1]\mathcal R=0,\qquad
                     E-J_2(d_1,d_2,d_3)^{\mathsf t}=0.                 \tag{4}
$$
In fact the divided equations are invariant under replacing $(\lambda,T)$ by $(\zeta\lambda,\zeta^{-1}T)$, $\zeta^3=1$, by uniqueness in the first elimination. Thus the error from (4) is $O(\mu)$.

The first 49 equations at the seed have full rank in $z=(c_0,e)$, by $J_0,J_1$ and $d\rho_H\ne0$. Solve these equations and nine independent rows of the last block, leaving seven variables. Take a parity-stable slice removing three rotations as before. The local problem in the remaining four coordinates is
$$
                 \mathcal B(r_1,r_2,s_1,s_2)=0,\qquad
                 \mathcal B\ \text{has six components}.               \tag{5}
$$
Here $r$ is even and $s$ odd. There are four even target components and two odd ones, as in the parity counts for $(R_0)_4$. These steps use fixed invertible minors, so apply in families with $k,\lambda,H,G$ varying.

For a precise chart choose the right inverse of the negative derivative of the first 49 residuals by pivot columns. Use its image as the 49 correction directions in $z$. Use four tangent lifts $T_1,\ldots,T_4$ of a basis in the six linear-form coefficients on $Y_H$, the first two even. In the affine space based at the seed vary $z$ by these four vectors times $r,s$, plus the 49 corrections. This fixes a slice since the kernel with the first six entries fixed consists of the three rotations. Choose parity eigenvectors lifting the modular vectors of the replay, possible by the full ranks and splitting into signs. Coordinate pivot splittings respect the signs. One can keep this chart fixed in nearby equations.

Seek a surface jet with $r(0)=0$ and $r$ quadratic in $s$. Specify $r$ by its values $\alpha_j$ on $(1,0),(0,1),(1,1)$ for $j=1,2,3$. These six numbers determine $r$ uniquely. Require
$$
                 \mathcal B(r(s),s)=0\bmod (s_1,s_2)^3.               \tag{6}
$$
We have four even values at zero, four first derivatives of the odd components and twelve second coefficients of the even components. These **20 equations** use the 15 entries of $G$ and six of $\alpha$. At $\lambda=0$ they are affine linear in $G$ for fixed $\alpha$. At the two modular seeds we obtain the following solutions, in the column order `SECOND` of the [replay](cyclic_prym_cone.py).

| Prime | $G$ | $\alpha_1,\alpha_2,\alpha_3$ |
| --- | --- | --- |
| 37 | 24,31,34,5,21,13,24,22,17,5,35,1,7,4,24 | (36,19), (22,6), (12,15) |
| 61 | 42,56,52,46,30,31,40,29,59,55,53,33,20,23,39 | (31,26), (16,59), (29,34) |

The first eight equations have rank eight in $G$. At the solutions the even derivative of (5) in $r$ has rank two, and the Jacobian of (6) in $(G,\alpha)$ has **rank 20**. One way to find the solutions is to homogenize the eight equations on $(1,G)$ and use their eight-dimensional kernel. Stack the two even derivatives and the three quadratic columns on this kernel, as a four by five matrix depending linearly on one kernel vector. Seek rank two with the first two columns independent. Fixing $\alpha_1$ first cuts out a linear kernel on which one can solve the next four rows by a small determinant, then check the last column.

Fix one free entry to lift the rank-20 solutions by Hensel's lemma after lifting the central seeds. The chart and tangent choices can be taken over algebraic numbers integral at the chosen primes by the indicated splittings. All algebraic implicit steps with nonsingular minors have algebraic lifts, using the isolated solutions after fixing free entries. The nonvanishing of the minors persists in characteristic zero. Now vary $k,\lambda,H$ in the same algebraic implicit system, keeping $G,\alpha$ independent of the motions. This proves existence on a dominating component near each seed. In particular we have actual nearby sextics with a two-variable presentation jet satisfying (6). At each seed the odd tangent pair is detected by a label by (1). Nonzero invariant trace persists by openness, since the spatial Jacobian ranks are constant on smooth sextics.

With $H=H_*$ fixed, take the irreducible coefficient family obtained in this way. Its closure contains the line since $\lambda=0$ is available for varying $k$. The first direction $T v^2u^3$ is outside the cubic tangents by [comparison of coefficients](cyclic-prym-cubic-locus.md#every-constant-direction-breaking-the-deck-action-works). More precisely the incidence of smooth arcs with this first direction along the line has constructible image containing an open in $k$. Thus one can use the same direction near Fermat. A flat projector on the enlarged family would force its germ along the line there to be confined to the cubic pullbacks as in the cited argument. For this application continue the projector on a smooth parameter space of the implicit solutions, along the component over $\lambda=0$ where the other parameters are regular. Its restriction to the line forces preservation of the transported $W$ projection. This contradicts the exhibited tangent. Hence an actual smooth surface on the general member with this trace would suffice for the protected problem.

There is a short description of what remains locally. Solve two even components of (5) for $r$ by the rank-two test. This gives an even graph $r=r(s)$ with the chosen quadratic part. On the graph the two other even functions start in degree at least four, and the two odd functions start in degree at least three. A surface through this point in this chart requires all four to vanish identically. In fact any reduced surface germ would have to fill the smooth two-dimensional graph. Condition (6) alone does not give this.

## What happens for these two solutions

For the displayed lifts themselves the next terms cut out an isolated point. At $\lambda=0$ in the **divided** equations the two odd cubics on the graph, in increasing degree of $s_2$, reduce as follows.

| Prime | First cubic | Second cubic | Sylvester determinant in replay order |
| --- | --- | --- | --- |
| 37 | 16,6,10,13 | 3,12,9,33 | 9 |
| 61 | 33,52,7,0 | 12,39,31,47 | 2 |

They have no common projective zero. The same holds at the characteristic-zero lifts and for nearby ordinary displacements on this branch. A nonconstant arc would give a common zero by its leading tangent. This is a local statement on the slice. At $\lambda=0$ without division there are of course actual motions.

Thus the smooth rank test for the quadratic conditions leads to a branch that needs changing to get a surface. One option is to let $H$ vary already in selecting solutions of (6), requiring both cubics to be zero as forms. Another is to use the [closed form on the actual family](cyclic-prym-cone-form.md) to look for a whole zero locus.

## Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_cone.py"
python3 -B "$d/cyclic_prym_cone_mixed.py"
~~~

Use Python 3.10 or later with python-flint 0.9 and NumPy. The [mixed replay](cyclic_prym_cone_mixed.py) uses ternary monomial coefficients in descending lexicographic order in $v,x,y$. Evaluation uses $(1,i,j)$ for $i+j\le6$, $i,j\ge0$ and one further diagonal for the regularity check. Interpolation at seven inputs is exact for the coefficients in $t$ and separately along any straight line of the unknowns. The matrices use the first independent columns and then rows for right or left inverses.

In (6) the nine second entries are eliminated using the fixed pivot rows. For each slope, first solve the quadratic coefficient in the 49 equations using the same right inverse as for the tangent computation. Then add the two even derivatives times $\alpha_j$. These give the last twelve equations. For the cubic check substitute all entries through degree two into the polynomial residuals of (4) and interpolate at thirteen inputs, since the degree is at most twelve. Eliminate the cubic errors in the first 49 and the nine pivot rows by the same derivatives. No cubic adjustment of $r$ is needed by evenness. The determinant uses the shifted rows of the two binary forms interleaved.

The modular equalities and ranks are finite checks. The trace criterion, lifting, closedness and characteristic-zero arguments are for review.

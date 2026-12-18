# A test for two motions of a determinant

**Theorem for review.** For a sextic expressed as a determinant of quadrics plus two products of cubics, one can detect the alternating trace of two motions **using just quartics and sextics**. Take the matrices modulo the four cubics. The test amounts to solving two simultaneous matrix multiplication equations with one unknown matrix of quartics. Inconsistency gives nonzero trace. The criterion also has a version before reducing by the four cubics.

The [construction and replay](cyclic-prym-determinant-motion.md) give a four-dimensional family with **six independent traces** on a general member of the 49-coefficient family having the cubic deck action. Each two-plane also has a simultaneous first-order displacement out of the cubic pullback locus. The construction on the cubic family alone detects the summand $W$. We need further motion to get the [protected sector](cyclic-prym-cubic-locus.md#the-three-summands-on-the-line).

This combines the determinant idea, the [surface supertrace](cyclic-prym-matrix-trace.md) and the determinant detection argument in the [off-paired solution](https://github.com/hodge-computer/sextics/blob/01e2d01b0cf5a2fba39c1446c5fc478a3decb18f/data/off-paired/solution.md) by `fqlx`. Prepared with OpenAI Codex assistance.

## The small test

Work over $\mathbb C$ with $R=\mathbb C[x_0,\ldots,x_5]$. Suppose
$$
 F=\det M+f_0f_1+f_2f_3
$$
defines a smooth projective hypersurface, where $M$ is a three by three matrix of quadrics and the $f_i$ are cubics. A motion $(X,\xi)$ has entries of the same respective degrees, is tangent to the presentation space and fixes $F$ to first order. That is,
$$
       \operatorname{tr}(P X)+f_1\xi_0+f_0\xi_1+f_3\xi_2+f_2\xi_3=0,
                       \qquad P=\operatorname{adj} M .
$$
Write $X'=(D\operatorname{adj})_M(X)$ and $A_0=A-\operatorname{tr}(A)I/3$ for removal of the scalar part. For a second motion $(Y,\eta)$ test over $\bar R=R/(f_0,f_1,f_2,f_3)$ the equations
$$
 \boxed{\qquad (M B)_0=(Y X')_0,\qquad (B M)_0=(Y' X)_0 .\qquad}          \tag{1}
$$
The entries of $B$ have degree four. In particular the subscripts here apply to the whole products. If there is no solution then the pair has nonzero supertrace in the degree-18 Jacobian quotient. If the $f_i$ form a regular sequence the converse holds as well. The test works linearly on sums of pairs. To infer support we require **actual motions on a smooth algebraic parameter space**, with the sextic fixed. One can cut down to smooth surfaces through an ordinary point with prescribed tangent planes there.

## Why the trace gives support

Take the graded tensor sum $D$ of the three odd factorizations
$$
       \begin{pmatrix}0&M\\P&0\end{pmatrix},\quad
       \begin{pmatrix}0&f_0\\f_1&0\end{pmatrix},\quad
       \begin{pmatrix}0&f_2\\f_3&0\end{pmatrix}.
$$
Thus a factor acts with the parity sign of the preceding factors, the first summand in each factor has even parity, and $D^2=F$. For the supertrace use total even minus total odd. Use $\operatorname{str}((dD)^8)$ with six spatial derivatives and the two parameter derivatives, modulo the six partials of $F$. The resulting coefficient is homogeneous of degree 18.

We specify why the [matrix trace proof](cyclic-prym-matrix-trace.md#identifying-the-supported-class) works for these unequal degrees. The regularity argument over the discrete valuation rings is unchanged. Write $U$ for the block from odd to even, $g=U^{-1}dU$ off $F=0$. Spatial scaling satisfies $U(t x)=t^A U(x)t^{-B}$ for constant diagonal matrices $A,B$. Indeed for $D$ on the total space one uses $t^3$ times conjugation by the diagonal action with weights $-1,0$ in the first factor and zeros on the others. The identity
$$
   \frac{\operatorname{str}((dD)^8)}{F^4}
           =8\frac{dF}{F}\wedge\operatorname{tr}(g^7)
$$
still holds. In contracting with the spatial Euler field, put $C=U^{-1}AU$. The extra term uses
$$
 \iota_{\rm Euler}\operatorname{tr}(g^7)
     =7\operatorname{tr}((C-B)g^6)
     =7d\operatorname{tr}((C+B)g^5)
$$
by $dC=Cg-gC$ and $dg=-g^2$. Its product with $dF/F$ is exact. Hence the Euler contraction has the class of $48\operatorname{tr}(g^7)$ on the punctured cone complement times the parameter surface. The left hand side after contraction descends. The cokernel on the hypersurface also descends, using the twists given by $A,B$. The same normal circle integral and hyperplane kernel argument identify the primitive residue component in degree four on the hypersurface and two on the surface with a component of the third Chern character, up to a nonzero constant. In particular nonzero trace for an actual pair gives a nonzero supported $(1,3)$ class as there.

## A complex and its homotopies

Use the following version of the Gulliksen–Negård complex, from degree four on the left to zero on the right. All matrices are three by three.
$$
 R \xrightarrow{d_4} {\rm Mat}
 \xrightarrow{d_3}\mathfrak{sl}_3\oplus\mathfrak{sl}_3
 \xrightarrow{d_2} {\rm Mat}\xrightarrow{d_1} R ,
$$
$$
 \begin{aligned}
 d_4(1)&=P,\qquad d_3(B)=((MB)_0,(BM)_0),\\
 d_2(S,T)&=SM-MT,\qquad d_1(Y)=\operatorname{tr}(P Y).
 \end{aligned}                                                        \tag{2}
$$
Here $\mathfrak{sl}_3$ denotes traceless matrices. The complex identities use $MP=PM=\det(M)I$. We need no height assumption on the minors. For a direction $X$ use the degree-raising operator $L_X$, in order from degree zero to degree three,
$$
 \begin{aligned}
  1 &\mapsto X,\\
  Y &\mapsto ((Y X')_0,(Y' X)_0),\\
  (S,T)&\mapsto T X'-(S X)',\\
  B&\mapsto\operatorname{tr}(B X).
 \end{aligned}                                                        \tag{3}
$$
Then $dL_X+L_Xd=\operatorname{tr}(P X)I$. To check at degree one use
$$
 M X'+X P=X'M+P X=\operatorname{tr}(P X) I
$$
and $\operatorname{tr}(Y X')=\operatorname{tr}(Y' X)$ by the second derivative of the determinant. At degree two use $(S M-M T)'=T P-P S$ by covariance for traceless $S,T$. For example the first component before removing its scalar part is
$$
        M T X'-M(SX)' + (SM-MT)X' =
                  \operatorname{tr}(P X)S-\operatorname{tr}(P S X)I .
$$
The second is $(T X'-(S X)')M+(TP-PS)X$, with the same scalar correction. At degree three use $(M B X)'=\operatorname{tr}(B X)P-B X P$. The two ends follow at once.

Let $K$ denote (2) tensored with the Koszul complex on $(f_1,f_0,f_3,f_2)$. Include the usual tensor signs. For $v=(X,\xi)$ set
$$
        L_v=L_X+\xi\wedge(-),\qquad \partial L_v+L_v\partial=d_v F
$$
with $\partial$ the total differential. Here $d_v F$ means the presentation derivative. This includes the six spatial directions given by the derivatives of the thirteen entries. For two vertical directions $v,w$ the element $L_vL_w(1)$ is a cycle in $K_2$.

## Detection by a regular sequence

Put $J=(F_{x_i})$. Smoothness makes the six partials a regular sequence. All homology of $K$ is killed by $J$ by the homotopies, so is supported at the origin. It follows that $H_i(K)=0$ for $i>2$. Indeed localize at the origin. Descend from degree eight. Once all higher homology is zero, $K_i/\partial K_{i+1}$ has a free resolution of length at most $8-i$. It has positive depth for $i>2$ by the depth lemma, so has no nonzero finite length submodule.

The operators $L_v$ anticommute up to homotopy. For clarity the anticommutator commutes with $\partial$. On 1 its value is a boundary. The Koszul part cancels, and for the matrix part differentiate $M P=P M=\det(M)I$ twice to obtain
$$
  \big((Y X'+X Y')_0,(Y' X+X' Y)_0\big)
      =-d_3\big((D^2\operatorname{adj})_M(X,Y)\big).
$$
Extend this first lift inductively to a null homotopy. In degree $j>0$ subtract the part from the preceding lift. The remainder takes values in cycles of degree $j+2$, which are boundaries by the vanishing just proved. The source is free, allowing the next lift.

Now start with the cycle $L_vL_w(1)$ and apply the six spatial homotopies in succession, each time passing to the quotient by the next partial. At each step a cycle maps to a cycle over the new quotient. If its new class is zero the old class was zero. Indeed the connecting homomorphism for multiplication by that partial takes the new class back to the old one. Multiplication is injective on the chain modules at that step by regularity. Thus the original class is nonzero exactly when the final element in $K_8/JK_8$ is nonzero. After reduction by $J$ all eight operators act on homology and anticommute there. Consequently the alternating sum over the eight directions gives $8!$ times this element up to sign. These arguments work for linear combinations of initial cycles as well.

## Identifying the alternating sum

For the matrix factor of $D$ let $D_A$ denote its derivative in a matrix direction $A$. By (3) one has
$$
 \begin{aligned}
 L_H L_C L_B L_A(1)
   &=\operatorname{tr}(H A' B C')-\operatorname{tr}(H' A B' C)\\
   &=\operatorname{str}(D_H D_A D_B D_C)
 \end{aligned}
$$
for matrix directions $A,B,C,H$. Indeed the trace corrections from the two traceless parts cancel and the last prime may be moved by symmetry of the second derivative. Alternation gives the negative of the matrix supertrace in the order of the four operators. On each Koszul pair the analogous alternating product is $2df_i\wedge df_{i+1}$ for $i=0,2$, equal to the product factor supertrace. For the full supertrace only the distribution $(4,2,2)$ contributes. An odd number of derivatives on one factor has zero supertrace, a missing factor has supertrace of the identity zero, and more than two derivatives on a product factor vanish by alternation. Thus both calculations give the same shuffle sum up to the one overall sign.

This proves that the exact test before reducing by the four cubics is nonvanishing of $[L_vL_w(1)]$ in $H_2(K)$. Project to the complex (2) over $\bar R$ by killing the positive Koszul degrees. The image of the cycle is exactly the right side of (1). Inconsistency of (1) suffices. When the cubics are regular the Koszul augmentation is a quasi-isomorphism, preserved by tensoring with a bounded free complex. This proves the converse.

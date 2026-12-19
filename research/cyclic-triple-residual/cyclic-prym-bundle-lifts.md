# Normal extensions of bundles and the complete trace

**Finite test for review.** On the [fixed sextic](../../data/cyclic-triple-residual/instance.rec) the [surface correspondence problem](cyclic-prym-commuting-pencils.md#exact-surface-test) can be posed entirely on the spatial sextic and finitely many thickenings. The complete pairing uses just one normal derivative. A simple bundle, of any rank, requires lifts only through order six. Given lifts through order five of a simple bundle other than a line bundle, there is exactly **one** value of the last coefficient of the sextic for which this lift continues. We need the prescribed value, with the pairing still nonzero **along** its fiber.

We give a cubic Clifford example on the protected polynomial. Its first-order trace has rank four in one test. Already the scalar part of the next equation forces rank zero for the specified motions. We give the [rational replay](cyclic_prym_bundle_lifts.py) to locate the loss. The [full wave equation](cyclic-prym-wave.md#the-moving-term) and the certificate remain open. Prepared with OpenAI Codex assistance.

## Statement

Use $K=\overline{\mathbb C(a,b)}$, with $a,b$ algebraically independent. Write $z=(u,v,x,y,w)$ and
$$
 \begin{split}
 F_\lambda&=M+LT^3+\lambda T^6,\qquad X=(F_1=0),\\
 L&=\tfrac57(u^3+uwy+vxy),\\
 M&=\sum z_i^6+\tfrac57(u^3vxy+u^2w^2xy+uvy^3w).
 \end{split}
$$
Take $R=(T=0)$ on $X$ and $R_j=(T^{j+1}=0)$ there. Both $X$ and $R$ are smooth, $K_X=0$ and $K_R=\mathcal O_R(1)$. Work over $K$ unless specified. Let $E$ be a vector bundle on $R$ with
$$
             H^i(R,E(t))=0\qquad(i=1,2,\ t\in\mathbb Z).
$$
Thus $E$ is arithmetically Cohen–Macaulay (ACM). Let $s$ be the difference of largest and smallest degrees of minimal generators of its graded section module. Require compatible vector bundles $E_j$ on $R_j$, starting at $E_0=E$, through order $6+s$. If $E$ is simple, meaning $\operatorname{End}_R(E)=K$, it suffices to require them through order six.

Write $\alpha,\beta\in H^1(\operatorname{End} E)$ for the parameter derivatives in the $a,b$ directions (Kodaira–Spencer classes). Derivations extend uniquely to the algebraic extension in characteristic zero. Through order one there is a canonical splitting in the given coordinates by spatial projection, since $F_1=M\bmod T^2$. Denote the difference of $E_1$ from the pullback of $E$ by $\theta\in H^1(\operatorname{End} E(-1))$, using the identification on $R$. For example use the coefficient of $T$ in transition functions, multiplied on the right by the inverse at zero. Write $\int_R$ for Serre trace in degree three with coefficients in $K_R$.

Then the following single condition, for some such data with the required lifts, is **equivalent** to existence of a surface correspondence hitting the protected pair $V$:
$$
              \boxed{\quad\int_R vx\,\operatorname{tr}(\theta\alpha\beta)
                                      \ne0.\quad}                     \tag{1}
$$
Products are cup products with composition. This is sufficient for a protected certificate. No simplicity hypothesis is needed for the equivalence. No implication from the certificate to the surface route is assumed.

## Why finitely many lifts suffice

Set $S=K[z]$. For a bundle on $R_j$ take all twisted sections $N_j=\bigoplus_t H^0(R_j,E_j(t))$. At each step the restriction onto $N_{j-1}$ is surjective, with kernel $N_0(-j)$ via $T^j$, by the ACM vanishing. In particular $N_j$ is free over $K[T]/T^{j+1}$ with basis given by arbitrary homogeneous lifts of a vector space basis of $N_0$. This follows by filtering by $T$ and using the preceding kernel description successively. The graded $S$-module $N_0$ is finitely generated and maximal Cohen–Macaulay over $S/(M)$, by the section module description of local cohomology and the same vanishings.

Over $S$ it has a graded free resolution of length one by the depth formula. Thus there are maps
$$
        G_0(-6)\xrightarrow{V_0}G_1\xrightarrow{U_0}G_0
               \longrightarrow N_0\longrightarrow0,
       \qquad U_0V_0=V_0U_0=MI .
$$
Here exactness is asserted at $G_0,N_0$, and $U_0$ is injective over $S$. Use a minimal presentation. Multiplication by $M$ factors as displayed because it kills the cokernel, and the second equality follows by injectivity.

Likewise $N_{n-1}$ has a presentation $U$ over $S[T]/T^n$ with these same shifts, with $UV=VU=F_\lambda I$ modulo $T^n$, whenever the bundle is given for that coefficient. Indeed lift generators, then generators of the kernel. Flatness over $K[T]/T^n$ gives exact reduction on the kernel and its flatness. Lifting the free basis at zero therefore gives a free basis of this kernel over the truncated polynomial ring, by the finite filtration. A presentation already chosen one step earlier can be lifted in this procedure. Conversely such matrices give the required bundles. The cokernel has graded pieces for the $T$ filtration equal to the shifted $N_0$ since $U_0$ is injective. Locally lift a basis of $E$ and use these pieces to see freeness on the thickening.

Lift $U,V$ arbitrarily one further step and form the two errors
$$
       UV-F_\lambda I=T^n A,\qquad VU-F_\lambda I=T^n B
                           \pmod{T^{n+1}}.
$$
We have $A U_0=U_0 B$, hence a homogeneous map $\bar A:N_0\to N_0(6-n)$. Its class modulo maps factoring through graded free $S/(M)$-modules is exactly the obstruction. Indeed corrections at order $n$ change $A$ by $U_0 V_n+U_n V_0$. The second summand factors on the cokernel via a free module since $V_0 U_0=MI$. Conversely any factor through a free module has this form on the cokernel. Lift the first map of the factorization to a polynomial matrix $H$ on $G_0$. Then $H U_0=M J$ and hence $H=J V_0$ by cancellation over $S$. Lift the second map to $G_0$ with the indicated shifts. The remaining difference with $A$ has image in $\operatorname{im} U_0$, giving the first summand. After correcting $A$ to zero the other error vanishes by injectivity. This proves the obstruction assertion with no assumption on ranks or generic matrices.

For $n>6+s$ even the map $\bar A$ vanishes by degrees. For a simple bundle there is no map of negative degree. Otherwise multiply by an appropriate nonzero positive-degree section to get a nonzero scalar endomorphism vanishing on its zero divisor. Here graded maps and twisted bundle maps agree by the section module construction. At $n=6$ for a simple bundle other than a line bundle the obstruction space consists of scalars, with the identity nonzero. Otherwise the identity would factor through a sum of twists of $\mathcal O_R$. By simplicity a single term would split off $E$ from one line bundle. The data through order five are independent of $\lambda$ and the error at order six changes by **minus** the change in $\lambda$ times the identity. This gives the unique value in $K$. The assertion concerns the extension step even when the member for that value is singular away from $R$.

For clarity, infinite continuation for the prescribed smooth $X$ gives an actual ACM bundle on $X$. Take the degreewise inverse limit $N$ of the $N_j$. It stabilizes in each degree by the lower bound on degrees of $N_0$. The filtration shows $T$ is injective, $N/TN=N_0$ and $N/T^{j+1}N=N_j$. Lifts of homogeneous generators of $N_0$ generate $N$ by induction on degree. Thus $N$ is finite over $S[T]/(F_1)$ and has depth five at the vertex. Sheafification gives a vector bundle by smoothness and the depth formula, with the required restrictions and ACM vanishings. This argument uses compatible bundles. A system of classes in Grothendieck groups alone would require care, as in [Bloch, Esnault and Kerz, Remark 1.3](https://arxiv.org/abs/1310.1773).

## Identification of the pairing

Spread a bundle on $X_K$ over a smooth open of a smooth projective surface $B$ with function field finite over $\mathbb C(a,b)$. All matrices for the algebraized bundle have a common finite field of definition since the module is finitely presented. Extend the bundle on $X\times B$ as a coherent sheaf and take its third Chern character, a rational cycle class of codimension three. The component in
$$
             H^3(X,\Omega_X^1)\otimes H^0(B,\Omega_B^2)
$$
can be calculated on the open by coherent cohomology, since a holomorphic two-form is determined at the generic point. For example take a finite locally free resolution on the product and use additivity. Over an affine open the component is the one obtained by projecting differentials to one $X$ slot and two base slots and taking cohomology along $X$.

Pair its first factor with $\gamma=[vx\,T(2T^3+L)]_X$ in type $(3,1)$. By the [normal lift calculation](cyclic-prym-contact.md#proof-of-2), $\gamma$ is the connecting class for a principal part of a three-form with simple pole on $R$. In the spatial splitting its tangential numerator there is $vx/3$ times the adjunction generator and its normal part is zero. Indeed the lift used for the pole is $(vx/3T)\partial_T$ and one contracts the volume of $X$ with the difference from a regular lift. By residue duality this pairing on $H^3(X,\Omega_X^1)$ is, up to a common nonzero factor,
$$
 H^3(X,\Omega_X^1)\longrightarrow H^3(R,\Omega_X^1|_R)
 \longrightarrow H^3(R,\mathcal O_R(-1))
                      \xrightarrow{\int_R vx\,\cdot}\ K.
$$
The middle arrow takes the conormal component in the splitting. Equivalently wedge the principal part with a one-form, use the residue sequence for top forms, and apply Serre trace.

Use the Chern character formula by powers of the Atiyah class, as recalled in the [introduction of Buchweitz and Flenner](https://arxiv.org/abs/math/9912245). We only need the vector bundle formula, with a common sign depending on convention. The three relevant components of the transition cocycle $dg\,g^{-1}$ are exactly $\theta,\alpha,\beta$ after restriction, in the normal and the two base slots. In the cube, the six signed products give the same cohomology class after taking their signs into account. For detail, differentiate $g_{ik}=g_{ij}g_{jk}$ twice in two distinct slots and multiply on the right by $g_{ik}^{-1}$. The two cross terms give the sum of the cup products in opposite orders, which is therefore a coboundary. Spatial trivializations of $\mathcal O(1)$ can be taken independent of $a,b$, so this also works with the normal slot. Thus the $1/6$ in the third Chern character gives precisely the trace in (1), up to convention, times $da\wedge db$. This computes the complete algebraic correspondence, including all terms of a resolution.

Conversely, by the [single-source result](cyclic-prym-single.md), a successful surface correspondence is nonzero on $\gamma$ in the reverse direction. Take a contributing component dominating the surface, passing to a finite cover to separate geometric generic components if necessary. Components over a proper closed subset cannot contribute a two-form at the generic point. The generic cycle is a curve in $X_K$. Its structure sheaf has leading Chern character the cycle in codimension three. One may see this on the projective product by Riemann–Roch for a resolution of the cycle, since the leading term of its derived pushforward is unchanged by sheaves with smaller support.

Now use the graded coordinate module of this curve over the homogeneous coordinate ring of $X_K$. After at most five syzygies in a graded free resolution the depth lemma gives a maximal Cohen–Macaulay module (or zero). Sheafifying gives an ACM bundle on $X_K$ by smoothness. The intervening sums of hyperplane line bundles contribute zero to the mixed component. Thus the bundle gives the required nonzero value up to sign, by spreading the finite exact sequence and restricting to an open of the surface. Its restriction to $R$ is ACM by the hyperplane sequence, and all the required lifts exist. This proves the equivalence.

## A normal cubic lift and its motions

Here is a small calculation toward (1), using the [matrix trace](cyclic-prym-matrix-trace.md) as the detector. Use indices starting at zero and let
$$
 Z=(u^3,v^3,x^3,y^3,w^3,uwx,uwy,v^2y,vxy,vy^2)^t.
$$
Choose a symmetric matrix $A$ by the following expression in **formal** slots $Z_i$:
$$
 \begin{aligned}
 Z^t A Z={}&35\sum_{i=0}^4 Z_i^2+25(Z_0Z_8+Z_5 Z_6+Z_6Z_9)\\
           &+70(Z_1Z_3-Z_7Z_9)+3(Z_3Z_7-Z_9^2)+2(Z_5Z_9-Z_6Z_8).
 \end{aligned}
$$
After substitution this is $35M$. Take $N=A^{-1}$ and Clifford generators satisfying $e_i e_j+e_j e_i=N_{ij}$. Use exterior coordinates by antisymmetrization, on the graded spin module over $\mathbb C$. Put $D_0=\sum (A Z)_i e_i$. Its square is $35M/2$ and its anticommutator on odd exterior elements is $\delta=\iota_Z$.

For this calculation only, use $b,c,d$ for coefficients of powers of $T$. Write $\ell=(x,y,0,0,0)$ and $m=(0,0,v,x,y)$ as covectors on the last five slots, extended by zero. The last five entries of $Z$ are $uw\,\ell+vy\,m$. Put
$$
 \begin{split}
 b&=\iota_m\iota_\ell(e_5\wedge\cdots\wedge e_9),\\
 n&=\sum_{I,J} b_I b_J\det N_{I,J}
           =-\frac{2800}{390513} v^2xy,\\
 8c&=-\frac{2800}{390513} x e_7,\qquad
 d=\tfrac{25}{2}(e_0+e_6+e_8).
 \end{split}                                                         \tag{2}
$$
The minors are indexed by increasing triples. We have $\delta b=0$, and $b$ is decomposable over the function field, so $b^2=-n/8$ by the three-vector Clifford square. Also $\delta c=n/8$, $Nc$ has zero tail, $c^2=0$ and $c$ anticommutes with both $b$ and $d$. Thus
$$
 (D_0+T b+T^2 c+T^3 d)^2
    = \tfrac{35}{2}(M+T^3 L)
              +T^4\iota_{Nd} b + T^6 d^2 .
$$
The fourth coefficient is nonzero and $2d^2=-3962375/390513$. This is a lift through order **three** only.

### Detector at the boundary

For the motions of $D_0$ take vectors $W=A\dot Z$, $W'=A\dot Z'$ with $\delta W=\delta W'=0$. Allow arbitrary cubic slots $\dot Z$, keeping the Gram matrix fixed. For $H=uw,vx,vy$ the first-jet determinant test for a cubic family, paired with $H T(2T^3+L)$, is up to nonzero factors
$$
 [u^2v^2x^2y^2w^2]\ H
             \big(\ell(W)m(W')-\ell(W')m(W)\big).                      \tag{3}
$$
For an actual factorization family its nonvanishing would suffice. The test is meaningful on formal data as a necessary diagnostic before seeking such a family.

Indeed put $C=2T^3+L$. Modulo the five spatial derivatives of $F_1$, $T^2 C$ is regular since all six gradients are a regular sequence by smoothness. Hence multiplying the supertrace by $H T C$ and reducing modulo all gradients tests precisely the value at $T=0$ multiplied by $H$, modulo the five partials of $M$. In the supertrace at zero we have five vectors $A\partial_i Z$, the three-vector $b$, and the two motions. Their total exterior degree is ten, so only the exterior product contributes and all alternating terms agree.

To check the product use the [Koszul determinant argument](cyclic-prym-matrix-motion.md) on $\delta$. Before wedging the spatial derivatives we have the cycle $H b\wedge W\wedge W'$. Reducing modulo the first five pure cubes and dropping the first five exterior generators is a quasi-isomorphism by regularity of those cubes. The resulting degree five is top degree with no incoming boundaries and the coefficient has polynomial degree ten. Hence this cycle is a nonboundary exactly for (3) nonzero. Wedging a spatial derivative and imposing its partial of $M$ preserves nonboundaries by regularity, since $\delta(A\partial_i Z)=35\partial_i M/2$. Boundaries also remain boundaries. After all five steps we are testing the top exterior coefficient modulo the partials. Dividing the original factorization by a square root of $35/2$ only changes common nonzero constants.

### Where the trace is lost

Take all quadratic exterior three-vector variations $\dot b$ and all linear vector variations $\dot c$. Impose successively the linearizations of
$$
 Z^t A Z=35M,\qquad \iota_Z b=0,\qquad 8 Z^t c=n .
$$
The third condition is only the **scalar** part at order two, with $n$ given by the minor expression in (2). The replay uses no decomposability constraint on $\dot b$. Infinitesimal extra exterior degrees in the odd coefficients at orders one and two cannot alter this scalar equation at (2), because a scalar Clifford product requires equal exterior degrees, and contraction lowers degree by one. They cannot alter the displayed three-vector variation equation either. The boundary motions here are restricted to vectors.

|Through order|Cumulative linear rank|Dimension projected to $\dot Z$|Ranks of (3) in order $uw,vx,vy$|
|---:|---:|---:|---:|
|0|205|145|$0,8,0$|
|1|2048|95|$0,4,0$|
|2, scalar only|2097|90|$0,0,0$|

The [replay](cyclic_prym_bundle_lifts.py) uses rational row elimination on 350, 1800 and 50 variables respectively, eliminating the later variables first. It computes each restricted alternating matrix on the full projected kernel. Thus one loses the indicated pairing at this jet even with many motions available. Other coefficients at the base point, nonvector boundary motions, other bundles and the unrestricted surface problem are open.

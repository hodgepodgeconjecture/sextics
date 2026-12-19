# More actual motions by lifting the full quaternion matrix

**Result for review.** The [four quaternion motions](cyclic-prym-quaternion.md) on the protected sextic lie locally in an algebraic family of at least **five** effective parameters, with complete trace of rank at least **six** at general smooth points. The existence argument uses semiregularity and a calculation of mixed products. It gives additional motions without solving for their entries. As in the four-parameter construction, these classes belong to the rotation-fixed summand $W$.

There is also a gain in the directions needed to leave that summand. At the indicated point of the fixed fiber, the first-order ambient lift test for $P_1$ has codimension **four** for the full matrix, compared with five for the norm formula. Thus there is an additional ordinary infinitesimal displacement outside the cubic pullbacks. No integration of this displacement is asserted. Neither the protected pair $V$ nor the [wave equation](cyclic-prym-wave.md#the-moving-term) is settled.

This uses the classical obstruction and Atiyah class method, including the semiregularity principle of Buchweitz and Flenner. See [their paper](https://arxiv.org/abs/math/9912245), [Huybrechts and Thomas, Theorem 2.10 and Corollary 3.4](https://arxiv.org/abs/0805.3527), and [Pridham, Corollary 2.22 and Remark 2.23](https://arxiv.org/abs/1208.3111). We give the vector bundle arguments needed here. The note and [finite replay](cyclic_prym_quaternion_lifts.py) were prepared with OpenAI Codex assistance.

## The comparison on the fourfold

Use the lifted point, slot notation and offsets of the [norm presentation](cyclic-prym-quaternion.md#a-quadratic-form-with-its-discriminant) with $F$ fixed. Work in characteristic zero over $\mathbb C$ except for the indicated reduction. Weight $(w,e)$ means $G$ weight modulo six and $T$ rotation weight modulo three, including the actions on the free summands. The canonical volume has weight $(3,1)$. Write $D$ for the odd factorization matrix with blocks $U,V_0$, using $U$ from odd to even, and $E$ for its cokernel bundle on $X$. This bundle is ACM, by its two-term resolution on projective space. The ranks of the two blocks on $X$ are locally constant since $\ker U=\operatorname{im} V_0$ and conversely, as seen by normal differentiation. On $X$ we have a two-extension with $L_i$ sums of hyperplane line bundles,
$$
     \kappa\colon\quad 0\to E(-6)\to L_1\xrightarrow{U} L_0\to E\to 0 .    \tag{1}
$$
The first map is induced by $V_0$.

Use the graded endomorphism complex with differential the supercommutator with $D$. Degree $j$ uses parity $j\bmod 2$ and total degree $3j$, so a matrix slot uses polynomial degree $3j$ plus column offset minus row offset. Products are ordinary compositions. Denote the cohomology by $B^j$. The needed identifications are
$$
       B^1=H^1(X,\operatorname{End} E),\qquad
       B^2=\underline{\operatorname{Hom}}(E,E(6))
                          =H^2(X,\operatorname{End} E).              \tag{2}
$$
The underline quotients out maps factoring through line bundle sums. Also $B^4=\underline{\operatorname{Hom}}(E,E(12))$, with a natural map to $H^4(X,\operatorname{End} E)$. We use the map in degree four only on products.

Here are details of the comparison. An even cocycle gives a map of the two free presentations. Every homogeneous map of the cokernels lifts to such a map by freeness and injectivity over the polynomial ring. The complementary block compatibility follows by canceling $U$. A map through free summands modulo $F$ lifts up to a term with image in $U$ by factoring the first part through $V_0$, exactly by the [polynomial cancellation argument](cyclic-prym-bundle-lifts.md#why-finitely-many-lifts-suffice). These are precisely the even boundaries. The same calculation for odd maps uses the shifted target with the two blocks exchanged and one differential sign convention changed by negating both blocks. Equivalently the odd upper block gives a map $\operatorname{im}U\to E$ on $X$, via $L_1\to L_0\to E$. It descends since its product with $V_0$ has image in $U$. Conversely lift such a map to an upper block over the polynomial ring. Its product with $V_0$ lifts through $U$, determining the other block by cancellation. A map extending across $L_0$ or with zero image in $E$ comes from an even change of bases. Thus odd classes are the cokernel of $\operatorname{Hom}(L_0,E)\to\operatorname{Hom}(\operatorname{im}U,E)$. These arguments work on graded modules since the ACM modules are their full twisted section modules.

Apply $\operatorname{Hom}(-,E)$ to (1) in two steps. The intermediate cohomology of all twists of $E$ vanishes. This gives (2), since maps from $E(-6)$ through line sums extend across $L_1$ by the same vanishing for the dual of the ACM syzygy bundle. For even maps of shift six the resulting class is composition with $\kappa$, and one uses the iterated sequence for shift twelve. These comparisons respect the indicated products up to common signs. Indeed the two-periodic resolution of $E$ on $X$ lifts the maps by repeating the two blocks, with the odd signs for a degree-one chain map. Composing those lifts computes the Yoneda product. Equivalently the degree-$j$ representative on that resolution is the first applicable block followed by projection to $E$ and the connecting maps along the resolution give its extension class. An odd variation of $D$ gives the Kodaira–Spencer class by this rule, since lifting a section using $L_0$ changes its relations by the varied upper block. This explanation also shows why quotienting the tangent space by infinitesimal graded changes of bases gives $B^1$.

### Scalar tests and the actual trace

A sextic $S$ gives the scalar class $m_S$ in $B^2$ by multiplication. It equals, up to a common sign, the contraction of the Atiyah class of $E$ with the Kodaira–Spencer class of $F+\epsilon S$. For detail, (1) represents the Atiyah extension followed by the conormal extension. To compare, replace $L_0$ in (1) by the first principal parts of its ambient free bundle restricted to $X$, pulling back $L_1$ along the projection. Map this new middle pair to
$$
              \Omega^1_{\mathbb P^5}|_X\otimes E
                             \longrightarrow \mathcal P^1_X E .
$$
The map on the right is natural. On the left send $(a,j)$ with $j$ over $Ua$ to the projection of $j-\operatorname{jet}(U\widetilde a)$ to ambient differentials tensored with $E$, where $\widetilde a$ is any local ambient lift. This is independent of the lift and linear since $U$ projects to zero in $E$. On the kernel it is minus the conormal map by $UV_0=FI$. This gives the comparison of extensions. Composing the conormal sequence with $S$ gives the stated contraction by the normal sequence.

Thus for two actual tangent classes $u,x$ the correspondence of the third Chern character, tested on the double pole $S$, has value proportional to
$$
                  \operatorname{Tr}_{X}(m_S\,u x),                  \tag{3}
$$
where the trace includes Serre trace using the volume. Indeed the double pole gives the deformation contracted with the volume. The term of $\operatorname{ch}_3$ with two base slots and one spatial slot is the alternating trace of the two parameter derivatives and the spatial Atiyah class. This is the same [transition-function calculation](cyclic-prym-bundle-lifts.md#identification-of-the-pairing) as at the hyperplane, now without taking a normal component. For integrable motions the symmetrized cup product is zero. We will also use the bilinear expression on the whole tangent space before integration. A bundle on an algebraic open can be extended as a coherent sheaf on the product with a smooth projective base model. The two-form is detected on the open and a smooth surface slice suffices for support. This is why (3) tests the full physical trace.

## Computing the spaces

Write the tensor sum from the norm construction in Clifford notation
$$
 D=f a_0+g a_1+h a_2+i a_3+Y a_4+\Gamma a_5 .
$$
The anticommutators of $a_0,a_1$ and of $a_2,a_3$ are one, $a_4^2=a_5^2=1$, and all other squares and anticommutators vanish. These generators give the full graded matrix algebra of the three spin factors. For instance on the first one the blocks for $a_4$ are $(1,1)$ and for $a_5$ they are $(\iota,-\iota)$. Use as first five ordered generators
$$
             b_0=a_1,\quad b_1=a_0,\quad b_2=a_3,\quad
                         b_3=a_2,\quad b_4=a_4/2 ,
$$
so their differentials are $f,g,h,i,Y$ in order. In the ordered monomial basis with $a_5$ last, the differential is the sum of the Koszul differential in these five positions and the signed commutator or anticommutator with $\Gamma$ in the last position.

These five equations are regular. Indeed in the reduction modulo five, adding $v$ to $f,g,h,i$ in the five spatial variables kills every monomial of degree nine by the replay. This gives regularity by the parameter criterion and lifts by the same full ranks. The slot $g$ has its only possible $T$ coefficient frozen to zero. $Y$ is monic in $T^3$ since the coefficient of $T^6$ is one and the chosen root is one. Set
$$
               Z=\mathbb C[z]/(f,g,h,i).
$$
Project to zero $b$ degree and reduce modulo the five equations. This computes the cohomology. To see this directly, lift a cycle of the quotient and cancel its differential in $b$ degree zero using the Koszul differential. The next error is a Koszul cycle and can be canceled in turn by regularity. At the last stage a top Koszul cycle vanishes. The same elimination applied to a cycle projecting to a boundary proves injectivity. All steps are homogeneous. For products one must **multiply lifted cycles before projecting**.

In rotation sector $e=0,1,2$ write coefficients in the quotient as $T^e$ times spatial coefficients. The remaining matrices use the four basis vectors of the quaternion algebra. Write $M_{n,w}$ for matrices over $Z$ with degrees $n$ plus the column minus row offsets $(0,1,1,2)$ and weights $w$ plus the column minus row weights $(0,0,3,3)$. Use
$$
             d^\pm_{n,w}X=\Gamma X\pm X\Gamma .
$$
For $B^2_{w,e}$ the three terms are
$$
       M_{n-3,w}\xrightarrow{d^+}M_{n,w}
                             \xrightarrow{d^-}M_{n+3,w},\qquad n=6-e.
$$
For $B^1$ the signs switch and $n=3-e$. The same formulas work over the residue field.

### Ranks that survive lifting

The [replay](cyclic_prym_quaternion_lifts.py) gives this table over $\mathbb F_5$. The two differential ranks are the incoming and outgoing ranks at the middle term for $B^2$. The last two columns give image dimensions **modulo the incoming map**. The scalar column uses polynomial multiples of the identity. The right column uses all right multiplications by quaternion elements, including scalars, of the indicated degrees and weights. They are cycles since they commute with left multiplication.

|$n$|$w$|$\dim M$|in|out|scalar|right|
|---:|---:|---:|---:|---:|---:|---:|
|6|0|208|80|119|0|0|
|4|3|141|31|101|7|9|
|5|0|180|57|117|4|4|
|5|3|179|57|116|1|2|
|4|0|141|30|103|6|8|
|6|3|210|82|120|0|0|

The dimensions of the matrix terms persist by the equivariant Hilbert series of the regular sequence. One may lift all monomial frames by the same unit minors. Differential ranks can only increase. At $n=4$ the incoming ranks are already maximal subject to the preceding map, of ranks one and zero in the table order of those two rows, with domains for the incoming map of dimensions 32 and 30. Likewise at $n=5$ the dimensions are 61 and 60 with preceding ranks four and three. Thus the scalar and right dimensions in these four rows are lower bounds in characteristic zero by appending the same columns. The two $n=4$ rows attain the dimension upper bounds for the whole cohomology by right multiplications. Serre duality pairs $(w,e)$ with $(3-w,2-e)$ because the volume has weight $(3,1)$. Consequently the $n=6$ rows also attain their upper bounds nine and eight. Both differential ranks there are exact upstairs. The scalar images in degree six and rotation zero vanish, as also shown by the spatial ideal calculation below.

In particular $B^1_{0,0}$ has dimension $99-80-12=7$. The rank 12 is the incoming commutator on $M_{0,0}$, of dimension 13 with scalar kernel. In the two other rotation sectors of weight zero, $B^1$ vanishes by the preceding ranks at $n=5,4$.

Here is the needed orthogonality for the remaining rows. All spatial sextics of weights zero and three are in the ideal generated by the derivatives of (1) of the [norm construction](cyclic-prym-quaternion.md) in all slots except $Y$. This is a full row rank check of sizes 41 and 37 at reduction. These derivatives kill stable classes since differentiating the universal matrix identity gives a homotopy for each. Modulo $f,h$ the spatial algebra invariant under the order-three subgroup of $G$ is generated by $v,x,y,uw$. Indeed $u^3$ reduces by $f$ and $w^3$ by $h$, with the relevant leading coefficients units. Thus every invariant monomial of degree at least six in this algebra has a degree-six factor, by the generator degrees one and two. Here invariant means invariant under the order-three subgroup only.

The two right spaces at $n=5$ are orthogonal to each other for the degree-two Serre pairing. In fact their products vanish. Lift right multiplications by themselves on the whole spin representation. In a product of two such homogeneous multiples the scalar spatial coefficient has degree at least $5+5-2-2=6$ and weight zero or three. It therefore kills the product by the preceding paragraph. The two lower bounds four and two now sum to the common dimension upper bound six. By perfect duality both cohomology dimensions are six, and both right dimensions are exact. In particular the scalar rank for $n=5,w=0$ is **four**.

An ambient sextic velocity $S$ lifts through the full matrices if and only if $m_S=0$, by linearizing $D^2=F I$. In the sector $P_1$, reduction modulo $Y$ gives all $T$ times spatial quintics of weight zero. Thus the liftable subspace has dimension $27-4=23$. The slot formula gives dimension 22. These subspaces are nested and the latter already contains the infinitesimal substitutions of the [cubic pullbacks](cyclic-prym-cubic-locus.md), obtained in this sector by shifting $v$ by a multiple of $T$ and $T^3$ by $T$ times an invariant spatial quadric. In $P_2$ the codimension is exactly six by the lower bound and the ten slot directions already available.

## From seven tangent directions to at least five actual parameters

Work with the algebraic scheme of odd matrices of total degree three and weight $(0,0)$ satisfying $D^2=F I$. Take a linear slice transverse to the image of infinitesimal even degree-zero changes of bases of the same weight. Thus the tangent space of the slice at our point is $B^1_{0,0}$. Locally the original family maps into the slice after changes of bases, by the implicit function theorem applied to a complement of the stabilizer in the space of changes. This can be done étale locally. The tangent map has rank four by the product test below.

We show that at most **two** local equations are needed after eliminating independent linear parts. The scalar image in $B^2_{3,2}$ has dimension at least seven. Its orthogonal in $B^2_{0,0}$ therefore has dimension at most $9-7=2$. It suffices to show that this orthogonal contains the intrinsic obstructions on the fixed fourfold and that it bounds the number of equations.

For the first assertion take a small extension of complex local Artin algebras, with kernel $I$ killed by the maximal ideal. The obstruction to lifting a bundle on the fixed $X$ is in $H^2(\operatorname{End} E)\otimes I$. It comes from the defect of lifted transition functions on triple intersections. It pairs to zero with every scalar $m_S$. Here is a proof of the relevant semiregularity assertion. Smoothly trivialize the deformation relative to the original bundle, using acyclicity of smooth cochains successively across nilpotent ideals. Lift its $(0,1)$ operator and complete to a connection with the original Chern connection at reduction. The $(0,2)$ curvature has values in $I$, is Dolbeault closed by Bianchi and represents the same obstruction, since changing the lift adds a Dolbeault coboundary. This last description also follows by solving locally for lifted holomorphic frames and taking the triple-overlap defect.

The trace of the curvature squared represents the original degree-four Chern character up to normalization by connection transgression. Its $(0,4)$ part vanishes since $I^2=0$, and the $(1,3)$ part is twice the trace of the obstruction times the original $(1,1)$ curvature. This part has zero Dolbeault class by Hodge decomposition, or by pairing against harmonic forms of complementary type. The original curvature represents the Atiyah class up to normalization. Contracting with the hypersurface deformation and using (3) proves orthogonality. All of this works with several independent components of $I$. Equivariance puts the obstruction in the invariant space by naturality.

For the second assertion use the completed local ring of the slice, written $S/J$ after elimination, where $S$ is a power series ring in seven parameters, $\mathfrak m$ its maximal ideal and $J\subset\mathfrak m^2$. Use
$$
      S/(\mathfrak m J+\mathfrak m^N)\longrightarrow S/(J+\mathfrak m^N)
$$
for $N$ large enough that $J\cap\mathfrak m^N\subset\mathfrak m J$ by Artin–Rees. Its kernel is $J/\mathfrak m J$. The universal bundle on the quotient gives an **injective** obstruction map from the dual of this kernel. Indeed if the obstruction vanished after pushing out by a nonzero functional, the bundle would lift over the resulting small extension. The bundle can be lifted algebraically if it lifts analytically, by proper GAGA. Its graded presentation then lifts with the same shifts and specified reduction. As in the [section module argument](cyclic-prym-bundle-lifts.md#why-finitely-many-lifts-suffice), the ACM vanishings give degreewise flat sections by the small-extension sequence. Lift generators and the free basis of relations over the ambient polynomial ring using this flatness. Multiplication by $F$ gives the other block. These arguments apply to the universal matrix as well, since reduction of its presentation is injective over the ambient polynomial ring and a filtration gives flatness of the cokernel.

Even if the lift is initially nonequivariant, the needed correction to any invariant matrix lift is linear with coefficients in the small kernel. Average it and use infinitesimal changes of bases to put it in the slice. This would give a lift of the universal point of the completed slice. But changing its seven coordinates by elements of the kernel leaves the values of $J$ unchanged, since $J\subset\mathfrak m^2$. A nonzero functional on $J/\mathfrak m J$ makes at least one such value nonzero. This proves injectivity and hence the bound of two generators by Nakayama's lemma.

Every local component consequently has dimension at least five by the height theorem. This is an existence argument on a finite type scheme. The additional parameters need not be given by a formula.

## The extra parameter contributes

The relevant top term is $B^4_{3,2}$, computed at $n=10,w=3$. The replay gives middle dimension 240 and differential ranks 119 and 120, so its dimension in characteristic zero is at most one. It is at least one by (2), Serre duality on the nonzero degree-two spaces, and compatibility of the comparison with products. Its map followed by Serre trace is nonzero for the same reason. Thus both differential ranks persist. Working in this top quotient measures (3) up to one nonzero factor.

Write $T_0=B^1_{0,0}$ and let $U_0$ be the span of the four tangent vectors of the quaternion slice. To check mixed products take an arbitrary tangent representative $X\in M_{3,0}$, lifted to polynomials in the spatial variables. Solve
$$
                 \Gamma X+X\Gamma+\sum_{j=0}^3 c_j K_j=0,
                   \qquad (c_0,c_1,c_2,c_3)=(f,g,h,i).
$$
A lifted odd cycle starts as $a_5 X+\sum b_j K_j$. It can be completed by the Koszul argument. In a known motion $u$ the derivative of $Y$ is zero, by the frozen coefficient of $g$ and the $T^3$ coefficient of $F$. Write the other derivatives with dots. In the ordered basis the product of this motion on the left with the lifted cycle on the right projects to
$$
                    \dot\Gamma X+\dot f K_0+\dot h K_2 .              \tag{4}
$$
Indeed the only scalar contractions besides $a_5^2$ are the reversed pairs $b_1 b_0$ and $b_3 b_2$. The known variation has at most one $b$, so terms with two or more on the right cannot contribute. Multiply (4) by any spatial quartic of weight three, with the understood $T^2$, and project to the top quotient.

Here are the three linear tests in the [replay](cyclic_prym_quaternion_lifts.py).

1. Form the tensor $A$ of (3) with the first tangent in $U_0$ and the second in $T_0$. As a map from the quartic probes to matrices it has rank **seven** at reduction. One can use a monomial basis of $Z_{4,3}$ for the probes. The projected four known motions have rank four in $T_0$.
2. Restricting both slots to $U_0$ gives rank **five** at reduction. This rank is exactly five in characteristic zero by the [independent physical trace and quadric argument](cyclic-prym-quaternion.md#exact-alternating-test).
3. Take a basis of the kernel on probes in step 2. Stack the corresponding four-by-seven matrices from step 1. The vertical stack has rank **three** at reduction.

For lifting these tests all representatives of the seven tangents can be chosen with the indicated reductions by constant ranks. The polynomial divisions for (4) lift by the constant graded Hilbert functions. Any choice of solutions works by the cohomology comparison. For the one-dimensional top cohomology one may use a linear functional killing the incoming map and nonzero on the products, using the same unit pivot minors for the incoming image. The kernel in step 3 lifts since the rank in step 2 persists. Thus the stacked rank is at least three upstairs and in fact exactly three since the stack kills $U_0$. In particular **every** five-plane in $T_0$ containing $U_0$ gives rank at least six on its pairs. The additional trace is detected on a pair with one original motion.

### Passage to ordinary points

Use an irreducible component of the reduced slice containing the germ of the fourfold of norm motions. We may work near a general point of that fourfold close to the lifted point. The same rank bounds hold on an open there. In detail, the rank witnesses by right multiplications, the differential minors, regularity and the fixed-quadric argument all persist, giving the same dimensions and the mixed test. The infinitesimal changes of bases have constant rank along this open by the degree-zero computation and the slice remains transverse. Thus its tangent space for the equation scheme is identified with the seven-space used in the test.

There are limits of tangent spaces at smooth ordinary points of the component which contain the four original motions at such a general point. Indeed take the closure of the graph of the tangent-space map and resolve it. A subvariety over the fourfold dominates it by properness. At a general smooth point of this subvariety the differential surjects onto the fourfold tangent space by generic smoothness. The differential on the resolution takes values in the limiting tautological planes by continuity from the smooth locus. These planes also lie in the tangent space of the equation scheme. Their dimension is at least five. The mixed test therefore gives rank at least six on a limiting plane.

The trace on nearby ordinary points inherits this lower bound. For instance the universal cokernel bundle gives a regular tensor by taking the two Kodaira–Spencer derivatives and the spatial Atiyah class as in (3). On the tangent incidence one can use local trivializations in the spatial direction and differentiate the transition matrices along the two tangent vectors over dual numbers, then take the cup product and trace. This works before assuming smoothness of the parameter point and yields regular functions locally by coherent cohomology on the fixed projective $X$. Nonvanishing of a minor is open. The general points here are effective modulo changes of bases as well. The kernel of the degree-zero differential has its minimal dimension locally, since the scalar kernel in the reduced complex persists and the incoming degree-zero boundaries are already of constant rank (there is no odd term of degree $-3$ in the reduced complex). Equivalently, for the full complex the odd degree $-3$ term has injective differential there by reduction and there is no term of degree $-6$. Hence the slice stays transverse to the orbit tangent spaces on shrinking.

This proves the asserted gain to at least six independent complete traces on an actual family. All matrices in this last existence argument have rotation weight zero. The outstanding issue is to preserve a contributing surface on leaving that construction, or find a direct motion detecting $V$.

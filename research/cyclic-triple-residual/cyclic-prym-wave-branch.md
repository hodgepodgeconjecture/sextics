# One branch sum in one base direction

**Construction criterion for review over $\mathbb C$, at the fixed member.** Use the [threefold of weighted lines](cyclic-prym-wave-lines.md) and its map to the surface of parameters $z,a$. We give an equivalent test for the [protected certificate](../../data/cyclic-triple-residual/instance.rec). On a finite cover of the lines take a holomorphic one-form and a holomorphic two-form. Test their product by **one scalar sum of residues on a curve**. It uses the fixed cubic $x^3$ and differentiation in the $A$ direction alone. This scalar detects all 26 compact coefficients.

The one-form must have a component along the line-parameter curve. In particular the [two-variable system (2)](cyclic-prym-wave-jacobian.md#the-test) has **no solution**, even with arbitrary poles over the algebraic closure of its coefficient field. This closes that restricted construction. We give a reduction of the full construction in which only motion on the curve and two-forms outside a specified relative summand are needed. This leaves the [full wave equation (8)](cyclic-prym-wave.md#the-moving-term) open. [Exact replay](cyclic_prym_wave_branch_sum.py). Prepared with OpenAI Codex assistance.

## Data and test

Use $k=5/7$, $w=z^2-4$, $D=w-4ak^2$, $A=ak^2 w/D$, $\vartheta^6=a^4(1+4a)^5D^3$. Thus $\vartheta$ is the sheet called $\theta$ in the line calculation. Use either seed component there. In spatial weights $1,1,1,2$ for $x,t,y,R$ put
$$
 q=x^6+t^6+y^6-zR^3+kR^2xy+ktRy^3+
               (k^2/w)x^2t^2y^2+A y^2(R+(1+2k/w)xt)^2 .
$$
Let $Y$ be smooth projective with a dominant generically finite map to the line threefold $\mathcal B$. Take a smooth projective base $S'$ for the algebraic closure $K'$ of $K=\mathbb C(z,a)$ inside $\mathbb C(Y)$, so $K'/K$ is finite. Resolve maps as needed. Write $C$ for the smooth projective generic curve of $Y\to S'$ and $L$ for the line curve under it, with map $r:C\to L$. Use the component determined by the field. We may always extend $K'$ and take compatible models. The line equations use $y=1$, $x=st+c$, $R=r_0(t)$, $B=b(t)$, with $r_0,b$ quadratic and $b^3=q$ on the line.

Take $\alpha\in H^{1,0}(Y)$ and $\theta\in H^{2,0}(Y)$. On $C$ use the holomorphic differentials
$$
         \psi=\frac{\alpha\wedge\theta}{dz\wedge da},\qquad
         \tau=r^*\Gamma(Bx^3).                                      \tag{1}
$$
The first means the relative coefficient. Here $\Gamma$ is the [line cylinder](cyclic-prym-wave-jacobian.md#why-the-cylinder-is-injective). Up to a fixed nonzero constant the second is $-\dot r_{0,2}\,ds/(3b_2^2)$, using the coefficients of $t^2$ and solving the seven linear equations
$$
        q_x\dot c+q_R\dot r_0-3b^2\dot b=-b(st+c)^3 .
$$
Use the generic line to compute this differential, then extend on the smooth curve.

Choose **any** nonconstant function $f$ on $C$. The derivative $\partial_A$ keeps $z$ fixed and acts on the whole coefficient field. At each ramification point $P$ choose $f_P=f$ at a finite value and $f_P=1/f$ at infinity. Write $b_P=f_P(P)$, an algebraic function on the base. Take all geometric ramification points, with each point used once. Put
$$
 \begin{aligned}
     R_C&=\sum_P(\partial_A b_P)
                \operatorname{Res}_P\frac{\psi\,\tau}{d_C f_P},\\
     T(z,a)&=\frac{1}{[K':K]}\operatorname{Tr}_{K'/K}(\vartheta R_C),\\
     \mathcal R&=\tfrac12\big(T(z,a)+T(-z,a)\big).                    \tag{2}
 \end{aligned}
$$
The numerator in the residue is a product of differentials, giving a quadratic differential. No simple ramification hypothesis is required. The test is
$$
                 \boxed{\qquad \mathcal R\ne0 .\qquad}               \tag{3}
$$
It suffices to establish nonvanishing at one good specialization, with all terms of the trace included. Existence of data passing (3) is equivalent to existence of the certificate. One may require $\alpha=e^*\eta$ for a map $e:Y\to E$ to the fixed elliptic curve and its invariant differential. In that case $e$ can be required nonconstant on $C$, so a coordinate of $e$ can be used for $f$.

### Why moving branch values occur

Up to an overall sign $R_C$ is the Serre pairing
$$
                \langle\psi,\overline\nabla_A\tau\rangle_C,            \tag{4}
$$
where the bar denotes projection of the Gauss–Manin derivative to $H^1(\mathcal O_C)$, with no complex conjugation. Indeed the variation on holomorphic differentials is contraction with the Kodaira–Spencer class. This follows by lifting a relative differential with local horizontal lifts of $\partial_A$ and taking the differences on overlaps. Away from ramification use the lift fixing $f$. Near $P$ write $f_P=b_P+u^j$ in a uniformizer over an algebraic extension. The lift fixing $u$ differs from the previous one by $(\partial_A b_P)/(j u^{j-1})$ times $\partial_u$. The principal part of its contraction with $\tau$ gives (2) by residue duality. This argument also works at a pole using the specified reciprocal. In particular the sum is independent of $f$ and descends to $K'$. If the elliptic coordinate is used, ramification above a constant branch value contributes zero.

## The compact output

Let $\mathcal V$ be the sign-invariant part of $H^3(1)$ of the ordinary threefold $V^6=q(x,t,y,U^2)$ in [the Jacobian calculation](cyclic-prym-wave-jacobian.md#a-flat-system-giving-1). Take the two rotations $\omega,\omega^{-1}$ for the action on $B=V^2$ by $\omega$. The holomorphic entries are respectively $J_5,BJ_3$ for the spatial Jacobian ring $J$. Their opposite Hodge steps are $J_{11}, BJ_9$. Use the map
$$
                       G=r^*\Gamma\colon \mathcal V\to H^1(C)
$$
with its adjoint for polarizations. This is a flat injection after shrinking and has algebraic correspondence realizations. The sign-invariant degree three is primitive, and the polarization on the curve is its ordinary one.

Apply $G^\dagger$ to $\psi$, keep the $\omega$ part and multiply by $\vartheta$. Take the normalized field trace to $K$, then the even projection for $\beta$ acting by $(z,t,R)\mapsto(-z,-t,-R)$. Call the resulting element of $J_5$ by the name $P$. Then
$$
                         [P]=\sum_N c_N [P_N],
                          \qquad c_N\in\mathbb C,                    \tag{5}
$$
where $P_N=\dot Q_N/D$ with weights restored as in [the 26 targets](cyclic-prym-wave-targets.md#the-26-right-sides). In fact applying the transpose correspondence to the compact class $\alpha\wedge\theta$ gives a compact $(4,1)$ class on the fivefold over $S'$. Use the [symbol and compact image theorem](cyclic-prym-wave-compact.md#symbols-and-the-correspondence) after trace. The factor $\vartheta$ and the trace implement exactly the $\zeta^{-1}$ projection in that theorem, normalized to write the class as $P\,dz\wedge da/\vartheta$. The base differential changes sign under $\beta$, accounting for the even projection of $P$.

Since $G$ is flat, (4) pairs $G^\dagger\psi$ with the Higgs derivative of $Bx^3$. Only the $\omega$ part can contribute. Moreover $Bx^3$ and $q_A$ are even under $\beta$ and the spatial determinant from $t,R$ is positive. Thus up to an overall sign
$$
          \mathcal R=\langle P,\overline\nabla_A(Bx^3)\rangle_{\mathcal V}.
                                                                        \tag{6}
$$
In particular the trace and the even projection in (2) require no operator inversion.

### Why a nonzero compact output suffices

If (5) is nonzero, apply $\Gamma$ to $P\,dz\wedge da/\vartheta$. The resulting holomorphic three-form on $\mathcal B$ is a nonzero constant combination of the $\Omega_N$ by [the line formula](cyclic-prym-wave-lines.md#the-product-and-the-converse). It comes from $\alpha\wedge\theta$ by a degree-zero algebraic correspondence with coefficients in $\mathbb Q(\omega)$, allowing the fixed nonzero common normalization of the differential formula. Indeed compose the two incidence correspondences, base trace and character projections on the compact models. The symbol determines a holomorphic top form.

On the generic point of $\mathcal B$ such a correspondence gives a sum of products of closed one- and two-forms over a finite extension. Resolve each cycle. Only components dominant over $\mathcal B$ need be kept and they are generically finite. Take the pullback of the product and sum over embeddings for the trace. Thus the [wedge criterion](cyclic-prym-wedge.md) gives the certificate.

Conversely a certificate expresses $\Omega_N$ for any chosen $N$ by a sum of such products after finite pullback, as an equality of holomorphic forms. This is the compact necessity in the wedge criterion, using the elliptic factor of the line calculation. The one-forms may all be taken from the fixed elliptic curve. Apply (5) to the sum. Up to the same nonzero common factor its output before the last projectors is $G^\dagger G(P_N)$, since the input relative form is $G(P_N)/\vartheta$. At a general complex base point this has strictly positive Hermitian pairing with $P_N$ by injectivity. Each conjugate sheet has the same positivity. In comparing sheets over the two $\beta$ values use the isomorphism of the fibers intertwining the polarizations. It carries $P_N$ to the corresponding $P_N$. Orthogonal projection to the rotation and averaging therefore keep a nonzero answer. Some single product gives a nonzero (5).

## One cubic separates all compact outputs

For the fixed cubic in (6), nonvanishing on (5) is equivalent to nonvanishing in the one-dimensional socle
$$
                             [P x^3 q_A]\in J_{14}.                    \tag{7}
$$
Here are details to justify using multiplication for this pairing. The graded descriptions and derivative rule follow from [the ordinary sextic calculation](cyclic-prym-wave-jacobian.md#a-flat-system-giving-1), also for variations $q+\epsilon h$ with any spatial sextic $h$. In particular $\overline\nabla_h$ is twice multiplication by $h$. By differentiating isotropy of the holomorphic subspace and using the skew polarization, the trilinear pairing
$$
               (P,Q,h)\longmapsto\langle P,\overline\nabla_h(BQ)\rangle
$$
depends only on $P,Qh$ and also only on $Ph,Q$. Here $P,Q,h$ have weights $5,3,6$.

For monomials, connect two partitions of a given exponent into these weights if they keep the first or second entry fixed. The [replay](cyclic_prym_wave_branch_sum.py) checks the following finite details. All weight-14 monomials occur except $R^7$. The partitions are connected except for $R^6ij$, where $i,j$ are distinct among $x,t,y$. In the latter case $h=R^3$. Reduce one $R^2$ in it by $q_R$ with leading coefficient $-3z$. All resulting terms have connected partitions, so values still agree. Thus the pairing defines a functional on the span of the occurring monomials.

Each degree-14 monomial multiple of a spatial derivative other than $R^5q_R$ admits a factor of weight three in its multiplier. This too is checked by enumeration. Put that factor in $Q$ and the derivative times the remaining multiplier in $Ph$, showing the functional kills the relation. The one remaining relation has a nonzero coefficient of $R^7$, so defines the missing value uniquely. This proves factorization through $J_{14}$. It is nonzero by the perfect pairing between $J_{11}$ and $BJ_3$ and the surjectivity of multiplication by $q_A$ from $J_5$. The socle has dimension one by the regular sequence, proving (7).

For $0\le i<26$ set
$$
                z=3+i,\qquad a=1+(i^3\bmod 37).
$$
Use the rows $[P_N x^3 q_A]$ at these points with columns in lexicographic order of the six exponents of $N$. Express values in the basis $[R^7]$ of $J_{14}$. The determinants are **191 modulo 1009 and 945 modulo 1013**. At each point the gradient rows have rank 371 among 372 monomials, with $R^7$ complementary. These calculations lift the nonvanishing. Indeed in characteristic zero the gradient rank cannot exceed its generic value 371, so the selected reductions use denominators which are units at the samples. The determinant of rational evaluations is nonzero, proving independence over the constants as functions of $z,a$. This proves that (6) detects every nonzero (5), and finishes the equivalence with (3).

## Where to construct the forms

Work on $Y$ as above. The **relative component** of a holomorphic two-form is its class with one base differential, a pair of holomorphic one-forms on $C$ in the frame $dz,dA$. Let
$$
               \Pi=G(G^\dagger G)^{-1}G^\dagger
$$
be orthogonal projection to the full cylinder on $C$, including both rotations. In the search for (3) one can impose
$$
    \boxed{\quad
       \alpha|_C\ne0,\qquad
       \Pi(\text{relative component of }\theta)=0 .\quad}             \tag{8}
$$
The first condition is necessary. The second is achieved by subtraction with no change in (2). In fact the remaining relative component itself must be nonzero. This directs the construction to other parts of the cohomology of the covering curve.

### An asymmetry of the two rotations

A closed holomorphic two-form has a relative component closed for the Gauss–Manin connection. This follows by taking the coefficient with both base differentials in its exterior derivative. Apply the flat left inverse of $G$ and project to the opposite rotation $\omega^{-1}$. In $BJ_3$ the pair $BP\,dz+BQ\,dA$ must satisfy
$$
                            [Qq_z-Pq_A]=0\quad\text{in }J_9.           \tag{9}
$$
The map from two copies of $J_3$ to $J_9$ has rank **26**, the entire source. This follows by duality from the joint rank in [the Jacobian replay](cyclic-prym-wave-jacobian.md#ranks-and-the-fixed-part). Direct minors for the stack of $q_z,q_A$ in that order, dropping the first two quotient columns, are $894,422,955$ modulo 1009 at $(8,1),(3,4),(5,1)$. Thus the projected pair is zero even after arbitrary finite extension.

Use compact algebraic correspondences $P_\omega,P_{\omega^{-1}}$ on $Y$ inducing the two parts of $\Pi$ on relative components. Insert the rotation projectors between $G$ and the left inverse. These are available over $\mathbb Q(\omega)$ by [the compact correspondence calculation](cyclic-prym-wave-compact.md#symbols-and-the-correspondence). In particular the inverse in $\Pi$ is polynomial in the flat endomorphism by Cayley–Hamilton. The determinant is nonzero by positivity. We only need the indicated action on the open, and may close cycles on smooth models. We can take $P_{\omega^{-1}}$ to be the coefficient conjugate of $P_\omega$.

In $H^2(Y)$ write $N$ for the pullback of $H^2(S')$. A holomorphic two-form with zero relative component is in $N_{\mathbb C}$. On the smooth open it is a multiple of $dz\wedge dA$. Closedness implies that multiplier is constant on the geometrically connected generic fiber, hence in $K'$. The resulting form extends on $S'$ since a pole on a divisor stays a pole under dominant proper pullback. At a component dominating the divisor of ramification index $e$, order $-j$ pulls back to $-ej+e-1$ in regular top coordinates on the base. This applies at a general point using separability on the divisor. By (9), $P_{\omega^{-1}}$ therefore has image **modulo $N$** with zero $(2,0)$ part. The image for $P_\omega$ modulo $N$ has zero $(0,2)$ part.

### Discarding the projected forms

The output three-form on $\mathcal B$ constructed from (5) is obtained by a fixed algebraic map on cohomology $D_0:H^3(Y)\to H^3(\mathcal B)$ with coefficients in $\mathbb Q(\omega)$. It kills products of holomorphic one-forms with holomorphic forms in $N$. Indeed (1) then uses a scalar multiple of $\alpha|_C$. This is a flat holomorphic section, so pairs to zero with $\overline\nabla_A\tau$ by differentiated isotropy. Use (6) and (7) with the separation just proved.

Compose cup product, $D_0$ and the transpose of the [line correspondence (11)](cyclic-prym-wave-lines.md#the-product-and-the-converse), projecting to $V^-(X)$ in the notation of that correspondence. This gives a map
$$
 H^1(Y)\otimes H^2(Y)\otimes H^1(E)\longrightarrow V^-(X).             \tag{10}
$$
Its restriction to $N$ in the middle slot is zero. In fact its image pairs to zero with every $\bar\gamma$ for $\gamma\in H^{3,1}(V^-)$, since the line image of $\bar\gamma$ has types $(0,3)$ and $(1,0)$ on the two factors. Thus its image is proper. By the [irreducibility at 37](cyclic-prym-global.md) it must be zero. As in [the comparison argument](cyclic-prym-wedge.md#a-width-argument-for-the-image), spread the finite diagram including coefficient projectors, cycles and maps, specialize at an algebraic point preserving ranks and Hodge numbers, and compare over a common number field. This works separately for the sign using coefficients in the cube-root field.

Now restrict (10) to the image of either $P_\omega$ or $P_{\omega^{-1}}$ in the middle slot. It factors through its image modulo $N$. These last images have Hodge–Tate widths at most one, since the Hodge steps just proved are contained in either $[0,1]$ or $[1,2]$. This holds for both embeddings of the coefficient field, interchanging the two projectors. All generators of the tensor source therefore have width at most one. The [width theorem at 37](cyclic-prym-global.md#a-restriction-on-sources-for-a-construction) forbids any nonzero image on the protected sign.

For a holomorphic product, vanishing under (10) for all elliptic inputs forces the output three-form to be zero. Indeed it belongs to the span of the 26 forms $\Omega_N$. Pair it with its conjugate via (11), using the opposite holomorphic type on the elliptic factor. A nonzero form would give a nonzero pairing. Thus replacing $\theta$ by $(1-P_\omega-P_{\omega^{-1}})\theta$ leaves (5) unchanged. This proves the second part of (8). A zero remaining relative component would put the two-form in $N$ and give zero again.

If $\alpha|_C=0$, wedging with $\alpha$ after this subtraction gives relative coefficient in the orthogonal complement of $G$, so (5) is zero. This proves the first part of (8). For the earlier two-variable system even meromorphic solutions would give a sum of holomorphic products with all the one-forms pulled from a base extension, by the [bottom weight argument](cyclic-prym-wave-jacobian.md#passing-between-the-tests). This contradicts (8) and necessity of a nonzero output for the resulting equality of top forms. Likewise no nonzero projected compact product in the restricted [two-variable test](cyclic-prym-wave-compact.md) exists.

## A working example with moving branches

Here is a smaller model of the scalar and the two conditions in (8). Take a product of three elliptic curves, with the first two given by
$$
                  U^2=p(x)=x^4-1,\qquad V^2=y^4-1 .
$$
Project to $A=y-x$ and the third curve, whose nonzero invariant differential we write as $dZ$ locally. Take $\alpha=dx/U$, $\theta=dy/V\wedge dZ$, with base volume $dZ\wedge dA$. On the fiber curve put $q=(x+A)^4-1$. At general $A$ the two branch sets are disjoint and the fiber is the connected degree-four cover of the $x$-line. Now
$$
                  \psi=\tau=dx/(UV).
$$
Here we choose the test $\tau$ from the hyperelliptic quotient with coordinate $UV$. The relative component in $\theta$ comes from the second elliptic factor and is orthogonal to that quotient by the two signs. Both differentials in the product have nonzero motion along the fiber, in the sense that $\alpha$ restricts nontrivially and $\theta$ has nonzero relative component.

With $f=x$ only the moving roots of $q$ enter. The sum is
$$
              -4\sum_{q=0}\operatorname{Res}\frac{dx}{pq}
                         =\frac{-80 A}{(A^4-16)(A^4+4)}.               \tag{11}
$$
The factor four uses both points over each root and ramification index two. Take instead $f=(x+A-1)^2+A$. There is now ramification of index four above $x=1-A$. The values above roots of $p$ have velocity $f_A$, those above roots of $q$ have velocity one. The poles of $f$ have constant value. Formula (2) gives four times the sum of residues of $f_A\,dx/(f_x p q)$ at $p=0$ and of $dx/(f_x p q)$ at $q=0$, including its double pole. Since $f_A=f_x+1$ this is again (11) by the residue theorem. The example models the construction on a curve and does not give a map to the protected lines.

## Verification and next construction

~~~sh
d=research/cyclic-triple-residual
for t in wave_lines wave_jacobian wave_compact wave_branch_sum global; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with python-flint 0.9, NumPy, SymPy, PyYAML and a C++17 compiler. The additional replay checks both residues in (11), the socle argument, (9) and the two determinants for (7). At 1009 a dense nullspace using the earlier velocity and gradient routines and a separate sparse elimination using explicit formulas agree on all 676 entries. The second prime uses the sparse method. These finite checks leave the Hodge, comparison and correspondence arguments for review.

A constructive goal is to build a covering curve with an elliptic map and a second family of differentials as in (11), where the fixed test differential (1) sees their interaction. The test does not require a prescribed value for the residue sum, or an identity for each of the 26 labels.

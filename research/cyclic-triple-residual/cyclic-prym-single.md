# All 67 classes on one divisor

**Theorem for review.** Use $X,F,Z,V=V^+\oplus V^-$ and the [67 double-pole labels](cyclic-prym-fixed.md#labels-and-consequences) of the fixed member, $k=5/7$. Let $f\colon Y\to X$ be a morphism from a smooth projective complex threefold. The composite
$$
 H^{2,0}(Y)\xrightarrow{f_*} H^{3,1}(X)\xrightarrow{\pi_V} H^{3,1}(V)
$$
is either zero or onto. **In the second case even the unprojected Gysin image contains $H^{3,1}(V)$**. In particular $h^{2,0}(Y)\ge 67$ and $f^*$ is injective on $H^{1,3}(V)$. The conclusion about the image also holds for a rational algebraic correspondence of the same bidegree from a smooth projective source.

It follows that a divisor supporting any nonzero linear combination of the 67 classes has **one irreducible component that supports all of them**. For a successful construction one can test any one specified nonzero dual class. One need not enlarge a resulting support by translates. There is also a [consequence for low degrees](#the-jacobian-ideal-and-the-octic-direction) excluding all denominators outside the Jacobian ideal through degree eleven.

These arguments build on the [first-slope proof](cyclic-prym-fixed.md), including the comparison theorems and exact finite calculations cited there. The new ingredients are coprimality, a second calculation at 11 for the parity-odd part and several rank arguments. This note and the [replay](cyclic_prym_single.py) were prepared with OpenAI Codex assistance. No successful support or Lean proof is given here.

## The projected rank

Write $G$ for the diagonal group of order 18 in the fixed-member proof. We use rational Hodge subspaces of $H^4(X)$ constructed by images of algebraic correspondences with rational coefficients from $H^2(Y)(-1)$, translates, the rational character projections of $G$, sums and intersections. Include the whole space, and allow these operations in any finite order. By a rational character projection we mean the sum of the projectors for a character and its inverse, counting a self-inverse character just once. The coefficients are rational since the exponent divides six.

First take all geometric data over number fields. There are compatible realizations of these constructions on de Rham and $p$-adic étale cohomology. For a correspondence, resolve its components and use pullback and proper pushforward, the latter by Poincaré duality. The comparison isomorphisms respect these maps and Tate twists. Sums and intersections are images and kernels in exact categories with strict filtrations. In particular all ranks on Hodge pieces can be computed on the corresponding filtered de Rham spaces.

For a $G$-stable constructed $U\subset V$ set
$$
 h(U)=(\dim\operatorname{gr}^1_F U^-,\ \dim\operatorname{gr}^1_F U^+),
 \qquad a(U)=\dim U^{3,1}.
$$
The sum of the two entries is $a(U)$ by Hodge symmetry. Each Galois conjugate construction gives the **same ordered pair**. In de Rham coordinates, conjugation taking $\omega$ to $\omega^2$ inverts both a generator of order three and its chosen eigenvalue. The weight labels therefore do not switch. We use the separate eigenspaces only to read dimensions after scalar extension.

The span $U'$ of the full finite Galois orbit of such a construction is $G$-stable and its étale realization is Galois stable over $\mathbb Q$. Take a common finite Galois field of definition, containing the group elements, and act on all the geometric data. Stability and containment relations can be checked after comparison over the algebraic closure. In particular, even if stability under $G$ was initially known only for the Betti image, it holds in each realization. Locally at a good prime of $X$, the span and quotient are crystalline as subquotients for $X$. Their filtered dimensions agree with the ones above, as is seen after extension to a local field of definition by de Rham comparison. There is no good-reduction assumption on $Y$.

The [argument for (2)](cyclic-prym-fixed.md#from-first-slopes-to-2) now applies with $K=U'$. Only this stability, the comparisons and the data of $V$ enter that argument. The split tests at 37 and 67 force the first entry to be 0 or 41. The inert test at 11 then gives
$$
                h(U')\in\{(0,0),(41,26)\}.                              \tag{1}
$$

Choose among $G$-stable constructed subspaces of $V$ one with minimal **positive** $a(U)$. This is possible since $V$ itself is allowed. Add its conjugates one at a time starting from zero. Each conjugate has the same minimal positive $a$. Its intersection with the preceding sum is again an allowed $G$-stable subspace. Thus that intersection has $a$ either zero or equal to $a(U)$. By strictness and additivity, the ordered pair increases by $h(U)$ or by zero. Consequently $(41,26)$ in (1) is a positive integral multiple of $h(U)$. As $\gcd(41,26)=1$, this multiple is one. The minimal positive $a$ is already 67.

For a constructed $U\subset V$ with $a(U)>0$ drop the assumption of $G$-stability. The sum of its $G$-translates has all 67 dimensions. Since the action on each sign is scalar, $U^{3,1}$ itself projects onto both signs. In particular it has dimension at least 41 and meets the 41-dimensional sign in dimension at least $41-26=15$. This intersection survives in **every** translate. The intersection of all translates is thus $G$-stable with positive $a$, so $a(U)=67$. This proves the projected rank assertion by applying it to the image projected to $V$.

All these statements about images of correspondences also hold over $\mathbb C$. Spread the smooth projective sources, maps and any component resolutions used in forming the correspondence to a smooth connected base over $\overline{\mathbb Q}$ and specialize at an algebraic point as in the [fixed proof](cyclic-prym-fixed.md#a-kernel-defined-over-the-rationals). The image in the constant Betti space of $X$ is locally constant by compatibility with transport. Hence we can perform the whole image argument over number fields, preserving the actual Betti subspace.

## Removing the other characters

Label characters by the powers for $T$, for the simultaneous $(u,w)$ action and for parity, in that order. Use pullback throughout. The rational sectors represented by $(1,0,0)$ and $(1,0,1)$ are $V$ and a second space $O$, respectively. Each has $a=67$. The other eight sectors have $a$ equal to $57,56,55,54,23,19,15,13$ in decreasing order. To check this count, group the degree-six box monomials by the character of $m+\mathbf 1$ up to negation, where $m$ is the exponent vector. This computes the dimensions at Fermat, and they are constant along the smooth part of the invariant line joining it to $X$. Equivalently the graded character series of the Jacobian complete intersection is constant. The ambient class has type $(2,2)$.

Let $W$ be an image as in the theorem. We claim $a(\pi_O W)<67$. Enlarge $\pi_O W$ by all group and Galois conjugates to $S\subset O$. Every summand has zero $(4,0)$ and $(0,4)$ since it comes from degree two with twist $(-1)$. The $G$-stable sum has crystalline realization at 11 as above. Weak admissibility implies it has no slopes below one, since its filtration begins in step one. But $O$ **has slope $1/2$** by the calculation below. Thus $O/S$ has a nonzero part of slopes below one.

If $a(S)=67$, the quotient has $\dim\operatorname{gr}^0_F=1$ and $\dim\operatorname{gr}^1_F=0$ by Hodge symmetry. Indeed $O$ contains the unique $(0,4)$ class, with inverse determinant character. Work over the unramified quadratic extension of $\mathbb Q_{11}$. Semilinear Frobenius exchanges the two $T$ characters of $O/S$, so the subspace of slopes below one has even positive dimension $2m$. With the induced filtration it satisfies
$$
            t_H\ \ge\ 2(2m-1)\ \ge\ 2m\ >\ t_N ,
$$
contrary to weak admissibility. This proves the claim.

Suppose now $a(\pi_V W)=67$. For each rational sector other than $V$, intersect $W$ with the kernel of its projection, retaining the new intersection for the next step. Each time the loss of dimension on $(3,1)$ is strictly less than 67 by the bounds just proved. The rank of projection to $V$ therefore stays positive and must return to 67 by the projected rank result for constructed subspaces. After all nine steps the result is $W\cap V$. It contains the full $(3,1)$ part of $V$, as asserted. The injectivity on $(1,3)$ follows from duality with the Gysin map and the perfect pairing between $V^{3,1}$ and $V^{1,3}$.

## A slope below one on the parity-odd pair

Put $p=11$, $P=7F$ and $D_p=(P(Z^p)-P^p)/p$. Write $O^+,O^-$ with the same $T$-sign convention as $V$. Use the integral lattice and the steps one and two of the [divided power calculation](cyclic-prym-fixed.md#the-divided-frobenius-formula). The [vanishings and freeness](cyclic-prym-fixed.md#good-reduction-and-the-first-graded-piece) there apply to these nontrivial characters too. This time $\operatorname{gr}^0_F O^-$ is a line and $F^1 O^+=O^+$. Denote the lattices by the same letters. Frobenius carries $O^-$ into $O^+$ and $O^+$ into $pO^-$. It carries $F^1 O^-$ into $pO^+$. Thus $\psi=\varphi^2/p$ acts integrally on $O^-$ and modulo $p$ kills $F^1 O^-$. It suffices to show that the induced scalar on $\operatorname{gr}^0_F O^-$ is nonzero. Then the reduction of the characteristic polynomial has a nonzero root, giving a unit eigenvalue of $\psi$ and slope $1/2$ for $\varphi$. As before we can compute in monomial coordinates over the prime field and then extend to the unramified quadratic field, where $\psi$ is linear.

Read the degree-zero term of the divided power complex modulo filtration step one or two. These terms are respectively $\mathcal O_X$ and $\mathcal O_{\mathbb P}/(P^2)$ on $\mathbb P^5$. Their degree-four cohomologies identify by the boundary maps with the top cohomology of $\mathcal O(-6)$ and $\mathcal O(-12)$. For the second quotient, projection of the truncated complex onto this term is injective on degree-four cohomology since $H^3(\Omega^1_{\mathbb P}|_X)=0$.

* Represent the generator by $e=Z^{-\mathbf 1}$, taking a Čech cochain $h$ with $\partial h=P e$ in the residue field. After the first Frobenius the degree-zero term is $h^p\bmod P^2$, since changes by $P$ die modulo $P^2$ after taking the $p$th power. Its top Laurent class is $v=P^{p-2}e^p$. We now have an input in $O^+$ modulo $F^2$.
* For the second step write the degree-zero term as $P u\bmod P^2$ with $\partial u=P v$, choosing representatives as in the fixed proof. This is possible since the class is in $F^1$ and $H^3(\mathcal O_X)=0$. Apply $\varphi/p$ and project to step zero modulo step one. This gives $D_p u^p\bmod P$, hence top Laurent class $D_p P^{p-1} v^p$. The computation only depends on the class modulo step two since Frobenius carries that step into $p^2$ times the complex.

Therefore the scalar is
$$
 c=[Z^{(p^2-1)\mathbf 1}]\,D_p P^{p^2-p-1}\bmod p .                   \tag{2}
$$
Equivalently it is the central coefficient of $P^{p^2-1}$ divided by $p$, reduced modulo $p$. Indeed expand
$$
              P^{p^2-1}=(P(Z^p)-pD_p)^{p-1}P^{p-1}
$$
modulo $p^2$. For the term without $D_p$, the exponents from $P^{p-1}$ would all have to be $p-1$ by reduction modulo $p$ and the total degree. Its $T$ exponent is a multiple of three instead. The linear term gives (2) since $-p(p-1)\equiv p\bmod p^2$ and $P(Z^p)\equiv P^p\bmod p$.

The [integer replay](cyclic_prym_single.py) sums 423,596 multinomials for the central coefficient of $P^{120}$ and obtains $55\bmod121$. For clarity, the counts $A,B,C,D,E,G$ of the mixed monomials in record order satisfy
$$
 C\equiv D,\quad E\equiv -3D,\quad A\equiv -D-G\pmod 6,\qquad B\equiv A\pmod 2 .
$$
These follow by requiring each residual exponent to be a nonnegative multiple of six. The six pure counts are then forced.

A second computation works through the 27 Laurent indices $b=\mathbf 1+m$ with $|m|=6$ and monomial weight $(1,0,0)$. The first-step image has coordinates $c_b=[Z^{p\mathbf 1-b}]P^{p-2}$ and satisfies the gradient constraint. The functional for the last step has coefficients
$$
 d_b=[Z^{pb-\mathbf 1}]\,D_p P^{p-1}
       =-[Z^{pb-\mathbf 1}]\,P^{2p-1}/p\bmod p .
$$
An exponent $j$ of $P$ contributing through $P(Z^p)$ would have $j_i\le m_i$ for each $i$, hence $j=m$ by degree, impossible by weight. Thus all counts are below $p$ and the divided multinomials can use inverse factorials modulo $p$. This calculation gives $\sum c_b d_b=5$, agreeing with (2).

## One irreducible component

If a nonzero class of $H^{3,1}(V)$ vanishes off a given divisor on $X$, resolve the boundary and push its Gysin images back to $X$, as in the [normal crossings argument](cyclic-prym-fixed.md#a-kernel-defined-over-the-rationals). By strictness at least one component map $f$ has nonzero projected $(3,1)$ image. It cannot have image of dimension at most two, since then the pullback of any smooth $(1,3)$ form vanishes by differential rank. Its image is one of the original prime divisors. By the theorem this divisor alone supports all 67 classes. The argument also works starting from a supported $(3,1)$ class with nonzero projection to $V$.

By Lefschetz, $\operatorname{Pic}(X)=\mathbb Z[\mathcal O_X(1)]$, and sections lift to homogeneous polynomials by the restriction sequence. So the prime divisor has an equation $D_0$ of positive degree at most the degree of the original equation $D$, with $X\cap V(D_0)$ integral as a scheme. The [prescribed-support theorem](../../docs/01-certificates.md#prescribed-support-and-pole-multiplicity) applies at $q=1$ with arbitrary homogeneous denominators if no field parities are required. It gives the normalized equations with $D_0$, and also with $D$ itself, separately for **every** label. The [unrestricted lower bound](unrestricted-septic-and-octic-section.md) therefore applies to one prime component. No union of components all of classes at most seven can suffice, with any multiplicities. A denominator of minimal degree cuts out a single reduced integral divisor on $X$.

The contributing prime divisor cannot have rational singularities. Indeed $H^2(\mathcal O_{X\cap V(D_0)})=0$ by the complete intersection sequence. For rational singularities the same would hold on a resolution. Any two smooth projective resolutions have the same holomorphic two-forms, and a resolution with exceptional centers of smaller image cannot contribute by those centers. More directly, in a log resolution of this single prime divisor only its strict transform can have three-dimensional image. That transform must have at least 67 holomorphic two-forms.

## The Jacobian ideal and the octic direction

Let $R=\mathbb C[Z]/J(F)$, and $I\subset R$ the ideal generated by the 67 labels. Then
$$
 \operatorname{Ann}_R(I)_d=0\quad (d\le11),\qquad
 \dim\operatorname{Ann}_R(I)_{12}=2.                                     \tag{3}
$$
Here are two checks.

1. Use the box basis at the Fermat reduction modulo five. The regular gradient sequence has the same Hilbert series as in characteristic zero, so the graded rings over $\mathbb Z_{(5)}$ are free in each degree by the structure theorem and equality of dimensions. Multiplication by the labels is monomial at five. Among box monomials of degree at most 12 the only ones killed by **all** labels are the fourth powers of $uvT$ and $xyw$. This gives the upper bounds on the kernels over $\mathbb C$.
2. Compute $R/I$ directly over $\mathbb Q$. In the polynomial ring we can use all 73 degree-six monomials of the two weights, by the [six gradient pivots](cyclic-prym-fixed.md#good-reduction-and-the-first-graded-piece). In degrees 12 and 13 this leaves 344 and 381 monomials before imposing the remaining gradient relations. Form all monomial multiples of partials and eliminate over the rationals. In degree 12 the only remaining dimensions are one each in weights $(0,2,0),(1,1,0)$. Degree 13 is zero, hence so are all higher degrees. The perfect pairing of the Jacobian complete intersection in degree 24 identifies the annihilator in degree $d$ with the dual quotient in degree $24-d$ up to socle character. Indeed one can test vanishing of a product against every complementary degree. The socle character $(1,0,0)$ follows from the same equivariant Hilbert series as at Fermat. Thus the two annihilator weights in degree 12 are again $(1,1,0),(0,2,0)$.

Explicit generators come from writing
$$
         \nabla_{\mathbf X} F=H_{\mathbf X}\mathbf X,\qquad
         \nabla_{\mathbf Y} F=H_{\mathbf Y}\mathbf Y
$$
for the coordinate triples $\mathbf X=(u,v,T)^t,\ \mathbf Y=(x,y,w)^t$. This is possible with quartic entries because the sextic is even in each triple. The determinants annihilate the respective triples in $R$ by the adjugate identity. Each label involves both triples. Choose entries by factoring one variable of the given triple from each term, so the reductions at five give the two independent monomials above. This gives simultaneous solutions of the first equation in degree 12. The second equation remains necessary.

Now suppose $D$ of degree $d$ is a successful homogeneous denominator. By the single-support result we have [ordinary identities](../../docs/05-computation.md#51-fixing-a-denominator-makes-the-problem-linear) for each label $B$,
$$
              N_B(F)=BD,\qquad D\operatorname{div}N_B-N_B(D)=FC_B .
$$
Equation (3) forces $D\in J(F)$ for $d\le11$. In particular the entire branch $t\ne0$ of the [octic direction](first-octic-direction.md) $D=tD_*+L(F)$ is excluded, even for isolated mixed-character adjustments. Together with the [zero-scalar result](octic-five-component-zero-scalar.md) this closes the proper invariant `12345` chart for actual certificates. It does not decide the full degree-eight problem.

A further necessary test keeps both identities. In the formal ring
$$
        R_s=\mathbb C[Z][[s]]/(\nabla(F+sD))
$$
Euler gives $6F=-sdD$, and $N_B(F+sD)=0$ gives
$$
          D\big(B+s\operatorname{div}N_B+s^2 d C_B/6\big)=0 .         \tag{4}
$$
Here $s$ is a nonzerodivisor. Indeed a combination of the deformed partials divisible by $s$ reduces to a relation on the regular sequence of original partials. Subtract lifts of its Koszul relations on the deformed partials, then divide the coefficients by $s$. In particular any leading coefficient of $D$ at order $j$ in $s$ lies in $\operatorname{Ann}_R(I)_{d+j(d-6)}$, by (4) with $s$ assigned degree $6-d$.

For $d=8$ write $D=L(F)$ with a cubic field $L$. In $R_s$ this gives $D=-sL(D)$, so (3) forces $L(D)=U(F)$ for a quintic field $U$. Equivalently
$$
                    \sum F_{ij} L_i L_j=0\quad\text{in }R_{10},
$$
with **no source multiplier**. Then $D=s^2 U(D)$ in $R_s$, so $[U(D)]$ lies in the two-dimensional space (3). If $D$ is in a single character $h$, choose $L,U$ of weights $h,2h$ as derivations. The weight $3h$ of $U(D)$ has both order-three coordinates zero, so in this case $[U(D)]=0$ as well.

## Reproduction

Run from the repository root with Python 3.10 or later, SymPy, NumPy, PyYAML and a C++17 compiler.

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_frobenius.py" --cross-check
python3 -B "$d/cyclic_prym_single.py"
~~~

The first command checks the smoothness and Frobenius inputs of the fixed-member proof. The second checks the character counts, the two computations of (2), the box enumeration and the rational ranks in (3). The geometric and comparison arguments require mathematical review.

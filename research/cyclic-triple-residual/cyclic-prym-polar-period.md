# A constant period on a polar pencil

**Construction test for review, over $\mathbb C$.** Given a threefold mapping to the [protected sextic](../../data/cyclic-triple-residual/instance.rec), choose two general directional derivatives of the sextic. Take their ratio $s$. On a dense open of the image, write its equations as $F=D=0$. The input to use on the polar surface is the residue with numerator
$$
                         A(D_a-sD_b),\qquad A=u^3x^3.
$$
The minimal Picard–Fuchs equation of this two-form must have **the constant solution one**. This is necessary and sufficient for the threefold to contribute. One can use the two-variable differential field of the surface and take derivatives there. No smoothness of the image divisor is required.

There is a second version with **a single auxiliary form independent of all 67 inputs**. In a sufficiently ample pencil, take a residue coming from a global section of $K_Y$ twisted by the pencil. Its derivatives, starting at order zero, generate precisely the varying part. Appending the 67 columns gives rank gain **zero or 67**, and the latter is the goal. Only one new column is needed to prove it.

We give the corresponding test for $[T:T']$ with the [complementary root](cyclic-prym-complementary-pair.md). A simple pole calls for a constant solution and a double pole for an affine solution of nonzero slope. We include the case of a multiple or singular fiber. The [Fermat example](#the-complete-trace-on-the-fermat-join) uses all five roots on the polar fiber. It gives a nonzero constant for the specified numerator. On the protected member **the existence of a passing threefold is open**. Even simultaneous independence of the 67 holomorphic two-forms can give rank gain zero.

This develops the [curve determinant](cyclic-prym-curve-test.md), the [marked period argument](cyclic-prym-mark-fiber.md) and [three-fiber construction](cyclic-prym-three-fibers.md). It applies to the [full wave equation (8)](cyclic-prym-wave.md#the-moving-term) by the equivalence with the protected test. This note and its [replay](cyclic_prym_polar_period.py) were prepared with OpenAI Codex assistance.

## The polar two-form

Use $Z=(u,v,T,x,y,w)$, $X=(F=0)$ and $\Xi$ the contraction of their six-volume with the Euler field. Let $g:Y\to X$ be a morphism from a smooth projective integral threefold with three-dimensional image. Write $L_Y=g^*\mathcal O_X(1)$ and $\gamma_A\in H^1(X,\Omega_X^3)$ for the double-pole class with sextic numerator $A$. Normalize it by the [normal connecting map contracted into the volume](cyclic-prym-curve-test.md#direct-test-on-the-sextic), up to one common sign.

Take general constant vectors $a,b$ of length six and set
$$
            P=F_a=\sum_i a_i F_i,\qquad Q=F_b,\qquad s=P/Q ,
$$
using the pullbacks on $Y$. More generally use a line bundle $H$ on $Y$ and vectors of sections of $H-5L_Y$ with $P,Q\in H^0(Y,H)$. Assume $s$ is nonconstant, the base is empty or a smooth transverse intersection of codimension two, and the general fiber divisor $S_t=(P-tQ=0)$ is smooth. These hold in the constant case by Bertini. Indeed the partials have no base point and define a finite map on $X$ since their line bundle is ample. Their pullback has three-dimensional image. The constant case uses $H=5L_Y$.

For the pencil $f\colon\widetilde Y\to\mathbb P^1$ blow up the base. The general fiber is isomorphic to $S_t$ since the base there is Cartier. Keep all components. Use
$$
  \Omega_A=\frac{A\,g^*(\iota_a\iota_b\Xi)}{Q^2},\qquad
          \sigma_A=\frac{\Omega_A}{ds},\qquad w_A=[\sigma_A]
            \in H^2_{\rm dR}(S_{\rm gen}/\mathbb C(s)).                  \tag{1}
$$
The contraction notation evaluates $b,a$ in that order before inserting the three tangent vectors pushed forward by $g$. Local frames can be used. The weights of the numerator and denominator agree, and adding radial lift directions does nothing.

**Regularity and trace.** In fact $\Omega_A$ is a global section of $K_{\widetilde Y}+2f^*(\infty)$, so (1) uses a relative holomorphic two-form on the smooth open. For each $\alpha\in H^2(\widetilde Y,\mathcal O_{\widetilde Y})$ its complete period is
$$
      \int_{S_t}\sigma_A(t)\wedge\alpha|_{S_t}
                =\langle\widetilde g^*\gamma_A,\alpha\rangle
                                                        \tag{2}
$$
with compatible residue and Serre trace normalizations, where $\widetilde g$ is the map to $X$. In particular the left side is **constant**.

Here and below use $\alpha$ by Hodge decomposition in integrations. To see the assertion, write $P_t=P-tQ$ and $c=a-tb$. On any open with $F_i\ne0$ use the normal lift $A\partial_i/F_i$. Compare it to $Ac/P_t$ off the polar divisor. Their difference contracts into the volume and after pullback has principal part
$$
                \frac{A\,g^*(\iota_c\iota_{\partial_i}\Xi)}
                                   {P_t F_i}\pmod {K_Y}.
$$
The differences between the regular normal lifts give precisely $g^*\gamma_A$. Where $Q\ne0$ one can use $Ab/Q$ instead of $A\partial_i/F_i$. Thus the displayed principal part is represented there by $\Omega_A/(s-t)$. The expressions with the local $F_i$ show that the residue is a global canonical form on the smooth $S_t$. This argument works with the lifts along $g$, without extending their coefficients to $X$.

For clarity at the base, $g^*(\iota_a\iota_b\Xi)$ belongs locally to $(P,Q)K_Y$ after trivializing. Indeed replace $a,b$ by their tangent parts using $\partial_i/F_i$. The term with both tangent parts is zero by dimension on $X$. In the blowup the numerator acquires at least two exceptional factors, one from this ideal and one from the Jacobian. They cancel the two in $Q^2$. The forms with denominator $P_t$ have at most a simple pole along the strict fiber, since the same Jacobian cancels the exceptional factor of $P_t$. Consequently the principal part upstairs is exactly that of $\Omega_A/(s-t)$ near the fiber and zero elsewhere, using zero as the local comparison off the fiber. This is the boundary of $\sigma_A(t)$ in $H^1(K_{\widetilde Y})$ by adjunction. Serre duality gives (2). Pullback on $H^1(K_Y)$ is injective by degree-one push-pull.

### On the equation of the image

For a prime image cut by a degree-$d$ polynomial $D$, one can work on its resolution. Use constant $a,b$ here. At a smooth image point with $Q\ne0$ the vector $c$ is tangent to $X$ along $S_t$. The form (1) on the general fiber is
$$
  \boxed{\qquad
          \operatorname{Res}_{F,D,F_c}
          \frac{A\,D_c\,\Xi}{F D F_c},\qquad c=a-tb .
        \qquad}                                                        \tag{3}
$$
Indeed restricting the contraction of the volume of $X$ by $c$ to $D=0$ multiplies the residue volume there by $D_c$. In (1) one factor $Q$ is used for the normal to $X$ and the other cancels against $ds=dF_c/Q$ on that fiber. The numerator degree is $d+5$ as required. Use this expression on the dense smooth locus and (1) for its extension. If the resolution has exceptional divisors, a general polar does not contain any of them. The formula thus determines the form on every component. Changing the representative $D$ by a multiple of $F$ does not change (3). Every prime divisor is a section of this kind by weak Lefschetz and the hypersurface sequence. A further generically finite cover of the threefold preserves detection by push-pull.

## A one-variable test

Use $\nabla$ for Gauss–Manin in $s$, $n$ for the dimension of the degree-two system, and $w_i=\nabla^i w_A$. Then
$$
 \boxed{\quad g^*\gamma_A\ne0
     \quad\Longleftrightarrow\quad
     w_0\notin\langle w_1,\ldots,w_n\rangle_{\mathbb C(s)}
     \quad\Longleftrightarrow\quad \mathcal L(1)=0 .\quad}               \tag{4}
$$
Here $\mathcal L$ is the **minimal monic** scalar operator annihilating $w_A$, taken to be $1$ for the zero class. Existence of such a threefold for the one specified $A$ is equivalent to existence of the certificate by the [single-support theorem](cyclic-prym-single.md) and duality.

Indeed a nonzero pairing in (2) gives a flat functional separating $w_0$ from the positive derivatives. Conversely the positive span stabilizes at the first dependence by differentiation. In the indicated noninclusion case the quotient of the cyclic system by the positive span has flat basis given by the image of $w_0$. The functional sending that image to one extends to the whole local system by semisimplicity. Use fiber Poincaré duality and global invariant cycles to realize it by a class on $\widetilde Y$, of which only type $(0,2)$ contributes. See Deligne, [*Théorie de Hodge II*](https://www.numdam.org/item/PMIHES_1971__40__5_0/), Theorem 4.1.1(ii), Corollary 4.1.2, Proposition 4.2.5 and Theorem 4.2.6, applied over a connected smooth base open with smooth projective surface fibers and smooth projective total compactification. A linear dependence with the least possible top order on the consecutive columns gives the last equality test in (4).

For computation one can restrict to any dense smooth affine open of the generic surface meeting every component, shrinking the base as needed. One may even compute modulo exacts in its function field, taking all components. Indeed any relation in the field holds on a smaller such open. The kernel on degree two is spanned by classes of deleted curves, by localization, resolving the boundary if needed. One may delete an additional very ample divisor so that the span contains an ample class on each component and is nondegenerate by the Hodge index theorem. After a finite extension and shrinking, these divisor classes are flat and orthogonal to the holomorphic section by type, hence to all its derivatives. This gives injectivity on the tested span. In particular one can choose two separating parameters, differentiate at fixed parameters, and use the quotient by the two ordinary partials on differential coefficients. This computes the connection by Lie differentiation, independent of lift modulo exacts.

## One auxiliary form for every input

Fix $Y,g$. Use $H$ a sufficiently high multiple of any very ample line bundle on $Y$. Take $P,Q$ general in the complete linear system. They admit the vector presentations above, since the six partials generate $5L_Y$ everywhere and Serre vanishing applies to the twisted kernel of evaluation. Choose any
$$
                    0\ne R\in H^0(Y,K_Y+H).
$$
Such sections exist by taking the multiple large. Let $v$ be the class of the residue of $R/(P-tQ)$ on $S_t$. Over $\mathbb C(s)$ form the matrix of columns
$$
                B=(v,\nabla v,\nabla^2 v,\ldots)
$$
stopping at the first dependence. For $C$ take the columns $w_A$ of (1) over the [67 labels](cyclic-prym-fixed.md#labels-and-consequences). Then
$$
  \boxed{\quad
   \operatorname{rank} B=b_2(S_t)-b_2(Y),\qquad
   \operatorname{rank}(B,C)-\operatorname{rank}B
                  =\dim g^* V^{3,1}\ \in\{0,67\}.
        \quad}                                                         \tag{5}
$$
One does not need the Betti numbers when testing by successive derivatives. The affine computation above also works for the combined columns.

Here is why a single auxiliary form works. The fixed subspace of the pencil is the restriction of $H^2(Y)$, by global invariant cycles. The blowup along the smooth connected base curve adds only the exceptional class, restricting to the base divisor class already supplied by $H$. Connectedness follows by weak Lefschetz for the two general ample cuts. Restriction on $H^2(Y)$ is injective by the same theorem and the fixed subspace is nondegenerate by hard Lefschetz. Its orthogonal complement is the vanishing cohomology and is absolutely irreducible if nonzero, by Deligne, [*La conjecture de Weil I*](https://www.numdam.org/item/PMIHES_1974__43__273_0/), ``5.1–5.5, especially Proposition 5.3 and Corollary 5.5. We use a general hyperplane pencil in the embedding by $H$ of a smooth connected projective complex threefold.

The residue $v$ is nonzero since the generic surface is not contained in the zero divisor of $R$. It pairs to zero with every fixed class. Indeed the form extends as a section of $K_Y+H$, so its adjunction boundary is zero and (as for (2)) only type $(0,2)$ can pair. Thus $B$ generates a nonzero differential subsystem in the vanishing part, necessarily the whole part. Projecting (1) to the fixed subspace now computes the rank of the pairings (2) by nondegeneracy. These pairings are constant and equal to the restrictions on the right of (5) by Serre duality, so the rank is the same over the function field. The dichotomy follows from [all 67 classes on one divisor](cyclic-prym-single.md). The ample hypothesis here is on $Y$ itself. For a resolution the ordinary pullback of the polar system need not have the required monodromy.

### Why a visibly nonzero form is insufficient

Take for $D$ a general polynomial of degree $d\ge7$ and use ordinary constant polars. The smooth threefold $Y$ has $H^{0,2}=0$ by weak Lefschetz, so every input has zero fixed projection. Nevertheless the 67 forms (3) are independent. In fact the general complete intersection $F,D,F_c$ is smooth and connected by Bertini and ampleness. One can take $F,F_c$ first and $D$ general afterwards. The factor $D_c$ is generically nonzero there, since at a point of $F=F_c=0$ off the direction $[c]$, the value of $D$ and the derivative along $c$ are independent conditions. The complete intersection ideal is saturated. Its degree-six part lies in the gradient ideal of $F$ by Euler's identity. The replay verifies independence of the 67 labels modulo that ideal. The adjunction description gives the asserted independence.

Conversely, on the very same protected $X$, the [quaternion construction](cyclic-prym-quaternion.md) supplies nonzero constant periods for some inputs in the rotation-fixed sector. Indeed take a detecting surface slice and transpose the correspondence. The nonzero image on the surface implies nonzero pullback on a resolution of at least one three-dimensional image component, to which (4) applies. This does not establish a constant period in either required rotation character.

## The pencil of two roots

Write $F=T^6+L T^3+M$ as in [the spatial calculation](cyclic-prym-spatial-determinant.md). Take a smooth projective threefold with a map to the ordered pairs $T'^3=-L-T^3$ over $X$, and suppose $[T:T']$ nonconstant. Resolve the pencil, denoting the resulting source by $Y$ again, with $g:Y\to X$. Write
$$
     [a:b]=[T:T'],\quad T=ea,\quad T'=eb,\qquad
     M=e^6 a^3 b^3,\qquad L=-e^3(a^3+b^3).
$$
Here $e$ is regular as a section of $L_Y-f^*\mathcal O(1)$ by using the two charts. Let $r=a/b$, $B_0=f^*(0)$ and $B_\infty=f^*(\infty)$. For $j=1,2$ use the inputs
$$
                A_j=T^{2-j}(2T^3+L)Q_j,\qquad Q_j=v^j x .
$$
These lie in the indicated span of 67. Let $\Omega_4$ be the spatial Euler volume and $\eta_{M,i}=\iota_{\partial_i}\Omega_4/M_i$. On the chart $b=1$ retain the normal coefficient by restricting the **top form**
$$
    \psi_j=\frac{Q_j\,g^*\eta_{M,i}}{3 e^j}\pmod{r^j}
         \quad\text{on }j B_0 .                                      \tag{6}
$$
Take any $G\in H^0(Y,K_Y+(j+1)B_\infty)$ extending this datum and set $w=[G/dr]$ on the full smooth generic fiber. Such an extension always exists. We have
$$
 \boxed{\quad
   g^*\gamma_{A_j}\ne0
    \quad\Longleftrightarrow\quad
   \nabla^{j-1} w\notin
               \langle \nabla^j w,\nabla^{j+1}w,\ldots\rangle_{\mathbb C(r)}.
       \quad}                                                        \tag{7}
$$
Here $\nabla$ uses $r$. Equivalently the minimal equation of $w$ has a polynomial solution of degree **exactly** $j-1$. As before stop at the first dependence in the span. Existence for either specified input is equivalent to existence of the certificate. Indeed a contributing resolution can be pulled up to the ordered incidence, keeping every partner, with push-pull multiplying by three. A contributing image cannot be vertical by [vanishing at every constant level](cyclic-prym-tangency.md#1-all-levels-on-the-original-fourfold), since $T^3/L=-a^3/(a^3+b^3)$ where defined, including the projective level at infinity. The base $T=L=0$ has dimension only two.

For regularity use the [base calculation in the three-fiber test](cyclic-prym-three-fibers.md#regularity-over-the-base-of-the-pencil). At a prime divisor with $m=\operatorname{ord}e>0$, the orders of $M,L$ are at least $6m,3m$, so the order of the pulled-back local lift of $\eta_M$ is at least $3m-1\ge jm$. At $B_0$ changes of lift involve $M,dM$, of order at least $6m+3\operatorname{ord}(r)-1$. The same estimate applies for $m=0$. Thus division by $e^j$ and restriction in (6) are valid, including all multiplicities. The [normal lift formula](cyclic-prym-contact.md#proof-of-2) uses $A_j/F_T=Q_j/(3T^j)$. In the other denominator one can replace $F_i$ by $M_i$ since they differ by $T^3 L_i$. These bounds show that the only principal part is (6) divided by $r^j$ at zero. On the chart $a=1$ there is no pole even where $e=0$.

The divisor sequence for restriction to $jB_0$ uses multiplication from $K_Y+B_\infty$ to $K_Y+(j+1)B_\infty$ by a base section. This is injective on $H^1$ by [Kollár injectivity as used here](cyclic-prym-three-fibers.md#both-extensions-always-exist), since $B_\infty$ is pulled back from the line. This proves existence of $G$.

For a global $(0,2)$ class $\alpha$ the period of $G/dr$ is a polynomial $\rho(r)$ of degree at most $j-1$. Indeed the canonical pushforward of $\alpha\cup G$ is a section of $K_{\mathbb P^1}((j+1)\infty)$ equal to $\rho(r)\,dr$ on the smooth locus. Define this pushforward by Serre duality as in the [coefficient test](cyclic-prym-three-fibers.md#extracting-one-coefficient-after-pushforward). The pairing with the boundary is
$$
         \operatorname{Res}_{0}\frac{\rho(r)\,dr}{r^j}
                          =[r^{j-1}]\rho(r).                           \tag{8}
$$
Indeed $G/r^j$ on the overlap of the inverse images of the two affine lines is a Čech representative, regular there and with precisely the prescribed principal part at zero. This is cup product of $G$ with the pullback of the base cocycle $r^{-j}$ in the finite frame of $\mathcal O(-(j+1)\infty)$. Base duality gives (8) even for a nonsmooth fiber. The answer is independent of $G$.

Apply the argument of (4) to $\nabla^{j-1}w$. The functional giving one on its image and zero on higher derivatives extends to the whole system. Its period on $w$ is a polynomial with nonzero coefficient in (8). Conversely every such period gives separation. The same conclusion holds for a polynomial solution of the minimal equation since differentiation of the cyclic basis gives its companion system. The derivatives of the single-valued solution give a flat functional on that system, to which the same extension argument applies.

In particular at a smooth central fiber in (6), the first two orders use the **stationary** spatial equations $M=r^3e^6$ and $L=-(1+r^3)e^3$. For $j=1$ only the spatial normal velocity enters, and for $j=2$ one more coefficient is needed. For any proposed motion, (7) retains the requirement of a global contribution.

## The complete trace on the Fermat join

Change $X$ to the Fermat fourfold. Use the [join threefold](cyclic-prym-curve-test.md#positive-example-on-the-fermat-fourfold) over the product of the two plane Fermat sextics and take general **mixed** constant vectors $a,b$. On the usual chart write $Z=(\lambda p,q)$ with $p=(1,v_*,T_*)$, $q=(1,y_*,w_*)$. The equation $D$ is the sum of the first three sixth powers. Write $U,V$ for the sums of fifth powers weighted by $a-sb$ in the two triples of $p,q$, respectively. The polar surface has
$$
             F_{a-sb}=6(\lambda^5 U+V)=0 .
$$
Its map to the product of curves has degree five. Put $\omega=dT_*\wedge dw_* /(36v_*^5y_*^5)$. For a numerator of bidegree $(d,6-d)$, (3) gives
$$
     \sigma_A=\frac{\lambda^{d-3}}5 A(p,q)\,\omega .
$$
Indeed residue by $F,D$ gives $\lambda^{-4}d\lambda\wedge\omega$ up to sign, using the factor $\lambda^2$ of affine volume and $\lambda^6$ in $D$. The factor $D_{a-sb}=6\lambda^5 U$ is divided by $30\lambda^4 U$ in taking the last residue.

Trace along the entire degree-five map gives $A(p,q)\omega$ for $d=3$ and zero otherwise, since $-3\le d-3\le3$. The trace of canonical forms is computed generically and extends on the product. This also computes all fixed pairings since $H^{0,2}$ on the projective bundle comes from that product and is unchanged by the pencil blowup. For $d=3$ the displayed form is itself pulled back from the fixed product, hence flat. The resulting 100 products of plane cubics are independent by adjunction. They include the input $u^3x^3$ and 29 other labels from the 67. This example does not use the protected dichotomy at Fermat.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_polar_period.py
~~~

Use Python 3.10 or later, SymPy and PyYAML. The replay checks the protected degree-six rank $103$, both root equations and the residue coefficient, the contraction factors and the five-root trace by a companion matrix over a rational function field. The geometric assertions and period comparisons require review.

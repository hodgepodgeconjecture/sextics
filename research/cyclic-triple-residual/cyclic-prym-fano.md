# A product with a fixed elliptic curve

Use the [one-parameter pencil](cyclic-prym-line.md), with $k$ generic. There is an exact transfer to a product of a threefold and a constant elliptic curve. In this presentation the field test is

$$
          \boxed{\qquad \Omega_{\mathcal F}\wedge X_E\,dX_E/Y_E
                 \quad\text{is exact on the function field of }
                 \mathcal F\times E .\qquad}                         \tag{1}
$$

Here $\Omega_{\mathcal F}$ is a **nonzero holomorphic three-form** on a smooth projective model of the line incidence below. The second factor is a differential of the second kind on $E\colon Y_E^2=1+X_E^3$. Its only pole is a double pole at infinity. The two variables of $E$ are independent of the incidence. The [field formula](#the-rational-equation) for (1) separates the elliptic operator from the three other derivatives.

This is equivalent to a nonzero generic rational relation in the protected sector on that pencil. A positive answer would suffice for the protected certificate. A negative answer on the pencil would leave the single protected member undecided. Neither answer is established here. The argument is a mathematical proof for review with an [exact replay](cyclic_prym_fano.py), prepared with OpenAI Codex assistance.

## The threefold of lines

Use $\mathbf x=(u,v,x,y,w)$ and
$$
 F=T^6+LT^3+M,\quad L=kL_*,\quad M=\sum_{\mathbf x}x_i^6+kM_*,
 \qquad
 L_*=u^3+uyw+vxy,\quad M_*=u^3vxy+u^2xyw^2+uvy^3w .
$$
Let $X=\{F=0\}$. The letters $L,M$ here denote homogeneous forms. Work over $\mathbb C(k)$, allowing finite extensions. Use a variable $a$ with $a(4a+1)\ne0$ and adjoin $\xi$ with $\xi^6=a^2(a+1/4)$. Use a line $h(t)$ of five affine linear forms, homogenized on $\mathbb P^1$, and a quadratic $q$. Impose the seven coefficient equations
$$
                       M(h)+a L(h)^2=q^3 .                             \tag{2}
$$
These give lines on the weighted Fano fourfold $V^3=M+aL^2$ with $V$ of weight two. They lift to conics $R^2=q$ on the ordinary sextic $R^6=M+aL^2$ of the [boundary calculation](cyclic-prym-boundary.md#the-auxiliary-sextic). We will use the two roots of $q$ for the trace.

Here are explicit choices of chart and component.

* Write $h=h^{(0)}+t h^{(1)}$. Fix $q=\tau t$ in the affine coordinate, with zeros at $0,\infty$ on the homogeneous line. Fix the last slope $h_w^{(1)}$ to a nonzero constant. This fixes the remaining continuous change of frame of a split nonsingular quadratic. Use $b_1=h_x^{(1)},\ b_2=h_y^{(1)}$ as free coordinates.
* Use the open where the Jacobian of the seven equations in the five intercepts and the first two slopes is invertible. Then $b_1,b_2,a$ are étale coordinates, and the three commuting partial derivatives on the function field are specified by implicit differentiation. Require $L$ nonzero at both roots of $q$.
* Use a geometrically integral component through a deformation of a seed in the [nonvanishing calculation](#two-finite-seeds), passing to a finite extension of the constants if necessary. Equivalently any component with the smoothness conditions below and nonzero trace (3) works. For the first seed one can take $\tau=53$ and $h_w^{(1)}=102$.

Let $\mathcal F$ denote this threefold or its smooth projective model as specified by the context. Put
$$
 \begin{aligned}
        G(\mathbf x)&=v^2w^3,\qquad
        D(t)=\det[h,h_t,h_{b_1},h_{b_2},h_a],\\
        \mathcal R
            &=\sum_{q=0}\operatorname{Res}_t
                  \frac{G(h)D(t)}{L(h)^2 q^2}\,dt,\\
        \Omega_{\mathcal F}
            &=\mathcal R\,db_1\wedge db_2\wedge
                   \frac{\xi\, da}{a(4a+1)} .                         \tag{3}
 \end{aligned}
$$
The determinant has degree at most three since $h-t h_t$ is constant in $t$. The two residues are at $0,\infty$. The last differential is regular on the elliptic curve of $\xi$. The proof that the entire three-form extends holomorphically will use the incidence correspondence.

## The plane sextic and the elliptic map

Write $L,M,G$ also for their restrictions along $h$ when using $t$. Over the threefold take the family $\pi\colon I\to\mathcal F$ of plane sextics
$$
                        T^6+LT^3+q^3-aL^2=0.
$$
The plane uses the two homogeneous coordinates of the line and the additional coordinate $T$. Evaluation $e$ maps to $X$. Work over an open where $M$ and $B=M-L^2/4$ have simple zeros, $q,L$ have no common zero and $h$ has independent columns. The sextic is smooth. Indeed at a vanishing $T$ derivative either $T=0$ and $M=0$, or $T^3=-L/2$ and $B=0$. The $t$ derivative is then respectively $M'$ or $B'$, with local coordinates understood. The vertex of projection to the line is off the sextic. Each smooth plane sextic is geometrically integral.

Set
$$
      d=2\xi^3/a,\qquad \lambda=a/\xi^2,\qquad
      d^2=1+4a,\qquad \lambda^3=4a/(1+4a).
$$
There is a map $\varphi\colon I\to E$ given by
$$
                X_E=\lambda q/T^2,\qquad
                Y_E=(2aL/T^3-1)/d.                                    \tag{4}
$$
It follows directly from $(2aL-T^3)^2=(1+4a)T^6+4a q^3$. At $T=0$ use $X_E/Y_E,1/Y_E$ for regular coordinates near infinity, since $L$ is a unit there. The six points of $T=0$ are simple and each gives a double pole of $X_E$. Thus the map to $E$ has degree six on each fiber.

The map $p=(\pi,\varphi)$ dominates $\mathcal F\times E$ and is generically finite. So is $e\colon I\to X$. Indeed $D\ne0$ implies that the universal line evaluates dominantly onto $\mathbb P^4$ by the differential criterion. The plane family is finite over this universal line, and $X$ is irreducible and finite over $\mathbb P^4$.

## The trace of one conjugate symbol

Let $\omega=\exp(2\pi i/3)$ and use pullback for the character of $T\mapsto\omega T$. Write $\mathcal X^-$ for the complex conjugate of the [rank-186 sector](cyclic-prym-line.md). It is the $\omega^2$ space invariant under the base action with weights $(2,0,3,3,1)$ modulo six. The double-pole symbol
$$
                  \gamma=[T G]_X
$$
is in its $(3,1)$ part. Indeed $G=v^2w^3$ has weight three, compensating the volume character. The $T$ exponent plus one is two. The box class is nonzero at Fermat and belongs to $F^3$, with no $(4,0)$ in this sector.

Resolve a projective graph of $e,p$ equivariantly for $T\mapsto\omega T$, leaving the smooth proper plane family over the chosen open unchanged. The $T$ action fixes $\mathcal F$ and acts by $(X_E,Y_E)\mapsto(\omega X_E,Y_E)$ on $E$. Write $\eta=dX_E/Y_E$, $\nu=X_E\,dX_E/Y_E$. These give respectively the $\omega,\omega^2$ lines of $H^1(E)$ of types $(1,0),(0,1)$. For the second line, $\nu$ has zero residue at its only pole and is nonexact, since a primitive would have a unique simple pole on an elliptic curve.

On smooth projective models define
$$
             A=p_*e^*,\qquad
             \Theta(\gamma)=\pi_*(e^*\gamma\smile\varphi^*\eta).
$$
The image of $\mathcal X^-$ under $A$ is in $H^3(\mathcal F)\otimes\mathbb C[\nu]$ by the $T$ character and Künneth, since the other degrees of $E$ have trivial action. Thus $A\gamma$ is a fixed nonzero scalar times $\Theta(\gamma)\otimes[\nu]$, by integration on $E$. The class $\Theta(\gamma)$ has type $(3,0)$, so is represented by a global holomorphic three-form. We show this form is a fixed nonzero multiple of (3).

### Two sets of ramification points

Use the [double-pole Čech calculation](cyclic-prym-boundary.md#a-nonzero-top-form-calculation) with the normal lifts $\partial_T/F_T$ and $h_t/F_t$ on the plane family, the latter meaning variation of just the spatial coordinates along $h_t$. They apply respectively off the zeros of $F_T$ and near those zeros. It suffices to use these lifts in the pullback of the projective normal sequence. It remains exact on pullback since its terms are locally free. The calculation thus does not require $h_t$ to descend to a vector field on $X$. On overlaps the two contractions of the projective volume numerator, including $TG$, give up to common sign
$$
                 \frac{T G D(t)}{F_T F_t}\,db_1\wedge db_2\wedge da .
$$
Indeed the $\partial_T$ contraction removes the $T$ row and the $h_t$ column removes any remaining $dt$ in this three-form. These computations can be made in any affine line coordinate with the ramification points finite. All degree bounds and residue sums also apply with the original coordinate by change of homogeneous frame. Cup with $\eta$ and take the Serre trace over the curve. This gives the sum of the residues at $F_T=0$ of the displayed scalar times the relative pullback of $\eta$. Proper trace on the smooth family is the restriction of the compact trace, as in the linked calculation.

At the indicated points use $T$ as local parameter. Since $dt/dT=-F_T/F_t$, the term with $dq/dT$ in $dX_E/dT$ contributes no residue. Indeed after multiplication by $T/(Y_E F_T)$ it is regular even at $T=0$ by the cubic pole of $Y_E$. The part from differentiating $T^{-2}$ gives
$$
                  \frac{\lambda q}{d}\,
                    \frac{-2d^2 T}{(2aL-T^3) F_T}\,dT
$$
before the factor $G D/F_t$. At $T=0$ this last rational differential after removing $\lambda q/d$ has residue $-d^2/(3aL^2)$. At $2T^3+L=0$ it has residue $4/(9L^2)$ at each of three points, since $F_{TT}=18T^4$ there. Consequently the sum, apart from the common sign and base differentials, is
$$
     \frac{\lambda}{3d}\left[
       4\sum_{B=0}\frac{q G D}{L^2 B'}
       -\frac{d^2}{a}\sum_{M=0}\frac{q G D}{L^2 M'}\right].           \tag{5}
$$

### Moving both sums to $q=0$

The two sums in (5) agree by the residue theorem applied to
$$
             q G D\left(\frac1{L^2 B}-\frac1{L^2 M}\right)dt
                   =\frac{q G D}{4 B M}\,dt .
$$
The numerator has degree at most ten against twelve below. Equivalently use homogeneous binary forms, where $dt$ accounts for the degree difference two. The $M$ sum equals minus the residue sum at $L=0$ of $q G D\,dt/(L^2 M)$. Use
$$
                \frac{q}{L^2 M}=\frac1{L^2 q^2}+\frac{a}{q^2 M}.
$$
Only the first term contributes there. Applying the residue theorem once more gives exactly $\mathcal R$ in (3). This uses no simplicity assumption on the roots of $L$. Finally $4-d^2/a=-1/a$ and $\lambda/(ad)=2\xi/[a(4a+1)]$. This proves the assertion on $\Theta(\gamma)$ and the holomorphic extension in (3).

The same sum has a direct interpretation on the auxiliary sextic. Over a fixed $a$, pull back the class $[R G]$ to the conic family $R^2=q$ above (2) and integrate along its fibers. In the same Čech argument use the normal lifts $\partial_R/(-6R^5)$ and $h_a/(-L^2)$, since differentiation of (2) keeps $q$ fixed. Specifically the second lift is used near $R=0$. The determinant is again $D$ and $R/R^5=1/q^2$. The trace along the double cover of the line supplies a factor two. Thus the two-form is proportional to $\mathcal R\,db_1\wedge db_2$. In particular this realizes the conjugate of the auxiliary rank-95 variation in the cohomology of a family of surfaces by [irreducibility](cyclic-prym-line.md#the-auxiliary-variation-on-the-same-line) and the nonvanishing below. On a smooth projective model of the surface the correspondence is obtained by resolving its graph, and its top form restricts to the same trace.

## Two finite seeds

Start at $k=0$ and write $h_i=c_i(1+j_i t)$ in the five-variable order. The following are data in the specified prime fields. The quadratic is $q=\tau t$ with $\tau^3=20$.

| Prime | $\tau$ | $(j_i)$ | $(c_i)$ | Jacobian minor | Residues at $0,\infty$ | Sum |
|---:|---:|---|---|---:|---|---:|
| 59 | 53 | $(1,2,4,14,34)$ | $(3,12,28,8,3)$ | 6 | $25,57$ | 23 |
| 71 | 30 | $(1,2,4,7,31)$ | $(20,3,10,9,4)$ | 45 | $31,32$ | 63 |

Here is the meaning of the last columns, since $L=0$ at $k=0$. First $\sum h_i^6=q^3$, both endpoint values of the homogeneous $L_*(h)$ are nonzero and the first seven columns of the coefficient matrix with columns $6h_i^5$ followed by $6t h_i^5$ are invertible. Keep $q$, the last slope and the two free slopes at their seed values and lift the other seven by this nonsingular system. For example use integer lifts of the fixed coefficients over the localization at the stated prime. The étale chart at the seed has nonempty characteristic-zero locus where the same nonzero tests hold, by openness of an étale morphism. Equivalently Hensel lifting gives a nonsingular isolated solution of the fixed seven polynomial equations, hence algebraic, and one can take a complex embedding. The variables $a,b_1,b_2,k$ are then free in the implicit deformation. The choice of $\xi$ is étale away from its three branch points.

In the deformation the $a$ derivative of $h$ has order at least two in $k$. To compute its first possible coefficient $j^\sharp$, solve the seven linear equations
$$
                     \sum_i 6 h_i^5 j^\sharp_i=-L_*(h)^2
$$
with the last three slope variations zero. Solve the homogeneous right side with the last three slope variations $(1,0,0)$ and $(0,1,0)$ for $h_{b_1},h_{b_2}$ at the seed. Use $j^\sharp$ in place of $h_a$ to obtain $D_0$, the specialization of $D/k^2$. The two polynomials $D_0$ in table order are
$$
                9t^3+15t^2+29t+11,\qquad
                -14t^3+29t^2-19t-21 .
$$
Now compute the residues in (3) with $D_0,L_*$ in place of $D,L$. This gives the table and proves that $\mathcal R$ specializes regularly with nonzero value, since the two powers of $k$ cancel. It also proves the claimed dominance using $D\ne0$ away from the reference member.

For $k$ sufficiently small and nonzero and $a$ fixed away from $0,-1/4$, both $M=q^3-a k^2 L_*^2$ and $B=q^3-(a+1/4)k^2 L_*^2$ have simple zeros in the lifted family. In a local parameter at each zero of $q$, rescale by $k^{2/3}$ to get a cubic with three distinct nonzero roots in the limit. These six roots account for each homogeneous sextic. The two sextics have no common zero since $q,L_*$ do not. Thus the required smooth opens and a component with all the stated properties exist in characteristic zero.

### A seed directly on the protected member

Independently set $k=5/7$ exactly. Modulo 11 use
$$
   a=2,\quad \tau=4,\quad
   h^{(0)}=(1,1,2,9,3),\quad h^{(1)}=(1,2,7,10,1).
$$
The replay checks (2), the simple zeros of $M,B$, and both nonzero endpoint values of $L$. The same seven-column minor, now for the full equations, is 4. With the unscaled $a$ derivative the determinant is $D=-2t^3+t+4$, the two residues are $8,2$ and their sum is 10. Fix integer lifts of $\tau$ and the last three slopes, lifting the other seven entries by the nonsingular equations as above. Thus the incidence, the nonzero holomorphic trace (3) and the dominance arguments apply directly on a component for the fixed member. This seed proves nonvanishing of the trace only. The following Schur argument concerns the generic pencil. For the equivalent tests directly at the fixed member see the subsequent [arithmetic argument](cyclic-prym-fixed.md#labels-and-consequences).

## Why the field test is equivalent

In the following comparison all fourfolds in the correspondence are smooth projective models spread over a smooth coefficient open after a finite extension if required. A statement of field exactness for a compact class means it goes to zero under restriction to de Rham cohomology of the function field. This is equivalent to vanishing on some dense open, by the direct limit over affine opens.

The transpose of $A$ for the cup product is $e_*p^*$. Let $B_0$ be this transpose followed by projection to the $\mathcal X^-$ sector on $X$. The map $B_0 A$ on that sector is a nonzero scalar. Indeed it is flat and is scalar by [absolute irreducibility on the line](cyclic-prym-line.md) and Schur's lemma, including after the chosen finite base extension. To see it is nonzero, pair $B_0 A\gamma$ with the complex conjugate of $\gamma$ on a general complex fiber. The pairing is the middle pairing of $A\gamma$ with its conjugate. The projection on the first side is adjoint to the conjugate projection, and all the underlying graph correspondences are real on Betti cohomology. The class $A\gamma$ is nonzero by (3)–(5). It is primitive for a product polarization since $H^{3,0}(\mathcal F)$ is killed by the ample class of the threefold and $H^1(E)$ is killed by the ample class of the curve. The pairing is nonzero by Hodge–Riemann.

Both $A$ and $B_0$ preserve field exactness. Pullback restricts to pullback at the generic point. For pushforward along either generically finite map one can remove the image of all exceptional and ramified loci and use finite étale trace. The maps are proper and dominant of equal dimension, so the image of a proper closed omitted set in the source is again proper. The ordinary compact pushforward restricts to this trace on the remaining open. Finite group projections are sums of pullbacks. This proves preservation even with arbitrary poles and accounts for components added in resolving the graph. It follows that (1) is equivalent to field exactness of $\gamma$.

To pass between characters, first take the kernel of restriction to the function field inside either original rank-186 sector. It is stable under the coefficient derivative by restriction of the Gauss–Manin connection. Indeed for each vanishing class one can spread an open on which it vanishes and differentiate there. Thus a single nonzero such class gives the entire sector, by irreducibility. Use a common dense open of $X$ for a basis and spread again. On general complex fibers the restriction kernel in full Betti cohomology is defined over $\mathbb Q$. Hence if it contains a whole character sector it also contains its complex conjugate. Comparison and spreading give the same inclusion generically in algebraic de Rham cohomology. For this last step one can choose a relative normal crossings compactification of the open after shrinking the coefficient base, so restriction is a morphism of algebraic cohomology bundles. This argument uses rationality of the full Betti restriction kernel, without any conjugation of varying rational functions. A finite extension of the coefficient field descends for a class defined over the original field by the usual trace divided by degree.

Consequently (1) holds exactly when a nonzero generic relation holds in $\mathcal X$ on the original pencil. In the positive direction the [specialization and reconstruction argument](cyclic-two-parameter-simplicity.md#from-the-relation-to-the-protected-certificate) then applies to the unchanged protected member. See also the [generic residue and cone equivalence](cyclic-quartic-pairs.md#why-field-exactness-is-the-required-test).

## The rational equation

Put $s=X_E^3$ and $W_0=\mathcal R\,\xi/[a(4a+1)]$. Then (1) is equivalent to
$$
      \sum_{i=b_1,b_2,a}\partial_i H_i
        +3s\partial_s H+\left(2-\frac{3s}{2(1+s)}\right)H=W_0,
      \qquad H_i,H\in K(\mathcal F)(s),                              \tag{6}
$$
where $K$ is the chosen coefficient field. For this expression the three derivatives fix $s$. Indeed project a three-form primitive to the part odd under $Y_E\mapsto-Y_E$ and with eigenvalue $\omega^2$ under $X_E\mapsto\omega X_E$. In signed omitted-coordinate order for $(b_1,b_2,a,X_E)$ the first three coefficients are $X_E H_i/Y_E$ and the last is $X_E^2H/Y_E$. Differentiating and dividing by $X_E/Y_E$ gives exactly (6). No rational pole is forbidden. In particular the two factors of the variety are separated, although a primitive would need poles mixing them. On a product of dense opens the class in (1) remains nonzero by Künneth. The holomorphic top form survives restriction on the smooth threefold and the nonzero elliptic class survives restriction on the curve.

### A geometric way to look for a primitive

Here is a sufficient test that uses only a top-form pairing. Suppose a smooth projective threefold $J$ varying algebraically with the coefficient has maps $r\colon J\to\mathcal F$ generically finite and $l\colon J\to E$ nonconstant. A generically nonzero pairing
$$
                   \int_J \theta\wedge l^*\eta
                                      \wedge r^*\overline{\Omega_{\mathcal F}}
                   \ne0,\qquad \theta\in H^{2,0}(J)                  \tag{7}
$$
would suffice. It is enough that the map on cohomology detected by this pairing be nonzero at one point of a smooth spread of the maps and varieties. Indeed the Gysin image under $(r,l)$ pairs nontrivially with the conjugate of $A\gamma$. Applying $B_0$ therefore gives a nonzero class in $\mathcal X^-$. This is a morphism on the flat systems, hence nonzero generically. The Gysin source is supported on a proper image in $\mathcal F\times E$, so the resulting generic class is field exact. One needs a nonzero map, without a rationality condition on the individual test form. A family of the maps and the preceding irreducibility argument then suffice.

Conversely, if (1) holds, localize at a polar divisor on the smooth product and take a normal crossings resolution if needed. In detail, the class vanishes on a dense open. On a resolution of its complement, the kernel of restriction in compact degree four is the sum of Gysin images from degree two of the boundary components by the weight sequence. Push the sum back to the product by the birational morphism. On a general complex fiber take the $(3,1)$ part, hence the $(2,0)$ parts of those degree-two classes. The pairing of $A\gamma$ with its conjugate is nonzero, so at least one component gives (7). The projections of that component have the required dimensions since otherwise the top form or the elliptic differential pulls back to zero. These maps spread after finite extension and shrinking. Thus (7) also describes a necessary kind of support for a generic primitive.

### Two restrictions on a successful pairing

For (7), take a geometrically integral $J$ and resolve the map to the $a$-line. Pass to its Stein curve $C'$ and use a general smooth connected surface fiber $J_b$ over $b\in C'$. The curve $C'$ is finite over the $a$-line. Work in the generic family over $k$, allowing finite extensions. The following are necessary.

* The map $l$ must be nonconstant on $J_b$. In particular a map supplied just by the elliptic curve of $\xi$, even after a finite base change in $a$, cannot work.
* The test form $\theta$ must restrict nontrivially to $J_b$. In fact the restrictions of global holomorphic two-forms from $J$ have dimension at least 67 on $J_b$. Including the contribution from the conics, $h^{2,0}(J_b)\ge98$.

To prove these statements, spread the surface family over a smooth open in the parameters $(k,b)$, generically finite over $(k,a)$. Resolve and shrink so all the needed projective families are smooth. The conic correspondence followed by pullback to $J_b$ gives a flat map
$$
        P_b\colon\mathcal V^-\longrightarrow H^2(J_b)
$$
of bidegree $(-1,-1)$, where $\mathcal V^-$ is the conjugate auxiliary sector. Write $P_b$ also for the same real correspondence on $\mathcal V$. Locally in $b$, the form $r^*\Omega_{\mathcal F}$ is $db$ wedged with a relative two-form whose class on $J_b$ is a nonzero scalar multiple of $P_b([RG])$. This follows from (3) and the conic trace. The two maps on $\mathcal V^-,\mathcal V$ are injective by their nonvanishing and joint irreducibility.

There are no invariant vectors or invariant linear functionals on either system along a general $b$-curve with $k$ fixed. Indeed the fiber fundamental group has normal image in the joint fundamental group, using the locally trivial family of punctured curves after shrinking and finite base change in $k$. Thus joint irreducibility forces the invariant subspace to be zero or everything. The latter would make the Hodge filtration constant along that curve by the fixed-part theorem. This contradicts the [nonzero Higgs map in $a$](cyclic-prym-parabolic.md#restriction-at-l_30-and-the-upper-bound), which remains nonzero after the finite cover at a general unramified point. Use duality or the dual system for the assertion on linear functionals.

If $l$ is constant on the general connected fibers, $l^*\eta$ comes from the curve. The integral in (7) then uses the fiber pairing of $\theta|_{J_b}$ with the conjugate of the conic trace. This vanishes because a global class restricts to a flat section along the curve. Contracting that section with $P_b$ on $\mathcal V$ gives a forbidden invariant linear functional unless it is zero.

If $\theta$ restricts to zero in cohomology on a smooth general fiber, it does so on all fibers of the connected smooth open by flatness. Its restriction vanishes as a form as well, since it is holomorphic. Locally write $\theta=db\wedge\rho$ with $\rho$ a relative holomorphic one-form. Now the fiber integrals use the map
$$
   \mathcal V\longrightarrow H^3(J_b),\qquad
            v\longmapsto l_b^*\eta\smile P_b(v).
$$
This is flat on the joint base and kills the nonzero $(3,1)$ piece, since the putative image has type $(3,0)$ on a surface. By joint irreducibility it is zero. Thus (7) vanishes in this case too. Both fiber integrations can be made off the finitely many exceptional fibers, which have measure zero for the integral of smooth forms.

For the dimensions, let $B^\pm$ denote $e_*p^*(r,l)_*$ followed by projection to $\mathcal X^\pm$, using $\mathcal X^+=\mathcal X$. If (7) holds then both maps from $H^2(J)$ are onto, by conjugation and irreducibility. These systems remain irreducible on the joint base. For example the projection to the $k$-line after Stein factorization has connected general fibers over a finite cover, and the line result holds after every finite extension. The two simple systems are nonisomorphic, since any flat isomorphism would have a nonzero flat homogeneous component by the [fixed-part argument](cyclic-prym-boundary.md#the-surface-carrying-the-variation). Such a component would be an isomorphism, necessarily of bidegree zero by the identical Hodge ranges, whereas the top dimensions are 26 and 41. The combined map is therefore onto the direct sum.

The kernel of $H^2(J)\to H^2(J_b)$ is a flat Hodge subspace on the joint base. Its image under $B^-$ is zero. Otherwise that image would be all of $\mathcal X^-$, and by Hodge types there would be a holomorphic two-form in this kernel mapping to $\gamma$. Its pairing in (7) would be nonzero by adjunction and the primitive pairing of $\gamma$ with its conjugate, contradicting the fiber calculation. Conjugation gives the other vanishing. The restrictions from $H^2(J)$ thus have at least $26+41=67$ independent classes of type $(2,0)$.

Finally the two conic images are disjoint by the same nonisomorphism argument using top dimensions 8 and 23. Their sum has zero intersection with the restrictions from $J$, since those restrictions are invariant along the $b$-curve. This adds $8+23=31$ independent holomorphic two-forms and proves the bound. These restrictions were derived with OpenAI Codex assistance.

## Replay

Run from the repository root

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_fano.py
~~~

The program uses SymPy, NumPy and PyYAML. It checks the protected input, elliptic identity, both types of ramification residue, both pole exchanges and all three finite seeds including the implicit $a$ direction. The compact comparison and Hodge arguments are mathematical proofs for review. Neither the nonzero trace (3) nor the dominance of the incidence proves (7). There is no protected certificate or Lean solution here.

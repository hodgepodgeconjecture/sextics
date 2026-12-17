# The compact image of the two-variable system

**Theorem for review over $\mathbb C$ at $k=5/7$.** There is a test for a construction in which one need not match a prescribed numerator. In the [two-variable Jacobian system](cyclic-prym-wave-jacobian.md), the compact image with the specified symmetries consists of **exactly the 26 targets**. Take a closed pair coming from a compact class on any finite base change, multiply by one holomorphic one-form on the new base and project back as below. **Any nonzero answer at the generic point suffices.** There is no further test modulo connection boundaries. Existence of such a product is equivalent to solvability of that two-variable system, which is sufficient for the full [wave equation (8)](cyclic-prym-wave.md#the-moving-term).

The proof uses the total space of a family of sextic threefolds, including singular fibers. There are two different coordinate rescalings on one divisor. Together they leave precisely three possible simple poles in a suitable local frame. The [replay](cyclic_prym_wave_compact.py) checks the basis and the local ranks. We have no product with nonzero projection yet. Prepared with OpenAI Codex assistance.

## The compact product test

Use $z,a$ and the sheet $\theta$ from the [line construction](cyclic-prym-wave-lines.md#the-seven-equations). Put
$$
\begin{aligned}
 w&=z^2-4,\qquad D=w-4ak^2,\qquad \theta^6=a^4(1+4a)^5D^3,\\
 b&=wR+(w+2k)xt,\\
 q&=x^6+t^6+y^6-zR^3+kR^2xy+ktRy^3\\
 &\hspace{12mm}+\frac{k^2y^2}{D}\big((xt)^2+a(w(R+xt)^2+4kxt(R+xt))\big).
\end{aligned}
$$
Let $S$ be a smooth projective model of $\mathbb C(z,a,\theta)$. Use smooth projective models $Y$ of the fivefold over $S$ with ordinary sextic fiber
$$
              F=V^6-q(x,t,y,U^2)=0\quad\text{in }\mathbb P^4 .
$$
Also use models $Y'$ after generically finite dominant maps $S'\to S$ of smooth projective surfaces. Over the general point take sign invariants in $U,V$ and the eigenvalue $\omega=\zeta^2$ under $V\mapsto\zeta V$, with $\zeta$ primitive of order six. The $(2,1)$ space of the fiber in this character is
$$
          \mathcal H=J_5,\qquad
          J=\mathbb C(S')[x,t,y,R]/(q_x,q_t,q_y,q_R),
$$
using weights $1,1,1,2$ and the double-pole numerator $4UVP$ for $P\in J_5$.

For $r=1,2$ take compact classes of type $(2+r,1)$ on $Y'$. Use their **symbol** with $r$ base differentials and fiber type $(2,1)$, in the indicated sign and rotation part. This is an $\mathcal H$-valued $r$-form on the generic base. We detail the definition below. For $r=2$ take normalized trace to $S$ and project to

* eigenvalue $\zeta^{-1}$ under $\theta\mapsto\zeta\theta$,
* eigenvalue $-1$ under $\beta\colon (z,t,R)\mapsto(-z,-t,-R)$ fixing $a,\theta,x,y,V$. Use $U\mapsto iU$ upstairs.

The determinant from $t,R$ is $+1$ and $dz$ changes sign. The projected symbols thus have the form
$$
                 [P]\,dz\wedge da/\theta,\qquad
           P\text{ rational over }\mathbb C(z,a),\quad \beta P=P .
$$
Take $P_N$ given by the [26 velocities](cyclic-prym-wave-targets.md#the-26-right-sides) divided by $D$, using $t$ for the spatial variable called $u$ there and homogenizing to weight five with $y$. We claim the projected image is
$$
       \boxed{\quad\bigoplus_N \mathbb C\, [P_N]\, dz\wedge da/\theta .\quad} \tag{1}
$$

In particular try the following construction.

1. Choose $S'$, a holomorphic one-form $\lambda$ on $S'$ and a type $(3,1)$ class on $Y'$ with symbol $T$.
2. Compute the projected trace of $\lambda\wedge T$. Test just for nonzero in the fiber Jacobian ring.

Indeed $T$ is a closed pair for the Gauss–Manin connection. Its product is the symbol of the cup product with the pullback of $\lambda$. The trace and projectors are finite sums of conjugates after passing to a common extension. If nonzero, (1) therefore gives [equation (2) of the two-variable test](cyclic-prym-wave-jacobian.md#the-test) with no boundary. Equivalently in step 1 one may take a holomorphic two-form on a smooth projective model of the family of lines over $S'$, using the left inverse of the cylinder on its one-relative-differential component. One can enlarge $S'$ to define that family.

## Symbols and the correspondence

On the smooth family restrict the class in $H^1(\Omega^{2+r}_{Y'})$ to a general fiber $P_0$, retaining the ambient cotangent bundle in the restriction. Filter by the number of base differentials. The term with $r-1$ base factors has fiber sheaf $\Omega^3_{P_0}$. Its $H^0$ vanishes in the sign invariants, and its $H^1$ vanishes by weak Lefschetz and duality. Thus after taking signs there is a unique lift in degree one to the subsheaf with at least $r$ base factors. Map to the quotient with exactly $r$ factors. This defines the symbol, before the rotation projection, and also proves the assertion about wedging by a base form.

We use the following compatibility. Relative algebraic correspondences over a dense base open act on these leading components by their fiberwise cohomological maps, for the incidence and transpose used here. To see this, resolve the correspondences and shrink so all varieties in the diagrams are smooth and proper over the open. Pullback preserves the filtration and on a graded term pulls back the relative form. For proper pushforward use the trace on differentials with the relative dimension shift. On a term with base factors it passes the base differentials through by the projection formula and gives the fiber trace on the graded term. This last identity can also be checked by relative Serre duality, pairing with complementary relative forms. The trace of the product commutes with restriction to the general fiber. In this computation one may work over a smooth affine base open, so degree-one cohomology of a sheaf there on the total space is computed by sections of its first direct image. Shrinking removes any term generically zero. In particular, in the preceding lift the component with fewer base factors is zero over such an open. On the curve side a holomorphic $(1+r)$-form already has at least $r$ base factors. Closing the correspondences on compact models gives compact classes with the same calculation on the open. This applies as well to base change and normalized trace, which over the étale open use the separate sheets.

Use the [injective cylinder](cyclic-prym-wave-jacobian.md#why-the-cylinder-is-injective) $\Gamma$ on both sign-invariant characters together. Its map takes the symbol to the relative class of a holomorphic $(1+r)$-form on the line family. For $r=1$ this relative class is a closed pair by exterior differentiation. Since $\Gamma$ is flat and injective, the same holds for the input symbol and after rotation projection. A left inverse is
$$
                         (\Gamma^\dagger\Gamma)^{-1}\Gamma^\dagger .
$$
Use the polarizations of the curve and primitive middle cohomology of the threefold with twist. The adjoint is given by the transpose with the corresponding normalization and sign projector. The inverse exists by positivity and is a polynomial in the endomorphism with constant rational coefficients by flatness and Cayley–Hamilton. Thus the left inverse also uses algebraic correspondences on the open, which can be closed on the models. The two types of input in step 1 give the same possibilities after finite extension.

In particular the compact holomorphic forms [on the lines](cyclic-prym-wave-lines.md#the-product-and-the-converse) give all 26 symbols on the right in (1), by this left inverse and normalized trace. They are independent by the same cylinder computation. Conversely if the two-variable equation is solvable, the [bottom weight argument and normalized trace](cyclic-prym-wave-jacobian.md#passing-between-the-tests) give an equality of forms on the lines with holomorphic one-forms from a finite base change and holomorphic two-forms. Apply the left inverse and the projected trace. The right side in (1) is fixed by these operations on that equality. At least one product must survive. This proves the asserted equivalence once the upper bound in (1) is established.

## A local extension argument

Here is the regularity used for the upper bound. Work near the generic point of a base divisor, using a smooth affine surface neighborhood after any indicated change of parameters, and a sextic model $\mathcal Y$ in the product with $\mathbb P^4$. Its general fiber is smooth. Suppose the singular locus of the **total space** has codimension at least three in $\mathcal Y$. A compact $(4,1)$ class then gives a regular polynomial representative of its symbol, in a regular frame of the base canonical bundle, for the equation of this model.

Indeed choose a resolution unchanged on the smooth locus there. A compact class can be transported from another model by the graph, agreeing on the common smooth family. On the smooth locus $\Omega^4_{\mathcal Y}=T_{\mathcal Y}\otimes K_{\mathcal Y}$, and adjunction gives $K_{\mathcal Y}=\mathcal O(1)\otimes K_{\rm base}$ with base pullback understood. The tangent normal sequence tensored by this bundle computes the class by the connecting map from sections of $\mathcal O(7)\otimes K_{\rm base}$. To see surjectivity, the ambient tangent bundle restricted and twisted has vanishing $H^1$ on the whole local model by the projective Euler sequence and vanishing of intermediate cohomology of line bundles on a hypersurface over the affine base. Removing the singular set preserves this vanishing and the sections of the normal term. Indeed the hypersurface is Cohen–Macaulay and the indicated ambient bundles are locally free, so local cohomology with that support vanishes through degree two. The sections lift to polynomial sections on the ambient product by the equation sequence.

Project to signs and rotation. With the determinant in adjunction included, the representatives are $4UVP$ of degree seven with $P$ of weight five in $x,t,y,R=U^2$. On smooth fibers this connecting map is the double-pole description of the symbol, up to a common nonzero scalar. For example choose the normal lifts in the fiber coordinates on the gradient opens. Their differences give the usual double-pole cocycle with both base differentials factored out. This proves the regularity assertion.

We can replace $R$ by $L=R+hxt$ with $h=1+2k/w$ and use the ordinary cover $U^2=L$. More generally, under a change of spatial coordinates the symbol includes its spatial volume Jacobian. For clarity, pass through the weighted equation $B^3=q$ with $B=V^2$. Each ordinary model has the same weighted quotient by the two signs over the generic base. Take the correspondence given by pullback and normalized trace through it. On the open with $x,t,y$ not all zero the weighted space is smooth and the projective volume pulls back with factor $4UV$ in the respective coordinates. Pullback of the double-pole representative there gives the stated Jacobian rule, with base differentials already factored out. Only finitely many points of the smooth ordinary fiber are omitted, so restriction in degree three is injective by localization. Equivalently one may compute the sign invariants using rational cohomology of the finite quotient. This justifies transporting compact classes between these models before applying the local argument. The shifted ordinary fiber is smooth generically since the section $L=0$ is smooth generically, as checked next.

### Away from $D=0$ and $z=\infty$

For $w\ne0$ use $A=ak^2w/D$ and
$$
 \begin{aligned}
 F_0(x,t,y,L)&=x^6+t^6+y^6-z(L-hxt)^3
          +k(L-hxt)^2xy+kt(L-hxt)y^3+(k^2/w)x^2t^2y^2,\\
 q&=F_0+Ay^2L^2 .
 \end{aligned}                                                       \tag{2}
$$
At unramified base points take $L=U^2$. For a singularity of the total space, $V=0$ and the $A$ derivative forces $yL=0$. At $L=0$ one needs a singular point of the plane curve $F_0(x,t,y,0)=0$. This plane equation is always nonzero and is smooth for generic $z$, by $z=1$ modulo 5 where it becomes $x^6+t^6+y^6+x^3t^3$. Thus the bad points here have total dimension at most two including the parameter $A$. For $y=0$ and $U\ne0$, the $U$ derivative forces $z=0$ or $L=hxt$. The other spatial derivatives then force $x=t=0$, leaving only $z=0$. This proves the codimension required above. The coordinate $A$ also works near $a=\infty$ at general $z$.

At $a=0,-1/4$ the original ordinary fiber is smooth for general $z$, by $z=1$ modulo 5. At $w=0$ it is smooth for general $a$, by $a=1$ modulo 5. In the latter check the ternary part is $x^6+t^6+y^6+x^2t^2y^2$, smooth since $1\ne-27$ modulo 5, with a nonzero separate $U^6$ coefficient. The base two-form $dz\wedge da/\theta$ is a unit in local parameters at all these generic divisors, including $a=\infty$. At the first two ramification divisors the ramification indices are 3 and 6, exactly canceling the respective orders 2 and 5 of $\theta$ on the cover. Thus $[P]$ has a regular representative locally, with the gradient relations understood. Here and below regularity of quotient coordinates can be checked after finite extension by valuations.

### At $z=\infty$

Put $z=s^{-6}$, $U=sU'$, so $R=s^2 R'$. The limiting polynomial is
$$
               x^6+t^6+y^6-R'^3+ak^2x^2t^2y^2,
$$
with smooth ordinary fiber for general $a$. Use the monomial frame omitting $x^5,t^5,y^5$ and $R^2$ times the three linear monomials. It is a frame also in the rescaled ring at the limit, by the pure fifth powers and the $R'$ derivative. The base differential has order $-1$ in $s$, the volume change order 2, and a monomial with $R$ exponent $j$ acquires order $2j$. Each coefficient pole in $z$ would therefore give order at most $1+2j-6<0$ in this frame. No such pole occurs.

### The two rescalings at $D=0$

Take $\delta^2=D$ at the general point, so $dz\wedge da/\theta$ is a unit. In (2) the coefficient $A$ is $(w^2/4)/\delta^2-w/4$. Write $c=w^2/4$. Use the frame of weight-five monomials in $x,t,y,L$ omitting
$$
                 x^5,\ t^5,\ yL^2,\ y^2Lx,\ y^2Lt,\ y^3L .           \tag{3}
$$
Indeed $q_x,q_t$ at fixed $L$ have the pure fifth powers. For the other four relations multiply by $D$ and take the limit, giving nonzero multiples of the other four monomials in (3).

In separate models put $L=\delta L'$ and $y=\delta y'$. In each use the ordinary square cover for the weight-two spatial coordinate. The two limiting polynomials are
$$
          F_0(x,t,y,0)+cy^2L'^2,\qquad
          F_0(x,t,0,L)+cy'^2L^2 .                                    \tag{4}
$$
Each limiting ordinary sextic has at most isolated singularities for general $z$. For the first, the derivative in the square-root coordinate forces $L'=0$ or $y=0$. Use the smooth plane curve above and the squarefree binary form $x^6+t^6+zh^3 x^3t^3$ at $y=0$. For the second, the $y'$ derivative forces $L=0$ or $y'=0$. At $L=0$ use the same binary form. At $y'=0$ and $L\ne0$ the weight-two derivative forces $L=hxt$, then $x=t=0$, impossible there. This suffices for the total-space argument after shrinking near the generic divisor. Both limiting gradient spaces in weight five still have dimension six by inspection of (4).

Thus in each rescaled ring $\delta$ times the substituted $P$ has regular class, since the respective spatial Jacobians are $\delta$. Suppose the coefficient pole in (3)'s frame has order $m>0$ in $D$, with leading polynomial $P_0$. Then $P_0|_{L=0}$ and $P_0|_{y=0}$ have zero classes in the respective limiting rings. In each case only the $x,t$ derivatives can contribute to a relation independent of the new primed variable. Indeed the primed terms in the other four gradient multiples are independent by their monomials. The pure fifth powers omitted in (3) now force both restrictions to vanish as polynomials. Consequently
$$
                    P_0=yL H_2(x,t)
$$
with $H_2$ binary quadratic. In the first rescaling $yL'H_2$ is independent modulo the gradient, by the same monomial comparison. It occurs at order $2-2m$ after including the Jacobian, earlier than any higher $D$ coefficient. This forces $m=1$. In particular there are just three possible polar directions. The two restrictions have ranks $19,10$ and joint rank 25 in the replay.

## Counting global sections including the corners

On $B_0=\mathbb P^1_z\times\mathbb P^1_a$ let $\Delta$ be the closure of $D=0$, a smooth graph of bidegree $(2,1)$. Write $S_i$ for the vector space of spatial polynomials of weight $i$. Inside $S_5\otimes\mathcal O(\Delta)$ use the bundle $\mathcal E$ of sections whose polar coefficient belongs to $ybS_2$ along $\Delta$. Here $b$ is homogenized in $z$ to degree two. It is never the zero polynomial on a fiber. The polar subspace has constant rank seven, so this is locally free and
$$
   0\longrightarrow S_5\otimes\mathcal O\longrightarrow\mathcal E
        \longrightarrow S_2\otimes\mathcal O_\Delta(0,1)\longrightarrow0 .       \tag{5}
$$
The last twist subtracts the degree $(2,0)$ of $b$ from $(2,1)$.

The gradients define a subbundle
$$
      \mathcal G=\mathcal O^3\oplus\mathcal O(-1,0)^3
                   \longrightarrow\mathcal E,
         \qquad q_x,q_t,q_y,\quad q_R x,q_R t,q_R y .
$$
Indeed the numerator of the fraction in $q$ restricts to $y^2 b^2/4$ along the finite graph, and the polar condition extends along the whole graph. Only the $R$ derivative requires the extra degree in $z$. To check independence the first three have their pure fifth powers, which are unaffected by the polar subspace. Away from the graph the last three are multiples of a nonzero polynomial, using $q_R/z$ at infinity. On the finite graph with $w\ne0$ they have independent polar parts proportional to $w y^2 b$ times the three variables. At $w=0$ the regular terms $-3zR^2$ times the variables remain independent modulo $ybS_2$, since $b=2kxt$ there. All other terms in these derivatives, including the polar expression $2ak^2y^2b/D$, have no $R^2$ component there. At the corner $z=a=\infty$, $q_R/z$ times the variables reduces to $-3R^2$ times them in the bundle fiber. The remaining terms before division by $z$ are sections of $\mathcal E$. These three classes stay independent modulo $y(R+xt)S_2$ by divisibility. Thus $\mathcal E/\mathcal G$ is locally free even at the corners.

The local checks place the symbol in $\mathcal E/\mathcal G$ at every generic divisor. In particular at $\Delta$ the three extra directions in (3)'s frame are allowed because $b=wL$. At infinity we used the frame obtained with $q_R/z$. By local freeness the symbol is a global section, since regularity can be tested in codimension one. Every such section lifts to $\mathcal E$ by $H^1(\mathcal G)=0$, and one can average the lift under $\beta$.

There are 18 invariant monomials in $S_5$. In (5) the line on $\Delta$ has degree two, with coefficients spanned on the affine graph by $1,z,z^2$. As $b$ is odd, the four even monomials in $S_2$ take the odd coefficient $z$ and the three odd ones take $1,z^2$. This contributes ten. Of the global gradient sections just $q_x,q_y$ are invariant. The upper bound is therefore
$$
                         18+10-2=26 .
$$
Directly, the 16 labels with $i=r,l=1$ give the pure monomials other than $x^5,y^5$. After extracting $yb$, the remaining polar terms are the three odd quadratics with coefficient $w/(2k)$ for $l=4$, the same three with coefficient 1 for $i-r=3$, and the four even ones with coefficient $-z/2$ for $i-r=-3$. This also checks the basis in (1).

## Verification and open step

~~~sh
d=research/cyclic-triple-residual
for t in wave_targets wave_lines wave_jacobian wave_compact; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with python-flint, NumPy, SymPy and PyYAML. The replay works over the rationals for the basis and checks (4) at $z=8,3$ modulo 1009. The dimension argument uses the characteristic-zero identities above. The compact correspondence, symbol and extension arguments require mathematical review. The construction still needs a nonzero projected product. There is also a purely algebraic option for meromorphic closed inputs without compact lifts. Check directly that their projected product has no poles as a section of $\mathcal E/\mathcal G$. The global count and basis then give the same sufficient nonvanishing test.

# One missing direction among surface periods

**Result for review over $\mathbb C$.** On the [protected fourfold](../../data/cyclic-triple-residual/instance.rec) we give a criterion equivalent to the [surface correspondence condition](cyclic-prym-surface-trace.md#the-test). Choose two moving polynomials cutting a smooth surface in the fourfold. Differentiate **one holomorphic form in one of the two directions**. The test is a pair of determinants in (2). There is no unknown divisor class, monodromy calculation, lattice condition or algebraicity requirement on solutions of period equations in this test. Both polynomial cuts must have algebraic coefficients over the two parameters. We have no degree bound.

The point of having exactly one missing direction is that the fixed part theorem will supply a rational class of type $(1,1)$. In the converse direction we force this exact rank by putting the monodromy of an auxiliary Lefschetz pencil into one short stretch of the given motion.

As a positive application of the underlying trace formula, we construct full traces detecting **the original $u^3x^3$** on three comparison families retaining four of the six mixed terms. We give support of a whole rank-416 system for all smooth sextics with the indicated opposite weights. The symmetry fails on the protected member. There the [plane example with a matrix lift through order six](cyclic-prym-contact-matrix.md#a-lift-over-the-protected-plane-family) has **no** full trace on any of its three probes in any degree. We need to change the surfaces. The protected certificate and the [full wave equation](cyclic-prym-wave.md#the-moving-term) remain open. The surface condition is sufficient for the certificate. We do not assume it necessary for arbitrary divisor support.

This develops the [polar period test](cyclic-prym-polar-period.md), [matrix criterion](cyclic-prym-contact-matrix.md) and the approach of [a moving relation and differentiation](https://github.com/hodge-computer/sextics/blob/01e2d01b0cf5a2fba39c1446c5fc478a3decb18f/data/off-paired/solution.md) by `fqlx`. This note and the [replay](cyclic_prym_surface_period.py) were prepared with OpenAI Codex assistance.

## Two determinants

Use the smooth sextic $X=(F=0)$ with coordinates $(u,v,T,x,y,w)$ and put $K=\overline{\mathbb C(s,t)}$. Take homogeneous polynomials $P,R$ of positive degrees $d,e$ over $K$. Both may involve $T$. Require a smooth complete intersection
$$
              S=(F=P=R=0)\subset\mathbb P^5_K.
$$
Put $J=P_sR_t-P_tR_s$, taking derivatives of coefficients. Let $H$ be primitive degree-two de Rham cohomology of $S$ for the hyperplane polarization. Its dimension is
$$
               h=6de(15+d^2+de+e^2)-3
$$
by the second Chern class and weak Lefschetz. Use adjunction $\omega_S=\mathcal O_S(d+e)$ and a holomorphic two-form $\theta$, for instance the one given by $v^{d+e}$. Write $\nabla$ for the Gauss–Manin derivative along $\partial_s$ holding $t$ fixed.

Fix the input $A=u^3x^3$ or any one nonzero combination of the [67 labels](cyclic-prym-single.md). Form the class
$$
         \lambda_A=\operatorname{pr}_{\rm prim}\,\partial(AJ,0,0)
                       \in H^1(S,\Omega_S^1)_{\rm prim}.               \tag{1}
$$
Here $\partial$ is the normal connecting map twisted by $\omega_S$, using $T_S\otimes\omega_S=\Omega_S^1$. The order of the three normal slots is $F,P,R$. Use **any** lift $\Lambda_A\in F^1H$ of this class modulo $F^2H$. For two linear cuts the graded class is the ordinary double-pole surface residue with numerator $AJ$ on the linear space, up to choice of adjunction frame and a common nonzero constant.

Use any basis of $H$ for the determinants. Seek
$$
 \begin{aligned}
   W&=(\theta,\nabla\theta,\ldots,\nabla^{h-2}\theta),\\
   \boxed{\qquad
      \det(W,\nabla^{h-1}\theta)=0,\qquad \det(W,\Lambda_A)\ne0 .
          \qquad}                                                     \tag{2}
 \end{aligned}
$$
These are identities and nonvanishing **over the field**, with order zero included. Existence is equivalent to the surface condition. In the necessary direction one may prescribe $\theta=v^{d+e}$ and take $d$, then $e$, sufficiently large. A different sufficient version permits any number of holomorphic starting columns and either the derivative in $s$ alone or both derivatives. Require their stabilized differential span to have dimension $h-1$ and to miss $\Lambda_A$, using at least the derivative in $s$ for stabilization.

### The trace controlling the last column

Work first with any smooth complex sextic $X$ and any sextic numerator $A$. Spread the data on an open of a smooth projective parameter surface $B$ étale over an open of the $(s,t)$ chart. Let $f$ be the projection from the incidence of $S$ to the base and $g$ the map to $X$. For a divisor on the generic $S$ with first Chern class $b$, the family of curves acts on the double-pole input $\gamma_A$ by
$$
               \langle b,\lambda_A\rangle_S\,ds\wedge dt               \tag{3}
$$
up to common nonzero normalizations. Here the pairing includes the entire divisor with multiplicities. One can take the closure of its cycle in $B\times X$ to obtain the holomorphic output.

To see this, represent $\gamma_A$ by contracting the tangent differences of local normal lifts of $A$ with the fourfold volume $\Omega_X$, as in the [normal lift argument](cyclic-prym-contact.md#proof-of-2). Along the incidence choose lifts with derivatives of $P,R$ in the projective variables both zero, possible by the complete intersection hypothesis. These lifts may be used in the pullback cocycle since changing lifts adds a tangent coboundary. Their differences are tangent to the surface fibers. By adjunction,
$$
                g^*\Omega_X= \pm J\,ds\wedge dt\wedge\Omega_S
$$
locally in the adjunction frame. Indeed on $X$ one uses the two spatial differentials of the cuts, meaning in **all six** homogeneous variables, and on the incidence these become the negatives of their coefficient differentials. The factors of the normal line bundles cancel in this formula. After contraction by the tangent differences the result is the image of the connecting class of $(AJ,0,0)$ multiplied by $ds\wedge dt$. This is an identity in absolute forms with the two base differentials already present. No splitting of the absolute cotangent sequence is required. Cup with the spread divisor class now uses only its relative class, and relative trace gives (3). The hyperplane direction pairs to zero. For example a fixed general hyperplane cuts a family of complete intersections whose class on the base open times $X$ is a product of divisor classes from the factors, with zero output by primitivity. Equivalently the ambient hyperplane lifts under the normal deformation. This also justifies the primitive projection in (1).

For $P,R$ spatial and $A=T(2T^3+L)Q$, this computes the same [complete contact sum](cyclic-prym-contact-matrix.md#the-full-sum-is-a-first-order-restriction-of-a-line-bundle) as $\langle\xi,QJ\rangle_C/3$. In particular every spread divisor annihilates the holomorphic columns and every derivative of them, by type and flatness. A full span in the sector containing $\lambda_A$ forces the trace to vanish.

### Why one missing direction suffices

In (2), $W$ spans a hyperplane preserved by $\nabla$. Its orthogonal line $D$ for the primitive pairing is preserved as well. Work on a connected smooth base open where the two ranks, the étale coordinates and the bundles with their connections are defined and have the stated properties. Restrict to a general level of $t$ and a connected component of its smooth open. The line is a complex local subsystem there. It has finite monodromy since the identity component of algebraic monodromy on degree two is semisimple and so acts trivially on a stable line. We use Deligne, [*Théorie de Hodge II*](https://www.numdam.org/item/PMIHES_1971__40__5_0/), Corollary 4.2.9(a), for a smooth proper family. We can take the monodromy group on full cohomology in degree two here.

Pass to a connected finite étale cover of the level killing the action on $D$. Let $I$ be the **rational** fixed part of primitive cohomology on it. This is a constant Hodge structure, by the same reference, Theorem 4.1.1(ii) and Corollary 4.1.2, or global invariant cycles on a smooth projective compactification. Thus
$$
                 D\subset I_{\mathbb C},\qquad
                 I^{2,0}+I^{1,1}\subset D .
$$
Indeed both of the latter spaces consist of flat classes orthogonal to every holomorphic two-form, hence also to its successive derivatives along this level. For the version with both derivatives use instead the whole base and the same argument there. Since $\Lambda_A\in F^1$, the last determinant rules out $D=I^{2,0}$. It follows by conjugation and nonvanishing that $I$ has dimension one, of type $(1,1)$, and $D=I_{\mathbb C}$. This is why a single starting form and any lift in (1) suffice.

In particular the line on the two-parameter base is rational at **every point of a smaller open**, by applying this reasoning to the smooth level through the point. In a flat trivialization its image is continuous in the countable set of rational lines. Hence it is locally constant in both parameters. The primitive pairing on it is negative definite by Hodge index, so global monodromy is at most a sign. After at most a double cover of the open it is fixed.

Use global invariant cycles on a smooth projective compactification of the total incidence after this cover. A nonzero rational generator of the line lifts to a rational $(1,1)$ class there. Indeed restriction onto the invariant classes is a surjection of polarizable rational Hodge structures and hence splits. By the Lefschetz $(1,1)$ theorem this gives a rational divisor class. Its restriction has nonzero pairing in (3) by (2). This proves sufficiency and avoids any rationality assumption on a putative complex period. On the protected member the [single-support theorem](cyclic-prym-single.md) now applies.

### Obtaining exactly this rank from a contributing curve

Conversely suppose the surface condition holds. By the [single-source theorem](cyclic-prym-single.md) we may use the specified input $A$. We can start with a smooth connected curve $C$ over $K$ in $X$ with nonzero output. For example use the [moving and twisting argument](cyclic-prym-contact-matrix.md#why-spatial-surfaces-suffice-for-the-surface-condition) to get a divisor on a smooth surface, then add a high hyperplane multiple and use Bertini. Hyperplane multiples contribute zero and we can make a finite extension. The new cuts below will be unrestricted.

Take $P$ of high degree through $C$ with $Y=X\cap(P=0)$ smooth. This follows from Bertini off $C$ and generation of the twisted rank-three conormal bundle on $C$, where a general section is nowhere zero. Spread over an open in a smooth parameter surface with étale coordinates $s,t$ as before. On the blowup of $Y$ along $C$ use the complete very ample system of $eH_Y-E$ for $e$ large, where $H_Y$ is the pulled-back hyperplane class and $E$ is exceptional. Indeed the blowup embeds in $Y$ times a projective space via generators of a sufficiently high twist of the ideal, and we can use the product embedding. Its sections come from forms on projective space vanishing on $C$, by the ideal description of blowup and the complete intersection resolution for $Y$. We can arrange base change of sections after shrinking. A general member is isomorphic to the corresponding $S$ in $Y$. The surface downstairs is smooth also along $C$, now by rank two of the conormal there, and blowing up its Cartier curve has no effect.

Fix a good complex base point $(s_0,t_0)$. At this point take a general Lefschetz pencil in that system, written $R_0+zR_1$. On the general surface the invariant part is spanned by the hyperplane and $C$. Indeed $H^2(Y)$ is generated by the hyperplane by weak Lefschetz, and the blowup adds just the exceptional class. Restriction from the blowup is injective by weak Lefschetz. Blowing up the connected pencil axis adds only its class on the surface, already supplied by the pencil bundle. The complement of these two classes in $H^2(S)$ is absolutely irreducible under the pencil monodromy, by the [Lefschetz pencil argument](cyclic-prym-polar-period.md#one-auxiliary-form-for-every-input) using Deligne, [*La conjecture de Weil I*](https://www.numdam.org/item/PMIHES_1974__43__273_0/), 5.1–5.5. It is nonzero since it contains the holomorphic two-forms.

Extend $R_0,R_1$ locally as algebraic sections through the moving $C$. Use the **single** second cut
$$
                  R=R_0+\frac{s-s_0}{\varepsilon}R_1
$$
for a small nonzero complex constant $\varepsilon$. Here is the monodromy check. Take finitely many loops based at $z=0$ in the affine pencil generating its monodromy, avoiding also the finitely many additional bad sections for the description downstairs. For $t=t_0$ use $s=s_0+\varepsilon z$ on these compact loops in the local base chart. The family on them, written using $R_0+zR_1$ at the moving base points, extends smoothly to $\varepsilon=0$. This holds uniformly by compactness and openness, with unchanged fiber at the common base point. The monodromy operators are unchanged by homotopy. These same loops in the level of $t$ suffice for the irreducibility of the complement there, and persist for nearby levels. Removing further proper algebraic subsets on general levels still surjects on the earlier fundamental groups.

The primitive class of $C$ is flat and annihilates every derivative of $\theta$. Take $\theta=v^{d+e}$, nonzero for general choices. The differential span in the field along $s$ gives a nonzero subsystem on an open of general levels. By the preceding irreducibility it fills the complement of this line in $H$. Successive columns are independent up to that dimension since a dependence already stabilizes the span by differentiation. Finally the same family of curves $C$ gives nonzero (3), independently of the new containing surfaces. This is exactly the second determinant of (2).

## A full trace on three families with four mixed terms

Give variables $a,b$ opposite weights $1,-1$ for $\mu_6$ with the other four variables $z$ fixed. For **any smooth invariant sextic** in these coordinates, the entire primitive weight-three system of dimensions $(48,320,48)$ has divisor support. More precisely families of curves obtained on linear surface sections over two parameters detect every nonzero input of type $(3,1)$ in this system. We use (1) and (3) directly here. Multiple missing directions cause no problem when they come with a rational projector of pure type $(1,1)$.

Here are the applications with $k=5/7$. In each row delete just the two indicated monomials with their coefficients from
$$
  F=\sum X_i^6 + k\big(
       T^3u^3+T^3uwy+T^3vxy+u^3vxy+u^2w^2xy+uvy^3w\big)
$$
where the sum ranges over all six coordinates. The pair $a,b$ gives the symmetry and $A=u^3x^3$ has weight three in every row. Smoothness follows by reduction at five.

| $a,b$ | First deletion | Second deletion |
|---|---|---|
| $u,w$ | $T^3u^3$ | $u^3vxy$ |
| $x,y$ | $T^3uwy$ | $uvy^3w$ |
| $v,x$ | $u^2w^2xy$ | $uvy^3w$ |

### The moving relation

Write the invariant sextic as $c_1a^6+c_2b^6+G(ab,z)$. Its restriction to the $a,b$ line is a smooth binary sextic since all the $z$ partials vanish there. Cut the $z$ space by two independent linear forms, so the surviving $z$ space has coordinates $r,q$. For general choices $S$ is smooth by Bertini and the binary smoothness at the base locus.

The primitive weight-three part on $S$ has rank 16 and **only type $(1,1)$**. Indeed holomorphic two-forms have quadratic numerators and invariant volume character, hence miss weight three. Conjugation excludes it at the other end. The rank follows by counting the degree-eight Jacobian box at Fermat, with constancy by equivariance and smooth deformation. This subsystem is rational since the character takes values in $\{1,-1\}$. Its monodromy on any such smooth family is finite since it preserves a negative definite integral lattice. After finite base change every rational class is supplied by a rational linear combination of divisors, by taking a rational basis and applying invariant cycles and Lefschetz as in the proof of (2).

Take any nonzero sextic $A$ of weight three. There are no gradient relations in this degree and weight, before or after taking the cuts. Indeed multiplying partials by linear forms only gives weights between $-2$ and $2$. For a general plane of surviving $z$ coordinates the restricted polynomial is nonzero. Write $B$ for the Jacobian ring of the surface in its four variables. Some product of two linear forms in $r,q$ has nonzero product with $A$ in $B_8$. To see this, $B/(r,q)$ is the binary Jacobian ring of socle degree eight. Thus $B_{10}=(r,q)^2 B_8$. Apply the perfect pairing of $B_6$ with $B_{10}$, of socle degree sixteen. The required product can be prescribed as $J$ by varying the first and second cuts separately, each in one direction. This gives a nonzero (1) in the rank-16 space. The cuts extend linearly in the parameters and nonvanishing persists on an open. By nondegeneracy some rational divisor class now gives nonzero (3).

This gives **actual families** with nonzero trace after finite extension, without expanding any defining polynomial for their curves. The construction only uses the high rank of the algebraic sector in this example. It does not assert that the particular linear cuts have corank one in (2).

### Propagation and specialization

On the fourfold the dimensions follow by counting box exponents in degrees $6,12,18$ with first two exponents differing by three modulo six. The extreme degrees zero and 24 are absent. Use finitely many of the preceding families to separate the 48 top inputs. On the geometric general member these can be constructed together, by the same argument. For instance take the coefficients as extra parameters in the smooth incidence families. The finite monodromy argument and lifting of rational classes apply with all these parameters, and one may choose the cuts and separating minors on an open. The projected correspondences from smooth projective surface models then spread after a generically finite base change and shrinking. One can also first take the geometric generic coefficient point, descending the finitely many data over it to a finite extension.

By duality and conjugation the summed image from degree two contains the full top piece. It is a subvariation, so differentiation in the invariant sextic directions supplies multiplication in the Jacobian ring by those sextics, up to a fixed nonzero scalar. This gives the whole middle piece. In fact every degree-twelve monomial of weight three is divisible by a sextic of weight three. With the higher pair exponent on $a$, use $a^3$ times three $z$ factors when available. If fewer are available the $z$ degree is one by parity, and $a^4 b$ times that factor divides. The quotient always has weight zero. Conjugation gives the other end.

Apply the [specialization of a supported projector](cyclic-prym-spatial-family.md#propagation-and-specialization) in this family. Explicitly use the rational sign projector, take the surface maps on primitive degree two and compose the sum with its transpose. The polynomial giving the identity on the image can have zero constant term by nondegeneracy for the primitive polarizations. The resulting correspondence on the general fourfold is supported on a product of proper closed subsets since the source cycles have dimension three. It acts as the sign projector in degree four. Specialize by a trait in the smooth family with generic point in the open of construction. The sign projector is global and the closure of the supports stays of dimension at most three on the special fiber by flatness over the trait. This proves the asserted support on every smooth member. Adding the two missing terms in a row destroys the indicated action, so this specialization argument alone does not reach the protected input.

## What happens to the protected plane lift

Return to the original $F$. Put $P=x-sv$, $R=y-tv$ so $J=v^2$. Write $L=k(u^3+uwy+vxy)$ and take
$$
              A=T(2T^3+L)Q,\qquad Q=uw,\ vx,\ vy .
$$
In all three cases (1) is in the surface sector invariant under opposite cube roots on $u,w$ and transforming by $\omega^2$ under $T\mapsto\omega T$, where $\omega$ is a primitive cube root. Its Hodge dimensions are $(1,11,2)$. At $(s,t)=(0,0)$ the surface equation is
$$
                   F_*=u^6+v^6+T^6+w^6+k u^3T^3.
$$
The Jacobian box works here and is a basis by reduction at five and the regular sequence of partials. In variables $(u,v,T,w)$ take $0\le m_i\le4$, $m_u-m_w=0$ modulo three and $m_T=1$ modulo three. The one holomorphic input is $Tv$.

In flat coordinates the Taylor coefficients of this input through total orders zero to six have successive ranks
$$
                          1,2,4,6,8,11,14 .
$$
Thus no divisor class over any finite extension can give a nonzero pairing in (3) on these inputs. Indeed such a class is orthogonal to all the derivatives, which already span the indicated sector generically. Even over the diagonal path $s=t$ the orders $0,\ldots,12,14$ give rank 14 at zero. The path calculation concerns the period span, with the trace still taken over two parameters. This closes the lift question **for the indicated surfaces and probes**, in all matrix degrees. It does not impose this conclusion on deformations of the cuts.

For verification put $\Delta=F|_{x=sv,y=tv}-F_*$. Use lexicographic box order and the normalized residue of $m$ at pole order $j+1$ multiplied by $j!$. Expand $Tv/(F_*+\Delta)$ by the geometric series. In the normalized symbols use coefficients of $(-1)^j Tv\,\Delta^j/j!$. This computes the flat Taylor series by differentiating residues. Reduce any exponent $m_i\ge5$ by the partial at $i$. The lower-pole term subtracts six from it with coefficient $(m_i-5)/6$, omitting zero terms. For $i=u,T$ there is also a same-pole term transferring three to the other of these two coordinates with coefficient $-k/2$. If the transfer permits the reverse reduction, solve the two equations using $1-k^2/4\ne0$. These rules are the Griffiths pole reduction since the pure derivatives have coefficient six and the extra derivatives have coefficient $3k$.

The replay works over $\mathbb Q$ with two reduction orders. For increasing total order and then increasing $s$ order, the first independent rows occur at
$$
 (0,0),(0,1),(0,2),(1,1),(0,3),(1,2),(0,4),(2,2),
 (0,5),(1,4),(2,3),(0,6),(1,5),(3,3).
$$
The two rational determinants, for this list and the diagonal path respectively, reduce to $9$ and $787$ modulo 1009. The denominators are units there.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_surface_period.py
~~~

Use Python 3.10 or later with SymPy and PyYAML. The checks cover the protected equation, exact Taylor ranks, determinant residues, the three weight assignments, both box counts and the middle products. The Hodge arguments, monodromy construction and specialization are mathematical proofs for review. No Lean verification is claimed.

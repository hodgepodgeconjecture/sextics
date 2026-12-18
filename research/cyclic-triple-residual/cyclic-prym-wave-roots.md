# The rank-nine system in the 240 sections

**Geometric argument for review.** Take the [moving level correspondence](cyclic-prym-wave-level.md) (1)–(3). The 240 sections over the level carry the eight-dimensional root representation of $E_8$. Project to this representation and one primitive character of the sixth root of the level. The result on proper first cohomology is exactly the nine-dimensional wave system. Over the elliptic point at infinity, instead of the level, only **ten** choices are required before taking the sixth root. We give the equations of that cover below. This gives a way to work with the full moving system. Exactness in (4) and the compact construction (6) of the accompanying note remain open. [Replay](cyclic_prym_wave_level.py). Prepared with OpenAI Codex assistance.

## The 240 sections

Work first over the complex numbers at a general point of the protected base. Take the surface
$$
               S_E\colon A^2=q(R,u)-E
$$
homogenized to degree six with coordinates $u,y,R,A$ of weights $1,1,2,3$. Here $A$ is a surface coordinate. The anticanonical member at $y=0$ is a fixed smooth elliptic curve. In fact on $u=1$ its equation is $A^2=1-zR^3$ and there is one point at $u=0$. The surface avoids the singular points of the ambient space. By adjunction and the [degree-one del Pezzo calculation](cyclic-prym-exceptional-lines.md#a-del-pezzo-surface-on-each-line), at a smooth level it has exactly 240 exceptional curves. They are exactly the polynomial sections $(g,A)$ of (1) before taking the sixth root. The restriction of $[u:y]$ to each is an isomorphism, so in (1) the coefficient $s$ is allowed to vanish in the full set of sections.

Let $K_S$ be the canonical class. Use the positive pairing given by minus intersection on $K_S^\perp$. The plane blowup description identifies this integral lattice with $E_8$. For example the seven consecutive differences of the eight exceptional basis classes and the line class minus the first three exceptional basis classes have the $E_8$ Cartan matrix and determinant one. The bijection from curves to roots is
$$
                         C\longmapsto [C]+K_S.
$$
For the inverse use Riemann–Roch as in the curve count. The section scheme is étale over the smooth levels, since the exceptional curves have normal bundle $\mathcal O(-1)$ with zero $H^0,H^1$. Equivalently their infinitesimal polynomial motions in a fixed surface vanish, giving an invertible square system. There are 240 points at every smooth level.

### Finite monodromy generators

All finite critical points lie on $y=1$. They have $A=0$ and
$$
        R=r(u)=-\frac{6u^5+2cu}{b},\qquad
              f(u)=-3zr(u)^2+2mr(u)+bu=0 .
$$
The degree-ten $f$ is separable. The ten values $q(r(u),u)$ are distinct and nonzero. The [replay](cyclic_prym_wave_level.py) checks both facts over the two protected residue points of the [level note](cyclic-prym-wave-level.md#verification) by the characteristic polynomial of multiplication by $q$ modulo $f$. Its constant terms are $298,811$ respectively. These open conditions lift. Each critical point is Morse by the elimination with $b\ne0$ and the simple zero of $f$.

We spell out why the roots of the ten local reflections generate the lattice integrally. On the affine chart the map to the finite level line is the polynomial $q(R,u)-A^2$ on $\mathbb C^3$. Compactifying as above gives a proper family smooth along the smooth product boundary over the finite line. In particular over any compact region free of the critical values the pair is locally trivial by submersion with boundary, removing a tubular neighborhood of the elliptic curve if desired. There is no additional finite bifurcation at the boundary.

Join a regular value by disjoint paths to the critical values. The relative homology of the affine total space modulo a regular fiber is generated in degree three by the ten Lefschetz thimbles. Indeed retract the base to a large disc and then to the paths with small discs about their ends. Lift the retractions outside the critical neighborhoods using the compact pair. Each local complex Morse model attaches a three-ball along its vanishing two-sphere. The total affine space is contractible, so these spheres span the integral second homology of the affine fiber. Its image in the compact fiber is exactly $K_S^\perp$ by the pair sequence and Thom isomorphism for the elliptic boundary, the next map being intersection with $-K_S$. This proves the integral assertion.

By Picard–Lefschetz each finite local monodromy acts on the compact lattice as reflection in the corresponding root. They generate all root reflections. To see this, express a root as a sum of as few roots in their signed orbits as possible. A sum with at least two summands has a pair of negative inner product since its squared norm is two. Opposite roots cancel, and a pair of inner product $-1$ can be combined into one root in the same union of orbits by a reflection. Thus the minimal length is one. It follows that the group contains every root reflection and is transitive on the roots, using the connected simply laced $E_8$ diagram. This also shows that the section cover is connected. The extra cover $\tau^6=-4\theta^6 E$ stays connected by total ramification over any point of the section cover above $E=0$.

## Counting the root part

In the space of functions on the 240 roots take the image of the symmetric projector
$$
                        \Pi_{\alpha\lambda}=(\alpha,\lambda)/60.
$$
Indeed $\sum_\alpha\alpha\otimes\alpha$ commutes with the irreducible reflection action and has trace $480$, hence is $60$ times the identity. This projector acts by a rational correspondence over the level line, keeping $\tau$ fixed and taking closures from the smooth open. For a primitive sixth root $\zeta$ consider the pullback eigenvalue $\zeta^{-1}$ for $\tau\mapsto\zeta\tau$. On the punctured level line the projected sheaf of the finite map from $\mathcal B$ is the root representation twisted by a primitive sixth-root character at zero and infinity.

To compute at infinity take $E=t^{-6}$ and rescale $(u,R,A)$ to $(tu,t^2R,t^3A)$. The smooth limiting surface is
$$
                       A^2=-zR^3+u^6-y^6 .
$$
Its monodromy is induced, up to inversion, by $(u,R,A)\mapsto(\zeta u,\zeta^2R,\zeta^3 A)$ at fixed $y$. The elliptic boundary is fixed pointwise. For the first, second and third powers the affine fixed loci are respectively empty, two points with $u=R=0$, and three points with $u=A=0$. The topological Lefschetz numbers of these finite order actions are the Euler characteristics of the fixed loci. Removing $H^0,H^4$ and the canonical line gives traces $-3,-1,0$ on the root space. Thus each primitive eigenvalue has multiplicity $(8-3+1)/6=1$.

For clarity, proper cohomology here uses the sheaf extended by local invariants at every puncture. This follows directly from the finite map of compact curves, since the points over a puncture are the orbits of local monodromy. Higher direct images vanish. There are no projected $H^0,H^2$ by the nontrivial character and connectedness. On the punctured sphere the compactly supported Euler characteristic is the rank times that of the base. Adding the invariant stalks gives
$$
 \dim \Pi H^1(\mathcal B)_{\zeta^{-1}}
        =10\cdot1+8+7-2\cdot8=9 .
$$
Here the ten codimensions come from reflections, the codimension at zero is eight and at infinity it is seven.

## Why the transferred differential is in this part

For a section the point on the elliptic boundary is $(P,s)$ with $P=Zh$ in the affine model $s^2=1-P^3$, using the base point at infinity as origin. Evaluation at the boundary is additive on root classes. Indeed the restriction of $[C]+K_S$ to the boundary is the class of the meeting point minus the origin, as seen by using the anticanonical member $u=0$ for $-K_S$. Identify the degree-zero Picard group with the fixed elliptic curve.

Vary $E$ locally with the roots labeled. The restriction maps are homomorphisms into this same elliptic curve. Differentiating with its invariant differential gives values $dP/s$ linear in the root. Dividing by the common $\tau$ preserves the root projection. By (3) of the [level calculation](cyclic-prym-wave-level.md#transferring-the-generator), $T(du/W)$ therefore lies in $\Pi$ in the desired character. The projector is horizontal as the base parameters vary, being defined by the intersection numbers in the family. Propagation puts the entire rank-nine image there. By the dimension computation it is an isomorphism, with the conjugate statement in the other primitive character.

The velocity $Q/s$ in (5) of that calculation is additive as well. Blow up the base point of the anticanonical pencil and restrict sections to the first infinitesimal neighborhood of its fiber at infinity. In the coordinate $v=y/u$ the Weierstrass equation is constant modulo $v^2$ and the origin is the exceptional section. A root class pulled back to the blowup restricts on this neighborhood to the section minus the origin in the relative Picard group. Indeed the pullback of $-K_S$ is the sum of the origin and a fiber. The first jet of the point has coordinate $Zg(1/v)v^2=P+Qv+O(v^2)$, hence the invariant differential identifies its jet with $Q/s$. This explains the two different terms needed from the section.

## Ten choices over the elliptic point

Here are direct equations using $h,s$ with $s^2=1-zh^3$. Take the general point there. For variables $l,r$ set
$$
 \begin{aligned}
   a_2 &= -3zh^2l/(2s),\\
   d &= (mh^2-3zhl^2-3zh^2r-a_2^2)/(2s),\\
   e &= (2mhl+bh-z(l^3+6lhr)-2da_2)/(2s),\\
   V_2&=m(l^2+2hr)+bl+c-3z(l^2r+hr^2)-d^2-2ea_2,\\
   V_1&=r(2ml+b-3zlr)-2de .
 \end{aligned}
$$
These are the top five coefficients of the section identity after the leading one, with $a_1=d,\ a_0=e$ and $V_2=V_1=0$. The bottom equation gives
$$
                         E=n-zr^3+mr^2-e^2 .
$$
Write $V_2=Ar^2+Br+C$ and $V_1=Ur^2+Vr+W$ locally in this elimination. The cover before adjoining $\tau$ is given by
$$
       (AW-CU)^2-(AV-BU)(BW-CV)=0,\qquad
                       r=-\frac{AW-CU}{AV-BU}.
$$
The polynomial in $l$ has degree at most ten by the weights $1,2$ of $l,r$. It has degree ten generically, is squarefree, and is prime to $AV-BU$. In the quotient algebra $E$ and the critical level polynomial evaluated at $E$ are units. The [replay](cyclic_prym_wave_level.py) checks all these statements and the reconstruction of both equations at every one of the 16 section samples. For example the leading coefficients at the last sample of each prime are $143,275$ respectively. They prove the generic open conditions since the elliptic curve over the parameter field is geometrically integral and smooth with $s\ne0$ at the samples.

This counts the full generic fiber. Every solution with the specified general point must satisfy the elimination. Conversely each simple root gives a section over a smooth finite level, on the connected cover counted above. This also proves dominance of the elliptic map. The finitely many points excluded in passing to the smooth open cannot affect a general fiber. In particular (4) of the level note now uses a fixed elliptic differential after adjoining $Z$, and the algebraic factor $1/\tau$ on this explicit cover.

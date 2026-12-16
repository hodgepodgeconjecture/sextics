# A rank-one equation for the protected instance via a genus-four Prym

Here is a new reduction of the [unchanged problem](../../data/cyclic-triple-residual/instance.rec). Write $k=5/7$. In **four independent variables** $r,c,d,p$ put
$$
\begin{aligned}
 \ell&=k(r^3+rd+cd),&
 m&=r^6+k(r^3cd+r^2cd+rd^3),& n&=c^6+d^6,\\
 b&=m-\ell^2/4,&
 D&=p^2-4p^3-4n+18np-27n^2,&
 f&=(p-b)(m-p)^2D^5 .
\end{aligned}
$$
Then existence of a protected certificate is **equivalent** to finding four ordinary rational functions $H_i\in\mathbb C(r,c,d,p)$ satisfying
$$
 \boxed{\displaystyle
 \sum_{i=r,c,d,p}\left(\partial_i H_i-\frac{f_i}{6f} H_i\right)
 = r^3c^3(1-3p)\left(\frac{1}{p-b}+\frac{2}{p-m}\right).}                 \tag{1}
$$
Here $f_i=\partial_i f$. There is no restriction to poles on $f=0$. This is one scalar equation with a rank-one connection, in contrast with the [quartic pair equation](cyclic-quartic-pairs.md) of rank three. I do not have a rational primitive. The reduction is a mathematical argument for review. Three replays are at the end.

## Finding the curve

Use $(u,v,T,x,y,w)$ in record order. On $v=1$ take
$$
 u=rw^2,\qquad x=cw^3,\qquad y=dw^3,\qquad s=w^6 .
$$
This divides by the order-six symmetry of weights $(2,0,0,3,3,1)$ and keeps the deck transformation $T\mapsto\omega T$ for a primitive cube root $\omega$. The generic fiber over $(r,c,d)$ has smooth projective model
$$
 C:\quad F=T^6+L T^3+M=0,\qquad
 L=\ell s,\qquad M=1+s+ms^2+ns^3.                                      \tag{2}
$$
The Jacobian of $(\ell,m,n)$ with respect to $(r,c,d)$ is $360/49$ at $(1,1,1)$. Thus we can work with independent parameters and pull back the results. Use the open set on which $\ell n(27n-1)D(b,n)D(m,n)\ne0$. Put $z=T^3$ and $\Delta=M-L^2/4=1+s+bs^2+ns^3$. The quadratic in $z$ is an elliptic curve over the $s$-line. It has a single point at infinity, with $z$ of pole order three. Adjoining $T$ branches at precisely the three simple zeros of $z$, giving genus four. The Prym here means the nontrivial deck part of $H^1(C)$. It has holomorphic eigenspaces
$$
 \eta_-=\frac{T\,ds}{F_T}\quad(\omega^{-1}),\qquad
 \eta_g=\frac{g(s)\,ds}{F_T}\quad(\omega),\qquad g\in\langle1,s\rangle .
$$
Indeed the differentials are regular at finite ramification using $ds/F_T=-dT/F_s$, and at the three points at infinity $s,T$ have pole orders two and one. The elliptic differential accounts for the fourth dimension.

Up to an overall sign the density $u^3x^3\,du\,dT\,dx\,dy\,dw/F^2$ becomes
$$
 \frac{r^3c^3}{6}\,dr\,dc\,dd\ \frac{s^3\,dT\,ds}{F^2}.
$$
The relative residue of the last fraction represents $-\nabla_n\eta_1$ where the subscript $1$ denotes $g=1$, and $m,\ell$ are fixed. This follows by differentiating the simple-pole residue, or by differentiating the implicit roots with $s$ fixed. Throughout, products of coordinate differentials denote exterior products. Wedging a relative differential with the base volume removes any dependence on horizontal lifts.

### Exhaustion at small genus

The [enumeration](cyclic_toric_curves.py) concerns torus homomorphisms from the order-six quotient torus to a three-dimensional torus with connected kernel of dimension two, up to the choice of coordinates on the base and kernel. Write $p_i$ for the restrictions of $6e_i$ in the $v=1$ chart, with $p_v=0$. If $g_i$ are the six weights, the images
$$
 p_w,\quad (p_i-g_i p_w)/6,\quad i=u,T,x,y
$$
of a basis of the quotient character lattice must be integral and generate $\mathbb Z^2$. Conversely this gives the kernel. The polygon is the hull of the six marked points. Every face polynomial comes from the restriction of the sextic to the coordinates on that face, up to a monomial factor. All those sections are smooth on their tori by the Fermat reduction at five. Smoothness on a general translate of the kernel follows by generic smoothness applied to each such face hypersurface mapping to the base (a nondominant one can be avoided). Thus the toric curve is nondegenerate. By toric adjunction the genus is the number of interior lattice points. Equivalently resolve the normal fan, use the log volume divided by the polynomial, and take residues of the interior monomials. The divisor on the normal fan surface is ample and connected, and the general curve avoids the torus fixed points.

Every lattice width is at least three. Indeed for a primitive linear functional the marked values modulo six are the six weights times the value on $p_w$. A nonzero multiplier gives spread at least three, and a zero multiplier gives spread at least six. For genus at most $G$ any lattice segment in the polygon has lattice length at most $B=\lfloor 3(G+1)/2\rfloor$. On a line cutting the interior its intermediate lattice points are interior. On a supporting line the next parallel lattice row has a section of length at least $2/3$ of that segment's length by convexity, and its open interval has at most $G$ lattice points.

Take the first pair of marked vectors of maximum absolute determinant $N>0$ in lexicographic index order. It is divisible by six and at most $2G-2+3B$ by Pick on the triangle with zero. By a unique choice of lattice frame put the pair at $(a,0),(b_0,h)$ with $ah=N$, $a,h>0$, $0\le b_0<h$. The other vectors are in the parallelogram with coefficients in $[-1,1]$ by maximality. The replay checks all choices with $G=6$, including the congruences and the gcd of the minor determinants.

| Genus | Twice area | Boundary points | Marked projections |
|---:|---:|---:|---:|
| 4 | 12 | 6 | 4 |
| 4 | 18 | 12 | 10 |
| 5 | 18 | 10 | 2 |

Only two keep the deck transformation over the base. Its weight on the five basis images above must be $(0,0,1,0,0)$ modulo three. Both have interior weight counts $(1,2,1)$. One is (2), and the other has $p_u=p_v=0,\ p_T=(6,0),\ p_x=p_y=p_w=(0,3)$. The rest of this note uses only (2).

## The sixth-root curve and the elliptic correspondence

Over the parameter field take the smooth projective model
$$
 Y:\quad y^6=(p-b)(m-p)^2D^5,\qquad
 D=\operatorname{disc}_s(1+s+ps^2+ns^3).
$$
Here $y$ is a new variable. The discriminant in $p$ of $D$ is $-16n(27n-1)^3$. Use the generator $y\mapsto\zeta^{-1}y$, where $\zeta$ is a primitive sixth root with $\zeta^2=\omega$. The holomorphic spaces of primitive characters have bases
$$
 \xi_-=\frac{\ell\, y\,dp}{2(p-b)(m-p)D}\quad(\zeta^{-1}),\qquad
 \xi_h=\frac{h(p)\,dp}{y}\quad(\zeta),\qquad h\in\langle1,p\rangle .
$$
For example the finite exponents of $f$ are $1,2,5,5,5$ and the order at infinity is $-18$. Checking orders of the two displayed types gives exactly the indicated polynomial degrees, including the two points over $m$. The full curve has genus seven. Each primitive eigenspace in $H^1$ has dimension three.

We construct an algebraic correspondence $\Phi$ from $Y$ to $C$ taking $\xi_-$ to a nonzero **constant** multiple of $\eta_-$. This step is important. An abstract comparison of period dimensions would not give rational pullback and trace at the generic point.

Use a new variable $X$ and the surface
$$
 W:\quad Q^3=P(s)=X(X^2-1)\big(M-(1-X^2)L^2/4\big).
$$
Two elliptic curves used below are constant, isomorphic over $\mathbb C$. All the formulas can be used on dense opens.

* On $C\times E_A$ with $E_A:V^3=U^2-1$, put $a=-1-2z/L$. Then $a^2=1-4M/L^2$. Adjoin either root of
$$
 X^2-(2zU/L)X+a=0,\qquad Q=XT^2 V .
$$
These give points of $W$, by $(X^2+a)^2-(1+a)^2X^2=(X^2-1)(X^2-a^2)$. Holding $s$ fixed, the two inverse factors $1/(X^2-a)$ sum to $-1/a$. Hence
$$
 \operatorname{Tr}_{X}\frac{dX\wedge ds}{Q^2}
 =\frac{-2}{LT a}\frac{dU}{V^2}\wedge ds
 =6\frac{dU}{V^2}\wedge\eta_- .                                       \tag{3}
$$

* On $W$ put $t=X^2/(1-X^2)$ and $p=m-\ell^2/(4(1+t))$. Adjoin $h_0$ with $h_0^6=\operatorname{disc}_s P=(X(X^2-1))^4D$. Then
$$
 Y_0=X(1+t)^2h_0,\quad Y_0^6=t^5(1+t)^3D,\quad
 y=\frac{\ell(p-b)D}{2(m-p)Y_0},\qquad
 \xi_-=\frac{dt}{Y_0}=\frac{2\,dX}{h_0}.
$$
Write $P=A_3s^3+A_2s^2+A_1s+A_0$ and use the cubic covariants
$$
\begin{aligned}
 H&=(A_2^2-3A_3A_1)s^2+(A_2A_1-9A_3A_0)s+A_1^2-3A_2A_0,\\
 J&=2P'H-3PH',\qquad J^2=4H^3-27h_0^6P^2 .
\end{aligned}
$$
Primes denote $s$ derivatives. Put $V'=H/(h_0^2Q^2)$ and $U'=J/(2h_0^3Q^3)$ on $E_B:(U')^2=(V')^3-27/4$. At fixed $X$ one has $dV'/U'=-2h_0\,ds/(3Q^2)$. Consequently
$$
 \xi_-\wedge\frac{dV'}{U'}=-\frac43\,\frac{dX\wedge ds}{Q^2}.             \tag{4}
$$

Use the whole incidence including both $X$ and all six $h_0$ values. Equations (3) and (4) give a nonzero map by pullback and trace on holomorphic two-forms from $Y\times E_B$ to $C\times E_A$. The two maps are generically finite on the indicated open, as also follows from the nonzero two-forms there. Closing and resolving the incidence gives the same action on holomorphic forms. Identify the constant elliptic curves by a fixed isomorphism. Project their $H^1$ to the holomorphic line by a linear combination of graphs of the order-three automorphism (with the $H^0,H^2$ summands killed). Take the partial trace on this elliptic factor. This is an algebraic correspondence with complex coefficients on $Y\times C$. Explicitly, intersect with the pulled-back graph of the elliptic projector, then push down along the two elliptic factors. By Künneth and the diagonal pairing this contracts the two elliptic slots, giving the ordinary trace on the chosen line up to an overall sign. Project the two curve slots to $\zeta^{-1}$ on the input and $\omega^{-1}$ on the output. All operations are algebraic over the parameter field and
$$
                         \Phi\xi_-=\kappa\eta_-,\qquad
                         \kappa\in\mathbb C^\times .
$$
The fixed isomorphism, choice of differentials and projector normalization only enter through $\kappa$.

## Recovering the other character

Let $\Psi=\Phi^t$ be the transpose for the cup pairings. It maps the $\omega$ space to the $\zeta$ space. We determine it on holomorphic forms by differentiation. Up to a common residue convention the two Kodaira–Spencer pairings with the negative lines, evaluated on a parameter velocity (dot), are
$$
\begin{aligned}
 B_C(g)&=\frac1{3\ell}\left(
 \dot b\sum_{\Delta(\sigma)=0}\frac{\sigma g(\sigma)}{\Delta'(\sigma)^2}
 -\dot m\sum_{M(\sigma)=0}\frac{\sigma g(\sigma)}{M'(\sigma)^2}\right),\\
 B_Y(h)&=-\frac{3\ell}{m-b}\left(
 \dot b\frac{h(b)}{D(b,n)}-\dot m\frac{h(m)}{D(m,n)}\right)
 \qquad (\dot n=0).
\end{aligned}                                                        \tag{5}
$$
In both lines take $n$ fixed and vary $m,b$ independently.

Here are details of (5). For a map to a fixed line use the difference between a lift fixing the line coordinate and a regular lift near each ramification point. Contract the product of the two differentials with that difference and sum residues. This is the Čech representative of the infinitesimal variation paired by Serre duality. At a branch value moving with speed $\dot u$ and ramification index $e$, a product $R(x)dx^2$ with at most a simple pole on the line contributes $-e\dot u\operatorname{Res}_u R(x)dx$. Indeed one can take $x=u+v^e$ and the lift fixing $v$.

On $C$ the product has line coefficient on the chosen sheet
$$
 g(s)T/F_T^2 = g(s)/(9z(2z+L)^2).
$$
At a root of $M$ the ramified sheet has coefficient asymptotic to $-g/(9LM)$, with index three. At a root of $\Delta$ the leading coefficient is $g/(18L\Delta)$ at each of three points of index two. Terms of order strictly higher in the local uniformizer do not contribute. The branch at infinity does not move. Use $\dot\sigma=-\dot M/M'$ or $-\dot\Delta/\Delta'$. On $Y$ the product has coefficient $\ell h/(2(p-b)(m-p)D)$ with total ramification count six over each of $b,m$ (sum of the indices). This gives the second line.

For $g=g_0+g_1s$ the two cubic moments are
$$
 \sum_{1+\sigma+p\sigma^2+n\sigma^3=0}
 \frac{\sigma g(\sigma)}{(1+2p\sigma+3n\sigma^2)^2}
 =\frac{h_g(p)}{D(p,n)},\qquad
 h_g=(9n-p)g_0+2(1-3p)g_1 .
$$
Multiply by the discriminant and use Vieta on the three roots. The two evaluations of $h_g$ have determinant $2(m-b)(1-27n)$. Thus both pairings are nonsingular in the two indicated velocities and $B_Y(h_g)=-36B_C(g)$. Since algebraic correspondences commute with Gauss–Manin differentiation and transpose for the pairing, this proves
$$
                           \Psi\eta_g=\text{const}\cdot\xi_{h_g}        \tag{6}
$$
with a single nonzero constant, independent even of $n$. The two velocities determine the answer at every general value of all three parameters.

For precision about inversion, $\eta_-$ and its two derivatives already span the entire $\omega^{-1}$ space by (5), and similarly for $\xi_-$. Thus $\Phi$ is an isomorphism on these spaces. Its transpose is an isomorphism on the opposite spaces. The inverse is also induced by a linear combination of algebraic correspondences. For instance conjugate the **coefficients** of $\Phi$ in the algebraic cycle description. On Betti realizations this gives an isomorphism on the opposite spaces by complex conjugation, since each individual cycle map is rational. Compose it with $\Psi$ and invert the resulting endomorphism by Cayley–Hamilton. The characteristic coefficients are constant by flatness. This supplies an inverse to $\Psi$ on the desired part. The argument can be made on a connected smooth open after spreading the cycles and then read in algebraic de Rham cohomology at the generic point.

## Passing through the generic point

For either curve, a class of $H^1_{\rm dR}$ can be represented by a differential of the second kind modulo exact differentials. Wedging with the base volume kills relative exact terms modulo absolute exact forms. A divisor correspondence on the generic curves acts by finite pullback and trace on each component dominating both. Other components have zero $H^1$ action and may be discarded. The operation on second-kind differentials is the usual one on proper curve cohomology. At the level of function fields, pullback and trace also preserve **absolute** exactness, including primitives with poles. Indeed under a finite separable extension the derivations extend uniquely and commute with trace. This shows that $\Psi$ and its algebraic inverse give equivalence of the two field exactness tests, even though the primitive need not come from the cohomology of a proper model.

Apply (6) to $g=1$ and differentiate in $n$ with $m,\ell$ held fixed **before** substituting $r,c,d$. On $Y$ keep $p$ fixed. The resulting coefficient of $dp/y$, up to a nonzero scalar, is
$$
                 9-\frac{5(9n-p)D_n}{6D}.
$$
Use $(9n-p)D_n=2(1-3p)D_p+18D$. Subtract the exact derivative of $2(1-3p)/y$ in $p$. The coefficient becomes
$$
                  \frac{1-3p}{3}\left(\frac1{p-b}+\frac2{p-m}\right).
$$
Multiply by the remaining density factor $r^3c^3$, absorb constants, and project a possible rational primitive on the sixth-root field to the $\zeta$ eigenspace. Its four coefficients belong to $\mathbb C(r,c,d,p)/y$ in the sense of rational multiples of $1/y$. This proves (1). Finite pullback and normalized trace also give equivalence with the field test before the order-six quotient. The residue and homogeneous reconstruction linking that test to the protected certificate are spelled out in the [quartic reduction](cyclic-quartic-pairs.md#why-field-exactness-is-the-required-test) and [reconstruction proof](cyclic-two-parameter-simplicity.md#from-the-relation-to-the-protected-certificate).

## Checks and a next test

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_toric_curves.py
python3 -B research/cyclic-triple-residual/cyclic_prym.py
python3 -B research/cyclic-triple-residual/cyclic_prym_counts.py
~~~

The first script uses integer arithmetic. The [second](cyclic_prym.py) uses SymPy and PyYAML to check the record substitution and density, both elliptic constructions, the twists, the two cubic moments, both columns of (5), and the final integration by parts. The use of algebraic correspondences and the proofs are for review. No Lean solution is claimed.

As an independent check, the [finite-field replay](cyclic_prym_counts.py) compares character sums at all 38,303 admissible triples $(\ell,m,n)$ up to $\ell\mapsto-\ell$ over the five prime fields of orders $7,13,19,31,37$. For a character $\chi$ of order six (extended by zero), sum $\chi^2(z)$ on the elliptic quotient of (2) and $\chi^{-1}(f)$ on the $p$-line. Include infinity using $-1/n$ for the first leading unit and $(-4)^5$ for the second. The second sum equals the first times $\chi^{-1}(-27/4)$ in every test. The constant corresponds to the change between $U^2=V^3+1$ and $(U')^2=(V')^3-27/4$. Omitting this twist would give a false comparison over several of the finite fields. This is computational evidence only.

The new branch set consists of the two graphs $p=m,b$ and a cusp discriminant independent of $r$. In particular $27D=4(1-3p)^3-(2-9p+27n)^2$. Try to use this structure for (1), or for moving cycles on this sixth-root fourfold. The same transfer applies to coefficient families retaining (2) with independent parameter map, and scales naturally under affine changes of $s$ and scalar changes of $T$. Check the density after such changes.

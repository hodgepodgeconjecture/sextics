# All 67 contact classes with horizontal lifts to arbitrary finite order

**Construction for review on the [protected fourfold](../../data/cyclic-triple-residual/instance.rec) over $\mathbb C$.** For every $N\ge2$ we construct an algebraic threefold over the ratio $r=T/T'$ of two complementary roots. At four smooth projective surface fibers we obtain the following results.

* The 67 inputs give **67 independent** vectors of holomorphic two-forms by the contact calculation. This includes a derivative for the double pole at zero. The first fiber has rank 56 and the other three together recover the remaining eleven.
* Every entry of every vector extends as an **absolute closed two-form through order $N$** at its fiber. The Gauss–Manin derivatives of orders $1,\ldots,N$ of the resulting relative forms vanish there. The spatial velocity at each center is already nonzero at first order.
* For local test classes given by the conjugate vectors, the sum of the residue pairings is positive definite up to normalization. This uses the complete surfaces, all cubic sheets and all four contact values.
* A general choice of the last coefficients gives a smooth complete intersection before the pencil blowup. Its blowup has **no** holomorphic two-forms. The local tests cannot be supplied by a global class there.

Thus the last condition that the test classes come from **one global class** is essential. For such a class we prove the full trace identity (8). The positive matrix uses compatible jets at each center separately. It does **not** give a nonzero global physical trace. The section degree $(N+2)(5N+12)$ grows with $N$. This is neither a formal solution on one fixed threefold nor a solution of the [wave equation](cyclic-prym-wave.md#the-moving-term).

The construction uses the [polar period criterion](cyclic-prym-polar-period.md), [complementary pair](cyclic-prym-complementary-pair.md) and [three-fiber matching](cyclic-prym-three-fibers.md). This note and the [replay](cyclic_prym_horizontal_jets.py) were prepared with OpenAI Codex assistance.

## A section on the ordered incidence

Use $z=(u,v,x,y,w)$, $k=5/7$ and
$$
 \begin{aligned}
 M&=u^6+v^6+x^6+y^6+w^6+k(u^3vxy+u^2w^2xy+uvy^3w),\\
 L&=k(u^3+uwy+vxy),\quad F=T^6+LT^3+M,\quad X=(F=0).
 \end{aligned}
$$
In ordinary projective six-space take the complete intersection
$$
       \widehat X=(T^3+T'^3+L=0,\ T^3 T'^3=M).
$$
The spatial coordinates never vanish simultaneously. On the chart of the ratio with $T=r e,\ T'=e$, near the four centers $\rho\in\{0\}\cup\mu_3$, put
$$
 G_r=M-\frac{r^3}{(1+r^3)^2}L^2,\qquad
             G_r=0,\qquad e^3=-\frac{L}{1+r^3}.                       \tag{1}
$$
For $W_\rho=(G_\rho)_w$ there are just two choices $W_0=M_w$ and $W_1=(M-L^2/4)_w$. The derivative of $G_r$ in $r$ vanishes at each center and at zero so does its second derivative.

Take
$$
 m=N,\quad c=5m+12,\quad d=(N+2)c,\quad
 D_0=u^d+f(v,x,y),\qquad V_\rho=u^{d-c}L^4 W_\rho^m
$$
with $f$ a general degree-$d$ form. For $b\in\mathbb C$ general put
$$
 h_0(r)=(r+b r^2)(1-r^3)^3,\qquad
 h_1(r)=16r^4\left(\frac{r^3-1}3+\frac{(r^3-1)^2}{9}\right).
$$
Use the degree-twelve binary homogenizations $H_i(T,T')=T'^{12}h_i(T/T')$. On $\widehat X$ cut by the single equation
$$
 D=D_0+u^{d-c}(H_0 W_0^m+H_1 W_1^m)
                 +\big(T(T^3-T'^3)\big)^{N+1} B(z)=0,                 \tag{2}
$$
where $B$ is general of degree $d-4(N+1)$. Denote the resulting threefold by $\widehat Y$ and blow up its pencil base $T=T'=0$ to obtain $Y$. Write $g:Y\to X$ for projection. At $r=\rho+t$, eliminate $e$ from (2) modulo $t^{N+1}$, which is possible since the final term drops out. The resulting spatial equation is
$$
 D_r=D_0+u^{d-c}L^4
      \frac{h_0(r) W_0^m+h_1(r)W_1^m}{(1+r^3)^4}
       =D_0+(t+b_\rho t^2)V_\rho+O(t^3),                             \tag{3}
$$
where $b_0=b$ and $b_\rho=0$ at the other centers. These are ordinary Taylor coefficients. In (3) $D_0$ denotes the common constant term at all four centers.

### Smoothness and the global comparison

The two spatial sextics $G_\rho$ are smooth, by reduction at five for $M$ and by smoothness of $X$ at $2T^3=-L$ for $M-L^2/4$. The surface $M=L=0$ has only finitely many singular points by the [critical point calculation](cyclic-prym-tangency.md#1-all-levels-on-the-original-fourfold). This is the same surface on both sextics. Away from $T=T'=0$, the ordered incidence is smooth by the étale projection forgetting a nonzero partner. Its possible singularities over the base are precisely over the singular points just described.

On each spatial sextic the system spanned by $u^d$ and all $f(v,x,y)$ is base point free since the $w$ axis misses it. Bertini and avoidance of finitely many points show that $D_0$ cuts smooth surfaces, transverse to the branch $L=0$ and missing its singular points. Consequently at each center the fiber
$$
                S_\rho=(G_\rho=D_0=0,\ e^3=-L/(1+\rho^3))
$$
is a smooth connected complete intersection in $\mathbb P^5$. It maps finitely to the plane of $[v:x:y]$. Successively solve monic equations of degrees $d,6,3$ for $u,w,e$. At the base of the pencil on $\widehat Y$, the three functions $M,L,D_0$ are independent in the normal directions, so $T,T'$ are transverse parameters. The strict fiber there still contains just the indicated base curve since it is Cartier on the fiber. Off the base, smoothness of the four fibers implies smoothness of the total intersection there, and elsewhere varying $B$ is base point free. This proves smoothness for general choices by Bertini.

In particular $\widehat Y$ is a smooth complete intersection of degrees $3,6,d$. We have
$$
                      H^{2,0}(Y)=0                                    \tag{4}
$$
by weak Lefschetz and birational invariance. In fact every global trace below vanishes for this completion. The term with $B$ makes no change to the indicated jets. With any other completion agreeing to this order, global use of the contact formulas would require checking the other divisors as well.

## The four entries and their rank

Let $A$ be a linear combination of the [67 box labels](cyclic-prym-fixed.md#labels-and-consequences), written as
$$
        A=A_0+T A_1+T^3 A_3+T^4 A_4 .
$$
The four spatial spaces have dimensions $33,23,8,3$. On the plane chart $v=1$ write $\omega=dx\wedge dy$. Use
$$
 J_r=(D_r)_u(G_r)_w-(D_r)_w(G_r)_u,\qquad
 J_\rho=d u^{d-1}W_\rho,\qquad
 \mathcal D=\partial_u-\frac{M_u}{W_0}\partial_w .
$$
For spatial sextics put $V=V_0$ and define
$$
 \begin{aligned}
 \mathcal B(P)&=2b VP-\frac{V^2}{d u^{d-1}}\left(\mathcal D P+
    P\left(2\frac{\mathcal D V}V-\frac{d-1}u
          -\frac53\frac{\mathcal D L}L-\frac{\mathcal D W_0}{W_0}\right)\right).
 \end{aligned}                                                         \tag{5}
$$
Set
$$
 \begin{aligned}
       \theta_0(A)&=\frac{\mathcal B(A_0)+e A_1 V}
                                     {3e^5 J_0}\,\omega ,\\
       \theta_\rho(A)&=-\frac{A(\rho e,z)V_\rho}
                                     {9\rho^4 e^5 J_\rho}\,\omega
                         &&(\rho^3=1).
 \end{aligned}                                                         \tag{6}
$$
In the second line $A(\rho e,z)$ means substitution $T=\rho e$. Our common sign convention takes the spatial lift near $F_w\ne0$ as $du\wedge dx\wedge dy/F_w$.

**All four expressions are holomorphic on the complete surfaces.** Indeed each is a sum of forms
$$
             \frac{P_0}{e^j J_\rho}\,\omega,\qquad
   j=1,2,\quad \deg P_0=d+1+j,\quad
                 u^{d-2c} W_\rho^m\ \mid\ P_0 .                        \tag{7}
$$
Use $e^3=-L/(1+\rho^3)$, canceling at most one $L$ from the numerator. In (5) the second term before this cancellation has factors at least $u^{d-2c} W_0^{2m-2} L^7$, since $\mathcal D$ costs at most one $W_0$ in addition to the displayed denominators. We use $m\ge2$. For (7) apply ordinary adjunction on the three equations of $S_\rho$ with numerator $3e^{2-j}P_0$ of degree $d+3$. The denominator of the coordinate residue is $3e^2 J_\rho$. This also verifies the formula at infinity.

The first entry has rank 56. The two terms are in distinct characters of $e\mapsto\zeta e$ for $\zeta$ a primitive cube root. The map by multiplication by $V$ is injective on the indicated spaces of $A_0,A_1$. Indeed the surfaces are integral, $V$ is nonzero there, and a spatial relation of degree less than $d$ must be a multiple of $G_0=M$ by the complete intersection and the monic cubic for $e$. The sextics $A_0$ in the box contain no pure sixth powers. Now take the leading term in $b$ in (5) to get injectivity for general $b$. For a remaining input $T^3 A_3+T^4 A_4$, one other fiber already separates the two characters, with $A_3,A_4$ of degrees three and two. Here again $V_\rho$ is nonzero, since none of $u,L,W_\rho$ vanish identically. This proves the rank 67 of the combined map.

### The complete residue identity

Use the double-pole class $\gamma_A$ with the normalization of the [polar period test](cyclic-prym-polar-period.md#the-polar-two-form). For any $\alpha\in H^2(Y,\mathcal O_Y)$,
$$
        \boxed{\quad
        \langle g^*\gamma_A,\alpha\rangle
           =\sum_{\rho\in\{0\}\cup\mu_3}
                        \int_{S_\rho}\theta_\rho(A)\wedge\alpha|_{S_\rho}.
               \quad}                                                   \tag{8}
$$
The same calculation works for a smooth proper source with these neighborhoods if the given normal lift has no further principal parts. In (8) one can use the corresponding common nonzero normalization for residues and integration.

First check the support of the principal parts. The meromorphic lift is $A\partial_T/F_T$ with $F_T=3T^2(T^3-T'^3)$. Its comparison to a regular spatial lift uses $A/F_T$ times the pulled-back spatial three-form as in the [contact proof](cyclic-prym-contact.md#proof-of-2). On the exceptional divisor both roots vanish to first order generically, so the denominator has order five. Use local spatial coordinates $M,L,D_0,z_*$ near the smooth base curve. The first three functions pull back to orders at least $6,3,12$ there by (1)–(2). A spatial three-form uses either $dM$ or both $dL,dD_0$, so has order at least five. Thus there is no exceptional pole. The only remaining components are the simple fibers at $\rho^3=1$ and the fiber at zero with a double pole. This calculation in codimension one suffices for the meromorphic lifts modulo regular top forms on the smooth total space.

At a general point of each fiber, follow the branch at fixed $x,y$ with $v=1$. The local representative is
$$
     \frac{A(r e,z)}{3r^2(r^3-1)e^5}
                      \frac{\dot u}{F_w}\,dr\wedge\omega .
$$
Here dot is differentiation along the branch. At zero modulo $r^2$, or at a cube root modulo $r-\rho$, we have $\dot u/F_w=-\partial_r D_r/J_r$. This uses the stationarity of $G_r$, together with $F_w=(G_r)_w$ to the required orders. It gives the second line of (6) at the simple fibers. The calculation for zero is the coefficient of $r$ after multiplying by $r^2$ and dropping $dr$. At zero the branch derivative on spatial functions is $-V\mathcal D/(d u^{d-1})$. The explicit derivative of $J_r$ at fixed spatial point is $W_0\mathcal D V$. The logarithmic derivative of $e$ at zero along the branch is one third that of $L$. These identities give exactly (5) and the first line of (6). The constant term at zero after multiplication by $r^2$ is $A_0 V\omega/(3e^5 J_0)$, also of type (7).

To justify this derivative calculation in compact cohomology, use the closed lifts of (7) proved below. At zero take a lift of the constant term plus $r$ times a lift of $\theta_0$. This agrees modulo $r^2$ with the relative principal numerator since the lifts have constant coefficients through that order in the fixed plane coordinates. Equality as relative canonical sections on the double fiber can be checked on this dense chart by local freeness over the thickening. Its covariant derivative at zero is therefore $[\theta_0]$. The global test class restricts flatly. Taking the residue of the period consequently pairs with precisely (6), as in [the coefficient argument](cyclic-prym-polar-period.md#the-pencil-of-two-roots). More explicitly one may extend the principal numerator at each center separately by Kollár injectivity as there, then use base Serre duality and add the resulting pairings. This proves (8).

## Transport without poles on the truncated family

Fix $\rho$ and a numerator in (7). Work modulo $t^{N+1}$ for $r=\rho+t$. Use dots for derivatives at fixed plane coordinates and primes on $G_r,D_r$ for explicit $r$ derivatives. In the spatial function field, before imposing the surface equations, solve
$$
 \begin{aligned}
 u_* &=u\left(1+\frac{D_r-D_0}{u^d}\right)^{1/d},
      & G_\rho(u_*,v,x,y,w_*)&=G_r(u,v,x,y,w),\\
 z_*&=(u_*,v,x,y,w_*),&
 K&=\left(\frac{(1+\rho^3)L(z)}{(1+r^3)L(z_*)}\right)^{1/3}.
 \end{aligned}                                                         \tag{9}
$$
Use the roots reducing to one and $w_*$ reducing to $w$, with implicit derivative $W_\rho$. On the family this sends the spatial point to the central surface over the same plane point, with $K=e/e_*$ for the corresponding cubic coordinates. Use the numerator
$$
              P_r=J_r\, K^j\,
                \frac{P_0(z_*)}{d u_*^{d-1} W_\rho(z_*)}.               \tag{10}
$$
The expression $P_r\omega/(e^j J_r)$ is constant in plane coordinates on the étale branches. In particular it is closed there, also as an **absolute** two-form. We verify that it extends through ramification on the infinitesimal family.

First, all coefficients of $P_r$ through $N$ are homogeneous polynomials of degree $d+1+j$. The only possible spatial denominators in (9)–(10) divide products of powers of $u,L,W_\rho$. These three are pairwise coprime. In fact $L$ is primitive linear in $v$ up to the constant $k$, and $W_\rho$ reduces to $6w^5$ at $u=0$, with a nonzero value on the $w$ axis. The following divisibility arguments do not require $W_\rho$ to be squarefree. Localize away from the other two factors in each case. Scaling $t$ by a polynomial $h$ below means substituting $t=h s$ with a fresh series variable $s$. A divisibility of the whole scaled series by $h^a$ gives divisibility of its original coefficient of order $i$ by $h^{a-i}$ for $i\le a$.

* At $u$, scale $t$ by $u^c$. Then $u_*/u$ is a unit, $w_*$ regular and $K$ a unit. The scaled $J_r$ is divisible by $u^{d-1}$ with unit quotient, using (3) and taking spatial partials **before** substitution. Thus $P_r$ has factor $u^{d-2c}$ in the scaled series. This exponent is $Nc$.
* At $W=W_\rho$, scale $t$ by $W$. Then $D_r-D_0$ is divisible by $W^3$, by its first two coefficients and $m\ge2$. Hence so is $u_*-u$. Also $G_r-G_\rho$ is divisible by $W^2$. Put $w_*=w+W Z_*$ in (9) and divide the implicit equation by $W^2$. The resulting equation is regular with derivative one in $Z_*$ at $s=Z_*=0$. This proves regularity of $Z_*$ and that $W_\rho(z_*)/W$ is a unit. Spatial partials of $D_r-D_0$ have at least $W^2$ and those of $G_r-G_\rho$ at least $W^2$. Therefore $J_r/W$ is a unit and (10) has at least $W^m$ after scaling. Here $m=N$.
* At $L$, no scaling is needed. The change of $u$ in (9) is divisible by $L^4$ and that of $w$ by $L^2$ since $G_r-G_\rho$ has that factor. Hence $L(z_*)/L(z)$ is a unit.

These estimates give the claim. All degree assertions also follow directly by simultaneous rescaling in (9).

### The base differential

For the absolute form we also need regularity of the products with the velocities through order $N-1$. Indeed on $t^{N+1}=0$ one has $t^N dt=0$. In the plane chart the velocities are
$$
 \begin{aligned}
 \dot u&=\frac{-D'_r (G_r)_w+G'_r (D_r)_w}{J_r},&
 \dot w&=\frac{D'_r (G_r)_u-G'_r (D_r)_u}{J_r},\\
 \dot e&=\frac{e}{3}
     \left(\frac{L_u\dot u+L_w\dot w}{L}-\frac{3r^2}{1+r^3}\right).
 \end{aligned}
$$
After the $u^c$ scaling the first two velocities lose at most $c-1$ powers of $u$, since $D'_r$ has factor $u^{d-c}$, both spatial partials of $D_r$ have at least $u^{d-1}$, and $J_r/u^{d-1}$ is a unit. The retained exponent $d-3c+1$ is at least $(N-1)c$. After the $W$ scaling the velocities are regular, since $G'_r$ has factor $W$ and $D'_r$ at least $W^2$. At $L$ the first two velocities have factor $L^2$, so $\dot e/e$ is regular. After undoing the scalings this proves the needed polynomial bounds on $P_r\dot u,P_r\dot w,P_r\dot e/e$ through $N-1$.

For precision, let $\tau$ denote the local absolute canonical generator given by adjunction with relative coordinate expression $dt\wedge\omega/(3e^2J_r)$. On the étale locus contract it by the velocity lifting $\partial_t$ at fixed plane point, then multiply by $3e^{2-j}P_r$. This gives exactly the absolute form above. In a smooth coordinate chart of the total family over $t$, take the term without $dt$ through $N$ and those with $dt$ through $N-1$. The first is regular by ordinary relative adjunction using (10). For the others the product bounds apply, since derivatives of any local smooth coordinates are obtained by applying the velocity to regular functions. Equivalently choose local coordinates among the affine ambient coordinates and $t$. No derivative in the truncated ring with $\partial_t t=1$ is assumed. The coefficient rule is the reduction of the ordinary velocity calculation with the indicated two different truncations. The same argument uses any nonzero plane coordinate as affine unit by homogeneity. These local forms agree by equality on the dense étale locus and the local decomposition into free coefficients of the two lengths. Their differential vanishes there and hence everywhere for the same reason.

This proves the closed lift. In particular the covariant derivative vanishes through order $N-1$. One way to see this is to use the defining connecting map for Gauss–Manin, taking the absolute differential of a lift of the relative class and extracting the $dt$ term. The relative adjunction polynomials can be extended over a small base open using the actual three equations before eliminating $e$. The absolute lifts on the truncated family show that this connecting class is zero modulo $t^N$ by the relative de Rham sequence with one base differential. Smooth proper base change gives the asserted vanishing of the first $N$ derivatives at the center.

## What survives summation

On the direct sum of the four surface spaces the matrix
$$
  \left(\sum_\rho\int_{S_\rho}
             \theta_\rho(A)\wedge\overline{\theta_\rho(A')}\right)_{A,A'}
$$
is positive definite in the 67 labels, by (6) and positivity for holomorphic two-forms. This sums over all partners at $T=0$, and over all three ratios at $T^3=T'^3$. For instance at a regular point over the spatial surface the integrand on the diagonal adds the squared norms on all three $e$ sheets. In a mixed entry the distinct cubic characters are orthogonal. The conjugate testing vectors are the conjugates of the holomorphic jets just constructed. Positivity here uses all sheets **inside the local pairings**. Equation (4) shows why these pairings cannot be read as a nonzero instance of (8) on this completion.

A construction can now target the choice of the threefold away from the four fibers, or a different source for the global testing class. Increasing only a finite contact order without a bound in terms of the source cannot justify the passage. In particular (2) shows that finite horizontal agreement can be obtained on a threefold where **every** restriction of a global $(0,2)$ class is zero.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_horizontal_jets.py
~~~

Use Python 3.10 or later, SymPy, PyYAML and python-flint 0.9. The replay verifies the Hermite congruences over the rationals. It also uses $p=1009$, seed 155, $N=6$, $d=336$, $b=7$. On 36 spatial points at zero and 12 at each of the other three centers, compute the moving branches through order six, substitute back into the equations, and compare the actual residue with (5)–(6) for all 67 labels and all three cubic choices. At these points the only required value of $f$ is $-u^d$. They are compatible with one form $f$ by interpolation in the distinct affine $x$ coordinates of the 48 spatial points. The last term of (2) starts after the tested order. The evaluated ranks are 56 at zero and 67 together. This is a check of identities and ranks on the specified data. The characteristic-zero rank, compact lifting and vanishing arguments are mathematical proofs for review.

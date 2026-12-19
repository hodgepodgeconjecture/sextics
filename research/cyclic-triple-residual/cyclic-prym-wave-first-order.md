# A first-order test and twelve moving contributions

**For review at the protected coefficient.** In the [elliptic pair construction](cyclic-prym-wave-elliptic-pairs.md) we can do the following.

* Replace **all** the proper connection derivatives by two first-order operators, each on ten functions. Include the motion of arbitrarily many poles. This uses invertibility of a commutator on the ten holomorphic differentials. In particular one needs no ansatz or pole bound for the nonholomorphic part of an adjoint input.
* Construct logarithmic weights on six positions at a time. Twelve resulting classes are independent modulo **all** the proper connection derivatives. The construction descends through the eleven choices of the companion and through the order-six symmetry. Four classes survive in each nontrivial rotation character. The proof uses an iterated residue and lines on an explicit sextic surface.

The second result goes beyond nonvanishing of a differential representative in the [return trace](cyclic-prym-wave-elliptic-pairs.md#a-single-weighted-moment-after-the-return). It concerns the proper connection quotient **for this new family**. Changing the curve used in a connection test can change this intermediate quotient. The connection calculation with moving poles allowed addresses the same unrestricted exactness problem as [wave equation (8)](cyclic-prym-wave.md#the-moving-term).

**Limitation.** All twelve classes are detected at a boundary where the protected target has zero residue. No nontrivial combination of just these classes can equal it. They supply moving terms and a condition on the additional terms needed. The [protected certificate](../../data/cyclic-triple-residual/instance.rec) remains open. [Replay](cyclic_prym_wave_first_order.py). Prepared with OpenAI Codex assistance.

## One commutator

Use the fields, parameters and normalizations of [the elliptic pairs](cyclic-prym-wave-elliptic-pairs.md#the-moving-pair), over $\mathbb C$. In particular
$$
\begin{gathered}
 k=5/7,\qquad H=R^6/L^2+k(L+R)=V^6/U^2+k(U+V),\\
 K=\mathbb C(H,L,R,U,V),\qquad (b_1,b_2,b_3)=(H,L,U),\qquad
 \Omega=dH\wedge dL\wedge dU,\\
 n=-t(L^2-U^2)-k(R-V),\quad d=k(L-U+t(R^2-V^2)),\quad e=n/d,\quad \sigma=d^2s,\\
 \varphi(L,R)=tL^2+kR+ke(L+tR^2),\\
 Q=1+t^6+(t^4 H+kt^3e)\sigma+t\varphi(L,R)\sigma^2+(1+e^6)\sigma^3 .
\end{gathered}
$$
The base is the ordered product of two points on $E_H$ over $H$, with its three commuting derivatives $\partial_i$ in the $b_i$. The generic complete curve $\mathcal C$ has affine equation $Q(t,s)=0$. Write $P=H^1_{\rm dR}(\mathcal C/K)$, $F^1\subset P$ for the holomorphic subspace, and $\nabla_i$ for the connection. Use
$$
      h\,dt/Q_s,\qquad h\in\mathcal B=\langle t^a s^b:0\le a\le4,\ 0\le b\le1\rangle
$$
to identify $F^1$ with $K^{10}$. Let $\theta_i:F^1\to P/F^1$ be the projection of $\nabla_i$ on $F^1$ inputs. It is $K$-linear.

All three $\theta_i$ are invertible. Furthermore
$$
        A=\theta_3^{-1}\theta_1,\qquad B=\theta_3^{-1}\theta_2,\qquad
                      \det(AB-BA)\ne0.                                \tag{1}
$$
Here is a check by residues. Up to common sign, pair $\theta_i h$ with $g\in\mathcal B$ using
$$
               \sum_{Q=Q_s=0}
                   \frac{h g Q_i}{Q_t^2 Q_{ss}},\qquad Q_i=\partial_i Q.  \tag{2}
$$
Indeed on the complement of the ramification choose the lift holding $t$ fixed. Near a simple ramification point choose the lift holding $s$ fixed. Their difference along the curve has $s$-velocity $-Q_i/Q_s$ up to sign. Contract $h\,dt/Q_s=-h\,ds/Q_t$ with this difference to get the Čech function for the projected derivative. Pair it with $-g\,ds/Q_t$ by residues. Since $dt/ds=0$ there, the derivative of $Q_s$ on the curve is $Q_{ss}$ at that point. Generically all the ramification points for this computation are finite and simple by the [smoothness check](cyclic-prym-wave-elliptic-pairs.md#the-moving-pair). This computation describes the Kodaira–Spencer action, equivalently the quotient part of the derivative of a holomorphic differential, by changing local lifts.

At $(H,L,R,U,V)=(3,12,4,5,6)$ modulo 101 the three determinants in the sign convention of (2) are $67,8,9$. The commutator determinant is 31. Direct polynomial reduction agrees with both matrices $A,B$. The point lifts as in the preceding note. This proves (1) generically.

Consequently the map
$$
          \Omega^1_K\otimes F^1\longrightarrow\Omega^2_K\otimes(P/F^1),
                       \quad \alpha\longmapsto\nabla\alpha\bmod F^1    \tag{3}
$$
is an isomorphism. Indeed for $\alpha=\sum db_i\otimes f_i$ in its kernel, $f_1=A f_3,\ f_2=B f_3$ and then $(AB-BA)f_3=0$. Both dimensions are 30. Given any $\beta\in\Omega_K^2\otimes P$, use (3) to replace $\beta$ by $\beta-\nabla\alpha$ in $\Omega^2_K\otimes F^1$ without changing $\nabla\beta$, by flatness. This works over the field itself and after finite extensions. There is no condition of logarithmic growth in this argument.

## Two adjoints

Use the [55 columns](cyclic-prym-wave-elliptic-pairs.md#one-differentiation). For a polynomial $N$ of bidegree at most $(10,4)$ let $b(N)$ be the combination of the first 45 remainders and $w(N)$ the polynomial of the last ten entries. Both lie in $\mathcal B$. Use a common normalization for relative reduction, sending $h/Q$ with the area differential to $h\,dt/Q_s$. Then
$$
      \frac{N}{Q^2}\ \sim\ \frac{b(N)}Q+\frac{w(N)Q_3}{Q^2}.
$$
Here $\sim$ uses only the relative variables. For this formula $Q_3=\partial_U Q$, distinct from the coefficient of $s^3$. Relative reduction into these 20 coordinates is unique on $P$. In fact the last ten project to a basis of $P/F^1$ by $\theta_3$, since differentiating $h/Q$ with $h$ a basis monomial gives $-h Q_i/Q^2$. The projection shows $w(hQ_1)=Ah,\ w(hQ_2)=Bh$. Define
$$
             B_i h=b(hQ_i),\quad A_1=A,\quad A_2=B .
$$
Then a test for the protected problem is
$$
 \boxed{\quad G=b(N)+\partial_3 w(N)
          +\sum_{i=1}^2\left(\partial_i f_i-\partial_3(A_i f_i)-B_i f_i\right),
                              \quad f_1,f_2\in\mathcal B .\quad}       \tag{4}
$$
Here $G$ is [the holomorphic coefficient (7)](cyclic-prym-wave-elliptic-pairs.md#one-differentiation) of the chosen **target**. $N$ represents the **moving contribution**, specified below.

To prove this, write the proper correction after (3) as $\sum_i\iota_{\partial_i}\Omega\otimes (f_i\,dt/Q_s)$. The quotient component of its derivative plus the moving term vanishes if and only if
$$
                   f_3=w(N)-Af_1-Bf_2.
$$
The holomorphic components then give (4), since $b(hQ_3)=0$. This proves both directions once the moving contribution is specified.

## Moving a triple of poles

Use any finite collection of fibers $t=a$ over a finite extension of $K$ with the three roots $s_j$ of $q(s)=Q(a,s)$ finite and distinct. Here $a$ can vary over the entire base. Give the points closed two-forms $\eta_j=\iota_{r_j}\Omega$ with $\sum_j r_j=0$ for each fiber. Thus $r_j$ is a vector of three functions, with zero divergence. For this fiber interpolate the vector polynomial $h(s)$ by
$$
                     h(s_j)=q'(s_j) r_j.
$$
It has degree at most one, by the trace condition and interpolation. A relative lift of the residues, suppressing the contraction with $\Omega$, is
$$
                       \frac{h(s)}{t-a}\frac{dt}{Q_s}.
$$
There are no other poles since $h(s)\,dt/Q_s$ is holomorphic. Write $D_i q=Q_i(a,s)+(\partial_i a)Q_t(a,s)$ and $D q=(D_i q)_i$. Define
$$
\begin{aligned}
 g&= (h\cdot Dq)/q'\pmod q,\qquad \deg g\le2,\\
 c&=\frac{h\cdot Dq+g'q-gq'}{q},\\
 N_a&=\frac{c Q-\sum_i h_i(Q_i+(\partial_i a)Q_t)-g'Q+gQ_s}{t-a}.
\end{aligned}                                                         \tag{5}
$$
Use $N=\sum_a N_a$ in (4), taking normalized trace from the splitting field if needed. Alternatively all of (4) can be tested after a finite base extension since exactness descends by trace.

The polynomial $c$ has degree at most one and equals $\sum_i\partial_i h_i$ at fixed $s$. To see this, evaluate it at a root by differentiating the numerator in $s$ and dividing by $q'$. The result is
$$
                  \frac{h'\cdot Dq+h\cdot (Dq)'-g q''}{q'} .
$$
The same value follows by differentiating the entries of $r_j=h(s_j)/q'(s_j)$ and summing, using $\partial_i s_j=-(D_i q)(s_j)/q'(s_j)$ and zero divergence. This proves the equality as polynomials.

Now differentiate the relative lift by differentiating the ambient terms $h_i/((t-a)Q)$ in the corresponding base directions. Add the relative derivative in $t$ of $(\sum h_i\partial_i a)/((t-a)Q)$ to remove the double pole at $t=a$. Subtract the relative derivative in $s$ of $g/((t-a)Q)$. This leaves exactly $N_a/Q^2$, with $N_a$ polynomial of bidegree at most $(5,4)$. Thus after the choice of positions the moving term in (4) uses at most first derivatives of the unknown closed weights.

These fibers suffice without a restriction on the support of an original primitive. Use the [moving term criterion](cyclic-prym-wave-elliptic-pairs.md#where-a-moving-relation-can-enter). After splitting the residues, any point may be moved away from the finite excluded set up to linear equivalence of divisors, allowing differences and further finite extensions. Indeed add a fixed high-degree divisor disjoint from that set, use base point freeness by Riemann–Roch, then subtract it. Changing the divisor by a principal one with the same closed coefficient changes the lift by a closed coefficient times a logarithmic differential, up to proper terms. Finally subtract the mean residue on each triple. The means have total sum zero and are pulled from the $t$-line. They admit a closed absolute lift by the corresponding two-forms times $d\log(t-a)$. This proves that (4) with (5) is equivalent to field exactness.

## Weights surviving the proper corrections

Use the notation of the cubic in [equation (1) of the pair calculation](cyclic-prym-wave-elliptic-pairs.md#a-cubic-with-two-coefficients-to-match). For each $\mu^6=1$ take
$$
                          e=\mu t .
$$
This gives a quadratic $n-\mu t d=0$, hence two positions $t=a$ and six points on $\mathcal C$. Take $\xi\ne\xi'$ with $\xi^3=(\xi')^3=-1$. At each point use
$$
 d\log R\wedge
 \left(
   d\log\frac{\sigma-\xi}{\sigma-\xi'}
   -\frac13\,d\log\frac{F(\xi)}{F(\xi')}
 \right),                                                          \tag{6}
$$
where $F$ is the cubic in $\sigma$ evaluated at $t=a,\ e=\mu a$. This subtracts the mean over the three roots. These are closed forms on the finite point fields. They use both points of the quadratic and **all** three cubic sheets over each. We use two differences per $\mu$, keeping $\xi'$ fixed.

**Claim.** The twelve moving terms are independent in
$$
        H^3_\nabla(K,P)
          =(\Omega^3_K\otimes P)/\nabla(\Omega^2_K\otimes P).          \tag{7}
$$
The same conclusion holds after trace over the eleven companions and pullback to the pair calculation. Here is the precise sense of the trace. The positions and weights are pulled from the physical divisor $e=\mu t$ on the order-six quotient. Over its generic point the eleven other points of the $\varphi$-fiber still form the full residual fiber. In fact at fixed general $H,t$ the function $\varphi$ at $e=\mu t$ still has degree twelve and the first point is general. There is no component of the residual incidence there with $n=d=0$, by the same dimension calculation as for [the degree eleven](cyclic-prym-wave-elliptic-pairs.md#the-moving-pair), now with $e$ determined by $t$. The two $t$-values are finite and simple generically, as verified below. Thus ordinary trace of the **weighted divisors** to that physical divisor gives eleven times (6). Pull back these data at the generic point of the pair base and use (5). This gives eleven times the corresponding class of (7). This procedure does not assume a pushforward on arbitrary proper connection quotients for two different projections.

The forms and divisor are invariant under the original order-six action. Rotation $T\mapsto\omega T$, $\omega^3=1$, acts by pullback permuting $\mu$ in orbits of three since $t$ scales by $\omega$, the two elliptic points scale by $\omega^{-1}$ in the $L,R,U,V$ coordinates, and $\sigma,e$ stay fixed. Formula (6) is equivariant. Thus either nontrivial rotation projector gives a space of dimension four once the claim is proved.

## A residue supported on lines

For each $\lambda^6=1$, use the plane cubic model $kR^3+kZR+Z^3-HZ=0$ for the first point, $L=R^3/Z$. Take the residue first at $R=0,\ Z^2=H$ and then at $H=-k\lambda$, choosing a point over that value of $H$. The remaining base is the elliptic curve of $(U,V)$ with $H=-k\lambda$. Denote its function field by $K_0$.

On this specialization $L=R=0$. At the generic second point the complete curve $\mathcal C_0$ is still smooth. In the two coordinates before rescaling $\sigma$ its equations become
$$
 \begin{aligned}
          e&=-\frac{tU^2+kV}{k(U+tV^2)},\\
          0&=1+t^6+kt^3(e-\lambda t)\sigma+(1+e^6)\sigma^3 .          \tag{8}
 \end{aligned}
$$
For the smoothness test use the polynomial after rescaling in (4) of the pair calculation. Modulo 103 take the following $(\lambda,U,V)$ with the indicated leading coefficients of the degree-24 discriminant. All six discriminants are squarefree.

| $\lambda$ | $U$ | $V$ | Leading coefficient |
|---:|---:|---:|---:|
| 1 | 26 | 2 | 45 |
| 46 | 90 | 1 | 21 |
| 47 | 101 | 1 | 95 |
| 56 | 96 | 1 | 21 |
| 57 | 74 | 1 | 47 |
| 102 | 29 | 1 | 47 |

The tests use the binary discriminant, allowing simple branching at $s=\infty$. Each $\lambda$ lifts as a sixth root and $H_V\ne0$ permits lifting the second point. Also for every $\mu$ the quadratic specifying the two points is separable and avoids the zeros of $t d(1+t^6)(d^6+n^6)$ and of the discriminant. This verifies regularity at the generic points of the flag, including the splitting of the marked divisors after étale extension.

The two residues define a map from (7) to
$$
             H^1_\nabla(K_0,H^1_{\rm dR}(\mathcal C_0/K_0)).
$$
Indeed the connection extends smoothly at each generic step by smooth proper base change. Formally trivialize along the parameter being eliminated by solving its horizontal equation with identity initial value. Flatness then makes the other connection matrices independent of that parameter. Take the coefficient of the logarithmic differential, allowing Laurent series with finite negative part. Derivatives in that variable have zero residue, and the other derivatives act on the residue via the specialized connection, up to the exterior sign. For the punctured curves and the residue sequence the same procedure works with the logarithmic relative de Rham complexes for the disjoint étale markings. Equivalently split those markings and lift the residue data by local sections of that exact sequence of bundles. The two residues of the connecting class are therefore obtained by taking the boundary of the two residues of the weights, up to a common sign.

For $\mu=\lambda$ the equation on the marked fibers becomes $(1+t^6)(1+\sigma^3)=0$. At the first step of the flag the value of $F(\xi)$ for $e=\mu t$ is $(H+k\mu)t^4\xi$. The zero at the second step is simple, and exactly one root tends to $\xi$ at each position. The same holds for $\xi'$. The mean term in (6) has zero second residue. For $\mu\ne\lambda$ there is no such zero. Consequently the image for $\mu=\lambda$ is the class of the degree-zero divisor
$$
 D_\xi-D_{\xi'},\qquad
 D_\xi=\sum_{\{t\mid e=\lambda t\}} [(t,\sigma=\xi)]                    \tag{9}
$$
on $\mathcal C_0$, while the other groups give zero. Coordinates in (9) use $\sigma=d^2s$. We use here the usual identification of the residue connecting map with the divisor class in the last Leray column, as in the [moving-point criterion](https://github.com/hodge-computer/sextics/blob/5f01cdc660185a542a95e9b5ee025d0085555149/docs/01a-generic-fiber.md#1a3-moving-points-on-a-curve). In this case it follows also from the de Rham filtration by base degree, since the base field has transcendence degree one. The kernel of restriction to relative degree two in $H^2_{\rm dR}(\mathcal C_0/\mathbb C)$ is exactly this last column.

### Intersection test

Consider the smooth sextic surface in $\mathbb P^3$ with coordinates $(v,T,x,y)$
$$
              S_\lambda\colon\ v^6+T^6+x^6+y^6+
                             kT^3 y(vx-\lambda T y)=0.                  \tag{10}
$$
Smoothness follows by reduction at 5, where the reduction is Fermat, also for every coordinate plane section. The order-two action changes the signs of $x,y$. Its quotient field is exactly the field of the second equation of (8) in $t=T/v,\ e=x/y,\ \sigma=y^2/v^2$.

For each $a^6=-1$ put
$$
                 \ell_a\colon\quad x=\lambda a T,\qquad y=a v.
$$
These six disjoint lines have self-intersection $-4$ by adjunction. Put $B_\xi=\ell_a+\ell_{-a}$ when $\xi=a^2$. Their intersection matrix is $-8 I_3$. A second collection of lines
$$
                 M_b\colon\quad T=bv,\quad x=\lambda b y,\qquad b^6=-1
$$
meets each $\ell_a$ once. Distinct intersecting lines are transverse on the smooth surface.

Take the surface over the second elliptic curve whose generic fiber is $\mathcal C_0$. It maps generically finitely to $S_\lambda$ modulo the sign action. Indeed, at fixed $t$ the right side for $e$ in (8) is nonconstant on the elliptic curve, for example by its pole at infinity from the orders of $U,V$. Thus $t,e$ vary independently. Pull back the degree-two cover by $S_\lambda$, take all dominating components and resolve the maps. This gives a smooth projective surface $Y$, possibly disconnected, with a generically finite morphism $p:Y\to S_\lambda$ of positive degree and a morphism to the second elliptic curve.

On the generic fiber of $Y$ the pullback of $B_\xi$ is exactly the pullback of $D_\xi$. Indeed the lines project to $e=\lambda t,\ \sigma=\xi$. The equations have simple solutions by the quadratic test. At $t=\infty$ a point on these lines with $v=0$ would have $e=\infty$, whereas the generic fractional linear function in (8) is finite there. At $t=0$ it is nonzero. The lines avoid the fixed points of the sign and the points with $T=v=0$ or $x=y=0$. This verifies the comparison also at the boundary.

We show below that for **every vertical curve** $Z$ in $Y$ over the second elliptic curve,
$$
                   p_* Z\cdot (B_\xi-B_{\xi'})=0.                     \tag{11}
$$
This proves independence of the two differences in (9). Indeed if a combination of the classes vanished on the generic curve in absolute degree two, its pullback would vanish on the generic fiber of $Y$. The corresponding combination of $p^*B_\xi$ would then be a sum of vertical classes in $H^2_{\rm dR}(Y)$ by localization. To see this one may shrink the base curve until the class vanishes and then use degree-two cohomology with supports, generated by the components of the removed fibers. But the intersection form on the two differences pulled up from $S_\lambda$ is nondegenerate, by the matrix $-8 I_3$ and the degree formula. This contradicts (11) for a nonzero combination. In particular the two differences also have independent images modulo torsion over the rationals in the generic Jacobian.

### All vertical components

It suffices to test images that are curves. If contained in a coordinate plane they are the smooth plane section itself. At the second point the moving bilinear equation on $S_\lambda$ is
$$
                  T U^2 y+k v V y+k v U x+k T V^2 x=0 .              \tag{12}
$$
Use the limiting equation after scaling by the lowest valuation of the coefficients. At infinity $U$ has pole order two and $V$ pole order one, so the limit is $T y=0$. At $U=V=0$ the orders are three and one, so it is $v y=0$. This covers all simultaneous zeros and poles. Otherwise (12) is a nonzero quadric which either gives a fractional linear function of $t$ or splits into two planes. Test its components on the torus. Components outside the torus have already been covered.

**Nonconstant fractional linear case.** Put $n=tU^2+kV,\ d=-k(U+tV^2)$ at this fixed second point. Away from constant $t$, the sign quotient of the intersection has equation
$$
        1+t^6+kt^3(n-\lambda t d)d s+(d^6+n^6)s^3=0.                 \tag{13}
$$
It is irreducible over $\mathbb C(t)$. Otherwise it would have a rational root. Since $d,n$ are independent binary linear forms, $d^6+n^6$ is squarefree. A pole of the root would require at least a double zero of the leading coefficient by absence of the quadratic term. This includes infinity by using the homogeneous coefficients of degree six. Thus the root would be a nonzero constant.

Comparing degrees one and two of (13) now shows that $d^6+n^6$ has both coefficients zero in these degrees. If $n=n_0+n_1 t,\ d=d_0+d_1t$ with all entries nonzero, the two equations imply $n_1/n_0=d_1/d_0$, impossible. Here $V\ne0$ would imply all entries nonzero, as $U=0$ forces $V=0$. For $V=0$ we have $U=-\lambda$ and $e=\lambda t/k$. The degree-four coefficient from the middle term of (13) is nonzero, again impossible.

Any extra components with $t$ constant on the torus must have $1+t^6=1+e^6=e-\lambda t=0$ by (8). These are the lines $M_b$. Thus apart from components with equal pairings already accounted for, the quadric section has a single orbit of components under the sign action. Their pairings with each fixed $B_\xi$ are equal within the orbit. The total quadric section pairs equally for all $\xi$, so each component does too, even allowing multiplicities.

**Split case.** For nonzero $U,V$ this requires $U^3=kV^3$ by the determinant of (12). It gives planes $e=-V/U$ and $t=-U/V^2$. For the first plane $1+e^6=1+k^{-2}\ne0$. A rational root $\sigma$ of (8) over the $t$-line would be polynomial of degree at most two, by the degrees in (8). Its constant term is nonzero, and degrees one and two force the two higher coefficients to vanish. The degree-six term then gives a contradiction. Thus the components over general $t$ again constitute a single sign orbit. Any extra torus component would require $1+e^6=0$.

For the other plane with fixed $t$, first suppose $1+t^6\ne0$. The cubic over $\mathbb C(e)$ has no rational root, by squarefreeness of $1+e^6$ at finite points and comparison of degrees in $e$ for a polynomial root. Again there is a single orbit and there is no constant-$e$ torus component. If $1+t^6=0$, the plane section consists of $M_t$ and a residual quintic. The latter is irreducible since after removing $x-\lambda t y$ its equation is
$$
           \prod_{b^6=-1,\ b\ne\lambda t}(x-b y)+kt^3 y v^4=0.
$$
Use Eisenstein in $v$ at any one of the five displayed linear factors, with primitivity over $\mathbb C[x,y]$. This proves (11) in all cases, including exceptional curves contracted by $p$.

## What survives and what is still needed

For each $\lambda$ the two differences are detected separately by the preceding intersection pairing, and the other ten inputs have zero residue there. This proves the claim about (7). For example one can start with the logarithm of $(\sigma+1)^3/(\sigma^3+1)$ in place of the ratio in (6), subtracting its mean in the same way. This gives the vector $(2,-1,-1)$ on the three squared line parameters with $-1$ first.

By contrast the compact target has zero residue at the first step. Check this before the last derivative in the [double-pole difference (6)](cyclic-prym-wave-elliptic-pairs.md#one-differentiation). Change from $dH\wedge dL$ to $dH\wedge dR$, replacing the factor $1/H_R$ by $-1/H_L$ on the first point. Then $R^g L^{m-1}/H_L$ has order $a\ge0$ as in [the twelve-point sum](cyclic-prym-wave-elliptic-pairs.md#the-twelve-points), and $J(L,R)/H_L$ is also regular by the chain rule on the smooth elliptic curve. The remaining factors are regular at the generic flag. The relative double-pole class extends there since the curves are smooth of constant bidegree and the numerators and denominators define a regular family of forms on the complement in $\mathbb P^1\times\mathbb P^1$. Taking the proper relative residue therefore gives a regular class. This comparison takes place in (7), where the final differentiation used in the target reduction changes the representative by a boundary.

A further construction must cancel the line differences **after** taking the iterated residues. One way to match them is to move the graph $e=\mu t$ by a function vanishing along $R=0$ while retaining the same linear term of $F(\xi)$ along the second step. There may then be new residues away from this flag. Controlling these and matching the remaining holomorphic coefficient in (4) are open.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_first_order.py
~~~

Use Python 3.10 or later with python-flint 0.9. The replay imports the [pair code](cyclic_prym_wave_elliptic_pairs.py). It checks (1) by both ramification and polynomial reduction. It also computes (5) on the logarithmic vector $(2,-1,-1)$ just described with $\mu=1$ at the first pair modulo 101. The two marked $t$ values are $70,72$. The output $w(N)$ in the order of the pair calculation is
$$
                    (94,88,6,67,75,80,33,37,2,39).
$$
The final six tests modulo 103 include all 36 marked quadratics. The general operator reduction, residue argument and intersection proof are for mathematical review.

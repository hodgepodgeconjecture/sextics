# A moving osculating quadratic transfers the whole wave system

**Theorem for review at the protected coefficient.** Allow the point of [osculation](cyclic-prym-wave-osculation.md) to move on the trigonal curve. The 24 positions then give a correspondence whose pullback is injective on the entire nine-dimensional system of [equation (8)](cyclic-prym-wave.md#the-moving-term). In fact the pullback of the generating differential is just a third Taylor coefficient times a differential on a new sixth-root cover. Its pushforward back is a nonzero constant times the original generator. Differentiation propagates this to the whole system, as in the strategy of the [off-paired proof](https://github.com/hodge-computer/sextics/blob/01e2d01b0cf5a2fba39c1446c5fc478a3decb18f/data/off-paired/solution.md) by `fqlx`.

Consequently the protected problem has a new [four-variable equation](#four-independent-rational-variables). Also, in the compact moving-pole test, one may insist on **a single group of 24 positions with a common holomorphic weight**, traced over its defining field. The [test on this weight](cyclic-prym-wave-contact-trace.md) requires only a binary cubic velocity and a single coefficient. We have no weight passing it or solution of the four-variable equation. [Exact replay](cyclic_prym_wave_contact.py). Prepared with OpenAI Codex assistance.

## The contact curve

Use the raw coordinates of the [elliptic moment](cyclic-prym-wave-moment.md#the-field-and-the-moment) over $K=\mathbb C(x,z,a)$. Write
$$
\begin{aligned}
 k&=5/7,\quad w=z^2-4,\quad D=w-4ak^2,\quad
 \theta^6=a^4(1+4a)^5D^3,\quad Z^3=z,\\
 n&=1+x^6,\quad A_0=ak^2w/D,\quad h=1+2k/w,\\
 q(R,u)&=-zR^3+kxR^2+kuR+u^6+n+(k^2/w)x^2u^2
                              +A_0(R+hxu)^2,\\
 \Delta(u)&=\operatorname{disc}_R q,\qquad
 \mathcal C\colon W^6=\theta^6\Delta(u).
\end{aligned}                                                        \tag{1}
$$
Use $\theta,Z$ as reference scales when needed. The construction itself only requires $\theta^6$. Complete and normalize the curves. Starting on $q(r,d)=0$ with $q_R(r,d)\ne0$, define
$$
 r(d+l)=\sum_{j\ge0} r_j l^j,\qquad r_0=r,\qquad
                     q(r(d+l),d+l)=0 .
$$
Put $s=1/(u-d)$, $g=r s^2+r_1s+r_2$ and expand in $b$,
$$
 s^6 q((b+g)/s^2,d+1/s)=S+Lb+Mb^2+Nb^3,\qquad
 p=s^{12}\Delta(d+1/s).
$$
Then $S,L,M,N$ have degrees at most $3,4,2,0$ in $s$. Define
$$
 \delta=\operatorname{disc}_s S,\qquad
              \mathcal D\colon q(r,d)=0,\quad W_*^6=\theta^6\delta.    \tag{2}
$$
Use the **binary cubic** discriminant even when the coefficient of $s^3$ vanishes. The curve $\mathcal D$ has genus 757 by the calculation below.

Form the covariants
$$
 \begin{aligned}
 I&=L^2-3MS,& J&=2L^3-9LMS+27NS^2,\\
 H&=(S')^2-3SS''/2,& K_1&=2S'H-3SH',\\
 F&=\delta I^3-pH^3,& 27 S^2F&=J^2H^3-I^3K_1^2 ,
 \end{aligned}
$$
with prime denoting $s$ derivative. For a point of (2) the correspondence $\Gamma$ is
$$
 \boxed{\quad F(s)=0,\qquad
             u=d+1/s,\qquad W=\frac{W_*}{s^2}\frac{JH}{I K_1} .\quad}      \tag{3}
$$
Indeed $\kappa=JH/(I K_1)$ satisfies $\kappa^2=I/H$, $\kappa^3=J/K_1$ at those roots. Thus $\kappa^6=p/\delta$. Take the closure from the open with $F$ of degree 24, with simple nonzero roots avoiding $p S I J H K_1$. These generic conditions are checked below. The correspondence is equivariant for simultaneous sixth-root scaling and for the signs
$$
 \beta\colon (z,u)\mapsto(-z,-u),\qquad
              (z,r,d)\mapsto(-z,-r,-d)
$$
fixing the cover coordinates. For the latter use $s\mapsto-s$, $b\mapsto-b$.

## A sum of 24 velocities

Write $T=\Gamma^*$ for pullback with trace from $\mathcal C$ to $\mathcal D$. For relative differentials over $K$ we claim
$$
 \boxed{\qquad T(du/W)=-18 r_3\,dd/W_* .\qquad}                      \tag{4}
$$
Here $dd$ denotes the differential of the coordinate $d$. Differentiate along $d$ keeping $u$ fixed, so $\mathscr D=\partial_d+s^2\partial_s$ with the derivative of $r$ implicit. Then
$$
                \mathscr D S=6s S+3r_3 L.
$$
In fact the derivative at fixed $u$ of $r+r_1(u-d)+r_2(u-d)^2$ is $3r_3(u-d)^2$.

Take the rational differential in $s$
$$
          \frac{I K_1}{JH}\,\mathscr D\log
                           \frac{F S^2}{I^3K_1^2}\,ds .              \tag{5}
$$
The log denotes the logarithmic derivative. At each root of $F$ the residue is $(s^2+F_d/F')/\kappa$. This gives exactly the coefficient of $dd/W_*$ from that root of (3), since the root velocity is $-F_d/F'$. At each of the three roots of $S$, one has $I=L^2,J=2L^3,H=(S')^2,K_1=2(S')^3$. The residue is $6r_3$. At zeros of $J,H$ use
$$
              27 F S^2/(I^3K_1^2)=J^2H^3/(I^3K_1^2)-1
$$
to see the cancellation. Zeros of $I,K_1$ are harmless by the numerator in (5). In these assertions the pairs of factors in $JH$ and $IK_1$ cannot have a common zero since it would also be a root of $S F$. We use the generic coprimalities with $S$ recorded in the replay. At infinity $I,J,H,K_1$ have respective degrees $8,12,2,3$, and the logarithmic derivative grows at most linearly. Thus (5) has coefficient $O(s^{-2})$. The residue theorem proves (4).

## Propagation

Shrink the three-dimensional parameter space so the projective curves and normalized correspondence vary smoothly. Use $T^\dagger$ for the transpose correspondence. It is the adjoint on first cohomology for the intersection polarizations. All the curve maps on the normalized correspondence are finite on this open. For the projection to $\mathcal C$ this follows also from the nonzero velocities of **every** point over a sample of $\mathcal D$ in the replay. Each component dominates $\mathcal D$ by construction.

On $\mathcal C$ write $\zeta$ for a primitive sixth root acting on $W$. In the pullback character $\zeta^{-1}$ the holomorphic line is generated by $\phi=du/W$. The [wave basis](cyclic-prym-wave.md#the-ten-relative-classes) shows that the Gauss–Manin derivatives of this line span the rank-nine kernel of elliptic trace. The coordinate change from there has invertible base Jacobian and changes the generator by a nonzero base scalar. By equivariance $T^\dagger T$ preserves the line. Its eigenvalue $c$ is constant, since the endomorphism is flat and so has finitely many possible eigenvalues. Also $c>0$ by the Hodge metric and (4). Thus
$$
                 T^\dagger T=c\,\mathrm{id}
$$
on the entire kernel, by commuting with the derivatives, and on its conjugate by reality. This proves the claimed injection and gives a left inverse. The replay independently tests eight opposite holomorphic differentials without using differentiation in the shape variables.

## Four independent rational variables

By [wave normalization](cyclic-prym-wave.md#normalization) the field problem is exactness of
$$
        B(a)\,dx\wedge dz\wedge da\wedge du/W,\qquad
         B(a)=\frac{400a^2+1739a+196}{a(1+4a)} .
$$
The factors of $n^{1/6}$ and $Z$ cancel between the base volume and the relative form. By (4) and $dr_2=3r_3\,dd$ modulo base differentials, the following test is equivalent.
$$
        \boxed{\quad B(a)\,dx\wedge dz\wedge da\wedge dr_2/W_*
                            \text{ is exact on the field of (2).}\quad}   \tag{6}
$$
Indeed trace and pullback along finite separable extensions commute with the exterior differential. Equality of the pulled and pushed relative holomorphic differentials follows from the cohomology equality by injectivity of holomorphic forms on the proper curve. Wedging with base volume discards any change of horizontal lift. The two transfers therefore work in the field itself, even for primitives with unrestricted poles. This proves equivalence for the **full** equation (8), including the third-order adjoints and moving contributions.

For (6) one can work with independent $x,z,d,r$. Solve (1) for
$$
 A_0=\frac{zr^3-kxr^2-kdr-d^6-n-(k^2/w)x^2d^2}{(r+hxd)^2},
                 \qquad a=\frac{A_0w}{k^2(w+4A_0)}.
$$
Take the Taylor coefficients with $a$ fixed **before** this substitution. Put $P_*=\theta^6\delta$ after substitution. Equivalently seek four rational functions $U_i$ with
$$
 \sum_{i=x,z,d,r}\left(\partial_i U_i-\frac{\partial_iP_*}{6P_*}U_i\right)
             = B(a)\frac{\partial(a,r_2)}{\partial(d,r)} .            \tag{7}
$$
Here the determinant is at fixed $x,z$. This follows by taking the primitive in the inverse sixth-root character, by averaging.

## Ramification and finite checks

One may work after the [shape normalization](cyclic-prym-wave.md#normalization) with
$$
             q=-R^3+A R^2+B uR+u^6+C u^2+1
$$
and independent $A,B,C$. The rescalings of $R,u$ are by units over the generic base. They rescale $s$ by the inverse scale of $u$ and the binary discriminant by a base unit. In the raw notation $u=n^{1/6}v$, $R=n^{1/3}\widetilde R/Z$, the raw $S(s)$ equals the normalized $S(n^{1/6}s)$ for the corresponding contact, so $\delta$ changes by $n$.

The trigonal curve is smooth and connected. There are twelve simple branch points of the map by $d$ and three distinct points over infinity. For example smoothness follows from the simple discriminant, and connectedness follows from the three direct image summands $\mathcal O,\mathcal O(-2),\mathcal O(-4)$ on the line, by the monic cubic with root coordinate of weight two. The genus is four. At each simple ramification point use a local coordinate $v$ with $d-d_0=v^2$. Then $r$ has nonzero linear coefficient, and $r_i$ for $1\le i\le3$ has pole order $2i-1$. The coefficients of $S$ in increasing powers of $s$ are
$$
 1-r_2^3,\quad 6d-3r_1r_2^2,\quad
 15d^2-3r_1^2r_2+(A-3r)r_2^2,\quad
 20d^3-r_1^3+2(A-3r)r_1r_2+B r_2 .
$$
Their pole orders are at most $9,7,6,4$. In the discriminant only the term $-4 S_0 S_2^3$ has order 27, and its leading coefficient is nonzero since $A-3r\ne0$ at an ordinary double root.

At each point over infinity $r=\xi d^2+A/3+B/(3\xi d)+O(d^{-2})$ with $\xi^3=1$, so $r_3$ has order four. Also $\delta$ has order at least twelve. Indeed under $u'=1/u$, $d'=1/d$, $R'=R/u^2$ the quadratic of contact transforms to a quadratic of contact. The new $s'$ is $-d^2s-d$ and $S'(s')=d^6 S(s)$, using $S'$ here for the new cubic. Hence the new discriminant is $d^{12}\delta$, regular at $d'=0$.

The norm polynomials
$$
       f=\Delta(d)^5\operatorname{Nm}(r_3),\qquad
       g_0=\Delta(d)^{27}\operatorname{Nm}(\delta)
$$
have degrees at most 48 and 288 respectively, by the orders just given. Norm is along the trigonal projection. The powers clear the poles at the twelve simple branch values. At $(A,B,C)=(1,2,3)$ modulo 1009, interpolation gives degrees $48,288$ with leading coefficients $611,264$ and the product $\Delta f g_0$ squarefree. This proves the same degrees and squarefreeness generically in characteristic zero. Indeed one can interpolate at the same good integers in characteristic zero since the sampled norms are regular at the indicated residue point and the Vandermonde determinants are units. The full degrees imply in particular exact order twelve for $\delta$ at all three points at infinity.

There are therefore 48 ordinary finite contacts of order four away from ramification, with $\delta\ne0$, and 288 simple zeros of $\delta$ away from those contacts and the branch points. In particular (2) is geometrically integral. At the 12 poles of order 27 the ramification index is two. The simple zeros give index six and the points over infinity are unramified. Riemann–Hurwitz gives
$$
            2g(\mathcal D)-2=6\cdot6+12\cdot3+288\cdot5=1512 .
$$

### A direct check of the trace

Use the same finite specialization. At $d=0,r=101$ the Taylor coefficients $r_1,r_2,r_3$ are $533,843,184$. The replay checks the open conditions of (5), the nonvanishing of all 24 velocities in $u$, and the trace value $-18r_3=724$. The point lifts by $q_R\ne0$. For the opposite forms $u^jdu/W^5$, $1\le j\le8$, we multiply their traces by $W_*^5$ and take the coefficients of $dd$. At the eight pairs $(d,r)$ listed in the script the resulting determinant is $532$. This second check lifts by the same argument with independent contact points over the common base. Traces in the degree-24 algebra use
$$
              \operatorname{Tr}(v)=[s^{23}](F'v\bmod F)/[s^{24}]F
$$
by interpolation. The replay also checks the absolute moments of the [weight test](cyclic-prym-wave-contact-trace.md) and two fourth-order examples, one over the rationals.

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_wave_contact.py"
~~~

Use Python 3.10 or later with python-flint 0.9. Expect a rational contact with three nonzero coefficients, 724, 532, the three modular fourth-contact values 830, 689, 106 and squarefree product in degrees 12, 48, 288. The geometric arguments require review.

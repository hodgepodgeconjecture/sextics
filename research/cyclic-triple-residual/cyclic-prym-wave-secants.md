# Moving secants at an elliptic point at infinity

**Construction for review at the fixed member, over $\mathbb C$.** The [seven line equations](cyclic-prym-wave-lines.md#the-seven-equations) have branches starting from **pairs of cusps** of the discriminant. They deform with the coefficients. On the corresponding surface in a special fiber the [marked relative two-form](cyclic-prym-mark-fiber.md) has a particularly simple limit. Differentiate just the slope of the secant through the two moving cusps. This detects **all 26 compact directions** on one geometric family. The [replay](cyclic_prym_wave_secants.py) includes a check directly in the line equation through order nine.

These are actual branches for the moving elliptic point, with the compact trace available on their general lines. The calculation specifies a local part of a global period test. It leaves the extension of a two-form, other components of the fiber and the [protected certificate](../../data/cyclic-triple-residual/instance.rec) open. Prepared with OpenAI Codex assistance.

## Twelve cusps

Use $k=5/7$, $w=z^2-4$, $D=w-4ak^2$ and
$$
 A=ak^2w/D,\quad B=2ak^2(w+2k)/D,\quad C=k^2(1+a(w+4k))/D .
$$
Keep $z,a$ general. In the spatial affine plane with coordinates $x,t$ put
$$
 q=-zR^3+mR^2+nR+o,\qquad m=kx+A,\quad n=(k+Bx)t,\quad
 o=x^6+t^6+1+Cx^2t^2 .
$$
Translate by $g=m/(3z)$,
$$
 \frac{q(g+U)}{-z}=U^3+IU+J,\qquad
 I=-\frac{n+mg}{z},\qquad J=-\frac{o+ng+2zg^3}{z}.                     \tag{1}
$$
The letters $I,J$ here refer to the depressed cubic. At a transverse intersection $I=J=0$ the discriminant has an ordinary cusp, with triple root $g$. Substitute $t=N/d$ where $N=-mg$, $d=k+Bx$. Use
$$
             F=(x^6+1-zg^3)d^6+N^6+Cx^2N^2d^4 .
$$
This has degree twelve, is squarefree and prime to $d$. Indeed each of the following specializations checks all three statements. There is no further finite solution with $d=0$ since then also $N=0$ would be required. Transversality follows by elimination with $d$ invertible.

| Prime | $(z,a)$ and factor degrees | Second | Third |
|---:|---|---|---|
| 13 | $(3,1):12$ | $(3,9):2,5,5$ | $(3,12):1,11$ |
| 19 | $(1,8):12$ | $(1,11):2,3,7$ | $(3,18):1,11$ |

Over $\mathbb Q(z,a)$ the Galois group contains these cycle types by unramified specialization on the open where the leading coefficient and discriminant are units. The first gives transitivity, the third then gives double transitivity, and an odd power of the second gives a transposition. Hence the group is $S_{12}$. The geometric group is normal and contains an odd permutation. In fact if the discriminant were a square over $\overline{\mathbb Q}(z,a)$, unique factorization would make it a rational constant times a square over $\mathbb Q(z,a)$. At the first and third specializations over the same prime its square classes would then agree, contrary to the signs. Here one can take the constant squarefree and use unique factorization also at the prime of reduction. Thus the geometric group is $S_{12}$. In particular unordered pairs form one irreducible cover of degree 66 over the complex base.

## Resolving the leading pole

Take $x=st+c$ and $b^3=q(r)$ on this line with $b,r$ quadratic. Take $Z^3=z$, $\kappa^3=-z$. Consider a valuation over the general $z,a$ with $s,c$ finite, $1+s^6$ a unit and $r_2$ having a pole. First write
$$
       r=g+X/\epsilon
$$
with $X$ integral and primitive for the coefficient valuation and $\epsilon$ of positive order. The Gauss valuation shows that for a choice of $\kappa$,
$$
       b/\kappa=X/\epsilon+\epsilon L
$$
with $L$ integral of degree at most two. Indeed the leading cubes agree in (1) and after choosing the root the other two factors of the difference of cubes have order $-\operatorname{ord}\epsilon$ each. The equations become
$$
      \boxed{\quad I=3XL+3\epsilon^2L^2-\epsilon W,\qquad
                       J=XW+\epsilon^3L^3 .\quad}                   \tag{2}
$$
Here define $W$ by the first equation. The second and primitivity of $X$ give its integrality. Use degrees at most four and six for the identities, so $W$ has degree at most four. Reduction gives $X\mid I,J$, and the leading coefficient of $J$ is a unit. Thus $X$ reduces to a quadratic of degree exactly two. We can and do take $X$ monic and $\epsilon=1/r_2$ since $g$ is at most linear. The common quadratic cannot have a repeated root, since the line would be tangent to both smooth branches $I=0$ and $J=0$ at their transverse intersection. Consequently the limiting line passes through two distinct cusps.

Conversely use two cusps $(x_i,t_i)$ with $t_1\ne t_2$, the line through them and
$$
    X=(t-t_1)(t-t_2),\qquad L=I/(3X),\qquad W=J/X
                      \qquad(\epsilon=0).                            \tag{3}
$$
The 12 scalar equations (2) are étale in the 12 variables $s,c,X_0,X_1,L_0,L_1,L_2,W_0,\ldots,W_4$. In the kernel of the differential, follow both simple roots of $X$. By (2) at $\epsilon=0$ these points stay on both $I=0$ and $J=0$ to first order. Transversality fixes them, hence fixes $X,s,c$, then multiplication by $X$ fixes $L,W$. This proves the assertion and gives an algebraic branch with parameters $\epsilon,z,a$. It works also with the [coefficient deformations](cyclic-prym-wave-targets.md#the-deformation-family) since the degree bounds needed in (2) persist. Over $\epsilon\ne0$ the change of variables is invertible, with $W$ eliminated by the first equation. If $s_\epsilon\ne0$ then the seven-variable Jacobian at fixed $s$ is invertible on the general line.

## Checking the open conditions

At each cusp use $f=q(x,t,g)$ and $h=q_R(x,t,g)$, with spatial Jacobian $d_i=f_x h_t-f_t h_x$ evaluated there. Derivatives of $g$ in these rows contribute zero. Write $W_i=W(t_i)$ at (3) and
$$
         u_i=z^2 W_i^2/d_i,\quad
         s_\epsilon=u_1+u_2,\qquad c_\epsilon=-t_2u_1-t_1u_2
                       \qquad(\epsilon=0).                           \tag{4}
$$
Indeed the motion of the roots of $X$ satisfies $\delta f=0,\ \delta h=zW_i$ and $sf_x+f_t=-zX'(t_i)W_i$. Thus $\delta x_i-s\delta t_i=X'(t_i)u_i$.

Require $L\ne0$ constant in (3), $(1+s^6)s_\epsilon c_\epsilon\ne0$, and
$$
                  (-4I^3-27J^2)/X^2
$$
squarefree of degree eight and prime to $X$ at (3), so both $W_i$ are units. These are open conditions, checked below by transverse reductions. Thus they hold at a general pair by irreducibility. In particular the corresponding branch has $c_s\ne0$.

To see the remaining conditions on the general line, the eight simple roots persist. Near each root of $X$ use $X$ itself as coordinate on the line. Put $\epsilon=v^2,\ X=v^3 y$. On dividing $-4I^3-27J^2$ by $v^6$ the leading equation by (2) is
$$
                        4W_i^3-27y^2 W_i^2=0.
$$
Its two simple roots supply the other four simple discriminant roots in total. At a root of $b$ one has $X=-\epsilon^2 L$, so $I=-\epsilon W$ and $J=O(\epsilon^2)$. Both the discriminant and $q_R(r)=-z(3\epsilon^2L^2+I)$ are nonzero there. Also $b_2$ has a pole. At a simple discriminant root the binary cubic covariant $H$ in [the line calculation](cyclic-prym-wave-lines.md#reduction-of-the-twelve-residues) could vanish only for $r$ equal to the double root, which would give $b=0$. This verifies the hypotheses for the compact correspondence on the general line.

## The relative two-form on the secant surface

Adjoin $j+1/j=z$ and the radicals
$$
 \theta^6=a^4(1+4a)^5D^3,\qquad m_0^3=1+s^6 .
$$
Take any component over a general secant in (3). These adjunctions and that of $Z$ are étale there. Use the point on $p_0^3+p_1^3=1$ and the form
$$
 e=(p_0,p_1)=\left(\frac{Z}{m_0\epsilon},
              \frac{\kappa(1+\epsilon^2L_2)}{m_0\epsilon}\right),
 \qquad \eta_e=\frac{dp_0}{p_1^2}.
$$
This branch lands at the point at infinity of ratio $\kappa/Z$. The component $\Sigma$ of that fiber has multiplicity one because $1/p_0$ is a uniformizer at the image. Along $\Sigma$ the differential $\eta_e$ is $-Zm_0\,d\epsilon/\kappa^2$.

For a [protected label](cyclic-prym-wave-targets.md#the-26-right-sides) $N$ take the variation $\dot q=\dot Q_N/D$ at fixed $x,t,R,z,a$. The [compact trace (4)](cyclic-prym-wave-lines.md#the-seven-equations) takes $\dot r_2$ at fixed $s,z,a$. Here we take $\dot s$ at fixed $\epsilon,z,a$ instead. Since $r_2=1/\epsilon$, implicit differentiation and the change of volume give
$$
   \left.\dot r_2\right|_s=\frac{\left.\dot s\right|_\epsilon}
                                   {\epsilon^2 s_\epsilon},\qquad
   \Omega_N=-\frac{\left.\dot s\right|_\epsilon}
      {3\kappa^2(1+\epsilon^2L_2)^2\theta}\,d\epsilon\wedge dz\wedge da .
$$
Thus on the smooth secant chart the relative form, with the elliptic differential first, is
$$
 \boxed{\quad
          \left.\frac{\Omega_N}{\eta_e}\right|_\Sigma
                 =\frac{\dot s}{3Zm_0\theta}\ dz\wedge da .\quad}      \tag{5}
$$
No line coefficients other than those at (3) are needed. Solve
$$
 \begin{pmatrix} f_x&f_t\\ h_x&h_t\end{pmatrix}_i
 \binom{\dot x_i}{\dot t_i}
   =-\binom{\dot q}{\dot q_R}_{(x_i,t_i,g_i)},\qquad
   \dot s=\frac{\dot x_1-\dot x_2-s(\dot t_1-\dot t_2)}{t_1-t_2}.
$$
For the [nine-term combination](cyclic-prym-wave-lines.md#one-moving-point-for-the-prescribed-scalar) giving the original scalar, $\dot s=V_0s$ at (3). Indeed $\dot q=V_0 q+R q_R$ and both the extra term and its first $R$ derivative vanish at a triple root.

**Independence.** In the replay take $z=1,3$ in order and $a=1,\ldots,23$ for each, skipping zero factors in $zwaD(1+4a)(w+k^2)$. Take the finite transverse cusps with $d\ne0$ in increasing order of $x$ in the prime field. Take unordered pairs in lexicographic order, skipping $t_1=t_2$ and $1+s^6=0$. Retain each row of the 26 values of $\dot s$ which increases rank, with labels in lexicographic order. The replay also checks the open conditions on every retained row. The determinants are **113 modulo 1009 and 701 modulo 1013**. All these points lift with the same $z,a$ to characteristic zero by transversality. The lifted determinants are units at the respective primes. By geometric irreducibility all these evaluations test functions on the same pair cover. Equivalently one can take the closure of the generic pairs in the locus of distinct transverse cusps, since the projection there is étale. This proves independence over $\mathbb C$ on that cover and hence also on each dominating radical component after multiplying by the common factor in (5).

Two further checks on the lift use $N=T v_{\rm orig}^4 x_{\rm orig}$, with $\dot q=xt^4$.

| Prime | $(z,a)$ | $(x_1,t_1),(x_2,t_2)$ | Jacobian of (2) | $s_\epsilon,c_\epsilon$ | $\dot s$ |
|---:|---|---|---:|---|---:|
| 13 | $(1,9)$ | $(5,6),(6,9)$ | 11 | $7,5$ | 4 |
| 19 | $(1,15)$ | $(7,10),(9,8)$ | 5 | $13,6$ | 3 |

Use increasing coefficients of the two equations with left sides subtracted from right sides in (2). The Jacobian columns use the variable order after (3). The replay forms this matrix by dual numbers, checks both motions, then lifts through $\epsilon^7$. It substitutes into $\epsilon^3(q(r)-b^3)$ and checks zero through order nine. This is independent of using cusp velocities to compute the first derivatives.

## A way to use the special fiber

Here is a principal part observation for the search. Let $Y$ be a smooth projective $n$-fold with a nonconstant map $e$ to an elliptic curve, $H$ a holomorphic top form and $\beta$ a holomorphic $(n-1)$-form. Choose a point of the elliptic curve and a local parameter $u$ there. Take a resolution with the fiber $\sum m_iD_i$ in simple normal crossings. For
$$
                 \int_Y H\wedge\overline{e^*\eta}\wedge\bar\beta
$$
to be nonzero, there must be some $i$ with both $\operatorname{ord}_{D_i}H<m_i$ and $\beta|_{D_i}\ne0$.

Indeed $1/u$ represents a generator of $H^1(\mathcal O)$ of the elliptic curve by its nonzero residue pairing with $\eta$. Thus the top-form cup is the boundary of the principal part $H/u$. Put $P=\sum \max(m_i-\operatorname{ord}_{D_i}H,0)D_i$. This principal part is a section of $K_Y(P)|_P$, so by duality its pairing factors through restriction of $[\bar\beta]$ to $H^{n-1}(P,\mathcal O_P)$. This class comes from constant-sheaf cohomology, which is the same on $P$ and $P_{\rm red}$. On the latter it vanishes if the form restricts to zero on every component. For example use the resolution of the constant sheaf by alternating restrictions on the components and their intersections, with the smooth de Rham complex on each. The pullback cocycle is then identically zero. This proves the claim even with thickenings. For a lone smooth simple pole the pairing is, up to a nonzero normalization, the integral of the Poincaré residue against $\bar\beta$ there.

For $H=\Omega_N$, formula (5) gives the simple-pole contribution locally up to a constant. A nonzero pairing with a **global** two-form would suffice by [the product and wedge argument](cyclic-prym-wave-lines.md#the-product-and-the-converse). The local assertion does not give such a form. Nor does it rule out further contributions or cancellation, including from intersections of components. The chart does not cover a pole of $c$, a limiting slope with $1+s^6=0$, a pole of $s$ or the boundary of the $z,a$ parameter surface.

## Verification

~~~sh
d=research/cyclic-triple-residual
for t in wave_targets wave_lines wave_secants; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later, python-flint 0.9, SymPy, NumPy and PyYAML. The finite checks concern equations and ranks. The geometry, compact trace and passage to cohomology require review.

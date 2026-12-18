# A reflection along the entire wave pencil

**Equivalent construction for review at the fixed coefficient.** We give a correspondence using 24 moving positions. Both the line supporting the positions and the quadratic on that line move. The **same** line, quadratic and reflection work for the entire pencil. The discriminant after reflection is cubic in the pencil coordinate. The resulting relative system in this coordinate has rank three. There is a [direct trace with multiplier six](cyclic-prym-wave-reflection-trace.md) on the wave covers. In particular one can transfer a top form and then differentiate, including the motion of all the positions.

The construction uses the [pair incidence](cyclic-prym-pairs.md), [two-cube transfer](cyclic-prym-wave-affine.md) and [reciprocal pencil](cyclic-prym-wave-reciprocal.md). The idea of moving a presentation, detecting a relation by a trace, then differentiating is motivated by the [off-paired solution](https://github.com/hodge-computer/sextics/blob/01e2d01b0cf5a2fba39c1446c5fc478a3decb18f/data/off-paired/solution.md) by `fqlx`. Here the moving correspondence is constructed. A primitive for the transferred derivative is still missing. The [protected instance](../../data/cyclic-triple-residual/instance.rec) and [full equation (8)](cyclic-prym-wave.md#the-moving-term) remain open. Prepared with OpenAI Codex assistance.

## The reflection

Use record coordinates $(u_0,v,T,x_0,y,w_0)$ and $y=1$, with $u=v/y$, $x=x_0/y$, $R=u_0 w_0/y^2$ on this chart. Put
$$
 k=5/7,\qquad w=z^2-4,\qquad n=k^2/w,\qquad A=1+n,\qquad H=1+2k/w ,
$$
and use the equations
$$
 \begin{aligned}
 C(R,u,x)&=-zR^3+kxR^2+kuR+u^6+x^6+1+n x^2u^2,\\
 B(R,u,x)&=R+Hxu+\xi,\\
 G&=A T^6+k B T^3+C,\qquad q=C+t B^2 .                              \tag{1}
 \end{aligned}
$$
Here $\xi$ varies near zero. The pair equation for the sextic $F_\xi=F+k\xi T^3 y^3$ is $G=0$. The wave pencil uses $t=ak^2 w/(w-4ak^2)$. The change of $a$ is independent of $\xi$. At zero these are the protected coefficients.

Use parameters $s,h,z$ and take
$$
         u=U+d,\qquad x=sU+c,\qquad g=hU^2+lU+r,\qquad R=g.
$$
Impose **four equations** in $c,d,l,r$ independent of $t,\xi$,
$$
               l+H(c+sd)=0,\qquad [U^i]C(g,u,x)=0\quad(i=1,3,5).       \tag{2}
$$
Then with $V=U^2$,
$$
 \begin{aligned}
 D&=h+Hs,\qquad E=r+Hcd+\xi,\qquad B(g,u,x)=D V+E,\\
 C(g,u,x)&=P(V),\qquad \mathcal A(V)=P(V)+t(DV+E)^2,\\
 G_*&=A T^6+k(DV+E)T^3+P(V).
 \end{aligned}                                                         \tag{3}
$$
In particular $G_*=0$ is a family of genus-four curves over the reflection parameters. This time the motion of the line allows two parameters at **fixed** $z$. The odd coefficient conditions ensure that the lift to the whole pencil holds exactly.

Here and below take either of the following charts. The last column is the determinant for (2), in the orders displayed.

| prime | $(z,s,h)$ | $(c,d,l,r)$ | determinant |
|---:|---:|---:|---:|
| 31 | $(3,1,1)$ | $(27,9,29,1)$ | 17 |
| 67 | $(3,1,2)$ | $(17,58,28,18)$ | 3 |

Use the algebraic lift of the given point at the indicated integer parameters and the component through that lift. Indeed the invertible derivative gives such a lift by Hensel's lemma and isolation, and the map to $s,h,z$ is étale there. Denote the function field of the component over $\mathbb C$ by $L$. One may adjoin $\sqrt w$ when using the pairs. Differentiate in $s,h,z$ on this finite extension by separability.

Write
$$
 \mathcal J(U)=\frac{\partial (u,x,g)}{\partial (U,s,h)}
                     =U^3+j_2 U^2+j_1 U+j_0,\qquad f(V)=V+j_1 .
$$
The leading coefficient follows by subtracting $s$ and $g_U$ times the first row from the other two rows. In particular the spatial projection is dominant and generically finite. The reflection sum of $\mathcal J\,dU$ is exactly $f(V)\,dV$. The two reductions of $\mathcal J$ are
$$
             U^3+11U^2+17U+28,\qquad U^3+17U^2+20U+20.
$$

## Two equivalent tests

One can first work on $G_*=0$, over $L$. Take the derivative at $\xi=0$ of the top form
$$
       \boxed{\quad
       \frac{ds\wedge dh\wedge dz}{\sqrt w}\wedge
                                \frac{f(V)\,dV}{(G_*)_T}.
       \quad}                                                          \tag{4}
$$
Use any lift of the derivative, for instance at fixed $V,s,h,z$ with $T$ differentiated implicitly. The test is **field exactness of this derivative**, on the whole four-dimensional field.

Here is a scalar version in the pencil variable $t$. For a cubic $a_3 V^3+a_2 V^2+a_1 V+a_0$ and two linear polynomials $e+dV$, $p+rV$, use
$$
 \begin{aligned}
 (H_2,H_1,H_0)&=(a_2^2-3a_3a_1,\ a_2a_1-9a_3a_0,\ a_1^2-3a_2a_0),\\
 \mathcal K(\mathcal A,e+dV,p+rV)
        &=2H_2 e p-H_1(d p+e r)+2H_0 d r .
 \end{aligned}
$$
Apply this to (3), and set
$$
 \begin{aligned}
        \delta_*&=\operatorname{disc}_V\mathcal A,\quad
        K_*=\mathcal K(\mathcal A,E+D V,f),\\
        Z_*&=w^3 t^2(1+4At/k^2)\delta_*^5.
 \end{aligned}
$$
Here $\delta_*$ is cubic in $t$, and $K_*$ has degree at most one. For the latter bound the quadratic contribution of the square $(DV+E)^2$ vanishes by substitution. The equation, with dots denoting $\partial_\xi$ and **everything evaluated at zero** after differentiation, is
$$
 \boxed{\displaystyle
 \sum_{i=s,h,z,t}\left(\partial_i a_i-\frac{\partial_i Z_*}{6 Z_*}a_i\right)
                     =\dot K_*-\frac{5K_*}{6}\frac{\dot\delta_*}{\delta_*}.}       \tag{5}
$$
Use arbitrary rational $a_i$ in $L(t)$, or any finite extension by normalized trace. In particular $\sqrt w$ is unnecessary for (5). This is the exactness test for the derivative of $K_*\,ds\wedge dh\wedge dz\wedge dt/Z_*^{1/6}$. The cover has degree six by the simple branch at $-k^2/(4A)$. Projecting the primitive to this sixth-root character gives exactly (5).

**Claim.** Each test is equivalent to the existence of the [protected certificate](../../data/cyclic-triple-residual/instance.rec). In particular one can use a single indicated component for (5). Through the [fixed wave equivalence](cyclic-prym-wave.md#the-moving-term) this includes all seven third-order adjoints and arbitrary moving terms. The new calculation uses the complementary character and the label $T^3y^3$ to detect the same support. It does not equate the two relative connections over the same base.

### The three shapes

Write $g_i=[v^i]P(v-E/D)$, $d_*=g_0/g_1$ and $e_*^6=g_0/A$. Rescale by $V=-E/D+d_* v$, $T=e_* T'$. Dividing $G_*$ by $g_0$ gives the normalized curve in the [finite traces](cyclic-prym-traces.md#setting-and-result) with
$$
      \ell^2=\frac{k^2D^2 g_0}{A g_1^2},\qquad
      m=\frac{g_2 g_0}{g_1^2},\qquad
      n_*=\frac{g_3 g_0^2}{g_1^3}.
$$
The determinants of the logarithmic derivatives of these three functions in $s,h,z$ are $20,37$ in the two reductions. Thus the shapes are independent and all the generic curve and incidence assertions apply. The replay also checks that $t(1+4At/k^2)\delta_*$ has degree five and simple roots.

In the finite traces use $p=m+\ell^2 A t/k^2$, and the linear numerator $f(-E/D)+d_*v$. With the differential and scaling factors as in [the pair calculation](cyclic-prym-pairs.md#normalizing-the-curve-and-canceling-the-square-root), (4) gives the form preceding (5) up to a fixed nonzero scalar. In detail for the constant numerator use
$$
            kD\big(9g_0 g_3-g_1 (g_2+tD^2)\big).
$$
For the numerator $V+E/D$ use $2kD\big(g_1^2-3g_0(g_2+tD^2)\big)$, by the coefficient $2(1-3p)$ of the linear term in the finite trace. These are $k$ times the corresponding polarized expressions, either by substitution or by translating the cubic. Replace the pencil variable there by $t/k^2$ and include the factor $1/\sqrt w$. The inverse composition has multiplier six before normalizing the nonzero constants. These identities persist during the $\xi$ variation. Hence pullback and trace in both directions give equivalence after differentiation, since changing a lift adds an exact form by Cartan's formula.

The proper curve of $Z_*^{1/6}$ in $t$ has five branch points of weights $2,1,5,5,5$ and no ramification at infinity. In either primitive character its first cohomology has dimension three. For example in the character of $dt/Z_*^{1/6}$ holomorphic forms have polynomial numerators of degree at most one by local orders. In the opposite character use $dt/(w^3 t^4(1+4At/k^2)^5\delta_*)^{1/6}$ with constant numerator, giving the third dimension. This is the rank before allowing moving points.

## Why the derivative is faithful

We give the argument since a trace from a dominant family alone could kill the desired character. The key is to move **the fourfold** in the direction $k T^3 y^3$ after constructing the reflection. This varies $E$ by translation. It leaves the equations for the motion of the lines unchanged.

Let $X_\xi=(F_\xi=0)$, smooth for $\xi$ near zero, and $\Omega_\xi$ its simple residue volume. On the dense charts use the following correspondence $\Gamma_\xi$ from $X_\xi$ to the fourfold with curve equation $G_*=0$ over $L(\sqrt w)$.

1. Take the [pair incidence](cyclic-prym-pairs.md#a-varying-pair) for $G=0$, with $j+1/j=z$ and $j-1/j=\sqrt w$. In the notation of that calculation $M$ changes by $k\xi T^3$ on $y=1$. The trace of the volume is
   $$
          \mathrm{const}\ \frac{du\wedge dx\wedge dR\wedge dz}{\sqrt w\,G_T}.
   $$
   Indeed the original two cubics $u_0^3,w_0^3$ have product $R^3$. After substituting $w_0^3=R^3/u_0^3$, use the indicated quadratic factor of the quartic on $G=0$ and all three cube roots. The two-root derivative identity there gives $1/(jG_j)$, then $dj/j=dz/\sqrt w$ and one changes the normal to $T$. The Jacobian in $u_0,w_0$ uses $d(u_0^3)\wedge dR/(3u_0^3)$. These give a constant independent of $\xi$.
2. Pull back by the reflection chart before dividing by $U\mapsto-U$. Trace down by $V=U^2$. Since $(G_*)_T$ depends only on $V$ and the other fixed coordinates, the result is (4) times that same nonzero constant, up to orientation.

All maps used for these operations are generically finite. For the pair one can recover $j$ from a second root and the first root, and for the spatial substitution use the monic cubic Jacobian. The double cover by $U$ is finite. The finite étale calculations work at $\xi=0$ as well as at a general $\xi$. More explicitly, the quartic is generically separable at zero, also seen by setting $u=x=T=0$, $R=1$ in its coefficients to get the polynomial $a^4+a^2+1$ in $a=u_0^3$. For a nonzero generic $R$, distinct roots in the two quadratics force their generic separation on the pair incidence. The two factors have different constant terms, and a repeated root or a common root is excluded generically by the same quartic separability. A generic pair has $j\ne\pm1$, since at $j=\pm1$ the sum of pair roots would require the linear and cubic coefficients of the quartic to agree up to the corresponding scaling, while here the linear coefficient vanishes and the cubic coefficient is generically nonzero. The spatial map does not depend on $\xi$ and adjoining $T$ uses a generically separable equation. Thus these pullbacks and traces and their reverses can be differentiated as identities of finite separable algebras at the central generic points. All components over those points are included.

The following argument uses ordinary geometric traces, with no normalization of $\Gamma_\xi$ by any of the displayed constants. On a smooth projective model of its target the trace $\Gamma_\xi\Omega_\xi$ is holomorphic. To see this, take closures and resolve the correspondence. Pullbacks are holomorphic and a trace of a regular top form is regular at each divisorial valuation of the smooth target, by the local trace rule in a parameter at the divisor. The result is nonzero by (4). The transpose returns a holomorphic volume on $X_\xi$, so
$$
                  \Gamma_\xi^{\,t}\Gamma_\xi\Omega_\xi
                         =c(\xi)\Omega_\xi .
$$
On each smooth fiber $c(\xi)$ is strictly positive by adjunction of pullback and trace for the Hermitian integrals of holomorphic top forms. Indeed the integral after moving one correspondence to the other side is the squared norm of $\Gamma_\xi\Omega_\xi$. The scalar is rational in the deformation parameter, by the field formulas, or holomorphic locally on the open where the finite calculations apply. A holomorphic function with real values is constant. In particular the coefficient has zero derivative. This argument needs no smooth projective family of the target compactifications.

Differentiate the identity in field cohomology at zero. On a finite incidence extend derivations by separability. Ordinary trace commutes with a common lift, and the difference between two lifts acts by a Lie derivative on a top form, hence by an exact form. Consequently the same transpose composition on the derivative class multiplies it by a nonzero constant. This class is the double-pole residue with numerator $-k T^3 y^3$, by differentiation of the ambient rational form. Thus (4) gives the test for that label in both directions. The numerator is in the 41-label sign, with exponent three of $T$ and odd spatial parity. The [fixed-member theorem](cyclic-prym-fixed.md#labels-and-consequences) proves the claim.

## Replay and next step

~~~sh
d=research/cyclic-triple-residual
for t in traces pairs wave wave_affine wave_reciprocal wave_reflection; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy, NumPy, PyYAML and python-flint 0.9. The [reflection replay](cyclic_prym_wave_reflection.py) checks the given seeds, implicit derivatives, shape ranks and a [direct trace on the two wave covers](cyclic-prym-wave-reflection-trace.md). At level one the 24 positions have invertible motion in $t$ and invertible Jacobian to $u,x$ at fixed $t,z$, in the sense that the two relevant elements are units in the finite algebra. Expect trace and target $24,4$ and $27,38$. The transfer, positivity and exactness arguments are for mathematical review.

The cubic $\mathcal A$ varies by adding $t$ times a **fixed square**. The protected velocity is translation in its linear factor. One can try to construct a primitive of (5) using poles moving on this five-point cover. The construction also permits combining the reflection with another motion before tracing back. The trace identities do not themselves solve (5).

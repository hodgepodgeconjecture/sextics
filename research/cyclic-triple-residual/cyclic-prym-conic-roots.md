# Two elliptic tails and a two-form at the common root

**Construction for review on the fixed complex sextic.** The [conic correspondence](cyclic-prym-conic-marks.md) has another smoothing chart. The two branch values approach **different** fixed points of the cubic rotation. Two entire elliptic lines can appear over them, both covering $X$ as the parameter varies. Thus counts through a general point of $X$ cannot simply discard degenerations at fixed marks.

We compute the leading three-form and both leading relative two-forms of this family. One rational two-form $\chi$ on the threefold of pairs determines them all. It is a contraction by the difference of the two line directions. Summing over all 119 choices of the second line gives a two-form on a **single** marked line space. Its derivatives for the three quadratics are independent even after this trace.

The traced forms are meromorphic and need a closedness correction. This is a trace to the frame, a step before the physical trace needed for support. No protected period or [certificate](../../data/cyclic-triple-residual/instance.rec) is claimed. The [replay](cyclic_prym_conic_roots.py) uses the [root normalization](cyclic-prym-root-lines.md), the [difference field](cyclic-prym-root-pair.md) and two of the [simultaneous lines](cyclic-prym-simultaneous.md#rank-at-the-common-root). Prepared with OpenAI Codex assistance.

## Smoothing two marked lines

Use the spatial coordinates $(u,v,x,y,w)$, $G=Z^2+LZ+M$ and $X$ given by $Z=T^3$ in $G=0$ as in the [conic notation](cyclic-prym-conic-marks.md#a-fourfold-of-conics). On the cone $M(b)=0$ take two of the 120 different weighted lines through the general point $(b,0)$, writing
$$
              G(b+z d_i,z+C_i z^3)=0,\qquad i=1,2 .
$$
Take $b_v=1$. With $q$ an additional parameter use
$$
 \begin{aligned}
                 z t &= q,\\
  \mathbf h &=b+z d_1+t d_2,\qquad
  \mathbf Z=z+C_1 z^3+t+C_2 t^3,\qquad
                      G(\mathbf h,\mathbf Z)=0.                      \tag{1}
 \end{aligned}
$$
Here $b,d_i,C_i$ move, including the coordinate of $b$ determined by $M=0$ on the central fiber. Use the constant coefficient and the coefficients of the six positive pure powers of $z$ and then $t$ modulo $zt=q$. At $q=0$ these are just the two sets of line equations with the common constant. Thus a unit direction minor on each and smoothness in the remaining $b$ coordinate give three spatial parameters and $q$ as local coordinates. This is a genuine smoothing.

Use $z=1/s$ and scale the spatial vector by $s$. For $q\ne0$ the resulting data for the conic correspondence are
$$
          h=d_1+s b+q s^2 d_2,\qquad
          Z=A(s^2),\qquad A(r)=C_1+r+q r^2+q^3 C_2 r^3 .             \tag{2}
$$
This is a slice by the two scalings. More explicitly a common spatial scaling $\lambda$ and substitution $s\mapsto\rho s$ act on the nonzero middle spatial $v$ coefficient by $\lambda\rho$ and on the nonzero $r$ coefficient by $\lambda^3\rho^2$. Setting both to one leaves no ambiguity. Use the open with the next coefficient $q$ also nonzero.

Adjoin $\epsilon^3=q$. With $R=q s^2,\ Y=\epsilon T$ the target of the double cover is
$$
               Y^3=R+R^2+q(C_1+C_2 R^3).                             \tag{3}
$$
This elliptic curve remains smooth at zero, with fixed points over $0,-1,\infty$. As before identify it equivariantly with a fixed $E$ by matching roots and scaling. This identification is étale locally available even at zero. The two marks at $0,\infty$ approach the distinct fixed points over those values. Use coordinates $Y/R,1/R$ at infinity.

To see the tails, keep $s$ fixed while $q$ goes to zero. We obtain the elliptic line
$$
                  (d_1+s b,T),\qquad T^3=C_1+s^2
$$
over the first fixed elliptic point. Keep $s'=1/(qs)$ fixed instead and scale by $1/(qs^2)$. This gives the same formula with $d_2,C_2$ over the second point. Each is a degree-three curve on $X$. More formally the two charts give points of the specialized graph cycle by closure. At their general points the global family of curves is obtained from (2) in the corresponding coordinates, with a smooth limit. The two copies exhaust the $X$ degree six, so both occur with multiplicity one. Over a general $E$ point the spatial image tends to $b$ with $T=0$ in projective coordinates, by dividing (2) by $s$ with $q s^2$ fixed. Each line evaluation with its three parameters is dominant on $X$ by the [frame product](cyclic-prym-frame-product.md#a-normalized-frame) and dominance over the marked-line space. The latter follows from the finite étale open and transitivity of the [root incidence](cyclic-prym-root-lines.md#passage-to-geometric-monodromy). In particular the boundary curves can contribute to numerical degrees. Each whole limiting elliptic line is invariant under rotation of $T$ and gives zero on the nontrivial character as a vertical correspondence, in agreement with the [compact endpoint calculation](cyclic-prym-conic-collision.md#the-only-correction-needed-at-an-endpoint).

## Leading forms on the pair

On the cone use $dM\wedge\nu=d^5b$ for the residue convention, $\mathcal E$ for Euler, $\mu=\iota_{\mathcal E}\nu$ and $D b=d_1-d_2$. Take $H=uw,vx,vy$, or a constant combination. The following two-form and function have scaling weight zero and may be used on $b_v=1$,
$$
      \chi=\frac{H(b)}{C_1^{1/3}}\,\iota_D\mu,\qquad
                       \lambda=(C_2/C_1)^{1/3}.                      \tag{4}
$$
Indeed $\mu$ has weight $-1$, $D$ has weight $-3$ as a derivation and $C_i$ has weight $-6$. Choose roots consistently with the two marks. Write $\Psi_H$ for the compact three-form of [equation (2) of the conic calculation](cyclic-prym-conic-marks.md#a-compact-three-form-and-its-pointwise-calculation).

Use local additive elliptic coordinates $\xi,\zeta$ centered at the two limits, scaled so
$$
       \xi=\epsilon C_1^{1/3}+O(\epsilon^4),\qquad
       \zeta=\epsilon C_2^{1/3}+O(\epsilon^4).
$$
Here the coefficients can be evaluated at $q=0$. In fact the invariant form is $\kappa\, dR/Y^2$ on (3). At zero $\kappa$ is a nonzero constant after choosing the frame, since the cubic at zero is fixed. The relative form is $3\kappa\, dY$ at the limiting root and $-3\kappa\, d(Y/R)$ in the other chart. The parameter dependence in the frame is through $q$, and the primitives at a fixed point have powers congruent to one modulo three by rotation. This gives the asserted orders, taking the sign change in the second coordinate. Only the differentials are needed in the interior.

With one constant normalization of $\Psi_H$ we obtain
$$
     \boxed{\qquad
                  \Psi_H=d(\xi\chi)+
                     O(\xi^3)d\xi\wedge\Omega_b^2+O(\xi^4)\Omega_b^3 .
                  \qquad}                                          \tag{5}
$$
Here $\Omega_b^i$ denotes the differentials in the three free spatial parameters. Use their product chart to extend forms at $\xi=0$ for this expansion. On the chart of the blown-up mark base $\zeta/\xi=\lambda+O(\xi^3)$, take a general limiting surface with $\lambda$ fixed. The leading relative forms for the two choices of endpoint are
$$
  \boxed{\qquad
   \left.\frac{\Psi_H\wedge d\xi}{d\xi\wedge d\zeta}\right|_{\xi=0}
                           =-\frac{d\chi}{d\lambda},\qquad
   \left.\frac{\Psi_H\wedge d\zeta}{d\xi\wedge d\zeta}\right|_{\xi=0}
                           =\chi-\lambda\frac{d\chi}{d\lambda}.
          \qquad}                                                   \tag{6}
$$
This is an identity at the generic point of the component. Division in the right sides means writing $d\chi=d\lambda\wedge\beta$ and using $\beta$ relative to $\lambda$. The formulas follow by expansion in $d\xi,d(\zeta/\xi)$ in (5). They give rational differentials, with no assertion of regular extension over the remaining boundary of the limiting surfaces.

### Calculation of the normal coefficient

For any triple of parameter derivatives put
$$
  P(s)=\frac{\det[h,h_s,\partial_1 h,\partial_2 h,\partial_3 h]}
                  {2 Z+L(h)}=p_0+p_1 s+p_2 s^2 .
$$
Use the first two derivatives along $q=0$ and the third in $q$. The polynomial assertion is [the conic determinant formula](cyclic-prym-conic-marks.md#a-compact-three-form-and-its-pointwise-calculation), dropping the constant seven. Its coefficients stay regular at $q=0$ at a general pair, by division at three distinct finite values where the limiting denominator is a unit. At $q=0$ its degree is at most one, since the columns after the first two have degrees at most $1,1,2$ and the first pair reduces to $d_1,b$. Comparing degree four before division gives
$$
      p_1(0)=\frac{\det[d_1,b,\partial_1 b,\partial_2 b,d_2]}{L(b)}
                       =(\iota_D\mu)(\partial_1,\partial_2).          \tag{7}
$$
For the sign, $dM_b(d_1)=-L(b)$ and one can replace the last column by $d_2-d_1$.

Write $H(h)=\sum_{j=0}^4 h_j s^j$ and $I_m=\sum_{A(r)=0}r^m/A'(r)^2$. The conic residue sum with the common invariant-differential factor omitted is
$$
 \tfrac12\big((h_1p_0+h_0p_1)I_0+
       (h_3p_0+h_2p_1+h_1p_2)I_1+(h_4p_1+h_3p_2)I_2\big).
$$
Indeed sum over both square roots using $Z'=2s A'(s^2)$. The moments $I_0,qI_1,q^2I_2$ tend to $2,-1,2$ respectively. They are the corresponding moments in $R$ for (3). The two bounded roots tend to $0,-1$, and for the third root use the inverse chart. Its extra contribution in degree two is one since the derivatives of the binary cubic in opposite charts at a root differ by $-R$. Now $h_2\to H(b)$, $h_3=O(q)$, $h_4=O(q^2)$ and $p_2=O(q)$. The only polar coefficient is therefore $-H(b)p_1(0)/(2q)$.

The omitted factor for the $s^2$ coordinate is $\kappa\epsilon$ by (3). Restoring it and using $dq=3\epsilon^2 d\epsilon$ gives, up to a common nonzero constant, the normal part $d\epsilon\wedge H(b)\iota_D\mu$ at zero. For three spatial derivatives all $p_j$ are regular, and $p_1,p_2$ vanish at zero by the line determinant calculation. Thus the tangential coefficients start at order $\epsilon$. Higher orders in the normal part differ by multiples of three. Holomorphic forms on a smooth projective model are closed, so the first tangential coefficient is the spatial derivative of the leading normal coefficient. Changing to $\xi$ proves (5).

## Trace and the remaining differential

Use [zero divergence of the difference](cyclic-prym-root-pair.md#divergence-at-the-root) on the cone. We get
$$
       d\chi=\frac{\mu}{C_1^{1/3}}\left(
                 DH-\tfrac13 H D\log C_1\right).
$$
In particular $\chi-\lambda d\chi/d\lambda$ is $-\lambda^2 d(\chi/\lambda)/d\lambda$ on the relative surface. Over a fixed first line and its root scale, sum the choice of second line over all the other 119 branches. On adjoining further phases use normalized trace for those choices. With $\bar d=\frac1{120}\sum_{i=1}^{120}d_i$ and $V b=d_1-\bar d$,
$$
 \begin{aligned}
   \operatorname{Tr}\chi &=120\,H C_1^{-1/3}\,\iota_V\mu,\\
   d\operatorname{Tr}\chi &=120\,C_1^{-1/3}
                 (V H-\tfrac13 H V\log C_1)\mu .                      \tag{8}
 \end{aligned}
$$
The factor 120 includes the zero summand for the identical line. In the first equation tracing can be done at fixed first-line data since (4) does not require a second phase. Differentiation commutes with this finite trace. Each row of (8), as a map from the three quadratics over the constants, is **injective** by the test below. These are potentially useful meromorphic terms for a correction on a single frame. A common weight on the second lines sees precisely the mean-subtracted field $V$. In particular the second row is an exact three-form and is **not** a nonzero compact period.

Here is a way to separate the two tasks in a construction with this first row. Keep only its field direction but allow multiplication on an arbitrary finite cover. For $H\ne0$,
$$
          d(f\operatorname{Tr}\chi)=0
             \quad\Longleftrightarrow\quad V(f H C_1^{-1/3})=0        \tag{9}
$$
for a homogeneous degree-zero $f$. This follows by the same divergence calculation. In searching for such a nonzero closed multiple, some positive power of the desired first integral may be sought **on the single marked line field**. More precisely, existence of a closed multiple over a finite extension is equivalent to existence of a nonzero rational first integral of $V$ of weight $4n$ there for some $n>0$. Take the field norm of $f H C_1^{-1/3}$, using the free scaling variable on the cone and including the cubic root in the extension. Derivations extend uniquely, so the norm remains a first integral. Conversely take an $n$th root and divide by $H C_1^{-1/3}$. This does not test holomorphicity or a period. A holomorphic multiple pairing against the [frame volume times the middle quadratic coefficient](cyclic-prym-frame-product.md#a-normalized-frame) after wedging with a holomorphic one-form suffices by the [wedge criterion](cyclic-prym-wedge.md). More general corrections can change the direction.

## Two exact checks

Use the following pair modulo 13 in spatial order $u,v,x,y,w$ with $G$ as above, without clearing seven,
$$
   b=(1,1,4,11,4),\qquad
   (d_1,C_1)=((5,4,1,6,1),1),\qquad (d_2,C_2)=((1,9,3,3,9),3).
$$
Use columns $b,d_1,C_1,d_2,C_2,q$ in (1). The minor omitting $b_u,b_v,b_x,b_y,q$ is 6 and the twelve direction columns against the nonconstant coefficients give determinant 2. Each line has simple zeros of $2Z+L$ disjoint from those of $Z$, and the spatial columns are independent. Thus the open conditions of the conic computation hold generically in (2). Indeed each line contributes three simple zeros of $2Z+L$ in its finite $s$ or $s'$ chart, with none at the corresponding endpoint, and their neighborhoods are disjoint in the smoothing. For $Z$ use (3) with $q C_1,q C_2$ nonzero and squarefree cubic. The endpoint determinants with first column $d_i$ followed by its four derivatives in $b_u,b_x,b_y,q$ are $9,11$. This tests the two projective spatial evaluations directly. The $T$ values and spatial projection derivatives in the $T$ slot are units there.

We have $D\log C_1,D\log C_2=1,12$ in order, so $\lambda$ moves. To compute these derivatives on the chart subtract the radial part $D b_v\cdot b$ from $D b$, differentiating $C_i$ with scaling weight $-6$ for the removed part. For the three quadratics $uw,vx,vy$ the rows of $DH-\tfrac13 H D\log C_i$ are
$$
                 (11,5),\qquad (7,1),\qquad (5,8).
$$
The replay also verifies (7) for all three pairs of spatial parameters, giving linear coefficients $11,6,10$ in lexicographic order. Thus (6) gives nonzero relative forms for $vx$, and both marks vary independently on the smoothed chart. Combined with the endpoint determinants this gives another positive [full degree-four return](cyclic-prym-conic-marks.md#the-full-return-on-the-sextic).

For (8) use the [separating fiber](cyclic-prym-root-lines.md#four-exact-fibers) at $b=(12,1,8,12,1)$ modulo 13. The mean vector is $(2,8,4,5,1)$, verified by both multiplication matrices and the coefficient formula for trace. Indeed in the separable algebra of a monic degree-120 polynomial $F$ in the line coordinate $C$, the trace of $a$ is $[C^{119}]\, (aF'\bmod F)$ by interpolation. Compute $V\log C$ in the same algebra by differentiating the six line equations, verifying the solution by substitution. The coefficients of $1,C,C^2$ in the remainders of $V H-\tfrac13 H V\log C$ are
$$
                   \begin{pmatrix}4&4&0\\6&5&4\\2&11&4\end{pmatrix},
                          \qquad\det=9 .
$$
For the first check the unit minor gives an algebraic lift by fixing integral free coordinates and solving at $q=0$, followed by the smooth chart with $q$ free. For the second use the finite étale open from the root calculation. The coordinates in the power basis and the displayed linear system specialize there with unit denominators. Thus the minor persists over the generic field in characteristic zero. The 120 values are conjugate over the cone by transitivity, so a constant relation on one marked line would hold in this entire algebra after extending the constants. This proves the injectivity assertion.

### Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_conic_roots.py
~~~

Use Python 3.10 or later, NumPy, PyYAML, SymPy and python-flint 0.9.0. Expect direction minor 2, endpoints $9,11$ and trace minor 9. The smoothing, leading-form calculation and compact implications are mathematical arguments for review.

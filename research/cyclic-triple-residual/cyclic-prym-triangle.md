# A triangle with eight moving coefficients

**Equivalent tests for review.** In the chart $uw=1$ the protected numerator contributes just $x^3$ to the volume. A genus-nine curve gives a rank-eight system. We obtain short annihilators by freeing the coefficient of $aT^3$ and then eliminating its mixed derivatives. This gives two quadratics and four cubics on three variables. The unrestricted adjoint equation (7) includes a polynomial rule for moving points. The [original wave equation (8)](cyclic-prym-wave.md#the-moving-term) is equivalent through the common certificate problem.

There is also a direct construction rule (9). One can match **eight coefficients before reduction**, with the source in just one position. Eight explicitly moving points with exact weights absorb the entire compact connection image. Two sheets give a supply of solutions for other densities via a first-order equation. The missing step is to realize the protected density. This note and the [replay](cyclic_prym_triangle.py) were prepared with OpenAI Codex assistance.

## Shape variables

Write the six coordinates as $u,v,T,x,y,w$ in record order. Use a finite cover to put $uw=1$ and set
$$
\begin{aligned}
 k&=5/7,\quad a=u^3,\quad r=k(y+vxy),\quad s=kvxy,\\
 e&=v^6+x^6+y^6+k(xy+vy^3),\\
 F&=T^6+(ka+r)T^3+a^2+sa+e+d/a^2,\qquad d=1 .                       \tag{1}
\end{aligned}
$$
We sometimes vary $d$ before restriction. Put $K=\overline{\mathbb C(r,s,e)}$, with volume $\Omega=dr\wedge ds\wedge de$. Use $R,S,Z,D$ for the derivatives in $r,s,d,e$ respectively, and $b=(r-s)/k$, $c=s/k$. Recover $y=b,\ x=c/(vb)$ and take a root $v$ of the equation for $e$. At fixed $b,c$, this is a nonconstant Laurent polynomial in $v$, with derivative $e_v$. Thus the base change is generically finite. Take
$$
 \rho=\frac{x^3}{k^2 v b\,e_v}=D\left(-\frac{c^3}{3 k^2 b^4 v^3}\right),
 \qquad
 \phi=\operatorname{Res}_{F=0}\frac{da\wedge dT}{F^2}.                       \tag{2}
$$

The test is rational exactness of $\rho\Omega\wedge\phi$ on the curve field over $K$, with absolute differentials over the constants. Indeed with common scale $q$ write the original $u,w$ as $q a^{1/3},q a^{-1/3}$. Their Jacobian contributes $2q/(3a)$ up to orientation. The source $a x^3$ on the slice cancels the $1/a$ and $x^3\,dy\wedge dx\wedge dv=\rho\Omega$. The homogeneous form on the cone has the extra factor $dq/q$, or one can contract with the Euler field before taking residue. In the chart with $F_T\ne0$, taking the double-pole residue differentiates the Jacobian $1/F_T$ once in $F$ with $a$ and the shapes fixed. Thus this relative residue gives the absolute one up to a common sign. This uses the [field exactness criterion](../../docs/01-certificates.md) as in the [pair calculation](cyclic-prym-pairs.md). Only finite extensions are needed in any formula and normalized trace reflects exactness.

## Two bases for the same eight classes

Use the eigenspace for pullback by $T\mapsto\zeta T$ with eigenvalue $\zeta$, a primitive cube root. Write $w_0=T^3$ and use log volume $d\log a\wedge d\log T$. A pair $(i,j)$ denotes $a^i T w_0^j$. At pole order $h$ use
$$
      V_h=\{(i,j):0\le j<2h,\ -2h+j+1\le i\le 2h-j-1\}.
$$
The denominator is $F^h$. For a numerator $N$ from $V_{h-1}$ the two gradient rows are
$$
       F\theta N-(h-1)N\theta F,\qquad
             \theta=a\partial_a,\ T\partial_T .                               \tag{3}
$$
With coefficients on the left, the following are bases after residue, in the second case using the jets of $\phi$.
$$
\begin{aligned}
 \mathcal B &=\big((1,2)+(2/k)(2,1),\ (1,1),\ (0,1),\ (-1,1),\\
             &\hspace{42mm} (2,0),\ (1,0),\ (0,0),\ (-1,0)\big)
                        \qquad (h=2),\\
 \mathcal J &= (1,D,S,R,D^2,SD,S^2,RD) .                                      \tag{4}
\end{aligned}
$$
Here $(2/k)(2,1)$ denotes scalar multiplication. In $\mathcal B$ the source is $\rho$ times the sixth vector. One may convert by multiplying up to $h=4$, adjoining the rows (3), and solving. A word of length $m$ in $\mathcal J$ has numerator
$(-1)^m(m+1)!\,aT\,w_0^{\#R}a^{\#S}F^{2-m}$ there.

Here are details justifying the pole bounds and rank.

* On the torus the quotient by the rotation is a double cover of the $a$-line. Its discriminant $(ka+r)^2-4(a^2+sa+e+d/a^2)$ has four simple zeros, so the compact quotient has genus one. The function $w_0$ has four simple zeros and four simple poles, the latter above zero and infinity. Simplicity follows generically by varying $e$, using $d\ne0,\ k^2\ne4$ and the distinct zeros of the constant term away from $ka+r=0$. Taking its cube root gives genus nine. All removed points are fixed, hence the desired character of the open curve is compact and has dimension eight by conjugation and the invariant dimension two. Residue from degree two of the torus complement is an isomorphism here by the Gysin sequence, since the rotation acts trivially on torus cohomology.
* To see the finite filtration calculation, pull back by $a=U^3,\ T=V^2/U$. Then $a^2 F$ becomes
$$
 U^{12}+V^{12}+kU^6V^6+rU^3V^6+sU^9+eU^6+d .
$$
  Homogenize on the plane. The curve is smooth on the torus by the preceding calculation and meets the coordinate triangle transversely away from its corners. On its affine complement in the plane use logarithmic forms along the triangle. They compute the open torus complement by logarithmic comparison and affineness, and the logarithmic cotangent bundle is trivial in the two log coordinates. Taking invariants of the degree-six torus cover and then the requested character is exact. At pole order $h$, invariant polynomials of degree at most $12h$ divided by $(a^2F)^h$ give precisely the pairs above after this character projection. Indeed the plane exponents are $3i-(3j+1)+6h,\ 2(3j+1)$, with sum at most $12h$. This identifies the full calculation with the union of the filtered ones.
* No higher-order primitive adds relations at $h\ge2$. In the graded ring of numerators (before the two projections), the homogenizations of $F,\theta_aF,\theta_TF$, each including the factor $a^2$, are a regular sequence. They have no projective common zero by smoothness and boundary transversality, using the invertible change of log coordinates modulo $F$. One can work in the polynomial ring in three homogeneous variables and take graded pieces of degree divisible by twelve. If the two inputs of a divergence have maximum pole $m\ge h$ and its pole $m+1$ cancels, their top numerators modulo $F$ are a multiple of $(\theta_T F,-\theta_a F)$ by regularity. Subtract a curl $(\theta_T f,-\theta_a f)$ with $f$ at pole $m-1$, using the factor $-1/(m-1)$ in its numerator. This lowers $m$ and one can project $f$ to the desired character. Thus (3) suffices.
* In particular the filtered quotient has dimension eight for $h\ge2$. Indeed the associated graded dimensions at positive levels are $|V_h|-3|V_{h-1}|+3|V_{h-2}|-|V_{h-3}|$ by the same regular sequence, with nonpositive entries zero. At level one there are no gradients from level zero in this character. Since $|V_h|=4h^2$, the dimensions are $4,4,0,\ldots$. The [replay](cyclic_prym_triangle.py) adjoins each proposed basis to (3), obtaining full ranks 16 and 64 at $(r,s,d,e)=(2,3,1,7)$ modulo 1009. The nonzero minors give the generic assertions at $d=1$ in characteristic zero.

## Free one more coefficient

Let $I,J,H$ differentiate in the coefficients of $a^2,T^6,aT^3$, evaluated at $1,1,k$. Keep $d$ free for now. Scaling $a$, scaling $T$, and joint homogeneity give on $\phi$
$$
 2I+sS-2dZ+kH+1=0,\qquad 2J+rR+kH+1/3=0,
 \qquad E=rR+sS+4dZ+2eD+8/3=0 .
$$
For the last identity the weights of $a,T,F$ are $1,1/3,2$. Products with equal monomials and equal numbers of differentiations agree. In particular $ID=S^2,\ JD=R^2,\ HD=RS,\ IZ=D^2,\ HR=JS,\ HS=IR$. Differentiate the Euler identities to write $Hi\phi=O_i\phi$ for $i=R,S,Z,D$, where
$$
 \begin{pmatrix}2&k\\ k&2\end{pmatrix}
 \binom{O_R}{O_S}=
 \binom{-(rR+1/3)S}{(-sS+2dZ-1)R},\qquad
 kO_Z=-sSZ+2dZ^2+Z-2D^2,\qquad O_D=RS.
$$
We get the following annihilators besides $E$.
$$
\begin{array}{ll}
 2R^2+kRS+rRD+D/3,& kRS+2S^2+sSD-2dZD+D,\\
 S^2 Z-D^3,& Z O_R-R O_Z,\\
 Z O_S-S O_Z,& (2dZ-sS)O_Z-2D O_D-kR^2D .
\end{array}                                                                   \tag{5}
$$
The two quadratics use $D$ on the first two Euler rows. For the last cubic differentiate $kHZ\phi=(-sSZ+2dZ^2+Z-2D^2)\phi$ in $k$. The extra $HZ$ on the left cancels against the term from $Z$ on the right. Use $H^2Z=R^2D$. All these products are compositions, including the action on variable coefficients.

To get six operators $P_i$ in $R,S,D$ only, expand (5) with coefficients on the left. Put $Z$ last in each word and replace $Z^m$ by the falling product $P(P-1)\cdots(P-m+1)$ with
$$
                   P=-(rR+sS+2eD+8/3)/4 .
$$
Evaluate the left coefficients at $d=1$. This uses $dZ\phi=P\phi$ and $[dZ,P]=0$. These six operators generate the full annihilator as a left ideal over $K$. Indeed the symbols of $E$ and (5) with their monomial multiples have quotient dimensions $3,4,0$ in degrees $1,2,3$ at the modular sample. Eliminating the symbol of $Z$ gives exactly the restricted symbols. Thus order three reduces to order two, and at most $1+3+4$ classes remain. The jet basis proves equality. This argument uses only lower bounds on ranks from specialization.

## A polynomial for a moving point

Use $t,h\in K^\times$ with $F(t,h)=0$, and write $z=h^3$. Set
$$
 \begin{aligned}
 U_0&=kt+r+z,\qquad G=w_0+U_0,\qquad
 L=k w_0+a+t+s-\frac{a+t}{a^2t^2},\\
 F&=(w_0-z)G+(a-t)L .
 \end{aligned}
$$
For a vector $\delta$ in the base let $\tau=\delta t/t,\ j=\delta z/z$, and extend it by $\delta a=\tau a,\ \delta T=j T/3$. Use the following numerator with log volume and pole two.
$$
 \boxed{\quad
 \Theta(t,h)(\delta)=3 h^2 aT\big((jG+\delta G)L-G(\delta L+\tau L)\big).
 \quad}                                                                        \tag{6}
$$
It belongs to $\mathcal B$ in the sense of its span. After removing $3 h^2 T$ the two linked coefficients on $aw_0^2,\ a^2w_0$ are $k(j-\tau),2(j-\tau)$. The other seven positions follow by inspection.

In fact $\Theta$ represents $\nabla\nu$ for the projected simple-pole lift
$$
          \nu=\frac{3h^2 G}{a-t}\,\frac{da}{F_T}.
$$
Take the convention sending $da\wedge dT/F$ to $da/F_T$. The residue at $(t,h)$ is one. At the other two rotations use the character, and at the complementary roots $G$ cancels the pole. If $2z+kt+r=0$, then $F_a\ne0$ at the point and $a-t$ vanishes to order two. Use $da/F_T=-dT/F_a$ and $(a-t)L=-(w_0-z)G$ to get the same simple residue. There are no further poles. At $a=0,\infty$ use orders $3,-3$ for $a$ and $-1$ for $T$. Away from them the regularity of $da/F_T$ follows from smoothness.

Lift $\nu$ by using $da\wedge dT/F$ in its formula and take the connection on the complement with $a=t$ removed. The chosen lift preserves $da/(a-t)$ and the factor $h^2 dT$ has logarithmic derivative $j$. In the quotient rule $\delta(w_0-z)=j(w_0-z)$ cancels every term with this factor. Differentiating the remaining $(a-t)L$ gives $(a-t)(\delta L+\tau L)$. This proves (6), since residue commutes with the connection. A change of lift adds a relative exact form. The calculation identifies the proper class since the right side has only denominator $F^2$ on the torus and compact degree-one cohomology injects into that of the field.

## Two unrestricted equations

For $c\partial^m$ in the base write $(c\partial^m)^*f=(-1)^{|m|}\partial^m(cf)$. Convert (6) by (3) and (4) to coefficients $c_m$ on the jet basis, putting $\mathcal T(t,h,\delta)=\sum_m(-1)^{|m|}\partial^m c_m$. Then the test is
$$
 \boxed{\quad
 \rho\ \in\ \sum_{i=1}^6 P_i^*K+
       \sum_{t,h,\ \operatorname{div}\delta=0}\mathbb C\,\mathcal T(t,h,\delta).
 \quad}                                                                         \tag{7}
$$
Only finite sums are meant, and divergence uses $\Omega$. As in the [wave proof](cyclic-prym-wave.md#the-moving-term), take the relative derivative first. The field quotient in top degree is relative $H^1$ modulo the three connection images. Residues split by $\nu$ for each free orbit. The fixed points supply none. Their cancellation in a sum of connection images is exactly the divergence condition on the three coefficients for each orbit. The remaining classes are compact. Integration by parts converts them to multiples of $\phi$. If a multiple $f\phi$ is in the compact connection image then $f-\sum_i\partial_i Q_i$ annihilates $\phi$ for some base operators $Q_i$, by (4). Taking its adjoint on one gives membership in the first sum in (7), and the converse follows by the same integration by parts.

One can also keep just closed weights and the eight raw coefficients. Fix the following eight sections, with index $\ell$ starting at zero.
$$
 \begin{aligned}
 (t_\ell^0)&=(1,2,3,8,9,10,13,14),\qquad t_\ell=t_\ell^0+\ell(e-7),\\
 (z_\ell^0)&=(255,651,320,747,472,51,536,107)\quad\bmod 1009 .
 \end{aligned}
$$
Choose roots $z_\ell=h_\ell^3$ of the point quadratic lifting these values at the modular sample simultaneously. Such choices are possible by the simple-root condition, for example by lifting in the completed local ring before passing to the abstract algebraic closure. Put $\Theta_\ell=\Theta(t_\ell,h_\ell)$. The map
$$
  (\Omega^1_K)^8\longrightarrow \langle\mathcal B\rangle\otimes\Omega^2_K,\qquad
                   (\alpha_\ell)\longmapsto\sum_\ell\Theta_\ell\wedge\alpha_\ell   \tag{8}
$$
is invertible. Removing $h_\ell^2$ from each block and using cyclic order $ds\wedge de,de\wedge dr,dr\wedge ds$, the replay obtains determinant $213$ modulo 1009. For comparison, freezing $t_\ell$ at $t_\ell^0$ gives rank 16 at the same point.

Use $\nabla\Theta_\ell=0$ by flatness in the punctured curve and injectivity on proper classes. Applying $\nabla$ to (8) therefore gives precisely the compact image using **exact** weights, by the [wedge argument](cyclic-prym-wave-wedge.md). Hence an equivalent test is the polynomial identity
$$
 \boxed{\quad
        \rho\,aT\,\Omega=\sum_{t,h}\Theta(t,h)\wedge\sigma_{t,h},
                    \qquad d\sigma_{t,h}=0,\quad \sigma_{t,h}\in\Omega^2_K .
 \quad}                                                                         \tag{9}
$$
No quotient is necessary in (9) since the eight polynomials already form a basis after reduction. It is legitimate to use exact weights for all compact corrections and arbitrary closed weights for the remaining terms. The existence of these remaining contributions with the required output is open.

## Planes and a construction with six points

Change scale again to make $r=1$, writing
$$
 p=s/r,\quad m=r^{-4},\quad n=e/r^2,\qquad
 a'=a/r,\quad T'=T/r^{1/3}.
$$
Suppress primes in this paragraph. Then
$$
 F=T^6+(ka+1)T^3+a^2+pa+n+m/a^2,\quad
 \Omega_*=dp\wedge dm\wedge dn,\quad \rho_*=\frac{r^{4/3}}{4m}\rho .
$$
Indeed the volume multiplier on the base is $r^4/(4m)$ and that of the relative class is $r^{-8/3}$. The proof of (6) works with the corresponding $G,L$.

Choose any distinct nonzero constants $q_i$. Put
$$
 I_i=n+p q_i+m/q_i^2,\qquad
 X_i=\partial_p-q_i\partial_n,\qquad Y_i=\partial_m-q_i^{-2}\partial_n .
$$
For each $i$ take the two roots $z_{i1},z_{i2}$ of
$z^2+(k q_i+1)z+q_i^2+I_i=0$, and choose cube roots $h_{ij}$. Use positions $t=q_i$ and let $\delta_i=\beta_i X_i+\gamma_i Y_i$. Both sheets are constant along this vector. The weights
$$
       \sigma_{ij}=\frac{(-1)^j\iota_{\delta_i}\Omega_*}
                          {3h_{ij}^2(z_{i1}-z_{i2})}
$$
are closed if $X_i\beta_i+Y_i\gamma_i=0$. In (6) the only differentiated quantity is
$\delta_i L=\beta_i-\gamma_i(a+q_i)/(a^2 q_i^2)$.
Thus (9) follows in this chart if
$$
  \sum_i\beta_i=\rho_*,\qquad
  \sum_i q_i^{-1}\gamma_i=\sum_i q_i^{-2}\gamma_i=0,\qquad
  X_i\beta_i+Y_i\gamma_i=0 .                                                     \tag{10}
$$
This is a sufficient construction with two moment constraints.

For example **every** density $(\partial_p^2\partial_m-\partial_n^3)f$ can be made with three pairs. Take $f_i$ by ordinary Vandermonde inversion so that
$$
 \left(\sum_i f_i,\sum_i f_i/q_i,\sum_i f_i/q_i^2\right)
     =(\partial_p^2 f,\partial_p\partial_n f,\partial_n^2 f).
$$
Use $\beta_i=Y_i f_i,\ \gamma_i=-X_i f_i$. Commutation gives all of (10) with this density. These weights are exact, since the numerator is $df_i\wedge dI_i$ and the multiplier depends only on $I_i$. This realizes the pure cubic adjoint by actual moving sections in the original chart. It does not show that the protected density is in its image. Seek non-exact weights, allowing independent motion of the two point coordinates in (6).

## Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_triangle.py
~~~

Use Python 3.10 or later with SymPy. The replay checks the symbol dimensions, both basis ranks, all seven unrestricted operators against (3) at pole five at the modular sample, the polynomial cancellation in (6) symbolically, the two wedge matrices and a polynomial example of (10) with $q_i=1,2,3$. The generic statements use the proofs above and nonzero minors. The cohomological arguments and the construction (10) are for review.

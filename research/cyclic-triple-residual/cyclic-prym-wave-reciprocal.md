# A second motion at the contact

**Construction for review, on the fixed member.** The [24 positions from moving contact](cyclic-prym-wave-contact.md) admit another independent motion that preserves their transfer to the full wave system. It deforms a triple zero into a reciprocal sextic. For a general involution there are fourteen choices of quadratic, found by one equation of degree seven and a square root. The transfer of the generator and both moments uses just the cubic on the quotient. This gives field and compact tests for the [protected certificate](../../data/cyclic-triple-residual/instance.rec). We give an [explicit section and its weight calculation](cyclic-prym-wave-elliptic-weight.md) but no solution. Prepared with OpenAI Codex assistance.

## The reciprocal pencil

Use the [two-cube presentation](cyclic-prym-wave-affine.md#the-two-choices), in raw coordinates. Take
$$
 \begin{gathered}
 U=u-d,\qquad V=U^2+\epsilon,\qquad g=hU^2+l U+r,\\
 S=q(g,u)=\mathcal A(V,U)=A V^3+B V^2U+C VU^2+D U^3,\\
                  \delta_*=\operatorname{disc}\mathcal A,\qquad
                         \tau^6=\theta^6\delta_* .
 \end{gathered}                                                        \tag{1}
$$
Write $S_j=[U^j]S$. The equations and reconstruction are
$$
 \begin{aligned}
 S_j&=\epsilon^{3-j}S_{6-j}\quad (0\le j\le2),\\
 A&=S_6,\quad B=S_5,\quad C=S_4-3\epsilon A,\quad D=S_3-2\epsilon B .
 \end{aligned}
$$
For $\epsilon\ne0$ this uses the involution $U\mapsto\epsilon/U$. The choice $V,U$ is a basis of the pencil spanned by $(U+\sqrt\epsilon)^2,(U-\sqrt\epsilon)^2$. Conversely after homogenization any base point free pencil of quadratics gives a degree-two map of the projective line. Take its two branch points as the values zero and infinity. The fibers there are squares of independent linear forms, giving this description for general pencils. The formulas need only the displayed pencil.

For $\epsilon=0$, (1) means contact through order two. At a simple point $q(r,d)=0$ with $q_R(r,d)\ne0$, solve successively for $r,l,h$. The Jacobian is triangular with all three diagonal entries $q_R(r,d)$. Thus every such point admits the new motion étale locally with parameters $d,\epsilon$. At an ordinary contact with $S_3\ne0$ and the remaining cubic simple, the triple zero splits for general small $\epsilon$. Indeed set $U=\epsilon v$ and divide by $\epsilon^3$ to get at zero $\mathcal A(1,v)$.

Here is a version of the positions using $\mathcal A$ directly. With $I,J,p$ of the [section calculation](cyclic-prym-wave-affine.md#the-two-choices) use
$$
 \begin{aligned}
 H_* &= (B^2-3AC)V^2+(BC-9AD)VU+(C^2-3BD)U^2,\\
 K_* &= (3\mathcal A\,\partial_V H_*-2(\partial_V\mathcal A) H_*)/U,\\
 F_* &=\delta_* I^3-p H_*^3,\qquad
                W=\frac{J H_*}{I K_*}\tau\qquad(F_*=0).
 \end{aligned}                                                         \tag{2}
$$
The division by $U$ is polynomial. The sign of $K_*$ sets the convention on the sixth root. In fact for $\delta_*\ne0$ write $\mathcal A=D_1^3+D_2^3$ in independent linear forms in $V,U$, using equivalence of unordered triples on the line. Write $L$ for their coefficient matrix and $\Delta=\det L$. Then
$$
    H_*=-9\Delta^2 D_1 D_2,\quad
    K_*=27\Delta^3(D_1^3-D_2^3),\quad
    \delta_*=-27\Delta^6,\qquad \tau=3\theta Y_0\Delta
$$
for the corresponding choice $Y_0^6=-1/27$. These identities follow by substitution. Thus (2) gives the [same positions](cyclic-prym-wave-affine.md) as for the two cubes.

## The two transfers

On the surface in (1) take relative differentials at fixed $q$. For summation over (2),
$$
             \boxed{\quad T(du/W)=\frac6\tau
                \left(\frac{dr-l\,dd}{\epsilon}-dh\right) .\quad}        \tag{3}
$$
Indeed in the determinant of (2) of the [section calculation](cyclic-prym-wave-affine.md#the-generator-on-the-two-surfaces) use $U$ in place of $u$ for coefficients and differentiate $g$ at fixed $u$. The determinant is $\Delta(dr-l\,dd-\epsilon\,dh)$ and the resultant is $\epsilon\Delta^2$. At $\epsilon=0$ use the alternate expression
$$
             q_R(r,d)\frac{dr-l\,dd}{\epsilon}
                     =\epsilon(3A\,d\epsilon+\epsilon\,dA-B\,dd)
$$
obtained by differentiating $S_0=\epsilon^3 A$ and using $S_1=\epsilon^2 B$. This gives $-6dh/\tau$ at ordinary contacts, agreeing with the [contact generator](cyclic-prym-wave-contact.md#a-sum-of-24-velocities) since $dh=3 r_3\,dd$ along the contact curve. For $\epsilon\ne0$ one need not divide by $q_R(r,d)$.

For the **absolute** moments solve the four linear equations in a matrix $M$ of one-forms given by
$$
   d_{\rm coeff}\mathcal A(V,U)=
       \begin{pmatrix}\mathcal A_V&\mathcal A_U\end{pmatrix}
                        M\binom{V}{U}.
$$
Take coefficients of the binary cubic in independent formal variables on this line. The derivative includes all changes of $A,B,C,D$. The matrix is unique since the stabilizer of a separable binary cubic is finite. In the decomposition above $M=L^{-1}dL$. Define
$$
 \begin{aligned}
 H_1&=dh+\tfrac h3 d\log z-hM_{11}-l M_{21},\\
 L_1&=dl+\tfrac l3 d\log z-hM_{12}-l M_{22},\\
 \Xi&=L_1-4d H_1-2\left(r-\epsilon h-\tfrac m{3z}\right)M_{21}.
 \end{aligned}
$$
Then
$$
  \boxed{\quad T\eta_e=0,\qquad
      T(u\eta_e)=-2Z(\tau/\theta)H_1,\qquad
      T(u^2\eta_e)=-2Z(\tau/\theta)\Xi .\quad}                         \tag{4}
$$
To see this use (3) of the [expansion at infinity](cyclic-prym-wave-affine.md#absolute-moments-by-two-coefficients). Factor $Z\Delta$ from the determinant. In the last two columns the vector is now $v^2(V,U)$ at $u=1/v$. In the derivative row add the action of $M$ on this column pair. Subtract $h,l$ times the last two columns from the first. The first column of the original vector becomes $(r-\epsilon h-m/(3z))v^2$, and its derivative row starts with $H_1+(L_1-2d H_1)v$. Expansion gives $H_1,\Xi$ as claimed. The identities extend to the contact open by the étale deformation and regularity of the formulas for the moving roots.

## Tests on the full system

One may take a curve on (1) with (3) nonzero, including all choices of $\tau$ over that curve. For instance fix a general $\epsilon$ and move $d$ near a contact with $r_3\ne0$. Use the open where (2) has 24 distinct finite roots avoiding $p I J H_* K_*$, every position varying on the curve. Such curves exist by the étale deformation and the [replay](cyclic_prym_wave_reciprocal.py). By [propagation](cyclic-prym-wave-level.md#transferring-the-generator), pullback with trace gives a left-invertible map on the rank-nine system. For a disconnected cover use the sum of the compositions with their transposes, including translates under sixth-root scaling. The positivity argument needs only one nonzero transfer. Exactness of the base three-form in [equation (4) there](cyclic-prym-wave-level.md#transferring-the-generator) wedged with (3), on all these components, is equivalent to the [full equation (8)](cyclic-prym-wave.md#the-moving-term). This uses only relative holomorphic forms and finite maps of curves.

For the compact test take a point of (1) over a finite extension $K'/K_0$ on the indicated open of (2), with (4) valid. Let $\sigma$ be a holomorphic two-form on a smooth projective model of $K'$. Put
$$
                T_0=\operatorname{Tr}_{K'/K_0}(z\tau\,\Xi\wedge\sigma).
$$
With $\beta$ negating $z$ at fixed $x,a$, the existence of data with
$$
                           T_0-\beta^*T_0\ne0                            \tag{5}
$$
is necessary and sufficient for the certificate. Indeed lift $\beta$ to (1) by negating $d,h,r$ and keeping $\epsilon,l,\tau$ fixed. This sends $U$ to $-U$ at $u\mapsto-u$ and fixes $V$. On the transported binary cubic change the sign of its second argument. Then $J,K_*$ both change sign and $W$ stays fixed. The resulting conjugation of $M$ by $\operatorname{diag}(1,-1)$ shows $\Xi$ is fixed. Equation (4) gives the parity sum in the [moment theorem](cyclic-prym-wave-moment.md) as $-2(T_0-\beta^*T_0)/(Z^2\theta)$. Necessity follows by the [single-group argument](cyclic-prym-wave-contact-trace.md#why-one-such-group-suffices) on the curve just used. The difference in (5) is automatically a constant times $dx\wedge dz\wedge da$ for compact weights. One need not require $K'$ to split the two cubes.

## Fourteen choices

Fix $\epsilon\ne0$ and work in the basis associated to the two fixed points $e,f=d\pm\sqrt\epsilon$. Use homogeneous coordinates $(s,t)$ with the original binary variables equal to $(e s+f t,s+t)$. Homogenize $q$ and subtract the quadratic shift $m(s+t)^2/(3z)$ from the unknown $g$. Call the resulting unknown $P$. Write
$$
             q=-z P^3+I_0 P+J_0.
$$
Here $I_0,J_0$ are the binary quartic and sextic from completing the cubic, independent of $P$. For the variables $X=s^2,Y=t^2$ write
$$
   P=H(X,Y)+\lambda st,\quad I_0=I_++st I_-,\quad J_0=J_++st J_- .
$$
Then $q(g)$ belongs to the cubic pencil precisely when its odd part vanishes, or
$$
       -3z\lambda H^2-z\lambda^3 XY+I_- H+\lambda I_++J_-=0.
$$
For $\lambda\ne0$ this becomes
$$
         (6z\lambda H-I_-)^2
                 =I_-^2+12z\lambda(J_-+\lambda I_+-z\lambda^3 XY).
$$
The discriminant of the right hand quadratic in $X,Y$ has a factor $\lambda$. Its quotient has degree seven. Generically the quotient is squarefree and nonzero at zero and the leading and trailing coefficients of the quadratic are units modulo it. This follows from the checks below. The simple zero of the discriminant at zero means $J_-$ does not vanish at the root of $I_-$, so the original equation has no solution there. Each other root gives exactly two solutions for $H$, over the algebraic closure. This counts the solutions of the reciprocal equations, before imposing the other open conditions or taking the sixth root.

### A check on the two motions at contact

At an ordinary contact, let $X$ be in the kernel of (3) in the plane of the two motions, with $q$ fixed. Then $Xg=0$ as a polynomial. Indeed $Xh=0$, the constant coefficient in the $U$ basis is zero by (3) and its limiting formula, and the linear coefficient is zero by differentiating $S_1=\epsilon^2 B$ and using $S_2=0$. Thus $D_1^2 XD_1+D_2^2 XD_2=0$. The two forms $D_i/U$ are independent linear forms, so
$$
          (XD_1,XD_2)=c_0((D_2/U)^2,-(D_1/U)^2)
$$
for a scalar $c_0$. In the determinant of the [moment calculation](cyclic-prym-wave-affine.md#absolute-moments-by-two-coefficients) let $P_i=[v^i]P$. Then the two coefficients evaluated at $X$ are $c_0 P_1$ and $2c_0(P_2+dP_1)$, where $dP_1$ inside the parentheses denotes multiplication by the center $d$. This follows by substituting the displayed pair and using that the sum of the cubes of the three entries is $1+O(v^3)$. Consequently the respective determinants $w_1,w_2$ of the generator with $H_1,\Xi$ satisfy
$$
                   (l-2dh) w_2=2(r-hd^2-m/(3z))w_1 .
$$
For instance at $d=0$ in the first modular contact below $w_2$ vanishes while $w_1$ is nonzero.

## Verification

Run `python3 -B research/cyclic-triple-residual/cyclic_prym_wave_reciprocal.py` with Python 3.10 or later and python-flint 0.9. The [replay](cyclic_prym_wave_reciprocal.py) uses the algebra of all 24 positions. It solves the seven coefficient equations of (1) by differentiation and uses the unshifted elliptic map for (4). At
$$
         (z,m,b,c,n)=(2,1,6,-2,-26),\qquad (d,\epsilon,h,l,r)=(1,3,1,1,2)
$$
the two values of $\tau T(du/W)$ are $-36,-3/5$. The protected tests at $(x,z,a)=(2,3,1)$ modulo $1009$ and $(1,4,2)$ modulo $1013$ include the degree-seven solve and reconstruction, the ordinary contact limit, and the special section of the [weight note](cyclic-prym-wave-elliptic-weight.md). The two vertical derivatives of every one of the 24 roots are nonzero in all the samples. The implicit section matrix is invertible, so the tested nonvanishings lift to the corresponding opens in characteristic zero. The general arguments require mathematical review.

# Plane curves in the two-invariant model

**Results for review.** The equality of $W$ on two opposite points of the [elliptic curve](cyclic-prym-fibers.md) gives a smooth plane quintic over the parameter surface. Its pulled-back sixth-root threefold has **no holomorphic two-form transforming as the inverse root**. The same vanishing holds on vertical threefolds retaining the full plane, including limits at the base points of the polynomial family. A [separate calculation](cyclic-prym-plane-lines.md) treats all moving lines. These tests concern holomorphic forms on threefolds over the indicated model. I have no protected primitive. Prepared with OpenAI Codex assistance.

## The plane and the relevant character

Use homogeneous coordinates $(x,v,y)$ on a plane, with $v=1$ the previous chart. Keep $Z,a,b,c,d,k,h,\ell$ from the elliptic calculation. Write
$$
 A=y(kx+b y)/Z^2,\qquad U=A^2+3vy^2(ky+2cx)/Z,\qquad
 W=3UA-A^3+27(x^6+v^6+y^6+d v^2 x^2 y^2).
$$
In this note absorb a constant sixth root into $Y$, so $Y^6=G=4U^3-W^2$. The pair polynomial $P$ equals $Z^6 D^3 G/27$. Use the action $\rho$ multiplying $Y$ by a primitive sixth root $\zeta$. We allow finite extensions on the parameter base, including $s,\xi$ of the elliptic calculation, and use the full cover including all components if it splits. Holomorphic forms refer to smooth projective models in characteristic zero.

Here is why a vanishing for $\zeta^{-1}$ is useful. In $H^{2,0}$ of a threefold with this action take the two primitive characters $\zeta^{\pm1}$. If one is absent then **every rational algebraic correspondence** raising bidegree by $(1,1)$ kills the projection of that pair to the protected $H^{3,1}(V)$ in the following sense. Project the input to the pair and the output to $V$. Then the resulting map on holomorphic two-forms is zero. Indeed the pair projector is rational and algebraic. As in the [product obstruction](cyclic-prym-cm.md#a-product-obstruction-without-varying-k), split the projected correspondence $B$ into
$$
                  \frac13\sum_{j=0}^2 g^{\pm j} B(\rho^2)^j
$$
where $g$ is the order-three rotation on the protected sextic, with actions on cohomology by pullback. The two summands add to $B$. Each holomorphic image lies in at most one sign for $g$, hence vanishes by the [single-support rank theorem](cyclic-prym-single.md). Take equivariant resolutions or use the graphs of the birational actions. This argument allows correspondences without any equivariance hypothesis. It concerns the primitive pair on the source.

## The opposite-point quintic

Set $v=1$ and put
$$
 m=-(Z^2h+b y)/k,\qquad e=ky/Z^2,\qquad x=m+J.
$$
Then $H=eJ$ in elliptic coordinates, $U=e^2J^2-h^2y^2+\ell y^3$. Exchanging $J$ and $-J$ preserves $U$. Divide the difference of the two values of $W$ by $2J$. The resulting quintic equation and the common value on it are
$$
 \begin{aligned}
 F&=e(2e^2J^2-6h^2 y^2+3\ell y^3)
         +54m(3m^4+10m^2J^2+3J^4+d y^2)=0,\\
 W_0&=4h^3y^3-3\ell h y^4+27(1+y^6+m^6+15m^4J^2+15m^2J^4+J^6+d y^2(m^2+J^2)).
 \end{aligned}
$$
Use $G_0=4U^3-W_0^2$, equal to $G$ on $F=0$. Over the generic base the projective quintic is smooth and meets $G_0=0$ in 60 distinct affine points. At $Z=2,a=1$ modulo 1009, the three partials of the homogeneous quintic span all 66 forms of degree ten after multiplication by sextics. The resultant in $J$ of the two affine equations after $y\mapsto y+J$ is squarefree of degree 60, with degrees five and twelve preserved in $J$. This certifies the assertions by Bézout and nonvanishing of minors and resultants.

The plane curve has genus six. Its sixth-root cover is connected. The inverse character has 15 relative holomorphic forms, from adjunction with the additional twist by $\mathcal O(2)$ on the quintic. The following linear test checks if any can occur in an absolute two-form. It also checks for two-forms with no relative factor.

On the smooth family of quintics consider
$$
             \Omega=\frac{dy\wedge dZ\wedge da}{F_J}.
$$
It generates the canonical bundle in the affine chart, using $-dJ/F_y$ in the other relative coordinate. An absolute two-form of character $\zeta^{-1}$ upstairs is uniquely $(\iota_L\Omega)/Y$ rationally, for a vector field $L$ on the family. At the generic points of the branch, use $G_0$ as local parameter. If the form is holomorphic, $\iota_L\Omega$ is regular there and its term without $dG_0$ vanishes on the branch. In fact $dG_0/Y$ has order four and $1/Y$ order minus one, while a pole from below adds at least six to the pole order. Thus $L$ is regular in affine coordinates and tangent to $G_0=0$ on the family.

By adjunction $\Omega$ has divisor twice the line at infinity, on restriction to the generic fiber, and $1/Y$ contributes two more times this divisor. Consequently $L(Z),L(a)$ have pole bounds four along that line. Differentiating an affine coordinate costs at most two more, so
$$
     \deg L(y),\deg L(J)\le6,\qquad
     \deg L(Z),\deg L(a)\le4
$$
using polynomial representatives on the quintic. For this last step one uses the surjection on sections from the plane in every degree. All bounds can also be taken after a generically finite base change since the extension is étale at the generic point. The coefficients must satisfy
$$
                   L(F)=pF,\qquad L(G_0)=qF+rG_0,\qquad
                   \deg(p,q,r)\le(5,12,5).
$$
Indeed the second polynomial vanishes on the complete intersection and the homogeneous ideal is saturated and reduced. One may homogenize the equations to degrees ten and seventeen.

There are 219 unknowns and 237 scalar equations. The [replay](cyclic_prym_plane_covers.py) gives rank 212 at the same good specialization. The seven dimensions left are accounted for over the generic field by taking $L(y),L(J)$ multiples of $F$ by linear polynomials, and the relation $(q,r)=(G_0,-F)$. All have zero vector field on the curve family. This proves the asserted vanishing. The method gives a test for other plane curves by changing the degree bounds. A nonzero kernel would still require checking regularity over the boundary of the parameter base.

## Vertical limits retaining the plane

Let the parameter base now be a curve, with the plane still free. Allow any point of the closure of the projective family of degree-twelve polynomials $[P]$ as the polynomial over its function field, including a limit obtained by dividing out a common scalar along a valuation. Write $\Phi$ for such a polynomial. Take the threefold given generically by $Y^6=\Phi$ over this plane. The assertion here does not include exceptional components lying over proper subsets of a special plane.

A relative form of degree $i=1,2$ of character $\zeta^{-1}$, regular upstairs, gives after multiplication by $Y$ a regular section of $\Omega^i_{\mathbb P^2}(2)$ downstairs. To check regularity in codimension one, let the multiplicity in $\Phi$ be $m>0$ and put $g_0=\gcd(m,6)$. In a transverse parameter $t$ downstairs, $dt/Y$ has order $(6-m)/g_0-1$, strictly less than the ramification index $6/g_0$. Terms without $dt$ have order $-m/g_0$. Thus the numerator cannot have a pole and its restriction to each branch component vanishes as a differential. These local statements hold also on a disconnected cover, by taking the character on all components together.

There are no such plane sections for $i=2$. For $i=1$ the sections are skew forms in three variables by the Euler sequence. A nonzero one vanishes on the tangents of a curve only if the curve is a union of lines through its center. In coordinates putting the center at the third coordinate point, one gets $x\,dv-v\,dx$, so the ratio is constant on each component. In particular some constant directional derivative would annihilate $\Phi$. Below we exclude this possibility. The relative degree-two and degree-one vanishings then kill any absolute two-form of this character by the filtration by base differentials, since the base is a curve.

### Checking every projective limit

Use $z=Z^3,\ w=z^2-4,\ D=w-4ak^2$ and homogenize the [pair cubic](cyclic-prym-pairs.md#two-short-tests) by
$$
 Q=D(x^6+y^6+v^6-zR^3+kxyR^2+kv y^3R)
       +k^2y^2(v^2 x^2+a(w(R+xv)^2+4kxv(R+xv))).
$$
The polynomial $P=\operatorname{disc}_R(Q)/D$ has bidegree $(8,3)$ in $z,a$. Scalars are immaterial.

* For finite $z\ne0$, $D\ne0$, use $G$. At $y=0$ it restricts to $-27^2(x^6+v^6)^2$, with zero $y$ derivative. Thus only the $y$ direction could work. At $v=0$ the coefficient of $x^9y^3$ is nonzero since $k\ne0$. This works also for $a=\infty$ at finite nonzero $z$, by taking the limits of $b,c,d$.
* At $z=0$ with $D\ne0$, including $a=\infty$ as above, the formal cubic discriminant of $Q/D$ becomes the quadratic discriminant times the square of its leading quadratic coefficient. The result is divisible by $y^3(kx+b y)^2$ and depends on $v$ through a nonzero $v^6$ term. Thus no direction works.
* At $D=0$, $w\ne0$, use $a=(w-D)/(4k^2)$. At the center $Q=y^2w^2(R-R_0)^2/4$ where $R_0=-(w+2k)xv/w$. The specialization of $P$ is $-4(y^2w^2/4)^3 Q_D(R_0)$. Its $y$ factor and the pure $x^6,v^6$ terms of the remaining sextic exclude a direction.
* At $z=\infty$ and finite $a$ the result is $-27(x^6+v^6+y^6+ak^2x^2y^2v^2)^2$. The pure powers again suffice.
* At $w=D=0$, in local parameters $w,D$, modulo $(w^4,wD,D^2)$ the result is
  $$
      -k^3 z w^3 x^3 v^3 y^6/2 -27 k^4 z^2 D x^4 v^4 y^4.
  $$
  At double infinity $P/(z^8 a^3)$ begins with
  $$
                -4k^6 z^{-1} x^3 v^3 y^6-27k^4 a^{-1}x^4v^4y^4 .
  $$
  In each case the two coefficients have independent monomials. Every projective limit there is thus divisible by all three coordinates and cannot be a pencil.

The last two expansions and the derivative at the square are included in the replay. They also account for the base points of the projective family.

## Replay

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_fibers.py"
python3 -B "$d/cyclic_prym_plane_covers.py"
python3 -B "$d/cyclic_prym_plane_lines.py"
~~~

Use Python 3.10 or later with SymPy and python-flint. The geometric interpretation of the ranks is for review.

# Elliptic sections on the exact member and a test for moving them

Work with the [fixed sextic](../../data/cyclic-triple-residual/instance.rec) and the [order-six action](cyclic-nodal-twist.md) of weights $(2,0,2,3,3,1)$ in $(u,v,T,x,y,w)$. Put $j^2=-1$ and $\kappa=5/7$.

**Result.** A tangent construction on a plane cubic gives infinitely many distinct rational sections on the quotient of $v=0$. They give actual curves on the fixed sextic, moving as a parameter $c$ varies. Their union is dense in that hyperplane section. The construction persists on the [eight-parameter arithmetic base](cyclic-nodal-twist.md#5-a-family-for-further-constructions). The hyperplane section is smooth and has no holomorphic two-forms, so these families alone have zero trace. We derive the equation for leaving it and a necessary condition for the protected character to survive.

## A chart with a distinguished hyperplane

On $u=1$ put
$$
 t=T,\qquad p=wx,\quad q=wy,\quad r=v/w^2,\quad z=w^6 .
$$
The order-six group fixes these coordinates and acts on $w$ by all sixth roots. They describe the quotient on the open set $w\ne0$. Set
$$
 L=c(p^3+jq^3),\qquad M=c^{-1}(p^3-jq^3),\qquad
 L+M=\alpha p^3+\beta q^3 .
$$
On $p^3+jq^3\ne0$ take $c=-z/(p^3+jq^3)$. The equation becomes
$$
 1+t^6+\kappa(t^3+pq+t^3 q)
 +\kappa r\big((1+t^3)pq+q^3\big)+r^6L^2
 =\alpha p^3+\beta q^3 .                                           \tag{1}
$$
Indeed the three terms $w^6+x^6+y^6$ give $z+(p^6+q^6)/z=-L-M$. One recovers the original points by adjoining $w^6=-L$. The [replay](cyclic_twisted_sections.py) checks the substitution against the record.

## A point of infinite order

On $r=0$ let the three coefficients without $v$ be $s_1,s_2,s_3$ in the order of the arithmetic base. The fixed values are all $\kappa$. Over the function field in $t$ use the elliptic curve
$$
 \alpha p^3+\beta q^3-s_2pq-s_3t^3q-D=0,\qquad
 D=1+t^6+s_1t^3 .                                                    \tag{2}
$$
Take $c$ general and choose $e$ with $e^3=-\alpha/\beta$, passing to a finite cover of the $c$ line. Take $O=[1:e:0]$ for the origin on the plane cubic. The fiber at $t=0$ is smooth generically, including for the exact coefficients. For instance the replay takes $c=2,j=6$ modulo 37. The three points at infinity are simple, and eliminating $q$ by the first partial derivative leaves coprime equations for a singular point on each of the fibers at $t=0,1$. The point counts are 33 and 40, respectively.

The tangent at $O$ has affine equation $q=e p+\ell$ with $\ell=s_2/(3\beta e)$. Substitution leaves
$$
                 -s_3 t^3 e p+\beta\ell^3-s_3t^3\ell-D=0 .
$$
Write $P$ for the residual intersection. In particular
$$
 p(P)=\frac{\beta\ell^3-s_3t^3\ell-D}{s_3 t^3 e},
 \qquad q(P)=e p(P)+\ell .                                         \tag{3}
$$
At $t=0$ the constant $\beta\ell^3-1$ is nonzero, since otherwise the smooth cubic would contain the line. Thus $P$ specializes to $O$, and $P$ differs from $O$ generically. In characteristic zero a torsion section cannot do this. On the smooth locus containing zero the kernel of multiplication by any positive integer is finite étale, and two of its sections agreeing at one point agree everywhere on the connected base. This proves that $P$ has infinite order. In particular the formula requires no search for high-degree coefficients.

The points $nP$ for positive integers $n$ are distinct rational sections. One can generate their coordinates with straight lines alone. For two points take the third intersection with their line, using the tangent for equal points. Its class is $P$ minus the sum of the two points in the chosen group law, since the line class is $2O+P$. Taking the third intersection again with $O$ gives the sum.

Only finitely many sections are lost to infinity, $p=0$, $q=0$ or $L=0$, since each cuts out finitely many points on the generic smooth cubic. Lift the others by $w^6=-L$ and take closures. The numerator $x^3$ in this chart is nonzero on them. Distinct projected sections give distinct cycles. Varying $c$ really moves the curves, since $c=-w^3/(x^3+j y^3)$ can be recovered on their images. For fixed $n$ one may spread out the curves on an open of the finite parameter cover, further separating components if necessary. An infinite set on the generic integral cubic is dense. Pulling the union back under the finite étale map on $w\ne0$ proves density in the hyperplane section. The same reasoning works for the generic arithmetic family since its extra terms vanish at $v=0$.

This density is confined to $v=0$. That threefold is smooth by reduction at five, and $H^{2,0}=0$ by weak Lefschetz. Its $H^{3,1}$ also vanishes by hard Lefschetz. Thus correspondences factoring through this fixed section cannot produce the required two-form.

## A character condition on any proposed escape

The Jacobian from $(r,t,p,q,w)$ to $(v,T,x,y,w)$ is one. Replacing $w$ by $c$ contributes $w/(6c)$ to the volume. With $A=x^3$ the double-pole density therefore carries the factor
$$
                            \frac{p^3}{6c w^2}.
$$
Its character has order three. In particular a whole six-sheet pullback has zero trace even when $r$ moves away from zero.

More precisely, let a proposed curve on the quotient meet the open above, and use its function field over algebraically closed constants, also after a general specialization of any family parameters. For a component of its cyclic lift to carry nonzero trace it is necessary that **$-L$ be a cube** in this field. Indeed the stabilizer of a component is the geometric Galois group of adjoining one sixth root. If it contains the subgroup of order three, the component is fixed while the protected two-form is multiplied by a nontrivial cube root. The same applies to a family after a finite parameter change selecting a component. Having stabilizer of order dividing two is precisely the condition that $w^2$ descend to the projected curve. This condition alone is insufficient for nonvanishing.

In particular with $c$ constant along a curve and $q\ne0$ this gives a map to
$$
              d^3=-c(h^3+j),\qquad h=p/q=x/y,\quad d=w^2/q=w/y .
$$
This smooth plane cubic has genus one. On a rational projected curve it forces $h$ constant. Thus one should preserve the choice of a cube root when using the elliptic sections, or change the projected source. Searching only for more rational sections at fixed $c$ with varying $h$ cannot give the required character.

## A finite test on a different projection

One way to keep the cube root is to work directly over the plane cubic
$$
                       E_c:\quad w^3+c(x^3+j y^3)=0
$$
in $[x:y:w]$. As a first test allow $v=\eta u$ and $T=t u$ for scalars $\eta,t$ constant along the proposed curve. Now $U=u^2$ is a section of $\mathcal O_{E_c}(2)$ whenever it is rational over $E_c$ and $a=1+t^6+\eta^6+\kappa t^3\ne0$. In fact it satisfies
$$
 aU^3+\kappa\big(\eta(1+t^3)xy+t^3yw\big)U^2
     +\kappa(xyw^2+\eta y^3w)U+x^6+y^6+w^6=0.                     \tag{4}
$$
After trivializing the line bundle this is a monic equation up to a unit, so regularity follows from normality. Every such section is the restriction of a unique ternary quadric. Conversely a root gives an actual double cover, possibly split, on the exact sextic.

The three roots together give a full intersection of the two hyperplanes and the cubic on $X$, of constant cycle class modulo rational equivalence. With irreducible cubic this gives no new trace by summing the double lifts. For a rational root, its zero divisor of degree six lies in the divisor of
$$
 x^6+y^6+w^6=-w^3(\alpha x^3+\beta y^3)\quad\text{on }E_c .
$$
For general $c$ this gives three points of multiplicity three and nine simple points. There are finitely many possible degree-six sub-divisors. For each, evaluation of the six quadrics with the indicated multiplicities selects at most one projective quadric, since a nonzero section with those zeros has its divisor prescribed. Only the scale and the two constants $\eta,t$ remain to be solved for each $c$. This reduces a possible two-motion test to small coefficient systems. It does not assume all moving curves have this form.

### The constant-ratio test has dimension at most one

In fact we can finish this first test symbolically. Work with $c\ne0$ finite. Write $D=x^6+y^6+w^6$ on $E_c$. For any fixed $c$ the divisor argument still gives finitely many projective quadrics, even if some multiplicities change. Here $D$ never vanishes identically since $\alpha,\beta$ cannot both vanish.

Write $U=\lambda Q$ with the projective quadric fixed. Divide (4) by $Q$ on the curve. The coefficient vector
$$
 \big(a\lambda^3,\ \kappa\eta(1+t^3)\lambda^2,\ \kappa t^3\lambda^2,\
                \kappa\lambda,\ \kappa\eta\lambda\big)
$$
multiplies the five sections
$$
                    Q^2,\quad xyQ,\quad ywQ,\quad xyw^2,\quad y^3w . \tag{5}
$$
The constant term is $D/Q$. The coefficient vector determines $\lambda,\eta,t^3$ since $\lambda\ne0$.

Consider dependence among the last four sections. After cancelling $y$ this gives
$$
                    (B x+C w) Q = w(H xw+J y^2) \quad\text{on }E_c.
$$
If $B\ne0$, evaluation at the three zeros of $w$ forces $w\mid Q$. With $Q=wN$ the resulting equality of quadrics is a polynomial identity, since the ideal of $E_c$ has no quadric. The $x^2,xy$ coefficients force $N$ proportional to $w$. If $B=0$ then $C\ne0$ and $Q$ is in the span of $xw,y^2$. In this case there is only one independent relation, since $xw,y^2$ are independent. The same holds for $Q=w^2$ by substitution. Unless $y$ divides $Q$, its square is independent of the last four sections by evaluation at $y=0$. If $y\mid Q$ and the last four are dependent, the only possibility is $Q=y^2$ up to scale. In that case $y^4,xy^3,y^3w,xyw^2$ are independent by reducing modulo the monic cubic in $w$. Thus (5) always has rank at least four. This bounds each fixed-$c$ locus by one.

For general $c$, both $\alpha,\beta$ are nonzero. No zero of $y$ belongs to the divisor of $D$. Thus $y\nmid Q$. The candidate $Q=xw$ has zeros at $x=0$ where $D\ne0$. For $Q=xw+e y^2$ with $e\ne0$, every zero would have to lie among the nine simple points with $\alpha x^3+\beta y^3=0$. But each of the three possible $x/y$ values specifies only one $w/y$, giving fewer than six points. This excludes the whole dependent case with $B=0$.

For $Q=w^2$, substitute directly and use
$$
                  D=(\alpha/c)w^6+(\alpha j-\beta)y^3w^3.
$$
The sections $w^6,y^3w^3,xyw^4,yw^5$ are independent by the same monic reduction. Comparing the last two gives $t=0$ and $\eta\lambda=-1$. Comparing the second gives $2j/c=\kappa$, impossible for general $c$. Therefore the general-$c$ system has rank five for every surviving quadric. Its fibers are finite. Together with the fixed-$c$ bound this proves dimension at most one for the rational roots when $a\ne0$.

If $a=0$, the coefficient $B_2=\kappa y(\eta(1+t^3)x+t^3w)$ of $U^2$ cannot be identically zero. For general $c$ it vanishes simply at some zero of $y$, since the other linear factor cannot vanish at all three. The coefficient of $U$ also vanishes there, and $D$ is a unit. The discriminant of this quadratic has odd order one there, excluding a rational root. At the finitely many exceptional $c$ the condition $a=0$ already gives dimension at most one in $\eta,t$, with finitely many roots over the function field.

Finally, irreducibility of the polynomial in $U$ over the curve field cannot supply a missing trace. The two possible signs of $u$ are exchanged by the projective sign involution, which fixes the protected residue. If the lift splits into two components they have equal trace. Their total, with multiplicities, is the full complete intersection and has zero trace. For a reducible cubic a component over a quadratic factor has its trace determined by subtraction of the linear part, for which the dimension bound applies. All these arguments concern families on the indicated open with $c,\eta,t$ constant on each curve. In particular one must let at least one of these functions vary along a curve to use this construction for nonzero trace.

## Varying the ratios

For the next case keep $c$ fixed along a curve and still work over $E_c$, but use a map $[a:b:d]$ from $E_c$ to the first coordinate plane. Write $(u,v,T)=(ma,mb,md)$. Take $a,b,d$ to be base-point-free together in a line bundle $\mathcal B$ of degree $l$. To retain an individual double lift, let $\xi=m^2$ be a meromorphic section of $\mathcal O_{E_c}(2)\otimes\mathcal B^{-2}$. The exact equation is
$$
 \begin{aligned}
 0={}&(a^6+b^6+d^6+\kappa a^3d^3)\xi^3\\
 &+\kappa\big(b(a^3+d^3)xy+a d^3yw\big)\xi^2\\
 &+\kappa(a^2xyw^2+ab y^3w)\xi+D .
 \end{aligned}                                                     \tag{6}
$$
The zeros of $\xi$ lie with multiplicity in $\operatorname{div}D$. Its poles lie with multiplicity in the divisor of the leading coefficient when that coefficient is nonzero, by dividing by $\xi^2$ at a pole.

For a nonconstant map and no poles the only degrees to test are $l=2,3$. Indeed $6-2l\ge0$ and a degree-one bundle on an elliptic curve has only one independent section. In degree two choose a length-two sub-divisor $Z$ of $\operatorname{div}D$ and one of the four roots $\mathcal B^2\simeq\mathcal O_{E_c}(2)(-Z)$. In degree three take $Z=0$ and one of the four roots of $\mathcal O_{E_c}(2)$. In either case $\xi$ with this divisor is fixed up to scale, absorbed into $(a,b,d)$ over the algebraic closure. This gives six or nine scalar coefficients in (6). The degree-three case with $\mathcal B=\mathcal O_{E_c}(1)$ and constant $\xi$ amounts to two plane graphs. Check the lifts and their trace separately before counting a motion. This finite reduction for pole-free maps makes no assertion that such a family exists.

## Replay

~~~sh
python research/cyclic-triple-residual/cyclic_twisted_sections.py
~~~

# Simple moving poles suffice on a product with the fixed elliptic curve

**Reduction for review.** The [Fano test](cyclic-prym-fano.md#the-rational-equation) uses a threefold with a nonzero holomorphic volume form. In this presentation every successful field test admits a primitive with only simple poles in the elliptic parameter, with prescribed behavior at infinity. There is a criterion involving first derivatives on the threefold alone. The [fixed frame product](cyclic-prym-frame-product.md) gives this problem directly at $k=5/7$. The [norm test](cyclic-prym-area.md) is another way to seek a pole. A choice passing the criterion is still needed.

## The three-variable equations

Let $B$ be a smooth projective complex threefold, $K=\mathbb C(B)$, and $0\ne\Omega\in H^{3,0}(B)$. Write $E$ for the elliptic curve $Y^2=1+X^3$ and set
$$
            s=X^3,\qquad \eta=dX/Y,\qquad\nu=X\,dX/Y .
$$
Use finite extensions of $K$, with the same notation for pullback of $\Omega$. Let $u$ be a rational vector field, specified by its values on a separating transcendence basis. Define $\operatorname{div}_\Omega u$ by $d(\iota_u\Omega)=(\operatorname{div}_\Omega u)\Omega$.

Then $\Omega\wedge\nu$ is exact on the function field of $B\times E$ if and only if there are finitely many $z$ algebraic over $K$, with $z\ne0,-1$, and vector fields $u$ over $K(z)$ satisfying
$$
 \boxed{\quad
 T=\frac{u(z)}{3z},\qquad
 \operatorname{div}_\Omega u=\frac{2+5z}{2(1+z)}T,\qquad
 \sum\operatorname{Tr}_{K(z)/K}\frac{T}{1+z}=1 .
 \quad}                                                              \tag{1}
$$
Only the last equality sums over the chosen data. The trace condition is pointwise in the function field. No additional term from a divergence on $B$ is needed. If $z$ is constant over $\mathbb C$, it contributes zero and may be omitted.

In the [Fano equation (6)](cyclic-prym-fano.md#the-rational-equation) take $\Omega=W_0\,db_1\wedge db_2\wedge da$ on the threefold of lines, with $u_i$ the three components in those coordinates. The three-variable criterion permits a primitive
$$
 H_i=2W_0\sum\operatorname{Tr}\frac{u_i}{s-z},\qquad
 H=2W_0\sum\operatorname{Tr}\left[
           T\left(\frac1{s-z}+\frac1{1+z}\right)\right].
$$
Thus a single squarefree denominator in $s$, coprime to $s(s+1)$, suffices. The $H_i$ vanish at infinity, $H(-1)=0$ and $H(\infty)=2W_0$. The coefficients can still have arbitrary spatial poles.

## Explicit construction

For each pair $z,u$ take the rational three-form
$$
   \frac{\iota_u\Omega\wedge\nu}{s-z}
    - \frac{X^2}{Y}T\left(\frac1{s-z}+\frac1{1+z}\right)\Omega .
$$
Its derivative is $T\Omega\wedge\nu/(2(1+z))$. Indeed differentiation in the elliptic variable acts on the scalar multiplying $X^2/Y$ by
$$
      3s\partial_s+c(s),\qquad
      c(s)=2-\frac{3s}{2(1+s)}=\frac12+\frac3{2(1+s)}
$$
after removing $\nu$. In the full derivative the double poles cancel by $u(z)=3zT$. The remaining coefficient of $\Omega\wedge\nu$ is
$$
    T\left[\frac{c(s)-c(z)}{s-z}+\frac{c(s)}{1+z}\right]
       =\frac{T}{2(1+z)}
$$
by the divergence identity. Twice the sum of the finite traces gives the promised primitive.

## Necessity from compact support

On $E$, $\nu$ gives a nonzero class of type $(0,1)$ and $\eta$ spans type $(1,0)$. The first assertion follows from the double pole of zero residue, impossibility of a rational function with a single simple pole and the character under $X\mapsto\omega X$ for a primitive cube root $\omega$.

If $[\Omega]\otimes[\nu]$ dies on the function field, its compact class is a sum of Gysin images of degree-two classes from smooth projective resolutions of divisors. This is the [support argument](cyclic-prym-fano.md#a-geometric-way-to-look-for-a-primitive) by resolving a boundary of a dense open, using its weight sequence and pushing back. Taking type $(3,1)$, the input classes can be taken to be holomorphic two-forms. Cup with $\eta$ on the elliptic factor and push to $B$. Dividing by the nonzero constant $\int_E\nu\wedge\eta$ interpreted in cohomology and absorbing signs in the two-forms gives
$$
                \Omega=\sum r_*(\theta\wedge l^*\eta),                \tag{2}
$$
for smooth projective threefolds $J$ with maps $r\colon J\to B$, $l\colon J\to E$ and $\theta\in H^{2,0}(J)$. Terms with $l$ constant vanish, as do terms with $r$ nondominant by the top-form pairing on $B$. Thus $r$ is generically finite. Equality of these holomorphic top forms in cohomology gives equality of the forms themselves. At the generic point $r_*$ is the ordinary finite trace.

On each $J$ put $x=l^*X$, $y=l^*Y$, $z=x^3$. Write $\theta=y\,\iota_v\Omega$ for a rational vector field $v$ on $J$. The two-form is closed, so
$$
      \operatorname{div}_\Omega v=-\frac{3x^2v(x)}{2(1+x^3)},\qquad
      \theta\wedge l^*\eta=v(x)\Omega .
$$
Set $u=x(1+x^3)v$. Then $T=(1+z)v(x)$, and differentiation gives both equations in (1) on $J$. Take componentwise trace of $u$ from $\mathbb C(J)$ to $K(z)$. The first two equations are linear and commute with that trace by separability. The final equation is precisely (2). This proves the necessity and also gives an entirely algebraic route back from (2) to the primitive.

For use over a generic coefficient field of characteristic zero in the Fano test, one can spread a proposed field primitive and its polar divisors over a smooth open after finite extension, together with resolutions and the maps to $B$ and $E$. On general complex fibers equation (2) holds with those maps by the same compact support argument. Membership of $\Omega$ in the image of the resulting map on holomorphic forms is a linear rank condition over the parameter field. Indeed over a smaller open these spaces are vector bundles compatible with base change, and the pushforwards are the maps on the top Hodge pieces of de Rham cohomology. Thus the equality and the construction work over the generic field after finite extension. The converse descends by ordinary trace divided by the extension degree.

## A single rational pole

For one $z\in K$, (1) simplifies to
$$
             u(z)=3z(1+z),\qquad \operatorname{div}_\Omega u=(2+5z)/2 .
$$
This case also admits a formulation without $z$. Put $w=\operatorname{div}_\Omega u$. It suffices and is necessary for the displayed system that
$$
           u(w)=\tfrac35(w-1)(2w+3),\qquad w\notin\{1,-3/2\}.
$$
Indeed $z=2(w-1)/5$. This special case does not cover general finite traces.

## Replay

Use Python 3.10 or later with SymPy.
~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_elliptic_poles.py
~~~
The replay checks the differential and normalization identities. The geometric argument is for review. Prepared with OpenAI Codex assistance. No successful pole data or protected certificate are supplied.

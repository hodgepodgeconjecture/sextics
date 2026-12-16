# A moving simple pole in the elliptic pencil

**Result.** In degree two, the [elliptic lift equation (6)](cyclic-twisted-sections.md#varying-the-ratios) with exactly one simple pole has dimension at most one on the fixed member. This includes variation of the pole, the bundle and $c\ne0,\infty$. Thus this extension of the [pole-free construction](cyclic-twisted-limits.md) cannot give two motions. We give a written proof and a [replay of the polynomial checks](cyclic_twisted_pole.py).

## 1. The three dimension tests

Keep $H,C,J,D,\kappa,j,\mathcal H$ from [the pole-free calculation](cyclic-twisted-limits.md#1-the-equations-and-the-boundary). On $E_c$ let $\mathcal B$ have degree two, and let $\xi$ be a meromorphic section of $\mathcal H^2\mathcal B^{-2}$ with divisor $Z-R$, where $Z\le\operatorname{div}D$ has length three and $R$ is outside its support. Absorb the scale as before. Write
$$
 f=xy/\xi,\quad g=yw/\xi,\quad i=xyw^2/\xi^2,\quad k=y^3w/\xi^2,\quad L=D/\xi^3 .
$$
For $U=(a,b,d)$ in $H^0(\mathcal B)^3$ the identity is
$$
 H(U)+\kappa\big(C(U)f+J(U)g+a^2 i+ab k\big)+L=0.                  \tag{1}
$$
In particular $H(U(R))=0$. We consider the locus without a common zero.

Pass to $X=x,\ Y=m y,\ W=w/\lambda$ with $m^3=j,\ \lambda^3=c$. On the constant Fermat cubic $X^3+Y^3+W^3=0$,
$$
 D=-w^3(\alpha X^3+(\beta/j)Y^3),\qquad
 \alpha=c+c^{-1},\quad \beta=j(c-c^{-1}).
$$
Write $\mathcal X,\mathcal Y,\mathcal W$ for the coordinate zero triples. For general $c$ there are three triple zeros of $D$ at $\mathcal W$ and nine simple nonflex zeros $\mathcal N$. These descriptions also hold at the generic parameter in characteristic five. Use an origin in $\mathcal W$. The three triples are cosets of the order-three subgroup $\mathcal W$ in the flex group. A diagonal scaling by three distinct cube roots translates each triple transitively. Indeed it has no fixed point on the cubic and preserves each coordinate line.

Write $\mathcal B=\mathcal H(-S)$ for a unique point $S$. The residual pairs on lines through $S$ give the involution $\sigma(T)=-S-T$ of the pencil. The divisor class condition reads
$$
                         R=\sum Z-2S .
$$
Thus $S$ varies freely for general $R$, and the choices at fixed $c,R$ are finite. All dimensions below are for algebraic loci, using a local choice of the scale of $\xi$.

We prove three claims.

1. For each $c$ the total dimension over the pole positions is at most one.
2. For general $c$ every fixed pole gives at most finitely many solutions.
3. The image in the pair $(c,R)$ is not dense.

Together these imply the result. In particular the last test is needed even after finiteness at every pole of a general cubic.

## 2. The two differences

Use the pullback action on $\mathcal B$ from the pencil line. Denote subtraction of the translate by a superscript $-$. The sections $a,b,d$ are invariant, so $H$ disappears on subtraction in (1). Compactify the coefficient space at fixed data as in the pole-free proof. At infinity the triple is $P h$ for $H(P)=0$, with a nonzero pencil section $h$. The leading subtracted equation gives
$$
                      C(P) f^-+J(P) g^-=0 .                         \tag{2}
$$
The two differences cannot both vanish, since $x/w$ has degree three. Also $[C:J]$ is a nonconstant morphism on $H=0$. Hence $P$ belongs to a finite set, and there is no boundary at all if the differences are independent.

Here is a convenient version of the line test for this pencil. Any zero $T$ of $h$ off $Z$ and $R$, **even a double zero**, gives a [vertical line](cyclic-twisted-limits.md#2-lines-in-a-fixed-direction-of-the-last-three-coordinates) at $T$ with direction $P$. Indeed take an arc approaching infinity. In a frame from the pencil choose a coordinate $q$ on its base vanishing at the image of $T$. Write the affine triple as $P_s(q-q_s)/\rho_s+Q_s$ where $P_s\to P$, $\rho_s,q_s\to0$ and a linear functional taking $P$ to one kills $Q_s$. We have $\rho_s Q_s\to0$. For any fixed $z$ there are points approaching $T$ above $q=q_s+\rho_s z$, also at ramification. The local factor from $\sqrt{\xi}$ is a unit. If $Q_s$ is unbounded, replace $z$ by $\|Q_s\|z$ and divide the sextic by $\|Q_s\|^6$. This gives a line in the smooth plane curve $H=0$, which is impossible. Otherwise the limit gives the asserted vertical line.

A surface at fixed data would have positive-dimensional boundary, hence a whole pencil of $h$ at some $P$. The zeros would sweep the cubic, contrary to the line test. This bounds the dimension by one at any fixed data.

Now fix any $c$ and take $S$ general. Dependence would give an invariant section $Y\ell(X,W)/\xi$ for some nonzero linear form $\ell$, up to constant factors. Its divisor is
$$
                     \mathcal Y+\operatorname{div}\ell+R-Z .
$$
No pole is possible because the translate of any point of the fixed support of $Z$ misses that support generically. Unless $Z=\mathcal Y$, cancellation forces $\ell$ to pass through a point of $Z$ and hence restricts it to finitely many choices of line through $[0:1:0]$. The residual three fixed zeros cannot be paired by $\sigma$ among themselves or with $R$. Indeed the translate of a fixed point varies by $-S$, while $R$ varies by $-2S$.

For $Z=\mathcal Y$ necessarily $\alpha=0$. At each of these three zeros the order-two term of (1) multiplied by $\xi^3$ forces $a=0$ there, from $\kappa a^2 xyw^2\xi$. The other terms vanish to order at least three. Thus $a$ vanishes identically. At infinity $a(P)=0$ forces $C(P)\ne0$ and $J(P)=0$. But $f$ with divisor $\mathcal X+R$ cannot be invariant for general $S$ by the same fixed-zero argument. This proves the first claim.

## 3. Exceptional pencils at general $c$

Take $c$ general and suppose (2) holds. Now $Z$ misses $\mathcal Y$. The translates of the three points of $\mathcal Y$ must be zeros of $Y\ell/\xi$. If $S$ is not a flex, the translates are a nonflex orbit of the order-three translations. Their $X/W$ ratios are distinct, so at most one can be on $\ell=0$ and at most one can be $R$. Thus $S$ is a flex.

If $\sigma$ sends $\mathcal Y$ to $\mathcal X$ or $\mathcal W$, then $\ell$ must contain two points of that triple and therefore the whole triple. No cancellation by $Z$ is possible there, since all three are required as zeros and $R$ is disjoint from $Z$. This gives a pole divisor of odd degree three, impossible for a pullback. Therefore $\sigma$ preserves $\mathcal Y$, which means $S\in\mathcal Y$. The fixed point $S$ of this triple must have even multiplicity in the divisor. A line $\ell$ passing through $S$ has triple contact there and so misses $Z$, again giving odd pole degree. Consequently $R=S$.

Rescale $X$ by a cube root so $S=[1:0:-1]$, absorbing the scale in the original coordinate $x$. Then $\sigma$ interchanges $X,W$. The line $\ell$ must meet $Z$ to avoid odd pole degree. It is $W=0$ or passes through a point of $\mathcal N$. Its exchanged line is distinct for general $c$, and their intersection $[0:1:0]$ is off the cubic. Since $\operatorname{div}\ell-Z$ is invariant, no positive part can remain. Hence
$$
      Z=\operatorname{div}\ell,\qquad L_0=X+W,\qquad \xi=\ell/L_0 .
$$
Here we represent pencil sections by linear forms in $L_0,Y$ inside $\mathcal H$. The displayed rational function has divisor $Z-3S$, which gives $Z-S$ in $\mathcal O(2S)$. Equation (2) gives $C(P)x+J(P)w$ proportional to $\ell$, in particular $a(P)\ne0$ since $\ell$ is not $X$.

Every zero of $h$ away from $Z,R$ has to be in $\mathcal Y$ or $\mathcal W$ by the general-$c$ line test. A zero in $\mathcal W$ would pair with one in $\mathcal X$, which is impossible. A zero in $Z\cap\mathcal N$ would pair with a nonflex outside $Z$, also impossible. Thus the only possible sections are $Y$ and $L_0$, up to scale.

* For $h=Y$ the other two points of $\mathcal Y$ give nonradial lines with $b(P)=0$. Thus $\ell=W$. Work near either point with $x=1$, $w=w_0+O(y^3)$. Both $L_0$ and $\sqrt{W/L_0}$ are units constant modulo $y^3$. Put $z=\sqrt{\xi}\,a$ and center as in the line test. Eliminating the $Y$ coefficient gives
$$
 y=\delta+\rho z+O((|\delta|+|\rho|)y^3),\quad
 \sqrt{\xi}\,b=B_0z+g_0'+O(y^3),\quad
 \sqrt{\xi}\,d=T_0z+e+O(y^3).
$$
The intercepts are bounded by the line test since after elimination each is a scalar times the same unit $L_0\sqrt{\xi}$. The limiting direction is $(1,0,t)$, the tangent changes only $b$, and $e\to0$, $g_0'\to g_0$ with $g_0^6=-D(1,0,w_0)\ne0$. As in the [simple-zero calculation](cyclic-twisted-limits.md#at-a-zero-of-y), put $s=t^3$, $s^2+\kappa s+1=0$. To first order in the maximum size of $B_0,e,\delta,\rho$, the coefficients of degrees one through five come from
$$
 6g_0^5 B_0 z+3t^2(2s+\kappa)e z^5+
 \kappa\big((1+s)g_0z^3+s w_0z^4+w_0^2z^2\big)(\delta+\rho z).
$$
Degrees one, two, three and five successively kill all leading terms, a contradiction.

* For $h=L_0$ use $X=1,\ Y=z$ near $S$. Then $L_0=z^3G(z^3)$ with $G(0)\ne0$. In the linear forms convention write $U=zU'$ with $U'=M+N z^2 G(z^3)$, where $\|N\|\to\infty$, $[N]\to P$ and $M=o(\|N\|)$. Equation (1) divided by $z^6$ is
$$
 H(U')+z^2(C(U')f_0+J(U')g_0)
       +z^3(a')^2 i_0+z^5a'b' k_0+z^3D_0=0 .
$$
All subscripted functions depend on $z^3$, with $i_0(0)D_0(0)\ne0$. This follows from $1/\xi=z^3G/\ell$ and $D(S)\ne0$. Degree three fixes $a(M)^2=-D_0(0)/i_0(0)\ne0$. If $M$ were unbounded, choose $z^2G$ equal to $\|M\|/\|N\|$ times an arbitrary fixed scalar and divide by $\|M\|^6$. The limit puts a line in $H=0$ since the limiting direction of $M$ has first coordinate zero and $a(P)\ne0$. Thus $M$ stays bounded. Write $G=G_0+G_3z^3+\cdots$ for $G(z^3)$. Degree two bounds $G_0\nabla H(M)\cdot N$ by the bounded quartic terms. Subtract $G_3/G_0$ times degree two from degree five to cancel the contribution from $H$. The result contains $2a(M)a(N)G(0)i_0(0)$ plus bounded terms, impossible.

This proves the second claim.

## 4. The generic pair in characteristic five

Suppose a component dominates $(c,R)$. After finite extension there is a solution over the generic point. Work at a valuation above five keeping $c$ and the point $S$ generic in the residue field. Concretely take the generic point of the special fiber of the constant smooth cubic times the open parameter line over the local integers at five, and extend the valuation through the finite choices and the solution. Adjoin constant roots and $\lambda$ as needed. The zeros of $D$ retain their multiplicities and remain distinct on their reduced support. The point $R=\sum Z-2S$ misses $Z$. Use integral bases for the pencil of lines through $S$ and a generator $\xi$ with no vertical divisor, available by multiplying by a constant. One can equivalently use a discrete valuation ring after finite extension and trivialize on the generic point of its special fiber. Reduction of (1) and subtraction are then identities of meromorphic sections, with the same pencil action.

The differences $f^-,g^-$ remain independent by Section 2 at this generic point in characteristic five. We show that $L^-$ is nonzero and cannot equal
$$
                h^4(\mu f^-+\nu g^-)                                \tag{3}
$$
for any regular pencil section $h\ne0$ and constants $\mu,\nu$ in the algebraic closure of the residue field.

* If $Z\ne\mathcal W$ there is either a simple point from $\mathcal N$, or a point from $\mathcal W$ taken with multiplicity $m'\ge2$. In the first case $L$ has pole order two while $f,g$ have order at most one. In the second case the orders are $3m'-3$ versus at most $m'$. A general $S$ keeps all translated poles away from these points. This proves both assertions.
* If $Z=\mathcal W$ take $\xi=W/L_S$ where $L_S$ is the tangent line at $S$, cutting out $2S+R$. Then $L=-c(\alpha X^3+(\beta/j)Y^3)L_S^3$ is regular as a section of $\mathcal B^6$, and $g$ is regular in $\mathcal B^2$. The three simple poles of $f$ at $\mathcal W$ cannot all be canceled by $h^4$, so $\mu=0$. Anti-invariant regular sections of $\mathcal B^6$ are a generator in degree two times binary quartics on the pencil line. Indeed the direct image of the structure sheaf under the double cover splits by trace as $\mathcal O\oplus\mathcal O(-2)$ by the Euler characteristic. Thus (3) would require the quartic of $L^-$ to be zero or a scalar fourth power.

To disprove that closed condition specialize $S$ to $[1:-1:0]$, where $\sigma$ exchanges $X,Y$ and $L_S=X+Y$. We specialize the regular expression for $L$, which makes sense even though at this point $R$ meets $Z$. The section and the pencil vary regularly, and the anti-invariant spaces are direct summands of constant rank. A generator in degree two is $(X-Y)L_S$. Up to nonzero constants the quotient is
$$
 (X^2+XY+Y^2)L_S^2=\tfrac13 L_S(2L_S^3-W^3).
$$
Here $\alpha-\beta/j=2/c$ is a unit. The quartic has four distinct roots in characteristic five, proving the assertion at the generic pair.

Finally, if the triple is integral, subtracting and reducing (1) forces $L^-=0$. Otherwise multiply $U$ by $\rho$ of positive valuation to obtain a primitive integral triple $V$. The reduction of $V$ lies on the smooth plane Fermat sextic, so is $P h$ as before. The genus obstruction still applies to inseparable maps by factoring out Frobenius. Also $C,J$ have no common zero on this sextic. Subtract and multiply (1) by $\rho^4$ to get
$$
 \kappa(C(V)f^-+J(V)g^-)+\kappa\rho^2(V_a^2 i^-+V_a V_b k^-)
                                      +\rho^4 L^-=0 .
$$
The first parenthesis and $L^-$ have nonzero reduction. The middle term has strictly higher valuation than the first. Hence $4v(\rho)=v(5)$ and reduction after division by $\rho^4$ gives exactly (3). This contradiction proves the third claim.

The argument excludes the degree-two pencil with one pole. Degree three with one pole has a different linear series and no such pencil involution.

## Replay

~~~sh
python research/cyclic-triple-residual/cyclic_twisted_pole.py
~~~

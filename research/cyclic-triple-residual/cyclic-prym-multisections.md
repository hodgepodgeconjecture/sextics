# Multisections depending on the elliptic parameter

**Theorem for review.** Use the [elliptic coordinates](cyclic-prym-fibers.md) at $k=5/7$, and write $K=\overline{\mathbb C(S)}$ where $S^2=U$. Take an arbitrary finite extension $L/K(\delta)$ and a point
$$
             r,T\in L,\qquad T^2=1+r^2-\delta r^3,\qquad r\ne0 .
$$
Use $\delta=S\ell/h^3$ on the parameter surface $\mathcal B$. Pull it back to $L$ and evaluate the function $W$ at that point by
$$
 \begin{aligned}
 y&=Sr/h,& x&=Z^2h(T/r-1)/k-b y/k,& A&=S(T-r),\\
 W&=3S^2 A-A^3+27(1+x^6+y^6+d x^2 y^2).
 \end{aligned}                                                        \tag{1}
$$
Then **the geometric generic fiber of $W$ on this surface is integral**, including the extensions by $s$ and $\xi$. This covers every nonpolar rational section of the elliptic curve by the [group calculation](cyclic-prym-fibers.md#the-group-of-sections). The points with $r=0$ and the origin are poles of $W$.

Consequently a holomorphic two-form of the [two-invariant type](cyclic-prym-wave-poles.md#a-system-for-two-points) on the corresponding threefold cannot give a nonzero protected Gysin projection. This applies to coefficients algebraic over $\mathbb C(U,W)$ on the specified threefold. It leaves open points depending on a second parameter of $\mathcal B$, more general holomorphic forms and the full equation with meromorphic residues. Prepared with OpenAI Codex assistance.

## A place of degree one

Start without $s,\xi$. Write $q=k/c$, so
$$
 b=\frac{kw}{q(w+2k)},\quad h=\frac{3Z}{q},\quad
 d=\frac{k}{q}+\frac{k^2(q+2)}{w q},\quad
 \delta=\frac{Sk}{9Z^4}\left(q^3-\frac{2wq}{w+2k}\right).
$$
The surface with field $K(Z,q)L$ is integral by geometric integrality over $\delta$ proved in the elliptic calculation. We show $W$ is nonconstant and $K(W)$ is relatively algebraically closed in this field by exhibiting a place with residue field $K(W)$ on the generic fiber.

At $Z_0^6=4$, $q=-2$, let $\delta_0$ denote the resulting value. Fix a point of the smooth curve of $L$ there, with uniformizer $t$ and $\operatorname{ord}_t(\delta-\delta_0)=e$. Use $t,w$ as local parameters on the surface. Indeed $Z^6=w+4$ is étale at $Z_0$ and the derivative of $\delta$ in $q$ is a unit. Thus $q=q(t,w)$ and $q(t,0)+2$ has order $e$. We have $\delta_0\ne0$. In the usual case, with $r$ and $T-r$ both units, $x,y$ at $w=0,q=-2$ are nonzero and independent of $a$, while $d=-k-1/(4a)$ there. This linear dependence on $1/a$ suggests the following charts covering even the exceptional behavior of the point at $\delta_0$.

Suppose first $T-r$ is not identically zero. Substitute $w=t^j l$ with $l$ a variable unit. In the table the middle columns give orders in $t$, and the last column is the constant term of $t^i(W-V)$ for a new indeterminate $V$. In each row $c_1,c_2\in K^*$ and $c_0\in K$ may vary.
$$
\begin{array}{c|c|rr|r|l}
 \text{condition}&j&x&y&i&[t^0]\\ \hline
 r\text{ a unit},\ n=\operatorname{ord}(T-r)\ge0
      &e+2n&n&0&0&c_0+c_1/l-V\\
 \operatorname{ord} r=m>0
      &e+6m&-m&m&6m&c_1+c_2/l\\
 \operatorname{ord} r=-m<0
      &e+3m&-m/2&-m&6m&c_1+c_2/l
\end{array}
$$
In the first row $b$ has order $j>n$. The term $d x^2y^2$ contributes the inverse of $l$ since $q(t,0)+2$ has nonzero leading term. When $j=e$, the term linear in $w$ in $q(t,w)$ contributes only to $c_0$. In the second row $T$ tends to $\pm1$, and $x^6$ and $d x^2 y^2$ give the leading terms. In the third row $T$ has order $-3m/2$ by the curve equation, so $m$ is even. Here $y^6$ and $d x^2 y^2$ give the leading terms, while $A^3$ has order $-9m/2$.

Each last entry has a simple zero in $K(V)^*$. The formal implicit function theorem solves $W=V$ with $l\in K(V)[[t]]^*$. This gives the claimed place. In detail the expansion embeds the function field into $K(V)((t))$ since it contains the independent elements $t,V$ and comes from the indicated integral surface. The valuation is trivial on $K(V)$ with exactly this residue field. Any finite algebraic extension of $K(V)$ inside the surface field would embed into the residue field, so there is none.

If $T=r$ identically, first work on the surface defined just by this point, where
$$
 A=0,\qquad y^3=S^2/\ell,\qquad x=-b y/k.
$$
Use $w=v^3 t_0,\ b=v^2 t_0$, with $t_0=b^3/w^2$. At $v=0$, $Z^6=4$, $\ell=3k/Z$ and $d b^2/k^2$ specializes to $4t_0$. Thus $y$ has three distinct unit choices and $W$ specializes to $27(1+y^6+4t_0 y^4)$. This gives the degree-one place by solving in $t_0$. Here $\delta=1/r^3$. Since $q=kw/(b(w+2k))=v/2+O(v^4)$ and $r=hy/S$, the parameter $1/r$ equals $c_*v+O(v^2)$ with $c_*\in K^*$ independent of $V$. For any further finite extension $L/K(r)$ choose a place over $1/r=0$ of ramification index $m$. Its completion is $K((\pi))$ with $\pi^m=1/r$ since $K$ is algebraically closed of characteristic zero. After the substitution it embeds into $K(V)((v^{1/m}))$ by extracting a root of the unit with constant term $c_*$. This gives the same residue field $K(V)$ for the extended place. The compositum is a field by geometric integrality over $\delta$.

## The two radicals

On both marks $a=\infty$ and $a=-1/4$, at least one component of the pulled-back mark maps dominantly to $W$. To see this, choose a branch of $L$ at $\delta=0$. Each mark has a finite simple zero of $\ell$ with $Z,h$ regular and nonzero and $1+(b/k)^6\ne0$. At $a=\infty$ use $w=2k$ where $b=-w/4$. At $a=-1/4$ use a root of
$$
            (w+k^2)^2-k^2w(w+2k)/8=0 .
$$
The conditions on these roots are checked in the [replay](cyclic_prym_fibers.py). If $r$ tends to zero there, $x$ has a pole and $y$ tends to zero, giving a pole of $W$. If $r$ has a pole, $T/r^2$ tends to zero, so $x/y$ tends to $-b/k$ and $A/y^2$ tends to zero. Again $W$ has a pole.

If instead $r$ tends to a finite nonzero value, take $Z\to\infty$ on the same mark, also over $\delta=0$. Then $T/r-1$ tends to a nonzero value. At $a=-1/4$, $h$ has pole order one, $b,d$ are bounded, and $x$ has pole order three. At $a=\infty$, $h$ has pole order seven, $b,d$ have pole order six and $x$ has pole order nine. In both cases $x^6$ dominates. These orders are given before multiplying by any common ramification index on the chosen branch. This proves dominance, since the branch of the fiber product of the mark and the curve of $L$ projects dominantly to the mark.

At the generic points of these marks the pullback by $L$ is unramified since $\delta$ is nonconstant along them. On a geometric generic $W$ fiber the indicated horizontal components give simple marked points by separability. The function $D$ has a simple pole at the first mark, giving degree two on adjoining $s$. It is a unit at the second mark. There $a^4(1+4a)^5$ has order five, giving degree six on adjoining $\xi$ even after the quadratic extension.

## Application to horizontal forms

Descend the finite data to a finite extension of $\mathbb C(S)$, enlarging it if necessary to have a geometrically integral model over this field. Let $C_0$ be the smooth projective curve with that field. Take a smooth projective model of the resulting threefold, including $Y^6=(4S^6-W^2)/27$. The integral geometric generic fiber result gives relative algebraic closure of $\mathbb C(C_0)(W,Y)$ in its function field. Indeed this is just a further extension of the generic value field. The field $\mathbb C(C_0)(W,Y)$ is that of
$$
             C_0\times G,\qquad G\colon\ \eta^6=(4-\nu^2)/27,\qquad
             \eta=Y/S,\quad \nu=W/S^3 .
$$
Thus a two-form $g\,dU\wedge dW$ with $g$ algebraic over $\mathbb C(U,W)$ descends to this product. If holomorphic upstairs it is holomorphic on the product. For example resolve the map, take a general surface section generically finite over the product and trace back the holomorphic form, dividing by the degree.

The smooth curve $G$ is dominated by a Fermat sextic via a scalar times a cube for $\nu$ and a scalar times the other coordinate for $\eta$. Hence the [product obstruction](cyclic-prym-cm.md#a-product-obstruction-without-varying-k) kills every such holomorphic image in the protected space under any rational algebraic correspondence raising bidegree by $(1,1)$. The same holds after tracing back down a finite extension of the $S$ field. If $C_0$ is rational the form already vanishes. This argument does not address arbitrary rational two-forms with singularities.

## Replay

Run `python3 -B research/cyclic-triple-residual/cyclic_prym_fibers.py`. It checks the coefficient identities, the good marks and the exceptional substitution. The use of the places and the conclusion for holomorphic forms are geometric arguments for review.

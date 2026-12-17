# The rational mark on the special line

**Result on the characteristic-five chart only.** Keep the [surface and projection](cyclic-prym-quartic-five.md), with function field $K=k(\mathcal S)$ over an algebraically closed field $k$ of characteristic five. Use the surface form $\beta$ and the two plane functions $U,V$ there. They give a plane trace of $\beta g$ equal to $4$ in units of $dU\wedge dV$. Adjoin the free parameter $q$ and put
$$
   \delta=12p^3+81q^2,\quad t_0=-12p^3/\delta,\quad
   J_0=p^2q/\delta,\qquad \Lambda_5=\beta\wedge dt_0/J_0 .
$$
Here $p\in K^\times$. We study the [unframed trace test](cyclic-prym-plane-trace.md#a-rational-solution-on-the-surface-chart-at-five) for $t\in K(q)$ separable and nonconstant in $q$. Keep $U,V$ and impose the proportionality condition
$$
                              d_i=t^i d_0.                            \tag{1}
$$

For a **polynomial** $P\in K[q]$ and $t=-12P^3/\delta$, the complete list admitting a nonzero trace under (1), up to multiplying $P$ by a cube root of unity, is
$$
                     \boxed{\quad p,\qquad p+9q^2/p^2.\quad}           \tag{2}
$$
The second is genuinely a different rational function $t$, but comes from an endomorphism of the first elliptic point. It gives trace **$2$** in the convention below. The general rational answer consists of the self-isogenies described below. Thus no nonconstant polynomial perturbation $P=p+q^2\delta f$ with $f\in K[q]$ works under (1). There is no restriction here on deformations that disappear in the reduction, or on a general four-entry syzygy. These are results for review. Prepared with OpenAI Codex assistance.

## Removing the proportional entries

Over $\overline K$ take the curve $C$ with
$$
               r^6=\delta,\qquad
       e_0=(x_0,y_0)=(\alpha p/r^2,9q/r^3)\in E,\qquad
       \alpha^3=-12,\qquad E\colon y^2=1+x^3 .
$$
The curve is integral by the simple zeros of $\delta$. It is the genus-two double cover of the $r$-line given by $81q^2=r^6-12p^3$. The map $e_0$ has degree two, with deck involution $(q,r)\mapsto(-q,-r)$, as is also seen by recovering $r^2,q/r^3$. The simultaneous choices of roots of constants have no effect on the list.

For any rational $t$ in the question, existence in (1) is equivalent to
$$
        t=x(\phi e_0)^3,\qquad
        \phi\in\operatorname{End}_k(E),\quad 5\nmid\deg\phi ,
                                                                    \tag{3}
$$
where $\phi$ commutes with $(x,y)\mapsto(\zeta^{-2}x,\zeta^{-3}y)$ for a primitive sixth root $\zeta$. In particular the function of $q$ is obtained by a rational function of $t_0$ with constant coefficients, since $x^3$ is the quotient by this cyclic group.

To prove necessity, write $F=\delta t^4(1+t)^3$. On the generic $q$-line the integrality conditions for $i=0,3$ together say that $d_0^6/F$ has no poles. Indeed one may allow order $18$ above the pole of $t$, but there the factor $t^{18}$ in the last test uses this full allowance. At every other point the first test suffices. The plane variables are constant on this line. Hence $d_0^6/F\in K^\times$.

Over $\overline K$ take $h\in\overline K(q)$ with $h^6=F$ and put $w=h/r$. We get a point
$$
                 e=(x,y)=
          \left(\frac{w^2}{t(1+t)},\frac{w^3}{t^2(1+t)}\right)
                    \in E,\qquad x^3=t,\quad x^2y=w .
$$
The corresponding morphism $C\to E$ is equivariant for $r\mapsto\zeta r$ with the action in (3). At both points with $r=0$ its value must be the origin $O$, the only common fixed point. Now $e(q,r)+e(-q,r)$ factors through the rational $r$-line and is constant. At $r=0$ that constant is $O$. Also $e(q,-r)=-e(q,r)$. Thus $e$ factors through $e_0$. The resulting morphism $\phi$ fixes $O$ and is an endomorphism. It is defined over $k$ by rigidity. For instance its values on all prime-to-five torsion points belong to $E(k)$, so every automorphism of $\overline K$ over $k$ preserves the morphism by density. Equivariance gives the commutation relation.

Write $w_\phi=x(\phi e_0)^2y(\phi e_0)$. The function $r w_\phi$ is invariant under the six rotations of $r$, hence belongs to $K(q)$. Every $d_0$ under consideration is a multiple $g' r w_\phi$ with $g'\in K$ by taking sixth powers. The isogeny is separable by separability of $t$. At fixed $K$ we have
$$
         \frac{dt}{r w_\phi}=c_\phi\frac{dt_0}{J_0},
                \qquad c_\phi\in k^\times ,
$$
since $dt/w_\phi$ is the pullback of $3\,dx/y$ and $r x_0^2 y_0=9\alpha^2 J_0$. The equality may be wedged with $\beta$ even though $p$ is a surface function. Comparing degrees of the maps to the $t$-line gives $[K(q):K(t)]=2\deg\phi$. In the trace through $K(t)$ the first step is therefore multiplication by $2\deg\phi$ on a function pulled back from $K$. Nonzero trace requires $5\nmid\deg\phi$.

Conversely take any such endomorphism. Choose $g'=g$ from the plane trace. Then $d_i^6/F=t^{6i}g^6$ has the required degree bounds by pullback from the surface and $6i\le18$. The total scalar is $2\deg\phi\cdot 4/c_\phi$, which is nonzero. This proves (3).

## Restricting the poles

When $t=-12P^3/\delta$ with polynomial $P$, the poles of $x(\phi e_0)$ lie over $r=0$ or $q=\infty$. Their images under $e_0$ belong to
$$
                             O,\quad(0,1),\quad(0,-1).
$$
These form a subgroup of order three by the flex tangent at $(0,1)$. Since $e_0$ is surjective and the isogeny separable, the kernel is trivial or this subgroup. The automorphisms preserving the origin are the six rotations in (3). In the other case the endomorphism is the degree-three quotient $1-[\omega]$ followed by such an automorphism, where $[\omega]\,(x,y)=(\omega x,y)$ for a primitive cube root. This quotient has the displayed kernel and is separable by its differential. The chord law gives
$$
        x((1-[\omega])P_E)=
               \frac{x(P_E)^3+4}{(1-\omega)^2 x(P_E)^2}.
$$
Cubing and using $(1-\omega)^6=-27$ gives $t=-(t_0+4)^3/(27t_0^2)$. This is exactly the second choice in (2).

For that choice put $G=1+6q^2/p^3$ and $J_1=P^2 qG/\delta$. Then
$$
            \delta-12P^3=-243 q^2 G^2,\qquad
                    \frac{dt}{J_1}=-3\frac{dt_0}{J_0}
                           \pmod{dp}.
$$
Consequently $d_i=t^i J_1 g$ gives trace $(6/(-3))\cdot4=2$ modulo five. For $P=p$ the earlier $d_i=t_0^i J_0 g$ give $2\cdot4=3$. Composing the characteristic-zero mark at $y=0$ with this same isogeny still gives zero pairing, since it only scales the elliptic differential.

## The three subspaces on the first line

There is a short positive example for [the interpolation calculation](cyclic-prym-three-values.md) on the generic $q$-line. Here work with relative top forms on this line and $D=\operatorname{div}\delta$. Then $K_{\mathbb P^1}+\lceil D/6\rceil$ is trivial with generator $dt_0/J_0$, since at fixed $p$ this differential is $1944p\,dq/\delta$. For $t=t_0$, the three divisors $Z_i$ in that calculation are the point at infinity of $q$, the point $q=0$, and the two zeros of $\delta$, respectively. Thus in polynomials of degree at most two
$$
                W_0=\langle 1,q\rangle,\qquad
                W_-=\langle q,q^2\rangle,\qquad
                W_\infty=\langle\delta\rangle .
$$
The prescribed $A_0$ in this trivialization is the nonzero constant $-12p^3$, while the sum of the two intersections is $\langle q\rangle$. This calculation is on the relative line. It does not assert that testing only a generic line decides the full threefold problem.

## Verification

Run with Python 3.10 or later, SymPy and PyYAML.

~~~sh
d=research/cyclic-triple-residual
for t in quartic_five plane_trace three_values; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

The last replay checks the chord and differential formulas, degrees and trace constants, the three subspaces and their separating relation. The classification and geometric implications are mathematical arguments for review.

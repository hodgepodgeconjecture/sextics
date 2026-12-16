# A free orbit of nodes on the protected sextic

For the [protected equation](../../data/cyclic-triple-residual/instance.rec) the model $7F=0$ over $\mathbb Z_p$ at
$$
                          p=209306897
$$
is regular with precisely **18 geometric ordinary double points** in the special fiber. They form a free orbit for the diagonal group of order 18. The relevant feature for an inertia test is that there is one copy of each group character in the permutation module. We give the calculation from the original polynomial. The prime was found by elimination in characteristic zero and extraction of a prime divisor. Only elimination in characteristic $p$ and one evaluation modulo $p^2$ are needed to verify it.

## Proper coordinate supports

Write $(u,v,T,x,y,w)$ for the six coordinates and $k=5/7$. For a nonempty proper coordinate support $I$, keep only the mixed monomials with support in $I$. Denote their exponent vectors by $e$ and their values at the point by $t_e$. If a coordinate in $I$ is missed by all these monomials, the logarithmic derivative there cannot vanish. Otherwise the necessary equations are
$$
           P_i=-\frac k6\sum_e e_i t_e,\qquad
           t_e^6=\prod_{i\in I}P_i^{e_i},
$$
where $P_i$ is the sixth power of coordinate $i$. This follows from the logarithmic derivatives in the nonzero coordinates only.

Of the 62 supports, 52 fail coverage. Five, one and four have respectively one, two and three surviving monomials. Normalize the first $t_e$ to one. In the first case one gets a nonzero constant, in the second a unit gcd and in the third a unit gcd of two resultants, pairing the first equation with the other two and eliminating the last variable. This excludes points over the algebraic closure too.

## Torus

Set $T=1$ and use the monomials
$$
  A=u^3,\quad B=uyw,\quad C=vxy,\quad E=u^2xyw^2,\quad H=uvy^3w.
$$
In this calculation $A$ is a local variable, separate from the protected source. Put $V=v^6,\ X=x^6,\ Y=y^6,\ W=w^6$. Thus
$$
     F=1+A^2+V+X+Y+W+k(A+B+C+AC+E+H).
$$
On this torus $A,B,C,E,Y$ give a finite étale cover of the torus of invariant values, of degree 18. Indeed one chooses $u^3=A$, $y^6=Y$, then $x=Ey/B^2,\ w=B/(uy),\ v=C/(xy)$. Each is a group orbit since multiplication of $T$ by a cube root and the order-six action with weights $(2,0,0,3,3,1)$ in record order fix these values after dehomogenizing. The action is free as $v$ has weight zero for both actions and $w$ has order-six weight one.

Use $s=A+B$ and $B$. Taking in turn the logarithmic derivatives in $T,u,w,y,x,v$ gives
$$
\begin{aligned}
 C&=-2/k-s, & U=2E+H&=-6A^2/k-B-3A(1+C),\\
 W&=A^2+kA(1+C)/2, & R&=A^2W,\qquad Y=B^6/R,\\
 E&=(6Y/k+B+C(1+A)+3U)/5, & H&=U-2E,\\
 X&=-k(C(1+A)+E)/6, & V&=-k(C(1+A)+H)/6.
\end{aligned}
$$
Here $Y$ also uses the monomial identity for $B^6$. Put lower case $e,h,x_0,v_0$ for $R$ times $E,H,X,V$. The three monomial identities $EH=B^3C$, $XYV=C^6$, $E^6Y=XB^{12}$ require vanishing of
$$
            eh-R^2B^3C,\qquad x_0v_0 B^6-R^3C^6,\qquad
            e^6-x_0B^6R^6 .
$$
The monic gcd of the two resultants in $B$ pairing the first polynomial with the others is
$$
          s^{108}(s-1)^{36}(s+14/5)^6(s-81454705).
$$
The third factor forces $C=0$. For $s=0,1,81454705$ the three-polynomial gcd after specialization is respectively $B^6,B^2,B-34313864$. This leaves just
$$
        (A,B,C,E,Y)=(47140841,34313864,2268051,28839175,83847592).
$$

## Checking the lift

Interpret the displayed representatives as units modulo $p^2$. They lift to geometric coordinates over an unramified extension by the torus description. Use the monomial identities to reconstruct all twelve terms of $7F$ on such a lift. Write $D$ for the diagonal of their values including coefficients, $N$ for the matrix of their exponents in the five affine coordinates. The replay checks all six logarithmic derivatives modulo $p$ and gives
$$
        \det(N^t D N)=25725008\bmod p,\qquad
        \operatorname{tr}D=p\cdot134723294\bmod p^2.
$$
The first is the determinant of the logarithmic Hessian, nonsingular in odd characteristic. The second is the value of $7F$ and is independent modulo $p^2$ of the chosen lift of a critical point. Hence the special singularities are ordinary nodes and the local defining equation has a nonzero linear uniformizer term in the total space. Elsewhere on the special fiber the morphism is smooth, and the generic fiber is smooth by the [good-prime check](cyclic-prym-fixed.md#good-reduction-and-the-first-graded-piece).

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_node.py
~~~

The [replay](cyclic_prym_node.py) uses Python 3.10 or later with python-flint (tested with 0.9.0), NumPy, SymPy and PyYAML. It checks primality by trial division, both eliminations, the exponent change on all terms, the gradients and the two displayed local invariants. It gives no support or certificate. Prepared with OpenAI Codex assistance.

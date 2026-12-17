# Double roots at twelve coordinate points

**Result for review on the [fixed member](../../data/cyclic-triple-residual/instance.rec).** Use spatial order $(u,v,x,y,w)$ and the [weighted line scheme](cyclic-prym-delta.md). Put $k=5/7$. For $\rho^6=-1$ consider the endpoints
$$
              b_x=(0,1,\rho,0,0),\qquad b_w=(0,1,0,0,\rho).
$$
There are curves in the bad locus of the [marked double-root incidence](cyclic-prym-delta-twists.md) over these points. **None can supply the required elliptic quotient**, either on the cover ordering the three roots or on the cover marking one root and adjoining $\sqrt[3]\Delta$. This concerns the exceptional curves over the generic points of those families. Other bad curves have not been excluded. Prepared with OpenAI Codex assistance.

## Lines with the double root held fixed

Write $Z=p t^2+q t^3$ in the chart $v=1$ with the endpoint at $t=0$. We only need positive-dimensional families of distinct lines with $Z$ nonzero.

At $b_x$ tangency to $M=0$ forces the $x$ direction to vanish. Use spatial direction $(u,0,0,y,w)$. The equations in orders three through six of $F=Z^2+LZ+M$ are
$$
\begin{aligned}
   k\rho y p&=0,\\
   p^2+k\rho y(u^3+q)&=0,\\
   k u w y(\rho u w+y^2)+p(2q+k(u^3+uyw))&=0,\\
   u^6+w^6+y^6+q^2+k(u^3+uyw)q&=0.
\end{aligned}
$$
At $y=1$ we have $p=0,q=-u^3$. The remaining two equations have only finitely many common solutions. Indeed $(2-k)u^6+w^6+1-ku^4 w$ is coprime to $u w((u w)^6+1)$.

At $b_w$ tangency forces the $w$ direction to vanish. Use spatial direction $(u/\rho,0,x,y,0)$ and put
$$
  Q(u,x,y)=k y(u+x),\qquad H(u,x,y)=k u y(u x+y^2).
$$
The letter $H$ here is a quartic. Orders zero through three vanish. The last three equations are
$$
 p^2+Qp+H=0,\quad (2p+Q)q+A p+R=0,\quad q^2+Aq-u^6+x^6+y^6=0,
 \qquad A=k u^3/\rho^3,\quad R=k u^3xy/\rho^3.                      \tag{1}
$$
We have used $\rho^6=-1$. First take $y=1$ throughout (1), and set
$$
 B=Q^2-4H,\qquad C=k u^3(Q-2x),\qquad D=(4-k^2)u^6-4(x^6+1).
$$
Then
$$
            (2p+Q)^2=B,\qquad (2p+Q)(2q+A)=C/\rho^3,\qquad
                       G=BD+C^2=0 .                                  \tag{2}
$$
The locus $B=0$ has only finitely many solutions since $\gcd(B,C)=1$ and both $p,q$ solve monic quadratics. Off this locus the line scheme with this fixed double root is an étale double cover of $G=0$, by recovering $2p+Q$ and then $q$. The polynomial $G$ of degree nine is coprime to its $x$ derivative and to $H$. Thus on every curve component the three equations (1) have independent differentials generically and $p$ is generically nonzero. In particular each such general line has just a double root at $b_w$.

In both endpoint cases $y=0$ forces $p=0$. Allowing a change of direction coordinate and omitting finitely many lines, all positive-dimensional families remaining are therefore
$$
  \begin{array}{c|c|c}
           &\text{spatial line}&Z\\ \hline
    b_x &(t,1,\rho,0,\lambda t)&q t^3\\
    b_w &(t,1,\lambda t,0,\rho)&q t^3
  \end{array}
      \qquad 1+\lambda^6+kq+q^2=0 .                                 \tag{3}
$$
In writing the second row we have returned to $u=t$ as the actual spatial coordinate. The parameters $q$ and $\lambda$ are nonconstant on every component. We treat (3) in the [triple-root calculation](cyclic-prym-delta-triples.md).

## Transverse node for the ordinary double roots

Use an ordinary double root in (1) at the general point of any component with $y=1$. To study the **unmarked** line scheme choose the coordinates
$$
 \left((U+u t)/\rho,\,1,\,V+x t,\,Y+t,\,\rho+h+l t\right),
           \qquad Z=z+p t^2+q t^3 .
$$
Centering at a critical point of the cubic is étale here since $2p\ne0$. The discriminant has the same divisor locally as $z$, since its linear coefficient in $z$ at zero is $-4p^3$. This also applies when the remaining root is at infinity.

Write $F_i$ for the coefficient of order $i$. At $U=V=Y=h=l=z=0$ the first two differentials are $6\rho^5 dh,6\rho^5 dl$. The differential of $F_2$ is $(2p+Q)dz$. The last three equations have independent differentials in $u,x,p,q$ by (2). Thus one can solve these six equations, keeping one parameter along the curve and three variables $U,V,Y$.

To compute $F_3$ to first order and $z$ to second order, set
$$
  G_0(t)=H(U+t u,V+t x,Y+t)+p t^2 Q(U+t u,V+t x,Y+t).
$$
Write $[t^3]G_0=L^{\mathsf t}b$ and $[t^2]G_0=b^{\mathsf t}N b/2$ with $b=(U,V,Y)^{\mathsf t}$. Then on the six solved equations
$$
           F_3=L^{\mathsf t}b+O(b^2),\qquad
           z=-\frac{b^{\mathsf t}N b}{2(2p+Q)}+O(b^3).
$$
Indeed $h,l,z$ are of order at least two. The first derivatives just used at $b=h=l=z=0$ hold for all the high parameters $u,x,p,q$, so adjusting them makes no other contribution to these terms.

The [replay](cyclic_prym_delta_doubles.py) takes the determinant
$$
           J=\det\begin{pmatrix}N&L\\ L^{\mathsf t}&0\end{pmatrix}
$$
and checks exactly over $\mathbb Q$ that $G$ is coprime to $\operatorname{Res}_p(p^2+Qp+H,J)$ of degree sixteen. Thus $J\ne0$ at the general point on **every** curve in question, over the algebraic closure as well. This implies $L\ne0$ and $N$ restricts nondegenerately to its kernel. The unmarked line threefold is smooth there, and $z$ has a transverse ordinary node along the curve. This is a bad curve for the marked incidence, since at an ordinary double root that incidence is the discriminant divisor locally.

Over the algebraic closure of the curve field we may write $z$ as a product of two regular parameters on the completed transverse surface, by the formal Morse lemma. The cover ordering the roots separates the simple root and takes a square root of this product. For the other cover, marking the simple root requires only a cube root of the product. Marking a colliding root takes both the square and cube root, equivalently a sixth root. Units have roots in this completion. The surface equations $r^m=ab$ for $m=2,3,6$ have only rational exceptional curves on resolution, by the chain resolution of the $A_{m-1}$ singularity. Thus the [necessary exceptional curve](cyclic-prym-delta-twists.md) cannot occur over the general point here.

## Replay

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_delta_doubles.py"
python3 -B "$d/cyclic_prym_delta_triples.py"
~~~

Use the [discriminant dependencies](cyclic-prym-delta.md#replay). The first script checks both endpoint restrictions in the original equation, all indicated gcds, the linearization and the Hessian in the ordinary case. The second checks the [two triple families](cyclic-prym-delta-triples.md). The geometric arguments are for review. These tests give no positive pairing or Lean certificate.

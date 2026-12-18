# Exceptional curves of a degree-one del Pezzo surface

**Construction for review at the protected coefficient.** Over the quartic pair parameter, restrict to a general line in the ordinary plane. Completing the square in $T^3$ gives a degree-one del Pezzo surface. Its 240 exceptional curves give a finite supply of sections. On one component the elliptic lifts of these sections sweep the pair space. The compact calculation in the [companion note](cyclic-prym-exceptional-trace.md) identifies all 26 negative directions with **normal motions of a threefold in a fixed product of four curves**.

The field test here is equivalent to the [protected certificate](../../data/cyclic-triple-residual/instance.rec), hence to the [full wave equation (8)](cyclic-prym-wave.md#the-moving-term). We have a nonzero transfer, and still need a supported relation. The calculation uses the moving presentation idea of the [off-paired proof by `fqlx`](https://github.com/hodge-computer/sextics/blob/01e2d01b0cf5a2fba39c1446c5fc478a3decb18f/data/off-paired/solution.md) and the [fixed elliptic product method](cyclic-prym-frame-product.md). [Replay](cyclic_prym_exceptional_lines.py). Prepared with OpenAI Codex assistance.

## A del Pezzo surface on each line

Use $\mathbb C$, $k=5/7$, original variables $(u_0,v_0,T,x_0,y,w_0)$, and the [quartic pair incidence](cyclic-prym-pairs.md#a-varying-pair). Write
$$
 \begin{gathered}
 t=v_0,\quad x=x_0,\quad R=u_0w_0,\quad Z=T^3,\quad L=k(Z+txy),\\
 z=j+1/j,\qquad \nu=j-1/j,\qquad w=\nu^2=z^2-4,\quad
 C=1+k^2/w,\quad h=1+2k/w .
 \end{gathered}
$$
Work over the independent parameters $j,s,c$, with $x=st+cy$. In the chart $y=1$ the pair equation is
$$
 \begin{aligned}
 G&=CZ^2+k(R+htx)Z+Q,\\
 Q&=t^6+x^6+1+k^2t^2x^2/w-zR^3+kx R^2+ktR .
 \end{aligned}                                                         \tag{1}
$$
Homogenize to degree six in $(t,y,R,Z)$ of weights $(1,1,2,3)$. Completing the square makes this a double cover of the quadratic cone. The surface is smooth generically. For example at $z=1,s=c=0$ modulo five the equation is diagonal with all four coefficients units, so its cone is smooth away from the origin. It avoids the two singular coordinate points of the ambient space. These are open conditions lifting to characteristic zero. The anticanonical bundle by adjunction is $\mathcal O(1)$ and its square is one.

By the classical classification of smooth del Pezzo surfaces over an algebraically closed field of characteristic zero this is a blowup of the plane at eight points. Recall the count of exceptional curves. Besides the eight exceptional divisors, use the degree $l$ and multiplicities $m_i$ of a plane curve. The equations are $\sum m_i=3l-1,\ \sum m_i^2=l^2+1$. Cauchy–Schwarz gives $l\le7$, with equality requiring nonintegral equal multiplicities. In degrees one through six the solutions, up to permutation and omitting zeros, are
$$
       1^2,\quad 1^5,\quad 2\,1^6,\quad 2^3\,1^5,\quad 2^6\,1^2,
                              \quad 3\,2^7 ,
$$
where exponents count entries. Each class is effective by Riemann–Roch and vanishing of the Serre dual space by negative anticanonical degree. It is reduced and irreducible by anticanonical degree one, and is a smooth rational curve by adjunction. Negative square gives uniqueness. This gives $8+28+56+56+56+28+8=240$.

On an exceptional curve the pencil $[t:y]$ has degree one with no common zero. Indeed a constant ratio would put the curve in an anticanonical member, impossible by degree one and different self-intersections. Thus every curve is a section
$$
                    R=r(t),\quad Z=P(t),\quad G=0,                     \tag{2}
$$
with $r,P$ of degrees at most two and three. Conversely any such section has anticanonical degree one and self-intersection $-1$. In particular (2) consists of seven equations in seven coefficients. The count here is on the geometric surface. No transitivity assertion on the 240 sections is needed.

## The threefold of sections

Use one component over $j,s,c$. Denote coefficients by $r_i,P_i$ in ascending order. Put
$$
     U=G_R,\qquad V=G_Z,\qquad f=G_x
$$
before substituting the section, holding the other arguments fixed. Require $\deg U=4,\deg V=3$, and $\gcd(U,V)=1$. Then
$$
                    U\dot r+V\dot P=-\dot G                            \tag{3}
$$
is invertible in the seven coefficients for every right side of degree at most six, by coprimality. Subscripts $s,c,z$ on section data denote derivatives. In particular $r_c,P_c$ use $\dot G=f$, and $r_s,P_s$ use $tf$. Subtracting gives
$$
                t r_c-r_s=\kappa V,\qquad \kappa=\frac{(r_c)_2}{V_3}.
                                                                         \tag{4}
$$
Require $\kappa\ne0$, $P$ a separable cubic and the open conditions at the seed below.

To mark the elliptic curve, order the roots $a,b,d$ of $P$ and set
$$
              g=\frac{b-a}{d-b},\qquad J=g(d-a),\qquad
                       m^3=-P_3 J^2(d-b).
$$
Let $\mathcal B$ be a smooth projective model after these adjunctions on the chosen component. On the fixed elliptic curve
$$
                     E\colon u^3=v(v-1),\qquad \eta=dv/u^2,
$$
the substitution
$$
             t=\frac{dgv+a}{gv+1},\qquad T=\frac{m u}{gv+1}             \tag{5}
$$
gives $T^3=P(t)$, with $dt/T^2=(J/m^2)\eta$ relatively. It is an isomorphism of the smooth proper curves. The parametrized point has $x=st+c$, $R=r(t)$. Use the equations in homogeneous coordinates at $t=\infty$.

The map from $\mathcal B\times E$ to the pair space is dominant and generically finite on the component of the pair space in the [quartic construction](cyclic-quartic-pairs.md#the-six-pairs). Indeed the Jacobian of $(x,R)$ at fixed $t,z$ in $s,c$ is (4). Also the pair equation at general $j$ is geometrically integral, by the [smooth weighted sextic description](cyclic-quartic-birational.md#the-generic-fiber). The simple volume from the original sextic, traced along the pair incidence, is up to a nonzero constant
$$
    \frac{dt\wedge dx\wedge dR\wedge dz}{3\nu T^2 V}
        \quad\longmapsto\quad
           \frac{\kappa J}{3\nu m^2}\,\eta\wedge ds\wedge dc\wedge dz.   \tag{6}
$$
This uses the [pair residue calculation](cyclic-prym-pairs.md#a-varying-pair) and (4). It uses **both** roots in the pair, with all cube roots in the incidence. The sum over all four quartic roots instead is zero.

## Three small field tests

Use any one of $M=tx,t,r(t)$, corresponding respectively to $v_0x_0,v_0y,u_0w_0$. In
$$
               M_*(v)=(gv+1)^2 M\left(\frac{dgv+a}{gv+1}\right)
$$
use the affine polynomial in $t$ on the right. Write $m_i^*$ for the three coefficients. Put
$$
           \Phi_M=\frac{\kappa J}{\nu m^4}\,(2m_0^*+m_1^*+2m_2^*)\,
                                               ds\wedge dc\wedge dz .
$$
Then a certificate exists if and only if
$$
           \boxed{\qquad
                \Phi_M\wedge\frac{v\,dv}{u^4}
                 \ \text{is exact on the field of }\mathcal B\times E .
                        \qquad}                                        \tag{7}
$$
Indeed [the quadratic test](cyclic-prym-dual.md#a-single-differentiation-in-the-original-coordinates) uses $(M/T^2)\Omega_X$ on the original sextic. The multiplier is unchanged on all fibers of the pair incidence over $T,t,x,R$. The reverse correspondence returns a nonzero multiple by the quartic trace, and finite pullback reflects field exactness by trace. Now (5)–(6) give the assertion by the identities
$$
         3d(1/u)=(1-2v)\,dv/u^4,\qquad
         3d(v/u)=(v^2-2v)\,dv/u^4 .
$$
The coefficients times the base volume are closed by dimension. The differential $v\,dv/u^4$ has just one double pole over $v=1$, with zero residue. It is nonexact since there is no rational function with just a simple pole there. Its character is opposite to that of $\eta$.

## Choosing and checking the component

Use the following specialization modulo 13, with $k=10$ there,
$$
 \begin{aligned}
 (j,z,\nu,s,c)&=(6,4,8,9,5),\\
 r&=t^2+10t+10,&P&=9t^3+9t^2+t+1,\\
 (a,b,d,g,J,m)&=(6,7,12,8,9,6).
 \end{aligned}
$$
Here $U=t^4+4t^3+4t^2+4t+5$, $V=12t^3+2t^2+5t+6$ are coprime. We have $r_c=t^2+9t+9$, $\kappa=12$. The three coefficients in $\Phi_M$ are $2,3,10$. For the [compact comparison](cyclic-prym-exceptional-trace.md) the two polynomials $r,L$ are coprime, and the sextic
$$
                      (jL/\nu)^2-4j r^3
$$
has degree six, is squarefree and is prime to $P$. All checks follow from the [exact replay](cyclic_prym_exceptional_lines.py). The Jacobian in (3) is a unit. Thus the section lifts with $j,s,c$ independent, with the root and scale choices lifting by simple roots. We can take the component defined by this germ over algebraic numbers. The nonvanishings hold there in characteristic zero. The prime 13 is used for the local calculation. The count above uses the classification in characteristic zero.

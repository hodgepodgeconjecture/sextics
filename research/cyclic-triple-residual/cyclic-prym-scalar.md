# A scalar equation along a sextic pencil

**Equivalent construction for review.** One scalar differential operator in one parameter, taken modulo divergences along its fibers, suffices for the [fixed member](../../data/cyclic-triple-residual/instance.rec). There are four rational coordinates. A solution needs one scalar and one tangent field, and (6) reconstructs a [strict certificate](cyclic-prym-strict.md) with no integrations. The homogeneous equation has explicit solutions with moving poles and **nonzero** relative classes at the actual coefficients. The inhomogeneous equation is solved here on a smooth split example in the same character. The protected source remains open.

This develops the [strict normalization](cyclic-prym-strict.md) and the construction of [moving contributions to the full wave problem](cyclic-prym-wave.md#the-moving-term). The coincidence kernel below uses a second-order operator dual to the one in the source variable. The two operators have different first-order and constant terms. Prepared with OpenAI Codex assistance. See the [exact replay](cyclic_prym_scalar.py).

## The rational test

Use $F=T^6+LT^3+M$ and $A=u^3x^3$ as in the [term field](cyclic-prym-strict.md#the-term-field), $k=5/7$. On the slice $L=1$ put
$$
  a=u^3,\quad b=uyw,\quad c=vxy=1/k-a-b,\quad j=x/y,\quad q=v^3 .
$$
Here $q$ denotes a variable. The pole parameter in the formal contract stays one. Take $K=\mathbb C(a,b,j,q)$ and define
$$
\begin{aligned}
 t&=4M=4\big(q^2+Bq+C+N/q\big),\\
 B&=\frac{b^6 j^3}{a^2 c^3},\qquad
 C=a^2+k(ac+bc/j+b^2 j),\qquad N=c^3(j^3+j^{-3}),\\
 \omega&= c j q^{-4/3}\, da\wedge db\wedge dj\wedge dq.                 \tag{1}
\end{aligned}
$$
Thus $t$ is $4M/L^2$ in homogeneous coordinates, reciprocal to the ratio used in the two-component equation. Only logarithmic derivatives of the density of $\omega$ occur. All operators act rationally.

Choose **any** derivation $\Delta$ of $K$ with $\Delta t=1$, for example $\partial_q/t_q$. Put
$$
 \nabla f=\operatorname{div}_\omega(f\Delta),\qquad
 \mathcal L=18t(t-1)\nabla^2+(15t-6)\nabla-1 .
$$
Seek $R\in K$ and a field $U$ on $K$ with
$$
 \boxed{\quad U(t)=0,\qquad \mathcal L R-6\nabla 1
                         =\operatorname{div}_\omega U .\quad}         \tag{2}
$$
There are no other pole conditions. Equivalently, use just $R$ in the $\mathbb C(t)$-space
$$
       \mathcal V=K/\{\operatorname{div}_\omega U: U(t)=0\}.
$$
Here $\nabla$ is independent of the choice of $\Delta$ and is a connection in $t$. Indeed changing $\Delta$ adds a tangent divergence. Also
$\operatorname{div}_\omega[\Delta,U]=\nabla\operatorname{div}_\omega U-\operatorname{div}_\omega((\operatorname{div}_\omega\Delta)U)$
and $[\Delta,U]$ is tangent. Geometrically, multiply by the relative volume $\omega/dt$ to interpret this quotient in degree three de Rham cohomology of the function field over $\mathbb C(t)$, after adjoining the cube root and taking its character. This interpretation follows by writing relative two-forms as contractions of the relative volume. Averaging projects primitives to the same character.

For implementation, take $\Delta=\partial_q/t_q$. Write $H=cj q^{-4/3}$. The permitted right sides of (2) are precisely the sums for $i=a,b,j$ of
$$
     \partial_i f_i+(\partial_i\log H) f_i-\nabla(t_i f_i),
         \qquad \nabla g=H^{-1}\partial_q(Hg/t_q).
$$
In particular $\nabla(t_q q^{n+1})=(n-1/3)q^n$ for every integer $n$.

One can replace $A$ by any source $A_0+T^3 A_3$ of the same characters, of homogeneous degrees $6,3$ in the two slots. With
$$
    f=A_0/A,\qquad g=A_3/(2A)\qquad (L=1)
$$
replace $6\nabla 1$ in (2) by
$$
                        6\nabla f-(6t\nabla+1)g .                      \tag{3}
$$
For example $T^3uvw$ has $f=0,\ g=bq/(2ac^2j)$. On the fixed member a solution for any one nonzero [box label](cyclic-prym-fixed.md#labels-and-consequences) of these characters suffices.

## Derivation and reconstruction

Start with the [two lifts (4)](cyclic-prym-strict.md#two-divergence-free-fields). Write $Z_1=V,\ Z_2=V-LW/2$, with components homogeneous of degree one, and $P_1=M,\ P_2=M-L^2/4$. For the general source the equations are
$$
\begin{aligned}
 Z_1(P_1)&=A_0,\qquad Z_2(P_2)=A_0-L A_3/2,\\
 \operatorname{div} Z_1&=(Z_1-Z_2)(\log L)/3,\qquad
 \operatorname{div} Z_2=-2\operatorname{div}Z_1 .
\end{aligned}                                                         \tag{4}
$$
Indeed the coefficient of $T^3$ in the strict equation now gives $V(L)+W(P_2)=A_3$.

The slice coordinates are obtained by solving for $u,v,y$ using $u^3=a,\ v^3=q,\ y^2=c/(vj)$, then for $x,w$. In particular $w^6=B q$. On $L=1$ the order-six symmetry and the scalar cube roots give all 18 choices. The slice is rational before this finite quotient, by solving for $x$. The spatial volume contracted with spatial Euler $E$ gives a volume $\mu$ on the slice. Changing logarithmic coordinates from $u,v,x,y,w$ to $a,b,c,j,q$ has constant nonzero determinant. Thus $\mu$ is a constant times
$$
            uvxyw\,\frac{da\,db\,dj\,dq}{a b c j q}.
$$
Use $Auvxyw=a b c^2 j^2/v$ to see that $A\mu$ is $\omega$ up to a constant.

Write $Z_i=A(Y_i+e_i E)$ on $L=1$, with $Y_i$ tangent to the slice. After the character projection these $Y_i,e_i$ descend to $K$ by the 18 choices above. Conversely lift derivations uniquely through the separable extension, then extend the fields $Z_i$ homogeneously. More explicitly any spatial point is $\lambda$ times a point of $L=1$ after adjoining $\lambda^3=L$. Scale the field components by $\lambda$. The scalar cube root action makes the result independent of the choice. This gives rational fields.

Set $p_1=t,\ p_2=t-1,\ f_1=f,\ f_2=f-g$ and define
$$
              r_i=Y_i(t)/4,\quad \beta_i=r_i-f_i,\qquad
              e_i=-2\beta_i/(3p_i).
$$
The last equality is exactly the directional part of (4). Spatial volume is $\lambda^5 d\log\lambda\wedge\mu$ up to a constant, so $\operatorname{div} Z_i=A(\operatorname{div}_\omega Y_i+5e_i)$ on the slice. The remaining equations are
$$
     \frac14
     \binom{\operatorname{div}_\omega Y_1}{\operatorname{div}_\omega Y_2}
          =\frac16\begin{pmatrix}4&1\\2&3\end{pmatrix}
                    \binom{\beta_1/t}{\beta_2/(t-1)}.                \tag{5}
$$

In $\mathcal V$ the left entries are $\nabla r_i$. Subtract and put $R=r_1-r_2$. Then
$3\nabla R=\beta_1/t-\beta_2/(t-1)$ and $\beta_1-\beta_2=R-g$.
Solve these two scalar equations and substitute in either row of (5). Six times the left minus six times the right becomes $6\nabla f-(6t\nabla+1)g-\mathcal L R$.

Conversely let $U$ have divergence $\mathcal L R-6\nabla f+(6t\nabla+1)g$. Use actual rational functions, setting
$$
\begin{aligned}
      \beta_i&=p_i(R-g)-3t(t-1)\nabla R,\qquad r_i=f_i+\beta_i,\\
      Y_i&=4r_i\Delta+\tfrac23 U .                                    \tag{6}
\end{aligned}
$$
Now (5) holds identically since the **same** tangent correction cancels the error in each row. This recovers (4), then $V=Z_1,\ W=2(Z_1-Z_2)/L$. The strict field has spatial components $V+T^3W$ and $T$ component $U_T=-T W(L)/6$. Its denominator is legal by monicity in $T$.

## A moving pole on the fixed member

For the untwisted scalar operator $L_t=18t(t-1)\partial_t^2+(15t-6)\partial_t-1$, both choices of $h^3$ in $t=-4h^3(h^3+1)$ give a solution $h^2$. They are independent by the nonconstant ratio. For $s=-4q(q+1)$ let $G=q^{2/3}$ as a function of $s$ and let
$$
     B_G=(21s-12)G-18s(s-1)G'.
$$
Then $B_G'=20G$. The moving-pole identity is
$$
  L_t\!\left(\frac{G}{t-s}\right)
   =\partial_s\!\left(
        \frac{18s(s-1)G}{(t-s)^2}+\frac{B_G}{t-s}
                   \right).                                         \tag{7}
$$
For example the two sides have coefficients $36s(s-1)G,\ (57s-30)G,\ 20G$ in orders three, two and one. Conversely for arbitrary $G$ the left minus right is $(L_s G)/(t-s)$.

Use $t,s,b,j$ as separating coordinates, taking $\Delta=\partial_t$ with the other three fixed. In these coordinates let
$$
       \rho=\frac{c j q^{-4/3}}{t_a s_q},\qquad
       R=\frac{G}{\rho b j(t-s)},\qquad
       U=\frac1{\rho b j}
            \left(\frac{18s(s-1)G}{(t-s)^2}+\frac{B_G}{t-s}\right)
            \partial_s .                                             \tag{8}
$$
In these separating coordinates the volume (1) has density $\rho$ up to sign. The coefficients are rational since $G q^{4/3}=q^2$ and $G'/G$ is rational. Thus (7) gives $\mathcal L R=\operatorname{div}_\omega U$ on the protected member. It includes the double pole in the correcting field.

**The class of $R$ in $\mathcal V$ is nonzero.** The field $K(v)$ for $v^3=q$ is finite over $\mathbb C(t)(v,b,j)$ since $t$ is nonconstant in $a$ by (1). The relative form is pulled back, up to sign, from
$$
         \frac{v^2 ds}{t-s}\wedge\frac{db}{b}\wedge\frac{dj}{j},
                   \qquad s=-4v^3(v^3+1).
$$
If it were relatively exact, trace would make it exact already there. Extend the constants algebraically and take consecutive residues at a simple solution $s(v)=t$, $b=0$, $j=0$. The result is nonzero. Iterated residue kills exact forms, as one sees on Laurent series. Here the simple solutions are generic, away from $t=0,1,\infty$.

On the original cone the pole $t=s$ amounts to $F|_{T=v}=0$ in the spatial variables. Formula (8) is a homogeneous solution and supplies **zero** inhomogeneous source. In particular prescribing this moving pole and its nonzero relative residue alone does not solve (2). More generally, a factor depending only on $b,j$ in (7) still gives zero source. A way to seek a source is to use a residue defined on the pole itself, including its $a$-coordinate, and account for derivatives of its extension off that pole.

## A nonzero source requiring the scalar term

Here is a smooth comparison with the same symmetry and the label $T^3uvw$. Take
$$
       L=u^3,\qquad M=u^6+N,\qquad N=v^6+x^6+y^6+w^6 .
$$
The sextic is smooth since the binary part $T^6+u^3 T^3+u^6$ has simple roots. The label survives in the Jacobian quotient. In the binary ring its factor $uT^3$ has degree below five, and the other four exponents are below five.

Use the component $u=1$ of the slice. Equations (4) through (6) apply there with $A$ replaced as normalizing factor by one, $\omega=dv\wedge dx\wedge dy\wedge dw$, $f=0$, $g=vw/2$, $t=4(1+N)$. Here the computation can be done before taking any quotient. Put $\Delta=E_{v,x,y,w}/(24N)$. Then $\nabla g=0$ by homogeneity. The scalar equation now has right source $-g$ and is solved by $R=g,\ U=0$. The reconstruction gives $Z_1=0$ and the strict field
$$
                 \frac{T^3uvw}{6N}E_{v,x,y,w}
$$
on the original variables. Directly, its divergence vanishes and it differentiates the sextic to the label. This example also works for any smooth homogeneous $N$ of degree six in $v,x,y,w$ with the same symmetries, wherever the label survives.

Here one **cannot** take $R=0$ modulo relative divergences. Indeed on $N=t/4-1$ the form $g\omega/dt$ has a simple pole at infinity on the smooth projective closure. Its residue is a nonzero multiple of the holomorphic two-form on $N=0$ in $\mathbb P^3$ with quadratic numerator $vw$. This follows by homogenizing the residue fraction, which introduces one inverse power of the homogenizing variable. Such a two-form is nonzero on the function field in de Rham cohomology by Hodge decomposition and localization, also after extending constants. Thus $[g]\ne0$, proving the assertion. This verifies the mechanism on a split family only. Its binary splitting is lost on restoring the other mixed terms of the fixed member.

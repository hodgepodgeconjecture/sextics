# A surface of lines and a moving elliptic point at five

**Result for review.** There is a second integral chart of the [frame problem](cyclic-prym-frame-product.md) at five, quite different from the [torus chart](cyclic-prym-frame-five.md). On a finite cover it specializes on an open to a product of a surface and a curve. With no rescaling of the three-form, the restriction of $\Omega$ reduces to a **nonzero product**
$$
                  162\,b_v b_x D_b\wedge\eta.                         \tag{1}
$$
Here the first factor up to scalar is the trace along a family of **ordinary lines** in the special fourfold of the dual class $\gamma_0$ used in the protected problem. The second is the differential of a point on the fixed elliptic curve. Formula (5) gives the product modulo an exact form even in the completed complex, using a convergent sum of two-forms on a lift of the surface.

The same elliptic point **cannot** work algebraically, even after further finite extensions. The specialization identifies a concrete surface carrying the desired two-form in a degeneration. Its general line violates one of the [divided conditions for lifting a line](cyclic-line-dimension.md#divided-equations). Neither the existence of this surface nor the completed identity proves the protected certificate.

## A chart near a triple cubic

Work over the integers of a finite extension of $\mathbb Q_5$ containing $e$ with $e^2=5$ and a cube root of 9. Use $P,L_*$ as in the [divided equations](cyclic-prym-frame-five.md#the-divided-equations). For this note only, $p,q$ denote chart coordinates, independent of the earlier Prym parameter and the fixed pole order of the protected problem. Set
$$
  g=aU+bV,\quad a_y=0,\quad b_y=1,\qquad
  Z=U^3+5p\,UV^2+5r\,V^3,\qquad r=e q .
$$
Use the seven coefficient equations in
$$
           G=P(g)+\tfrac57 L_*(g) Z+Z^2
$$
with positions $2,3,4$ divided by five, numbering by the exponent of $V$. Write $G'_j$ for these integral equations. Order the ten variables by the four free entries of $a$, the four free entries of $b$, then $p,q$, keeping spatial order $u,v,x,y,w$ with $y$ omitted. Write $J$ for the Jacobian minor in the first seven columns. Invert $p,J$.

To see the surface, reduce modulo the maximal ideal. The equations become independent of $q$. With $A_0=(a,1), B_0=(b,0)$ in spatial and $T$ coordinates, the four undivided conditions are
$$
 A_0^{[5]}\cdot A_0=A_0^{[5]}\cdot B_0
     =B_0^{[5]}\cdot A_0=B_0^{[5]}\cdot B_0=0
$$
with entrywise fifth powers. They say that $(g,T=U)$ is a line in the Fermat reduction. Write $E_j$ for the middle coefficients of $F(g,T=U)$ divided by five before reduction. The three further conditions are
$$
                          E_2+2p=E_3=E_4=0 .                         \tag{2}
$$
Thus this is a surface $\mathcal S$ of lines with two additional equations and $E_2\ne0$. The chosen line coordinates are intrinsic where $T,y$ restrict to a basis of linear forms, by taking $U=T,\ V=y$. The open with $J\ne0$ is smooth with étale coordinates $b_w,p$. A line reducing to this open cannot lift as an ordinary line even over a ramified extension, since that would require $E_2=0$.

Use the elliptic point and the extra unit $\rho$ specified by
$$
 \begin{aligned}
    9(A^3+B^3)&=1,&
    p&=3\rho^2 AB,& q&=\rho^3(B^3-A^3),\\
    M&=\begin{pmatrix}A&e\rho B^2\\ B&-e\rho A^2\end{pmatrix},
    &\det M&=-e\rho/9,&
    \eta&=dA/B^2 .
 \end{aligned}
$$
Here $A,B$ are coordinates on the curve, distinct from the source polynomial and the frame variety. Work with $A,B,\rho$ units. For $(S,R)^{\mathsf t}=M(U,V)^{\mathsf t}$ we have $9(S^3+R^3)=Z$. Thus $hM=g$ in coefficient matrices gives a frame of the required fixed cubic in characteristic zero. The point $(A,B)$ marks the direction $y=0$ on this frame. Conversely one can choose this direction scaled to have cubic value one, then take the second column with $y=1$ annihilated by the differential of the cubic at the first. This recovers the displayed coordinates on an open, up to a finite choice.

The elliptic normalization is étale over the $p,q$ coordinates on this open. Indeed at fixed $p$ one has
$$
                     \frac{AB}{\rho^3}\,dq=-\frac1{54}\eta          \tag{3}
$$
by differentiation. In particular the special chart over $\mathcal S$ is obtained by adjoining the elliptic point and a square root of $p/(3AB)$.

## The volume with its scale

Set $U=1,V=t$. Write $Q_i=\partial G/\partial g_i$ with $Z$ held fixed and $C=2Z+5L_*(g)/7$. Use the six quintic coefficient columns
$$
                      Q_u,Q_v,Q_x,Q_w,\ 5tC,\ 5t^2 C .
$$
After division of rows $1,2,3,4$ by five let their determinant be $N$. All entries are integral. In characteristic zero we get
$$
 \boxed{\quad
   \Omega=81N\left(b_v b_x-\frac{3r}{2p}(a_v b_x+b_v a_x)
                                  -\frac{5p}{3}a_v a_x\right)
                       \frac{db_w\wedge dp}{J}\wedge\eta .
        \quad}                                                       \tag{4}
$$
In particular the right side extends on this integral open.

For the calculation, use the seven-form of the equations followed by
$\mu=db_w\wedge dp\wedge dq/J$ to give the ten-dimensional volume. On the last six variables $b_{i\ne y},p,q$ the Jacobian of $G'_1,\ldots,G'_6$ has determinant $e^3 N$. Indeed the undivided columns are $tQ_i,5t^2 C,5e t^3 C$. Strip $t$ and extract $e$ from the last column. Division of three rows for the equations versus four in $N$ leaves another factor five.

The three-form $D$ evaluating on tangent columns by $\det[a,b,da_1,da_2,da_3]$, where $da_j$ means the variation of $a$ on column $j$, satisfies
$$
                         D=-3 C(0)e^3 N\mu .
$$
In fact precede the tangent columns by the variation $\delta a=a$ and the six coordinate directions just used. The ten-column determinant is the indicated spatial determinant by expansion at $b_y=1$ and $18$ column transpositions. The first equation gives $-3C(0)$ on the first column and zero on the other six. The equality follows by taking the determinant.

The [frame volume](cyclic-prym-frame-product.md#a-normalized-frame) for $h$ is $D/(C(0)\det M)=27e^2 N\mu/\rho$. To see the change of frame, evaluate at $M(1,0)^{\mathsf t}$, using homogeneous cubics for the ratio of the spatial determinant to $C$. The first two spatial columns change by $M$ and the derivatives of $M$ add only line columns. The ratio is constant as a function of the binary point. Alternatively, this constancy follows by evaluating the determinant of the frame-equation differential on two variations of the first column and five of the second, as in the [torus calculation](cyclic-prym-frame-five.md#a-normalized-volume-identity). Finally
$$
            h_0=9A^2 a+9B b/(e\rho),\qquad
            h_1=9B^2 a-9A b/(e\rho).
$$
Multiply by $v_0x_1+v_1x_0$ and apply (3) to obtain (4).

### A smooth point and the component

Modulo five take
$$
    a=(0,2,1,0,2),\quad b=(3,3,4,1,0),\quad
    p=2,\quad q=0,\quad A=B=3,\quad\rho=1 .
$$
The [replay](cyclic_prym_frame_surface.py) gives $J=2$, $N=4$, and $81N b_v b_x=3$. It checks a lift at $b_w=0,p=2,r=5$ modulo $5^5$, including the spatial determinant by direct implicit differentiation. Since $J$ is a unit, Hensel lifting also applies without a precision bound.

Here $C(0)$ and $a_v$ are units. On the lifted component the spatial endpoint $[a]$ in the hyperplane $y=0$ varies with full rank three by the calculation of $D$. Indeed its tangent vectors have $y=0$, and $b$ is transverse. The weighted endpoint, finite over this hyperplane, therefore varies dominantly. This gives the selected [incidence component](incidence-irreducibility.md#irreducibility-of-the-degree-120-incidence-field) and then the selected [frame](frame-cover-connectivity.md). In using the volume formula one can first work on the generic open where the cubic $C$ is separable and coprime to $Z$, since the component identification uses just $D$. Its formula as a rational form suffices.

## Identification with the line trace

Work on the surface in characteristic five. Write
$$
          D_b(\delta_1,\delta_2)=
           \det[a,b,\delta_1 b,\delta_2 b,\mathbf e_y],
           \qquad \nu=db_w\wedge dp/J .
$$
Then **$N\nu=2D_b$**. To check it, the last two columns in $N$ reduce to $2t,2t^2$, so $N/4$ is the minor in the four $a$ variables of the equations in order $0,3,4,5$. This uses the divided partials in the third and fourth positions. In fact the rows are the spatial partial coefficients at positions $0,3,4,5$ with $3,4$ divided by five.

Reorder the seven equations to $0,3,4,5,2,1,6$, with sign minus. Move $p$ before the four $b$ variables, with sign plus. The next pivot after the four $a$ variables is 2 on $p$. The two remaining rows are just the covectors $\alpha=a^{[5]}$, $\beta=b^{[5]}$ in the four $b$ variables, omitting $y$. Thus
$$
       \nu=-\frac2N\,\frac{d^4 b}{\alpha\wedge\beta}.
$$
Here the quotient is restricted to the common tangent kernel, using $\alpha,\beta$ first in the volume. On the truncated vectors $a,b$ the pairings form minus the identity. Hence the quotient on the two variations is the four-column determinant with $a,b$ first. Expansion of $D_b$ at $\mathbf e_y$ gives the negative of this determinant. This proves the identity where $N$ is a unit, as we may assume. Substitution gives (1).

One can recover the very same two-form directly on the Fermat fourfold. Use the reduction of the normal-sequence class for $T(2T^3+5L_*/7)vx$, with the [normal lifts](cyclic-prym-contact.md#proof-of-2) in coordinates $T,y$. Pull it back to the universal line over $\mathcal S$ and take the relative trace for the line. Concretely the two lifts cover the line, since $T=U,\ y=V$ and the corresponding partials are fifth powers. On the overlap near $U=0$ use $V=1,\ T=s,\ \mathbf x=b+sa$. The cochain is, up to common orientation sign,
$$
             \frac{vx}{3s}\frac{\iota_{\partial_y}\Omega_4}{F_y}
$$
with $\Omega_4$ the projective spatial volume. Here $F_y=1$. Take the coefficient of $ds/s$ on the overlap, the trace on $H^1(\mathbb P^1,\omega_{\mathbb P^1})$. It gives $b_v b_x D_b/3$ up to sign. This is a coherent cohomology calculation on the special fourfold, requiring no characteristic-zero lifting of the lines. At the seed $D_b$ on the indicated coordinates is 1. The [trace calculation on the whole box](cyclic-prym-line-trace.md) gives injectivity on all 426 classes.

## One wedge after completion

Pass to the cover
$$
    d^2=p,\quad \xi^2=3AB,\quad \rho=d/\xi,\qquad
    z=(B^3-A^3)/\xi^3,\quad q=d^3 z .
$$
Use the same open conditions and invert five **after** taking the valuation completion of forms. We claim that in the continuous de Rham complex on this chart there are a closed two-form $\Theta$ and a two-form $\Lambda$ with
$$
                      \boxed{\quad \Omega=\Theta\wedge\eta+d\Lambda .\quad}   \tag{5}
$$
In the formula $d\Lambda$ uses the exterior derivative. The coordinate $d$ above is a square root.

Indeed first set $r=0$ in the integral equations and use this lifted surface, including $d^2=p$. Keeping $b_w,p$ fixed, solve the seven equations formally in $r$ around that surface by the unit Jacobian $J$. This gives integral power series for the first seven variables, with coefficients in the localized ring at $r=0$. The inverse is obtained on completion by solving back at $r=0$ with the same reductions. Both compositions are identities by uniqueness. The substitution $r=e d^3 z$ converges in the valuation completion, so this identifies the formal open with a product with the indicated open curve of $A,B,\xi$. Use affine opens localized at the unit minors and coordinates, whose invertibility is determined by reduction.

Expand (4) as
$$
                    \Omega=\sum_{n\ge0}e^n\Theta_n\wedge z^n\eta .
$$
Each $\Theta_n$ is an integral top form on the lifted surface and is closed, including the factor $d^{3n}$. Put $x=9A^3$ and $H=27z^2+4$. Then
$$
                  \xi^6=x(1-x)/3,\qquad H=1/(x(1-x)).
$$
In fact (3) gives $\eta/dz=-18\xi^5$ and $H=1/(3\xi^6)$, so this ratio has logarithmic derivative $-\tfrac56 d\log H$. The function $h=H\eta/dz=-6/\xi$ is regular and integral here. For $n\ge1$ this gives
$$
         d(z^{n-1}h)=\big(9(3n-2)z^n+4(n-1)z^{n-2}\big)\eta ,
$$
omitting the second term at $n=1$. Thus
$$
      z^n\eta=c_n\eta+dP_n,\qquad
      c_0=1,\quad c_1=0,\qquad
      c_n=-\frac{4(n-1)}{9(3n-2)}c_{n-2}\quad(n\ge2),
$$
with $P_n$ produced by the same recurrence starting at $P_0=0$ and adding $z^{n-1}h/(9(3n-2))$ at step $n$.

The denominator valuations in $c_n,P_n$ are $O(\log(n+2))$. In each product of consecutive recurrence factors along a parity, the progressions $n-1$ and $3n-2$ have steps prime to five. Counts divisible by each power of five differ by at most one. There are only logarithmically many powers up to the maximum entry, and an extra single denominator in $P_n$ has the same bound. The nonarchimedean inequality handles the sum. Consequently
$$
          \Theta=\sum_{n\ge0}e^n c_n\Theta_n,\qquad
          \Lambda=\sum_{n\ge0}e^n P_n\Theta_n
$$
converge and prove (5). No nonvanishing assertion about completed cohomology is needed.

### Why this elliptic point cannot give the field identity

Over characteristic zero the marked map to the elliptic curve is $(S,R,W)=(A,B,1/\sqrt[3]9)$ in the [compact frame correspondence](cyclic-prym-frame-mark.md#the-compact-evaluation). Its differential is a nonzero constant times $\eta$. Evaluation at this point lands in $y=0$ on $X$. This hyperplane section is smooth by reduction at five. Its $H^{2,0}$ vanishes by the hypersurface sequence, hence its $H^{3,1}$ vanishes by duality. Thus on a smooth projective graph of the mark and on any further cover,
$$
                       [\Omega]\smile[\bar\eta]=0
$$
by the compact frame identity applied to $\gamma_0$. More explicitly, resolve the rational lift of the marked point into the common evaluation graph $\Gamma$. There one has $e^*\gamma_0=\rho^* A^{\mathsf t}\gamma_0$ in the notation of that identity, even along the graph boundary. These are now complex classes, with pullbacks understood.

If (5) held on the ordinary algebraic function field after any finite extension with $\Theta$ closed, use [strictness on an open](cyclic-prym-wedge.md#necessity-and-arbitrary-poles) for the product map with first input $H^1(E)$ pulled back by this **particular** mark. The class of $\Omega$ would be a product of the holomorphic differential of this mark and a holomorphic two-form on the projective model, since $h^{1,0}(E)=1$. Pairing with $\bar\Omega$ contradicts the last vanishing by conjugation and positivity. Thus the identity in the completed complex has genuinely different scope. The [general field test](cyclic-prym-wedge.md) remains open.

## Replay

From the repository root with SymPy and PyYAML run

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_frame_surface.py
~~~

This checks the seed, line determinant, lift, frame substitution, differential, quadratic multiplier and moment recurrence. The geometric identification, completed calculation and obstruction are arguments for review. Prepared with OpenAI Codex assistance.

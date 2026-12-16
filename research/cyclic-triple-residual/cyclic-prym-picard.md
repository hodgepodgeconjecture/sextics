# A degree-three correspondence with a Picard curve

The [genus-four Prym](cyclic-prym.md) admits an explicit algebraic correspondence with a **genus-three Picard curve**. Both projections of the correspondence have degree three. On all three relevant holomorphic forms its transpose followed by the forward map, in either order on the indicated spaces, gives multiplication by three. The construction uses one finite flex of the elliptic quotient and lines on a pencil of cubic surfaces.

The resulting equation (2) below has a quartic branch polynomial in one free variable, with exponent $1/3$. Its coefficients use only a quartic extension of the three spatial variables. This is an equivalent test at $k=5/7$. No primitive has been obtained. The proof and [replay](cyclic_prym_picard.py) were prepared with OpenAI Codex assistance.

## The rank-one test

As in the [other 26 Prym labels](cyclic-prym-dual.md), put
$$
 \ell=k(r^3+rd+cd),\quad m=r^6+k((r^3+r^2)cd+rd^3),\quad
 n=c^6+d^6,\qquad b=m-\ell^2/4 .
$$
Take a root $f$ of the following quartic and use $x$ as an independent variable.
$$
 \begin{aligned}
 g&=1+nf^3,\qquad I=1-3nf^2,\qquad J=2+f-nf^3,\qquad
              4g(b+3nf)=I^2 ,\\
 A&=Jx-\ell f/2,\qquad D=Ix-\ell/2,\\
 P&=A\big[D^3-27nA(gx^2+1/4)\big].                                   \tag{1}
 \end{aligned}
$$
For coefficient derivatives take $b,n,\ell$ as independent, extend to the root $f$ and fix $x$. In particular $P_\ell$ means differentiation keeping the elliptic quotient, hence $b,n,f$, fixed. In the operator below use the **total** derivatives in $r,c,d,x$ on $\mathbb C(r,c,d,f)(x)$ with the displayed substitutions. Put
$$
 \mathcal D_j(H)=\sum_{i=r,c,d,x}
    \left(\partial_i H_i+
      \left(\frac{\partial_i g}{2g}-\frac{j\,\partial_i P}{3P}\right)H_i\right).
$$
For the protected member it is necessary and sufficient to find $H_i$ in this field with arbitrary rational poles satisfying
$$
                 \boxed{\quad \mathcal D_1(H)=c\,\frac{P_\ell}{P} .\quad}       \tag{2}
$$
This uses the $vx$ multiplier of the [reciprocal test](cyclic-prym-dual.md), where the $x$ in that multiplier denotes the original coordinate $Y_0$. The unchanged protected source $X_0^3Y_0^3$ also has a direct test
$$
       \mathcal D_2(H)=r^3c^3
                  \left(D_n+D\left(\frac{g_n}{2g}-\frac{2P_n}{3P}\right)\right).
                                                                              \tag{3}
$$
Either equation suffices on its own. The order-four choice can be made on any branch over the generic coefficient point.

## A flex and two plane cubics

Write the genus-four curve as
$$
   \mathcal C\colon F=T^6+\ell s T^3+1+s+ms^2+ns^3=0.
$$
It maps to the elliptic curve
$$
       y^2=F_0(s)=-1-s-bs^2-ns^3,\qquad y=T^3+\ell s/2 .
$$
A finite flex $(f,y_0)$ with tangent slope $h$ gives
$$
             F_0(s)=(y_0+h(s-f))^2-n(s-f)^3 .
$$
Indeed the flex equation $2F_0 F_0''-(F_0')^2=0$ at $f$ is exactly the quartic of (1). With $d_0=y_0-hf$ one has
$$
             d_0^2=-g,\qquad h=-I/(2d_0),\qquad y_0=-J/(2d_0).
$$
Use the following constants throughout the correspondence
$$
              r_0=y_0+\ell f/2,\qquad r_1=h+\ell/2,\qquad
              j_0=2(hr_0-y_0 r_1)/n=-\ell d_0/n .
$$
Adjoin $Y,Z$ by
$$
       Y^3=y_0+h(s-f)+y,\quad nZ^3=y_0+h(s-f)-y,\quad YZ=s-f.
$$
They exist by the flex identity and there are three choices related by $(Y,Z)\mapsto(\omega Y,\omega^2 Z)$ for $\omega$ a primitive cube root. In homogeneous variables $X,Y,Z,T$ with chart $X=1$, the lifted curve lies on
$$
 \begin{aligned}
 G_0 &= Y^3+nZ^3-2y_0 X^3-2hXYZ=0,\\
 T^3 &= G_1=Y^3-r_0 X^3-r_1XYZ.
 \end{aligned}
$$
Conversely these equations give $s=f+YZ$ and $y=(Y^3-nZ^3)/2$ on that chart.

Consider the cubic surfaces
$$
 T^3=G_1+\lambda G_0=AX^3+BY^3+CZ^3+DXYZ,
$$
where
$$
   A=-r_0-2y_0\lambda,\quad B=1+\lambda,\quad C=n\lambda,\quad
   D=-r_1-2h\lambda,\qquad Q=D^3+27ABC .
$$
The curve used here is
$$
                     \mathcal P\colon W^3=AQ.                         \tag{4}
$$
The change $\lambda=d_0 x-1/2$ gives exactly $A,D$ of (1) and $AQ=P$. The polynomial has degree four and simple roots generically, so (4) has genus three by ramification at those roots and infinity. The holomorphic forms are $d\lambda/W,\ d\lambda/W^2,\ \lambda d\lambda/W^2$ by their orders there.

## Three lines per Picard point

At a point of (4) choose $\beta^3=-C/A$. A line on the corresponding cubic surface is given by
$$
             X=\beta Z-\frac{D}{3A\beta}Y,\qquad
             T=-\frac{W}{3A\beta}Y .                                 \tag{5}
$$
In fact substituting the first equation into $AX^3+BY^3+CZ^3+DXYZ$ leaves $QY^3/(27AC)$. Intersect with $G_0=0$ and take the image in $\mathcal C$. The three choices of $\beta$ give the same correspondence. Explicitly, with $t=Y/\beta$ and $e=D/(3A)$, its equations on the affine chart are
$$
 \begin{aligned}
   R(t)&=r_0+r_1t(1+et)-\frac{Q-27nA\lambda}{27A^2}t^3=0,\\
    s&=f+t(1+et),\qquad T=-Wt/(3A).                                 \tag{6}
 \end{aligned}
$$
Indeed $Z=(1+et)/\beta$, and $R(t)=\lambda G_0$ after substitution. Thus over a general Picard point we have three points on $\mathcal C$, with multiplicity one. The $W$ and $T$ rotations correspond.

For the reverse direction choose a lift $(Y,Z)$ of a general point on $\mathcal C$. Then
$$
 \begin{aligned}
 K(\beta)&=j_0Y\beta^3-3r_0 Z\beta^2+3r_0\beta+r_1Y=0,\\
 V&=n-2y_0\beta^3,\qquad
 \lambda=\frac{r_0\beta^3}{V},\qquad
 W=\frac{3nr_0\beta T}{VY}.                                         \tag{7}
 \end{aligned}
$$
These follow by solving $\beta^3=-C/A$, since $A=-nr_0/V$ and $D/A=(r_1+j_0\beta^3)/r_0$. Conversely (7) gives (5), and the cubic surface equation then implies (4). Changing the lift multiplies $\beta$ and $Y$ by the same cube root of unity. In particular (7) counts exactly the same incidence, since over a chosen lift there is a unique $\beta=Y/t$ per solution of (6). It has degree three over $\mathcal C$ as well. We use both full traces, without requiring irreducibility of the correspondence.

All assertions use generic opens. For the discriminants and nonzero coefficients one may test $f=1,n=-2,\ell=1,h=-7/2,y_0=-5/2,b=-25/4$, using $\lambda=1$ for (6) and $Z=0,\ Y^3=2y_0$ for separability in (7) after the change $t=Y/\beta$. The marked-flex parameters form an irreducible family since $b$ is rational in $f,n$ and $d_0^2=-1-nf^3$ over independent $f,n,\ell$. The rational function $b$ of $f$ has degree four for general $n$. Every generic branch after the spatial substitution dominates this family since $\ell,b,n$ are independent by the [coefficient map](cyclic-prym-sheets.md). In (7) a fixed value of $\beta$ for a general point would force a linear equation on the smooth plane cubic $G_0=0$. Its smoothness also follows from the flex identity and the simple roots of $F_0$. This excludes a generic branch confined to any exceptional constant value.

## Tracing the forms

Write $\mathcal T$ for the trace from $\mathcal C$ to $\mathcal P$ given by (6), and $\mathcal T^\vee$ for (7) in the opposite direction. All differentials in this section are relative to the coefficients. On $\mathcal C$ use
$$
      \eta_-=\frac{T\,ds}{F_T},\qquad
      \eta_1=\frac{ds}{F_T},\qquad \eta_s=\frac{s\,ds}{F_T}.
$$
We claim
$$
 \begin{aligned}
    \mathcal T\eta_-&=d\lambda/W,\\
    \mathcal T\eta_1&=D\,d\lambda/W^2,\\
    \mathcal T\eta_s&=(fD-3A)\,d\lambda/W^2,\\
    \mathcal T^\vee\mathcal T&=3\,\mathrm{id}
                     \quad\text{on these three forms}.              \tag{8}
 \end{aligned}
$$
The first three are independent since $hr_0-y_0r_1\ne0$. Thus the reverse composition on the three Picard forms is $3\,\mathrm{id}$ too.

On the lifted curve $ds/y=-6\,dY/G_{0,Z}$, where $G_{0,Z}=\partial_Z G_0$ in the affine chart. This follows by differentiating $YZ=s-f$. Hence
$$
        \eta_-=-\frac{dY}{T G_{0,Z}},\qquad
        \eta_1=-\frac{dY}{T^2 G_{0,Z}} .
$$
To compute the forward trace write
$$
    Z=z_0+z_1 Y,\quad z_0=1/\beta,\quad z_1=D z_0^2/(3A),
              \qquad T=\sigma Y,\quad \sigma=-Wz_0/(3A).
$$
Let $G(Y)=G_0(1,Y,z_0+z_1Y)$ and denote $d/d\lambda$ by a dot. Along its three roots,
$$
 \frac{dY}{G_{0,Z}}
     =-\frac{\dot z_0+\dot z_1Y}{G'(Y)}\,d\lambda,\qquad
 G(0)=r_0/\lambda,\quad G'(0)=z_0r_1/\lambda,\quad
 \dot z_0=z_0 r_0/(3A\lambda).
$$
For a cubic with simple nonzero roots the sums $\sum Y^i/G'(Y)$ at $i=-2,-1,0,1$ are $G'(0)/G(0)^2,-1/G(0),0,0$ by partial fractions. Applying them gives respectively for $\eta_-,\eta_1,\eta_s-f\eta_1$ the coefficients of $d\lambda$
$$
  -\frac{\dot z_0}{\sigma G(0)},\qquad
   \frac{\dot z_0G'(0)/G(0)^2-\dot z_1/G(0)}{\sigma^2},\qquad
  -\frac{z_0\dot z_0}{\sigma^2G(0)} .
$$
Substitution proves the forward statements.

For (7) put
$$
 U=(6y_0+2hYZ)\beta^2-G_{0,Z}\beta,\qquad
 R_0=\beta\big[j_0Y(1+Z\beta)-3r_0Z^2\big] .
$$
Differentiation of $K$ along the curve and reduction modulo $K$ give
$$
        d\beta=-\frac{3r_0 U}{YG_{0,Z}K'(\beta)}\,dY .
$$
Here $Y G_{0,Y}+Z G_{0,Z}=6y_0+2hYZ$ on $G_0=0$. The identity
$$
            r_0 U - V R_0 =2y_0\beta(1+Z\beta)K
$$
gives the following three moments
$$
 \sum_{K=0}\frac{r_0\beta^i U}{V K'(\beta)}= Z,\ 1,\ 0
                                  \qquad(i=0,1,2).
$$
Indeed reduce $\beta^i R_0$ modulo $K$ and divide the quadratic coefficient by $j_0Y$. Now
$$
 \frac{d\lambda}{W}=\frac{\beta Y}{TV}\,d\beta,\qquad
 \frac{d\lambda}{W^2}=\frac{Y^2}{3nr_0 T^2}\,d\beta .
$$
The middle moment gives $\mathcal T^\vee(d\lambda/W)=3\eta_-$. The first gives $\mathcal T^\vee(A\,d\lambda/W^2)=-YZ\,\eta_1$. For $D$ use $(r_1+j_0\beta^3)Y=3r_0\beta(\beta Z-1)$ at the roots. The other two moments give $\mathcal T^\vee(D\,d\lambda/W^2)=3\eta_1$. Since $YZ=s-f$, this proves (8).

## From relative traces to the absolute equations

The $vx$ numerator of the [quadratic multiplier test](cyclic-prym-dual.md) corresponds to
$$
                c\left(\partial_\ell+\frac{\ell}{2}\partial_m\right)\eta_-
$$
in independent $\ell,m,n$ coordinates, up to a nonzero scalar and wedged with $dr\wedge dc\wedge dd$. The operator is precisely $\partial_\ell$ at fixed $b,n$. The [protected numerator](cyclic-prym.md) uses $r^3c^3\,\partial_n\eta_1$ in the same convention, with $b,\ell$ fixed.

Apply (8) before differentiation. These trace operations on relative one-forms commute with coefficient differentiation modulo relative exact forms. Indeed choose lifts of the derivation and extend uniquely to each finite separable field on the incidence. There trace commutes with the lifted derivation. Any difference of lifts acts on a relative one-form by the differential of its contraction, since relative two-forms vanish on a curve. After wedging with the three spatial differentials, even a spatial multiple of this relative exact error is absolutely exact. Thus the reverse in (8) proves equivalence for absolute exactness. Actual primitives with arbitrary poles pass in either direction by pullback and finite trace, and any extra algebraic choices can be removed by normalized trace.

In coordinate $x$ the two forms of interest on $\mathcal P$ are $d_0\,dx/W$ and $d_0 D\,dx/W^2$. Use $x$ fixed in the coefficient differentiation. At fixed $b,n$ the derivative in $\ell$ acts on the first only through $P$, giving $-P_\ell/(3P)$ times that form. Differentiation in $n$ on the second gives exactly the coefficient in (3) before $d_0\,dx/W^2$. Finally project a three-form primitive to the character of $d_0/W^j$ over $\mathbb C(r,c,d,f)(x)$. This is a rank-one space of field coefficients generated by $d_0/W^j$, since $P$ has simple roots and the possible quadratic and cubic extensions have coprime degrees. Its logarithmic derivative is $dg/(2g)-j\,dP/(3P)$. Using the signed omitted-coordinate basis gives $\mathcal D_j$. The constant $-1/3$ can be dropped in (2) by rescaling. This proves both tests.

## Replay

From the repository root run

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_picard.py
~~~

The script checks the flex and Hesse equations, the lines, the forward and reverse trace identities and one point for the open conditions. The field and cohomological arguments are separate.

# Prescribing the moment on an elliptic curve of reciprocal sections

**Example for review on the protected family.** In (1) of the [reciprocal calculation](cyclic-prym-wave-reciprocal.md) take $d=0$ and $g=h u^2$. This gives a moving section that can be parametrized over a fixed elliptic curve. On the resulting sixth-root cover the weights regular everywhere over the generic elliptic curve prescribe the entire two-dimensional space of affine moments. In particular they can prescribe the required nonzero constant. But already at first order none of these nonzero weights can be closed. This last result concerns **only** this choice of section. Both motions are available in the general construction. [Replay](cyclic_prym_wave_elliptic_weight.py). Prepared with OpenAI Codex assistance.

## A quadratic choice of scale

With $l=r=0$, the three reciprocal equations reduce to
$$
              \epsilon=\frac{c}{m h^2},\qquad
              \lambda^2-z\lambda-\frac{nm^3}{c^3}=0,\quad \lambda=h^{-3}.
$$
Indeed the odd powers one and five are absent. The four coefficients of the binary cubic $\mathcal A$ are
$$
          A=1-zh^3,\qquad B=0,\qquad C=mh^2-3\epsilon A,\qquad D=b h .
$$
Here $q_R(0,0)=0$ but $\epsilon$ is a unit, so the first expression in (3) of the reciprocal note applies. For the compact moment use the matrix $M$ of that note. From $3AM_{12}+2CM_{21}=0$ and the remaining three coefficient equations one gets
$$
 \Xi=\frac{2m}{3zA} M_{21},\qquad
            M_{21}=\frac{9AD\,dC-3CD\,dA-6AC\,dD}{27AD^2+4C^3}.          \tag{1}
$$

Use the pencil parameter $t=ak^2 w/(w-4ak^2)$, $w=z^2-4$, $H=1+2k/w$. Then
$$
      m=kx+t,\quad b=k+2Hxt,\quad c=(k^2/w+H^2t)x^2.
$$
Adjoin $Z^3=z,\ N^3=n=1+x^6$. On the fixed plane cubic $P^3+y^3=v^3$ put
$$
            h=\frac P{Zv},\qquad \epsilon=\frac{Nv}y,\qquad
            \frac cm=\frac{NP^2}{Z^2yv}.
$$
These equations invert the preceding section choice on the general open. In particular $\epsilon^3 A=n$. Define homogeneous forms on the plane cubic by
$$
 \begin{aligned}
  e_0&=H^2 x^2,\quad e_1=-k^2 x^2/w,\quad m_0=kx e_0+e_1,\quad R=NP^2/Z^2,\\
  E&=e_0 yv-R,\qquad T=e_1 yv+kx R,\qquad L=E+4(1+k^2/w)T/k^2,\\
  U&=(k E+2Hx T)P/Z,\qquad K=m_0 vP^2/Z^2-3NyE,\qquad
                              D_9=4K^3+27U^2vE.
 \end{aligned}
$$
Now $t=T/E,\ m=m_0 yv/E,\ C=yK/(Ev^2),\ D=U/(Ev)$. In particular
$$
 \begin{aligned}
       \delta_*&=-A(4C^3+27AD^2)=-y^6 D_9/(v^9 E^3),\\
       \rho^6&=\mathcal H=-w^3 T^4 L^5 v^3 D_9,\qquad
       \tau=\frac{w^2 y}{k^{4/3}v^2(wE+4T)^2}\rho .
 \end{aligned}                                                         \tag{2}
$$
The constant root is chosen consistently. This gives $\tau^6=\theta^6\delta_*$. The defining section $\mathcal H$ has degree 30, so $\rho$ has the scale of a quintic on the plane cubic.

## Weights on the complete generic curve

Work in $v=1$ over the parameter field $x,Z,N$ and write $\eta=dP/y^2$ for the invariant differential, $\partial=y^2\partial_P-P^2\partial_y$ for its dual. In the inverse character for $\rho$, write a candidate two-form as
$$
             \sigma=\frac{\iota_V(dx\wedge dZ\wedge\eta)}{\rho},
                  \qquad V=X\partial_x+Y\partial_Z+W\partial .
$$
Take $x,Z$ derivatives at fixed elliptic coordinates with $N_x=2x^5/N^2$. The inverse character suffices because (5) in the reciprocal note traces after multiplication by $\tau$. Passing to any further finite extension does not enlarge the possible traced values of compact forms, by proper trace.

Let $g_0=T L D_9$ in this chart. Denote by $\mathcal P_j$ the polynomials on the affine cubic of degree at most $j$. For $j>0$ they have basis $P^i y^l$, $l\le2,\ i+l\le j$, of size $3j$. They represent the sections of $\mathcal O(j)$ on the cubic. The complete regularity test **over the generic parameter field**, including the base differential coefficients, is
$$
           X,Y\in\mathcal P_5,\quad W\in\mathcal P_4,\qquad
                        V g_0=Q g_0,\quad Q\in\mathcal P_5 .             \tag{3}
$$
Indeed the affine branch has 39 distinct points and the other three points are on $v=0$. The norm of $g_0$ down to $P$ is squarefree of degree 39 in the replay, proving the generic assertion by the degree bound. The branch orders are $4,5,1,3$ at the zeros of $T,L,D_9,v$ respectively. In particular the cover is connected by the simple branch. In a local branch coordinate $t_0$ the normalized parameter has $t_0=s^e$, with $\rho$ in a local frame of order $j_0$ strictly between zero and $e$. A term with $dt_0/\rho$ is regular for a regular coefficient and has a pole for a coefficient with a pole. A term without $dt_0$ requires vanishing of the coefficient. This says precisely that the vector field is regular and tangent to the reduced branch in that frame. At $v=0$ the elliptic vector field never vanishes, so its coefficient in the quintic frame must vanish, giving $W\in\mathcal P_4$. The derivation $\partial$ raises degree by at most one. Tangency in the finite chart then gives (3) with $Q$ regular there and with poles of order at most five at infinity.

Thus (3) is a system with $15+15+12+15=57$ unknowns and 54 rows, taking coefficients in $\mathcal P_{18}$. The replay gives full row rank, so the space of weights has dimension three.

## The constant can be prescribed before closedness

In the trace of $z\tau\Xi\wedge\sigma$ the coefficient of $dx\wedge dZ\wedge da$, up to a nonzero constant, is the trace along the degree-six map $t=T/E$ of
$$
           \frac{(3U\,VK-2K\,VU)E-KU\,VE}
                      {D_9 E(N/Z^2)P(2-P^3)}.                         \tag{4}
$$
Indeed (1) gives
$$
 z\Xi=\frac{2m_0}{y D_9}(3U\,dK-2K\,dU-KU\,d\log E).
$$
On the affine chart one has
$$
       \partial a=\frac{w^2(E\,\partial T-T\,\partial E)}{k^2(wE+4T)^2},
          \qquad E\,\partial T-T\,\partial E
                 =m_0(N/Z^2)P(2-P^3).
$$
Using (2) gives (4), with the $\rho$ trace just a nonzero multiplicity.

The output is affine in $t$. At a zero of $D_9$ the numerator vanishes by tangency, since $4K^3=-27U^2E$ with $K,U,E$ units. The factor $P(2-P^3)$ records the zeros of $\partial t$ in this chart away from $E=0$. A pole of order at most the ramification order disappears under trace, as seen from $t-t_1=s^e$ and summing over the choices of $s$. At infinity the numerator has degree at most 13 and the denominator degree 15 with nonzero leading value at each of the three points, hence there is no extra pole. The zeros of $E$ are simple and allow at most a simple pole over $t=\infty$. These unit and simplicity conditions are checked by the norms in the replay.

Evaluating (4) on the nullspace of (3) gives rank two at each modular point. Thus one can prescribe the constant one algebraically over the parameter field, adjusting also for $dz=3Z^2dZ$. On tracing the remaining choices of $Z,N$ a prescribed constant in the original coordinates stays constant up to degree. The parity difference doubles the constant volume. This calculation imposes regularity over the complete generic curve alone.

## Closedness on this section

Closedness requires
$$
 6(\partial_x X+\partial_Z Y+\partial W)
                   =4\,VT/T+5\,VL/L+VD_9/D_9+3\,Vw/w .                 \tag{5}
$$
Adjoin the two derivatives in $x,Z$ of all 57 unknowns in (3), differentiate (3) in each of these directions, and adjoin (5) multiplied by $g_0$. Take coefficients in $\mathcal P_{18}$ in each of the four blocks. This gives 216 rows on 171 unknowns. At both protected specializations the rank is **171**. Hence even the first jet vanishes at the generic point, including for algebraic coefficient functions on further base covers. Compact holomorphic forms are closed, so this particular section cannot give a nonzero value in the [compact test](cyclic-prym-wave-reciprocal.md#tests-on-the-full-system).

## Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_wave_reciprocal.py"
python3 -B "$d/cyclic_prym_wave_elliptic_weight.py"
~~~

Use Python 3.10+ with python-flint 0.9. The latter [replay](cyclic_prym_wave_elliptic_weight.py) uses $(x,Z,N)=(4,3,76)$ modulo 1009 and $(1,3,159)$ modulo 1021, each satisfying $N^3=1+x^6$. It computes (4) in degree six by substituting $y=(NP^2/Z^2)(kx+t)/(t e_0-e_1)$, using $t=1,\ldots,8$. Expect ranks $54,2,171$. Nonzero minors prove lower bounds in characteristic zero. The row counts, pole bound and column count give the respective upper bounds.

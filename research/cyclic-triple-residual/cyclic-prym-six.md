# Six inverse sheets and a rational pair chart

The [fixed-member criterion](cyclic-prym-fixed.md) allows any of 67 nonzero top directions. For **every** one we can take a difference of two inverse sheets of a single sextic. The unordered pairs have rational coordinates, and the difference needs just a quadratic factor in the old sixth root. The resulting rank-one equation below allows arbitrary rational poles. This is a mathematical argument for review, prepared with OpenAI Codex assistance. No primitive has been obtained.

Here is a particularly short test. In the rational coordinates $(x,v,d,a)$ of (4) below, let $c,p$ be the explicit rational functions there and put
$$
  D=p^2-4p^3-4n+18np-27n^2,\qquad n=c^6+d^6,\qquad
  f=(x^2-4v)^3 a^2(a+1/4)D^5 .
$$
For the protected member it suffices to find rational $G_i$ with
$$
  \sum_{i=x,v,d,a}\left(\partial_i G_i-\frac{G_i\partial_i f}{6f}\right)
    =\frac{9n-p}{a+1/4}\,(2c_x+x c_v).                            \tag{1}
$$
The factor $x^2-4v$ records a sign under exchanging the two sheets. Here $x,v$ denote symmetric coordinates, unrelated to the names in the protected record.

## First take the trace

Use the [five graph formulas](cyclic-prym-graphs.md) at $C=1$ and the [26 opposite labels](cyclic-prym-dual.md). With $k=5/7$ put
$$
 \begin{aligned}
   \ell(r)&=k(r^3+rd+cd),&
   m(r)&=r^6+k(r^3cd+r^2cd+rd^3),\\
   P(r)&=m(r)+a\ell(r)^2,&p&=P(r).
 \end{aligned}
$$
Work over the base field $\mathbb C(a,c,d,p)$, adjoining $\xi^6=a^2(a+1/4)$ and $z^6=D$. Use the two roots
$$
  Y_+=\xi z^5,\qquad Y_-=\frac{a(a+1/4)z}{\xi}.
$$
The sign of $Y_-$ may be chosen independently of the earlier trace normalization. A common nonzero scalar in either character does not affect the test.

The six sheets of $P(r)=p$ have group $S_6$, still so after adjoining $\xi,z$. Indeed for $a=c=d=1$ the discriminant in $r$ has degree five in $p$, is squarefree and is coprime to $D(p,2)$. The [replay](cyclic_prym_six.py) checks these nonvanishings over the rationals. They hold generically. The sextic map of the affine line is connected with five distinct simple finite branch values. Small loops around those values generate its group, hence transitivity gives $S_6$ by the connected graph of transpositions. This reasoning applies on a general complex line in the indicated $p$ direction, so also to the full family. The extra root covers are unramified at each of these branch values. In fact all five based loops still close upstairs and act by the same transpositions. One may first puncture at any extra branch points when choosing the loops.

Write every density as
$$
             H(r)\, B\, dr\wedge dc\wedge dd\wedge da/Y_\pm,          \tag{2}
$$
with $B$ in the rational **base** field. The labels use $w^3N=h s^i T^j$ as in the graph tables, so $j$ is the full exponent of $T$. Put $U=9n-p,\ V=2(1-3p),\ W=2(p^2-3n)$. Use $D_C=2p^2-12n+18np$ from the coefficient derivative before setting $C=1$. In the first row $A=W,U,V$ in order of increasing $i$, and in the second $A=U,V$.

| Sign | $(i,j)$ | $H$ | $B$ |
|---|---|---|---|
| $+$ | $(1,0),(2,0),(3,0)$ | $h\ell$ | $A_p-5A D_p/(6D)$ |
| $+$ | $(1,3),(2,3)$ | $h$ | $-A/(12(a+1/4))$ |
| $-$ | $(1,1),(2,1),(3,1)$ | $h$ | $-(D_C,D_p,D_n)/(6D)$ in order |
| $-$ | $(1,4)$ | $h\ell$ | $-2aD_p/(6D)$ |

For the plus sign the old root is $\ell Y_+$ and the relative $dp$ is $\ell^2 da$. In the first row use
$$
  \partial_a\left(\frac{h A}{\ell Y_+}\right)
  =\frac{h\ell}{Y_+}\left(A_p-\frac{5A D_p}{6D}
           -\frac{A}{6}\left(\frac{1}{p-b}+\frac2{p-m}\right)\right),
  \qquad b=m-\ell^2/4 ,
$$
holding $r,c,d$ fixed. Wedging with their three differentials makes this an absolute exact correction. Thus the first row has the same normalization as the second. The other two rows are the moving-coordinate formulas of the opposite-character calculation.

Over the base, replace $dr$ in (2) by $dp/P'(r)$, wedging as shown. The trace factor reads
$$
    \sum_{P(r)=p}\frac{H(r)}{P'(r)}
             =\frac{H_5}{\alpha}-\frac{\beta H_7}{\alpha^2},
 \quad \alpha=1+ak^2,\quad\beta=2ak^2 d,\quad H_j=[r^j]H.             \tag{3}
$$
Indeed $\deg_r H\le7$. Interpolation at the six roots takes the coefficient of $r^5$ in the remainder modulo $P-p$, divided by $\alpha$. The top three coefficients of $P$ are $\alpha,0,\beta$, giving (3). This trace vanishes on 64 labels. Only $(i,j)=(2,0)$ with $h=r^2c,r^2d,r^4$ remain. In every such case the trace in (3) is independent of $p$, and $B/Y_+=\partial_p(A/Y_+)$ at fixed $c,d,a$. So the trace of each four-form is **exact** before imposing any new pole condition.

On the connected ordered-pair cover write $\Omega_r,\Omega_R$ for the two copies of (2). Exactness of $\Omega_r$ implies exactness of $\Omega_r-\Omega_R$. Conversely the trace back to the first sheet of the difference is $6\Omega_r-\sum_i\Omega_i$. The last sum is exact by the preceding argument. Finite trace commutes with exterior differentiation, so a primitive of the difference suffices. This also works for linear combinations within a character. As in the fixed-member argument, passage to any further finite extension is harmless.

## Eliminate one coordinate linearly

Write $x=r+R,\ v=rR$ and $S=x^2-v$. Define
$$
\begin{aligned}
 L_0&=\alpha xS(x^2-3v)+\beta x(x^2-2v)+ak^2d^2 x+kd^3,\\
 L_1&=kd\left((1+2ak)S+x+2akd\right),\\
 c&=-L_0/L_1,\\
 p&=ak^2c^2d^2-v\left(kcd+ak^2d^2+k(1+2ak)cdx
                  +\beta S+\alpha(x^4-3x^2v+v^2)\right).
                                                                    \tag{4}
\end{aligned}
$$
Indeed the remainder of $P(t)$ modulo $t^2-xt+v$ is $(L_0+L_1 c)t$ plus the displayed constant term. Thus the equation $P(r)=P(R)$ off the diagonal is linear in $c$. Conversely arbitrary general $x,v,d,a$ give a pair by solving just this quadratic. This identifies the unordered-pair field before the two radical extensions with $\mathbb C(x,v,d,a)$. To see dominance directly, the parameters of (4) have transcendence degree four and are algebraic over the subfield generated by $a,c,d,p$, since both $r,R$ solve the sextic. The $S_6$ calculation gives only one orbit of such pairs.

Put $s_0=2,\ s_1=x,\ s_{j+2}=xs_{j+1}-vs_j$, so $s_j=r^j+R^j$. Define the base coefficient
$$
   \mathcal L(H)=\sum_j H_j(s_j c_x+s_{j+1}c_v)
$$
by expanding $H$ in $r$ **before** substituting $c$ from (4). In the ordered variables the coefficient of $dr\wedge dR\wedge dd\wedge da$ in the difference of (2) is
$$
    \left(H(r)(c_x+r c_v)+H(R)(c_x+R c_v)\right)\, B/Y_\pm .
$$
The plus sign comes from reversing the order of the first two differentials in the second term. Also $dx\wedge dv=(r-R)\,dr\wedge dR$. Thus the new density is
$$
    \mathcal L(H) B\, dx\wedge dv\wedge dd\wedge da/y_\pm ,
        \qquad y_\pm=(r-R)Y_\pm .
$$
Its sixth-root twist is
$$
 f_+=(x^2-4v)^3a^2(a+1/4)D^5,\qquad
 f_-=(x^2-4v)^3a^4(a+1/4)^5D .
$$
Each root has degree six already over the ordered-pair field before the radical extensions, by simple zeros of $D$ away from the branch values. Passing to the smaller unordered field preserves the degree. Thus trace and projection to the character of $1/y_\pm$ identify the equation with (1), using $f_\pm$ and the right side $\mathcal L(H) B$ for the chosen row. In particular $(i,j)=(1,3)$ with $h=1$ gives (1) up to $-1/12$. No multiplication of an absolute primitive by a nonconstant coefficient is needed.

## Replay

From the repository root run
~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_six.py
~~~
The checks use SymPy over the rationals. They include the finite branch calculation, every label and exception in (3), both symmetric remainder coefficients, and the signs in the differential change. The field and geometric arguments are separate from these checks.

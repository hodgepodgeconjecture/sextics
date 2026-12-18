# Factoring the physical volume on the complete boundary

**Construction for review over $\mathbb C$ at the protected coefficients.** The two-variable factor of the physical moment is a product of an elliptic differential and a holomorphic differential on the curve
$$
                 L^6=a^4(1+4a)^5(1+ak^2)^2,\qquad k=5/7.
$$
This gives moving marks with particularly simple sheet descent and the full trace $1/9$ in the prescribed units. At each slope the mixed coefficient we need at infinity is itself holomorphic on a complete boundary model. It works through the [critical points of the earlier calculation](cyclic-prym-wave-reciprocal-triples.md#why-a-second-velocity-matters).

On fixing the elliptic point we get **218 independent holomorphic two-forms on compact surfaces** including the one giving this moment. A first derivative calculation of rank 436 shows that no nonzero combination in this space is horizontal. Thus the input solves a relative problem. The missing step is a holomorphic two-form on the total threefold, or another construction of the class in [equation (8)](cyclic-prym-wave.md#the-moving-term). The [protected certificate](../../data/cyclic-triple-residual/instance.rec) remains open.

[Replay](cyclic_prym_wave_base_factor.py). Prepared with OpenAI Codex assistance.

## The two curves

Use the [wave moment coordinates](cyclic-prym-wave-moment.md#the-field-and-the-moment), with $D=z^2-4-4ak^2$, $Z^3=z$, $\theta^6=a^4(1+4a)^5 D^3$, $G=27z^2$. Write $n=1+ak^2$, $b^6=n$ and put
$$
        t=Z/b,\quad y^2=t^6-4,\quad z=b^3t^3,\quad
        \theta=L b y .
$$
This chooses one compatible root of $L^6$. Take the elliptic point and one-forms
$$
       U=3/t^2,\quad V=3\mathrm i\sqrt3\, y/t^3,\qquad
       \eta=\frac{dU}V=-\frac2{\mathrm i\sqrt3}\frac{dt}{y},\qquad
       \beta=-\frac{3\mathrm i\sqrt3}{2}\frac{da}{L}.
$$
Then $V^2=4U^3-27$ and
$$
             \boxed{\quad \eta\wedge\beta=
                       \frac{dz\wedge da}{Z^2\theta}.\quad}            \tag{1}
$$
Both forms are holomorphic on complete smooth curves. Indeed at the three finite roots of $L^6$ the exponents $4,5,2$ are below six. At infinity $da/L$ has base order $-1/6$ with ramification six. The first factor is the pullback from the elliptic curve to the genus-two curve. In particular the apparent singularity of (1) at $a=-1/4$ is absorbed by the differential on the second curve.

## Twelve positions with these differentials

Take
$$
     c=t^3,\quad d=\mathrm i y,\quad c^2+d^2=4,\quad
     \lambda=c^2=z^2/n,\quad d^2=-D/n,\qquad
     F=J^2-d^2I^3 .
$$
The **actual** marks and weights can use only $u$ satisfying $F=0$ and $L$ over the physical base. Namely
$$
       W=\frac{L J}{\mathrm i\sqrt3 I},\qquad
       \sigma=-\frac{G}{9}\frac{J u^3}{F_u}\,dx\wedge\beta .            \tag{2}
$$
The two-form here is a representative for restriction to a general fiber of the elliptic point. It need not be closed on the threefold. As in the [surface criterion](cyclic-prym-wave-tripling.md#the-fixed-part-that-would-suffice), the value of $\eta\wedge\sigma$ is independent of a lift from the surface.

Indeed $\Delta=(4I^3-J^2)/G=I^3/(27n)$ here, giving $W^6=\theta^6\Delta$. For the compatible choices above, $(I/R^2,J/R^3)=(U,V)$ with $R=ZW/\theta$. For a change of $L$ by a sixth root of unity keeping $Z,\theta$ fixed, $W$ changes by that root, the elliptic differential gains the same factor and $\beta$ the inverse. The twelve roots are simple generically. One can see this at infinity in $x$ by solving with
$$
          r^2=I,\qquad J=d r^3,\qquad
          \Lambda=2rJ_u-3dr^2 I_u,\qquad
          J/F_u=r/\Lambda .
$$
At $s=1/x=0$ take $v=su$. There are six simple limits $v=\xi$, $\xi^6=-1$, and two choices of $(sr)(0)$ for each, since $(s^2I)(0,\xi)$ is a unit generically. The two equations in $v,sr$ after scaling by $s^2,s^6$ have invertible Jacobian. The last quotient identity follows by differentiation at fixed coefficients.

Sum the positions and average over the six sheet choices and parity with common reference scales. The three physical traces for $1,u,u^2$ are
$$
                0,\quad 0,\quad
                \frac{dx\wedge dz\wedge da}{9 Z^2\theta}.              \tag{3}
$$
In fact $\sum u^{3+j}J/F_u=[u^{11}] (u^{3+j}J)/G^2$ for $0\le j\le2$, giving the three values by (1). Parity takes $z,u$ to their negatives, preserves $I,J,F$ and changes both $u^3$ and $F_u$ by a sign. These expressions already give the projected result. The same values are obtained on replacing $dx$ in (2) by its differential restricted to a given surface and then lifting, as above.

At infinity the coefficient of $ds$ in $-G J u^3 dx/(9F_u)$ is regular with value $1/(108\xi^2)$ because $J_u$ has leading term $6Gu^5$ there. Thus the individual mixed term is
$$
                   \frac1{108\xi^2}\,ds\wedge\beta .                    \tag{4}
$$
The coefficient one-form on $s=0$ is the pullback of a holomorphic one-form, so is regular even on smooth projective models of the boundary components. The two choices over each $\xi$ give [residue](cyclic-prym-wave-slopes.md#the-construction-problem) $1/(54\xi^2)$. In particular these prescribed coefficients themselves have a closed realization to leading order by $d(s\beta)/(108\xi^2)$ on each formal branch. We do not assert that the lift (2) is regular everywhere in a neighborhood of that boundary. Replacing $u^3$ by $u x^2$ gives the second residue pattern $1/(54\xi^4)$.

## A space of compact surface forms

Fix general $c,d$ with $c^2+d^2=4$. Write $p_0=b^3$, so $p_0^2=n$, $z=c p_0$. On the surfaces with coordinates $p_0,L,x,u,r$ subject to the above equations, take
$$
        \tau_{ijhe}=p_0^{2+e} x^i u^j r^h
                           \frac{dx\wedge da}{L\Lambda},
       \qquad h=0,1,\quad i+j\le4-h,\quad -12\le e\le12.               \tag{5}
$$
Use the following finite selection rule for $e$. It gives 218 forms. The two cases of (4) up to a constant on the surface use $(i,j,h,e)=(0,3,1,0),(2,1,1,0)$.

Apply the [toric residue criterion](cyclic-prym-wave-tripling.md#the-residue-test-used-in-all-three-calculations) to the seven variables in order $a,n,H,m,x,u',r$, with $H=1+4a$ and $u'=p_0u$. Put
$$
  w=c^2n-4,\qquad D=-d^2n,\quad
  B=k+2ak^2(w+2k)x/D,\qquad C=k^2x^2(1+a(w+4k))/D .
$$
The five equations are
$$
 \begin{aligned}
   & ak^2-n+1,\quad H-1-4a,\quad n(m-kx-ak^2w/D),\\
   & n(m^2+3cBu'-r^2),\\
   & n^2\left(3mr^2-m^3+27c^2(u'^6/n^2+n(x^6+1)+Cu'^2)-dr^3\right).
 \end{aligned}
$$
Use the Minkowski sum of the five Newton polytopes. At every inward facet normal with at least two minimizing terms in **each** equation require the strict inequality (6) of the criterion, with log exponent
$$
        \frac16\big(2,\ 31-3j+3e,\ 1,\ 6,\ 6(i+1),\
                                     6(j+1),\ 6(h+1)\big).             \tag{6}
$$
Indeed before clearing equations the numerator contains $n^{1+e/2}$ and the power $n^{-1/3}$ in $1/L$. Changing $u$ to $u'$ costs $n^{-(j+1)/2}$. The cleared equations add $n^4$, and logarithmic coordinates add one more $n$. The ordinary residue eliminates $n,H,m,u',r$, with the factor $\Lambda$ before the coordinate change and clearings. This proves (6).

The replay uses $c=8/5,d=6/5$ modulo 1009. The supports are unchanged from the generic ones, directly by the displayed terms. There are 16 relevant facets and 79 face systems including the torus itself. For the 78 proper faces the equations and maximal Jacobian minors generate the unit ideal in the Laurent ring. For the torus itself the replay eliminates $a,H,m$, uses $nr$ instead of $r$ and checks smoothness even just inverting $n$. As in the toric criterion, the face conditions together are open by properness on a common toric refinement. The finite specialization therefore proves the conditions in characteristic zero for general $c,d$. The fractional exponents correspond to a monomial cover by $p_0,L$. This gives regularity of (5) on smooth projective models. For independence work over the general $p_0$ on the complete curve in $x,u,r$. The 25 numerator monomials are independent there by the [complete curve basis](cyclic-prym-wave-transport.md#regularity-on-the-complete-curves). Distinct allowed powers of $p_0$ for the same monomial are independent over the constants of the surface. One can work on the full union of components throughout.

## Testing the lift

The [fixed part argument](cyclic-prym-wave-tripling.md#the-fixed-part-that-would-suffice) applies with $c$ as parameter. A horizontal family of these holomorphic surface forms over a finite cover would come from a global holomorphic two-form by the invariant cycle theorem and Hodge decomposition. Conversely a global holomorphic form restricts horizontally. We test even coefficients in (5) algebraic over $\mathbb C(c)$.

Use the [complete-curve reconstruction](cyclic-prym-wave-reconstruct.md#full-trace-of-the-constructed-weights) at $\lambda=z^2/n$. It applies to a putative lift after projecting to the required sheet character and tracing any extra extension. Its two 25-entry columns $f_z,f_a$ obey
$$
                f_a=M f_z,\qquad
      \partial_z f_z+\partial_a f_a+K f_z=0 .
$$
Here $M,K$ come from the algebraic lift and divergence, with the original partial derivatives. At fixed $c$ the $z$ velocity in $a$ is $v=k^2 c/(2p_0)$. The restriction uses
$$
                  g=f_z-v f_a=\mathcal U(p_0)\,b(c),
$$
since contraction with $dx\wedge dz\wedge da$ gives the combination $-f_z+v f_a$ on that surface. In the reconstruction the scale $W/r=Ld/(\mathrm i\sqrt3)$, the level $\lambda=c^2$ and the factor $1/d$ on the $r$ slots leave only factors depending on $c$ after removing $L$. Absorb them in $b(c)$. Each column of $\mathcal U$ is the corresponding coordinate vector for $x^i u^j r^h$ times $p_0^{2+e}$.

Set $\alpha=k^2/2$, $R_0=(1-vM)^{-1}$, $T=M R_0$. Thus $f_z=R_0g$, $f_a=Tg$. Substitution gives
$$
 \mathcal U b'+
  \left[\left(\alpha T_{p_0}+\frac{\alpha}{p_0}T+p_0 K R_0\right)\mathcal U
                         +\alpha T\mathcal U_{p_0}\right] b=0.          \tag{7}
$$
Indeed $\partial_z g=g_c/p_0$ and $\partial_a+v\partial_z=(\alpha/p_0)\partial_{p_0}$ in the new coordinates. In the replay the partial in $p_0$ of $M$ uses $c M_z+(p_0/\alpha) M_a$.

At the same test parameter modulo 1009 take $p_0=2,\ldots,19$. The required inversions all work and the stacked $450$ by $436$ matrix of (7) has rank **436**. Thus the system over the function field has trivial kernel by a nonzero minor. This proves the assertion for (5). We have used a sufficient selection rule for regularity and make no completeness assertion for that space.

The useful independent data are (1) and (4). They allow changes of the moving point away from infinity without demanding that it remain the same elliptic function of $z,a$ on every $x$-slice. For example a moving elliptic point can be added which specializes to the origin at $s=0$. The goal is to retain the boundary product while changing the surface family enough to lift it.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_base_factor.py
~~~

Use Python 3.10 or later with SymPy, python-flint 0.9, NumPy, PyYAML and Singular 4.4 on `PATH`. The replay checks the elliptic and sheet identities, interpolation, leading coefficient, toric assertions and first derivative rank. The geometric and fixed part arguments are for review.

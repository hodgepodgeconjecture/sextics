# Two logarithms, or a single cofactor, on the physical graph

**Equivalent constructions for review at the protected coefficient.** The [elliptic separation on a line](cyclic-prym-radon.md#fix-an-intercept-along-a-line) has an explicit correction for an arbitrary graph. With the correction, projection gives one logarithmic differential in the original variables. Use two such differentials to obtain the following test.

* Find **two divergence-free rational fields** on a rational four-space satisfying two algebraic equations on their values. There is a formula cancelling one equation identically starting with arbitrary two-form potentials. The positions of eight moving poles in the formula are given by quartics.
* One can also use a **single** logarithm and a field tangent to $M/L^2$. A cofactor along the moving pole set controls the required correction. Formula (9) turns a prescribed closed residue into a scalar density which is regular along that set.

Both tests allow arbitrary rational poles on the four-space and include the effect of the full compact and moving terms of the [wave equation (8)](cyclic-prym-wave.md#the-moving-term), by equivalence through field exactness. We give an example with a variable cofactor. We have no construction yet giving the protected density. Prepared with OpenAI Codex assistance. [Exact replay](cyclic_prym_two_logs.py).

## The physical field

Use the [triangle chart](cyclic-prym-triangle.md#shape-variables), writing $b$ for $y$, $t$ for $a$. Take
$$
 \begin{aligned}
 K&=\mathbb C(v,x,b,t),\quad k=5/7,\quad c=vxb,\quad
 r=k(b+c),\quad s=kc,\quad e=v^6+x^6+b^6+k(xb+vb^3),\\
 L&=r+kt,\qquad M=e+st+t^2+t^{-2},\qquad
 q=T^3,\qquad F=q^2+Lq+M,\\
 W&=\frac1{T^2(2q+L)},\quad
 \rho=\frac{x^3}{k^2vb\,e_v},\qquad
 \Omega=dr\wedge ds\wedge de\wedge dt,\qquad G=\partial_e\rho .
 \end{aligned}
$$
Here $e_v$ is at fixed $b,c$ and $\partial_e$ holds $r,s,t$ fixed. Use the finite separable algebra over $K$ defined by $F=0$. The test for the certificate is exactness of
$$
                             W G\,\Omega .                              \tag{1}
$$
Indeed the double-pole form uses $-\rho\,\partial_e W$ up to the factor $1/3$ and orientation, by taking residue in $T$. Integrate by parts in $e$. Finite extensions reflect exactness by trace. In obtaining the chart one may adjoin $u$ with $u^3=t$ and put $w=1/u$. Every component maps dominantly to the original fourfold by dimension, as the normalization of scale has finite fibers and the original smooth hypersurface is irreducible. Thus one may work on the whole algebra and project to the pullback character of $T$ under cubic rotation. The coefficients of forms in this character are exactly $W$ times the span of $1,q$ over $K$.

## The two-logarithm equation

For $h\in K^\times$ write
$$
 \begin{gathered}
 p=h^3,\qquad S=1+L/p+M/p^2,\qquad
 A=h^2\,d\log S,\qquad C=(p+L)A-h^2(dL-L\,d\log p),\\
 \omega_h=\frac{-3\,d(T/h)}{1-(T/h)^3}
                =W(C+q A).                                            \tag{2}
 \end{gathered}
$$
Indeed $(2q+L)dq=-q\,dL-dM$ and $(p-q)(p+q+L)=p^2S$. Also $\omega_h$ is a constant linear combination of logarithmic derivatives, with residues $\epsilon$ at $T/h=\epsilon$, $\epsilon^3=1$. Work where $S\ne0$ in the field.

Use $h_1=v,\ h_2=x$. Seek $K$-rational vector fields $U_i$ with
$$
 \boxed{\quad
 \operatorname{div}_{\Omega}U_i=0,\qquad
 \sum_i A_i(U_i)=0,\qquad \sum_i C_i(U_i)=G .
 \quad}                                                                \tag{3}
$$
Equivalently write $\sigma_i=\iota_{U_i}\Omega$, requiring $d\sigma_i=0$. In the sums one then uses wedge with $\sigma_i$ and the right sides are zero and $G\Omega$. General $h_1,h_2$ satisfying the independence condition below work as well.

**Sufficiency.** The equality (1) with $\sum_i\omega_{h_i}\wedge\sigma_i$ suffices. Here the three-forms may be closed without being exact. Indeed on a common smooth open the left class comes from a compact class, namely the pullback of the original residue to a smooth projective model resolving the map. It has weight four if nonzero. The right side is in the image of a morphism of mixed Hodge structures from a sum of copies of $\mathbb Q(-1)\otimes H^3$ of the open, complexified. Use the rational maps to the multiplicative group given by the logarithm arguments, regular and invertible after shrinking, and cup product. The source has weights at least five. By strictness the intersection with weight four is zero. This proves field exactness. With exact $\sigma_i=d\tau_i$ one simply has the primitive $-\sum_i\omega_{h_i}\wedge\tau_i$.

**Necessity.** In fact one can require exact $\sigma_i$. Put
$$
         u_0=M/L^2,\qquad y_i=L/p_i,\qquad S_i=1+y_i+u_0 y_i^2
$$
and require $u_0,y_1,y_2$ algebraically independent. The coefficients of $A_i,C_i/L$ are
$$
 \binom{A_i}{C_i/L}
  =\frac{h_i^2}{S_i}
       \begin{pmatrix}y_i^2&1+2u_0 y_i\\
          y_i(1+y_i)&u_0(2+y_i)\end{pmatrix}\binom{du_0}{dy_i}.           \tag{4}
$$
The determinant inside is $-y_i S_i$. The map
$$
     (\tau_1,\tau_2)\longmapsto
        \left(\sum_i A_i\wedge\tau_i,\sum_i (C_i/L)\wedge\tau_i\right)
$$
from pairs of two-forms to pairs of three-forms is onto. An annihilating pair of one-forms $a,b_0$ must satisfy $a\wedge A_i+b_0\wedge(C_i/L)=0$ for both $i$. For each $i$ both forms then lie in $\langle du_0,dy_i\rangle$, by projecting to the other directions. Thus both are multiples of $du_0$. The second columns in (4) have determinant $u_0(1-4u_0)(y_2-y_1)$ before the scales. This proves the assertion. Project an arbitrary primitive of (1) to the character and use this surjection to write it as $-\sum_i\omega_{h_i}\wedge\tau_i$. Differentiating gives (3).

At $(v,x,b,t)=(1,2,1,1)$ the determinant of $(u_0,y_1,y_2,L)$ in those variables is $2115/784$. The [replay](cyclic_prym_two_logs.py) also checks rank eight directly. At these spatial values the two equations $7t^2 p_i^2 S_i=0$ become
$$
       7t^4+15t^3+499t^2+7=0,\qquad
       7t^4+50t^3+1045t^2+7=0 .
$$
The roots are distinct, move in $b$ and avoid $LM(L^2-4M)=0$. Thus over generic spatial values these are eight ordinary moving positions. Their presence in (2) places **no restriction** on the other poles of the primitive. The fixed choices here would give only hyperplane sections from the logarithms themselves, which cannot supply a protected support alone by the [single-support theorem](cyclic-prym-single.md#one-irreducible-component).

## Algebraic correction of arbitrary potentials

Choose $w_0$ completing $u_0,y_1,y_2$ to coordinates, for example $L$ in the fixed choices. Start with any pair of two-forms $\tau_i$ over $K$. Set
$$
 \begin{aligned}
 D&=A_1\wedge dA_2 + A_2\wedge dA_1\\
  &=A_1\wedge A_2\wedge d\log(h_1^2/h_2^2)
    =\frac{2h_1^2 h_2^2(y_1-y_2)}{3S_1S_2}\,du_0\wedge dy_1\wedge dy_2,\\
 B&=\frac{\sum_i A_i\wedge d\tau_i}{D\wedge dw_0},\qquad
 \widehat\tau_i=\tau_i-B A_{3-i}\wedge dw_0 .
 \end{aligned}                                                         \tag{5}
$$
In $\sum A_i\wedge d\widehat\tau_i$ the two terms with $dB$ cancel and (5) gives zero. Therefore (3) is equivalent to the **one scalar equation**
$$
                  \sum_i C_i\wedge d\widehat\tau_i=G\Omega .             \tag{6}
$$
Every original exact solution passes through (5) unchanged. Where both initial potentials are regular, $S_i$ have simple disjoint zeros, $h_i,L,y_1-y_2$ are units and the coordinate frame is ordinary, the correction preserves prescribed closed restrictions of $\tau_i$ to $S_i=0$. Indeed $dS_i\wedge d\tau_i$ then vanishes modulo $S_i$ and $B$ vanishes along both loci. The correcting terms are regular and $\widehat\tau_i$ restricts to $\tau_i$ on its own locus.

## A single cofactor and the tangent field

Use just one $h$ with $l=L/h^3,\ n=M/h^6$ independent. Normalize $T'=T/h,\ Q=(T')^3,\ W_0=h^5 W$. Choose two more coordinates $z_1,z_2$ and volume $\Omega_0=dl\wedge dn\wedge dz_1\wedge dz_2$. Write $g\Omega_0=h^{-5} G\Omega$. Use $S=1+l+n,\ \Delta=l^2-4n$. Equation (2) gives
$$
 \begin{aligned}
   \omega_h&=W_0\big((Q+1+l)d\log S-dl\big),\\
   d\log W_0&=\theta+ Q\alpha,\qquad
   \alpha=\frac{4n\,dl-2l\,dn}{3n\Delta},\qquad
   \theta=-\tfrac13 d\log n-\tfrac12d\log\Delta+\tfrac l2\alpha .          \tag{7}
 \end{aligned}
$$
The second equality follows by differentiating the quadratic for $Q$. Use ordinary divergence for $\Omega_0$. Take fields $V,Z$ over $K$ with
$$
        \operatorname{div} V=0,\qquad Z(n/l^2)=0,\qquad
        a=\frac{V(S)}S .
$$
Then an equivalent scalar equation is
$$
 \boxed{\quad
 g=(1-l/4)a-V(l)-\tfrac34\Delta\,\partial_l a
                       -\operatorname{div}Z+\tfrac53\,Z(l)/l .
 \quad}                                                                \tag{8}
$$
The derivative $\partial_l$ holds $n,z_1,z_2$ fixed. At a generic point of $S=0$ where the indicated coordinates form a regular frame, $l$ is a unit and $V,Z$ are regular, tangency of $V$ makes $a$ regular there. Then the full right side of (8) is regular there as well.

To see (8), write $\sigma=\iota_V\Omega_0$ and
$$
       J=\iota_{(3\Delta a/4)\partial_l+Z}\Omega_0 .
$$
Then $\alpha\wedge J=a\Omega_0$. Conversely this is the general solution for $J$ as $\alpha$ kills exactly the fields tangent to $n/l^2$. We have
$$
  \omega_h\wedge\sigma-d(W_0 J)=W_0\,g\,\Omega_0
$$
by (7), since $\theta(\partial_l)=-l/(3\Delta)$ and $\theta(Z)=-5Z(l)/(3l)$. Thus the same weight argument proves sufficiency. With $\sigma=d\tau$ the primitive is
$$
             -\omega_h\wedge\tau-W_0 J .                                \tag{9}
$$
Given a regular two-form $\tau$ with closed restriction on $S=0$, set $Z=0$ for one choice of output. Near an ordinary simple point with $ln\Delta\ne0$ and the indicated coordinates regular, $dS\wedge d\tau$ vanishes modulo $S$. Thus $a$ and $J$ are regular. The residue in (9) at $T'=\epsilon$ is $-\epsilon\,\tau|_{S=0}$ and there is no logarithmic residue on the complementary sheet. This holds with the complete motion of $h$. The output need not equal the target.

For necessity start with any primitive $W_0(P_0+Q P_1)$ in the character. The one-forms $d\log S,\alpha$ are independent over the field. Adding $d(W_0 B_0)$ for a suitable two-form $B_0$ makes
$$
       d\log S\wedge(P_1+\alpha\wedge B_0)=0 .
$$
Indeed wedge by $d\log S\wedge\alpha$ surjects onto the top forms. The new coefficient of $Q$ is therefore $-d\log S\wedge\tau$ for some $\tau$. The primitive now has the shape (9). Comparing the $Q$ coefficient of its derivative gives the equation for $J$ and the other coefficient gives (8).

For an example take $\tau=f\,dz_1\wedge dz_2,\ f=S l^2 n,\ Z=0$. Then $V(l)=f_n,\ V(n)=-f_l$ and
$$
          a=l^2-2ln,\qquad g=-11l^3/4+4ln-6n^2 .
$$
This exhibits the derivative correction at the actual coefficients, with a different density. For a contributing compact residue one needs a suitable divisor and a restriction with a nonzero protected pairing.

## Origin of the logarithm from a moving line

Take (1)–(4) of the [elliptic calculation](cyclic-prym-radon.md#one-form-on-two-families-of-curves), now with any graph $\Theta(m)$ and fixed spatial values. To avoid conflicts write $M_z=e-mc-z,\ N_z=M_z-L^2/4,\ L=r-m,\ H=\Theta-z$. Allow $p=h^3$ to depend algebraically on $m$. In the elliptic map (2) there use $d=p$ and
$$
 J_*=M_z+pL+p^2,\quad B_*=2M_z+pL,\quad
 S_*=H-J_*,\quad \lambda^6=H/J_*,\quad Y_0=Y/\lambda,\quad
 R=L^2+pL-2M_z .
$$
The corrected line formula, with prime denoting differentiation in $m$, is
$$
 -12\eta\wedge\frac{d\lambda}{\lambda^6-1}
 =\frac{h^2Y}{M_zN_zH}
     \left(L+L^2\frac{p'}p+R\left(\log\frac{S_*}{p^2}\right)'\right)
                      dm\wedge dz .                                    \tag{10}
$$
For verification use the frame $dm,dz+(c+p)dm$. The coefficients of $d\xi$ after dividing by $4p^2/B_*^3$ are
$$
       -J_*L-4M_zN_z p'/p,\quad R .
$$
Those of $6\,d\lambda/(\lambda^6-1)$ after dividing by $\lambda/H$ are
$$
      \frac{J_*(\Theta'+c+p)-H(2p+L)p'}{S_*},\quad 1 .
$$
Their determinant gives (10). The two corrections disappear when $p$ is constant and $\Theta'=-c-p$.

For $i,j$ distinct take $d_i,d_j$ the roots of $d^2+Ld+e-mc-\Theta=0$, with $h_i^3=d_i$. Expand the right side of (10) using the two pulled-back elliptic differentials $\eta_i$ from (3) of the elliptic calculation. The coefficient of $2\,dm\wedge\eta_i$ is
$$
  \frac{h^2}{h_i^2(2d_i+L)}
      \left(1+L\frac{p'}p+(p-d_j)\left(\log\frac{S_*}{p^2}\right)'\right)
       =\frac{h^2}{h_i^2}\left(\log(1-d_i/p)\right)' .
$$
Use $S_*=-(p-d_i)(p-d_j)$ and $d_i'+d_j'=1$. This is precisely (2) on that sheet in the $m$ direction. Consequently taking the entire moving logarithm with a closed base weight alone leaves just a logarithmic cup product. Its value for construction comes from differentiating variable potentials, or from the unrestricted corrections in (3) and (8).

## Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_two_logs.py"
~~~

Use Python 3.10 or later with SymPy. The replay checks the moving-line projection, the logarithmic and connection identities, the algebraic correction factor, the quartic specializations and the cofactor example. The field and mixed Hodge arguments are for review.

A constructive question is how to choose $h$ and a divergence-free field with a designed cofactor in (8), allowing a nonzero tangent field. One can also start with a closed form on a component of $S=0$ and use (9) to carry its residue into an equation with fewer poles. Remaining divisors, the trace and the fixed scalar must be checked.

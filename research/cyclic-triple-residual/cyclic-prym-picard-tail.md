# A nonzero Fermat graph in the Picard degeneration

The [Picard correspondence](cyclic-prym-picard.md) has a chart at the Fermat coefficient with an elliptic limit. An angular graph in this chart gives a **nonzero compact Gysin pairing** on the Fermat sextic, detected by the label $vxT^4$. Equations (6)–(7) below give an actual algebraic incidence in the varying family through the graph on a dense chart. This leaves open the extension of its contributing two-form and the nonvanishing of a pairing away from Fermat. In particular it gives no protected certificate. This argument and its [replay](cyclic_prym_picard_tail.py) were prepared with OpenAI Codex assistance.

## The central elliptic map

At $k=0$ write
$$
 n=c^6+d^6=\pi^6,\qquad c=\pi C,\qquad d=\pi B,\qquad
 \Sigma\colon C^6+B^6=1,\qquad \omega_\Sigma=dC/B^5 .
$$
Use $f,y_0,h,d_0$ from the finite flex construction with $b=m=r^6$ and $\ell=0$. Put
$$
 \theta=y_0+h(s-f),\qquad M(s)=1+s+r^6s^2+ns^3,\qquad
 T^6=-M(s)=\theta^2-n(s-f)^3 .
$$
Let $E$ have affine equation $w_E^3=U(1-U)$. There is a degree-three map from the smooth genus-four curve in $s,T$ to $E$ given by
$$
 U=\frac{\theta+T^3}{\theta-T^3},\qquad
 w_E=-\frac{(2n)^{1/3}T(s-f)}{\theta-T^3},\qquad n^{1/3}=\pi^2.             \tag{1}
$$
Indeed the equation of $E$ follows immediately. The function $U$ on the elliptic quotient in $s,T^3$ has a triple pole at the flex and degree three. Both vertical maps to that quotient and from $E$ to the $U$ line have degree three. On the source curve at fixed parameters,
$$
             \frac{dU}{w_E^2}=
                 -\frac{n^{1/3}(\theta+2y_0)}{2^{2/3}}\frac{ds}{T^5}.       \tag{2}
$$
Use coherent real positive roots of 2 in these formulas.

Use a smooth projective surface model $S$ for the parameters $r,\pi,f,d_0$ on one component dominating the $(r,\pi)$ plane. In coordinates $q=\pi^2 f$ this is
$$
 d_0^2=-1-q^3,\qquad
 4(1+q^3)r^6=1-6q^2\pi^2-(12q+3q^4)\pi^4 .
$$
On $\Sigma$ take the nonconstant map $\psi$ to $E$ given by
$$
     U_\Sigma=(1+B^{-3})/2,\qquad w_\Sigma=-\frac{C^2}{4^{1/3}B^2},
       \qquad \psi^*\frac{dU}{w_E^2}=\frac{3\cdot4^{2/3}}2\,C\omega_\Sigma.
                                                                         \tag{3}
$$
We will use the graph of (3) over $S\times\Sigma$ and the two-form
$$
                      \sigma=\frac{\pi^2\,dq\wedge d\pi}{r^5 d_0}.        \tag{4}
$$

## Compact trace at Fermat

Write $X_0$ for the Fermat fourfold. Use the incidence with $s=w^6$ and $T^6=-M(w^6)$ over $S\times\Sigma$, with maps
$$
 e\colon (r,\pi,C,B,w,T,\ldots)\longmapsto
                 [rw^2 : 1 : T : \pi Cw^3 : \pi Bw^3 : w]\in X_0,\qquad
 p\colon (r,\pi,C,B,w,T,\ldots)\longmapsto(S,\Sigma,U,w_E)
$$
where the last two entries use (1). Resolve the graph over smooth projective models, equivariantly for $T\mapsto\omega T,\ w_E\mapsto\omega w_E$. Both maps are generically finite. Above a dense open of $S\times\Sigma$ we can keep the smooth proper family of curves in $w,T$. The chart at infinity uses $T/w^3$, which is a unit there since $\pi\ne0$. With $\gamma=[vxT^4]_{X_0}$ the double-pole symbol, define
$$
              \mathcal A=p_*e^*,\qquad
  \Theta=(\operatorname{pr}_{S\times\Sigma})_*
                    \left(\mathcal A\gamma\smile \frac{dU}{w_E^2}\right).
$$
Here and below use the indicated pullbacks to products. The class $\gamma$ has type $(3,1)$ by Fermat residues and the two characters. The $T$ rotation acts on it by $\omega^2$. This gives
$$
        \mathcal A\gamma\in H^{3,0}(S\times\Sigma)\otimes H^{0,1}(E).
$$
In particular $\Theta$ is a holomorphic three-form on the compact product. We compute it by the [normal lifts and curve trace](cyclic-prym-fano.md#the-trace-of-one-conjugate-symbol).

On $v=1$ the pullback of the affine numerator times the volume has coefficient $c w^{11} T^4$ in the coordinates $r,c,d,T,w$, up to a common sign. The lift in the $T$ direction is regular off $T=0$, including the points over infinity by the projective frame above. Near $T=0$ use the lift in the $w$ direction at fixed $r,c,d,T$. The derivatives of the equation on the chart are $6T^5$ and $6w^5M'(s)$. Thus contracting the two normal lifts gives the Čech coefficient
$$
              \frac{c w^{11} T^4}{(6T^5)(6w^5 M'(s))}
                            \,dr\wedge dc\wedge dd .
$$
The second lift here uses the spatial derivative along the parametrization in the pullback of the normal sequence. Cup with (2) and take the curve trace by residues at $T=0$. Since $ds/dT=-6T^5/M'(s)$ and there are six values of $w$ at each root of $M$, this gives, up to a common nonzero scalar,
$$
 \Theta=c\,n^{1/3}\sum_{M(s)=0}
       \frac{s(\theta+2y_0)}{M'(s)^2}\,dr\wedge dc\wedge dd .
$$
At such a root write $z=s-f$. Then $M'(s)=\theta(\theta+2y_0)/z$. The sum is
$$
 \frac1n\sum_{nz^3=(y_0+hz)^2}
       \frac{z+f}{z(3y_0+hz)}=\frac{d_0}{n y_0^2}.
$$
Indeed the sums of $1/z$ and $1/(3y_0+hz)$ are $-2h/y_0$ and $1/y_0$, respectively, by the cubic logarithmic derivative.

Finally $dc\wedge dd=-\pi\,d\pi\wedge\omega_\Sigma$. In the [flex notation](cyclic-prym-picard.md#the-rank-one-test) the derivative of $b$ with respect to $f$ at fixed $n$ is $-3nJ^2/(4g^2)$. Hence
$$
         \frac{d_0}{\pi^2y_0^2}\,dr\wedge d\pi=-\frac12\sigma .
$$
This proves
$$
                   \Theta=\text{nonzero constant}\ \sigma\wedge C\omega_\Sigma .
$$
In particular (4) is holomorphic on $S$ by the compact correspondence and contraction at any point of $\Sigma$ where $C\omega_\Sigma$ is nonzero. These calculations only use the smooth special member and the proper trace on its curve family.

## The Gysin pairing

Let $j_i$ be the graph over $S\times\Sigma$ of $(U,w_E)=(U_\Sigma,\omega^i w_\Sigma)$ for $i=0,1,2$. Then
$$
      \left\langle e_*p^*(j_i)_*\sigma,\ \overline\gamma\right\rangle
                  \ne 0 .                                               \tag{5}
$$
Indeed by projection formula this is the pairing of $(j_i)_*\sigma$ with $\overline{\mathcal A\gamma}$. The latter is a nonzero multiple of $\bar\sigma\wedge\overline{C\omega_\Sigma}\wedge dU/w_E^2$. Using (3), the integral is a common nonzero multiple of
$$
           \omega^i\int_S\sigma\wedge\bar\sigma
                \int_\Sigma C\omega_\Sigma\wedge\overline{C\omega_\Sigma} ,
$$
which is nonzero by positivity. These are supported classes, since the inverse image of the graph is a proper divisor and $p,e$ are generically finite. More explicitly $(j_i)_*\sigma$ is the graph divisor class times the pullback of $\sigma$. Pulling back that Cartier divisor and pushing the result to $X_0$ gives the corresponding sum of Gysin images on resolutions.

One can use the graph equations on the dense chart itself. Before resolving $e$ the family and the map to $E$ are independent of $\Sigma$ over a general point of $S$. Thus the graph preimage there is finite over the curve family in $w,T$ by the finiteness of $\psi$, and no further divisorial components lie over an exceptional angular point. In resolving $e$, an exceptional divisor over a proper subset of $S$ has zero pullback of $\sigma$. Over general $S$, indeterminacy can occur only at an infinity of $\Sigma$ with $w=0$. Indeed at $w=\infty$ divide the frame by $w^3$, and at an angular infinity multiply by a local parameter clearing $C,B$. At simultaneous $w=0$ and angular infinity all limiting images lie in $u=w=0$ on $X_0$, since the affine $v$ coordinate is one and $u=rw^2$. Such images contribute nothing in type $(3,1)$. This leaves the closures of the graphs on the dense chart for (5).

## The algebraic incidence through these graphs

Now vary $k$ in the original equation and keep
$$
 \ell=k(r^3+rd+cd),\qquad m=r^6+k((r^3+r^2)cd+rd^3),\qquad b=m-\ell^2/4.
$$
The flex $f,y_0,h,d_0$ varies with $b,n$. Keep $A,D,\lambda,W$ from the [Picard cubic](cyclic-prym-picard.md#three-lines-per-picard-point). On the chart
$$
 A=\ell^3 a,\quad W=\ell^2 w_1,\quad
 v_*=-\frac{d_0}{2y_0},\quad e_*=v_*+\frac{h}{y_0}\ell^2 a,\qquad
 \delta=1-\frac{\ell^2(f/2+\ell^2a)^2}{y_0^2},
$$
one has
$$
 D=\ell e_*,\qquad
 \lambda=-\frac12-\frac{\ell(f/2+\ell^2a)}{2y_0},\qquad
 w_1^3=a\left(e_*^3-\tfrac{27}4n a\,\delta\right).
$$
Here $a$ is a new variable local to this construction. At $\ell=0$ the last equation is an elliptic curve, identified with $E$ via
$$
               U=\frac{27na}{4v_*^3},\qquad
               w_E=\frac{\pi^2 w_1}{\kappa v_*^2},\qquad
               \kappa^3=4/27,\quad\kappa>0 .
$$
Use the varying incidence
$$
           U_\Sigma e_*^3=\tfrac{27}4 n a\,\delta,\qquad
           w_1^3=a e_*^3(1-U_\Sigma).                                  \tag{6}
$$
At the generic central point it has the three branches
$$
             a=\frac{4 v_*^3 U_\Sigma}{27n},\qquad
             w_1=\omega^i\kappa v_*^2 w_\Sigma/\pi^2 .
$$
The displayed equations have invertible Jacobian with respect to $a,w_1$ there. Thus they deform these branches on an étale chart. This assertion concerns the branches with finite $a$ only.

The same scaling on the correspondence (6) of the Picard note uses its $t=\ell t_1$. The resulting equations are
$$
 \begin{aligned}
  s&=f+\ell t_1+\frac{e_*}{3a}t_1^2,\qquad T=-w_1t_1/(3a),\\
  0&=r_0+r_1(s-f)-\frac{e_*^3+27n a\lambda^2}{27a^2}t_1^3 .           \tag{7}
 \end{aligned}
$$
At $\ell=0$ they give exactly (1) with $U,w_E$ as just specified. Indeed $\theta=(v_*^3+27na/4)t_1^3/(27a^2)$ and $T^3=-(v_*^3-27na/4)t_1^3/(27a^2)$. These formulas give $U$ and substituting $s-f$ gives $w_E$. Conversely the nonzero linear coefficient of $t_1$ in $T$ recovers all three points of the general fiber of (1). Hence these are the actual three branches with the graph pairing (5) on this chart.

For a deformation one has to distinguish their characters. With the **same** central form on all three branches the three integrals in (5) cancel. Giving the $i$th branch the form $\omega^{-i}\sigma$ avoids that cancellation at the center. There is no argument here that these values extend to a compact holomorphic two-form on a generic component of (6)–(7). Additional points at infinity and monodromy can matter. A construction of such a form together with control of the specialization of the pairing, or a direct calculation on the fixed member, remains open.

## Replay

After the Picard replay, run

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_picard_tail.py
~~~

The script verifies (1)–(3), the residue sum, the surface change and the scaled incidence. The compact correspondence, specialization scope and pairing are mathematical arguments for review.

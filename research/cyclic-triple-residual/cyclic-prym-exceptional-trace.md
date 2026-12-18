# Moving a threefold in a fixed product of four curves

**Compact calculation for review.** Use the [exceptional sections](cyclic-prym-exceptional-lines.md) for $k=5/7$. We compute one correspondence on the whole negative $(3,1)$ space of the protected sextic. All 26 resulting holomorphic three-forms are obtained by **normal motion** in the product of two elliptic curves and curves of genera four and eight. A single formal arc gives a direct independence check. The construction still requires a nonzero supported relation for the [protected certificate](../../data/cyclic-triple-residual/instance.rec). [Replay](cyclic_prym_exceptional_lines.py). Prepared with OpenAI Codex assistance.

## The trace

Use $\mathcal B,E,r,P,U,V,g,J,m,\nu$ from the [section calculation](cyclic-prym-exceptional-lines.md#the-threefold-of-sections). Work over $\mathbb C$. Write $\gamma_N$ for the primitive double-pole class of a [negative label](cyclic-prym-fixed.md#labels-and-consequences) $N$ with exponents $(i,j',l,p,q,o)$ in record order. Thus $l=1,4$. Deform the sextic $F$ by $\epsilon y N/T$ as in the [target calculation](cyclic-prym-wave-targets.md#the-deformation-family). On $y=1$ put
$$
          H=R^{\min(i,o)}t^{j'} x^p Z^{(l-1)/3},\qquad
          \dot G=
          \begin{cases}
             H&i=o,\\
             2L H/w&i-o=3,\\
             -zL H/w&i-o=-3.
          \end{cases}                                                  \tag{1}
$$
This follows by splitting $yN/T$ into the constant, $u_0^3$ and $w_0^3$ slots of the pair presentation and differentiating its quadratic correction. Use (3) of the section calculation to solve for $\dot r,\dot P$ at fixed $s,c,z$. Differentiate $g$ using the simple roots of $P$. Subscript $c$ denotes the ordinary $c$ derivative at fixed $s,z$.

The correspondence from the original sextic to $\mathcal B\times E$ on these labels gives, up to a common nonzero scalar,
$$
   \boxed{\quad \gamma_N\ \longmapsto\
                  \Omega_N\otimes [v\,dv/u^4],\qquad
   \Omega_N=\frac{d-b}{m\nu V_3}
          \left((r_c)_2\dot g-g_c\dot r_2\right)\,
                            ds\wedge dc\wedge dz .\quad}              \tag{2}
$$
The first summand includes the **motion of the elliptic mark** at $t=\infty$. In fact for the three small multipliers it gives the entire value.

### Removing the ordered roots

Write $\Delta=\operatorname{disc}_t P$. For a quadratic $D=\sum D_i t^i$ put
$$
 \begin{aligned}
 \mathcal L_P(D)={}&2(P_2^2-3P_3P_1)D_0
                 +(9P_3P_0-P_1P_2)D_1+2(P_1^2-3P_0P_2)D_2,\\
 D_N={}&(r_c)_2\dot P-\dot r_2 P_c .
 \end{aligned}
$$
In (1) every $\dot G$ has $t$ degree at most five after substitution, as does $G_x$. The leading equations therefore give $\deg D_N\le2$. We obtain
$$
        \Omega_N=\frac{\mathcal L_P(D_N)}{\nu V_3\,\Delta^{5/6}}\,
                                           ds\wedge dc\wedge dz         \tag{3}
$$
with one coherent choice of root. Indeed, for a variation $\delta P=D$ of degree at most two, differentiating the three roots gives
$$
  (d-b)\delta g
     =-\frac{J}{m^3}\left(D(a)+(1+g)^2D(b)+g^2D(d)\right)
     =-\frac{J\mathcal L_P(D)}{m^3 P_3^2(d-b)^2}.
$$
The last equality follows by symmetric polynomials. The sixth power of $-J/(m^4 P_3^2(d-b)^2)$ is $\Delta^{-5}$. Apply the formula in direction $D_N$ to get (3).

For $N=T(2T^3+k(u_0^3+u_0yw_0+v_0x_0y))M$ with $M=v_0x_0,v_0 y,u_0w_0$, the variation gives $\dot G=VM$ on $y=1$. This is the derivative in $Z$ multiplied by $M$. Thus $\dot r=0,\dot P=-M$. The two formulas give exactly $\Phi_M$ in the [three field tests](cyclic-prym-exceptional-lines.md#three-small-field-tests), since
$$
        M(a)+(1+g)^2M(b)+g^2 M(d)=2m_0^*+m_1^*+2m_2^*.
$$

## Compact comparison

Here are details of the graph and differential calculation. It suffices to work over a smooth dense open of $\mathcal B$ and **all** of $E$. The same component may be used for all velocities by the implicit equations (3) of the section calculation, over a simultaneous deformation base. Equivalently use just the individual partial derivatives of that deformation. The section variables and the roots vary with $s,c,z$ held as independent coordinates. On the elliptic factor (5) of that calculation uses the deformed $P$, with $v,u$ held fixed.

Over the product use the [quartic pair incidence](cyclic-prym-wave-targets.md#the-simple-form-on-the-pencil)
$$
      u_0 w_0=R,\qquad u_0^3+j w_0^3+(jL-E_0)/\nu=0 .
$$
Here $L,E_0$ are the two slots in the deformed sextic, multiplying $u_0^3,w_0^3$. At the center $L=k(Z+txy)$ and $E_0=0$. The coordinates are homogeneous on the elliptic curve. The incidence is finite flat of degree six since the leading forms in $u_0,w_0$ have no common projective zero. It maps everywhere to the sextic as $t,y$ have no common zero. It is smooth on the indicated open. Indeed away from $R=0$ it consists of a quadratic choice with simple branch by the [seed conditions](cyclic-prym-exceptional-lines.md#choosing-and-checking-the-component), then an étale cube-root choice. At $R=0$ the nonzero $L$ gives two disjoint sets of three simple solutions. The conditions persist over a suitable open in the deformation by properness over the base. Close the central incidence as a cycle, resolving if necessary. Call its pullback followed by trace $A$.

The rotation of $T$ acts on the product by rotation of $u$ on $E$. Hence $A\gamma_N$ of type $(3,1)$ and eigenvalue $\omega^{-1}$, for a primitive cube root $\omega$, must be in $H^{3,0}(\mathcal B)\otimes H^{0,1}(E)$. Indeed $(1,0)$ on $E$ has the other eigenvalue. Cup with $\eta=dv/u^2$ and integrate over $E$ to recover the first factor up to a fixed nonzero scalar. This is a compact holomorphic form. Computing it on a dense open as a form determines it everywhere.

### Computing the pairing at infinity

Use the normal sequence description of the primitive double-pole class, as in the [fixed-frame trace](cyclic-prym-frame-product.md#compact-trace-of-the-same-quadratic). Its Čech representative is given by differences of local normal lifts $\xi_N$ with $\xi_N F=N$, contracted against the simple volume $\Omega_X$, up to a common sign. Write $p$ for the finite cover of the product and $f$ for evaluation in the projective space of the sextic. Where $p$ is étale, differentiating the deformed $f$ at fixed product point gives a lift $\dot f$ with
$$
                      dF(\dot f)=-yN/T .
$$
Thus a meromorphic splitting of the traced representative is
$$
                \operatorname{Tr}_p\big(
                       \iota_{\xi_N+(T/y)\dot f}\Omega_X\big)             \tag{4}
$$
with the remaining arguments pulled back by $f$. One may use separate local lifts at the points above the product chart. The differences are precisely the traced cocycle.

For clarity, ramification of $p$ does not create additional poles of (4). Work locally in the total deformation and take a regular vector field along the family of hypersurfaces, normal in the ambient spatial coordinates, with $\xi_N F_\epsilon=N$. Lift the relative simple volume to an absolute four-form annihilating the tangent lift
$$
                    \partial_\epsilon-(y/T)\xi_N .
$$
Multiplying this absolute form by $T/y$ leaves at most the pole at $y=0$. Indeed changing a regular horizontal lift introduces only one contraction with its difference, multiplied by $d\epsilon$. Pull back to the total incidence and take finite trace to the product with parameters. The trace of a regular form is regular between smooth varieties in characteristic zero, also at branch points. This can be checked in codimension one by a parameter $t'=u'^e$, where summing conjugates of regular differentials introduces no negative powers. The pole divisor $y=0$ is pulled back from the product with parameters. The coefficient with $d\epsilon$ first, at $\epsilon=0$, gives (4) on the étale open and hence its extension. This calculation can be done in analytic neighborhoods of the finite fibers.

At infinity the incidence is étale and the regular part from $\xi_N$ has no residue. Use $Y'=1/t,\ X'=x/t,\ R'=R/t^2,\ T'=T/t$ in the affine notation. The trace of the simple volume from (6) of the section calculation has, up to sign and scale, expression
$$
       \frac{dY'\wedge dX'\wedge dR'\wedge dz}
                   {3\nu (T')^2\,\widehat V},\qquad
                         \widehat V=(Y')^3 V .
$$
Only the value of its contraction at $Y'=0$ is needed before multiplication by $T'/Y'$. There $yN/T=0$ in homogeneous coordinates and $T'\ne0$, so the deformation velocity is tangent, determined sheet by sheet by the point velocity in these four coordinates. Here $X'=s+cY'$, $R'=r_2+r_1Y'+r_0(Y')^2$ and $\widehat V=V_3$. At fixed elliptic coordinate we have
$$
        v=-1/g,\qquad Y'=\frac{gv+1}{dgv+a},\qquad
              \delta Y'=\frac{\delta g}{J}\qquad (Y'=0)
$$
for parameter variations evaluated at a point initially over infinity. Here $\delta$ differentiates the displayed rational function with $v$ held constant, before setting $v=-1/g$. The determinant in arguments $\partial_\epsilon,\partial_s,\partial_c,\partial_z$ is therefore
$$
                      \frac{(r_c)_2\dot g-g_c\dot r_2}{J}.
$$
Take residues of (4) against $\eta$. At these points $dY'/dv=-g^2/J$, $T'=m u/(a-d)$, $u^3=(1+g)/g^2$. All three residues are equal. Including their multiplicity gives the factor $(d-b)/(m\nu V_3)$ in (2), up to a common sign. This proves the compact formula.

## The fixed product and the motion

On a further finite cover choose variables satisfying
$$
 \begin{aligned}
  E_g&:\ b_g^3=g(1+g),&
  E_R&:\ b_R^3=p^3-1,\qquad
        p=\frac{z^{1/3}r_2}{K_s},\quad b_R^3=\frac{C P_3^2}{1+s^6},\\
  C_s&:\ K_s^3=1+s^6,&
  C_z&:\ \nu^2=z^2-4,\quad H_z^3=z C .
 \end{aligned}
$$
Here $H_z,K_s$ are names of coordinates. The two expressions for $b_R^3$ agree by the leading equation $C P_3^2-z r_2^3+1+s^6=0$. It is unchanged by (1). Take smooth projective models. The product of the four curves has the fixed holomorphic four-form
$$
          \Lambda=\frac{dg}{b_g^2}\wedge\frac{dp}{b_R^2}
                      \wedge\frac{ds}{K_s}\wedge\frac{dz}{\nu H_z}.      \tag{5}
$$
The first two curves are elliptic. The third has genus four by the six branch values, with the differential regular also at infinity. The last has degree six over the line, with index three at zero, infinity and the two roots of $w+k^2$, and index six at $2,-2$. Hence it has genus eight. The displayed differential is regular, with order zero at infinity in a local parameter there. The orders of $\nu H_z$ in the coordinates downstairs at the finite branch values are $1/3$ or $1/6$.

The image of the lifted section threefold is a hypersurface. Indeed $s,z,p$ are independent by $(r_c)_2\ne0$. For the deformation (1) contract (5) with the velocity of this map and pull back in the three other arguments. The result is a common nonzero multiple of (2). To check it, the determinant in the first two factors reduces to
$$
                \frac{z^{1/3}}{K_s}\,
                      \left(\dot g(r_c)_2-g_c\dot r_2\right).
$$
Use $V_3=2 C P_3$ and $m^3=-P_3 g^2(1+g)^2(d-b)^3$ for the remaining factors. The contraction depends only on the normal velocity, since changing the lifting by a tangent vector gives zero on three tangent arguments. The statement works on a dense open of the map and does not require an embedding of the projective model.

### What would give a certificate

The [product and converse argument](cyclic-prym-wave-lines.md#the-product-and-the-converse) applies with this $\mathcal B$ and $E$. The correspondence is algebraic over a number field and equivariant. It is nonzero on the protected negative sign by the three small multipliers. Thus it injects there by the [fixed irreducibility calculation](cyclic-prym-global.md). A nonzero $\Omega_N$ paired with $[v\,dv/u^4]$ gives a primitive middle class on the product with nonzero pairing with its conjugate. If this class is supported on a proper subset, the transpose followed by projection gives a nonzero supported class in the protected sign. Conversely a certificate gives support after applying the correspondence. As in that argument, composition with a correspondence of degree zero preserves the support condition by writing the classes using Gysin maps from resolutions of divisors. This gives the equivalence with the field test also for every nonzero constant combination in (2).

Consequently the [wedge criterion](cyclic-prym-wedge.md) applies as well. A product of a holomorphic one-form and a holomorphic two-form on a finite cover pairing nontrivially with the pullback of one of (2) would suffice. One way to seek it is through the fiber periods of either elliptic coordinate in (5), or of a sum after choosing origins and identifying the two elliptic curves. The test is for a [nonzero algebraic period](cyclic-prym-wave-critical.md#the-two-constructions-on-a-pencil) of the resulting relative two-form. Just wedging three forms from the four fixed curves cannot supply the required pairing, by the [width obstruction](cyclic-prym-global.md#a-restriction-on-sources-for-a-construction). The new input here is the normal motion. No successful period or wedge has been identified.

## Verification on a single branch

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_exceptional_lines.py"
~~~

Use Python 3.10 or later with python-flint 0.9. The [script](cyclic_prym_exceptional_lines.py) checks the [seed](cyclic-prym-exceptional-lines.md#choosing-and-checking-the-component), the three small multipliers by both formulas, and the following rank witness. Use
$$
                j=6+e,\qquad s=9+e,\qquad c=5+e\pmod{13}
$$
on the same implicit branch through order 25. For all 26 labels in lexicographic order take the first 26 coefficients of $\mathcal L_P(D_N)$ in increasing powers of $e$ as rows. The determinant is **3** modulo 13. All series use coefficient lifting by the same invertible Jacobian, with no division by a factorial. Thus the determinant lifts to a nonzero number in characteristic zero. This proves independence of the three-forms over the constants by testing their scalar coefficients in the same local frame. The arc is used for evaluation of coefficients, without restricting three-forms as differential forms on a curve. The compact geometric comparison and its implications require mathematical review.

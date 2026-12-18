# Prescribing the constant moment on a complete generic curve

**Result for review at $k=5/7$.** For the [square construction](cyclic-prym-wave-square.md), after summing all 24 inner positions and all three outer centers one can prescribe an arbitrary affine function of the pencil parameter. This includes the desired **nonzero constant**, also after summing the cube-root choices and taking parity. The input two-form is rational on a specified cover and regular at every place over a complete generic curve. Prescribing that constant separately for each cube root is incompatible with closedness. Prescribing it on the sum gives **closed weights on a small analytic open**, by a linear evolution in twelve functions. **Update.** The [two-direction test](cyclic-prym-wave-square-weights.md) rules out compact extension with a nonzero moment for this shared-weight construction. Algebraicity of local solutions and the [protected certificate](../../data/cyclic-triple-residual/instance.rec) remain open.

The use of branch tangencies and a separate trace of the moving centers follows a suggestion from `hodgepodgeconjecture`. [Exact replay](cyclic_prym_wave_square.py). Prepared with OpenAI Codex assistance.

## The rational curve

Use the original [wave cover](cyclic-prym-wave-moment.md#the-field-and-the-moment) over $\mathbb C(x,z,a)$. Set
$$
 \begin{aligned}
 w&=z^2-4,\qquad D=w-4ak^2,\qquad t=ak^2w/D,\qquad
 \theta^6=a^4(1+4a)^5D^3,\qquad z=\rho^{-3},\\
 B&=(1+2k/w)x,\qquad m=kx+t,\qquad b=k+2Bt,\qquad
 c=k^2 x^2/w+B^2t,\qquad n=1+x^6 .
 \end{aligned}
$$
The reference root $Z^3=z$ is fixed for computing the elliptic moment, independently of $\rho$. On the line of coordinate $d$ over $\mathbb C(x,\rho)$ write
$$
 \begin{aligned}
 M_0&=kx-3zd,\qquad C_0=k^2x^2/w+3\rho z d^2,\qquad E=n+2zd^3,\\
 D_0&=C_0+B^2M_0-kB,\qquad K_0=k-2BM_0,\qquad f=k^2-4M_0 C_0,\\
 l&=k^2wD_0+(k^2+w)f,\qquad H_0=wD_0+f.
 \end{aligned}
$$
The condition on $d$ is $4(M_0+t)(C_0+B^2t)=(k+2Bt)^2$. Hence
$$
           t=\frac f{4 D_0},\qquad j=m-3zd=\frac{K_0^2}{4D_0},\qquad
                    a=\frac{wf}{4k^2 H_0} .                            \tag{1}
$$
In particular $d$ runs through the three roots of $Q=f-4tD_0$ at a general $t$. The degree is three because $f,D_0$ are coprime of degrees three and two.

In (2) of the square construction, use $W_*=\theta Y_*$. One can take
$$
   \mathcal Y^6=P=w^{10} f^4 l^5 E,\qquad
   W_*=\frac{\epsilon K_0}{4k^3 H_0^2}\mathcal Y,\qquad \epsilon^6=-1 . \tag{2}
$$
Indeed $\theta^6=w^{10}t^4(k^2w+4(k^2+w)t)^5/(k^{18}(w+4t)^{12})$ and $Y_*^6=-4j^3E$. In particular $W_*^6$ has the stated value. On the original cover use $W=\kappa W_*$ at the positions of the inner calculation. No individual choice of $\theta$ needs to be included in the residue field.

## Branch tangencies

The product $g_0=f l E$ is squarefree of degree nine over the coefficient field by the replay. The simple roots of $E$ give a geometrically integral degree-six cover. For $V=X\partial_x+R\partial_\rho+U\partial_d$ seek
$$
       \sigma=\frac{1}{\mathcal Y}\iota_V
                       (\mathrm dx\wedge\mathrm d\rho\wedge\mathrm d d).
$$
Here $\mathrm d d$ denotes the differential of the center $d$. The inverse character is the one pairing with $W_*$. The exact conditions for regularity of this absolute form along the complete curve over $\mathbb C(x,\rho)$ are
$$
   \boxed{\quad \deg_d X,\deg_d R\le3,\quad \deg_d U\le5,\qquad
           V(g_0)=0\bmod g_0,\quad X,R,U\in\mathbb C(x,\rho)[d] .\quad}       \tag{3}
$$
Indeed over a moving root $\alpha$ of multiplicity $i$ in $P$, write $d=\alpha+v^e$ with $e=6/\gcd(6,i)$ after an étale extension. The $v$-orders of the denominator and the vertical part of $\mathrm d d$ are $ei/6$ and $e-1$. Thus $X,R$ cannot have poles. The remaining numerator $U-X\alpha_x-R\alpha_\rho$ must vanish at the root, exactly the tangency condition. This also precludes a pole of $U$. Unbranched finite points allow no poles. At infinity $\mathcal Y$ has a pole of order five and $\mathrm d d$ one of order two. This proves (3). The nine linear conditions on fourteen coefficients have rank nine by the replay.

## The trace

For any $V$ in (3) put
$$
 \begin{aligned}
 N_V={}&K_0D_0\left(\frac{V(E)}E+2\frac{V(z)}z\right)
                    +3K_0 V(D_0)-6D_0 V(K_0),\\
 T_V(t)={}&\sum_{Q(d)=0}
                \frac{N_V(d)}{D_0(d)^2 Q'(d)},\qquad Q'=\partial_d Q .
 \end{aligned}                                                        \tag{4}
$$
In the sum, evaluate after differentiating on the threefold with independent $x,\rho,d$. The result of summing $u^2\eta_e\wedge\sigma$ over the 24 positions at each of these centers is
$$
       \frac{2\epsilon\rho^3}{9 k w^2}\,T_V(t)\,
                 \frac{\mathrm dx\wedge\mathrm dz\wedge\mathrm da}
                          {Z^2\theta}.                                 \tag{5}
$$
Here one choice of $\mathcal Y$ per center is counted. The six conjugates give identical terms by character. To check (5), wedge the [logarithmic identity](cyclic-prym-wave-square.md#the-identity) with $\sigma$ and use
$$
 V\log(z^2 E/j^3)=N_V/(K_0D_0),\qquad
       z_\rho=-3z/\rho,\qquad a_d=w^2 D_0 Q'/(4k^2 H_0^2)
$$
at a root. Equations (1) and (2) give the stated constant. Derivatives of $d$ are thus included.

The function $T_V$ is affine in $t$. Indeed the numerator $N_V$ is polynomial of degree at most seven by (3). Apply the residue theorem to $N_V\,\mathrm d d/(D_0^2 Q)$. At the two simple roots of $D_0$ the poles have order at most two and the constant and first Taylor coefficients of $1/Q$ there are respectively constant and affine in $t$. At infinity $\deg D_0^2Q=7$ with fixed leading coefficient and next coefficient affine in $t$. Its residue has the same bound. The trace can also be computed by reducing $N_V/D_0^2$ modulo $Q$ and taking its quadratic coefficient divided by the leading coefficient of $Q$.

The map from the five-dimensional space (3) to this two-dimensional space has **rank two** by the replay. Thus one may prescribe
$$
                              T_V=w^2/\rho^3 .                          \tag{6}
$$
Equation (5) then has the same nonzero coefficient for all three choices of $\rho$. Adding the translates under $(z,u)\mapsto(-z,-u)$ as in the [moment test](cyclic-prym-wave-moment.md#the-field-and-the-moment) doubles the constant coefficient. Indeed $m,b,c,n$ are unchanged and the transformation preserves $p$ with its argument changed. In the unshifted elliptic numerators $m^2+3zbu$ and $2m^3+9zmbu+27z^2(u^6+cu^2+n)$ the two signs cancel. The raw differential after multiplication by $Z^2\theta$ changes by the additional sign from $1/z$, canceling the sign of the base volume. Equivalently lift the signs by $(\rho,d)\mapsto(-\rho,-d)$, keeping $\mathcal Y$ fixed. All reference scales for the final values are held common. This verifies the prescribed **summed moment** as an equality of forms.

## Closedness on this family

On (3) the extra condition for closedness is
$$
             6(\partial_x X+\partial_\rho R+\partial_d U)
                           =10\frac{V(w)}w+4\frac{V(f)}f+
                                      5\frac{V(l)}l+\frac{V(E)}E.        \tag{7}
$$
The right side is polynomial in $d$. The leading coefficient in degree four on each side is $30[d^5]U$. Thus there are four scalar equations. Write $V=V_0+\sum_{i=1}^3 b_i V_i$ with one solution $V_0$ of (3),(6) and a basis of the common homogeneous kernel. Take $b_i$ functions of $x,\rho$. If the first two components of $V_i$ are written in the basis $1,d,d^2,d^3$, denote their two $4$-by-$3$ matrices by $P_1,P_2$. The leading part of (7) up to scale is
$$
                          P_1\partial_x b+P_2\partial_\rho b .
$$
At total orders one, two and three the differentiated leading rows have full row ranks $4,8,12$. For order $j$ take $j$ copies of the four equations, shifted in the $j+1$ slots for the derivatives of order $j$ in the two variables. The replay verifies these statements by nonzero minors. In particular at order three the matrix is **square and invertible**.

Consequently value, first and second derivatives at an ordinary point have $3+(6-4)+(9-8)=6$ free scalars before the higher compatibility conditions. All third derivatives are rational affine expressions in these lower entries. Further differentiations determine every higher entry for a solution. Equivalently, choosing six independent entries gives an affine connection on six unknowns. Curvature and its derivatives give linear tests for the initial values. This calculation applies with the two coefficients of $T_V$ prescribed **for one $\rho$**. It does not impose (6) separately as a necessary condition on a weight which succeeds only after the full trace.

### Prescribing the individual trace stops at order seven

In fact (3),(6),(7) together have **no solution even locally on an open set**. Use the fourteen original coefficient functions and impose (3) and (6) through order $n$, and (7) through order $n-1$, in Taylor coefficients at an ordinary point in $x,\rho$. Use remainders on division by $f,l,E$ for the nine tangencies and the corresponding polynomial quotients in (4),(7). Use the two evaluations of (4) at $t=0,1$ by reduction modulo $Q$. These are evaluations of the rational trace, regardless of ramification of the original cover there. Include one further column for the common scalar multiplying the two copies of the right side of (6).

* At order six the system has 392 rows. The 392 coefficient columns already give full rank, so the prescribed jet exists and is unique.
* At order seven there are 508 rows. The 504 coefficient columns together with the extra column have rank 505. Thus even arbitrary jets cannot produce the nonzero constant.

Both claims at the generic point follow from the full ranks in the [jet replay](cyclic_prym_wave_square_jets.py) by nonvanishing of minors. A solution on any complex open would have jets at a point of that open where the same minors are nonzero.

### Construction with the summed trace

Work near a general point of the $x,z$-plane and take the three local determinations $\rho_i$ of $z^{-1/3}$. On each choose a vector field $V_i$ as in (3). Prescribe
$$
                     \sum_{i=1}^3 T_{V_i}=w^2 z .                     \tag{8}
$$
Equations (5) and $\rho_i^3=1/z$ show this gives the desired nonzero constant after trace. In the analytic calculation use the two neighborhoods exchanged by parity, disjoint after shrinking. Use solutions of (8) near each, so that the prescribed coefficients agree after transporting the signs.

The 27 tangencies, the two summed conditions and the twelve coefficients of the $X_i$ are 41 independent linear rows on 42 coefficients. This is a separate [rank check](cyclic_prym_wave_square_jets.py) on two completely split fibers. Thus we can use the twelve coefficients of $X_i$ as unknown functions, set one remaining free slot to zero and solve algebraically for the other entries. Differentiate these expressions in (7). The $x$ derivatives occur only as the derivatives of the twelve unknowns, with coefficient six. The $\rho_i$ derivatives use $\partial_{\rho_i}=(-3z/\rho_i)\partial_z$. This gives a linear analytic system solving for every first $x$ derivative in terms of the values and first $z$ derivatives. The Cauchy–Kovalevskaya theorem gives convergent solutions about a general point with arbitrary analytic initial values along $x=\text{constant}$. By (3) the resulting two-forms are regular over the whole curves above a small bidisc, and by (7) they are closed.

While the positions themselves are algebraic, the local weights need not be. For the [compact criterion](cyclic-prym-wave-moment.md) we need holomorphic extension also over the omitted base divisors on proper models. The preceding [differential lift](cyclic-prym-wave-lift.md) on a different family is an example where imposing a rational closed trace leaves a vanishing cohomology class. The [second direction of regularity](cyclic-prym-wave-square-weights.md#both-complete-generic-curves) prevents the required extension for these common weights.

## Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_wave_square.py"
python3 -B "$d/cyclic_prym_wave_square_jets.py"
~~~

Use Python 3.10 or later and python-flint 0.9. In addition to the rational calculation in the [inner note](cyclic-prym-wave-square.md#verification), the program checks the following two specializations, with $z=\rho^{-3}$.

| Prime | $(x,\rho,d)$ | $(j,\ell,E)$ | Tangency rank | Trace rank | Leading ranks |
|---:|---|---|---:|---:|---|
| 1009 | $(2,3,1)$ | $(238,947,663)$ | 9 | 2 | 4, 8, 12 |
| 1013 | $(3,7,2)$ | $(914,436,733)$ | 9 | 2 | 4, 8, 12 |

All polynomials are built before evaluating $d$ for the branch and outer tests. For the trace calculation six values of $t$ check the affine dependence at each specialization. The reported ranks use the first two values. The inner test computes in the full degree-24 algebra. The nonzero ranks lift at the generic point in characteristic zero by the minors, using pivot columns for each preceding full-rank solve. The jet calculation uses Taylor coefficients in the two base increments, with one extra order for the differentiated coefficients. It checks orders six and seven at the first prime and seven at the second. For the joint test the cube roots are $3,113,893$ modulo 1009 at $x=2$ and $7,480,534$ modulo 1021 at $x=3$. The argument about absolute forms requires mathematical review.

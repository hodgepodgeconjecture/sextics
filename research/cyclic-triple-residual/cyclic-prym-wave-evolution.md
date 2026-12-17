# One moving curve carrying the required elliptic moment

**Construction for review at the protected coefficients.** For the [plane form of the full wave equation](cyclic-prym-wave-plane.md), a single plane curve of degree 17 suffices for **both algebraic divisibilities** on an open set of its first derivatives. The residual equation for closedness admits a nonsingular evolution in 147 coefficients of the curve. In particular there are convergent local solutions, rational in both plane coordinates, for each of the 26 compact targets and the prescribed scalar. The curve in the construction is smooth and geometrically integral. For the $Ru^3$ target its moving poles give the exact three [elliptic moments](cyclic-prym-wave-moment.md), up to normalization
$$
                               0,\quad 0,\quad 1/9 .
$$
This identity holds even before solving for closedness. The residue two-form after solving is closed and holomorphic on a family of **complete** curves over a small bidisc.

The missing property is algebraic dependence on the spatial parameters $z,a$. The construction gives germs, or formal series rational in $a$ coefficient by coefficient for rational initial data. A solution over a finite extension of $\mathbb C(z,a)$ would suffice. There is no proof of that here, nor of extension of the two-form over a compactification of the base. The [protected problem](../../data/cyclic-triple-residual/instance.rec) is still open. The earlier [transport construction](cyclic-prym-wave-transport.md) used 31 levels and plane degree at most 372. Here one can vary the whole curve, without a level constraint. Prepared with OpenAI Codex assistance.

## The curve and the two divisibilities

Keep $P,Q,I,J,S,\Omega,\delta$ from the [plane calculation](cyclic-prym-wave-plane.md#plane-calculation). Use $S=12I^2 A_0-2J B_0$ for any prescribed pair in degrees at most $3,5$. Write $L_d$ for polynomials through total degree $d$ in $u,x$. Set $n=17$ and take
$$
 H=J h+G,\qquad h=h_{n-6}+h_{n-7}+h_{n-8},\qquad G\in L_{n-3},          \tag{1}
$$
where $h_i$ is homogeneous of degree $i$. The 153 coefficients of $G,h$ vary in $z,a$. In particular $H_z$ differentiates $J$ too. Take $V$ as in [the plane bounds (1)](cyclic-prym-wave-plane.md#plane-calculation) with both $V_z,V_a$ in
$$
        L^-=\{f\in L_{n-1}:\ x^6+u^6\text{ divides }f_{n-1}\},
                         \qquad \dim L^-=147.
$$
The degree subscript on $f$ indicates the homogeneous part. The number of entries is $2\dim L_n+(n+1)+2\dim L^-=654$.

The map on these entries at a general point with general first jets of the coefficients is
$$
 V\longmapsto\left(VP\bmod P,\ VH\bmod H\right).                       \tag{2}
$$
It has rank **646**. Its image contains $(HS\bmod P,0)$ for the entire 31-dimensional pair space. Thus there are eight free entries, and we get rational formulas in the first jets by one matrix inversion. We prove the upper bound on the rank **including** the right sides. The matching lower bound comes from the [replay](cyclic_prym_wave_evolution.py).

### The first coordinate

For $r$ as in the plane bounds write
$$
          VP-12rP=12I^2(VI-4rI)-2J(VJ-6rJ).
$$
The two arguments on the right have degrees at most $n+2,n+5$. In the second one the top degree cancels by Euler's identity. The same bounds work for $HS$ as an output of the pair formula. Indeed in $HA_0$ the summand $Jh A_0$ can be moved to the second slot by subtracting $6I^2 h A_0$ there. This leaves $G A_0$ in the first slot.

Modulo $P$ the pair formula on $L_{n+2}\oplus L_{n+5}$ kills
$$
           (J C,6 I^2 C),\qquad (I b/3,J b/2),\qquad
                         C\in L_{n-4},\quad b\in L_{n-1}.
$$
These subspaces have zero intersection since before reduction their outputs are zero and $Pb$. Hence the first rank is at most $12n+24=228$.

### Four conditions at each of the six slopes

In the kernel of the first coordinate we may suppose $VP\equiv HS\bmod P$. The second output can be represented by $VH-nrH$, of degree at most $2n-1$. Its space modulo $H$ has dimension $\dim L_{2n-1}-\dim L_{n-1}=442$. At each of the six points at infinity with $(u/x)^6=-1$ we show that the section on $H$ vanishes through order three.

Use $s=1/x$, $v=u/x$, and put
$$
     i=s^2 I,\quad j=s^6 J,\quad t=j/(2i^{3/2}),\quad
         \widehat H=s^nH,\quad a_0=s^3 A_0,\quad b_0=s^5 B_0.
$$
Here $i$ is a unit, $j(0,v)=27z^2(1+v^6)$ has simple zeros, and $s,t$ are local parameters after choosing a square root. By (1), $\widehat H$ is a unit times $t-s^3\tau(s,z,a)$ near the slope, with $\tau(0)^2\ne1$ on the open in use. Also
$$
          s^{12}P=4i^3(s^6-t^2),\qquad
          s^{12}S=12s^5 i^2 a_0-2s j b_0 .
$$
For $D_1=s^n V$ write $D_1s=sB$. All four components in $s,t,z,a$ are divisible by $s$, by the radial leading term and the plane bounds. The congruence on $P$ gives
$$
 s(D_1t-3tB)\equiv
       \widehat H\left(\frac{s^2 b_0}{2i^{3/2}}-\frac{3t a_0}{2i}\right)
                                       \pmod {t^2-s^6}.                \tag{3}
$$
Indeed differentiate $s^{12}P$ and use $s^6=t^2$, canceling the nonzerodivisor $t$ after multiplying by $s$.

At $t=\pm s^3$, (3) gives $D_1t=3tB+O(s^4)$. The difference of the two values of $D_1 t$ is $O(s^4)$ because $D_1t$ is a multiple of $s$. Therefore $B(0,0)=0$. On $\widehat H=0$ we now have
$$
         D_1s,D_1z,D_1a=O(s^2),\qquad D_1t-3tB=O(s^5).
$$
The middle two bounds use $V_z,V_a\in L^-$ and the last uses (3). Thus $D_1\tau=O(s^2)$ along this branch. Differentiating $t-s^3\tau$ gives $D_1\widehat H=O(s^5)$ on it. This proves the required vanishing since the representative of the second output in this chart restricts to $D_1\widehat H/s$.

The 24 conditions are independent. Use $s^k f(v)$ for $0\le k\le3$ and $\deg f\le5$ in the degree $2n-1$ chart. Interpolation at the six distinct slopes works successively at each order. Thus (2) with all the added columns has rank at most $228+442-24=646$.

## The equation still to solve

Choose an invertible minor of size 646 in (2), prescribe the eight remaining entries, and solve for $V$ with the above output. Write $K=(VP-HS)/P$, $L=VH/H$. In the plane formula the residual
$$
                         E=\delta V-L-K/6                              \tag{4}
$$
is in **the same $L^-$** as $V_z$. We prove this and describe the pole forms.

Use the open where the plane curve is smooth with 17 simple points at infinity, $h_{n-6}$ is nonzero at the six slopes, and the other intersections with $P$ are 168 transverse finite points. In fact the orders at the six slopes are at least six each by (1), so the finite count forces order exactly six, including the condition on $\tau(0)$ above. The leading $u^{17}$ coefficient is nonzero. Smoothness and these conditions hold on a nonempty open by the checks below. A smooth projective plane curve of this degree is geometrically integral by Bézout. The cover $W^6=QP$ over it is also geometrically integral by the simple finite crossings.

Consider
$$
          \sigma=\operatorname{Res}_{H=0}\iota_{V/H}\Omega              \tag{5}
$$
with the logarithmic factor first. The tangency $VH=LH$ makes this a logarithmic primitive at the generic point of $H$. The residue is a regular two-form on the family of complete normalized covers over a sufficiently small base open, or a small analytic bidisc for analytic coefficients.

* At a finite crossing use $H,P$ as the plane coordinates. On $H$ the $P$ component of $V$ is divisible by $P$. The resulting terms with $P/W$ or $dP/W$ are regular on the cover. There is no problem at other finite points.
* At infinity put $W_*=s^2W$. The ambient volume is up to sign $ds\wedge dv\wedge dz\wedge da/(sW_*)$. Use $\widehat H$ instead of $v$ near each of the simple points. In (5) the tangential numerator components of $D_1$ in $s,z,a$ are divisible by $s$. At the six slopes they are divisible by $s^2$ by (3). On the normalized curve $W_*$ is a unit off these slopes at infinity, and $W_*/s$ is a unit at them. This proves regularity, also for the term with two base differentials.

The exterior derivative of (5) is up to sign the residue of $E\Omega/H$ by [the divergence identity (3)](cyclic-prym-wave-plane.md#plane-calculation). The term involving $S$ has no pole at a general point of $H$. At a slope the resulting three-form is a unit times
$$
                       \frac{s^{n-1}E}{W_*}\,ds\wedge dz\wedge da .
$$
The plane degree bound on $E$ is $n-1$. Regularity thus forces its top part to vanish at all six slopes, proving (4) takes values in $L^-$. In fact $d\sigma=0$ is equivalent to $E=0$, since a polynomial of degree at most $n-1$ vanishing on $H$ is zero.

## Evolving the curve

Write $c$ for the vector of 153 coefficients in (1), $b$ for the eight free entries of $V$ (unrelated to the coefficient in $q$). Then
$$
                   V=V(z,a,c,c_z,c_a,b)
$$
by the rational solution of (2), with the prescribed target understood. Subscripts on $c$ indicate derivatives. The coefficient of $c_{zz}$ in (4) comes **only** from $\partial_z V_z$, so is
$$
                        \frac{\partial V_z}{\partial c_z}.              \tag{6}
$$
Here $V_z$ is a vector field component. To compute (6) for a change $D_0$ in $H_z$ at fixed $H,H_a$, differentiate (2). Use the same minor, set the eight input changes to zero, and take the right side
$$
                             (0,-V_z D_0\bmod H).
$$
Read off the $z$ component. This is a map from 153 coefficients onto all 147 coefficients in $L^-$ on a nonempty open.

For the last assertion the replay tests the **homogeneous** solution, $S=0$, with first free entry one and others zero. A minor of size 147 is nonzero. For any right side one can add a constant multiple of this solution. The corresponding determinant in that constant has degree 147 with nonzero leading coefficient because (6) is linear in the current $V_z$. Thus the surjection holds for general free entries for each prescribed right side. For $Ru^3$ it also holds with all eight entries zero.

Solve (4) for the 147 indicated second derivatives. The other six coefficients of the curve and the eight entries $b$ may be supplied as analytic functions with general initial jets. For the remaining coefficients the right hand sides are rational functions of the independent variables, the supplied data and their derivatives, and the unknown coefficients and their derivatives up to order two with **at most one** $z$ differentiation. For varying prescribed $A_0,B_0$ include their first derivatives as well. Take analytic data where the leading coefficients and minors are units. The Cauchy–Kowalevskaya theorem gives convergent solutions for analytic initial values and first $z$ derivatives of these 147 functions along $z=8$, near $a=1$. This is the normal form of that theorem with mixed second derivatives allowed. One can use the point in the replay, lifting its coefficients to integers. For rational prescribed data regular there, choose the free constant as above and rational initial functions and controls. Formal recursion then gives coefficients in $\mathbb Q(a)$ in the expansion in $z-8$. The right side only uses previously determined terms and the recursion for order $j+2$ divides by $(j+2)(j+1)$.

Consequently for **each** target the resulting field $U$ solves [the full divergence identity](cyclic-prym-wave-plane.md#plane-calculation) over
$$
                            \mathbb Q(a)((z-8))(u,x)
$$
for rational data. This does not assert one curve working simultaneously in the evolution for different targets. The divisibilities alone do allow that. For the nine-term label we get its first-variation representative. The [explicit base derivative](cyclic-prym-wave-targets.md#locating-the-prescribed-scalar) takes it to $-M/25$, so this also gives a local primitive for the scalar with no additional moving plane poles.

## The moving contribution at all 17 positions

Take $S$ from $Ru^3$. Set $\Delta=P/(27z^2)$, $Y=W/\theta$, with $\theta^6=27z^2 Q$, $Z^3=z$. Use the [elliptic differential](cyclic-prym-wave-moment.md#the-field-and-the-moment)
$$
               \eta=\frac{Z(2I\,dJ-3J\,dI)}{81z^2 Y^5}.
$$
Take **absolute** differentials in $u,x,z,a$. At general $x$ sum over the roots of $H$ in $u$ once each, choosing any $W$ above each. The product is independent of that choice. Then
$$
       \sum_{H=0} u^l\eta\wedge\sigma
        =\frac{dx\wedge dz\wedge da}{Z^2\theta}
                   \begin{cases}
                         0&l=0,1,\\
                         1/9&l=2.
                   \end{cases}                                        \tag{7}
$$
The formula uses just the two divisibilities.

Indeed write $u^l\eta=\sum_i g_i\,di/Y^5$ with $i=u,x,z,a$. With the residue convention in (5), the contribution at a root is
$$
                      -\frac{\sum_i g_i V_i}{\theta\Delta H_u}
                                           dx\wedge dz\wedge da .
$$
To see the sign, wedge $u^l\eta$ with $\iota_V\Omega=dH\wedge\sigma$ at $H=0$, and pass the first differential through $dH$. The rational one-form $\sum_i g_i V_i\,du/(H\Delta)$ has no residue at infinity by the degree bounds. At a root of $\Delta$ one has $g_i=g_u P_i/P_u$ by $4I^3=J^2$. Summing residues therefore gives for (7) the coefficient
$$
              \frac1\theta\sum_{\Delta=0}
                                 \frac{g_u \dot\Delta}{\Delta_u^2}.
$$
By [the coefficient extraction (9)](cyclic-prym-wave-moment.md#two-coefficient-extractions) this is $[u^{5-l}]u^3/(9Z^2\theta)$ for $l=1,2$. For $l=0$ the same interpolation uses a polynomial of degree less than eleven, giving zero. The chosen parity translate gives the same normalized value, since $S$ is invariant under the simultaneous negations of $z,u$. All 17 positions move with $z$ at the replay sample.

For algebraic data with $\sigma$ holomorphic over a compactification, (7) would give the global moment test. For a finite algebraic solution of (2), (4) one can instead use (3) of the plane calculation directly, without checking compactness. The extension from analytic motion to such a solution is the open step. In particular taking a finite Taylor approximation, or treating $z$ as a constant coefficient in a specialization, does not work. A more specific construction problem is to choose the free inputs so that the solutions to (6) and (4) come from an algebraic family of plane curves with a closed residue. Formula (7) allows one to focus on this single variation throughout.

## Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_wave_plane.py"
python3 -B "$d/cyclic_prym_wave_evolution.py"
~~~

The [evolution replay](cyclic_prym_wave_evolution.py) uses Python 3.10 or later and python-flint 0.9. For the plane replay include SymPy, NumPy and PyYAML. At $(z,a)=(8,1)$ the curve coefficients and their first derivatives are generated in the indicated monomial order by successive multiplications by 48271 modulo 2147483647 starting with 1234, then reduced modulo the test prime. The following determinants use successive pivot columns and independent rows as specified in the code. The 147 columns for $L^-$ use all coefficients of degree below 16 and the first eleven in degree 16 in increasing $u$ exponent. These are coordinates since the top part is divisible by $x^6+u^6$.

| Prime | Size 646 in (2) | Size 147 at zero target | Size 147 for $Ru^3$ | Last normalized sum at $x=1$ |
|---:|---:|---:|---:|---:|
| 1009 | 726 | 620 | 671 | 897 |
| 1013 | 950 | 88 | 65 | 788 |

The rank upper bound and these unit minors together justify use of the rational formulas in characteristic zero. Each calculation uses a choice of minor on its own open. The program checks the simple discriminant of the curve in $u$ of degree 272 in $x$, the simple leading form and the squarefree resultant with $P$ of degree 168. The discriminant test ensures affine smoothness since the leading coefficient is constant in $x$ and a singular point would give a multiple discriminant zero. For a double root this follows by differentiating its critical value, and worse multiplicities already give a singular discriminant. The resultant counts all finite intersections with multiplicities since the leading coefficients are constant. The count is maximal with the contacts imposed by (1).

All 31 algebraic solves are checked by substitution. For the special target the program also solves for the second derivatives at the point with mixed and second $a$ derivatives of the free curve coefficients initially zero. It differentiates both polynomial congruences and checks the original four-variable divergence after clearing $H^2$. Finally it takes the three sums directly in the degree-17 algebra at $x=1$ by interpolation. These checks concern the linear algebra and the first step of the recursion. The open-set, regularity and convergence arguments are mathematical proofs for review.

# A moving contribution surviving the trace to the prescribed cover

**Result for review at $k=5/7$.** There are explicit moving terms in [equation (8)](cyclic-prym-wave.md#the-moving-term) whose sum, after tracing all point and scale choices and imposing the two required characters, is nonzero modulo the wave operator and all seven adjoints. The output is $M$ times a rational function of $x,z^2,a$. Infinitely many of these outputs are independent over the constants in $K/\mathcal I$.

The two-forms here are logarithmic. They have the wrong weight for the [compact criterion](cyclic-prym-wave-descent.md). One feature is that the classes are independent even though their **derivatives in the moving divisor parameter vanish modulo the adjoints**. The example separates coefficient propagation from the freedom to vary the poles. The prescribed $M$ and the certificate remain open. Prepared with OpenAI Codex assistance.

## One formula on all the sheets

Use the [actual cover](cyclic-prym-wave-descent.md#the-space-and-the-trace), with $m^6=1+x^6$, $Z^3=z$, $\mu=m\psi=m^2 Z\sqrt D\,h^{1/6}$, $u=mv$ and $W=\mu Y$. Write $A,B,C$ for the normalized coefficients. Take the point
$$
           x=6,\quad z=8,\quad a=2,\quad Z=2,\quad m^6=46657 .
$$
Choose an algebraic root $m$ reducing to 114 at 1009 and denote the resulting three shape coordinates by $A_*,B_*,C_*$. Take a root $t_*$ of the specialized $p(v)$ reducing to 340 at the same place. Both choices are possible by simple-root lifting. Use an embedding of the algebraic constants into $\mathbb C$. Put
$$
       \lambda=t_*-C_*,\qquad t=C+\lambda,\qquad R^6=\mu^6 p(t),
       \qquad L=A-A_*,\qquad g=B-B_* .
$$
Here $R$ denotes the marked value of $W$. For $s=1009j$ with a positive integer $j$, use the point and form
$$
       (u,W)=(mt,R),\qquad \theta_s=d\log L\wedge d\log(g-sR).         \tag{1}
$$
Take the sum over the six $R$ values, then over the six $m$ and three $Z$ choices, all over $(x,z,a)$. These sums can be taken in the finite product algebra. Each position is unbranched generically. This includes the required $\beta$ average. Indeed the choices above $(x,-z,a)$ can be paired with the original ones by $(m,Z,R)\mapsto(-m,-Z,R)$. This preserves $A,B,C,t$, sends $u$ to $-u$ and gives exactly the $\beta$ action on (1).

Call the resulting sum of [moving scalars](cyclic-prym-wave-system.md#moving-term-with-the-elliptic-projection-already-taken) $S_s$. For clarity, represent each of the 18 choices of scale in **the same** normalization. Under $m\mapsto e m$, $Z\mapsto q Z$ with $e^6=q^3=1$ the new coordinates are
$$
      A'=e^{-2}q^{-2}A,\quad B'=e^{-3}q^{-1}B,\quad C'=e^{-4}C,
                   \qquad t_e=e(e^{-4}C+\lambda)
$$
where $t_e$ is the resulting position in the common $v$ variable. The six marked roots in that normalization are $Y_\ell=\zeta^\ell R/\mu$, $0\le\ell<6$, for $R^6=\mu^6p(t_e)$. With $L,g$ evaluated on the new shape, their sum before the scalar integration by parts uses the two-form
$$
 \begin{aligned}
 \sum_{\ell=0}^5Y_\ell\ d\log L\wedge d\log(g-s\zeta^\ell R)
  =\frac{6s^5 R^6}{\mu(g^6-s^6R^6)}
           d\log L\wedge(dg-g\,d\log R).                               \tag{2}
 \end{aligned}
$$
This is just partial fractions. The factor $Y_\ell$ occurs because the [relative expression (7)](cyclic-prym-wave.md#the-moving-term) is linear in that root for fixed position. The remaining ingredients before taking scalar adjoints are independent of its choice.

The full result satisfies
$$
                             S_s=M\,G_s(x,z^2,a)
$$
for a rational $G_s$ over the algebraic constants. To see this without expanding it, the root sum (2) removes $R$, leaving the factor $\mu^{-1}$ and rational data in $x,z,a,m,Z$. The differentiated factor has rational logarithmic derivatives. Under a change of reference scale the point differential $\nu_t$ is unchanged, and the elliptic trace projector is unchanged since the map to the fixed elliptic curve changes by an automorphism. For example $I$ scales by $e^{-4}q^{-4}$ and $J$ stays fixed. The two relative coordinates $v,Y$ scale by $e^{-1},e^{-2}q^{-1}$ if the other roots are kept. Thus $\phi$ scales by $eq$. The derivative basis for $\phi$ transforms diagonally, since the changes in $A,B,C$ are by constants. The scalar adjoints transform by the inverse coordinate factors on the coefficients. More explicitly, if $\phi$ is multiplied by $c$ and the three coordinates by $d_i$, the slot $\partial^\alpha\phi$ is multiplied by $c\prod d_i^{-\alpha_i}$. Its coefficient relative to the base volume is multiplied by $\prod d_i^{\alpha_i}/(c\prod d_i)$, leaving $1/(c\prod d_i)$ on the scalar. These changes permute the traced data. Hence $S_s\Omega\phi$ is unchanged, including under the remaining choices of $\sqrt D,h^{1/6}$. The same holds for $M\Omega\phi$. Their ratio descends to $x,z,a$. Both top forms are invariant under $\beta$, giving the stated evenness. This specifies the rational multiplier by a finite computation.

## Detecting the term of one sheet

Near the chosen point use the sheet with $R=0$, and consider the transverse slice on that sheet
$$
                        A=A_*,\qquad B=B_*+sR .                       \tag{3}
$$
At the chosen point the scaled Jacobian of [the three coordinates](cyclic-prym-wave.md#normalization) is $52528155364875/11757218458258$. It is 339 modulo 1009. The following further entries are at that prime,
$$
 \begin{gathered}
     D=859,\qquad (A_*,B_*,C_*)=(182,889,760),\\
     p(t_*)=0,\qquad p'(t_*)=756,\qquad p'(t_*)+p_C(t_*)=536 .
 \end{gathered}
$$
Here the prime on $p$ is in $v$. The polynomial $p$ is squarefree there. Both $\mu^6$ and its reciprocal are regular units. Therefore the equation for $R^6$ solves for $C$ in coordinates $A,B,R$ near the chosen point, with integral formal coefficients at this place. In particular (3) gives a smooth curve germ with parameter $R$. Take the algebraic component containing it.

The nine derivatives of $\phi$ along this curve, starting at order zero, span the entire trace kernel. To check this, use $d/dR$ on the germ. In reduction $s=0$, so $A,B$ are constant and
$$
        C(R)=C_*+\frac{R^6}{\mu_*^6(p'(t_*)+p_C(t_*))}+O(R^7).
$$
The derivative of $C(R)$ is nonzero in the reduced Laurent field. The matrix for derivatives in $C$ alone, with the exact and elliptic columns of [the slice calculation](cyclic-prym-wave-motion.md#the-slice-over-the-c-line), has determinant 146 modulo 1009 at the center. Along the reduced germ the change to the successive $R$ derivatives is triangular with determinant $(dC/dR)^{36}$. Thus the determinant for the germ is a nonzero series modulo 1009. This proves nonvanishing on the characteristic-zero component. The use of reduction here only proves a rank. The remaining collision argument is in characteristic zero.

On (3) the section $v=t$, $Y=R/\mu$ meets a simple branch at the center, and this $Y$ is a uniformizer after choosing $\mu$ locally. Thus the [collision proof](cyclic-prym-wave-motion.md#a-transverse-collision-gives-the-obstruction) applies on this curve. It uses only the nine-derivative rank, the smooth family at the collision and the local parameter on the section. In particular the projected connection derivative of the marked differential along the slice has nonzero class modulo the one-dimensional base connection, even after finite extension. The local Abel integral has leading term $6(R/\mu)^5/(5p'(t_*))$ before the nonzero projector multiplier.

At the generic point of (3) use the two normal coordinates $L$ and $g-sR$. The term (1) has double logarithmic residue one up to orientation. No other term contributes this residue.

* If $A'\ne A$, then $A'-A_*$ is a unit at the center. For $A'=A$ and $B'\ne B$, the second logarithm has argument nonzero at the center since $s$ reduces to zero and $B'_*-B_*$ is a unit. The two shape scalings are simultaneously one only for $e=q=1$.
* At the other five positions $t_e$ with $e\ne1$, $p(t_e)$ specializes to one of $438,90,342,297,426$ modulo 1009. All corresponding marked differentials are regular as sections of relative open cohomology near the center. For $e=1$ use the generic point of (3), where the first marked point is unbranched as well.
* In the unchanged scale, other choices of the marked root and of the positive integer give second argument $(s-s'\zeta^\ell)R$ on the slice. This is nonzero generically except for precisely the specified term.

For the first bullet even if $A'\ne A$, the second argument is a unit at the center when $B'\ne B$. If $B'=B$ then $e^3q=1$ implies $q=1$ and $e^3=1$, so $e\ne1$ in this case. The second argument at the center is then nonzero by the second bullet in characteristic zero.

To take the residue, work with the projected connection expression **before** reducing to a scalar. A relation in $\mathcal I$ makes it a sum of connection images. Trace any alleged inputs to a field containing the marked roots and scales. At the generic point of (3) all roots still needed are unramified after the selected root is used as coordinate. Trivialize the normal connections formally as in the [two-residue argument](cyclic-prym-wave-motion.md#taking-the-two-residues-on-the-base). The coefficient of the product of the two inverse normal coordinates gives a connection image on the slice. But the preceding computation gives the nonzero projected marked derivative there. This proves
$$
             \{S_{1009j}\bmod\mathcal I\mid j\ge1\}
                    \quad\text{is linearly independent over }\mathbb C .
$$
The same test gives zero for $M$ at every one of these slices. Indeed $M\Omega[\phi]$ is regular at the generic point. Thus no finite nontrivial combination of these particular outputs can give $M$ modulo the adjoints.

## Propagation and weights

Treat $s$ as an independent constant for the spatial derivatives and then differentiate in it. At a fixed point field the derivative of (1) is
$$
                d\left(\frac{R}{g-sR}\,d\log L\right).
$$
An exact two-form gives zero in the connection quotient. Indeed it is wedged there with the closed vector-valued one-form obtained by taking the connection of the marked differential and projecting to the trace kernel. The latter is closed by flatness. Thus $\partial_s S_s$ belongs to the adjoint sum over the enlarged field. This does not identify the different specializations of $S_s$ in the fixed field quotient. The transverse residues distinguish them. The parameter here changes the poles in a fixed ambient variety. The parameter derivatives used in the [off-paired argument by `fqlx`](https://github.com/hodge-computer/sextics/blob/01e2d01b0cf5a2fba39c1446c5fc478a3decb18f/data/off-paired/solution.md) act on the universal equation itself.

More generally, a finite sum using only wedges of logarithmic derivatives of algebraic functions on the point fields cannot give a nonzero class satisfying the [compact cancellation condition](cyclic-prym-wave-descent.md#a-version-allowing-cancellations). On a common smooth open those two-form classes are in the images of copies of $\mathbb Q(-2)$ by pullback from pairs of multiplicative groups. After Gysin their images have weight six and have zero intersection with weight four by strictness. Finite traces and character projection preserve this argument. A construction needs a source for the bottom weight as well as the nontrivial descended character.

## Replay

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_wave_system.py"
python3 -B "$d/cyclic_prym_wave_descent.py"
python3 -B "$d/cyclic_prym_wave_trace.py"
~~~

Use Python 3.10 or later with SymPy and python-flint. The [new script](cyclic_prym_wave_trace.py) checks the root sum, the scaling weights, the point, the two collision derivatives, the other five positions and the slice determinant. The residue, comparison and specialization arguments are for review.

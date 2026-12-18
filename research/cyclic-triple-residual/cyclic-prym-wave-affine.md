# Two motions of a section and one expansion at infinity

**Construction for review at the protected coefficient.** We have two surfaces of presentations of the wave cubic. One uses the affine sixth power $(\alpha u+\beta)^6$ and 30 moving positions. The other uses two cubes and 24 moving positions. In both, the two absolute moments come from the first two coefficients of **one differential** at infinity. We compute the generator separately by residues. The two-cube surface contains the [moving contacts](cyclic-prym-wave-contact.md) and gives an algebraic deformation transverse to them. The [reciprocal calculation](cyclic-prym-wave-reciprocal.md) gives the equations and compact test without taking the two cubes apart.

The motivation is to vary a presentation while holding the polynomial fixed, as in the [off-paired proof](https://github.com/hodge-computer/sextics/blob/01e2d01b0cf5a2fba39c1446c5fc478a3decb18f/data/off-paired/solution.md) by `fqlx`. The field and compact tests cover the [full equation (8)](cyclic-prym-wave.md#the-moving-term). **A supporting relation is still needed.** One [elliptic example](cyclic-prym-wave-elliptic-weight.md) prescribes the constant moment on a complete generic curve but fails closedness. [Affine replay](cyclic_prym_wave_affine.py) and [reciprocal replay](cyclic_prym_wave_reciprocal.py). Prepared with OpenAI Codex assistance.

## The two choices

Work over the [moving level base](cyclic-prym-wave-level.md#a-section-moving-with-the-level) $K_0=\mathbb C(x,z,a)$, keeping its $m,b,c,n,\theta^6,Z^3=z$. Thus
$$
       q(R,u)=-zR^3+mR^2+buR+u^6+cu^2+n,\quad p=\operatorname{disc}_R q,
       \qquad W^6=\theta^6p.
$$
Write $Y=W/\theta$ and use the [unshifted elliptic differential](cyclic-prym-wave-moment.md#the-field-and-the-moment) $\eta_e$ there. The scale choices are common throughout the trace. Seek a quadratic $g$ with
$$
 \begin{aligned}
        S=q(g,u)&=A^2+B^6,\qquad B=\alpha u+\beta,\qquad \deg A\le3,
                         &&\text{or}\\
                 &=D^3+G^3,\qquad \deg D,\deg G\le2 .
 \end{aligned}                                                          \tag{1}
$$
Use the following data. Here $d$ is the absolute differential.
$$
\begin{array}{c|cc}
 & A^2+B^6 & D^3+G^3\\ \hline
 H & (A^2-3B^6)/B^2 & -DG\\
 K & 2A(A^2+9B^6)/B^3 & D^3-G^3\\
 \delta &-4&-1/27\\
 \chi & B\,dA-3A\,dB &3(G\,dD-D\,dG)
\end{array}
$$
Then $4H^3-K^2=27\delta S^2$ and $3S\,dH-2H\,dS=K\chi$. Fix $Y_0^6=\delta$. Set
$$
\begin{gathered}
 L=-3zg^2+2mg+bu,\quad M=m-3zg,\quad N=-z,\quad
 I=L^2-3MS,\quad J=2L^3-9LMS+27NS^2,\\
 F=\delta I^3-pH^3,\qquad \kappa=JH/(IK),\qquad
                 27 S^2 F=J^2H^3-I^3K^2 .
\end{gathered}
$$
Take the 30 roots of $B^6F$ in the first case, the 24 of $F$ in the second, and put $W=\kappa\theta Y_0$. Indeed $\kappa^2=I/H,\ \kappa^3=J/K$ there. Write $T$ for summation over these positions. Work first on the open with distinct finite roots avoiding $SIJHKp$ and any zeros of $B$ in the affine case. Require $p,S$ separable of degrees twelve and six and $S$ prime to $L p$ and to $B$ when applicable. Use the generic leading degrees and nonzero resultants in the calculations below. The reciprocal note treats the specialization when $D,G$ have a common root. All two-parameter assertions are on components with the given open conditions.

## The generator on the two surfaces

Take $X$ varying the section with $q$ held fixed. For $\alpha\ne0$ put $d_0=-\beta/\alpha$. In the second formula the determinant uses the three rows of coefficients in descending powers $u^2,u,1$. Then
$$
 \boxed{\quad
 \theta Y_0\,T(du/W)(X)=
 \begin{cases}
     6(Xg)(d_0)/(\alpha A(d_0)) & \text{affine},\\
     2\det(Xg,D,G)/\operatorname{Res}(D,G) & \text{two cubes}.
 \end{cases}\quad}                                                      \tag{2}
$$
The derivative of $g$ is taken **before** evaluating at $d_0$. At $\alpha=0$ the first expression limits to $-6(Xg)_2/(\beta A_3)$ using subscripts for coefficients.

As in the [constant-level transfer](cyclic-prym-wave-level.md#transferring-the-generator), take residues in $u$ of
$$
                 \frac{IK}{JH}\,X\log \frac{F S^2}{I^3 K^2}\,du .
$$
The residues at $F=0$ sum to the negative of the left side of (2). At zeros of $JH$ away from $B=0$, use $27FS^2/(I^3K^2)=J^2H^3/(I^3K^2)-1$ to see cancellation. The numerator handles zeros of $IK$. At infinity the prefactor is $O(u^{-2})$ on the general open. At zeros of $S$ use $XS=L Xg$, $I/J=1/(2L)$.

* In the affine case each root of $A\mp iB^3$ contributes $-2Xg/(B(A\mp iB^3)')$. On each triple the sum is $2(Xg)(d_0)/(\alpha A(d_0))$ by partial fractions. At $B=0$ the logarithmic derivative equals $X\log(p S^2/I^3)$. Indeed the other term in the argument of the logarithm vanishes to order six before differentiation. Here $XI=(LM+9zS)Xg$, so this value is $J Xg/(IS)$. The prefactor has leading part $2IA/(JB)$, giving another $2(Xg)(d_0)/(\alpha A(d_0))$.
* In the second case group by the three factors $D+\omega G$ with $\omega^3=1$. The residue is $-2 Xg/(3G(D+\omega G)')$. Summing the three pairs gives $2\sum_{G=0} Xg/(G'D)$ by partial fractions. Evaluating at the two roots of $G$ gives the stated determinant. One can also check by linearity in $Xg$, first on $D,G$ where both sides vanish, then on any quadratic completing the basis.

## Absolute moments by two coefficients

For $v=1/u$ use
$$
                   P=Z v^2\left(g(1/v)-m/(3z)\right).
$$
In the affine case write $U=vB(1/v)$ and $V=v^3 A(1/v)$. In the two-cube case use $\mathbf r=(P,v^2D(1/v),v^2G(1/v))$. Define a differential in the coefficients at fixed $v$ by
$$
 \mathcal J(v)=
 \begin{cases}
  (U_v\,dP-P_v\,dU)/V &\text{affine},\\
  \det(\mathbf r,\partial_v\mathbf r,d\mathbf r)&\text{two cubes}.
 \end{cases}
$$
The formula, allowing all the coefficients to move, is
$$
            \boxed{\qquad T\eta_e=0,\qquad
        T(u^j\eta_e)=-6Y_0[v^{j-1}]\mathcal J(v),\quad j=1,2 .\qquad}    \tag{3}
$$
For example in the affine case write $g=hu^2+l u+r,\ A=su^3+a_2u^2+\cdots$. Write $\nabla f=df+(f/3)d\log z$. The two coefficients divided by $Z$ are
$$
             v_1=\frac{\beta\nabla h-l\,d\alpha}{s},\qquad
             v_2=\frac{\beta\nabla l-l\,d\beta-2(r-m/(3z))\,d\alpha-a_2v_1}{s}.
$$
The shift in $r$ matters even for motions keeping $q$ fixed.

### The variation

First normalize $R$ by $\bar R=Z(R-m/(3z))$. The polynomial becomes
$$
   -\bar R^3+\left(\frac bZ u+\frac{m^2}{3Z^4}\right)\bar R
      +u^6+cu^2+n+\frac{mb}{3z}u+\frac{2m^3}{27z^2}.
$$
The discriminant divides by $z^2$, the sixth root $Y$ by $Z$, and the invariants of the elliptic map give the same point. The shifted $I,J$ divide by $Z^2,z$, respectively, so $F$ divides by $z^2$ and $\kappa$ by $Z$. In the rest of this proof suppress bars and use these **normalized** data. Thus $g=u^2 P(1/u), M=-3g,\ N=-1$.

Let prime denote $\partial_u$, put $a_1=\chi(\partial_u)$ and take $X$ any coefficient derivative. Set
$$
 \begin{aligned}
  V_0&=-a_1 X+\chi(X)\partial_u,\quad e_0=-V_0\log S,\quad
               D_0 f=V_0f+e_0 f\quad (f=S,L,M,N),\\
  \mathcal G&=D_0L+(R-g)D_0M+(R-g)^2D_0N .
 \end{aligned}
$$
The two values of $e_0$ are $6(A'XB-B'XA)$ and $9(D'XG-G'XD)$. In both cases $d\chi(X,\partial_u)=2 e_0/3$. Hence the [elliptic primitive calculation](cyclic-prym-wave-square.md#elliptic-calculation) (3) applies. In detail, take $\Lambda=\Psi+Y_0 L\chi/(3YS)$ for the two points there. In the first term of $d\Lambda$, replacing $V_0$ by the chain-rule velocities $D_0$ on $I,p$ adds $2e_0 I,4e_0 p$, canceled by the logarithmic change of $S^{2/3}$. In the correction term use the identity for $d\chi$. The result is $3Y d\Lambda(X,\partial_u)/Y_0=-\dot p/(2p)$ with $\dot p$ the discriminant variation by $\mathcal G$.

For the relative part write $\Lambda_{\rm rel}=Y_0 U_0\,du/(Y F)$. Substitution gives
$$
   162 S^2 U_0=IHK(2IJ'-3I'J)+S a_1(54LF-27I^2J\delta).
$$
The division by $S^2$ is regular by [equation (4) there](cyclic-prym-wave-square.md#relative-poles), using $2H S'=-K a_1$ at these roots. In the affine case multiply $U_0,F$ by $B^6$ to clear all denominators. In both cases $\deg(2IJ'-3I'J)\le18$ by cancellation in degree nineteen, and $\deg a_1\le2$. The bounds on the resulting numerator after division are $30,24$ respectively. Thus the same partial fraction argument gives the sum of the simple-pole forms divided by six, up to a multiple of the regular line. The residue at each chosen point is $1/6$ by the coincidence of the two elliptic points, with the other residues prescribed by the character.

### The higher coefficient

The weight of $\mathcal G$ can now be **seven**, for weights two and one of $R,u$. The [coefficient extraction](cyclic-prym-wave-moment.md#two-coefficient-extractions) still works in the normalized coordinates. In that interpolation the unshifted invariants $I_e,J_e$ have degrees one and six. For the variation $\mathcal G$ the cubic coefficient is unchanged and the quadratic coefficient of the original polynomial is zero. Hence $\dot I_e=3[R]\mathcal G$ and $\deg\dot J_e\le7$. The polynomial $u^j(2I_e\dot J_e-3J_e\dot I_e)$ has degree at most thirteen. Reduction modulo $p$ cannot change degree eleven since $p$ lacks both degrees eleven and ten. This gives $[R u^{5-j}]\mathcal G/9$ also for $j=0$. The first variation is proper here. Indeed a discriminant velocity of degree thirteen could give a residue at infinity, but in this calculation its coefficient of degree thirteen vanishes. To see the latter assertion, $[u^7]\mathcal G(0,u)$ vanishes as follows.

Write $h_0=P(0)$ and $c_4=[u^4]\chi(X)$. Then $[u^3]e_0=-6c_4$ and the coefficients in degrees $7,5,3$ of $D_0L,D_0M,D_0N$ are $6h_0^2 c_4,12h_0 c_4,6c_4$. After shifting, the weight-seven part is simply $6 c_4 R^2 u^3$. In particular $\dot J_e$ has degree at most six and $\dot p$ at most twelve. The power-zero test vanishes. In the raw coordinates the coefficient for $j=2$ would have to include the quadratic slot as $[R u^3]\mathcal G+2m[R^2 u^3]\mathcal G/(3z)$.

By the [moving-term evaluation](cyclic-prym-wave-moment.md#using-the-test-on-an-elliptic-construction) the functional on each simple-pole term is minus its absolute evaluation. It kills derivatives of multiples of the regular line by regularity of the absolute forms $u^j\eta_e$. Thus the desired trace is $-2Y_0[R u^{5-j}]\mathcal G/3$. It remains to extract the coefficients from
$$
                [R]\mathcal G=3a_1 Xg-3g'\chi(X)-g e_0.
$$
In the two-cube case substituting $v=1/u$ gives exactly $9u^4\mathcal J(v)(X)$ by expanding the determinant. In the affine case division by $9u^4$ gives
$$
     \tfrac13\big((3VU_v-UV_v)XP+
               P_v(UXV-3VXU)+2P(V_v XU-U_v XV)\big).
$$
Use $V^2=1-P^3-U^6+O(v^3)$, including its derivatives to first order in $v$. This yields $\mathcal J(v)(X)+O(v^2)$ and proves (3).

## Using the two directions

The correspondence can be restricted to a curve on either surface on which (2) is nonzero. Include the orbit under sixth-root scaling of the chosen sheets. Equivalently take the full sixth-root cover in the scale, as in the reciprocal note. The [propagation proof](cyclic-prym-wave-level.md#transferring-the-generator) then gives a left inverse on the rank-nine system. For example one can hold $\alpha$ fixed in the affine case on a curve with nonzero $\beta$ variation. On it the field test (4) of the level note replaces $dh/(s\tau)$ by (2) divided by $\theta Y_0$. More precisely use the vertical expression as the relative one-form and wedge with the same base three-form. Normalized trace gives the reverse implication over any extra scale field.

For compact weights the moment theorem applies directly to (3). In the affine case one can take $\tau_0=\theta Y_0$ as part of the point data. Under $z,u\mapsto-z,-u$ take $g\mapsto-g(-u), A\mapsto A(-u), B\mapsto-B(-u)$, fixing $\tau_0$. Then $v_2$ is invariant. As in [the compact test](cyclic-prym-wave-level.md#the-compact-test), take the difference under the base sign of the trace of $z\tau_0 v_2\wedge\sigma$ for a holomorphic two-form $\sigma$ on a proper model. Nonvanishing suffices. The [next note](cyclic-prym-wave-reciprocal.md) gives the analogous formula with the involution parameter free.

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_wave_affine.py"
python3 -B "$d/cyclic_prym_wave_reciprocal.py"
~~~

The affine calculation uses three rational points including $\alpha=0$ and $\beta=0$ separately, and four points on the protected family at $(x,z,a)=(2,3,1)$ modulo $43,61,67,103$. It differentiates the section in the five coefficient and two line directions and checks all 30 roots simultaneously. On the two vertical directions the determinant of (2) with each moment is nonzero in every example. The replay uses Python 3.10 or later and python-flint 0.9. The geometric arguments are for review.

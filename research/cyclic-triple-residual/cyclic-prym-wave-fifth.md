# A fixed family of moving positions and a linear equation for closedness

**Construction for review at the protected coefficient.** Use the [tangent coordinates](cyclic-prym-wave-tangent-pair.md) and prescribe the elliptic parameter as a rational function of the tangent. A fifth power gives a fixed curve of genus 50, with a sixth-root cover over it. The positions are fixed algebraically over the two spatial parameters $z,a$ and move in the wave pencil. No coefficients of the curve have to be evolved.

Over $\mathbb Q(z,a)$ the weights in (4) below are regular on the entire generic curve after normalization. They prescribe the **whole traced rational form** on the slope line, in particular the two compact directions. Closedness is a linear first-order equation. Keeping the full trace prescribed leaves a surjective leading matrix in either spatial direction, with one free function. Thus one can impose closedness as well on a small bidisc, or over a formal completion in one spatial variable. This improves on the [local logarithmic construction](cyclic-prym-wave-tangent-weight.md) by removing its extra poles on the generic curve.

**Open steps.** The local existence argument does not provide rational dependence on both spatial parameters for the closed weight. Even with such dependence one would need compact extension, cancellation, or a proof matching the full class. A holomorphic weight on a smooth projective model with the stated nonzero trace would suffice for the [protected certificate](../../data/cyclic-triple-residual/instance.rec), including the full [equation (8)](cyclic-prym-wave.md#the-moving-term). [Replay](cyclic_prym_wave_fifth.py). Prepared with OpenAI Codex assistance.

## Two rulings

Use $k,z,a,A,B,C,Z,\theta$ as in the [tangent construction](cyclic-prym-wave-tangent-pair.md#tangent-coordinates), with $k=5/7$. Work in characteristic zero, generically in $z,a$. Put
$$
 \begin{aligned}
 d&=k^2-AB,&Q&=\theta^6/(27z^2),\\
 R&=2k+B(\lambda+\rho),&X&=-2A-k(\lambda+\rho),&
 Y&=-2d\lambda\rho/(3z),\\
 m_*&=-d(\lambda+\rho),&t_*&=d(\lambda-\rho),&
 T&=(\lambda-\rho)R,\\
 J_*&=(3m_*t_*^2-m_*^3)R^3+27z^2(X^6+Y^6+R^6+CX^2Y^2R^2).
 \end{aligned}
$$
Indeed $\lambda,\rho$ are the two solutions of $3zu=2m\lambda+b\lambda^2$. Solving by sum and product gives
$$
           (x,u,m,t)=(X,Y,m_*,t_*)/R,\qquad J=J_*/R^6 .
$$
Write $p=k+B\lambda$ and $s=(2k\lambda+B\lambda^2)/(3z)$.

Fix a constant $\tau$, initially 1. Take
$$
 q=1+\tau\lambda^5,\qquad H=2(1-\tau\lambda^5)/q .
$$
The curve $\mathcal C$ in the two projective lines and the cover used for positions on it are
$$
 \begin{aligned}
 F&=qJ_*-2(1-\tau\lambda^5)t_*^3 R^3=0,\\
 M&=q b_0,\qquad M^6=16\tau Q\lambda^5 q^4,\qquad W_{\rm plane}=t b_0.
 \end{aligned}                                                       \tag{1}
$$
This is $J/t^3=H$ where defined. The elliptic parameter **varies along the curve**. The absolute differential is particularly simple,
$$
        \frac{dH}{4-H^2}=-\frac{5\,d\lambda}{4\lambda},
             \qquad \eta_e=-\frac{5Z b_0}{6\theta}\frac{d\lambda}{\lambda}.
                                                                         \tag{2}
$$
All generic conclusions here apply to $\tau=1$ and also on a nonempty open of constants $\tau$.

### The complete curve

The curve $\mathcal C$ is smooth of type $(11,6)$, geometrically integral and of genus 50. The fibers at $\lambda=0,\infty$ consist of six distinct points each. At each root of $q$ there are two points, given by $T=0$, both of ramification index three. Write $D_*$ for the reduced divisor of those ten points, so the divisor of the section $q$ on the curve is $3D_*$.

Here are details of the verification. At a root of $q$ the equation restricts to a nonzero scalar times $T^3$. The two roots in $\rho$ are distinct and $F_\lambda$ is nonzero at both. Thus the discriminant in $\rho$ as a binary sextic contains $q^4$. At $z=8,a=1,\tau=1$ modulo $1009$ the discriminant has degree 110 with leading coefficient 130 and constant term 648. After division by $q^4$ it is squarefree and prime to $q$. The replay also checks the two roots and the derivatives just used. This proves the corresponding generic nonvanishings by specialization of the coefficients, discriminants and resultants. The degree bound 110 is $10\cdot 11$, so the infinity fiber is separable. A simple zero of the binary discriminant gives one ordinary double root with nonzero transverse derivative, by factoring off the simple roots and using the quadratic discriminant. This gives smoothness everywhere. A smooth divisor with both degrees positive is geometrically connected by intersection of components, and adjunction gives the genus. The cover in (1) is geometrically integral by the order five over zero. Also $x$ is nonconstant. For example it has poles where $R=0$ over the six slopes $1+s^6=0$, since $X=2d/B$ there. Thus the generic positions are defined over a finite extension of the original $x,z,a$ field.

## A space of regular weights

Let $L_{i,j}$ consist of polynomials of separate degrees at most $i,j$ in $\lambda,\rho$. Use the spaces
$$
 \begin{aligned}
 \mathcal B&=qL_{9,4}+T^2 L_{4,0},&
 \mathcal R&=qL_{9,6}+T^2 L_{4,2},&
 \mathcal W&=qL_{4,4}+T L_{4,2}.
 \end{aligned}                                                        \tag{3}
$$
These sums are direct by reduction modulo $q$. Take a vector $v$ on $\lambda,\rho,z,a$ and polynomials satisfying
$$
 \begin{aligned}
 v_\lambda&=\lambda q W,\qquad W=q w_0+T w_2\in\mathcal W,\qquad
 v_\rho\in\mathcal R,\qquad v_z,v_a\in\mathcal B,\\
 vF&=K F,\qquad K\in L_{14,5},\\
 \sigma&=\iota_v\left(\frac{d\lambda\wedge dz\wedge da}{M F_\rho}\right).
 \end{aligned}                                                        \tag{4}
$$
The letters $v_z,v_a$ denote components. We differentiate $F$ also in $z,a$. Use $v$ on the curve by tangency and lift by separability. The two-form in (4) is regular on the family of normalized complete covers over a suitable open of the parameter surface, for regular coefficient functions on that open.

To check this, first use $d\lambda/F_\rho$ with the base differentials included in the volume. This is the residue generator on the smooth affine curve. It can equally be written with $-d\rho/F_\lambda$ in the volume. At $\rho=\infty$ the generator contributes the fourth power of $1/\rho$ in the new chart. The $\rho$ component gains another two powers on changing the vector coordinate, so the degree bounds suffice. The analogous factor at $\lambda=\infty$ is the ninth power of $1/\lambda$.

* At $D_*$ the order of $M$ is two. The $\rho,z,a$ components vanish to order at least two, and $v_\lambda$ to order at least four. Here $T$ has simple zeros on the curve since $q$ has order three and the two roots are distinct.
* Over $\lambda=0$ division by $M$ costs $5/6$ in orders relative to $\lambda$. The factor $d\lambda$ compensates on the cover, and the term without it has a factor $\lambda$.
* At $\lambda=\infty$, with $L=1/\lambda$, division by $M$ gives order $25/6$. The terms with $dL$ have order at least $9+25/6-14=-5/6$ before accounting for $dL$. The term without it has order at least $9+25/6+2-15=1/6$. Again these are regular on the cover.

The checks at the two infinities combine in the product chart. The local generators are those of smooth families after shrinking the parameter open. In particular the argument includes absolute two-forms, including the component with two base differentials.

## The slope trace

Use the normalization of [equation (7)](cyclic-prym-wave-tangent-pair.md#reading-all-slope-residues-as-a-form-on-a-line), averaging the six sheets of $M$ and taking the full remaining trace. Before parity averaging the coefficient of $ds\wedge dz\wedge da$ is
$$
  f(s,z,a)=-\frac{5 B^4}{20736\,d^5(1+s^6)}
       \operatorname{Tr}_{\lambda/s}
               \left(\frac{w_0(\lambda,-\lambda-2k/B)}{p}\right).     \tag{5}
$$
Indeed (2) and (4) give $\eta_e\wedge\sigma=-5Z W\,d\lambda\wedge dz\wedge da/(6\theta F_\rho)$. At fixed $\lambda$ sum $xW/F_\rho$ over the six roots using the residues of $xW\,d\rho/F$. At infinity the form is regular by the degree four bound on $W$. The remaining pole is at $R=0$ where
$$
            \rho=-\lambda-2k/B,\qquad X=2d/B,\qquad Y=sX,
            \qquad F=q\,27z^2 X^6(1+s^6).
$$
There $W=q w_0$. Thus the sum over the roots is
$$
                 -\frac{B^4 w_0(\lambda,-\lambda-2k/B)}
                           {864 z^2 d^5(1+s^6)} .
$$
This calculation uses generic $\lambda$ and hence holds in the function field. The reference factor $-Z^2\theta/6$ and $s_\lambda=2p/(3z)$ now give (5).

Write $y=\lambda+k/B$, so $p=By$ and $3zs=By^2-k^2/B$. Let $\mathcal E$ return the coefficients of $y,y^3,y^5,y^7$ in $w_0(y-k/B,-y-k/B)$. Only these four entries affect (5). To prescribe $f=(C_3s^3+C_1s)/(9(1+s^6))$, require that these entries agree with those of
$$
                        -\frac{1152 d^5}{5 B^4}\,p(C_3s^3+C_1s).       \tag{6}
$$
This works also after parity averaging, since the translated coefficient is $-f(-s,-z,a)$ with the same reference scales. At a holomorphic weight on a projective model the [slope test](cyclic-prym-wave-slopes.md) would therefore give the certificate for any nonzero pair of constants.

## Why the linear equations are soluble

The tangency map $(K,v_z,v_a,v_\rho,W)\mapsto vF-KF$ has rank **261** on $90+55+55+85+40=325$ entries. Adding $\mathcal E$ gives rank 265. Adding both $\mathcal E$ and $v_z$ gives rank 320. The same holds for $v_a$.

For the upper bound restrict to the curve. The polynomial $vF$ has bidegree at most $(25,11)$. Its coefficient of $\rho^{11}$ comes only from $v_\rho F_\rho$. Subtract six times the coefficient of $\rho^6$ of $v_\rho$, multiplied by $\rho^5 F$, leaving bidegree at most $(25,10)$. On the curve the result vanishes to order at least four at $D_*$. Indeed $F_\rho,F_z,F_a$ vanish to order at least two there by the formula for $F$, and $v_\lambda$ already has order four. The line bundle $\mathcal O_{\mathcal C}(25,10)(-4D_*)$ has degree $25\cdot6+10\cdot11-40=220$, hence 171 sections by Riemann–Roch. The polynomial multiples of $F$ within the original bounds have dimension 90, which proves the bound $171+90$.

The [replay](cyclic_prym_wave_fifth.py) gives the matching lower bounds at the specialization used for the discriminant. Matrices of the polynomial identities and evaluations are rational in the parameters with denominators nonzero there. Thus their minors prove the stated generic ranks in characteristic zero. In particular **all four** entries in (6) and **arbitrary** coefficients of $v_z$ in $\mathcal B$ can be prescribed simultaneously. Four of the five remaining dimensions give zero on the curve, namely
$$
            v_\rho=G F,\qquad K=G F_\rho,\qquad G\in L_{3,0},
$$
with other components zero. Such $v_\rho$ belong to $\mathcal R$ by (1), or by reduction modulo $q$ and divisibility by $T^2$ there. To see that these exhaust the kernel of representation on the curve, $v_z,v_a,W$ have $\rho$ degree below six and $v_\rho$ can vanish there only by divisibility by $F$.

## Closedness

Put
$$
 \begin{aligned}
 D(v)&=\partial_\lambda v_\lambda+\partial_\rho v_\rho+
                            \partial_z v_z+\partial_a v_a,\\
 E(v)&=D(v)-K-\frac16\left(
           (5/\lambda+4q'/q)v_\lambda+
                            v_z Q_z/Q+v_a Q_a/Q\right).
 \end{aligned}                                                        \tag{7}
$$
Then
$$
          d\sigma=E(v)\frac{d\lambda\wedge dz\wedge da}{M F_\rho},
                           \qquad E(v)\in\mathcal B .
$$
The identity follows by differentiating the contracted volume on $F=0$. Equivalently the divergence on the residue volume subtracts $vF/F=K$ from the ambient divergence, and the factor $1/M$ subtracts $v\log M$.

Here $E(v)$ is polynomial of bidegree at most $(14,5)$. The top term in $\rho$ cancels by the same coefficient comparison used for tangency, so the bound is $(14,4)$. Regularity of $d\sigma$ at $D_*$ forces $E(v)$ to vanish to order at least two. At each root of $q$, the local coordinate is $\rho-\rho_*$ and $\lambda-\lambda_*$ has order three. Thus $E(v)$ modulo $q$ must be divisible by $T^2$ as a polynomial in $\rho$, and the quotient is constant in $\rho$. Lifting that constant with degree at most four in $\lambda$ gives exactly (3). Consequently closedness is equivalent to the 55 coefficients being zero.

Choose a rational linear solution of the tangency and evaluation equations, using as inputs the 55 coefficients $u$ of $v_z$, the four prescribed entries $m$ of $\mathcal E$, and one free scalar $c$ after removing the four zero directions. Denote these 60 inputs collectively by $b$. Use the ordered basis from (3) for all occurrences of $\mathcal B$. If $A b$ is the coordinate vector of $v_a$, equation (7) takes the form
$$
                   \boxed{\quad\partial_z u+\partial_a(A b)+C b=0.\quad}       \tag{8}
$$
Here $A,C$ are rational matrices over the spatial field. In computing $C$ retain the derivatives of the polynomial basis in (3). For example one can evaluate (7) keeping the coordinates of $v_z,v_a$ constant under differentiation while varying $T$. The resulting polynomial lies in $\mathcal B$ since the discarded coordinate derivatives lie there. Equation (8) gives a linear, noncharacteristic evolution in $z$ with $m,c$ prescribed.

Over $\mathbb Q(a)$ at a general rational initial $z_0$ with rational data and $\tau=1$, the recursion gives series in $z-z_0$ with coefficients rational in $a$. One may take $z_0=8$ by choosing a minor nonzero at the indicated specialization. At an ordinary complex point, analytic inputs and initial data give convergent solutions on a sufficiently small bidisc by Cauchy–Kowalevski. The trace identity persists at every order. For parity one can use the translated neighborhood too, transporting the solution by $\beta$. Neither argument supplies a rational solution to (8).

### One differential test for a construction

Instead use any rational basis for the 60 effective tangent directions, with coefficient column $b'$. Write $P b',N b',L b'$ for the coordinates of $v_z,v_a,\mathcal E$ respectively, and $C' b'$ for the zero-order part as in (8). Thus
$$
       \mathcal D b'=\partial_z(P b')+\partial_a(N b')+C'b' .
$$
A sufficient condition for **rational** solutions with arbitrary rational $m$ is a matrix of linear differential operators $\Psi$ over the spatial field with $\mathcal D\Psi=0,\ L\Psi=1_4$. One may also use several curves with independent equations $\mathcal D_i$ and summed evaluations.

A finite test is to prolong the equations on formal input columns $w_i,h$ of lengths 55 and four,
$$
          -P_i^t\partial_z w_i-N_i^t\partial_a w_i+(C'_i)^t w_i
                                                         + L_i^t h=0.          \tag{9}
$$
If the rows and their derivatives span all four order-zero coordinates of $h$ over the spatial field, take formal adjoints of those four operator identities. They give $\mathcal D_i\Psi_i=0$ and $\sum L_i\Psi_i=1_4$. There is no requirement that $w_i$ vanish. In particular flat functionals on the fiber cohomology can give homogeneous constraints on the differential images. The test treats the rational **slope** problem. Even a successful differential lift would still require analysis of the remaining symbols or of extension over the compactified parameter surface.

## Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_wave_fifth.py"
~~~

Use Python 3.10 or later with python-flint 0.9. The replay checks the discriminant and ramification data, the ranks, the slope evaluation and the polynomial defect space on all 64 tangent directions at the witness. It also checks that the symbol of (8) with prescribed trace has full row rank for every nonzero cotangent direction at a general spatial point, as follows. Write $v_a$ in coordinates as $A_0 u+b_0' c$ when $m=0$. The 55 columns $(A_0)^j b_0'$, $0\le j<55$, span by the replay. A failure of row rank would give a left eigenvector of $A_0$ killing $b_0'$, a contradiction. The spanning check is independent of the choices of lift of $u$ and scale of $c$, since changing $A_0$ by a matrix with image in the line of $b_0'$ preserves each successive span. This check alone does not resolve (9). The geometric arguments require mathematical review.

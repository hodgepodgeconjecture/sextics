# Nine derivatives and one elliptic line

**Equivalent test for review, over the fixed member.** In the [pair equation](cyclic-prym-pairs.md), rescale to $y=1$. The three shape parameters then range over a finite cover of the three coefficients of
$$
        -r^3+\alpha r^2+\beta v r+v^6+\gamma v^2+1.
$$
A scalar wave equation holds identically for the inverse sixth root of its discriminant. Nine derivatives up to order two give the entire part of the relative calculation needed for the source. We give a test (8) by operators of orders two and three in $\alpha,\beta,\gamma$, with an explicit correction for moving points. The two [harmonic moments](#two-harmonic-moments) obstruct using the wave operator alone, even with arbitrary algebraic inputs. A separate [two-point calculation](cyclic-prym-wave-poles.md) gives first integrals for a class of moving corrections. I have no solution of (8). Prepared with OpenAI Codex assistance.

## Normalization

Use $x,v$ here for the old $x/y,1/y$. Keep $z,a$ from the pair equation and set
$$
  k=5/7,\quad n=1+x^6,\quad w=z^2-4,\quad D=w-4ak^2,
       \quad h=a^4(1+4a)^5,\qquad B(a)=\frac{400a^2+1739a+196}{a(1+4a)}.
$$
For the moment call the new $v$ coordinate $v_0$. Homogenizing the previous cubic in the four spatial variables of weights $(1,1,1,2)$, then setting $y=1$, gives
$$
 \frac{Q}{D}=-zR^3+c_1R^2+c_2v_0R+v_0^6+c_3v_0^2+n,
 \qquad
 (c_1,c_2,c_3)=\left(kx+\frac{ak^2 w}D,\
 k+\frac{2ak^2(w+2k)x}{D},\
 \frac{k^2(1+a(w+4k))x^2}{D}\right).
$$
In detail $Q$ has weight six with $R$ of weight two. Its discriminant in $R$ has weight twelve, so the sixth root contributes exactly the factor needed to cancel $v_0^{-2}$ from the old $dx\wedge dy/y$. Put $v_0=n^{1/6}v$, $R=n^{1/3}z^{-1/3}r$, with consistent choices of roots. Divide the cubic by $n$, giving
$$
 \begin{aligned}
 \alpha&=\frac{c_1}{n^{1/3}z^{2/3}},&
 \beta&=\frac{c_2}{n^{1/2}z^{1/3}},&
 \gamma&=\frac{c_3}{n^{2/3}},\\
 p(v)&=\operatorname{disc}_r(-r^3+\alpha r^2+\beta v r+v^6+\gamma v^2+1),&
 Y^6&=p(v),&\phi&=dv/Y .
 \end{aligned}                                                        \tag{1}
$$
The polynomial $P$ in the previous equation in the $y=1$ chart is $D^3z^2n^2p$. The three new parameters are independent. At $(x,z,a)=(1,3,1)$ the determinant of their derivatives after dividing each row by the scale factor on its $c_i$ is $20250/1195061$. For fixed $x,z$ the points describe a line in the parameter space as $a$ varies, since $1/D$ is affine in $a/D$ on this open. Its direction satisfies $4\alpha_a\gamma_a=\beta_a^2$.

Use $K=\overline{\mathbb C(\alpha,\beta,\gamma)}$ and the commuting derivatives $\partial_i$ in these three coordinates. Algebraic extensions are enough throughout. Put
$$
  \Omega=d\alpha\wedge d\beta\wedge d\gamma,\qquad
  M\Omega=\frac{B(a)\,dx\wedge dz\wedge da}{n^{1/6} z^{1/3} D^{1/2}h^{1/6}} .
                                                                        \tag{2}
$$
The protected test is exactness of $M\Omega\wedge\phi$ on $K(v,Y)$, up to a harmless constant. Indeed (2) includes the derivative of $v_0$ in $v$. Every expression uses only a finite extension of the field of the previous equation, so normalized trace gives the reverse implication.

## The ten relative classes

Let $C$ denote the smooth projective curve of (1). The degree-twelve polynomial $p$ is squarefree, checked at $(\alpha,\beta,\gamma)=(1,2,3)$ modulo 1009. Take a primitive sixth root $\zeta$ and use the eigenspace of pullback eigenvalue $\zeta^{-1}$ under $Y\mapsto\zeta Y$. It has de Rham dimension ten, of which one is holomorphic. Indeed $dv/Y$ is regular everywhere and never zero at infinity, while $v^j dv/Y^5$ for $0\le j\le8$ give the opposite holomorphic basis. Local orders at branch points force the coefficients in these two bases of rational eigenforms to have no finite poles.

Let
$$
 I=\alpha^2+3\beta v,\qquad J=2\alpha^3+9\alpha\beta v+27(v^6+\gamma v^2+1),
 \qquad H=I(2IJ'-3I'J)
$$
with primes denoting $v$ derivatives. Since $4I^3-J^2=27p$, there is a nonconstant map to the constant elliptic curve
$$
        \sigma:C\to E,\quad (U,W)=(I/Y^2,J/Y^3),\quad W^2=4U^3-27.
$$
Its pullback of $U\,dU/W$ is $H\phi/(81p)$. This differential of the second kind gives a horizontal class, with opposite holomorphic line given by $dU/W$. The trace of $\phi$ to $E$ is zero by holomorphy and character, so the same holds for all Gauss–Manin derivatives. Trace and pullback commute with differentiation modulo exact forms by separability and change of lift.

Write $\partial^s$ for a derivative indexed by a sorted word $s$ in the three letters $\alpha,\beta,\gamma$. The empty word is included. Set
$$
 \mathcal S=\{\varnothing,\alpha,\beta,\gamma,\alpha\alpha,\alpha\beta,
                                      \alpha\gamma,\beta\gamma,\gamma\gamma\}.
$$
Then $\partial^s\phi$, $s\in\mathcal S$, span the nine-dimensional kernel of elliptic trace. The missing second derivative is given by the **wave equation**
$$
             \mathcal W\phi=0,\qquad
             \mathcal W=\partial_\alpha\partial_\gamma-\partial_\beta^2 .         \tag{3}
$$
This is an equality already as rational relative forms, using lifts which fix $v$. It follows from
$7(p_\alpha p_\gamma-p_\beta^2)=6p(p_{\alpha\gamma}-p_{\beta\beta})$.

Here is an exact matrix recipe for both the rank and the operators. For $m=2,3$ express $g(v)\phi/p^m$, $\deg g\le12m$, modulo exact forms. Work with coefficients of $v^0,\ldots,v^{12m}$. Use the columns
$$
 \begin{array}{ll}
     6(v^j)'p-(6m-5)v^jp', &0\le j\le12m-10,\\
     6^{|s|}p^m\partial^s(1/Y)/(1/Y), &s\in\mathcal S,\\
     H p^{m-1}.&
 \end{array}                                                                  \tag{4}
$$
The first columns are $6\,d_v(v^j/(Yp^{m-1}))$ after restoring the common factor. In the middle columns divide out the $6^{|s|}$ scaling when constructing the basis, or multiply the corresponding solution coefficients by $6^{|s|}$. All forms here have zero residues. Near a branch point use the nontrivial character and at infinity use the degree bound. Any exact primitive may be projected to this character and then has the form $u(v)/(Yp^{m-1})$ with $\deg u\le12m-10$, by pole orders. The [replay](cyclic_prym_wave.py) finds determinants $475,341$ respectively at the above specialization modulo 1009. Thus (4) gives both bases over the function field. In particular the nine indicated derivatives are independent even modulo exact rational forms.

## Operators from the curve

For each sorted word $t$ of length three containing at most one $\beta$, compute $C_{ts}$ by (4) at $m=3$,
$$
             [\partial^t\phi]=\sum_{s\in\mathcal S} C_{ts}[\partial^s\phi],
 \qquad      \mathcal L_t=\partial^t-\sum_{s\in\mathcal S} C_{ts}\partial^s .
$$
There are seven such operators. The elliptic coefficient vanishes by trace. Set
$$
       \mathcal I=\mathcal W K+\sum_t\mathcal L_t^* K,\qquad
       (c\partial^s)^*g=(-1)^{|s|}\partial^s(cg).                             \tag{5}
$$
This is a space over the constants. For the trace kernel in $H^1(C)$, taking the quotient by the sum of the images of the three connections gives exactly $K/\mathcal I$ via $c\mapsto c[\phi]$. Indeed every differential operator annihilating $[\phi]$ is in the left ideal generated by (3) and the seven operators. Replace pairs of $\beta$ derivatives, then reduce any remaining word of length at least three by one of the third-order equations, including derivatives of coefficients. The nine remaining classes have no relation. In the connection quotient an operator applied to $[\phi]$ reduces to its adjoint applied to $1$, by integration by parts. Conversely if $c[\phi]=\sum_i\partial_i(P_i[\phi])$, then $c-\sum_i\partial_i P_i$ annihilates $[\phi]$ and taking its adjoint on $1$ gives $c\in\mathcal I$.

Two further useful expressions for third-order relations use $\theta_i=i\partial_i$ for the coordinate $i$, and
$$
 D_3=-\frac{1+2\theta_\alpha+\theta_\beta}{3},\quad
 D_6=-\frac{1+\theta_\beta+2\theta_\gamma}{6},\quad
 D_0=-\frac{1+2\theta_\alpha+3\theta_\beta+4\theta_\gamma}{6}.
$$
Both of the following operators annihilate $[\phi]$.
$$
     \partial_\alpha^3-D_3(D_3-1)D_0,\qquad
     \partial_\gamma^3-D_6 D_0(D_0-1).                                       \tag{6}
$$
To check this, let $l,m_6,m_0$ multiply $-r^3,v^6,1$. Their Euler operators on the relative class equal $D_3,D_6,D_0$ by scaling $r$, scaling $v$ with its differential, and scaling the entire polynomial. For independent coefficients $l_3,l_2,l_1,l_0$ of a cubic, its inverse sixth-root discriminant satisfies $\partial_{l_2}^2=\partial_{l_3}\partial_{l_1}$, $\partial_{l_2}\partial_{l_1}=\partial_{l_3}\partial_{l_0}$ and $\partial_{l_1}^2=\partial_{l_2}\partial_{l_0}$ on that function. These identities are checked directly. Consequently $\partial_\alpha^3=\partial_l^2\partial_{m_0}$ there, and $\partial_\gamma^3=\partial_{m_6}\partial_{m_0}^2$ by the powers of $v$. Set the three multipliers to one after converting to Euler operators.

## The moving term

Take any $t\in K$ with $p(t)\ne0$, and $Y_t^6=p(t)$. Choose $b_i\in K$ with $\sum_i\partial_i b_i=0$, so $\sum_i b_i\iota_{\partial_i}\Omega$ is a closed two-form. Define
$$
 r_t(v)=\frac{Y_t}{6(v-t)}
   \sum_i b_i\left(\frac{\partial_i(p(t))}{p(t)}p(v)
                        -p_i(v)-p'(v)\partial_i t\right).                         \tag{7}
$$
Here $p_i$ differentiates coefficients and $\partial_i(p(t))$ includes motion of $t$. One can also use $t=\infty$, choosing $Y_\infty^6=-27$ and $r_\infty=Y_\infty v\sum_i b_i p_i/6$. These are polynomials of degree at most eleven. Use (4) at $m=2$ on $g=p\,r_t$, discarding the exact and elliptic columns after solving. With coefficients $c_s$ on the unscaled $\partial^s\phi$, put
$$
                 \mathcal R(t,b)=\sum_{s\in\mathcal S}(-1)^{|s|}\partial^s c_s .
$$

The protected test is exactly
$$
        \boxed{\displaystyle
                 M\ \in\ \mathcal I+\sum_{t,b}\mathbb C\,\mathcal R(t,b) .}        \tag{8}
$$
Only finite sums are used. This includes poles at points of arbitrary degree over the three-parameter field.

Indeed on the function field the top-degree quotient is the relative de Rham $H^1$ modulo images of the three base derivatives. This follows by taking the $v$ derivative first in a divergence, using commuting lifts fixing $v$. These relative classes allow arbitrary residues. Project to the character of $\phi$. A finite point contributes the class of $\nu_t=Y_t\phi/(v-t)$, which has residue one at the chosen point, the prescribed character on the orbit and no other poles. For infinity use $-Y_\infty v\phi$. Branch points cannot contribute by character. After subtracting the residue terms one has an ordinary second-kind class. This splitting is additive over $K$. In any sum of three connection images with zero total residues, the coefficient triple of the point in the three inputs must have zero divergence, since relative residues commute with connection. In fact modulo relative exacts one obtains
$$
        \sum_i\partial_i(b_i\nu_t)=r_t\phi/p.
$$
To see the finite formula, add the relative derivative of $b_i(\partial_i t)Y_t/((v-t)Y)$ to the $i$th term. It cancels the double pole and gives (7).

Finally one can project all relative classes, including those with residues, by $1-\sigma^*\sigma_*/\deg\sigma$. This commutes with the connections and fixes $[\phi]$. Thus discarding the elliptic coefficient in a contribution is allowed in both directions. Integration by parts in the remaining nine columns gives (8).

## Two harmonic moments

**The equation $\mathcal W G=M$ has no solution in $K$.** This leaves the third-order and moving terms open. If there were such a solution, multiplying by any function $q(\gamma)$ and integrating by parts would make $q(\gamma)M\Omega$ exact on the base field, since $\mathcal W$ is self-adjoint and kills $q$. Two choices suffice to contradict this.

Take $q=\gamma^m$ for $m=1,4$. Set $A=1+k^2a$ and $z=2\sqrt A\,u$. With a common nonzero scalar and the factor $k^{2m}$ suppressed, $qM\Omega$ is the product
$$
 \frac{x^{2m}dx}{(1+x^6)^{(1+4m)/6}}\wedge
 \frac{du}{u^{1/3}\sqrt{u^2-1}}\wedge
 \frac{B(a)\,da}{(Ah)^{1/6}}\,
 \left(a+\frac{(1+2ka)^2}{4A(u^2-1)}\right)^m .
$$
Take all roots consistently on a common finite extension. Modulo exact forms the $x$ factor for $m=4$ is $6/55$ times the one for $m=1$, by differentiating $x^3(1+x^6)^{-5/6-j}$ for $j=0,1$. Replace each $(u^2-1)^{-j}$ against the $u$ differential by $d_j$, where
$$
        d_0=1,\qquad (2j+1)d_{j+1}=(2/3-2j-1)d_j .
$$
This follows by differentiating $u^{2/3}(u^2-1)^{-j-1/2}$. Call the resulting parenthesis to power $m$ after this linear operation $g_m(a)$.

We have $B(a)\,da/(Ah)^{1/6}=-150\,d((a+1/k^2)/(Ah)^{1/6})$. The remaining multiplier of $150\,da/(Ah)^{1/6}$ is therefore $(a+1/k^2)g_m'(a)$ modulo exacts. Reducing it by derivatives of $a(1+4a)A^j/(Ah)^{1/6}$ gives the following coefficients on $1,a$, respectively.
$$
 \begin{pmatrix}
  9437/5700 & 56/57\\
  -645465959/13136356800 & 35667929/164204460
 \end{pmatrix},\qquad \det=\frac{6697909879}{16420446000}.
$$
Both $x,u$ factors now agree up to nonzero constants. Taking a linear combination gives their product with $da/(Ah)^{1/6}$. These are nonzero regular differentials on the smooth proper models of the three respective curves, by local orders at finite branch points and infinity. Their exterior product is a nonzero holomorphic top form on the product. It survives at the generic point, since classes with proper support have no top holomorphic component by localization and Hodge theory. It also survives finite extensions by trace. This is the contradiction.

## Replay

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_pairs.py"
python3 -B "$d/cyclic_prym_wave.py"
~~~

The [wave replay](cyclic_prym_wave.py) uses SymPy and the [previous replay](cyclic_prym_pairs.py) also uses NumPy and PyYAML. They check the input transfer identities, independence of the new moduli, the algebraic identities for the differential operators, the two determinants, the pole derivative formula and the moment reduction. The cohomology and exactness arguments are for mathematical review.

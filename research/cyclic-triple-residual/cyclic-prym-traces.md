# Two finite traces for the cyclic Prym

Here is an elementary way to carry out the [Prym transfer](cyclic-prym.md) for the [protected sextic](../../data/cyclic-triple-residual/instance.rec). Two polynomial algebras, of degrees nine and seven in the two directions, give exact identities on holomorphic differentials. Their composite is multiplication by **six** on all three holomorphic Prym forms on the genus-four curve. The derivative corrections are explicit. This gives an independent proof of the rank-one reduction, with arbitrary rational poles allowed. The four-variable primitive remains open.

This argument and the [replay](cyclic_prym_traces.py) were prepared with OpenAI Codex assistance. This is a mathematical proof for review. No Lean verification is claimed.

## Setting and result

Work over $K=\mathbb C(\ell,m,n)$ with independent parameters. Put
$$
\begin{aligned}
\lambda&=\ell^2/4,\qquad b=m-\lambda,\qquad U=m-p,\qquad V=p-b,\qquad U+V=\lambda,\\
B&=1+s+ps^2+ns^3,\qquad M=B+Us^2,\qquad \Delta=B-Vs^2,\\
D&=\operatorname{disc}_s B=p^2-4p^3-4n+18np-27n^2.
\end{aligned}
$$
Use the function fields of the curves
$$
 C\colon F=T^6+\ell sT^3+M=0,\qquad
 Y\colon y^6=U^2 V D^5 .
$$
Both are geometrically integral. For $C$, the quadratic in $z=T^3$ has discriminant $-4\Delta$ and $z$ has simple zeros above the roots of $M$. For $Y$ use the simple zero at $p=b$. Here $\ell n(27n-1)D(b,n)D(m,n)\ne0$, and we work at the generic point throughout. In particular we also check the open conditions for the finite traces below.

For $g=g_0+g_1s\in K[s]$ define
$$
 j_g=(9n-p)g_0+2(1-3p)g_1,\qquad
 \eta_g=\frac{g\,ds}{F_T},\qquad \xi_{j_g}=\frac{j_g\,dp}{y}.
$$
Fix $\rho\in\mathbb C$ with $\rho^6=-432$. We construct pullback followed by ordinary, unnormalized trace in each direction. On relative differentials the identities are
$$
 \boxed{\displaystyle
 \mathcal T_R(\eta_g)=\frac{\rho}{6}\xi_{j_g},\qquad
 \mathcal T_P(\xi_{j_g})=\frac{36}{\rho}\eta_g .}                   \tag{1}
$$
No variation of Hodge structure or inversion of a cohomological operator is required.

## The two algebras

Use the cubic covariants
$$
\begin{aligned}
 H&=(p^2-3n)s^2+(p-9n)s+1-3p=B_s^2-3B(3ns+p),\\
 J&=2B_sH-3BH_s,\qquad J^2=4H^3-27DB^2 .
\end{aligned}
$$
The formulas can be found by identifying the two elliptic factors of the [surface construction](cyclic-prym.md#the-sixth-root-curve-and-the-elliptic-correspondence) via $V'=(\rho^2/4)V_A$ and $U'=(\rho^3/8)U_A$, where $V_A^3=U_A^2-1$. We verify them directly.

**Over $K(Y)$**, set
$$
 Q=\frac{\rho^3\ell U D^3}{8y^3},\qquad Q^2=-\frac{27\lambda D}{V},
 \qquad G=J+QB,\qquad W=J+\frac V\lambda QB .
$$
Take the algebra given by
$$
 R(s)=BG^2+4Us^2H^3=\Delta G^2+\lambda s^2W^2,\qquad
 T=\frac{\rho UDsH}{yG}.                                             \tag{2}
$$
The second expression for $R$ follows from the identities for $J^2,Q^2$. Modulo $R$ we obtain
$$
 T^2=-\frac{\rho^2 UD^2 B}{4y^2H},\qquad
 z=T^3=-\frac{2QUsB}{\ell G},\qquad 2z+\ell s=\ell s W/G .
$$
Consequently $F=(2z+\ell s)^2/4+\Delta=0$.

**Over $K(C)$**, put $z=T^3$ and $h=\ell z/(2s)$. Take the algebra given by
$$
 \begin{aligned}
 P(p)&=4z^2VH^3-27UDB^3
      =z^2 VJ^2+27Ds^2B^2(U+h)^2,\\
 y&=\frac{\rho DsH(U+h)}{T J}.
 \end{aligned}                                                       \tag{3}
$$
The second expression uses $B=-z^2-\ell sz-Us^2$. Modulo $P$ we have
$$
 \frac{H^3}{J^2}=-\frac{UB}{4s^2(U+h)^2},\qquad
 y^3=-\frac{\rho^3 D^3sUB(U+h)}{4zJ}.
$$
Squaring gives $y^6=U^2 V D^5$.

The descriptions are inverse on the indicated opens. In (2) we have $h=-QUB/G$, so $U+h=UJ/G$. These identities give both parts of (3). Conversely (3) gives $Q=-hJ/(B(U+h))$, $G=UJ/(U+h)$ and $W/G=(2z+\ell s)/(\ell s)$, recovering (2).

Every field factor dominates both curves. Indeed over $K(Y)$ a constant $s$ algebraic over $K$ would make $P(p)$ identically zero, as $z$ would also be algebraic over $K$. Evaluation at $p=b$ forces $\Delta(s)=0$, whereas (2) has $sW\ne0$. Over $K(C)$ a constant $p$ would make $R(s)$ identically zero. At a root of $B$ the value $4Us^2H^3$ is nonzero since $U D\ne0$, $B(0)=1$ and $H=B_s^2$ there. This justifies pullback even for rational forms with arbitrary poles.

### Open conditions

Here are witnesses that none of the divisions or simple-root conditions used in the argument fail identically. In the two rows take $n=s_0=1$ and $T_0=5$, using $s_0,T_0$ on $C$ and $p_0,y_0$ on $Y$.

| Prime | $\ell$ | $m$ | $p_0$ | $y_0$ | $\rho$ | $\operatorname{disc}_s R$ | $\operatorname{disc}_p P$ | $\operatorname{disc}_s B$ | $\operatorname{disc}_p H$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 397 | 2 | 2 | 0 | 17 | 85 | 267 | 220 | 366 | 48 |
| 283 | 4 | 3 | 2 | 73 | 4 | 118 | 168 | 260 | 48 |

The [replay](cyclic_prym_traces.py) checks degrees $9,7$, the table, the curve equations, the nonzero scalar denominators and the coprimalities below in both rows. It also checks that $H$ is separable quadratic in $s$ in the first direction and that $M$ is nonzero in the second.
$$
 \gcd_s(R,sBHJGW)=\gcd_s(B,sH)=1,\qquad
 \gcd_p(P,UVDBHJ(U+h))=\gcd_p(H,UDB)=1.
$$
The degree bounds follow from $\deg_s J=\deg_p J=3$ and $\deg_s H=\deg_p H=2$. After clearing units, each required nonvanishing is a polynomial, leading coefficient, discriminant or resultant test. An identically zero expression in characteristic zero would give zero in these reductions by monic division in $T$ or $y$ and $\rho$. In detail, $x^6+432$ is irreducible over $\mathbb Q$ by the binomial criterion since $-432$ is neither a square nor a cube. Equivalently the valuations at $2,3$ force any factor degree to be divisible by $3,2$ respectively. The displayed witnesses establish generic nonvanishing only. They make no assertion on exceptional fibers. Every fraction below is thus legitimate in each generic field factor.

## Tracing from the genus-four curve

Differentiate at fixed $\ell,m,n$ on $Y$, using $p$ as variable. In a subscript $p$ on a polynomial in $s$, hold $s$ fixed and differentiate coefficients, including $Q$. Each simple root satisfies $ds/dp=-R_p/R_s$. Using $F_T=3T^2(2z+\ell s)$ and
$$
 G R_p-2G_p R=2\lambda s^2W(GW_p-WG_p)
$$
from the second expression in (2), the trace coefficient of $dp$ is
$$
 \frac{4y^2}{3\rho^2UD^2\ell}
 \sum_{R=0}\operatorname{Res}
 \frac{2\lambda s g H(GW_p-WG_p)}{B R}\,ds .                         \tag{4}
$$
The sum takes residues in the auxiliary $s$-line. The numerator has degree at most ten, the denominator twelve. At $B=0$ we have $GW_p-WG_p=-UQs^2J/\lambda$, $R=4Us^2H^3$ and $J=2B_sH$. Thus the residue at $s=\sigma$ is $-Q\sigma g(\sigma)/B_s(\sigma)^2$. There are no other poles outside $R=0$. The sum in (4) is therefore
$$
 Q\sum_{B(\sigma)=0}\frac{\sigma g(\sigma)}{B_s(\sigma)^2}
      = Q\,\frac{j_g}{D}.
$$
For the moment identity multiply by $D$ and use $D/B_s(\sigma)^2=n^2(\sigma'-\sigma'')^2$ with the other roots $\sigma',\sigma''$. For elementary symmetric functions $e_i$ of the three roots the two resulting sums are $n^2(e_1e_2-9e_3)$ and $2n^2(e_2^2-3e_1e_3)$. Substitution of $Q$ now gives the first formula of (1).

## Tracing in the reverse direction

On $C$ differentiate with respect to $s$ at fixed $p$, including the motion of $z$. Put
$$
 d_0=ns^3-s-2,\qquad
 k=\frac1s-\frac{z_s}{z}=\frac{d_0}{s z(2z+\ell s)} .
$$
The last identity follows from $z^2+\ell sz+M=0$. We have $h_s=-kh$. With $j=j_g$ set
$$
 E=(U+h)(JB_s-BJ_s)+U B J k .
$$
Differentiating the second expression in (3) gives
$$
 J P_s-2(Jz_s/z+J_s)P=54Ds^2B(U+h) E .
$$
Now $dp/ds=-P_s/P_p$ and the trace coefficient of $ds$ is
$$
 -\frac{54Ts}{\rho}\sum_{P=0}\operatorname{Res}
               \frac{j B E}{H P}\,dp.                              \tag{5}
$$
There is no residue at infinity since the degrees are at most seven above and exactly nine below. At $H=0$ use $JB_s-BJ_s=2H^2$, $J=-3BH_s$ and $P=-27UDB^3$. The residue is $kjH_s/(9D H_p)$. Thus (5) equals
$$
 \frac{6Tsk}{\rho}\sum_{H=0}\frac{jH_s}{D H_p}
      =\frac{6Tsk}{\rho}\,\frac{2g}{d_0}
      =\frac{36}{\rho}\,\frac{g}{F_T}.
$$
For the middle equality let $j^{[0]}=9n-p$ and $j^{[1]}=2(1-3p)$. Modulo $H$ we have $H_s^2=-3D$ and $H_s=j^{[0]}-j^{[1]}/s$. The sum for $j^{[1]}$ is $s$ times the one for $j^{[0]}$ since $\sum_{H=0}1/H_p=0$. For $j^{[0]}$ write $p_1,p_2$ for the roots of $H$ and $L=j^{[0]}-j^{[1]}/s$. The sum is the divided difference of $j^{[0]}/L$ times $-3/s^2$. Explicitly,
$$
 \frac{j^{[0]}(p_1)L(p_2)-j^{[0]}(p_2)L(p_1)}{p_1-p_2}
   =\frac{2(1-27n)}s,\qquad
 L(p_1)L(p_2)=\frac{\operatorname{Res}_p(H,H_s)}{s^4}
   =\frac{3(27n-1)d_0}{s^3}.
$$
This proves the second formula of (1).

## The remaining Prym line

As a check of the opposite character, let $\eta_-=T\,ds/F_T$ and $\xi_-=\ell y\,dp/(2UVD)$. The same traces give
$$
 \mathcal T_R(\eta_-)=-\frac1\rho\,\xi_-,\qquad
 \mathcal T_P(\xi_-)=-6\rho\,\eta_- .
$$
For the first direction use $T/F_T=1/(3T(2z+\ell s))$. The coefficient of $dp$ is
$$
 -\frac{y}{3\rho UD\ell}
 \sum_{R=0}\operatorname{Res}\frac{2\lambda G(GW_p-WG_p)}{H R}\,ds .
$$
There is no pole at infinity. At a root of $H$ put $t=J/(QB)$. Then
$t^2-V/\lambda=4H^3/(Q^2B^2)$, so both $W/G=(t+V/\lambda)/(t+1)$ and its $p$ derivative agree there with $t$ and $1/(2\lambda t)$ respectively. Here $t\ne0,-1$ since $UV\ne0$. Thus the residue is $Q(1+1/t)/H_s$. Since $1/t=-Q/(3H_s)$ and $H_s^2=-3D$ there, summing over the two roots of $H$ gives $2Q^2/(9D)=-6\lambda/V$. This proves the first identity.

For the other direction subtract $2(1/s+B_s/B+h_s/(U+h))P$ from $P_s$ at the roots of $P$. The second expression in (3) reduces the coefficient of $ds$ to
$$
 \frac{\ell\rho s z^2}{T}
 \sum_{P=0}\operatorname{Res}\frac{H E}{U B P}\,dp .
$$
Again there is no pole at infinity. Since $E=2(U+h)H^2+UBJk$, the residues at $U=0$ and $B=0$ are
$$
 -\frac{h}{2 z^2\lambda M},\qquad
 -\frac{1}{zM(2z+\ell s)}
$$
respectively. Indeed $B=0$ gives $U=M/s^2$, $V=(2z+\ell s)^2/(4s^2)$. Their sum is $2/(\ell s z^2(2z+\ell s))$ by $M=-z(z+\ell s)$. This gives the claimed reverse trace.

## Absolute exactness and the protected density

Apply (1) first with $g=1$ over $K$. Let $\partial_n^C$ hold $s$ fixed and $\partial_n^Y$ hold $p$ fixed, in each case fixing $\ell,m$. Extend each to the common incidence field factors by separability. On relative forms use Lie derivatives, denoted by $\nabla_n^C,\nabla_n^Y$. For a coefficient $a$ on $C$, the change of lift adds $d_{\rm rel}(a\,\partial_n^Y s)$ to $\nabla_n^C(a\,ds)$, by the product rule. Derivations commute with finite trace. Differentiating the two identities gives
$$
\begin{aligned}
 \mathcal T_R(\nabla_n^C\eta_1)
 &=\frac{\rho}{6}\nabla_n^Y\xi_{j^{[0]}}
     -d_{\rm rel}\operatorname{Tr}_R\left(\frac{\partial_n^Y s}{F_T}\right),\\
 \mathcal T_P(\nabla_n^Y\xi_{j^{[0]}})
 &=\frac{36}{\rho}\nabla_n^C\eta_1
     -d_{\rm rel}\operatorname{Tr}_P\left(\frac{j^{[0]}\,\partial_n^C p}{y}\right).
\end{aligned}                                                       \tag{6}
$$
Here $\operatorname{Tr}$ is the ordinary algebra trace of a function.

Now use $v=1$, $u=rw^2$, $x=cw^3$, $y_{\rm old}=dw^3$, $s=w^6$ in record order $(u,v,T,x,y_{\rm old},w)$. The substitution gives
$$
 \ell=\tfrac57(r^3+rd+cd),\qquad
 m=r^6+\tfrac57(r^3cd+r^2cd+rd^3),\qquad n=c^6+d^6 .
$$
The parameter Jacobian is $360/49$ at $(1,1,1)$ as checked in the [original replay](cyclic_prym.py). Thus $\mathbb C(r,c,d)$ is a finite separable extension of $K$, so the preceding identities and open conditions apply. The volume acquires $w^8$ and the source $r^3 c^3 w^{15}$. With $ds=6w^5dw$ this gives the density up to sign
$$
 \frac{r^3c^3}6\,dr\wedge dc\wedge dd\wedge
                  \frac{s^3\,dT\wedge ds}{F^2}.
$$
In the normal coordinate $F$ the relative residue coefficient is $\partial_T(s^3/F_T)/F_T=-s^3 F_{TT}/F_T^3$. Since $\partial_n^C T=-s^3/F_T$, the residue is $-\nabla_n^C\eta_1$ with the displayed base factor.

Wedge both lines of (6) with $\beta=r^3c^3 dr\wedge dc\wedge dd$. This form is closed and kills horizontal terms. In particular $\beta\wedge d_{\rm rel}a=-d(a\beta)$. Finite pullback and trace commute with the **absolute** exterior derivative, even on a primitive with extra poles. One may check this on a separating transcendence basis by summing the embeddings of each field factor. Thus the two weighted four-forms in (6) are absolutely exact simultaneously. This use of trace takes place after wedging. Multiplication of an already exact absolute form by an arbitrary rational function would not be justified. Pullback from the order-six quotient and normalized trace back give the same equivalence with the original chart. For the final equivalence of chart exactness and a homogeneous certificate see the [residue test](cyclic-quartic-pairs.md#why-field-exactness-is-the-required-test) and [reconstruction](cyclic-two-parameter-simplicity.md#from-the-relation-to-the-protected-certificate).

Finally write $f=U^2VD^5$ and $N=r^3c^3(1-3p)$. The trial current $H_p=-6N$ in [equation (1)](cyclic-prym.md) leaves precisely
$$
\begin{aligned}
 N(1/V-2/U)-\left(\partial_p-\frac{f_p}{6f}\right)(-6N)
 &=6\partial_p N-5N D_p/D\\
 &=3r^3c^3\left(9-\frac{5(9n-p)D_n}{6D}\right).
\end{aligned}
$$
The last parenthesis is the coefficient of $dp/y$ in $\nabla_n^Y\xi_{j^{[0]}}$. This follows also from $(9n-p)D_n=2(1-3p)D_p+18D$. Projection to the character of $1/y$ under the sixth-root action writes each primitive coefficient as $H_i/y$ with $H_i\in\mathbb C(r,c,d,p)$. Differentiating gives exactly the rank-one connection. This explains why the trial current cancels the explicit branch-graph poles and why the branch graphs still enter the operator.

## Verification

From the repository root with SymPy installed run

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_traces.py
~~~

The replay verifies identities over characteristic zero and the two rows above. It also computes the four traces in (1) on the basis $g=1,s$ and the two opposite-character traces at each row by multiplication matrices in the finite algebras. Those last evaluations independently check the signs and constants at the stated points. The residue calculations prove the generic trace identities.

# A logarithm at a single sheet of the pencil

**Equivalent test for review.** In the [scalar equation](cyclic-prym-scalar.md) the kernel on $t=s$ puts poles on an entire fiber. We isolate one point using a logarithmic differential. Just the **linear** Taylor polynomial of an algebraic solution cancels its pole from the source. A regular correction leaves six Laurent coefficients. Two explicit moving-point matrices together are invertible, and six absorb the full connection. The closedness equations on the weights are essential.

This gives a formulation of the [protected problem](../../data/cyclic-triple-residual/instance.rec) equivalent through the certificate to the [wave criterion with all adjoints](cyclic-prym-wave.md#the-moving-term). Unlike a choice of a tritangent, the construction can use any ordinary point with the stated open conditions. It builds on the [absorption argument](cyclic-prym-tritangents.md#the-closedness-test). We have no solution of the final closedness equations. This note and the [replay](cyclic_prym_logarithm.py) were prepared with OpenAI Codex assistance.

## Six rows

In the rational chart (1) of the scalar note put $q=v^3$, so $v$ now denotes the original coordinate on $L=1$. Use $K_0=\mathbb C(a,b,j)$, $K=\overline{K_0}$ and the differentials of this field over $\mathbb C$. Put $\Omega=da\wedge db\wedge dj$. The shape coordinates $B,C,N$ are independent by the Jacobian in the replay. Use
$$
\begin{aligned}
 t&=4(v^6+Bv^3+C+Nv^{-3}),\qquad D=t_v,\\
 A(t)&=18t(t-1),\qquad B_1(t)=15t-6,\qquad
 L_t=A(t)\partial_t^2+B_1(t)\partial_t-1.
\end{aligned}
$$
Here $A(t)$ is an operator coefficient. Use $d_0$ on shapes keeping $v$ fixed, and $d_x$ on shapes keeping $t$ fixed. Write a prime on a Laurent polynomial in $v$ for $\partial_v$. A dot on a function of $t$ or $s$ denotes differentiation in that parameter. Thus $\partial_t=D^{-1}\partial_v$ at fixed shapes. Use a three-dimensional Laurent space and an integration map
$$
   E=\langle v^{-2},v,v^4\rangle,\qquad
   I:E\to\langle v^{-1},v^2,v^5\rangle,\qquad I v^i=v^{i+1}/(i+1).
$$
The output space is
$$
    W=\langle v^{-5},v^{-2},v,v^4,v^7,v^{10}\rangle=E+tE .
$$
Use this order. Everything below is linear on coefficients, including differential forms.

**Target.** Solve in $R_*\in E$ the three-coefficient congruence
$$
          A(t)R_*+18cj v^{-2}=0\pmod D
$$
in Laurent polynomials. The map from $E$ to its character in the quotient is an isomorphism. Indeed $v^4 D/12=2q^3+Bq^2-N$. At its roots $t$ avoids 0 and 1 generically, since $C$ is independent. Use
$$
 S=\left(\frac{A(t)R_*+18cj v^{-2}}{D}\right)'
                       +(12-21t)R_*-D I R_* \ \in W .                  \tag{1}
$$

**Moving input.** Choose $\ell\in K$ nonzero and $h$ with $s=t(\ell)=-4h^3(h^3+1)$, assuming $s\ne0,1$ and $D(\ell)\ne0$. Use $G=h^2$ with $\dot G,\ddot G$ obtained by differentiating in $s$. Define
$$
\begin{aligned}
 Q &=4\big(-N\ell^{-2}v^{-2}+(\ell^4+B\ell)v+\ell v^4\big),\\
 U &=4\big(-\ell^{-2}v^{-2}dN+\ell v\,dB\\
    &\hspace{43mm}
              +(3N\ell^{-3}v^{-2}+(6\ell^3+3B)v+6v^4)d\ell\big),\\
 R&=\ddot G Q\,ds,\\
 P&=(G+(6-s)\dot G) U+\big((6-18s)\ddot G-14\dot G\big)Q\,ds,\\
 J&=-14\dot G U+3R,\\
 \Theta(\ell,h)&=P+t J+(12-21t)R-D I R\quad\in W\otimes\Omega^1_K .
\end{aligned}                                                         \tag{2}
$$
Thus $R,P,J$ are three short columns of one-forms. In particular the movement through $d\ell$ is explicit.

The test uses six fixed pairs $(\ell_i,h_i)$ chosen below and one further pair $(\ell_*,h_*)$ over any finite extension $K_*/K_0$. Seek closed two-forms $\sigma_i$ over $K$ and $\sigma_*$ over $K_*$ such that
$$
 \boxed{\quad S\Omega=\sum_{i=1}^6\Theta(\ell_i,h_i)\wedge\sigma_i
             +\operatorname{Tr}_{K_*/K_0}
                   \big(\Theta(\ell_*,h_*)\wedge\sigma_*\big).\quad}     \tag{3}
$$
Ordinary trace means sum over embeddings. The first six weights can even be required exact. The freely chosen term may be zero. Two of the fixed pairs suffice to match any six coefficients algebraically before imposing closedness.

## Linear Taylor filtering

Here is the source calculation. On the slice of the scalar note the density relative to $t$ is $\rho=3cj v^{-2}/D$, using $\Omega\wedge dt$ for the volume convention. For the scalar equation one needs $L_t$ on densities modulo $d_x$ of two-forms. More explicitly, one needs $L_t r\equiv 6\partial_t\rho\,\Omega$ for a relative three-form $r$. This is (2) of that note multiplied by $\rho\Omega$. The substitution $q=v^3$ is harmless by normalized trace after the density is divided out. In the formulas below $D$ multiplying an output changes from $dt$ to $dv$.

Put $z=v-\ell$ and
$$
         p=G+(t-s)\dot G,\qquad \lambda=d_x\log z,\qquad
         \kappa=\partial_t\log z=1/(Dz).
$$
Multiply $p\lambda$ by a closed two-form $\sigma$ using wedge product. Since $d_x$ commutes with $\partial_t$, moving the two exact derivatives to the other factors gives
$$
\begin{aligned}
 L_t(p\lambda\wedge\sigma)&=K_1\wedge\sigma+d_x(H\sigma),\\
 H&=(2A\dot G+B_1p)\kappa+A p\,\partial_t\kappa,\\
 K_1&=(L_t p)\lambda
       -\ddot G\big((2A+B_1(t-s))\kappa+A(t-s)\partial_t\kappa\big)\,ds.
\end{aligned}                                                         \tag{4}
$$
Indeed $d_x p=(t-s)\ddot G\,ds$, $\lambda=(-d_0t/D-d\ell)/z$ and $\partial_t\kappa=-D'/(D^3 z)-1/(D^2z^2)$.

Define $Q_0=(t-s)/z$ and $U_0=(d_0t+Dd\ell-ds)/z$. Both are Laurent polynomials in $v$ since $ds=(d_0t)|_{v=\ell}+D(\ell)d\ell$. Use
$$
  G-(15s-6)\dot G=A(s)\ddot G,\qquad
  (21t-12)(t-s)-A(t)+A(s)=(3t-18s+6)(t-s)
$$
in (4). The first identity is $L_s G=0$. They give the pole cancellation
$$
 D K_1=\big(G-(14t+s-6)\dot G\big) U_0+
       \big((3t-18s+6)\ddot G-14\dot G\big) Q_0\,ds
         -\left(\frac{A(t)\ddot G Q_0\,ds}{D}\right)' .                \tag{5}
$$
This identity holds before taking any characters.

Keep exponents $1\bmod3$ in (5). Those parts of $Q_0,U_0$ are precisely $Q,U$ in (2). Before multiplying by $D$, the corresponding projection keeps exponents $2\bmod3$, the character of $\rho$ for $v\mapsto\zeta v$, $\zeta$ a primitive cube root. Use $\operatorname{pr}_2$ for this projection at fixed shapes. For any $R\in E$,
$$
                 D L_t(I R)=(A R/D)' +(12-21t)R-D I R .
$$
Consequently the output of $\operatorname{pr}_2(p\lambda)+I R$ wedged with $\sigma$ is $\Theta\wedge\sigma$ after the same conversion by $D$, modulo $D d_x$ of primitives. And $S=D(6\partial_t\rho+L_t(I R_*))$. These calculations prove sufficiency of (3), subtracting $I R_*\,\Omega$ from the sum of the constructed inputs. In particular the correction $I R$ allows the three critical-point coefficients to vary freely before matching. Direct matching in (5) alone imposes extra conditions.

## The six-dimensional space

Use the genus-four curve in scaled coordinates $r=v^{-3},\ T_0=H_0/v$ where
$$
 H_0^6+H_0^3+t/4=0,\qquad
 F_0=T_0^6+r T_0^3+P_0(r)=0,\qquad P_0=1+Br+Cr^2+Nr^3 .
$$
Here $H_0$ varies on the curve, distinct in role from the chosen value $h$. The simultaneous scaling of $v,H_0$ by $\zeta$ gives exactly the quotient with coordinates $r,T_0$. This is the [original genus-four projection](cyclic-prym.md#finding-the-curve) with a change of scale. Indeed in the notation there the shape coordinates $(uv/w^2,xv^2/w^3,yv^2/w^3)$ become
$$
            (a c/(j b^2),\ a c^2/(j b^3),\ a c^2/(j^2 b^3)).
$$
These recover $j,c/b,a/b$, hence $a,b,c$ from the sum. The new $r$ is $L/v^3$, a nonzero shape multiple of $w^6/v^6$.

Delete the points over $r=0,\infty$ and denote the open curve by $C^\circ$. Put
$$
       w_0=\frac1{3H_0^2(2H_0^3+1)},\qquad
       V=H^1_{\rm dR}(C^\circ/K)_{T_0\mapsto\zeta T_0,\ \zeta}.
$$
In the character subscript the last entry is the pullback eigenvalue. Then $W\simeq V$ by
$$
   v^i\longmapsto w_0 v^i\,dv
             =-\frac{r^{(1-i)/3}}{3}\frac{dr}{(F_0)_{T_0}}.           \tag{6}
$$
Indeed the proper part has dimension three by the genus-four calculation. The six points at zero and three at infinity are free under rotation and give three more by residues. At infinity use $r$ of weight two and $T_0$ of weight one, giving the three distinct values of $T_0^2/r$. These counts also follow from the equations since $N\ne0$.

To prove independence, omit the common scalar in (6). A rational primitive regular on the open has form $T_0 f(r)+T_0^4 g(r)$ after projection, with Laurent $f,g$. A pole on the open would give a pole of the derivative. The $T_0^3$ coefficient of its derivative in units of $dr/(F_0)_{T_0}$ must vanish, so
$$
    (3r\partial_r+1)f=(3r^2-6P_0)g'+4(r-P_0')g .
$$
The remaining coefficient is $-6P_0 f'-P_0'f+3rP_0 g'+4P_0g$. If $g$ has highest exponent $m\ge-1$, $f$ has highest exponent $m+2$ with multiplier $-6(m+2)N/(3m+7)$ on the leading coefficient. The remaining expression then has highest exponent $m+4>2$ since $2m+5\ne0$. If $g$ has lowest exponent $n\le-2$, $f$ has lowest exponent $n-1$ with multiplier $-6n/(3n-2)$, giving lowest exponent $n-2<-3$. This leaves $g=0$, then $f=0$.

## Which sheet carries the residue

The scalar adjoint annihilates $w_0$,
$$
       (A w_0)^{\displaystyle\cdot\cdot}
        -(B_1 w_0)^{\displaystyle\cdot}-w_0=0 .
$$
This follows by differentiating $t=-4H_0^3(H_0^3+1)$. For the bilinear expression
$$
   \mathcal B(p)=A(w_0\dot p-\dot w_0 p)+(12-21t)w_0p
$$
one has $\partial_t\mathcal B(p)=w_0 L_t p$. In particular the relative differential of interest is
$$
               \mathcal B(p)\frac{dv}{v-\ell} .                       \tag{7}
$$
Average under simultaneous rotation to descend to $C^\circ$. This keeps the $T_0$ character in (6). Before averaging, at $v=\ell$ the residue is $-4$ for $H_0=h$, with the other two residues over $H_0^3=h^3$ obtained by multiplying by the rotation character. All three over the other cube vanish. Indeed
$$
    (12-21t)w_0-A\dot w_0=4H_0,\qquad
    A w_0=24H_0(H_0^3+1)(2H_0^3+1).
$$
At the pole use $p=G$, $\dot p/G=-1/(6h^3(2h^3+1))$. Substitution of $H_0=h$ gives $-4$, and $h^3=-1-H_0^3$ gives zero. The average gives a fixed nonzero multiple of the projected residue at the point $(\ell^{-3},h/\ell)$. There are no further poles on the open curve. In particular both displayed polynomials in $H_0$ are regular at $t=0,1$.

The connection derivative of (7) after averaging is represented, up to the convention for ordering the base and curve differentials, by $\Theta$ via (6). Here are details justifying the computation at the level of cohomology. First wedge with a closed base two-form $\sigma$. In the coordinate $t$ write the relative three-form $p\lambda\wedge\sigma$ from (4) as $r_0$. The absolute primitive for $w_0\,dt\wedge K_1\wedge\sigma$ is
$$
                  \mathcal B(r_0)+w_0 H\,dt\wedge\sigma .
$$
Indeed its differential is as stated by (4). Subtracting $d(Aw_0 p\kappa\,\sigma)$ leaves
$$
        \left(\mathcal B(p)d\log z - A w_0\kappa(t-s)\ddot G\,ds\right)
                          \wedge\sigma .                             \tag{8}
$$
The extra primitive for $I R$ is horizontal of base degree three, so it has no relative one-form part. Projecting (8) by simultaneous rotation is precisely the projection in (5) after including $w_0$ and the coordinate differential. Thus the relative-first term of the primitive is (7) times $\sigma$, and the output is the form for $\Theta\wedge\sigma$ by (6). In taking the base derivative of (7) one can work on the punctured curve with the three translates of the chosen point removed. Further temporary deletions for the calculation are harmless since restriction on degree one of a smooth curve is injective. Wedging with the three coordinate two-forms detects the individual components. This proves the assertion and in particular exterior covariant closedness of $\Theta$, by flatness and the injection from $V$.

## The fixed sections and necessity

Use labels $i=1,\ldots,6$. Choose $\ell_i$ with values $44,45,53,57,58,59$ at $(B,C,N)=(2,3,5)$. The first four are constant. For $i=5,6$ add
$$
           (B-2)+(i-1)(C-3)+(i-1)^2(N-5)
$$
to the specified value. Use branches of $h_i$ reducing respectively to
$$
                    481,\ 918,\ 804,\ 974,\ 591,\ 519
$$
modulo 1009 at that specialization. This is possible simultaneously by lifting the six simple roots independently, then using the implicit function theorem or the étale local equations. All denominators needed there are units. The resulting finite extension of the coefficient field embeds in $K$ since the three shape coordinates are independent. The replay checks the Jacobian determinant $760/7$ at $a=b=j=1$.

Two matrices are invertible over $K$.

* The first two $\Theta_i$ applied to vector fields give a square matrix of size six, using $B,C,N$ order. Its determinant reduces to 1003.
* The map $(\eta_i)\mapsto\sum_{i=1}^6\Theta_i\wedge\eta_i$ from six base one-forms to $V$-valued base two-forms has determinant 911 modulo 1009 in the replay order. For each row use cyclic two-form coordinates dual to $dB,dC,dN$ by the volume. The block for a row $\theta$ is the matrix of $\theta\times(-)$.

Write $\mathcal D$ for the exterior connection on the punctured curve cohomology. Exactly as in the [contact argument](cyclic-prym-tritangents.md#the-closedness-test), the second assertion and $\mathcal D\Theta_i=0$ give
$$
       \operatorname{im}(\mathcal D:V\otimes\Omega_K^2\to V\otimes\Omega_K^3)
       =\left\{\sum_{i=1}^6\Theta_i\wedge d\eta_i\right\}.             \tag{9}
$$

For necessity one must also account for the representative of the source and any poles acquired during projection. Suppose a certificate exists. By the [single-support argument](cyclic-prym-single.md#one-irreducible-component) and the prescribed-support theorem take an **ordinary** certificate with a denominator cutting out one prime on the protected fourfold. Its image dominates the shape base by the [vertical theorem](cyclic-prym-vertical.md) and the coordinate change above. The prime is outside the coordinate and $L=0$ divisors and outside $t=0,1$ and $D=0$ at its generic point. In homogeneous variables these conditions would put it on an equation of degree at most six, impossible by the same single-support result and its low-degree bound. For $D=0$ multiply by $v$ on the slice and use $2v^6+w^6-x^6-y^6=0$.

Use $\lambda_0^3=L$ to scale both the spatial coordinates and the triple-cover coordinate to $L=1$. On this slice write $f=H_0^6+H_0^3+M$, let $\mu$ be the spatial slice volume from the scalar note and $A_0$ the restriction of $u^3x^3$. In the scaled coordinates the certificate vector has components in the scaling direction, a spatial field $Y$, and a component $b_0$ in $H_0$. The scaling terms cancel out of the defect by degree six and volume weight six. Thus
$$
 A_0-Y(M)-b_0 f_{H_0}
       +f(\operatorname{div}_\mu Y+\partial_{H_0}b_0)=O(f^2).
$$
Restrict this and its $H_0$ derivative to $f=0$. There
$$
     d\big(w_0\iota_Y\mu\big)=A_0\,f_{H_0H_0}w_0^3\mu
                                      =4A_0\dot w_0\mu .              \tag{10}
$$
Indeed differentiate spatially using $dH_0=-w_0 dM$. The terms involving $\partial_{H_0}Y$ cancel by the differentiated defect. The relative one-form part of the primitive in (10) uses $w_0\,dv$ and is regular even at the extra branch points over $t=0,1$, since there $D\ne0$ and $dv/f_{H_0}=-4dH_0/D$ along the curve. The coordinate changes in the torus are étale on the covers used here. The poles on $C^\circ$ therefore come only from the given prime after passing to the quotient and the rotation character. One can average the differential over the covers. Projection sums the translates and preserves regularity off the corresponding orbit.

By (1) of the scalar note $A_0\mu$ is a nonzero constant times $\rho\Omega\wedge dt$. Integration by parts in $t$ gives the density $6w_0\partial_t\rho\,dt$ up to a constant and a primitive involving only the base three-form. The same is true of adding $w_0 L_t(I R_*)\,dt$ by the bilinear identity. Thus (10) supplies a primitive for the representative (1), with exactly the same relative pole restriction.

Take the component of this primitive of base degree two and relative degree one. Modulo relative exacts its connection derivative is $S\Omega$ in the identification (6), up to ordering sign and a nonzero constant. This is the relative de Rham computation on the punctured affine curve, obtained by filtering absolute forms by base degree. The other component of the primitive contributes only relative exacts. Its relative residues in base degree two are closed because their differentials are the residues of the output, which vanish. Equivalently take a local parameter at each section and commute residue with the base differential up to sign.

The prime gives a single closed point before projection to the rotation character. After finite extension use (7) with that point and its conjugates, scaling the closed weight by the constant from the residue calculation. This realizes the projected residues by one trace term in (3). If the residue field must be enlarged to choose $v,H_0$, divide the weight by the further degree. If the point and a translate are conjugate, projection of the whole trace already combines contributions at that point. After subtraction the difference comes from $V$ by the residue sequence on the open curve. No matching condition is needed at the deleted fibers. Its derivative is supplied by (9). This proves necessity.

## Reproduction and the remaining equation

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_scalar.py"
python3 -B "$d/cyclic_prym_logarithm.py"
~~~

Use Python 3.10 or later with SymPy and PyYAML. In addition to the two ranks the second replay checks (2) by directly evaluating (4) and projecting with the three cube roots of unity. These checks are at finite samples. The polynomial identities, the cohomology calculation and the necessity of (3) have arguments above.

One can solve for the first two weights by the size-six inverse for arbitrary choices of the other terms. Their two closedness equations then remain. The first six terms with exact weights have zero image modulo connection derivatives by (9). Thus nonvanishing needs more than the two matrix determinants. A constructive objective is to find a point and weight for the trace term whose six coefficients leave a connection derivative. The explicit dependence on $\ell,d\ell,G,\dot G,\ddot G$ allows this search before choosing any polynomial denominator on the fourfold.

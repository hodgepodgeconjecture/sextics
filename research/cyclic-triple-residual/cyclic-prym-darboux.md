# Two moving sheets and an Euler–Poisson–Darboux equation

**Construction for review on the protected member.** The derivative of a compact third-kind lift uses a single three by three pencil, at two arguments differing by $1/2$. We use complementary sheets at the same moving position. A linear Euler–Poisson–Darboux equation makes their two weights closed. All but the desired direction cancel. The source is now a single scalar volume condition with no cohomology reduction in it.

A worked example gives **27 moving positions, non-exact weights and a nonzero output after summation** in the required direction. Its scalar is different from the protected one. We have no proof of the required volume condition. The construction gives a sufficient route to the [full wave problem](cyclic-prym-wave.md#the-moving-term) through the common certificate criterion. It builds on the [single-sheet logarithm](cyclic-prym-logarithm.md) and is distinct from a cancellation on the discriminant curve of the wave equation. The note and [replay](cyclic_prym_darboux.py) were prepared with OpenAI Codex assistance.

## A scalar construction rule

Use the [rational shape chart](cyclic-prym-scalar.md#the-rational-test) at $k=5/7$,
$$
\begin{gathered}
 K_0=\mathbb C(a,b,j),\qquad c=1/k-a-b,\qquad \Omega=da\wedge db\wedge dj,\\
 B=b^6j^3/(a^2c^3),\qquad C=a^2+k(ac+bc/j+b^2j),\qquad N=c^3(j^3+j^{-3}).
\end{gathered}
$$
We work in its algebraic closure. The following test allows any finite sum. For each term choose a nonzero algebraic $m$ and set
$$
\begin{aligned}
 s&=4(m^2+Bm+C+N/m),& \beta&=B/m,& n&=N/m^3,\\
 p&=s/m^2,&q&=(s-1)/m^2,&m^2&=1/(p-q).
\end{aligned}                                                        \tag{1}
$$
Here $p,q$ are new variables. Assume $s\ne 0,1$, $2m^3+Bm^2-N\ne0$ and $\beta,p,q$ independent. Take partials with respect to the latter coordinates, including the variation of $n$. Choose a multiplier $\lambda$ with $d\lambda\wedge d\beta\wedge dn=0$. Require
$$
                  (p-q)\partial_q(\lambda n_p)
                      -\tfrac13\lambda n_p+\tfrac16\lambda n_q=0.     \tag{2}
$$
Locally this is the Euler–Poisson–Darboux equation for a potential $u$ with $u_p=\lambda n_p$, $u_q=\lambda n_q$. Only these derivatives are needed. In particular, one can first choose an algebraic solution $u(\beta,p,q)$ and impose $u=F(\beta,n)$, taking $\lambda=F_n$.

A sufficient condition for a certificate with the **original** source $u^3x^3$ in record variables is
$$
 \boxed{\qquad
       \sum m^3 \lambda n_p n_q\,d\beta\wedge dp\wedge dq
                    =\tfrac34 cj\,\Omega .\qquad}                     \tag{3}
$$
Conjugate sums and constant multiples are allowed. For a single term with $n_p n_q\ne0$ the volume condition prescribes $\lambda$. Only (2) and the wedge condition remain to be checked. A many-term equality can also be obtained by ordinary trace over $K_0$.

In homogeneous coordinates on the fourfold at a selected point in the curve fiber these parameters have a simple meaning. Write $L=k(u^3+uyw+vxy)$ and $M=F|_{T=0}$ in the notation of the scalar note. Then
$$
 m=v^3/L,\qquad \beta=w^6/v^6,\qquad n=(x^6+y^6)/v^6,\qquad
 p=4M/v^6,\qquad q=(4M-L^2)/v^6.
$$
The variables $a,b,j$ are held as shape coordinates. The letter $u$ in the potential has no connection with the record coordinate.

## A compact lift and the matrix pencil

Use the varying curve variable $v$ on $L=1$, so
$$
 \begin{aligned}
 t&=4(v^6+Bv^3+C+Nv^{-3}),\qquad D=\partial_v t,\quad A(t)=18t(t-1),\\
 H^6+H^3+t/4&=0,\qquad w_0=\frac1{3H^2(2H^3+1)},\qquad
 E=\langle v^{-2},v,v^4\rangle .
 \end{aligned}
$$
Use the same dot convention as in the logarithm note for $t$ and $s$. Work modulo relative exacts. The following maps on $E$ take values in the three-dimensional proper character space of (6) of that note,
$$
\begin{aligned}
 \mathcal Z(R)&=[\dot w_0 R\,dv],\\
 \mathcal P(z)R&=[(-5w_0/12-t\dot w_0/2+(z+1)\dot w_0)R\,dv]
                       =(\mathcal P(0)+z\mathcal Z)R .
\end{aligned}                                                        \tag{4}
$$
In fact $w_0 R\,dv$ has the prescribed character. At ordinary points away from $v=0,\infty$ any possible new poles of $\dot w_0$ come from $t=0,1$. There $D$ is a unit and one can move the derivative by parts, leaving a regular differential. At $v=0$ use $H$ of order $-1/2$ with respect to $v$, and at infinity use $H$ of order $-1$ with respect to $1/v$. The sole potential residue, for $v^4$ at infinity in the first two terms of $\mathcal P$, vanishes since the leading power of $w_0$ there is $t^{-5/6}$. The maps descend under simultaneous rotation of $v,H$.

The target in this space times the base three-forms is
$$
                   -18cj\,\mathcal Z(v^{-2})\,\Omega .                \tag{5}
$$
Indeed the representative (1) in the logarithm note, multiplied by $w_0\,dv$, differs from $6w_0\,d_v(3cj v^{-2}/D)$ by a relative exact by the scalar adjoint. Integrate by parts once. Equivalently, up to base connection derivatives this is $(9/2)\partial_C(cj/J)[w_0 v^{-2}dv]\,dB\wedge dC\wedge dN$, where $J=\det\partial(B,C,N)/\partial(a,b,j)$, since $\partial_C t=4$.

Take $\ell^3=m$, $h^3=z$, $s=-4z(z+1)$ and $G=h^2$. Write $d$ on the base keeping $v$ fixed. Use $Q,U$ of (2) in the logarithm note, equivalently
$$
 P=\frac{\ell v}{v^3-m},\quad Q=P(t-s),\qquad
 U=P(dt-ds)+\frac{v^2D}{v^3-m}\,d\ell.
$$
Both $Q,U$ are in $E$ with the indicated coefficient types. Consider the relative differential
$$
 \begin{aligned}
 \eta
 &=\big(4PHG+(6QG+P A(s)\dot G)w_0\big)\,dv\\
 &=4\ell G\frac{T_0^3+(1+z)r}{1-mr}\frac{dr}{(F_0)_{T_0}},
 \qquad r=v^{-3},\quad T_0=H/v,\quad
 F_0=T_0^6+rT_0^3+1+Br+Cr^2+Nr^3.
 \end{aligned}                                                       \tag{6}
$$
The two expressions agree by $H=-3(H^3+t/2)w_0$ and $A(s)\dot G/G=-12(z+1)(2z+1)$. It has residue $-4/3$ at $(r,T_0)=(1/m,h/\ell)$ and the rotated residues on its orbit. Its numerator kills the complementary orbit. It is regular at $r=0,\infty$ and has no other poles.

The negative of the Gauss–Manin derivative of (6) is
$$
       \boxed{\quad \Xi=12\left(G\mathcal P(z)U
                      -3\,\mathcal P(z-1/2)Q\,dG\right).\quad}         \tag{7}
$$
Here taking a derivative at fixed $v$ and passing to relative classes computes the connection. One can delete extra points for this purpose. The residues are constant and restriction on the proper part is injective.

To check (7), use
$$
\begin{gathered}
 dP=-\partial_v\left(v^2/(v^3-m)\right)d\ell,\quad
 dH=-w_0\,dt/4,\qquad 4H=(12-21t)w_0-A(t)\dot w_0,\\
 d(A(s)\dot G)=G\,ds+(21s-12)dG.
\end{gathered}
$$
In $-d\eta$ move the $v$ derivative on the two $dP$ terms by parts. The resulting coefficients of $w_0,\dot w_0$ respectively are
$$
 \begin{aligned}
 &G(U-6dQ)+15Q\,dG,\\
 &-6GQ\,dt+\dot G\left(18(t+s-1)Q\,ds-A(s)U\right).
 \end{aligned}
$$
Now $Q\,dt=(t-s)U+Q\,ds-(vQ/\ell)D\,d\ell$. Integrate the last term by parts again, using $dQ+\partial_v(vQ/\ell)d\ell=U$. The $w_0$ coefficient becomes $-5G U+15Q\,dG$. In the remaining $\dot w_0$ coefficient use $6s-A(s)\dot G/G=12(z+1)$ and $18(s-1)-6G/\dot G=-18(2z+1)$. This proves the formula.

For any closed base two-form $\sigma$, the term $\Xi\wedge\sigma$ is a permitted contribution. Indeed $d(\eta\wedge\sigma)$ with the curve differential ordered first gives precisely this class. Equality to (5) in relative cohomology suffices by lifting a relative primitive of the difference times the top base form. This proves exactness in the function field and descends by normalized trace. The [logarithm calculation](cyclic-prym-logarithm.md#the-fixed-sections-and-necessity) and the [fixed-member criterion](cyclic-prym-fixed.md) give the certificate implication.

## Making the two weights closed

Take the two sheets indexed by $i=1,2$ with $z_2=-1-z_1$. Choose any cube root $h_i$ of each $z_i$. For two-forms $\sigma_i$ put
$$
           X=\sum G_i\sigma_i,\qquad Y=\sum z_i G_i\sigma_i .
$$
These changes of variables are invertible. Closedness of both weights is equivalent to
$$
  dX=\frac{2\,ds}{3s(1-s)}\wedge\big(Y+(1-s/2)X\big),\qquad
  dY=-\frac{5\,ds}{12(1-s)}\wedge(2Y+X).                              \tag{8}
$$
This follows from $dG_i/G_i=-ds/(6z_i(2z_i+1))$ and $d(z_iG_i)=(5/2)z_i\,dG_i$. When (8) holds, summing (7) gives
$$
 \begin{aligned}
 \tfrac1{12}\sum_i \Xi_i\wedge\sigma_i&=\mathcal P(0)I+\mathcal Z J_1,\\
 I&=U\wedge X-3Q\,dX,\\
 J_1&=U\wedge Y-\tfrac65 Q\,dY+\tfrac32 Q\,dX .
 \end{aligned}                                                       \tag{9}
$$
The next choice takes $I=0$ and $J_1$ supported only in the desired entry. The matrix $\mathcal P(0)$ will not need inverting.

Use the order $(v^{-2},v,v^4)$ and put
$$
       e=(-n,1+\beta,1)^t,\qquad D_0=\operatorname{diag}(m^2,m,1).
$$
Then
$$
  Q=4\ell D_0 e,\qquad U=4\ell D_0(de+2e\,d\log m).
$$
In (1) write $l=\lambda n_p$, $r_1=\lambda n_q$ and use
$$
 \boxed{\quad X=\ell^2 d\beta\wedge(l\,dp+r_1\,dq),\qquad
           Y=-\frac{\ell^2}{2}d\beta\wedge(l\,dp+2r_1\,dq).\quad}       \tag{10}
$$
For example $X=\ell^2\lambda\,d\beta\wedge dn$. The multiplier condition gives $\partial_q l=\partial_p r_1$. In units of $\ell^2 d\beta\wedge dp\wedge dq$, with $d\log m=-(dp-dq)/(2(p-q))$ and $s=p/(p-q)$, one gets
$$
\begin{array}{c|c}
 dX &(l+r_1)/(3(p-q))\\
 dY &-(l+2r_1)/(6(p-q))+\tfrac12\partial_q l
                    =-5r_1/(12(p-q))\\
 ds\wedge X &(p l+q r_1)/(p-q)^2\\
 ds\wedge Y &-(p l+2q r_1)/(2(p-q)^2).
\end{array}
$$
The second row uses exactly (2). This table proves (8). It also gives
$$
 \begin{aligned}
 2d\log m\wedge X-3dX&=0,\\
 2d\log m\wedge Y-\tfrac65dY+\tfrac32dX&=0.
 \end{aligned}
$$
Since $de\wedge X=0$, equation (9) now has $I=0$ and
$$
 J_1=4\ell D_0\,de\wedge Y
       =-2m^3\lambda n_p n_q\,v^{-2}\,d\beta\wedge dp\wedge dq .
$$
Comparing (9) with (5) proves (3).

## Twenty-seven positions with non-exact weights

Set
$$
      n=g(p,q)=(p-1)^{-1/6}(q-1)^{-1/3},\qquad \lambda=1/\beta.
$$
Thus the potential is $g/\beta$. Substitution gives (2) since $g_p=-g/(6(p-1))$ and $g_q=-g/(3(q-1))$. The equation for $y=1/m$ is
$$
 \begin{aligned}
 p&=4(1+By+Cy^2+Ny^3),& q&=p-y^2,\\
 R(y)&=(Ny^3)^6(p-1)(q-1)^2-1=0 .
 \end{aligned}                                                       \tag{11}
$$
Use the value $g=Ny^3$ at each root. There are 27 distinct ordinary positions. The replay proves the open conditions by specialization at $(2,3,5)$ modulo 1009. On any branch $\beta,p,q$ are independent since they recover $m,n,B,C,N$ algebraically. In particular the computation works at the actual $k$ by the shape Jacobian in the logarithm note.

**The weights are non-exact even over algebraic extensions.** Write $W=z_1/m$, $V=z_2/m$, so $p=4WV$, $q=-(W-V)^2$ and $1/m=-W-V$. Inverting (10) gives
$$
  \sigma_1=\frac{d\beta}{\beta}\wedge \omega,\qquad
  \omega=\frac{1}{2W^{2/3}}
       \left(g_p\,dp+\frac{2W}{W-V}g_q\,dq\right),
$$
using $W^{1/3}=h_1/\ell$. Exchanging $W,V$ gives the second weight. First take the residue at $\beta=0$ over the field of $W,V$ and the displayed radicals. An exact form would give an exact $\omega$. Further algebraic extensions do not affect the conclusion by trace. Hold $W$ fixed over the algebraic closure of $\mathbb C(W)$. In the variable $V$ the resulting form is
$$
 2W^{1/3}(g_p+g_q)dV
      =-\frac{W^{1/3}}3\,g\left(\frac1{p-1}+\frac2{q-1}\right)dV .
$$
A primitive projects under the sixth-root character to $g f(V)$ with $f$ rational. The cover has degree six by the simple factor $p-1$. At the three finite roots of $(p-1)(q-1)$, the logarithmic derivative of $g$ has residues $-1/6,-1/3,-1/3$. Hence any pole of $f$ forces a pole of order at least two in $f'+(g'/g)f$, here or at any other finite point. Therefore $f$ is polynomial. At infinity $g'/g\sim-5/(6V)$ forces degree at most zero. A constant is impossible since the two residues required at the roots of $q-1$ are opposite and nonzero. This proves the claim.

**Summing the outputs.** With $\Omega_0=dB\wedge dC\wedge dN$, the sum of the left sides in (3) for (11) is
$$
                    -\frac{8C-1}{24 B N^2}\,\Omega_0 .               \tag{12}
$$
To compute this, before imposing (11) take $\beta=By$, $n=Ny^3$. Then $d\beta\wedge dn\wedge dp\wedge dq=8y^7\Omega_0\wedge dy$. On a root,
$$
        d\beta\wedge dp\wedge dq=\frac{8y^7(6/n)}{R'(y)}\Omega_0 .
$$
Indeed differentiate $n^6(p-1)(q-1)^2-1$ with respect to $n$ before substitution and with respect to $y$ after substitution. Since $1/((p-1)(q-1))=n^6(q-1)$ on a root, the scalar in (3) becomes
$$
         \frac{8N}{3B}\frac{y^6 (Ny^3)^6 (q-1)}{R'(y)}.
$$
For a simple-root polynomial of degree 27, the sum of $H(y)/R'(y)$ is the coefficient of degree 26 of the remainder of $H$ divided by the leading coefficient of $R$, by interpolation. This gives (12). The direction $\mathcal Z(v^{-2})$ is nonzero by the nonzero normalized target in the logarithm replay and (5).

Formula (12) is a nonzero scalar match for another input. It does not give (3). The replay also compares (12) to the protected density at $(a,b,j)=(1,1,1)$ and $(1,1,2)$. The ratios are different, so constant rescaling alone will not give (3). In particular even non-exact weights with a nonzero sum in proper relative cohomology still leave the base connection and the scalar to deal with.

## Replay and next problem

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_logarithm.py"
python3 -B "$d/cyclic_prym_darboux.py"
~~~

Use Python 3.10 or later with SymPy. The replay checks the differential identities, the two closed weights, the open conditions and the interpolation. The cohomological argument is for review.

Seek (3) with a position depending on the spatial sheets $a,b,j$ over $B,C,N$. One can vary the kernel by replacing $1$ in $g$ by a common algebraic function of $\beta$, superpose kernels, or allow a general $F(\beta,n)$. In (9) it is also possible to let $I$ contribute and use the full pencil. The single choice (10) is a sufficient ansatz.

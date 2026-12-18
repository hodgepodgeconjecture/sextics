# A correspondence of triples and two closed weights

**Construction for review at the protected coefficients.** Three positions suffice with one common two-form, allowing finite extensions and their full traces. Require that the three elliptic images sum to zero and impose one additional interpolation condition on $W$. The correspondence multiplies the physical moment by **96**. For a useful finite subfamily with equal $W$ there are 43 choices up to sheet. The first two weighted sums of the absolute elliptic differentials have particularly simple expressions. The second is a contact form.

This gives a **closed algebraic** two-form with the three moments
$$
                     0,\qquad 0,\qquad
                     \frac{dx\wedge dz\wedge da}{9 Z^2\theta}           \tag{1}
$$
after all embeddings and parity. We can also arrange that the moving class itself survives all seven third-order adjoints and the wave operator after that trace. There is an important limitation. These forms have poles. An exact correction can change the moments of meromorphic forms, leaving the class unchanged. The nonzero class constructed here has a logarithmic representative whose second moment has a genuine pole in the coefficient relative to (1). This particular class lies outside the compact image.

The [protected problem](../../data/cyclic-triple-residual/instance.rec) remains open. For the [compact criterion](cyclic-prym-wave-moment.md) one needs holomorphic input on a smooth proper model. A different route would be to match the whole class in [equation (8)](cyclic-prym-wave.md#the-moving-term). The [replay](cyclic_prym_wave_triples.py) checks the finite calculation. Prepared with OpenAI Codex assistance.

## Moving the triples

Use the proper wave curve $C$ at general $x,z,a$. In the [physical coordinates](cyclic-prym-wave-moment.md#the-field-and-the-moment) set
$$
\begin{aligned}
 k&=5/7,\quad w=z^2-4,\quad D=w-4ak^2,\quad
     Z^3=z,\quad \theta^6=a^4(1+4a)^5D^3,\\
 m&=kx+ak^2 w/D,\qquad L=3z(k+2ak^2(w+2k)x/D),\\
 c&=k^2x^2(1+a(w+4k))/D,\quad n=1+x^6,\quad G=27z^2,\\
 I&=m^2+Lu,\qquad J=2m^3+3mLu+G(u^6+cu^2+n),\\
 \Delta&=(4I^3-J^2)/G,\qquad W^6=\theta^6\Delta,\qquad R=ZW/\theta .
\end{aligned}
$$
Write $p:C\to E$ for the degree twelve elliptic map $(U,V)=(I/R^2,J/R^3)$, where $E$ has equation $V^2=4U^3-27$. Write $\eta=p^*(dU/V)$ and $\nu_j=u^j\eta$ for $j=1,2$. These are regular **absolute** one-forms on the family of proper curves over a base open. They have zero restriction to the infinity sections, and their sums over any $p$-fiber are zero, by the [regularity and trace calculation](cyclic-prym-wave-moment.md#regular-one-forms-on-the-family). We use a finite base extension with the reference scales fixed for evaluation.

Take a position $P$ with $p(P)$ nonconstant. Form triples $P,Q_1,Q_2$ with
$$
             p(P)+p(Q_1)+p(Q_2)=O.                                    \tag{2}
$$
Impose collinearity in the coordinates
$$
                          (u,W-\kappa u^2)                             \tag{3}
$$
for a constant $\kappa$, using the divided determinant below at coincidences. Count ordered solutions with multiplicity, then divide by two for the exchange of $Q_1,Q_2$. We claim
$$
 \frac12\sum_{\rm ordered}
          \big(\nu_j(P)+\nu_j(Q_1)+\nu_j(Q_2)\big)=96\,\nu_j(P).
                                                                         \tag{4}
$$
One can use $\kappa=0$ with the indicated multiplicities. For general $\kappa$ one can require distinct finite $u$ and distinct finite elliptic images, discarding triples whose entire contribution vanishes.

### Proof of (4)

Evaluation of a regular absolute one-form on divisors, with addition and field trace, respects linear equivalence on the proper generic curve. Indeed use the finite map to the projective line defined by a nonconstant function and trace the form. This gives a regular absolute one-form over a base open on the family of projective lines, hence a base one-form. Its values at zero and infinity agree. Evaluation of the trace at a ramified fiber counts the values with multiplicity, as seen in local parameters after splitting. For example for $t=s^e$ with the branch section moved to zero the tangential terms sum to $e$ times their constant terms there. Equivalently specialize the sum along a curve through the given value. This argument does not require the one-form to be closed.

Let $\mathcal L=u^*\mathcal O(2)$, of degree twelve, with sections $1,u,u^2,W$. Take the curve $\Gamma$ of (2) in $C\times C$, with $P$ fixed. It is finite flat of degree twelve over either factor and generically reduced by separability. Use the determinant with rows given by the evaluations of $1,u,W-\kappa u^2$ at the three points. On the ambient product divide out the three diagonals, including the two at $P$. The determinant vanishes along each, so the quotient is a section with divisor class on $\Gamma$
$$
      \mathcal L_1+\mathcal L_2-[Q_1=P]-[Q_2=P]-[Q_1=Q_2] .
$$
The fixed factor at $P$ does not affect the class.

No component of $\Gamma$ is lost. Each component meets $Q_1$ at infinity, where $p(Q_1)$ is a nonzero constant with $U=0$. Then $Q_2$ is finite and $u(Q_2)\ne u(P)$. Indeed equal $u$ would give $p(Q_2)=\xi p(P)$ for a sixth-root automorphism $\xi$, impossible by (2) and nonconstancy of $p(P)$. Here even $\xi=-1$ would force $p(Q_1)=O$. The coefficient $W/u^2$ at infinity has sixth power $-G\theta^6$, so differs from the constant $\kappa$. This gives a nonzero determinant there.

Push the divisor of the section to the first factor. Its class is
$$
   12\mathcal L+p^*\big((\iota_P)_*p_*\mathcal L\big)
       -12[P]-p^*[-2p(P)]-\sum_{2e=-p(P)}p^*[e],
       \qquad \iota_P(e)=-p(P)-e .
$$
For the last term restrict (2) to the diagonal. Multiplication by two has degree four. This calculation gives degree $144+144-12-12-48=216$. In the trace of $\nu_j$ all terms except $-12[P]$ vanish, using the infinity divisor for $\mathcal L$. Symmetry gives the same result for the second factor. Hence the numerator in (4) is $(216-12-12)\nu_j(P)$.

For the genericity assertion, the coefficient of $\kappa$ in the divided determinant is the Vandermonde divided by the three diagonals. Away from infinity its residual zeros require two equal $u$ values at distinct points or ramification of $u$ at a repetition. The latter is impossible at a repetition since the ramification has $p=O$ and $p(P)$ is nonconstant. At two distinct points with the same $u$, a vanishing determinant requires all three to have that $u$, including when the third point is repeated with its tangent. At three equal $u$ the entire weighted sum vanishes by (2). The loci of coincidence of two elliptic images, or of a prescribed constant image, are finite on $\Gamma$ by (2) and finiteness of $p$. Thus a general $\kappa$ avoids those loci except for the harmless equal-$u$ contributions. At infinity we already checked nonvanishing.

### Consequence for a compact construction

The [moment criterion](cyclic-prym-wave-moment.md) is equivalent to a nonzero second moment for **one triple** with a common holomorphic two-form on a smooth projective model of its field, using (2) and (3) and all embeddings and parity. To see necessity start with a successful position. Constant elliptic images give zero. Pull the form to the triple fields and use (4). Everything commutes with taking the sum over the original data. A change of reference scales gives a common elliptic automorphism, and parity preserves the conditions. At least one triple contributes. Conversely each term is a permitted contribution, with proper trace if using extra data. This argument does not require holomorphic choices on a universal parameter space of triples.

## Forty-three triples with a common sheet value

Now specialize the interpolation condition further to **equal $W$**. This subfamily is a candidate, with no claim of equivalence to the general triple test. Put $H=R^6=z^2\Delta$. Since the three $u$ are distinct and finite, the three $U$ are distinct. Equation (2) gives a line $V=sU+t$, or
$$
       J=gI+h=gLu+b,\qquad b=h+gm^2,\quad s=g/R,\quad t=h/R^3 .
$$
All three $u$ are roots of the same monic cubic
$$
 \frac{4I^3-(gLu+b)^2-27H}{4L^3}=u^3+A u^2+B u+d,
 \quad A=\frac{12m^2-g^2}{4L},\quad B=\frac{6m^4-gb}{2L^2}.
$$
Use $H=(4m^6-b^2-4L^3d)/27$. Division of $J-gLu-b$ by the cubic gives the three equations for $g,b,d$,
$$
 \begin{aligned}
  0&=A^4-3A^2 B+B^2+2Ad+c,\\
  0&=A^3B-A^2 d-2AB^2+2Bd+j,\qquad j=(3m-g)L/G,\\
  0&=(A^3-2AB+d)d+n+(2m^3-b)/G .                                     \tag{5}
 \end{aligned}
$$

For clarity we give the elimination. We may take $A\ne0$. Otherwise $g^2=12m^2$, $B^2=-c$, $d=-j/(2B)$. At $x=\infty$ with $z,a$ general this gives $g,B,d=O(x)$ and $b=O(x^3)$, impossible in the last equation. Eliminate $d$ by the first equation, use $y=A^2-2B$, $l=L^2/G$, $N=g(n+2m^3/G)-6m^4/G$. Then take
$$
 \begin{aligned}
 P&=y^3+(3A^4+4c)y+8Aj,\\
 Q&=g\big((A^4-4c)^2-8Ajy+(4c-21A^4)y^2\big)+64A^2(N+l(A^2-y)).
 \end{aligned}
$$
The second equation times $8A$ gives $P$ and the third times $64gA^2$ gives $Q+gyP$. The resultant in $y$ divided by $4096A^4$ has degree 43 in $g$. Indeed the raw resultant has lowest $A$ power four, and with $A,g,j,N$ of weights $2,1,1,1$ its top part is $4096 A^{24}g^3$. Write $P=y^3+P_1 y+P_0$, $Q=Q_2 y^2+Q_1 y+Q_0$. The replay uses
$$
 \begin{aligned}
    r_1&=Q_1^2-Q_2 Q_0+P_1 Q_2^2,\qquad r_0=Q_1Q_0+P_0 Q_2^2,\\
    Q_2^2\operatorname{Res}_y(P,Q)&=Q_2 r_0^2-Q_1 r_0 r_1+Q_0 r_1^2 .
 \end{aligned}
$$
These follow by reduction of $Q_2^2 P$ modulo $Q$, leaving $r_1 y+r_0$.

At $(x,z,a)=(89,3,1)$ modulo 1009 the degree-43 polynomial is irreducible. At all test points the inverse steps $y=-r_0/r_1$, $b=(6m^4-2L^2B)/g$ and the recovery of $d$ work on the entire algebra. The cubic discriminant, $H$, $Q_2$ and $A$ are units. This proves the count over the generic base and irreducibility over $\mathbb Q(x,z,a)$, by monic normalization over the local ring at the test point. Hence each nonvanishing rational over this field verified at any one unramified choice with unit denominators holds at all 43 generic choices, including after extending constants.

## The weighted differential

Set $q=d\log R=\tfrac16 d\log H$, $\rho=d\log W=q+d\log\theta-d\log Z$. In these expressions and below $d$ before a function denotes the absolute differential. Put
$$
 \begin{aligned}
 S&=dg-gq,\qquad T=dh-3h q,\qquad \xi=g^2/4-2m^2,\\
 M_1&=S/(2L),\qquad M_2=(T+\xi S)/(2L^2).
 \end{aligned}
$$
For each triple the sums are
$$
                   \sum_i \eta_i=0,\qquad
             \sum_i u_i^j\eta_i = R M_j,\qquad j=1,2 .                  \tag{6}
$$
Indeed for $f=4U^3-27-(sU+t)^2$ we have $\eta_i=2(U_i\,ds+dt)/f'(U_i)$. Use $u_i=(R^2 U_i-m^2)/L$ and interpolation. In particular $M_2$ is proportional to the contact expression $d(t+s^3/12)-2(m/R)^2\,ds$. The proportionality factor is $R^3/(2L^2)$.

Use $\Omega=dx\wedge dz\wedge da$. The replay gives
$$
                     M_2\wedge dM_2=143\,\Omega
$$
at $x=2,z=3,a=1,g=739$ modulo 1009. Thus this is nonzero generically. Writing the coefficient as $C_*$ in the field, the **exact** input
$$
                d\left(\frac{M_2}{9z C_* W}\right)
$$
already gives the last term of (1) on each triple. This uses $M_2\wedge M_2=0$ to drop all derivatives of the multiplier. We next keep the first weighted sum at zero as well.

### Correcting both moments

Let brackets denote the normalized trace from the algebra of 43 choices of $(g,b,d)$. For a one-form $v$ there use $\sigma=d(v/W)$. Then the $j$th weighted trace is
$$
       \frac Z\theta
       \left(\left\langle N_j\wedge v\right\rangle
                     - d\left\langle M_j\wedge v\right\rangle\right),
      \qquad N_j=dM_j+\rho\wedge M_j .                                  \tag{7}
$$
This follows from (6) and $R/W=Z/\theta$. In particular all sheet choices give identical answers. Direct differentiation gives
$$
 \begin{aligned}
 N_1&=(q-d\log L+\rho)\wedge M_1,\\
 N_2&=(3q-2d\log L+\rho)\wedge M_2-(4m/L)(dm-mq)\wedge M_1 .
 \end{aligned}
$$
There are eight independent scalar entries in the linear map of $v$ to the two averaged two-forms and the two averaged three-forms inside (7). The replay obtains rank eight using just the four rational roots at $(x,z,a)=(35,3,1)$ modulo 1009. These roots give direct factors of the étale algebra in the test. Trace is nondegenerate and the normalization is a unit. Thus we can prescribe both moment coefficients over $\mathbb C(x,z,a)$, by setting the two-forms to zero and prescribing the three-forms. In particular take $0$ and $\Omega/(9z)$.

For parity take $u,z$ to $-u,-z$. Then $L,A,d$ change sign, $g,b,B,H$ are unchanged. The constraints with these prescribed values respect the involution, with $M_1$ odd and $M_2$ even and $\Omega/z$ even. One may simply average the weight with its parity transform. Evaluation uses common reference scales as in (6), since $R=ZW/\theta$ for the positions returned to the original base. Thus (1) holds with summation over three positions, averaging over the 43 choices, the six sheets and parity. All exact corrections give zero moving class modulo the adjoints by the [connection product rule](cyclic-prym-wave-wedge.md#replacing-connection-derivatives-by-moving-terms).

## A nonzero class after the full trace

Use the global logarithmic two-form
$$
             \sigma_0=-\frac{\rho}{W(1-66/W^6)}
                                  \wedge\frac{dz}{z}.                  \tag{8}
$$
The rational one-form in $W$ has only simple poles at $W^6=66$. Resolve the two maps to projective lines and the polar divisor to get a logarithmic form. Its second weighted sum, after the sheet, triple and parity operations, is
$$
     -\frac Z\theta\left\langle
             \frac{M_2\wedge\rho\wedge dz}{z(1-66/W^6)}
                                           \right\rangle .              \tag{9}
$$
Here $W^6=H\theta^6/z^2$ belongs to the degree-43 algebra. The expression is already compatible with parity.

The coefficient relative to $Z\Omega/\theta$ has a pole. At $x=2,z=3,a=1$ modulo 1009 exactly one root $g=739$ has $W^6=66$, by a polynomial gcd. On it the coefficient of $M_2\wedge\rho\wedge dz$ in $\Omega$ is 530. This proves the pole in characteristic zero. In detail the finite algebra can be taken étale near this test, with all the displayed units. The differential of $W^6$ on the indicated sheet is nonzero. Hence the equation $W^6=66$ there is smooth over the localized integers near the test, and the indicated open of it meets characteristic zero. Equivalently lift the simple solution allowing a base coordinate to move. At the lift the other 42 terms stay regular, by étaleness and the gcd test. Neither the sheet average nor the parity average cancels this simple pole.

For logarithmic inputs the moment (9) vanishes if the class is zero modulo the wave operator and all seven third-order adjoints. More generally equality there to the image of a compact class requires equality of moments. To see this, take the difference of the two cohomology classes over a smooth affine base open with the sections separated. The logarithmic input is in $F^2$ and its Gysin image is in $F^3$. The [relative localization argument](cyclic-prym-wave-log.md#proof-of-necessity) identifies its proper projected class with the moving term on this open, shrinking and passing to a finite extension as needed. Equality modulo adjoints therefore leaves at most the elliptic pullback in degree four in this character. The [Dolbeault factorization](cyclic-prym-wave-moment.md#why-the-tests-factor-through-the-compact-wave-image) applies unchanged. It uses $F^3$ on the open, restriction of logarithmic forms and zero relative elliptic trace of $u^2\eta$. The resulting pairing on the open is (9) by the projection formula. Compact classes give only constant coefficients relative to (1). Thus (9) proves nonvanishing after the full trace, and also rules out compact origin for this particular class.

Finally add an exact $d(v/W)$ to (8), using (7) to compensate both its moments and prescribe (1). This gives **simultaneously** a nonzero class and precisely the desired three moments, with closed meromorphic input. The adjusted form no longer has the global logarithmic property. Otherwise the same argument applied to the difference with (8) would contradict the pole calculation. This explains why the conclusion falls short of a protected certificate.

The freedom in (7) suggests a further construction question. Which of the remaining absolute tests can be adjusted in the same family, and which derivatives are forced once the class is fixed? For a compact approach one can move the common horizontal line to (3) and seek a global two-form before introducing meromorphic corrections.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_triples.py
~~~

Use Python 3.10 or later with SymPy and python-flint 0.9. The replay checks the polynomial reductions and interpolation, the étale specializations, implicit derivatives, contact and pole coefficients and rank eight. The correspondence, trace and Hodge arguments are for mathematical review.

# The common origin at the six shared junctions

The [previous checkpoint](norm-shared-junction.md) left three components meeting at the origin of its first weighted chart. A further extraction produces a rational curve. The four local sheets of the genus-ten quartic attach in two pairs, one pair on this rational curve and the other on the earlier elliptic curve. The new rational curve also connects to both branches of the first rational component and to the d-axis quotient. These calculations apply for every root $r^6=-1$ and every $v^3=1$.

The [exact driver](norm_junction_origin.py) uses the protected polynomial through the hash-checked incidence module. It divides all seven coefficients before taking the initial fiber. The local arguments below are over the complex numbers. Run from the repository root:

```sh
python research/cyclic-triple-residual/norm_shared_junction.py
python research/cyclic-triple-residual/norm_junction_origin.py
```

## The new rational component

Write $p_1,q_1,d_1$ for the variables in the first chart of the previous note. Keep $b_S=t$, $x=S$, $y=T$, and substitute
$$
 p_1=t^3P,\quad d_1=t^3D,\quad q_1=t^6Q.
$$
In original coordinates the exponents of $X_S,X_T,a_T,b_T,u_{SS},u_{ST},u_{TT}-v$ are $(5,11,12,7,30,36,42)$. The seven incidence orders are $(0,12,18,24,30,36,42)$. Five equations determine $r$ locally, the coefficient of $a_T$, and the three norm parameters by unit derivatives. The two residual initial equations are
$$
21D^2/r+r^2DQ+2P^2D+2PQ=0,\qquad
28D^3/r+P^2D^2+4PDQ+Q^2=0.
$$
Where $PD\ne0$, set $z=Q/(PD)$, $f=z^2+4z+1$, $g=5-4z-3z^2$. The second equation gives $D=-rP^2f/28$. The first then gives
$$
P=\frac{7g}{r^3zf},\qquad Q=zPD.
$$
All divisions are by units on this open set. The parameter and its inverse identify a smooth rational curve. At $z=\infty$, $P=0$ and $D,Q$ are units. The residual Jacobian in $(D,Q)$ is invertible there. Directly at $P=0,D\ne0$, the residual equations determine this single point. The other reduced locus in the affine initial chart has $D=Q=0$.

| Parameter on the compact rational curve | Attachment |
| --- | --- |
| Two roots of $g$ | Two sheets of the genus-ten quartic |
| Two roots of $f$ | The first rational curve at $\lambda=-4-2/z=\pm\sqrt{12}$ |
| $z=0$ | The $d_1=0$ end of the old d-axis quotient |
| $z=\infty$ | An ordinary point of this chart |

The exchange cubic over the contracted center is the smooth fixed $E_0$ from the previous checkpoint. The new component therefore has exchange surface birational to $\mathbf P^1\times E_0$, with $p_g=0$.

## The four genus-ten sheets

Use two charts with independent parameters $(t,s)$. In both, the seven original coordinates listed above have extra $s$-powers $(1,3,2,2,8,10,12)$ and leading variables $(1,q,h,d,U,M,N)$. The extra equation powers are $(0,2,4,6,8,10,12)$. At $s=0$ both maps give the exact genus-ten family with $r^6+1+t^6=0$. The two choices for the $t$-powers are as follows.

| Sheet chart | Seven $t$-powers | Coordinate $s$ |
| --- | --- | --- |
| Elliptic | $(2,8,6,7,24,30,36)$ | $p_1$ |
| Central rational | $(5,11,12,7,30,36,42)$ | $P$ |

In the elliptic chart, solving for $h,q$ at $(0,0)$ and putting $d=r\delta$ gives
$$
169344\delta^2-15120\delta+1525=0.
$$
Its roots are simple. The old normalized coordinate at these two roots is
$W=(-338688\delta+15120)/(1680\sqrt 3)$, so $W^2=-95$ and the two signs each occur once. In the central rational chart the residual is a unit times
$$
d^2(441d^2+28rd-8r^2).
$$
The two nonzero roots are simple. Their values of $z=q/d$ are precisely the roots of $g$. In both charts the other five normal variables have unit pivots, and the equation determining $q$ has derivative $2kr$. The implicit function theorem therefore supplies four smooth surface germs with coordinates $(t,s)$. In each one the two indicated boundary curves meet transversely. The exchange family is smooth near these fibers.

The four sheets are genuinely distinct. Along the genus-ten divisor their leading $b_T/X_S^2$ values have orders $+3$ and $-3$ in $t$ in the two respective charts. Within each pair the two leading coefficients differ. The earlier [quartic normalization](norm-new-family-normalizations.md) has degree four on the punctured base near this endpoint. These four unramified germs exhaust its sheets there.

For the double root $d=0$ in the central rational chart, keep $P=s$ finite. After eliminating $q$, the residual at $t=0$ has quadratic coefficient $-2$ after division by $kr$, for every $s$. The elliptic chart supplies two analytic lifts by setting its parameter $s_{\rm ell}=t^3s$. In central sheet coordinates these have $d=t^6d_{\rm ell}$ and $q=t^6q_{\rm ell}$. The other coordinates follow from their displayed powers. The two lifts differ for generic $t$. Weierstrass preparation gives degree two, so both branches are accounted for. At $P=D=Q=0$ the secondary weights $(1,2,3)$ on $(P,D,Q)$ give initial forms $21D^2/r$ and $28D^3/r+Q^2$ when $P=0$. They have no common projective point. This checks the complementary directions for that secondary chart.

## Overlaps with the two older rational components

For the first rational component take $s=p_1$, $d_1=s d$, $q_1=s^2q$ and $t^3=se$. In original coordinates the $s$-powers are $(1,2,2,1,5,6,6)$ multiplying the first chart's $t$-powers. Exact division uses the relation $t^3=se$. At $t=s=e=0$, away from $d=0$, set $z=q/d$. The two equations become
$$
r^2dz+2+2z=0,\qquad f(z)=0.
$$
Both normal derivatives are units at both roots. In particular the same two points that the old parameter calls $\lambda=\pm\sqrt{12}$ occur here. After the normal variables are eliminated the base germ is $t^3=se$ at each point. This is the $A_2$ surface, introducing a chain of two rational curves at each intersection.

The same chart also contains the double point $d=q=0$ at that corner. The equation for $q$ has a unit derivative, and the remaining quadratic has leading coefficient $-2$ after division by $kr$. The two elliptic lifts here have $d=t^3s d_{\rm ell}$ and $q=t^3s q_{\rm ell}$ with $s_{\rm ell}=s$. They give both branches over $t^3=se$ by the same degree-two argument. Their modifications factor through the smooth elliptic sheet charts. Resolving these modifications only introduces rational curves.

For the d-axis use $n=d_1$, $m=p_1/d_1$, $q_1=n^2 q'$ and $t^3=ne'$. At the origin the derivative of the two residual equations in $(q',e')$ has determinant $28k^2r^3$. Use $q'=m^2q$ and $e'=m^2e$. Dividing the full coefficients gives the two corner equations
$$
21e+r^3q+2r=0,\qquad 28e+r=0.
$$
The other five normal derivatives are units. Solving before or after scaling gives the same branch by uniqueness in the unscaled equations (equivalently reduce monomials by $t^3=ne'$ before substitution). In particular $e=-r/28$ at the corner and $q/e=35/r^3$, matching the single old d-axis quotient. The exact germ is analytically $t^3=m^2 n'$ after replacing $n$ by $n'=ne(t,m,n)$, a unit change of variable. Its normalization is the quotient of the $(a,b)$ plane by the diagonal $\mu_3$ action, via $m=a^3,n'=b^3,t=a^2b$. Indeed the invariant ring is finite over this monomial subring, normal, and has the same fraction field since $ab^2=t^2/m$. Its resolution introduces one rational curve with self-intersection $-3$. The two quotient types and their resolutions are the classical Hirzebruch–Jung calculation. [Miles Reid, *Surface cyclic quotient singularities and Hirzebruch–Jung resolutions*](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/reid.pdf)

## Orders and remaining work

These are minimum lower bounds on the orders of the existing 72 forms. The two rows for the $A_2$ chain use $\operatorname{ord}(s)=1,2$ respectively, with $\operatorname{ord}(t)=1$. On the diagonal quotient ray the orders of $t,m,n'$ are all one. The driver rechecks the generic normal derivatives and evaluates the original polynomial numerators.

| Divisor | First 18 | Second 18 | K3 18 | Coordinate 18 |
| --- | ---: | ---: | ---: | ---: |
| Central rational component | 35 | 34 | 32 | 17 |
| First rational overlap, first resolution curve | 25 | 24 | 24 | 11 |
| First rational overlap, second resolution curve | 30 | 29 | 28 | 14 |
| d-axis quotient resolution curve | 26 | 26 | 27 | 15 |

On the elliptic sheet charts the original $t$- and $s$-orders are bounded below by the prior elliptic and genus-ten orders. The unit normal Jacobian at each of the two corner roots makes those bounds valid jointly there. Pullback to a resolution of a modification of this smooth chart preserves regularity. All the rational curves above the center carry the same limiting exchange fiber, so their exchange surfaces add no holomorphic two-forms.

The remaining shared-junction ledger still includes the first rational curve at $\lambda=-2\pm2\sqrt2$, the old elliptic points at $9p_1^2=8$ with $\delta=\infty$, and the points in the complementary $b_S=0$ charts. First match the $9p_1^2=8$ points to those two rational parameters by transition maps. Then audit the weighted-projective points outside the original affine chart. The five- and three-dimensional intrinsic character blocks still need a global extension and an exact image calculation for $A=X_0^3Y_0^3$. The [roadmap](ROADMAP_2026-12-02.md) also calls for a global exhaustiveness test and a source-sensitive positive construction.

Prepared with OpenAI Codex assistance for `hodgepodgeconjecture`.

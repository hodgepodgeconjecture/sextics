# An osculating quadratic gives 24 moving poles

**Construction for review.** Take the [wave cubic](cyclic-prym-wave-system.md#slots-and-rules). Approximate a root at infinity through second order. The remainder is another cubic. Comparing the two elliptic maps gives an explicit **sum of 24 moving terms**. Its numerator uses only first coefficient variations of weight at most five. With all three choices of root the contributions span the entire space of those variations modulo the form and its first shape derivatives.

For a fixed choice of root, **every nonzero logarithmic residue two-form** gives a nonzero contribution modulo the wave operator and all seven third-order adjoints, before the prescribed trace. This includes every nonzero holomorphic two-form on any smooth projective base cover. This uses the [logarithmic test](cyclic-prym-wave-log.md). We give the field and twist for attempting the protected trace below. I have no holomorphic input giving a nonzero traced output yet. The [replay](cyclic_prym_wave_osculation.py) checks the differential identities and, independently, the full sums from the moving formula over a finite field. Prepared with OpenAI Codex assistance.

## Two cubics

Use $t$ for the wave fiber coordinate. Set
$$
  Q(R,t)=-R^3+AR^2+BtR+t^6+Ct^2+1,\qquad
  p=\operatorname{disc}_R Q,\qquad Y^6=p,\qquad W=1/Y .
$$
Write $g=\xi t^2+A/3$ with $\xi^3=1$. In $1/t$ this matches a root of $t^{-6}Q(t^2 R,t)$ through its quadratic coefficient, after dividing $g$ by $t^2$. Thus
$$
 \begin{aligned}
 Q(g+R,t)&=S+LR+MR^2+NR^3,\\
 S&=B\xi t^3+(A^2\xi/3+C)t^2+ABt/3+1+2A^3/27,\\
 L&=-3\xi^2t^4+Bt+A^2/3,\qquad M=-3\xi t^2,\qquad N=-1 .
 \end{aligned}                                                        \tag{1}
$$
Let $\Delta=\operatorname{disc}_t S$ and $Y_S^6=\Delta$. Form two pairs of covariants, with primes denoting $t$ derivatives,
$$
 \begin{aligned}
 I&=L^2-3MS,\qquad J=2L^3-9LMS+27NS^2,\\
 H&=(S')^2-3SS''/2,\qquad K=2S'H-3SH',\\
 4I^3-J^2&=27p S^2,\qquad 4H^3-K^2=27\Delta S^2 .
 \end{aligned}
$$
The 24 positions $\lambda$ are the roots of
$$
                 F=\Delta I^3-p H^3 .                                 \tag{2}
$$
Define $U$ by
$$
 162 S^2 U=IHK(2IJ'-3I'J)+27S I^2J\Delta-54S L F .
$$
It is a polynomial of degree at most 22, as proved below. Use the sheet
$$
                Y_\lambda=6Y_S U(\lambda)/F'(\lambda) .                 \tag{3}
$$
In particular all the moving poles are specified over a single sixth-root field with a finite algebra of rank 24.

## The resulting first variations

For each $X=\partial_A,\partial_B,\partial_C$ solve for $r=r_0+r_1t+r_2t^2$ and $e=e_0+r_2t$ by
$$
         XS+r S'=3eS,\qquad \delta f=Xf+r f'-3e f .
$$
The four by four determinant is $\pm 3\Delta$. In the shifted variable of (1) put
$$
             G_X=\delta L+(\delta M)R+(\delta N)R^2 .
$$
Give $R,t$ weights two and one. The weight of $G_X$ is at most five, also after undoing the shift. Denote the first variation of $W\,dt$ in the direction $G$ of the **shifted** cubic by $T(G)$. Thus
$$
 T(G)=\left[-\frac{[\epsilon]\operatorname{disc}_R(Q(g+R,t)+\epsilon G)}
                           {6p}\frac{dt}{Y}\right].
$$
All these classes have zero elliptic trace by the [coefficient argument](cyclic-prym-wave-system.md#slots-and-rules). Then the identity for relative classes, with the full motion of every root, is
$$
 \boxed{\displaystyle
     \sum_{F(\lambda)=0}\nabla_X
                     \left[\frac{Y_\lambda\,dt}{(t-\lambda)Y}\right]
                      =6Y_S\, T(G_X) .}                               \tag{4}
$$
Both sides are proper. For a closed base two-form $\sigma$ take the wedge with it after restoring the base differentials. This gives an exact form on the field and calculates its moving contribution in the proper connection system. In particular one may use (4) before taking scalar adjoints. It is important to keep the full $T(G_X)$.

## An elliptic primitive

On $E:V^2=4U_E^3-27$ use $\eta=dU_E/V$ and $\nu=U_E\eta$. Take two points $P,T_0$ of $E$ with coordinates
$$
 (x,y)=\left(\frac{I}{S^{2/3}Y^2},\frac{J}{S Y^3}\right),\qquad
 (u,v)=\left(\frac{H}{S^{2/3}Y_S^2},\frac{K}{S Y_S^3}\right).
$$
Use the same cube root of $S$ in both. The rational differential
$$
       \Psi=\frac{xuv\,\eta_P-x^2 y\,\eta_{T_0}}{2(x^3-u^3)}
             \qquad\text{satisfies}\qquad
       d\Psi=-\nu_P\wedge\eta_{T_0}.                                   \tag{5}
$$
This follows by differentiation on the two elliptic curves. The pole condition is equality of the cubes of the two first coordinates. The construction uses the two opposite elliptic differential classes as in the [product test](cyclic-prym-wave-lines.md#the-seven-equations).

For the calculation fix one of the three directions $X$, write $ds$ for its coordinate differential and keep the other two coordinates constant. Put $\omega=dt-r\,ds$. The equation for $S$ gives
$$
   X\log Y_S=2e-r',\quad (X+r\partial_t)H=(6e-2r')H,
             \qquad \eta_{T_0}=-Y_S\omega/(3S^{2/3}) .
$$
The first two identities are binary cubic transformation rules, checked directly in the replay. They give the last by differentiation along $X+r\partial_t$ and $\partial_t$. Set
$$
                \Lambda=\Psi-\frac{Y_S W L}{3 S}\omega .
$$
For a polynomial in the four coefficients $(S,L,M,N)$ let $\delta$ now act by the chain rule on these coefficients, with the four velocities defined above, including $\delta S=0$. Then
$$
 \frac{3\,d\Lambda}{Y_S W\, ds\wedge dt}
     =\frac{I}{S J}\left(\delta I-\frac I3\frac{\delta p}p\right)
                   -\frac1S\left(\delta L-\frac L6\frac{\delta p}p\right).
                                                                         \tag{6}
$$
Indeed along $X+r\partial_t$ the ordinary derivatives of $I,p$ exceed the chain-rule velocities by $6eI,12ep$ respectively. In differentiating the second term of $\Lambda$ one also uses $d\omega=r'\,ds\wedge dt$. These scalar terms give (6). The three coefficients of $\delta L,\delta M,\delta N$ there are exactly
$$
                 -\frac1{2p}(p_S,p_L,p_M),
$$
taking partial derivatives of the shifted cubic discriminant in independent coefficients. This is a polynomial check after clearing denominators. Hence $d\Lambda$ has coefficient $Y_S$ times the differential representing $T(G_X)$.

### The poles and their residues

At fixed base the formula simplifies to
$$
                       \Lambda_{\rm rel}=Y_S W\,\frac U F\,dt .         \tag{7}
$$
For example eliminate $p'$ using $4I^3-J^2=27p S^2$ to get
$$
 \frac{p I'-2IpS'/(3S)-Ip'/3}{J}=\frac{2IJ'-3I'J}{81 S^2}.
$$
The polynomial $F$ has degree 24, is squarefree and avoids the zeros of $p S I J H K$ by specialization. At a zero of $S$, use the left side of the last display to see at most a simple pole in $U/F$. There $I=L^2,J=2L^3,H=(S')^2,K=2(S')^3$. The coefficient of $1/S$ from $\Psi/(Y_S W\,dt)$ is $L/3$, canceled by the correction. At infinity the first term of $U/F$ from $IHK(2IJ'-3I'J)$ is $O(t^{-4})$ by the same left side, whose numerator has order of growth at most $19$ and whose denominator has degree $12$. In the next term replacing $F$ by $\Delta I^3$ gives $J/(6S I)$ with relative error $O(t^{-6})$. Subtracting $L/(3S)$ gives $(-3LM+27NS)/(6I)=O(t^{-2})$. This proves the asserted polynomial and degree bound. At a finite root of $p$ the factor $W\,dt$ is regular on the curve.

At a root of $F$ one has $x=\rho u,\ y=\epsilon v$ with $\rho^3=1,\epsilon^2=1$. On the auxiliary cover the zero of $x-\rho u$ is simple. The numerator in (5) restricts there in the cotangent space to $\rho\epsilon u^2\,d(x-\rho u)$. Thus the residue is $\epsilon/(6\rho)$. In particular (7) gives $Y_\lambda^6=p(\lambda)$ for the choice (3), which makes the residue $1/6$. Partial fractions of $U/F$ now give exactly the sum on the left of (4) before differentiation, divided by six. The same relative form (7) works for all three directions. Taking its connection via (6) proves (4).

## Rank and the full adjoints

The [proper relative basis](cyclic-prym-wave.md#the-ten-relative-classes) uses three exact columns at order one. At $(A,B,C)=(1,2,3)$ modulo $1009$ these and the four columns for $\phi,\nabla_A\phi,\nabla_B\phi,\nabla_C\phi$ have rank seven. For each root $\xi=1,374,634$ separately, adjoining the three columns of (4) gives rank ten. Every position has nonzero velocity in each coordinate at this test.

Consequently for a fixed choice of $\xi$ the map from two-forms $\sigma$ to the coefficients modulo the four displayed classes has rank three over the field. By the [logarithmic test](cyclic-prym-wave-log.md), the scalar of (4) wedged with **any nonzero global logarithmic two-form** on any finite base cover is nonzero in $K/\mathcal I$. This conclusion is before trace. For instance one may take $d\log A\wedge d\log B$.

Using the three choices together gives rank eleven with the seven initial columns. This is the full space through weight five. Indeed the [order-one basis](cyclic-prym-wave-system.md#slots-and-rules) has nine entries, only $T^1_{14}$ of weight six. The rules reduce all coefficients through weight five without it. More explicitly eliminate $R^2t^j$ for $j=0,1$ by translation in $R$, eliminate $t^5$ by $Q_t$, and remove $t$ by the projective rule. The form itself is in this span by the Euler rule. Thus the quotient of the weight-five space by the four displayed classes has dimension four. This space includes all the [compact coefficient variations](cyclic-prym-wave-targets.md#the-26-right-sides).

## The prescribed trace

Undo the normalizations and use $x,z,a,w,D,h$ as in [the actual wave cover](cyclic-prym-wave-descent.md#the-space-and-the-trace). In this paragraph put $Z^3=z$, $\theta^6=hD^3$ and write the cubic before shape normalization as
$$
      q=-zR^3+m R^2+b tR+t^6+c t^2+1+x^6 .
$$
Thus $m,b,c$ are the three $c_i$ in [the wave normalization](cyclic-prym-wave.md#normalization), $t$ now the original fiber coordinate. With $g=t^2/Z+m/(3z)$ the second cubic is
$$
 S_*=(b/Z)t^3+(c+m^2/(3Z^4))t^2+(bm/(3z))t+1+x^6+2m^3/(27z^2).
$$
The calculation of (4) applies to these coefficients too, using $Y_*^6=\operatorname{disc} S_*$ and $Y^6=\operatorname{disc}_R q$. In particular it allows a variable $N$. The actual cover variable is $\theta Y$. The choice of its sheet in (3) therefore involves just the single root
$$
                Z_*^6=hD^3\operatorname{disc} S_* .                     \tag{8}
$$
One can seek a holomorphic two-form on this base over $x,Z,a$, in the character of $1/Z_*$. Indeed the sheet coefficient is linear in $Z_*$ in the actual cover coordinate, so summing conjugates retains this character. Equivalently use the full finite algebra if it splits. Pull the form to the 24 positions and take their sum, then sum over $Z$ and apply the parity operation. Proper trace of a holomorphic form to the point field is holomorphic. A nonzero result by the logarithmic test after all these operations would meet the compact criterion. The rank before trace does not ensure that the sum survives. One can also vary the point of osculation by a projective change of the fiber coordinate before (1).

## Independent check of the sum

The replay checks (5), (6)'s coefficient identity and the covariant velocities in characteristic zero. For the ranks it computes (4) twice. The second calculation works directly in the 24-dimensional algebra of (2). At its tautological root $\lambda$ use $\dot\lambda=-XF/F'$ and $\ell=(Xp+\dot\lambda p')/p$ evaluated there. Sum
$$
  \frac{U(\lambda)}{F'(\lambda)}
        \frac{\ell\, p(t)-(Xp)(t)-\dot\lambda\,p'(t)}{t-\lambda}
$$
by algebra trace. This is the original moving formula after removal of $Y_S$, with common differential $dt/(pY)$. The trace of $b$ is the coefficient of degree 23 of $b f'\bmod f$ for the monic associate $f$ of $F$, by interpolation. The difference from the right side of (4) lies in the three exact columns in all nine checks. The modular ranks lift by nonvanishing with the simple cube roots. The geometric assertions require mathematical review.

~~~sh
d=research/cyclic-triple-residual
for t in wave wave_system wave_poles wave_osculation; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

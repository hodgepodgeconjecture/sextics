# Simple poles on the whole plane in the full wave equation

**Equivalent construction for review over $\mathbb C$ at the fixed member.** One can use a single squarefree polynomial on the $(u,x)$ plane, with coefficients rational in the other two spatial variables $z,a$. Two divisibilities and one divergence equation suffice. Conversely, if [equation (8)](cyclic-prym-wave.md#the-moving-term) holds with unrestricted moving points and all seven third-order adjoints, there are such plane data, **with the same polynomial for the 26 compact targets**. The denominator can avoid any finite list of plane factors. For a starting support of degree $d$ on the sextic we give a plane degree bound of $10800d$.

The [local construction](cyclic-prym-wave-evolution.md) solves the divisibilities for an open family of single curves of degree 17. It solves the divergence equation as well over a spatial completion, by varying the curve. I have no algebraic solution of the three equations together over the required field. The [protected instance](../../data/cyclic-triple-residual/instance.rec) remains open. Prepared with OpenAI Codex assistance.

## Plane calculation

Use the [transport normalization](cyclic-prym-wave-transport.md#where-to-place-the-poles). Put $k=5/7$, $w=z^2-4$, $D=w-4ak^2$ and
$$
\begin{aligned}
 m&=kx+ak^2w/D,\quad b=k+2ak^2(w+2k)x/D,\quad
 c=k^2(1+a(w+4k))x^2/D,\\
 q(R)&=-zR^3+mR^2+buR+u^6+x^6+1+cu^2,\\
 I&=m^2+3zbu,\qquad J=2m^3+9zmbu+27z^2(u^6+x^6+1+cu^2),\\
 P&=4I^3-J^2=27z^2\operatorname{disc}_R q,\qquad
 Q=a^4(1+4a)^5D^3/(27z^2),\qquad W^6=QP .
\end{aligned}
$$
For each [label $N$ in (1)](cyclic-prym-wave-targets.md#the-26-right-sides) vary $q$ by $\dot Q_N/D$ from that table. Keep $Q$ in the present notation fixed. Take
$$
               A_0=\dot I,\quad B_0=\dot J,\qquad
               S=12I^2 A_0-2J B_0=\dot P.
$$
The degrees in $u,x$ of $A_0,B_0$ are at most $3,5$ respectively. For example use the single variation $Ru^3$, giving $A_0=3zu^3$, $B_0=3mA_0$. The [nine-term combination](cyclic-prym-wave-targets.md#locating-the-prescribed-scalar) gives $-M/25$ after proper reduction.

Use polynomials over $\mathbb C(z,a)$. The subscripts on a vector $V$ are components in order $u,x,z,a$. Differentiate in **all four** variables, including the coefficients. Take squarefree $H$ of total plane degree $n$, coprime to $P$. Require
$$
 \begin{aligned}
 V_u&=u r+f,\quad V_x=x r+g,\quad r\ \text{homogeneous of degree } n,
             &&\deg f,\deg g\le n,\\
 &&& \deg V_z,\deg V_a\le n-1 .
 \end{aligned}                                                        \tag{1}
$$
Here $r$ can be zero. Seek polynomials $K,L$ with
$$
 \boxed{\begin{aligned}
                VP&=HS+KP,\qquad VH=LH,\\
       \delta V&=L+K/6,\qquad
       \delta V=\operatorname{div}V-(VQ)/(6Q).
 \end{aligned}}                                                       \tag{2}
$$
Both $K,L$ have degree at most $n$. In fact the degree-$n$ parts are $12r,nr$. Hence after the two divisibilities the defect $E=\delta V-L-K/6$ has degree at most $n-1$.

It suffices to solve (1)–(2) for any nonzero constant combination of the 26 labels. Indeed for $U=V/H$,
$$
 \mathcal T(U)=UP-6P\delta U=S-6P E/H,\qquad
 d\iota_U\Omega=\left(-\frac{S}{6P}+\frac E H\right)\Omega,
 \quad \Omega=\frac{du\wedge dx\wedge dz\wedge da}{W}.                \tag{3}
$$
This gives field exactness by a rational vector field. The [target theorem](cyclic-prym-wave-targets.md) and [pair transfer](cyclic-prym-pairs.md#transferring-all-the-labels) give the desired implication. One may solve this direction over any finite algebraic extension, by trace. For fixed rational targets the existence assertion for plane data would also give data over $\mathbb Q(z,a)$, possibly with larger $n$. Specialize the finite coefficient identities with the nonvanishings preserved to algebraic numbers, then average the fields $U$ over conjugates. Take the squarefree least common multiple of the conjugate denominators. The bounds at infinity persist by linearity.

## Why the normal form loses no solutions

We use the same moving geometric relation as in [the proper transfer](cyclic-prym-wave-targets.md#the-simple-form-on-the-pencil), now on an **absolute lift**. This keeps the motion terms, including changes in the incidence points. The argument controls the poles of a primitive before doing any reduction by adjoints.

### The lift on the sextic

Write the coordinates in record order as $(u_0,v_0,T,x_0,y,w_0)$. Suppose there is a protected certificate. By [the single-support theorem](cyclic-prym-single.md#one-irreducible-component) we can start with a reduced prime section of degree $d$ supporting every label. We may arrange that the support misses any prescribed finite set of points of the sextic, increasing the degree to at most $5d$.

Indeed project the smooth sextic $X$ to $\mathbb P^4$ from a general point. The map $\pi$ is finite flat of degree six. The correspondence of equality of projections is the diagonal plus the residual cycle, as seen on the finite étale locus, since the fiber product is finite flat over $X$. On $(3,1)$ the sum acts by zero, factoring through $\mathbb P^4$. Thus the residual cycle acts by $-1$. Applied to a class supported on the original section its image is supported on the residual image of that section, by the correspondence with supports. The pushforward of the section has degree $6d$, and the residual pullback after removing the section has class $5d$ in hyperplane units on $X$. Equivalently pull to the fiber product and push using the diagonal and residual cycles. For any of the prescribed points, a general projection line through it is transverse there and has no other intersection with the section. Indeed the cone to the section has dimension at most four. Thus the residual image misses that point, also when it lies on the section. Take a contributing prime in the residual image if necessary. Degree here uses $\operatorname{Pic}X=\mathbb Z[\mathcal O_X(1)]$.

Denote the resulting prime equation by $D_X$, its degree by $d'$. By [the normalized numerator formula (7)](cyclic-prym-adjoint.md#5-a-congruence-for-the-normalized-numerator) there is a degree-one rational vector field $B_X$ on the cone with denominator $D_X$ to the first power and
$$
                    B_X F=N,\qquad \operatorname{div}B_X=0
                                      \quad\text{on }X .              \tag{4}
$$
The first identity holds in the ambient field. Use the family $F_\epsilon=F+\epsilon yN/T$ and the relative logarithmic top form
$$
          \sigma_\epsilon=\operatorname{Res}
                          \frac{(T/y)\Omega_5}{F_\epsilon}
$$
with projective volume. Lift it as an absolute four-form along the central member by the horizontal lift of $\partial_\epsilon$ with spatial velocity $-(y/T) B_X$. More explicitly contract $d\epsilon\wedge\sigma_\epsilon$ with this horizontal lift. The resulting form $\Lambda$ is closed to first order, meaning its absolute exterior derivative evaluated at zero is zero. To evaluate that derivative one keeps the given relative form for varying $\epsilon$, and only needs the value at zero of the term containing $d\epsilon$.

To see closedness, the derivative of $F_\epsilon$ along the lift vanishes identically at zero by (4). The Lie derivative of the numerator volume uses the divergence of $-B_X$, because $(T/y)(-y/T)=-1$. This calculation on the cone commutes with contraction by Euler by homogeneity. Taking residue gives zero by (4). Equivalently pull back by the first-order coordinate change with the indicated velocity and differentiate the relative form.

For comparison choose a constant vector $b_*$ with $b_*F_\epsilon$ nonzero at the points under consideration, denoting directional derivative by juxtaposition. Use spatial velocity $-y(N/T)b_* /(b_*F_\epsilon)$ to get an ordinary local lift $\Lambda_*$ in the whole family. Its only possible pole there is logarithmic along $y=0$, with **absolute** residue pulled back from the fixed threefold there, since the velocity vanishes along that section. At zero the difference is
$$
       \Lambda-\Lambda_*=
         d\epsilon\wedge\iota_{B_X-N b_* /(b_*F)}\Omega_X ,
                 \qquad \Omega_X=\operatorname{Res}(\Omega_5/F).      \tag{5}
$$
This cancels the apparent $T$ and $y$ denominators. The three-form in (5) is regular away from $D_X$ on this chart. At a smooth point of $D_X$ it is logarithmic since the numerator is tangent to $D_X$ by (4) after clearing the divergence equation.

### Trace and differentiation

On the generic wave family apply the finite field traces of the [moving incidence](cyclic-prym-wave-targets.md#the-simple-form-on-the-pencil) to the lift. This means pulling back over the finite separable extensions to the incidence and summing the embeddings over the wave field, with the same constants and sheet choices as in the relative trace. On the dense étale open these operations work through $\epsilon=0$ with the given formulas. The relative trace, divided by its fixed nonzero constant, is $\Omega_\epsilon$, the form in (3) with the deformed discriminant. The exterior derivative commutes with this operation. Project by the character of $1/W$, keeping $\epsilon$ fixed. Write the result at the center as
$$
                  \Omega_\epsilon+d\epsilon\wedge\iota_U\Omega          \tag{6}
$$
using the raw absolute expression for the first term, in the four displayed coordinates. The entries of $U$ are invariant under $W\mapsto\zeta W$ and are therefore rational in $u,x,z,a$. Closedness gives (3) with $E=0$. For (5) the $d\epsilon$ factor means that its trace uses just the central incidence, since further motion there is killed by the wedge.

We detail the divisorial checks justifying the form of $U$. Throughout these checks the plane is over general $z,a$. We need only the generic points of plane divisors, including the line at infinity, and of their lifts. The branch polynomial is squarefree and has degree twelve in $u$ with constant leading coefficient over this base. See the [checks below](#verification).

### Finite sets of limiting images

Here are details ensuring that we can use a common $\Lambda_*$ near each of these generic points even for the trace in the total family. Write $j+1/j=z$, $s_j=j-1/j$. Use the [pair notation](cyclic-prym-wave-targets.md#the-deformation-family)
$$
  G=A_T T^6+B(R)T^3+C(R),\qquad
  q=C+\lambda B^2,\qquad A_T=1+k^2/w,\quad\lambda=aw/D .
$$
In the central chart $B=k(R+(1+2k/w)ux)$ and $C=q-\lambda B^2$ is independent of $a$. In the family $B$ stays linear in $R$, $C$ cubic. Use the covariants
$$
       H_q=q_R^2-3q q_{RR}/2,\qquad J_q=2q_R H_q-3q(H_q)_R .
$$
On the incidence $G=0$ and by [the unnormalized identity (9)](cyclic-prym-wave-lines.md#the-limiting-point)
$$
 q(J_q+Q_*q)^2-4\lambda B^2 H_q^3=0,\qquad
              Q_*^2=-27\operatorname{disc}_R q/(1+4A_T\lambda).        \tag{7}
$$
For a finite plane point the right hand side for $Q_*^2$ is finite. At the generic point of **every** finite plane divisor in the center, the first equation is a nonzero polynomial in $R$ for either square root. Indeed a simple root of $q$ at which $B\ne0$ suffices, since $H_q=q_R^2$ there. This exists off the discriminant by degrees. On the discriminant generically the cubic has just one double root by squarefreeness, and $C$ evaluated at the zero of $B$ is coprime to the discriminant.

For each finite $R$ there are finitely many $T$, and then finitely many $u_0,w_0$ by the two incidence equations
$$
                  u_0 w_0=R,\qquad
        u_0^3+jw_0^3+(j L_0-E_0)/s_j=0,                              \tag{8}
$$
where $L_0,E_0$ are the coefficients of $u_0^3,w_0^3$ in the pair presentation. For a limiting image on $y=0$ use homogeneous coordinates. The ratios $x_0/y,v_0/y$ being finite force $x_0=v_0=0$. If also $R=u_0 w_0=0$, then $G=0$ forces $T=0$ and (8) is impossible. Normalize to $R=1$. Again $G=0$ and (8) give a finite set. All claims at the section use that every deformation is divisible by $y$.

At the generic point of plane infinity use $s=1/x$, $v=u/x$. If $x_0=0$ on the limiting sextic then $v_0=0$ as well, already covered. Otherwise set $x_0=1$, $v_0=v$. Homogenize (7), with $R$ of weight two and $Q_*$ of weight six. There $B=0$, $q=1+v^6-zR^3$ independently of $\epsilon$. The first equation of (7) is nonzero since at a simple root $J_q=2q_R^3$. Thus the possible images there are finite and algebraic over $v,z,a$ **independently of $\epsilon$**.

These checks apply to the closure of the incidence in the product with the projective sextic family. Over the indicated target points it has finite image in the sextic, so we can choose $b_*$ avoiding the finitely many forbidden hyperplanes, and use the chart on an open neighborhood by properness. The trace of $\Lambda_*$ has at most logarithmic poles there. Indeed one can resolve the graph and check at generic points of divisors. A pullback of a logarithmic form has at most logarithmic poles with residue the ramification order times the pulled-back residue. The trace of regular forms is regular and the residue of a logarithmic trace is the sum of the residue traces. These facts follow in a local parameter with ramification $t\mapsto t^e$ after separating the residue fields. Divisorial bounds extend on the smooth locus by regularity in codimension one.

At finite positions any such residue is zero by the image dimension at $x_0=v_0=y=0$. At infinity the residue has no $d\epsilon$ term by the independence just proved. Its relative part is already the prescribed residue of $\Omega_\epsilon$. Thus the normalized trace of the comparison lift is regular at finite positions, and at infinity its difference from the raw expression in (6) is regular. Here one checks near a general point of each central divisor on the smooth total wave space. At the branch use $W$ and three other coordinates, possible by the simple branch condition. At infinity $s^2 W$ is a unit, and the raw form has a simple logarithmic pole with constant-in-$\epsilon$ residue by the fixed top part of $q$.

### The correction and its exceptional centers

The central incidence sheets used in (5) are generically finite onto $X$. To see dominance, over the algebraic closure of $\mathbb C(x,u,z)$ let $\lambda$ vary. The right side for $Q_*^2$ in (7) is nonsquare as a function of $\lambda$, by the cubic discriminant test below. If $R$ were constant in this variation, $q(R)$ would not vanish identically since $C$ does not vanish at the zero of $B$. Nor can $J_q(R)$ vanish identically. Its cubic coefficient in $\lambda$ is $-2 B(R)^3 B_R^3$, and where $B=0$ its linear coefficient is $-9 C C_R B_R^2$, nonzero generically. Thus (7) would make $Q_*$ rational. This proves the independence of $R,x,u,z$. Conversely $j$ is algebraic over the image by (8), after clearing $s_j$ and using $w_0\ne0$ generically. The image has dimension four.

Consequently on common proper models there are only finitely many exceptional divisors on the incidence mapping into codimension at least two of $X$. Include also the finitely many divisors over $P=0$ and plane infinity, and those over any additional plane factors to be avoided. For all these divisors arrange that $D_X$ contains **none of their image closures**, by the point avoidance above. One point in each closure suffices. This can be done simultaneously for all the finite diagrams and all labels. In particular the correction (5) traces to a regular three-form at the chosen places. At every other divisorial place over a plane divisor the image on $X$ has codimension one, so the correction is regular or logarithmic at its generic point. This proves the simple pole bound for the trace of (5), including if a component of the incidence ramifies. Character projection preserves these bounds upon including all the translates.

Away from the branch at finite positions the raw $\Omega$ is a regular volume, so $U$ has only simple poles. At the branch the raw **absolute** $\Omega_\epsilon$ may have a simple $1/W$ pole, from the $d\epsilon$ term obtained on using $W$ as coordinate. Hence $\iota_U\Omega$ has at worst this order. In the coordinates $P$ and three further spatial coordinates the central $\Omega$ is a unit times $W^4\,dW$ wedged with the other three differentials. The component across $P$ in the contraction has the factor $1/W$ and the other three components have the factor $W^4$. A pole of an invariant coefficient costs at least six orders, so every coefficient of $U$ is regular there.

At infinity $\iota_U\Omega$ is regular and $\Omega$ is a unit times a volume divided by $s$. Thus $U(s),U(v),U(z),U(a)$ are all $O(s)$. Since $U(s)=-s^2 U_x$ and $U(v)=s(U_u-v U_x)$, taking a common squarefree denominator gives exactly (1), including the radial top part. Finally (3) with $E=0$ forces $H\mid VH$ by clearing $H^2$ and using $\gcd(H,P)=1$. The two other equalities of (2) follow at once. This proves necessity.

### Size relative to the original support

Take the union of the plane images of the poles of (5). Only central incidence is used here and all labels use the same $D_X$. At finite plane positions where the limiting image has $y=0$ it is contracted to dimension at most one and the correction is regular by avoidance. At $y=1$ eliminate $Q_*$ from (7) by multiplying the two signs, and substitute $R=u_0w_0$. The resulting polynomial has total degree at most 60 in $(u,x,T,u_0,w_0)$, since the weights of $q,H_q,J_q,Q_*,B$ are bounded by $6,8,12,6,3$. It is nonzero even at the center by evaluating at a simple root of $q$ off $B=0$.

For each $j$ the incidence lies in the intersection of this equation, $G=0$ of degree at most six and the cubic in (8), over the algebraic closure of $\mathbb C(z,a)$. This intersection has dimension at most two. Indeed in $(u,x,R)$ the first equation gives dimension at most two, then the remaining choices are finite as above. The relevant components are surfaces by dominance over the plane. Their degrees sum to at most $60\cdot6\cdot3$ by Bézout. On the components used, $D_X$ does not vanish identically by dominance onto $X$. Intersecting with it and projecting linearly to the plane therefore gives total curve degree at most $1080d'$ for one $j$. This argument can ignore extraneous components contained in $D_X$. Both choices of $j$ together give at most $2160d'\le10800d$. All $W$-translates are already included because (7) was eliminated with both signs. The bound concerns only the plane degree. It supplies no absolute bound on $d$ or on the coefficient degrees in $z,a$.

## Verification

~~~sh
d=research/cyclic-triple-residual
for t in traces pairs wave_descent wave_targets wave_lines wave_plane; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy, python-flint, NumPy and PyYAML. The [plane replay](cyclic_prym_wave_plane.py) checks the 26 velocity formulas by differentiating the cleared discriminant independently, the covariants and the divergence calculation. At $(x,z,a)=(1,8,1)$ modulo 1009 and $(2,3,4)$ modulo 1013 it checks squarefreeness in $u$ and coprimality with $C$ at the zero of $B$. The leading degrees are $12,6$. At $u=1$ it also checks the squarefree cubic in $\lambda$ with no cancellation against $1+4A_T\lambda$, and nonvanishing of $C,C_R$ at the zero of $B$. The nonzero leading coefficients and resultants prove the required generic assertions. The incidence, trace and support arguments are mathematical proofs for review.

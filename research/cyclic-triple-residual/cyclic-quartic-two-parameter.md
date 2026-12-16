# The quartic transfer on the two-parameter family

The [arithmetic plane](cyclic-two-parameter-simplicity.md) and the [pair-of-roots construction](cyclic-quartic-pairs.md) can be used together. The second velocity has a term $-x^3w^3$. Retaining its coefficient changes the cubic resolvent. On this plane it suffices to solve **one rank-three rational divergence equation** for the numerator $u^3w^3$ at the generic point. The equation below also gives an equivalent test for the original numerator at the fixed point. Neither rational primitive has been found.

## Both cubic terms

Use $(u,v,T,x,y,w)=(X_0,X_1,X_2,Y_0,Y_1,Y_2)$ and parameters $\alpha,\beta$ for the two velocities $S,B$. Put $U=u^3$, $W=w^3$, $R=uw$, $C=R^3=UW$. Then the plane $F=F_0+\alpha S+\beta B$ is

$$
\begin{aligned}
F&=U^2+W^2+LU+JW+M,\\
L&=\alpha(T^3+vxy),\qquad J=-\beta x^3,\\
M&=v^6+T^6+x^6+y^6\\
 &\quad+\alpha\big(R^2xy+R(vy^3+T^3y)+vT^3xy\big)\\
 &\quad+\beta\big(v^3T^3+Rv^3x+vT^3x^2-v^2x^4-R^2xy\big).
\end{aligned}
$$

The fixed parameters are $(5/7,0)$. On $v=1$ work over $K=k(T,x,y,R)$ with $k=\mathbb C(\alpha,\beta)$ generically or $\mathbb C$ for the fixed fiber. The quotient by opposite cube-root scalings of $u,w$ has polynomial

$$
P(U)=U^4+LU^3+MU^2+JCU+C^2 .
$$

Indeed $P=U^2F$ after substituting $W=C/U$. The Jacobian of $(U,R)$ with respect to $(u,w)$ is $3U$. The simple-pole coefficient at each root is thus $h_i/3$, where $h_i=U_i/P'(U_i)$, up to a common choice of orientation in the four base variables. Partial fractions give $\sum h_i=0$.

For the double pole with numerator $Ux^3$, take $-x^3\partial_L h_i/3$. For the numerator $u^3w^3=C$, take $-C\partial_M h_i/3$. Here the partials follow the root with the other three coefficients among $L,J,M,C$ held fixed, before substitution. To see this, vary $F$ by the numerator times an auxiliary scalar, differentiate the simple-pole residue along the root, and negate. There is also a direct algebraic check. For a numerator $A$ put $g=A U^3$. The density in $U$ has the factor $g/(3P^2)$, so at a simple root its residue is

$$
 \frac{g'P'-gP''}{3(P')^3}.
$$

This agrees with the two derivative formulas by $\partial_L U_i=-U_i^3/P'(U_i)$ and $\partial_M U_i=-U_i^2/P'(U_i)$.

## Unordered pairs

Let $a$ be the product of the two chosen roots divided by $C$, and write

$$
 z=a+a^{-1},\quad s=a-a^{-1},\quad D=z^2-4,\qquad
 f(z)=D(Cz-M)-L^2-J^2+zLJ,\quad H=f'(z).
$$

The complementary pair has parameter $1/a$. Define

$$
 B_a=(aL-J)/s,\qquad Q_a(U)=U^2+B_aU+aC,\qquad
 G=M-Cz+(L^2+J^2-zLJ)/s^2 .
$$

Then $P=Q_aQ_{1/a}+U^2G$ and $G=-f/s^2$. Conversely, the cubic and linear terms determine $B_a,B_{1/a}$ uniquely for a factorization with these constant terms when $s\ne0$. The pair algebra is $K[z,s]/(f,s^2-D)$. We have $f(\pm2)=-(L\mp J)^2$ and $\mathrm{disc}(P)=C^2\mathrm{disc}(f)$. At the fixed parameters with $v=T=R=1$ and $x=y=0$, both endpoint values and the discriminant are nonzero. Thus all these calculations apply on dense opens of the fixed member and the plane. No assumption on the Galois group is needed.

For either root $b$ of $Q_a$, differentiate the factorization with respect to $a$ at fixed $U$ before evaluating at $U=b$ and $G=0$. This gives

$$
 (\partial_a Q_a)(b)Q_{1/a}(b)=-b^2G_a,\qquad
 P'(b)=Q_a'(b)Q_{1/a}(b).
$$

Using $\sum 1/Q_a'(b)=0$ and $\sum 1/(bQ_a'(b))=-1/(aC)$ gives

$$
 \sum_{Q_a(b)=0} \frac{b}{P'(b)}=\frac{1}{aG_a}=-\frac{s}{H}.
$$

Here $a\,dz/da=s$. If $I$ is the six-by-four incidence matrix of pairs and roots, then $I^{\mathsf T}I=2\,\mathrm{Id}+\mathbf 1\mathbf 1^{\mathsf T}$. Both incidence sums commute with derivations and descend by symmetry. On the trace-zero part, including both differentiated sources, half the reverse sum recovers the original coefficient.

## One equation in a cubic algebra

Set $\mathcal A=K[z]/(f)$. The part of the pair algebra odd under complementation is $s\mathcal A$. The idempotent projecting onto it commutes with derivations. For a base derivation $d$, let $d_0$ act on coefficients while holding $z$ constant. In $\mathcal A$ set

$$
 z_d=-\frac{d_0 f}{H},\qquad
 \nabla_d b=d_0 b+z_d\left(\partial_z b+\frac{z}{D}b\right).
$$

Indeed $d(sb)=s\nabla_d b$. This also shows the expression is independent of the representative modulo $f$. After substitution use the four spatial derivatives $d_i$ for $(T,x,y,R)$, including the dependence of $L,J,M,C$ on these coordinates. The rank is three because each unknown $b_i$ has a unique representative of degree at most two in $z$.

**Fixed member.** Put $(\alpha,\beta)=(5/7,0)$, so $J=0$. The original certificate exists exactly when there are $b_i\in\mathcal A$ satisfying

$$
 \sum_{i=1}^4\nabla_{d_i} b_i
 =x^3\nabla_{\partial_L}(1/H)
 =x^3\frac{(2L-zJ)(zH-DH')-JDH}{DH^3}.
$$

The formula on the right is written before setting $J=0$, with $H'=\partial_z H$.

**Generic plane.** Over $\mathbb C(\alpha,\beta)$ it suffices to find $b_i\in\mathcal A$ satisfying

$$
 \boxed{\displaystyle
 \sum_{i=1}^4\nabla_{d_i} b_i
 = C\nabla_{\partial_M}(1/H)
 = C\,\frac{3zH-DH'}{H^3}.}
$$

Indeed $z_{\partial_L}=(2L-zJ)/H$ and $z_{\partial_M}=D/H$ in the coefficient calculation. The right sides result from the negative derivatives of the traced coefficient $-s/H$ after cancelling $s$ and the common factor $1/3$. One must differentiate the factor $s$ in the primitive as well, accounting for $z/D$ in the connection.

To justify the certificate interpretation, rational exactness of a top form in a finite separable extension of $K$ is equivalent to its coefficient being a sum of the four spatial derivatives. These are the unique extensions of the coordinate derivations. Passing to the quotient preserves and reflects exactness by pullback and normalized trace, since the coefficients descend. Passing to pairs also preserves and reflects it by the incidence identity. For the return to the cone, in scaled coordinates the homogeneous density is the chart density wedged with $dv/v$ up to sign. Hence exactness of the chart residue implies exactness of the cone residue. In the other direction a homogeneous certificate gives an exact chart residue by contracting with the Euler field and restricting to $v=1$. The Laurent coefficient of an exact density is tangentially exact, and a change of normal parameter affects it only by an exact form, as seen by integrating away higher poles first. The [homogeneous reconstruction](cyclic-two-parameter-simplicity.md#from-the-relation-to-the-protected-certificate) converts exactness on the cone to a certificate.

On the plane $C$ is a first-layer numerator with label $(3,0,0,0,0,3)$ of the required weight. A solution for $C$ at the generic point therefore furnishes one nonzero relation. The [two-parameter proof](cyclic-two-parameter-simplicity.md) gives the target by simplicity and specialization. A solution just for $C$ at $(5/7,0)$ would leave this last step open.

## Replay

Run from the repository root.

~~~sh
d=research/cyclic-triple-residual
python "$d/cyclic_quartic_two_parameter.py"
python "$d/cyclic_two_parameter_simplicity.py"
~~~

The first program verifies both parameter directions against the arithmetic data, the fixed record, the factorization, discriminants, incidence, derivative formulas and the two right sides. The second checks the arithmetic hypotheses separately. These are exact calculations supporting the written argument. They do not establish rational solvability or a Lean certificate.

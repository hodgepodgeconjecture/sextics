# Moving the common divisor and lifting through 25

This continues the [24 projected patterns](cyclic-quartic-odd.md). For the 12 with a symmetric Gram matrix the entire unmarked deformation space in characteristic five is smooth of dimension eight. Moving a degree-three divisor accounts for three of the parameters. This gives a necessary test even for ramified characteristic-zero branches. The [next calculation](cyclic-quartic-radical-lift.md) uses it to construct two-dimensional families through precision 25 and prove their failure at 125.

## All the unmarked motions in the symmetric case

Keep $z^2=Z$, $\mathcal L=\pi^*\mathcal O(3)$, $J=p+z$, $B=lJ$, $R=stB$, $d=s^2-t^2$, $D=(st)^2(s^2+t^2)$ at the reduction. The projection calculation gives
$$
 J(p-z)=\kappa V^2,\quad \operatorname{div}(J)=2\Delta,\quad
 X=(v,T,x,y)^t=nN+aV+bJ .
$$
Here $\Delta$ has degree three, $V$ cuts out $\Delta$ locally there, and $N$ is a unit on $\Delta$. The plane is $H=n^{[5]\perp}$ with radical $n$. Let $g$ be the two-by-two Frobenius matrix on $a,b$. In the symmetric cases $g$ is diagonal and nonsingular. The lifts of the two basis vectors from $H/\langle n\rangle$ to $H$ can be chosen over $\mathbb F_{25}$. Indeed in a unitary basis of the quotient a matrix $K$ for this basis change satisfies $(K^{[5]})^tK=g$ and hence $K^{[25]}=K g^{-1}g^t=K$. Changes by multiples of $n$ are absorbed in $N$.

Write $\tau$ for the section of $\mathcal O(\Delta)$ with zero divisor $\Delta$. Strip off $\tau$ from $V,J$ and $\tau^2$ from $B$. The resulting triple has no common base point and satisfies the same unmarked equation in the quotient, since every term has weight six. Keeping this triple and the cover fixed, replace $\Delta$ by any nearby effective divisor $\Delta'$ of degree three, multiply the stripped sections by $\tau',\tau',(\tau')^2$ and use the new line bundle $\mathcal L'=\mathcal L(-\Delta+\Delta')$. Allow $N$ to be any section of $\mathcal L'$. This gives a smooth family of dimension $3+5=8$ on the unmarked special fiber. Its parameters are recovered infinitesimally. The common divisor of the two quotient rows recovers $\Delta'$, their stripped values fix the scalar, and the remaining row recovers $N$. The deck choice is discrete. This construction also gives eight motions for the skew cases.

To see when it exhausts the map germ, allow the following variables before the two scales are removed.

| Data | Dimension |
|---|---:|
| Four sections of $\mathcal L$ | 20 |
| One section $B$ of $\mathcal L^2\otimes\pi^*\mathcal O(-2)$ | 7 |
| Coefficients of $Z$ | 7 |
| Line bundle on the curve | 2 |

These are smooth local presentation variables by the double-cover description and vanishing of $H^1$ for the section bundles. The parameter line is fixed. The two scales are the weight-one scale and the generator of the odd part of the double cover. This allows arbitrary deformations of the degree-two map from a smooth genus-two curve. Such maps remain finite flat, and the trace splitting and the degree of the odd line on $\mathbb P^1$ recover the presentation over local Artin rings.

The equation has 35 coordinates in $H^0(\mathcal L^6)$. There are five zero columns varying $N$. The five columns transverse to $H$ have the form $N^5 H^0(\mathcal L)$ up to combinations of the other columns. The other 26 columns vanish to order at least four along $\Delta$, by the factors $V^5,J^5,B^2$ in the differential. This holds also for variations of $Z$ and the bundle by using local trivializations. The transverse columns are therefore independent modulo their span, since a section of degree six cannot vanish along $4\Delta$ unless zero.

The [replay](cyclic_quartic_radical.py) computes the rank of the 26 columns from the equation
$$
 g_{11}V^6+g_{12}V^5J+g_{21}J^5V+g_{22}J^6-DB^3=0.
$$
Use all sections for $V,J,B$, vary $Z$ in the reduced expression in $1,z$, and include the two Picard columns. The latter are obtained by multiplying the weighted Euler vector by $z/t,z/t^2$ on $s=1$, retaining the nonnegative part and applying the differential. The two Laurent monomials give $H^1(\mathcal O_\Gamma)$ via $\pi_*\mathcal O_\Gamma$. The output has the required degree since the differential kills the full Euler vector.

| Pattern | Count | Rank of 26 columns | Tangent dimension after scales |
|---|---:|---:|---:|
| Symmetric | 12 | 21 | 8 |
| Skew | 4 | 20 | 9 |
| Skew | 8 | 19 | 10 |

Thus in the symmetric cases the smooth eight-dimensional family induces an isomorphism on completed local rings, by the dimension and tangent bound. The extra motions in the skew cases still need investigation.

## The first local obstruction on the fixed member

Use the unmarked equation to precision 25 as in the [DVR test](cyclic-quartic-double-unitary.md#the-divided-obstruction-including-ramification). Put
$$
 M_0(X)=\sum X_i^6+(5/7)vT^3xy,\qquad M_1(X)=(vy^3+T^3y)/7.
$$
Thus the middle coefficient is $M_0+5R M_1+(5/7)R^2 xy$. Lift $n$ onto $M_0=0$ and $a,b$ tangent there. This is possible by smoothness and a unit partial derivative. For variables $q,r$ define
$$
 (\beta,\delta,\zeta)=
 \frac{1}{5}\left([q^2],[q^3],[qr]\right)M_0(n+qa+rb)\pmod5,
 \quad
 \chi=M_1(n),\qquad \omega=\partial_a M_1(n)
$$
with the latter two reduced modulo five. The indicated coefficients are divisible by five as polynomials over the localized integers. Consequently the divided values depend only on the reductions of the vectors.

Let $P=2p/\kappa$ and $S=stl$. Allow a sign on $S$ if using the other choice for $B$ in the normalization of the list. Locally $V^2/J=P-J/\kappa$. A necessary equation for a lift is
$$
 m N^2+(\beta P+\chi S)N+
 V\left(\zeta N+\delta P+\omega S\right)=0\pmod{V^2}
 \quad\text{along }\Delta                                      \tag{1}
$$
for a scalar $m$.

Indeed modulo five any ramified lift is in the moving-divisor family, including its nilpotent parameters. Lift that family as data one further step, retaining locally a common factor for $V,J$ and its square for $B$. Such reference data exist by lifting the curve, the divisor and the stripped sections here. More explicitly the cover and the stripped triple are constant modulo five. Lift the cover using $Z=p^2-\kappa V^2$ with the original binary $p,V$ lifted. Then the original divisor lifts on the sheet $z=-p$ and the stripped triple lifts by the same divisions. The moving divisor lifts by smoothness of the symmetric power and the free row lifts by $H^1=0$.

In the divided equation the pure terms of degree six in the quotient rows and $DB^3$ contribute zero modulo $4\Delta$. They have the common sixth power of the moving factor even before division, and their stripped difference is zero modulo five. Lower terms in $M_0$ of degrees zero and one in the quotient rows vanish by the lifted point and tangent choices. Modulo $4\Delta$ the divided error is therefore
$$
 N^4(\beta V^2+\chi SJ)+N^3(\delta V^3+\omega SJV)+\zeta N^4 VJ.
$$
Only the transverse variation $N^5 Y$ can affect these jets. This forces $Y$ to vanish on $2\Delta$, hence $Y=mJ$ by degree. Dividing by $N^3J$ gives (1). The argument over a DVR with $5$ of valuation $e$ compares the reference and the actual data modulo $\varpi^{e+1}$, factoring out five in the difference. It does not assume $e=1$.

### A test on the tangent point and direction

For every symmetric pattern $V,P,S$ are independent binary cubics by the [Gram replay](cyclic_quartic_odd.py). In particular $P,S$ are linearly independent on $\Delta$, including scheme multiplicities. Write $L_0=\beta P+\chi S$ and $L_1=\delta P+\omega S$.

* If $L_0\ne0$, (1) first gives $m\ne0$ and $N=\alpha L_0+\rho V+\sigma J$, $\alpha=-1/m$. Indeed $H^0(\mathcal L(-\Delta))$ has dimension two with basis $V,J$. Substitution in the next coefficient forces $L_1$ proportional to $L_0$. Equivalently $\beta\omega=\chi\delta$.
* If $L_0=0$, then $m=0$ and $\zeta N+L_1$ must vanish on $\Delta$. Either $L_1\ne0$ and $\zeta\ne0$, or both vanish.

Count a flag by its isotropic point $[n]$ and a nonisotropic direction $[a]$ in the two-dimensional quotient of its tangent plane. Its orthogonal complement fixes $[b]$ there. The tests are independent of representatives. For instance adding $c n$ to $a$ adds $4cL_0$ to $L_1$ by homogeneity. The polar quadratic coefficient is unchanged by adding radical multiples, since the quadratic at $n$ kills $n$ by the point and tangent conditions. Rescaling or changing the sign of $B$ preserves the tests.

There are 3,276 points and 20 directions per point. Of the 65,520 flags, 3,180 pass the first case, 222 pass with $L_0=0,L_1\ne0$ and 126 have $L_0=L_1=\zeta=0$. In the last case 120 points with direction counted have support $v,x$ for $n$ and six have support $x,y$. In the latter six the direction is the $T$ axis modulo $n$. The replay takes the first nonzero coordinate of $n$ equal to one, uses it to quotient by $n$ and the second nonzero coordinate to solve the tangent equation.

## A marked surface in characteristic five

For example take, in increasing $t$-degree,
$$
 V=(1,3,1,2),\quad Z=(2,2,4,0,4,2,2),\quad
 J_0=s^3+3s^2t+2z,\quad B=3(s+t)J_0 .
$$
Here $J=3J_0$ in the pattern convention. Set
$$
 (v,T,x,y)=(\mu V,N,\xi J_0,\eta N),\quad
 \mu^6=1,\quad \xi^6=3,\quad\eta^6=-1.
$$
Any $N=d(i s+j t)$ satisfies the two marks and gives the desired rank three for general $i,j$. The two parameters really vary the map since the quotient rows fix the scale.

In fact none of the 216 choices of scalars lifts, even allowing an arbitrary section $N$ compatible with the marks. To see this put $r=3st(s+t)$. The local equation before canceling the common constants becomes
$$
 m N^2+rN+\mu\xi VN+\mu\eta^2 rV=0\pmod{V^2}
$$
on $\Delta$. Here $V$ is irreducible over five and coprime to $r$, so $m\ne0$. It follows successively that
$$
 N=\alpha(r+\mu\xi V)+\mu\eta^2 V+\gamma J_0,\qquad \alpha\ne0.
$$
The four values must each satisfy $N(N^2+\eta\mu\xi VJ_0)=0$. The two columns for $\alpha,\gamma$ have rank two there. The replay tests all $3^4$ choices of values for every scalar triple, allowing square roots over $\mathbb F_{625}$. These determine $\alpha,\gamma$ even if one initially allows arbitrary algebraic coefficients. None pass. The [exceptional flags](cyclic-quartic-radical-lift.md) give a different surface that survives the first divided step.

~~~sh
d=research/cyclic-triple-residual
python "$d/cyclic_quartic_radical.py"
~~~

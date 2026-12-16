# The proper five-component invariant octic locus is finite

For the fixed cyclic-triple-residual source $A=X_0^3Y_0^3$, consider fully diagonal-invariant homogeneous degree-eight denominators admitting a field on support `12345`. In the [standard Euler gauge](octic-five-component-section.md) this is $q_1=0$.

**There is no common-numerator candidate on $q_3=0$. On the entire support, the 63 necessary quadrics together with the projective ordinary numerator rank condition have only finitely many complex points, possibly none. All lie on $q_3=1$ after normalization.** On the entire support the quadrics alone have no point over a finite unramified extension of $\mathbb Q_2$. In particular rational parameter points are excluded. Ramified algebraic candidates, other supports, and the certificate problem remain open.

## The two normal directions

On the finite section the [mixed-order proof](octic-five-component-mixed.md) leaves one center $(a,b,c)=(1,b,c)$ above $P$, with $m=v(b)<v(c)$, where $v(2)=1$. Put $y=z_{11}$, $h=v(y)$, $U=z/y$, and $n=e_{11}+e_{30}$ in the original normal numbering. If $r=\min_i v(U_i-n_i)$, the necessary conditions are
$$
0<2r<m<h<1/2,\qquad \overline{(U-n)/\delta}\in\langle e_0,e_{23}\rangle\setminus\{0\},\qquad v(\delta)=r.
$$

On $m<v(c)\le h$ the leading pole is $p$ with nonzero indices $97,110,115,124$. Here the ordinary matrix alone excludes every second direction with nonzero $e_{23}$ coefficient. For the calculation write $L_0,L_b,L_c,L(n)$ for the old center and normal coefficient matrices. Use 122 complementary numerator columns $E$, four kernel columns $K_4$ resolved by $L_b$, and the three columns $W$ killed by both $L_0$ and $L_b$. Write $W=[p,W_2]$ after a constant basis change. Choose $u$ with $L_0u=L(n)p$. In the original projective numerator matrix take columns
$$
 L(x)E,\quad L(x)K_4/b,\quad L(x)W_2/c,\quad Q(x)/y,\quad L(x)(p+yu)/(y\delta).
$$
This is an invertible change over the local field. The columns are integral: $y/c$ is integral, all pure-center $Q$ coefficients are even, and $L(1,b,c,0)p$ is even. In the last column the $y$ term cancels; the errors from $b,c,y$ after its removal are negligible because $r<m<h$ and $h+r<1$.

The first two blocks have residue rank 126. Project off them. In order, retain the columns of $L_cW_2$, $L(n)W_2$, $Q_{0,n}$, $L(e_0)p$, $L(e_{23})p$. Their binary row space has the four unit pivots numbered $0,1,4,6$ starting at zero. Thus the $y/c$ contribution to the third block disappears after projection. A nonzero $e_{23}$ component gives rank 130, impossible for a numerator. The $e_0$ component vanishes in this particular test.

## The quartic contradiction on the whole section

Use the integral quartic rows of the [global moving-center calculation](octic-endpoint-fibers.md), in the 35 coordinates on $l_1=0$. The [replay](octic_five_component_finite.py) uses the 62 original quadrics and their 13 divided cubics. In every row combination below cancel the binary pure-center and normal-linear coefficients as polynomials on the full center plane. Cancel also the value at $n$ of the normal-quadratic part at $P$. All pure-center coefficients are even on the underlying rows, so the second digit at $P$ is additive when combining them.

1. On the three columns consisting of the constant at $P$ divided by two, the polar coefficient at $(n,e_0)$, and the polar coefficient at $(n,e_{23})$, the residual row space contains $(0,1,0)$. Take its lift. The pure-center error has valuation at least $\min(2,1+m)$ and the even normal-linear terms have order at least $1+h$. Both exceed $2h+r$. The moving-center error in the quadratic part has order at least $2h+m$, and the terms of normal degree three or higher have order at least $3h$. After division by $y^2\delta$ only the polar term survives. Hence the $e_0$ coefficient vanishes on **every** chart, and the second direction is $e_{23}$ alone.
2. Cancel the polar coefficients at $(n,e_j)$ for **all** 32 normals. On the constant at $P$ divided by two and the coefficient at $(e_{23},e_{23})$, the residual row space is $\langle(1,1)\rangle$. The two possible leading terms are $2$ and $z_{23}^2$. Every remaining term has valuation strictly above $\min(1,2h+2r)$ because $2r<m<h$ and the other displacements in $U-n$ have order strictly above $r$. Thus $2h+2r=1$. Adjoin $\rho^2=2$. The residue of $z_{23}/\rho$ squares to one, so it equals one.

Set $H=\rho/y$, so $v(H)=r$. In the homogeneous $\rho$-scaled model the center coordinates are $(H,Hb,Hc)$ and the normal coordinates before translation are $U$. Use the established shifts in normals $23,25,27$ by the three respective center coordinates, and subtract normal $11$ from normal $30$. Signs of the shifts do not affect the leading binary cancellation. Normal $11$ now equals one, and **every coordinate off the plane indexed by $H$, the scalar normal $0$, and normal $11$ has valuation strictly above $r$**. In particular $U_{23}-H=o(H)$ by the preceding square identity, and $Hb,Hc=o(H)$.

The earlier translated integral quartics have a row whose binary restriction to this plane is $H$ times the cube of normal $11$. The replay verifies membership of that monomial in all 15 plane coefficients, using the 149 divided cubics of the translated model. At the proposed point this term has order exactly $r$. Every off-plane monomial has larger order, and the coefficient error has order at least $v(\rho)=1/2>r$. The quartic therefore cannot vanish. This excludes the last residue on the finite section, allowing arbitrary higher digits and arbitrary ramification.

## Why the conclusion extends to the full support

Work first on $q_1=0$ before imposing $q_3=0$. Exact elimination gives 63 rational homogeneous quadrics. Their restrictions to $q_3=0$ have rank 63 at 107. They belong to the specialized rational space because a combination canceling all unrestricted nuisance columns also cancels their restrictions. The specialized space has dimension 63, so these restrictions span it over the rationals. For this extension the verifier repeats the endpoint tests and second-direction calculation with **only the 63 quadrics and their 2,142 variable multiples**. The independently obtained section cubic is omitted. The other previous mixed and ordinary rank tests use only the quadrics or the original ordinary rows.

Modulo $F$, the 129 reduced Koszul columns of $L(x)$ and the last column $Q(x)$ give the projective ordinary rank condition $\mathrm{rank}[L(x),Q(x)]<130$. Its maximal minors are homogeneous and the matrix specializes by substituting $q_3=0$. All exclusions used for the section apply to a nonzero projective kernel vector, including one with last coordinate zero. Thus the projective variety of the 63 full-support quadrics and the maximal minors is disjoint from the hyperplane $q_3=0$. Every positive-dimensional complex projective variety meets a hyperplane. Consequently this closed necessary locus is finite. A point with actual numerator requires a kernel vector with last coordinate one.

## Unramified points on the full support

Use all four center coordinates and the 31 surviving normals. The [global special-fiber bound](octic-dyadic-fibers.md) gives a unit center and positive normal orders in primitive dyadic coordinates. If all normals have order at least one, scale them by two. Take weighted integral initial rows of the full-support quadrics and their 2,205 cubic multiples. Cancel every column involving a normal before inspecting the pure-center equations. Over the algebraic closure of the binary field, the first three unit center charts give the unit ideal; the fourth forces the other three center coordinates to zero. At $[0:0:0:1]$ allow all 31 scaled normal residues to vary. Linear elimination followed by a Gröbner basis gives the unit ideal there too. The [full-support verifier](octic_five_component_affine.py) therefore excludes this scale for every residue degree. An unramified field permits only integral valuations, so every candidate on this finite locus requires ramification at every place over two.

## Replay and remaining search

From the repository root run

```sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python "$d/octic_five_component_section.py" --output five-component-section.json
python "$d/octic_five_component_endpoints.py" five-component-section.json
python "$d/octic_five_component_mixed.py" five-component-section.json
python "$d/octic_five_component_finite.py" five-component-section.json --output five-component-affine.json
```

The last command exports the 63 affine quadrics and the exact 1,234-by-130 polynomial matrix in 34 free variables on $q_1=0,q_3=1$. Its sparse ordinary rows have 229,092 terms in total. Each row is cleared to primitive integers after rational reduction modulo $7F$; the replay checks the nontrivial monomial reductions independently modulo $2^{14}$. At an integer probe it assembles the denominator and numerator first and checks all exported rows against their exact ordinary cross expression. The first 129 columns multiply the reduced numerator coefficients. The last column multiplies the projective scalar. This gives an exact finite elimination problem. Recover algebraic points or certify the joint locus empty, checking every recovered point against the original two identities. The number and fields of the remaining points are unknown.

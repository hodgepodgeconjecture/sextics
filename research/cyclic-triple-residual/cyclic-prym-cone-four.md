# Seven transverse parameters and two motions through degree four

**Construction for review.** In the 92-dimensional invariant linear system there is an irreducible family of dimension at least **62** whose closure contains the 55-dimensional cubic pullbacks. On a general member we construct a determinant plus two products over
$$
                        \mathbb C[s_1,s_2]/(s_1,s_2)^5 .
$$
Its two first derivatives have nonzero invariant trace. In particular it passes the cubic conditions where the two [earlier branches](cyclic-prym-cone-mixed.md#what-happens-for-these-two-solutions) stopped. The equations here include **every** term through degree four in the motion parameters, and are exact in the ambient parameters. We prescribe seven coefficients of the first displacement freely.

An actual surface of motions on this family with nonzero invariant trace would imply the [protected certificate](../../data/cyclic-triple-residual/instance.rec) by [propagation and specialization](cyclic-prym-cubic-locus.md). A fourth-order jet does not give the required surface. The protected problem remains open. Prepared with OpenAI Codex assistance.

## A symmetric starting section

Use the cone coordinates of the [multiplication test](cyclic-prym-cone-mixed.md#a-multiplication-test-for-the-cone). For this calculation write
$$
  x_{\rm old}=2^{-1/6}(x+y),\quad y_{\rm old}=2^{-1/6}(x-y),\qquad
  V_{\rm old}=48^{1/6}V,\quad B_{\rm old}=48^{1/6}B .
$$
As there, the star substitution uses $u^3=V_{\rm old}B_{\rm old}^2$, $w^3=V_{\rm old}^2B_{\rm old}$ and $uw=V_{\rm old}B_{\rm old}$. The Fermat member becomes $T^6+C$ with
$$
 C=v^6+x^6+15x^4y^2+15x^2y^4+y^6+48(V^4B^2+V^2B^4).
$$
On $V=v,\ B=x$ it is $T^6+D^2+f^2+g^2$ for
$$
 D=v^3+6vx^2-2vy^2,\qquad f=x^3+3xy^2+6v^2x,\qquad
 g=y^3+3x^2y-2v^2y.                                                \tag{1}
$$
For instance this comes from using $D=v^3+p v x^2-2vy^2$ and replacing $6v^2x$ in $f$ by $h v^2x$. The mixed $v^2x^2y^2$ coefficient vanishes for $h=2+2p/3$. The two remaining coefficients $2p+h^2,p^2+2h$ agree at $p=6$.

Use $t=\lambda T$. Take $H,G$ on the 22 and 15 columns `FIRST` and `SECOND` of the [cone replay](cyclic_prym_cone.py), respectively, now in the coordinates $(v,V,B,x,y)$ above. They span the same spaces in the new coordinates since the changes preserve both weight and the power of $v$. They correspond to genuine spatial quintics and quartics in the original six variables by the star substitution. They vary independently of $s_1,s_2$.

## The finite system

Use entries $V,B,D,f,g$ extending the starting ones. Their coefficients are polynomials of degree at most four in $s=(s_1,s_2)$, computed modulo $(s_1,s_2)^5$. For the moment take their terms in $t$ only through degree two. The coefficient of $t^j$ has ternary degree $1-j$ in $V,B$ and $3-j$ in the other three entries, dropping negative degrees. Impose the simultaneous sign on $x,y,s_1,s_2$, under which $B,f,g$ are odd and $V,D$ are even. Require
$$
                  C+tH+t^2G-D^2-f^2-g^2=0\bmod t^3.                  \tag{2}
$$
Here $C,H,G$ are evaluated at the varying $V,B$. Fix the terms of degree zero in both $s$ and $t$ as in (1). At $t=0$ use
$$
   V=(1+a(s))v+s_1x+s_2y,\qquad
   B=n(s)v+(1+r(s))x+q(s)y
$$
where $n$ is odd with linear term $s_1+s_2$ and $a,r,q$ are even with zero constant terms.

We describe the [verification program](cyclic_prym_cone_four.py) including the choice of slices. Use decreasing lexicographic order in the ternary monomials, and increasing total degree and then increasing $s_2$ degree for the motion monomials. At the center, order columns by slots $V,B,D,f,g$ and within each by ternary monomials.

* At $t$-exponent zero use the derivative columns of the $v$ coefficient in $V$ and all three cubics. Take the first 28 independent columns modulo 1009. For positive motion degree use the same columns with the indicated signs, freezing the others of this list. The other entries of $V,B$ at this exponent are specified above or are in the list of inputs below.
* At exponents one and two take both shifts of linear forms when present and all three cubic slots of the appropriate ternary degrees. The derivatives have ranks 20 and 9, respectively. For the starting approximation only, use independent rows. In the final check use every row with the right parity.

The resulting numbers of correction variables are 200, 147 and 69. There are 59 further inputs, ordered as the 22 coefficients of $H$, the 15 of $G$, then the coefficients of $n,r,q$. The first check fixes input indices $4,37,38,55,56$, starting at zero. These include the two linear coefficients of $n$. There are 470 free variables and 470 equations. The equations count the sextic, quintic and quartic terms in (2) of the required parity at the 15 motion monomials, omitting the 16 central sextic identities.

**Verified bounds.** At the approximate point obtained in the replay, the 470 residuals have absolute values below $2^{-215}$. All coordinates have absolute value below 256. For the square Jacobian $J$ we have an approximate inverse $U$ satisfying entrywise
$$
                           |U|<2^{18},\qquad |U J-I|<2^{-11}.          \tag{3}
$$
The same inverse bounds hold for a second, 486 by 486, derivative matrix at this point. For that check release the central coefficients of $V,B,D,f,g$ of the specified parity, freezing $[y^3]f$ to remove a rotation. Restore the 16 central equations. Replace the five frozen inputs by the **seven** coefficients of $H$ at indices
$$
                              0,1,4,8,9,11,19 .                      \tag{4}
$$
Thus we add 18 central variables and two more frozen entries. In particular the second test lets the two linear coefficients of $n$ move.

The floating point inversions and the small pivot solves are used to find approximate data. The residual bound and both checks of (3) use complex ball arithmetic. All entries of the point are dyadic, using centers after each update. The coefficient dictionary uses exponents of $t,s_1,s_2,v,x,y$ in that order. Each Jacobian column uses the corresponding monomial times a slot derivative, with all products computed in the truncated ring.

### Why the bounds certify a lift

Use max norm on complex vectors. Throughout a ball of radius $2^{-150}$ the second derivative of the residual system in either list of variables has operator norm less than $2^{104}$. Indeed each slot has coefficient one-norm below $2^{18}$ by the counts and coordinate bounds, and variation in a unit direction has one-norm below $2^9$. Truncated multiplication is submultiplicative for this norm. Each term of (2) is a product of at most six factors counting an ambient coefficient as a factor. The sum of absolute multipliers for the nonconstant products is at most $96+37+3$. Thus a bound is
$$
                       136\cdot30\cdot 2^{18\cdot4+9\cdot2}.
$$
The approximate inverses have operator norm below $2^{27}$. For the first system with residual $R$ the map $z\mapsto z-U R(z)$ moves the center by less than $2^{-188}$. Its derivative norm is at most
$$
                      486\cdot2^{-11}+2^{27+104-150}<1/4.
$$
It preserves the closed ball and is a contraction. At its fixed point both Jacobians are invertible by the same bound for $I-UJ$, so $R=0$ there. The root is algebraic since the first system is defined over the rationals with $i$ adjoined and the solution is isolated. An implicit function argument can now use the **second** system at the exact root.

## Ordinary ambient parameters

Before changing $v$, take the starred sextic
$$
    S^2+C+\lambda T H+\lambda^2T^2G,\qquad
    S=bT^3+c_1T^2+c_2T+c_3 .                                        \tag{5}
$$
Here $b$ is near one, and $c_1,c_2,c_3,C$ now vary over starred invariant spatial forms of degrees $1,2,3,6$ near the given starting data. Use also the final change $v\mapsto v+\tau T$ on the entire presentation. The numbers of cubic-family coefficients are $1,1,4,7,41,1$ including $\tau$.

Use the entries of (2) with $t=\lambda T$ and add a correction to $S$ by a general cubic in $v,x,y,T$ with coefficients in the truncated motion ring, respecting parity. Eliminate all terms of $T$-exponent at least three in the difference between (5) restricted to the varying $V,B$ and the sum of the four squares. At $\lambda=0$ the correction vanishes. The derivative on these rows is triangular with invertible diagonal from $2bT^3$ for every allowed motion monomial. This gives a local algebraic implicit solution. It is $O(\lambda^3)$ since the uncorrected errors at exponents $j\ge3$ are divisible by $\lambda^j$.

Divide the three remaining coefficient blocks by $1,\lambda,\lambda^2$ respectively. They are regular on the implicit chart and reduce at $\lambda=0$ to (2). In particular the 486 by 486 inverse test applies. Hence we have algebraic solutions locally with all the cubic-family parameters, $\lambda$ and (4) free. This gives identity in the **full sextic** for ordinary displacements, modulo just $(s_1,s_2)^5$. Combine the squares in pairs and lift by the cone minors to get the presentations upstairs.

At the central sextic the 55 cubic-family derivatives are independent. They give the 49 terms with $T$-exponent divisible by three, the five exponents-four-or-five columns and $T v^5$. Divide the seven derivatives for (4) by $\lambda$ and let $\lambda$ tend to zero. Their $T H$ components are independent even after removing the 55 directions, since (4) gives the identity matrix on these seven coefficients. Thus the family has rank at least 62 for nearby nonzero $\lambda$. These are algebraic implicit charts, so an irreducible coefficient image closure of this dimension is obtained. It contains the entire cubic-family closure by the parameters at $\lambda=0$ and in particular the line through the protected member. It escapes the cubic family by dimension.

### Nonvanishing at the center

The three ternary cubics in (1) form a regular sequence. Their products with quartics have rank 36 modulo 1009. With cubics their rank is 27 and appending $v^4(x^2-xy)$ raises it to 28. The upper bound 27 in characteristic zero follows by the Koszul relations. The four cubics in the paired squares at the center therefore give the quotient by $T^3,D,f,g$. For the two motion directions $\Lambda$ in the cone test is a nonzero constant times $v(x-y)$ by the linear part of $n$. Use the label $T^2v^3x$, a linear combination of the allowed box labels in the old coordinates. Its product in the test is precisely the appended column times $T^2$ up to a nonzero scalar. Thus the averaged trace is nonzero at the center and remains nonzero on the open family by the Jacobian pairing and constancy of the spatial gradient ranks on smooth members.

## Scope and replay

The construction gives a thickened point in each of the presentation fibers on the open family, with two independent first motions. The [support argument](cyclic-prym-matrix-trace.md) requires a reduced surface, or some other means of converting the motion to a supported class. In particular preserving a prescribed finite number of coefficients does not imply algebraic integrability. The [scalar residue test](cyclic-prym-cone-scalar.md) explains the smaller system used to find the starting data and gives another way to address integrability.

~~~sh
d=research/cyclic-triple-residual
OPENBLAS_NUM_THREADS=1 python3 -B "$d/cyclic_prym_cone_four.py"
~~~

Use Python 3.10 or later with python-flint 0.9 and NumPy. Expect ranks 36, 27, 28, the scalar ranks 90, 91, 105, the residual bound and the two inverse checks on sizes 470 and 486. The contraction, algebraic continuation and trace arguments are for review. The [protected instance](../../data/cyclic-triple-residual/instance.rec) is open.

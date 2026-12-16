# The first nonplanar rational curves

On the protected sextic there are exactly **360 embedded twisted cubics parametrized by monomials in the six given ambient coordinates**, up to reparametrizing the source. At every one, the differential imposing containment in the sextic is surjective in characteristic zero. In particular the source $X_0^3Y_0^3$ lies in its image. The embedded curve has a smooth one-dimensional local deformation space. The same exponent calculation rules out every smooth coordinate-monomial rational embedding of degree at least four.

## Exponent classification

In homogeneous coordinates on the source let each nonzero coordinate of the map be a scalar times $s^{d-e}t^e$. At least two coordinates must have $e=0$ and at least two must have $e=d$, since no coordinate vertex lies on the sextic. For a closed immersion of degree $d\ge3$ at least one coordinate must have $e=1$ and another $e=d-1$, by the derivative at $t=0$ and $s=0$. This uses all six coordinates. Thus one only needs permutations of $(0,0,1,d-1,d,d)$. A power of $t$ which occurs just once after substituting in $F$ cannot cancel. At $d=3$ only one pattern and its reversal pass. At $d=4,5,6,7,8$ every pattern fails. This is exhaustive in all larger degrees because each restricted sextic monomial has exponent $i(d-1)+j$ with $0\le i,j\le6$, and for $d\ge8$ the equality pattern is independent of $d$.

For the cubic orient the endpoints and scale the source to obtain
$$
 (X_0,X_1,X_2,Y_0,Y_1,Y_2)
 =(s^2t,xt^3,wt^3,s^3,as^3,bst^2).
$$
Two parametrizations in this frame with the same image differ by an automorphism fixing the two endpoints: each lies on its own distinguished coordinate line, and the two extreme coordinates vanish only at the opposite end. Normalizing the $s^3$ and $s^2t$ coefficients fixes the remaining scale. As all four monomial degrees occur, each parameter gives an embedded twisted cubic.

## A finite algebra for all complex parameters

Write $k=5/7$ and $d_0=w/x$. The extreme coefficients require $a^6=d_0^6=-1$. The middle coefficients give
$$
 x=n/h,\qquad n=-1-kab^2,\qquad h=ka(1+a^2b),\qquad
 b^6h^4+kd_0^3 n^3\big((1+ab)h+an\big)=0.
$$
The case $h=0$ would force $a^3=-k$, incompatible with $a^6=-1$. The degree-ten polynomial in $b$ has unit leading coefficient at 13. For each of the 36 residue choices of $(a,d_0)$ the polynomial is squarefree and coprime to $bnh$. All six roots of $T^6+1$ have distinct reductions in the prime field. Consequently the algebra of parameters is finite étale of rank 360 over the integers localized at 13, with all three chart factors invertible. The checks cover every complex parameter, including those without rational residue coordinates.

For a parametrized cubic $v$, compute the unrestricted linear map on sections
$$
 J:H^0(\mathcal O_{\mathbf P^1}(3))^{\oplus6}\longrightarrow H^0(\mathcal O_{\mathbf P^1}(18)),
 \qquad (v'_i)\longmapsto\sum_i F_i(v)v'_i .
$$
Using multiplication matrices on each whole degree-ten algebra at 13 turns the 19-by-24 matrix into a 190-by-240 prime-field matrix. **All 36 ranks are 190**. The driver also checks $F(v)=0$ in each full algebra. The cokernel over the finite local base vanishes by Nakayama's lemma, hence $J$ is surjective at every complex seed. The source restricts to $s^{15}t^3$, so its normal connecting class vanishes at every seed.

The 24 coefficients parametrize maps before dividing by overall scaling and the three source reparametrizations. Surjectivity of the 19 equations leaves a smooth one-dimensional embedded deformation space after this quotient. Equivalently the normal bundle has $H^1=0$, degree $-2$, rank three and splits as $\mathcal O\oplus\mathcal O(-1)^2$. A pairing-positive twisted cubic would have to occur where the full differential has rank at most 18 and the source augments its image. Neither condition holds here.

Run `python monomial_twisted_cubics.py` from this directory. The classification concerns monomials in the fixed ambient coordinate system. General twisted cubics and other correspondences remain open.

Prepared with OpenAI Codex assistance for the cyclic-triple-residual research branch.

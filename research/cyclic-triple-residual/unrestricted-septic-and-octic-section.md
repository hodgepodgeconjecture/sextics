# Every homogeneous certificate denominator has degree at least eight

For the protected cyclic-triple-residual instance, every homogeneous certificate denominator over the complex numbers has degree at least eight. This closes the mixed-character case left by the earlier [single-character degree-seven calculation](first-octic-direction.md). It also raises the unrestricted [degree-six exclusion](small-denominator-bound.md) by one. The calculation gives a necessary lower bound. Existence of a certificate in degree eight or higher remains open.

## A single obstruction system for all degree-seven denominators

Use the ordinary equations for the fixed source $A=X_0^3Y_0^3$ with $q=1$. If $N(F)=AD$, then $[A][D]=0$ in the Jacobian ring $R$. Multiplication by $[A]$ on $R_7$ has rank 666, its full dimension. Thus $D=V(F)$ for a homogeneous quadratic vector field $V$. The resulting necessary condition in degree 14 is
$$
\left[A\sum_{i,j=0}^5 F_{ij}V_i V_j\right]=0.
$$
Indeed $N-AV$ is a syzygy of the gradient. Its components belong to the Jacobian ideal by the Koszul resolution. Modulo that ideal, $D\operatorname{div}N$ vanishes, and $N(D)$ reduces to the displayed Hessian expression. The allowed right side of the second equation, $FC$, also vanishes in $R$ by Euler's identity.

Adding a linear multiple of the Euler vector field to $V$ preserves this condition because the Hessian contracted against the Euler field is five times the gradient. Remove the six terms divisible by $Z_5$ from $V_5$, leaving 120 variables. If the resulting $V$ vanished, the original $D$ would be a multiple of $F$, contrary to coprimality. Hence a genuine certificate would give a projective point in this 120-variable system.

The replay reconstructs all products of the 120 parameters from the pinned polynomial. It uses the diagonal characters to arrange rows and columns by weight, including every cross-character product. The degree-14 Jacobian ranks in the 18 blocks agree with the characteristic-zero complete-intersection dimensions. Consequently the quotient is free over the integers localized at the chosen prime, and reduction gives the actual special-fiber equations.

## Exact emptiness at two primes

At each of 101 and 103 the Hessian obstruction gives 921 independent quadrics. Each pass multiplies the current restricted quadrics by all monomials of the required degree in the matching character and tests individual coefficient powers for membership by finite-field row reduction. A coefficient whose square, cube or fourth power belongs to the ideal vanishes at every geometric point. Setting it to zero before the next pass preserves the geometric zero set. The same elimination at both primes leaves the following sizes.

| Computation | Number of coefficients left |
| --- | ---: |
| Euler gauge imposed | 120 |
| Quadratic and cubic passes exhausted | 32 |
| Fourth powers tested | 30 |
| Four diagonal columns eliminated | 10 |
| Last two columns eliminated | 0 |

The last 30 parameters form the five by six array $v_{ia}$ in $V_i=Z_i\sum_a v_{ia}Z_a$ for $i<5$, with $V_5=0$. For each of $a=1,2,3,4$, row reduction eliminates every quadratic monomial involving a coefficient outside that column. It gives six quadrics purely in the five column entries. Their products with the 35 cubic monomials span all 126 quintic monomials. Therefore all four columns vanish. After that substitution each of $a=0,5$ passes the same rank-126 test.

The projective special fiber is empty over the algebraic closure. A nonempty characteristic-zero projective fiber of this integral system would specialize to a point over the closed point by properness. Either prime alone proves the lower bound over the complex numbers. The independent prime repeat uses the same algorithm. The calculation proves a mathematical exclusion and does not produce a Lean proof of the target.

## Where the invariant octic section can still survive

Use the center coordinates of the [finite projection](octic-projection-line.md) and set $l_1=0$. For any algebraic point on this section, embed its field into an algebraic closure of the 2-adic numbers and normalize primitive integral projective coordinates in the dyadic model. Its reduced center satisfies
$$
\overline l_2\,\overline l_3=0.
$$
This statement concerns reductions. A center in characteristic zero may have both coordinates nonzero. The result applies to the full 62-quadric relaxation on the section, including $t=0$ and arbitrary further ramification.

Write $(a,b,c)=(l_0,l_2,l_3)$ and let $z$ denote the 32 normals. Work on the residue open $bc\ne0$ and normalize $c=1$. The special-plane calculation first gives $v_2(z)>0$. Apply the [two-case valuation argument](octic-projection-line.md) to all 62 plane quadrics. For uniformizer $\pi$, write $s$ for the minimum normal valuation with $v(\pi)=1$. When $s<1/2$, divide by a smallest normal to define a nonzero leading vector. When $s\ge1/2$, scale by $\sqrt\pi$ and retain the first center digit. Linear combinations canceling all normal-linear coefficients identically in the center give valid second-order leading equations in both cases. This cancellation permits arbitrary variation of the center digits.

At the first stage the smaller-valuation case forces every leading normal to vanish. The critical case forces the correction $Y=a e_{23}+b e_{25}+c e_{27}$. Set $z=\rho(Y+u)$ with $\rho^2=2$. The plane mixed-coefficient block has rank 34. After integral row combinations divide 34 equations by $\rho$ and the other 28 by $\rho^2$. The entries of $u$ now have positive valuation. Among the $35\cdot62$ variable multiples of the transformed quadrics there are 149 binary coefficient relations. Lift each as an integral relation and check divisibility coefficient by coefficient before dividing by $\rho$. The three original binary digits suffice for these operations by the same precision bound as for the projection line.

At each stage the verifier forms quartics from all quadratic center multiples of the quadrics. At the second stage it includes all linear center multiples of the 149 divided cubics in the same matrix. It cancels common normal-linear monomials **across both families**. On the binary linear covering charts, Gröbner unit-ideal tests with an inverse for $b$ verify the following outcomes over the algebraic closure of the residue field.

| Stage | Smaller normal valuation | Critical or higher normal valuation |
| --- | --- | --- |
| $\pi=2$ | Every leading normal vanishes, 2 charts | All corrections equal $Y$, 3 charts |
| $\pi=\rho$ | Every leading normal vanishes, 3 charts | Empty, 3 charts |

Thus the claimed open contains no reduction of a characteristic-zero point. The two remaining residue lines meet at $[a:b:c]=[1:0:0]$. They and their intersection are the outstanding cases for this calculation.

There is a separate improvement for actual denominators on the Jacobian slice $t=q_3=0$. Imposing these two conditions before relaxing the shared numerator products reduces the nuisance rank to 1,416 and gives 65 independent rational quadrics. Exact elimination and a rank-65 minor test modulo 101 verify the count. Restricting the original 62 equations alone supplies at most 62 independent quadrics. The dyadic open exclusion above uses the original system and so applies to either slice.

## Replay

From the repository root, with NumPy, SymPy, PyYAML and a C++17 compiler available, run

```sh
python research/cyclic-triple-residual/unrestricted_septic.py
python research/cyclic-triple-residual/octic_plane_residues.py
```

The first command runs both primes and compiles the finite-field membership checker in a temporary directory. The second reconstructs the rational denominator equations and the integral dyadic model from the protected input. The next target for exact elimination is the residual line $\bar l_2=0$ with $\bar l_3$ a unit, followed by $\bar l_3=0$ and their intersection. Any surviving denominator must still pass the ordinary equations with one shared numerator.

Prepared with OpenAI Codex assistance for `hodgepodgeconjecture`.

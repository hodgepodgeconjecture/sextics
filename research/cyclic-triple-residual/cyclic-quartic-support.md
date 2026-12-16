# A necessary moving pole in the quartic construction

Use the [quartic and pair notation](cyclic-quartic-pairs.md). On the fixed fourfold define two divisors by
$$
 H_6=LU+2U^2-2W^2,\qquad
 D_{12}=4U(U+L)^3+W^2(L^2+20LU-8U^2)+4W^4.
$$
The discriminant on $X$ factors as
$$
 \operatorname{disc}(P)|_X=C^2 H_6^2 D_{12}.
$$
This follows by substituting $C=UW$, $M=-U^2-LU-W^2$. All coefficients here are the protected coefficients.

**Theorem.** No nonzero class of the 41-dimensional protected $(3,1)$ sector is supported on any finite union of the following divisors on $X$.

* $H_6=0$ and $D_{12}=0$.
* The coordinate hyperplanes.
* Arbitrary cubics $\alpha U+\beta W+\chi L=0$ for $(\alpha,\beta,\chi)\ne0$ over $\mathbb C$.

In particular the [rank-three primitive](cyclic-quartic-pairs.md#three-rational-coordinates-for-the-primitive) cannot have poles just over the branch locus, the frame denominators and finitely many values of $a$. Some pole on the pair space must dominate the parameter line. The result does not bound its degree or decide the unrestricted equation.

## The link between supports and the tests

For a single homogeneous support equation $D$ of degree $d$ use the [prescribed-support theorem](../../docs/01-certificates.md#prescribed-support-and-pole-multiplicity). At pole parameter one, support implies a certificate with denominator $D$ itself. This implication also holds without a parity constraint, and a multiple of the squarefree equation suffices. An individual support need not be irreducible.

Write the numerator character in the order
$$
 (m_T\bmod3,\ m_u-m_w\bmod3,\ m_x+m_y+m_w\bmod2).
$$
The protected one is $(0,0,1)$. The determinant character of the residue volume is understood. The degree-six monomials with exponents at most four are a Jacobian basis at the fixed point by Fermat reduction at five and the regular sequence of partials in characteristic zero. The protected 41 form a basis of the corresponding $(3,1)$ space by Griffiths reduction. There is no holomorphic four-form in this sector. For the two order-three conditions alone there are 82 such monomials. A pure $(3,1)$ class in this larger space can require an adjustment of its residue by a holomorphic form. This just adds a multiple of $F$ to the degree-six numerator, and leaves its Jacobian class unchanged.

For a fixed support stable under a subgroup, project a supported class to the desired subgroup character. Its support stays on the same divisor. One can average a certificate with the same denominator to impose the corresponding field weights when the denominator is invariant. For a union, the [Gysin support description](../../docs/03-geometric-support.md#31-divisor-support-and-its-source) gives a sum of images from resolutions of individual components in type $(3,1)$. This uses the purity of the target and the weight bound on intersections. Project the summands separately. For a mixed-parity cubic, we first use only the two order-three actions and exclude **both parities together**. This matters because a summand need not be supported on a parity-stable divisor. The coordinate sections are smooth by Fermat reduction, so their $(3,1)$ images vanish by the same description.

## Exact field equations for the discriminant

Let $A'$ be an unknown combination of the 41 basis labels. Write $P_7=7F$, $N$ for the field numerator, and form the quotient and remainder in $T$
$$
 dP_7(N)-7A'D=P_7 B+B_0,\qquad \deg_T B_0<6.
$$
The required equations are
$$
 B_0=0,\qquad D\operatorname{div}N-dD(N)-DB=0\pmod {P_7}.
$$
These follow by clearing the certificate and using coprimality. Conversely they give the cleared identity modulo $P_7^2$.

For $H_6$ or $D_{12}$ both of which are invariant, the $i$th field entry has degree $d+1$ and numerator weight equal to the sum of the source and $i$th coordinate weights. In particular $N_T$ is divisible by $T$. Subtract $(N_T/T)$ times the Euler field from $N$, setting $N_T=0$. This preserves the equations since the subtracted rational multiple of the Euler field has multiplier of degree zero. Reduce the other entries modulo $P_7$ in $T$. Adding $F$ times a rational field regular at $(F)$ does not affect the certificate since its first-order gradient and divergence contributions cancel.

The [replay](cyclic_quartic_support.py) uses exact fractions for polynomial division and integer row elimination after clearing column denominators. It pivots on a shortest remaining row and removes common integer content after each elimination. The ranks are over $\mathbb Q$.

| Equation | Field columns | Field rank | Rank with 41 sources | Source-free kernel |
|---|---:|---:|---:|---:|
| $H_6$ | 346 | 346 | 387 | 0 |
| $D_{12}$ | 2,859 | 2,803 | 2,844 | 56 |

Thus the apparent freedom for $D_{12}$ is entirely in solutions with zero source.

## All cubics in the net

Use only the first certificate identity in the Jacobian ring. If a class with nonzero Jacobian numerator $b$ in the 82-dimensional space has a certificate with denominator $D$, then $D b=0$ in degree nine. This follows directly by reducing the first equation, since $F$ belongs to its Jacobian ideal.

Let $M_i$ be the three multiplication matrices into that quotient for $U,W,L/k$. The replay uses the 153 columns given by partial derivatives times quartics of the corresponding character. They have full column rank modulo 101. The input matrix only needs rows occurring in one of those columns or one of the products. An annihilator of the 153 columns computes the quotient.

Here is the test for every point of the projective coefficient plane at once. For degree $d\ge1$ introduce 82-vectors $b_\nu$ for each triple $|\nu|=d$. Require
$$
 \sum_{i=0}^2 M_i b_{\mu+e_i}=0\qquad (|\mu|=d-1).
$$
A nonzero kernel vector for multiplication by a nonzero combination with coefficients $c_i$ would give $b_\nu=c^\nu b$, nonzero in every degree. In the replay the dimensions of the array solution spaces at 101 are

| Degree | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|
| Dimension | 72 | 48 | 8 | 5 | **0** |

For efficiency each larger array is built from three smaller ones agreeing on overlaps. This is equivalent to the displayed system, since each index of positive degree has at least one positive coordinate. The final full rank lifts to characteristic zero. Indeed the original multiplication matrices can be taken over the localization at 101 by using a unit Jacobian minor. The computed quotient differs from this choice only by an invertible row change on the residue field. This proves the assertion over the algebraic closure without sampling the cubic coefficients.

## Why constant pair parameters cannot suffice

Work on $v=1$ away from $C\Delta L=0$. The quartic and six-pair covers there are finite étale, and every incidence point with fixed $a\ne0,\infty,1,-1$ satisfies
$$
 Q_a(U)/U=U+aW+\frac{aL}{a-a^{-1}}=0.
$$
The missing values $\pm1$ require $L=0$ and the ends are absent when $C$ is a unit. If a primitive on the pair cover were regular outside finitely many such fibers on this open, trace it back through incidence and pull up to $X$. Removing the indicated finite union makes this a regular primitive for the residue of $A$. Indeed the fixed normal coordinate calculation is regular there, as $u,w$ are units and the quartic roots are simple. On this affine open the double-pole residue class is represented by its normal Laurent coefficient. One can subtract the differential of the leading pole along the étale normal coordinate before taking the simple-pole residue.

This contradicts the theorem. In particular clearing just powers of $C,\Delta,L$ and adding arbitrary rational functions of the single parameter $a$ cannot solve the exact source equation. Poles varying with $a$ remain possible, as do other kinds of support on the fourfold.

## Replay

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/cyclic_quartic_support.py
~~~
